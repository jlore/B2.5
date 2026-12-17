#!/usr/bin/env python3
"""Run isolated GNU Fortran checks of the actual 2D-source implementation.

An existing standalone build supplies module interfaces and libb2.a. Private
objects and all generated input files stay in a newly created work directory.
No solver executable or production case is modified or launched.
"""

import argparse
import itertools
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tempfile


def namelist(**values):
    def render(value):
        if isinstance(value, bool):
            return ".true." if value else ".false."
        if isinstance(value, str):
            return repr(value)
        return str(value)
    return "&profile\n" + "\n".join(f" {key}={render(value)}" for key, value in values.items()) + "\n/\n"


NX, NY = 3, 2  # plasma cells of the fixture mesh; maps add one guard cell on each side


def map_text(species, scale=1):
    """Distinct integer in every cell, guard cells included; the fixture expects no source in a guard cell."""
    rows = []
    for sp in range(species):
        for iy in range(NY + 2):
            rows.append(" ".join(str(scale * (ix + 1 + 10 * iy + (100 * (sp + 1) if species > 1 else 0))) for ix in range(NX + 2)))
    return "\n".join(rows) + "\n"


def cases():
    """Each specification is independent; negative tests require XERRAB."""
    base = {f"heat{s}.dat": map_text(1, s) for s in (1, 2, 3)}
    base.update({f"particles{s}.dat": map_text(3, s) for s in (1, 2, 3)})
    selections = dict(read_she0_2d=True, read_sna0_2d=True, she0_2d_filename="heat1.dat", sna0_2d_filename="particles1.dat")
    result = []

    def add(name, profiles=None, steps=None, mask=1, boundary=0, balance=1, error=None, files=None, lookup=False,
            level=8, internal=0, printed=None):
        # level is output_level_ornl: from 8 the totals are printed at every
        # evaluation, below that only at the evaluations listed in printed,
        # which are those that read a profile namelist.
        inputs = dict(base)
        inputs.update(profiles or {"b2.sources.profile": namelist(**selections)})
        inputs.update(files or {})
        steps = steps or [(0, 0, 1, 1, 0)]
        result.append(dict(name=name, inputs=inputs, steps=steps, mask=mask, boundary=boundary, balance=balance,
                           error=error, lookup=lookup, level=level, internal=internal,
                           printed=list(range(len(steps))) if printed is None else printed))

    add("static_and_repeated_calls", steps=[(0, 0, 1, 1, 0), (0.1, 1, 1, 1, 0), (20, 2, 1, 1, 0)])
    add("static_restart", steps=[(123.5, 0, 1, 1, 0)])
    add("mask_disabled", mask=0)
    add("core_mask_indexed", mask=2)
    add("core_mask_namelist", mask=2, boundary=1)
    add("balance_disabled", balance=0)
    add("baserun_lookup", lookup=True)
    add("maps_disabled", profiles={"b2.sources.profile": namelist()}, steps=[(0, 0, 0, 0, 0), (1, 1, 0, 0, 0)])
    add("heat_only", profiles={"b2.sources.profile": namelist(read_she0_2d=True, she0_2d_filename="heat1.dat")}, steps=[(0, 0, 1, 0, 0)])
    add("particles_only", profiles={"b2.sources.profile": namelist(read_sna0_2d=True, sna0_2d_filename="particles1.dat")}, steps=[(0, 0, 0, 1, 0)])
    add("default_map_names", profiles={"b2.sources.profile": namelist(read_she0_2d=True, read_sna0_2d=True)},
        files={"she0_2d.dummy": base["heat1.dat"], "sna0_2d.dummy": base["particles1.dat"]})
    add("negative_explicit_sources", files={"heat1.dat": map_text(1, -1), "particles1.dat": map_text(3, -1)}, steps=[(0, 0, -1, -1, 0)])
    add("legacy_1d_fields", profiles={"b2.sources.profile": namelist(**selections, divheat=42, **{"nsdata(1,1,0)": 1})})
    add("negative_switch_static", profiles={"b2.sources.profile": namelist(**selections, sources_time_switch=-1)})
    live = dict(selections, she0_2d_filename="live_heat.dat", sna0_2d_filename="live_particles.dat")
    add("live_map_reread", profiles={"b2.sources.profile": namelist(**live)}, steps=[(0, 0, 1, 1, 1), (0.1, 1, 3, 3, 3)])

    # Binary-fraction thresholds make the equality checks exact.
    chain = {"b2.sources.profile": namelist(**selections, sources_time_switch=0.25, sources_filename="second.profile"),
             "second.profile": namelist(she0_2d_filename="heat2.dat", sna0_2d_filename="particles2.dat", sources_time_switch=0.5, sources_filename="last.profile"),
             "last.profile": namelist(she0_2d_filename="heat3.dat", sna0_2d_filename="particles3.dat")}
    add("scheduled_boundaries", profiles=chain, steps=[(0, 0, 1, 1, 0), (0.25, 1, 2, 2, 0), (0.5, 2, 3, 3, 0), (50, 3, 3, 3, 0)])
    add("scheduled_restart_catchup", profiles=chain, steps=[(0.75, 0, 3, 3, 0)])
    add("scheduled_step_skip", profiles=chain, steps=[(0, 0, 1, 1, 0), (2, 1, 3, 3, 0)])
    periodic = dict(chain)
    periodic["b2.sources.profile"] = namelist(**selections, sources_time_mod=1, sources_time_switch=0.25, sources_filename="second.profile")
    add("periodic_restart_and_skips", profiles=periodic, steps=[(2.75, 0, 3, 3, 0), (3, 1, 1, 1, 0), (10.375, 2, 2, 2, 0), (0.125, 3, 1, 1, 0)])
    disable = dict(chain)
    disable["second.profile"] = namelist(read_she0_2d=False, read_sna0_2d=False)
    add("scheduled_disable", profiles=disable, steps=[(0, 0, 1, 1, 0), (0.25, 1, 0, 0, 0)])
    syntax_map = "\n\t\n5*0\n0D0, 1*12.0 13e0\t14 0\n0,22,23,24,0,\n\n0 0 0 0 0\n"
    add("numeric_syntax", files={"heat1.dat": syntax_map})
    # An internal guard-cell pair, as in a double-null mesh, takes no source either.
    add("internal_guard_cells", internal=1)

    # Below output_level_ornl 8 the totals are printed only when a namelist is read.
    add("totals_on_read_only", level=0, steps=[(0, 0, 1, 1, 0), (0.1, 1, 1, 1, 0), (20, 2, 1, 1, 0)], printed=[0])
    add("totals_on_scheduled_read", level=0, profiles=chain, printed=[0, 2, 4],
        steps=[(0, 0, 1, 1, 0), (0.125, 1, 1, 1, 0), (0.25, 2, 2, 2, 0), (0.375, 3, 2, 2, 0), (0.5, 4, 3, 3, 0)])

    # A malformed first row; the remaining rows are valid.
    rest = "\n".join(base["heat1.dat"].splitlines()[1:]) + "\n"
    for name, first in {"short_row": "1 2 3 4", "long_row": "1 2 3 4 5 6", "null_field": "1,,3,4,5", "leading_comma": ",1 2 3 4 5",
                        "slash": "1 2 / 4 5", "nan": "NaN 2 3 4 5", "infinity": "Inf 2 3 4 5", "overflow": "1e9999 2 3 4 5",
                        "null_repeat": "2* 3 4 5", "excess_repeat": "6*1", "bad_number": "x 2 3 4 5",
                        "exponent_without_letter": "1 2 3 4 1-5"}.items():
        add(name, files={"heat1.dat": first + "\n" + rest}, error="Invalid or incomplete 2D source map")
    add("oversize_record", files={"heat1.dat": " " * (128 * (NX + 2) + 1) + "\n"}, error="2D source row too long")
    add("missing_rows", files={"heat1.dat": "1 2 3 4 5\n"}, error="Invalid or incomplete 2D source map")
    add("extra_rows", files={"heat1.dat": base["heat1.dat"] + "1 2 3 4 5\n"}, error="Extra data in 2D source map")
    add("missing_species", files={"particles1.dat": "\n".join(base["particles1.dat"].splitlines()[:2 * (NY + 2)]) + "\n"}, error="Invalid or incomplete 2D source map")
    add("extra_species", files={"particles1.dat": base["particles1.dat"] + map_text(1)}, error="Extra data in 2D source map")
    add("missing_map", profiles={"b2.sources.profile": namelist(**dict(selections, she0_2d_filename="absent.dat"))}, error="No absent.dat")
    add("blank_map_name", profiles={"b2.sources.profile": namelist(**dict(selections, she0_2d_filename=""))}, error="Missing 2D source map filename")
    add("invalid_namelist", profiles={"b2.sources.profile": "&profile unknown_value=1 /\n"}, error="Cannot read PROFILE")
    add("missing_next_profile", profiles={"b2.sources.profile": namelist(**selections, sources_time_switch=0.25)}, steps=[(1, 0, 1, 1, 0)], error="Missing next 2D source profile filename")
    cycle = dict(chain)
    cycle["second.profile"] = namelist(sources_time_switch=0.25, sources_filename="b2.sources.profile")
    add("nonadvancing_schedule", profiles=cycle, steps=[(1, 0, 1, 1, 0)], error="switch times must increase")
    changed_period = dict(periodic)
    changed_period["second.profile"] = namelist(sources_time_mod=2)
    add("changed_period", profiles=changed_period, steps=[(0.375, 0, 1, 1, 0)], error="period must be constant")
    add("switch_beyond_period", profiles={"b2.sources.profile": namelist(**selections, sources_time_mod=1, sources_time_switch=2)}, error="switch exceeds the period")
    add("negative_period", profiles={"b2.sources.profile": namelist(**selections, sources_time_mod=-1)}, error="Negative 2D source period")
    add("nonfinite_schedule", profiles={"b2.sources.profile": namelist(**selections).replace("\n/", "\n sources_time_switch=NaN\n/")}, error="Nonfinite 2D source schedule")
    add("nonfinite_time", steps=[("NaN", 0, 1, 1, 0)], error="Nonfinite time")
    return result


def compile_fixture(root, build, work, defines, built_object=False, compiler=None, ldflags="-lnetcdff"):
    work.mkdir()
    log = work / "compile.log"
    compiler = compiler or ("mpif90" if built_object and ".mpi" in build.name else "gfortran")
    common = [compiler, "-O0", "-g", "-fcheck=bounds,do,mem,pointer", "-fbacktrace", "-ffunction-sections", "-fdata-sections",
              "-ffixed-line-length-none", "-I" + str(work), "-I" + str(build), "-J" + str(work)]
    sources = [root / "modules/b2mod_input_profile.F", root / "utility/open_file.F", root / "utility/cfopen.F", root / "utility/nancheck.F"]
    objects = []
    if built_object:
        sources = []
        objects = [str(build / "b2mod_input_profile.o")]
    with log.open("w") as output:
        for source in sources:
            obj = work / (source.stem + ".o")
            command = common + ["-cpp"] + ["-D" + value for value in defines] + ["-c", str(source), "-o", str(obj)]
            output.write(" ".join(command) + "\n")
            output.flush()
            subprocess.run(command, cwd=work, stdout=output, stderr=subprocess.STDOUT, check=True)
            objects.append(str(obj))
        driver = Path(__file__).with_suffix(".F90")
        libraries = shlex.split(ldflags) if built_object else []
        if built_object and build.name.startswith("couple_"):
            # The existing module also contains transport routines whose
            # output helpers reference Eirene data, even in this unit test.
            eirene = build.parents[2] / "Eirene/builds" / build.name / "libeirene.a"
            if not eirene.is_file():
                raise FileNotFoundError(f"Missing matching Eirene library: {eirene}")
            libraries.insert(0, str(eirene))
        command = common + [str(driver)] + objects + [str(build / "libb2.a")] + libraries + ["-Wl,--gc-sections", "-o", str(work / "check.exe")]
        output.write(" ".join(command) + "\n")
        output.flush()
        subprocess.run(command, cwd=work, stdout=output, stderr=subprocess.STDOUT, check=True)
    return work / "check.exe"


def run_case(executable, work, spec):
    case = work / spec["name"]
    case.mkdir()
    run = case
    input_dir = case
    if spec["lookup"]:
        input_dir = case / "baserun"
        input_dir.mkdir()
        run = case / "run/b2mn.exe.dir"
        run.mkdir(parents=True)
    for name, content in spec["inputs"].items():
        (input_dir / name).write_text(content)
    control = f'{spec["mask"]} {spec["boundary"]} {spec["balance"]} {spec["level"]} {spec["internal"]}\n'
    control += "\n".join(" ".join(map(str, row)) for row in spec["steps"]) + "\n"
    (run / "fixture.control").write_text(control)
    result = subprocess.run([str(executable)], cwd=run, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=15)
    (case / "run.log").write_text(result.stdout)
    if spec["error"]:
        passed = result.returncode == 1 and "XERRAB" in result.stdout and spec["error"] in result.stdout and "FIXTURE:" not in result.stdout
    else:
        passed = result.returncode == 0 and "PASS source_input_2d" in result.stdout
        # Compare printed totals to independently generated expectations,
        # for the evaluations at which the totals are due to be printed.
        actual = [float(value) for value in re.findall(r"Applied external .*?=\s*([+\-0-9.Ee]+)", result.stdout)]
        rows = [[float(value) for value in line.split()[2:]] for line in result.stdout.splitlines() if line.startswith("EXPECTED_TOTALS")]
        expected = [value for index in spec["printed"] if index < len(rows) for value in rows[index]]
        passed = passed and len(rows) == len(spec["steps"]) and all(len(row) == 4 for row in rows) and actual == expected
    return dict(name=spec["name"], passed=passed, returncode=result.returncode, log=str(case / "run.log"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path, help="Existing GNU standalone B2.5 build directory")
    parser.add_argument("--parent", type=Path, default=Path(tempfile.gettempdir()), help="Parent for a new isolated work directory")
    parser.add_argument("--quick", action="store_true", help="Run only the production-like preprocessor combination")
    parser.add_argument("--built-object", action="store_true", help="Test the existing optimized reader object instead of private source builds")
    parser.add_argument("--fc", help="GNU Fortran compiler or compatible MPI wrapper; defaults to gfortran or mpif90")
    parser.add_argument("--ldflags", default="-lnetcdff", help="Extra libraries for the built-object check; default: -lnetcdff")
    args = parser.parse_args()
    build = args.build.resolve()
    if not (build / "libb2.a").is_file() or not shutil.which("gfortran"):
        parser.error("A GNU standalone build and gfortran are required")
    root = Path(__file__).resolve().parents[1]
    if args.built_object and (build / "b2mod_input_profile.o").stat().st_mtime < (root / "modules/b2mod_input_profile.F").stat().st_mtime:
        parser.error("The reader object predates its source; rebuild before checking it")
    work = Path(tempfile.mkdtemp(prefix="source-input-2d-", dir=args.parent))
    print(f"Work directory: {work}", flush=True)
    variants = [(False, False, True)] if args.quick or args.built_object else list(itertools.product((False, True), repeat=3))
    results = []
    for alloc, legacy, no_ieee in variants:
        defines = [name for flag, name in [(alloc, "ALLOCATE_AND_NAMELIST"), (legacy, "LEGACYCOMP"), (no_ieee, "NO_IEEE")] if flag]
        name = "built_object" if args.built_object else f"alloc{int(alloc)}_legacy{int(legacy)}_noieee{int(no_ieee)}"
        try:
            executable = compile_fixture(root, build, work / name, defines, args.built_object, args.fc, args.ldflags)
        except subprocess.CalledProcessError:
            print(f"FAIL build {name}: {work / name / 'compile.log'}", flush=True)
            return 1
        for spec in cases():
            outcome = run_case(executable, work / name, spec)
            outcome["variant"] = name
            results.append(outcome)
            if not outcome["passed"]:
                print(f'FAIL {name}/{spec["name"]}: {outcome["log"]}', flush=True)
        count = sum(row["passed"] for row in results if row["variant"] == name)
        print(f"{name}: {count}/{len(cases())} passed", flush=True)
    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    count = sum(row["passed"] for row in results)
    print(f"TOTAL {count}/{len(results)} passed; {work / 'results.json'}", flush=True)
    return 0 if count == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
