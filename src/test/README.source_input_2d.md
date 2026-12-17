# Isolated 2D external-source checks

`check_source_input_2d.py` checks the structured ORNL `b2sral_inputfile=2`
reader without launching a plasma simulation. It requires GNU Fortran, the GNU
linker and an existing B2.5 build. No additional Python packages are needed.

From the structured installation, in its prepared tcsh environment:

```tcsh
python3 modules/B2.5/src/test/check_source_input_2d.py --build modules/B2.5/builds/standalone.ORNL.gfortran
python3 modules/B2.5/src/test/check_source_input_2d.py --build modules/B2.5/builds/standalone.ORNL.gfortran --built-object
python3 modules/B2.5/src/test/check_source_input_2d.py --build modules/B2.5/builds/couple_SOLPS-ITER.ORNL.gfortran.mpi --built-object
```

Substitute the appropriate build directory on other hosts. The default command
compiles the current input-profile module in a private temporary directory for
all eight combinations of `ALLOCATE_AND_NAMELIST`, `LEGACYCOMP` and `NO_IEEE`.
The supporting geometry/boundary module interfaces come from the existing
build: this is not a full SOLPS build under each macro combination.
`--built-object` instead links the existing optimized reader object, without
recompiling it. For an MPI build it uses `mpif90` for linking, but does not start
MPI ranks or test coupled communication. `--quick` tests one private-source
configuration. `--parent PATH` chooses where the new work directory is created.
`--fc` selects a GNU compiler or compatible MPI wrapper explicitly. The wrapper
must use the compiler and MPI libraries associated with the supplied build.
Built-object checks also link NetCDF Fortran; use `--ldflags` if the local
installation needs more than the default `-lnetcdff`.
Coupled-object checks include the matching Eirene library from the same
installation. A reader object older than its source is rejected.

The real `b2xzdd`, source diagnostic arrays and B2.5 controlled error handling
are used. The fixture substitutes only `ipgeti`, to supply a specified masking
switch without initializing a plasma solver. The mesh has 3-by-2 plasma cells
inside one layer of guard cells, three species, one dead cell and one core
boundary cell; one case adds an internal guard-cell pair, as in a double-null
mesh. A unique integer identifies every cell and species in the maps, guard
cells included. All incoming source coefficients are filled with nonzero
sentinels before each call. The fixture checks:

- Cell/species ordering, units, explicit negative sources and exact totals.
- All source types and explicit/implicit coefficients, including repeated calls.
- Diagnostic arrays and the printed totals after guard-cell and dead-cell zeroing.
- No source in any guard cell, although the maps hold nonzero values there:
  around the mesh, for every species and in an internal guard-cell pair.
- Totals printed at every evaluation from `output_level_ornl` 8, and below
  that only at the evaluations that read a profile namelist.
- Disabled maps, default filenames, inherited profile selections and baserun lookup.
- Static profiles, nonzero-time restarts, scheduled boundaries, catch-up over
  several switches, periodic restarts, skipped cycles and time reversal.
- Complete live-map replacement between evaluations.
- Numeric syntax and controlled rejection of missing/malformed/oversized maps,
  wrong row/species counts, null fields, nonfinite values, an exponent without
  its letter and invalid schedules.

Each successful evaluation checks arrays directly and compares printed totals
against independently constructed expectations. A negative test passes only
with exit status 1, an `XERRAB` message and the expected explanation; a crash or
fixture assertion is not accepted as a successful rejection.

The runner prints its new work directory. It preserves `compile.log`, each
case input and `run.log`, and a machine-readable `results.json`. These are small
unit-test artifacts, not production restarts. No solver builds, production
inputs or accepted checkpoints are overwritten.

These checks do not establish a converged physics result, validate `b2yt`
conversion, test other compiler families, or replace a short representative
old-case compatibility run. They do not cover the `b2sral_inputfile` range
check in `b2sral.F` or the mode 1 namelist read.
