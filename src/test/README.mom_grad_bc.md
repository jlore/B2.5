# Test of the implicit momentum gradient boundary condition

`test_mom_grad_bc.F` tests the routines behind the switch
`b2stbc_mom_grad_implicit` (default 0). The switch and the method are
described in `b2input.xml` and in the boundary condition chapter of the
SOLPS-ITER manual.

## What is tested

The test runs on a small artificial mesh and needs no input files. It
calls the routines used by the solver: `b2usmg`, `b2usmr`, `b2usmi` and
`b2mod_mom_scale`.

- **Matrix terms (`b2usmg`).** The terms added to the momentum matrix
  are compared with finite differences of the boundary source, for every
  velocity. The mesh has guard cells that share vertices, both face
  orientations, skewness of either sign and an orthogonal face. The test
  also checks that a uniform velocity change gives no boundary residual,
  that existing matrix entries are kept, that species coefficients can
  be summed, and that cells outside the solved regions are left alone.
- **Source update (`b2usmr`).** The updated source is compared with the
  boundary source computed directly from the current velocities, with a
  nonzero imposed gradient and other sources present. At the stored
  velocities the source must not change at all.
- **Row scaling (`b2mod_mom_scale`).** Rows that differ by fifty orders
  of magnitude are scaled without changing the original matrix and
  right-hand side. The accuracy check must accept an exact solution and
  reject an inaccurate one.
- **Guard cell update (`b2usmi`).** After a velocity change in the
  interior cells, the guard cell velocities must leave the mismatch of
  the boundary condition as it was. Interior cells and guard cells with
  other boundary conditions must be exactly unchanged. The result must
  not depend on the size of the boundary penalty.

## Building and running

`make test` in the B2.5 directory builds `test_mom_grad_bc.exe` in the
build directory. It does not run it. Run the executable by hand; it
prints four lines that start with `PASS`:

```
PASS momentum gradient BC source refresh
PASS momentum gradient BC increment extension
PASS momentum gradient BC, relative FD error: ...
PASS momentum row scaling, backward error: ...
```

A failed check stops the program with an error message.

## Status of the option

The option is experimental. Passing this test shows that the algebra is
right; it does not show that the option improves or even preserves the
convergence of a run. So far it has been compared with the default in
100-step runs of one fluid-neutral case and one EIRENE-coupled case.

Still to be checked before recommending it:

- the same executable with the switch at 0 against an executable
  without these changes;
- a case in which the heat equation update changes the velocity (in the
  cases run so far that change was zero);
- a case in which the summed momentum equation is solved;
- OpenMP and `LEGACYCOMP` builds;
- both branches of BCMOM=13 on the same boundary, and overlapping
  boundaries;
- runs long enough to judge convergence.
