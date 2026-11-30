# Case files of the impeller runs

The final input files of every simulation in this report, copied from its ANANTASIM project on 1 December 2026. They
are the dictionaries the platform wrote and ran; results, logs, meshes and large field data are not included.

| Folder | Run (report chapter) | Solver |
|---|---|---|
| `S1-isothermal-fill` | S1, isothermal fill (4) | compressibleInterFoam |
| `S2-cold-mould-fill` | S2, fill into a 323 K mould (4) | compressibleInterFoam |
| `S3-fill-melt-density` | S3, fill with melt density rho(T) (4) | compressibleInterFoam |
| `S4-packing` | S4, packing (5) | compressibleInterFoam |
| `S5-elastic-melt-maxwell` | S5, viscoelastic (Maxwell) melt (6) | compressibleInterFoam |
| `C0-steady-coolant-flow` | C0, steady coolant flow (7) | chtMultiRegionSimpleFoam |
| `C1-transient-mould-cooling` | C1, transient mould cooling (7) | chtMultiRegionFoam |
| `F1-fill-with-freezing` | F1, fill with freezing (9) | icoReactingMultiphaseInterFoam |
| `W1-warpage` | W1, warpage after ejection (8) | Code_Aster |

## What is in each folder

- OpenFOAM runs: `Allrun` (and `Allrun.pre` where the case has one), `system/`, `constant/` without `polyMesh/`, and the
  initial fields `0/` (per region for C0 and C1).
- W1: `Allrun`, `case.comm` (the Code_Aster command file) and `case.export`.

## Not included

- Meshes: every `polyMesh/` and the Code_Aster `.med` meshes. The OpenFOAM runs use the snappyHexMesh cavity mesh
  (S1-S5, F1) and the three-region part, mould and coolant mesh (C0, C1); W1 uses the second-order tetrahedral (TETRA10)
  mesh with its support groups (chapters 2, 7 and 8).
- The platform's own metadata files (`*.json`).
- Large field data, over 1 MB per file:
  - S4 `0/U`, `0/alpha.melt`, `0/p`, `0/p_rgh`, `0/T`: S2's fields at 0.45 s, mapped onto the case by mapFields;
  - C1 `0/coolant/phi`: C0's converged coolant face flux, held frozen in C1;
  - W1 `coupling/warp.xyzt` (19.5 MB): C1's part temperature at ejection (x y z T), read by `case.comm`.
- Results, time directories, `processor*/`, `postProcessing/` and logs.

To rerun a case, add its mesh (`constant/polyMesh`, or the `.med` file named in `case.export`) and, for S4, C1 and W1,
the field data above from the source run. S4's `Allrun.pre` maps S2's fields from `../S2-cold-mould-fill`, so run S2
there first.
