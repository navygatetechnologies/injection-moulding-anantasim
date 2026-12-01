# Injection moulding of a radial fan impeller: physics report

The complete injection-moulding chain of one real part, a 50 mm polypropylene radial fan impeller, simulated
from melt filling to warpage with open-source solvers (ESI OpenFOAM v2412 and Code_Aster) on the ANANTASIM platform.
The report covers the physics only: governing equations, material models, boundary conditions, results, an
independent hand check of every run, and the gaps the solvers leave.

**Public project on ANANTASIM:** https://app.anantasim.com/shop/injection-moulding-impeller-3d-cross-wlf-a325

## About ANANTASIM

[ANANTASIM](https://anantasim.com), by Navygate Technologies, is a browser-based engineering simulation platform.
It covers geometry (including AI-generated CAD), meshing (snappyHexMesh, cfMesh, gmsh), CFD with ESI OpenFOAM v2412,
and structural and thermal finite elements with Code_Aster. Jobs run on cloud workers and are paid per use with
credits, with nothing to install, and an AI assistant can set cases up, run them and diagnose them. Every run in this
report was set up and solved on the platform.

## The part and the runs

<img src="figures/geometry-overview.png" width="360" align="right" alt="The impeller: gate ring on the hub in red, vents in blue">

- **Part:** back plate 50 mm in diameter and 1.5 mm thick, a 12 mm hub with a 4 mm bore, and eight backward-curved
  blades 1.5 mm thick and 8 mm tall. Cavity volume 5821 mm³.
- **Gate and vents:** a ring gate on the hub top (red); vents on the plate rim and blade tips (blue), the last places
  to fill.
- **Material:** a representative polypropylene: Cross-WLF viscosity, Tait density, PP elastic and thermal data.

| Run | Physics | Solver |
|---|---|---|
| S1 | Fill, isothermal mould at 503 K: shear thinning only | compressibleInterFoam |
| S2 | Fill into a cold 323 K mould: frozen skin, temperature-dependent viscosity | compressibleInterFoam |
| S3 | Fill with a temperature-dependent melt density | compressibleInterFoam |
| S4 | Packing: compressible melt held at constant gate pressure | compressibleInterFoam |
| S5 | Fill with a viscoelastic (Maxwell) melt | compressibleInterFoam |
| C0, C1 | Cooling: part, steel mould and turbulent water channels | chtMultiRegionSimpleFoam, chtMultiRegionFoam |
| W1 | Warpage from the temperature field at ejection | Code_Aster |
| F1 | Fill with freezing as a phase change (melt, air, solid) | icoReactingMultiphaseInterFoam |

## Findings

### Mesh: a numerical finding that changes the answer

The 215,568-cell snappyHexMesh cavity mesh (0.3 mm wall cells, five across each wall) passes checkMesh, but its
snapped cells at the curved bore, hub and blades are up to 51° non-orthogonal. With OpenFOAM's default fully
corrected Laplacian the fill stalls: next to the melt the air velocity grows about 2× per step and the time step
collapses. A **limited 0.333 correction** fixes it. A shear-thinning melt front also needs **Courant numbers of 0.2**;
at 0.5 the front breaks into fingers and traps air.

### Filling (S1, S2, S3)

![S1 and S2: fill time on the blade faces](figures/fill-blades-S1S2.png)

- **Mass and volume:** the melt volume follows the injected volume *Qt* to within 0.08 % (S1).
- **Gate pressure:** S1 needs 13.2 bar at 90 % fill, 21 % above a Hele-Shaw slit estimate of 10.9 bar. The cold
  mould (S2) needs 29.5 bar, 2.2 × S1, because the cold walls raise the viscosity and narrow the channel. The wall
  temperatures follow the two-sided erf conduction solution.
- **Fill pattern:** the cold mould hardly changes it; the blade tips fill last.
- **Melt density:** a temperature-dependent density (S3) changes the flow by only about 2 %; the melt mass matches
  ρ<sub>in</sub>*Qt* within 0.09 %.

![S1 and S2: gate pressure and melt volume](figures/fill-pressure-volume-S1S2.png)

### Packing (S4)

![S4: packing](figures/pack-S4.png)

Holding the gate at 31 bar for 1 s packs in another **0.63 g (4.01 → 4.63 g, +15.6 %)** of melt. The fitted density
law stays within 0.32 % of the Tait density, and the trapped air follows the ideal-gas law.

### Viscoelastic melt (S5)

![S5: Maxwell melt](figures/elastic-S5.png)

A Maxwell melt needs **59.3 bar, 4.5 × S1**. Almost all of the difference is the missing shear thinning: the Newtonian
Hele-Shaw estimate is 50.9 bar. The wall shear stress matches η<sub>p</sub>γ̇.

### Mould cooling (C0, C1)

![C1: time for each point to cool below the ejection temperature](figures/cool-C1-eject-map.png)

- **Ejection time:** the part is ejectable at **34.6 s**. The 4 mm hub ring governs; the 1.5 mm walls are cool within
  a few seconds. A 1D radial model gives 32.9 s (+5 %).
- **Energy balance:** closes within 0.3–0.5 %.
- **Coolant heat transfer:** the channel coefficient, 5300 W/m²K, compares with the Dittus–Boelter value of 5870.

### Warpage after ejection (W1)

![W1: shrink and dishing after ejection](figures/warp-W1-displacement.png)

Cooling from C1's temperature field at ejection to room temperature shrinks the part by **1.206 % in volume**, against
the exact free shrink of 1.216 %. The plate rim moves inwards by 91 µm, against 86 µm for a thin free disk (6 %), and
dishes 33 µm towards the blades. The peak stress, 22 MPa, sits at a blade root.

### Fill with freezing (F1)

![F1: frozen layer](figures/freeze-F1-map.png)

Freezing as its own solid phase gives **27.1 mm³ of frozen polymer (0.47 % of the cavity)**, on the outside of the hub
and on the bore. Each cell freezes at its fill time plus the erf conduction time (median +0.011 s). The frozen skin
adds nothing to the gate pressure: S2's higher pressure is a viscosity effect.

### Gaps and limits

- **Not available in OpenFOAM v2412:** a Tait pvT equation of state, Giesekus or Phan-Thien–Tanner viscoelasticity,
  fibre orientation, crystallisation kinetics, and a coupled fill–pack–cool–warp solver.
- **Limits of compiled model combinations:** a melt cannot be both elastic and shear-thinning.
- **Solver bug:** v2412's Lee model releases the wrong latent heat when freezing; F1 therefore freezes without latent
  heat. The evidence is in chapter 10.
- **Modelling simplifications:** warpage starts stress-free at ejection, so it is the free shrink of the cooling field,
  not a moulded-in residual stress. The material is representative PP, not a measured grade.

## Repository contents

- `main.tex`, `chapters/`: the report (`make` builds `build/main.pdf`).
- `figures/`, `scripts/`: every figure is rendered from the case files by `scripts/` (`make figures`; the cached
  data in `cache/` is git-ignored).
- `cases/`: the final input files of every run: OpenFOAM `system/`, `constant/` (without meshes) and `0/`, and the
  Code_Aster command and export files. See `cases/README.md`.

## Build

    make            # latexmk -> build/main.pdf
    make figures    # rebuild figures/ from cache/

`scripts/` rebuilds every figure in `figures/` from `cache/` (git-ignored). `cache/` holds cell centres and volumes,
per-run field snapshots (`fill_<run>.npz`) and each run's `postProcessing/` folder, copied from the project's run
folders. The hand calculations are `scripts/hand_impeller.py` and `scripts/cross_lubrication.py`; the material fits
are `scripts/pp_pvt.py` and `scripts/fig_materials.py`.
