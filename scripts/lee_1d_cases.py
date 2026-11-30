"""Generate the three one-dimensional icoReactingMultiphaseInterFoam (v2412) cases that verify the Lee phase-change
model before F1 (run each with blockMesh + icoReactingMultiphaseInterFoam; results go to cache/F/lee1d/).

    python3 lee_1d_cases.py <path to the solidMelting2D tutorial, for its fvSchemes>

T1  adiabatic closed box, melt at 390 K < Tact 400 K, latent heat 1e5 J/kg, Lee C<0 (melt to solid).
    Exact: frozen fraction phi = Cp (Tact - T0) / L = 0.21, T -> 400 K.
T2  mirror: solid at 410 K > Tact, Lee C>0 (solid to melt). Exact: melted 0.21, T -> 400 K.
T3  1D column, cold wall 323 K at y=0, melt (y<1.5 mm) + air above, 503 K initial, no latent heat, Lee C<0,
    3 phases, VollerPrakash pairs, sigma, generalizedNewtonian CrossPowerLaw. Front vs erf isotherm.
"""
import sys
from pathlib import Path

HDR = "FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class {cls};\n    object {obj};\n}}\n"
RHO, CP, KAPPA, MU = 750.0, 2100.0, 0.18, 1000.0


def w(case, rel, cls, body):
    p = case / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(HDR.format(cls=cls, obj=p.name) + body)


def fluid_thermo(rho, cp, mu, kappa, hf):
    pr = mu * cp / kappa
    return f"""thermoType {{ type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
  equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ nMoles 1; molWeight 50; }} equationOfState {{ rho {rho}; }}
  thermodynamics {{ Cp {cp}; Hf {hf}; }} transport {{ mu {mu}; Pr {pr}; }} }}
"""


def solid_thermo(rho, cp, kappa, hf):
    return f"""thermoType {{ type heSolidThermo; mixture pureMixture; transport constIso; thermo hConst;
  equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }}
mixture {{ specie {{ nMoles 1; molWeight 50; }} equationOfState {{ rho {rho}; }}
  thermodynamics {{ Cp {cp}; Hf {hf}; }} transport {{ kappa {kappa}; }} }}
"""


def block(case, ny, ly, patches):
    # x, z one cell (empty); y ny cells from 0 to ly
    w(case, "system/blockMeshDict", "dictionary", f"""scale 1;
vertices ( (0 0 0) (1e-4 0 0) (1e-4 {ly} 0) (0 {ly} 0) (0 0 1e-4) (1e-4 0 1e-4) (1e-4 {ly} 1e-4) (0 {ly} 1e-4) );
blocks ( hex (0 1 2 3 4 5 6 7) (1 {ny} 1) simpleGrading (1 1 1) );
boundary (
  bottom {{ type wall; faces ((0 1 5 4)); }}
  top {{ type {patches['top']}; faces ((3 7 6 2)); }}
  sides {{ type empty; faces ((0 4 7 3) (1 2 6 5) (0 3 2 1) (4 5 6 7)); }}
);
""")


def system(case, end, maxdt, write, calphas):
    w(case, "system/controlDict", "dictionary", f"""application icoReactingMultiphaseInterFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT 1e-5;
writeControl adjustable; writeInterval {write}; purgeWrite 0; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
adjustTimeStep yes; maxDeltaT {maxdt}; maxCo 0.5; maxAlphaCo 0.5; maxAlphaDdt 0.2; maxDi 25;
""")
    src = Path(sys.argv[1]) / "system/fvSchemes"
    (case / "system/fvSchemes").write_text(src.read_text())
    w(case, "system/fvSolution", "dictionary", f"""solvers {{
  "alpha.*" {{ nAlphaCorr 1; nAlphaSubCycles 2; cAlphas ({calphas}); solver smoothSolver; smoother symGaussSeidel;
    tolerance 1e-10; relTol 0; }}
  "p_rgh|sPhi.*" {{ solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.02; }}
  p_rghFinal {{ $p_rgh; relTol 0; }}
  "pcorr.*" {{ solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; }}
  "U.*" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }}
  "T.*" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }}
  "rho.*" {{ solver diagonal; }}
}}
PIMPLE {{ momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 1e5; }}
relaxationFactors {{ equations {{ ".*" 1; }} }}
""")


def field(case, name, cls, dims, internal, bcs):
    body = f"dimensions {dims};\ninternalField {internal};\nboundaryField {{\n"
    for k, v in bcs.items():
        body += f"  {k} {{ {v} }}\n"
    body += "  sides { type empty; }\n}\n"
    w(case, f"0/{name}", cls, body)


def nonuniform(vals):
    return "nonuniform List<scalar> %d (\n%s\n)" % (len(vals), "\n".join("%.6g" % v for v in vals))


def adiabatic(case, t0, pair, c, start_solid):
    block(case, 4, 4e-4, {"top": "wall"})
    w(case, "constant/g", "uniformDimensionedVectorField", "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
    w(case, "constant/turbulenceProperties", "dictionary", "simulationType laminar;\n")
    w(case, "constant/thermophysicalProperties.melt", "dictionary", fluid_thermo(RHO, CP, MU, KAPPA, 1e5))
    w(case, "constant/thermophysicalProperties.solid", "dictionary", solid_thermo(RHO, CP, KAPPA, 0))
    w(case, "constant/phaseProperties", "dictionary", f"""type massTransferMultiphaseSystem;
phases (melt solid);
melt {{ type pureMovingPhaseModel; }}
solid {{ type pureStaticSolidPhaseModel; }}
interfacePorous ( (solid and melt) {{ type VollerPrakash; solidPhase alpha.solid; Cu 1e7; }} );
massTransferModel ( ({pair}) {{ type Lee; C {c}; Tactivate 400; }} );
""")
    system(case, 1.0, 1e-3, 0.1, "(melt and solid) 0")
    wall = {"bottom": "type zeroGradient;", "top": "type zeroGradient;"}
    field(case, "alpha.solid", "volScalarField", "[0 0 0 0 0 0 0]", f"uniform {1 if start_solid else 0}", wall)
    field(case, "alpha.melt", "volScalarField", "[0 0 0 0 0 0 0]", f"uniform {0 if start_solid else 1}", wall)
    field(case, "T", "volScalarField", "[0 0 0 1 0 0 0]", f"uniform {t0}", wall)
    field(case, "p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 1e5",
          {"bottom": "type fixedFluxPressure; value uniform 1e5;", "top": "type fixedFluxPressure; value uniform 1e5;"})
    field(case, "U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
          {"bottom": "type noSlip;", "top": "type noSlip;"})


def column(case):
    ny, ly, ymelt = 200, 3e-3, 1.5e-3
    block(case, ny, ly, {"top": "patch"})
    w(case, "constant/g", "uniformDimensionedVectorField", "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n")
    w(case, "constant/turbulenceProperties", "dictionary", """simulationType laminar;
laminar { model generalizedNewtonian; viscosityModel CrossPowerLaw; nuInf 0; m 0.01; n 0.7; tauStar 0; }
""")
    w(case, "constant/thermophysicalProperties.melt", "dictionary", fluid_thermo(RHO, CP, MU, KAPPA, 0))
    w(case, "constant/thermophysicalProperties.solid", "dictionary", solid_thermo(RHO, CP, KAPPA, 0))
    w(case, "constant/thermophysicalProperties.air", "dictionary", fluid_thermo(1.2, 1007, 1.8e-5, 0.026, 0))
    w(case, "constant/phaseProperties", "dictionary", """type massTransferMultiphaseSystem;
phases (melt air solid);
melt { type pureMovingPhaseModel; }
air { type pureMovingPhaseModel; }
solid { type pureStaticSolidPhaseModel; }
surfaceTension ( (melt and air) { type constant; sigma 0.03; } (melt and solid) { type constant; sigma 0; } (air and solid) { type constant; sigma 0; } );
interfacePorous (
  (solid and melt) { type VollerPrakash; solidPhase alpha.solid; Cu 1e7; }
  (solid and air) { type VollerPrakash; solidPhase alpha.solid; Cu 1e7; }
);
massTransferModel ( (melt to solid) { type Lee; C -2000; Tactivate 400; } );
""")
    system(case, 0.5, 2e-4, 0.05, "(melt and air) 1 (melt and solid) 0 (air and solid) 0")
    yc = [(j + 0.5) * ly / ny for j in range(ny)]
    am = [1.0 if y < ymelt else 0.0 for y in yc]
    zg = "type zeroGradient;"
    field(case, "alpha.melt", "volScalarField", "[0 0 0 0 0 0 0]", nonuniform(am),
          {"bottom": zg, "top": "type inletOutlet; inletValue uniform 0; value uniform 0;"})
    field(case, "alpha.air", "volScalarField", "[0 0 0 0 0 0 0]", nonuniform([1 - a for a in am]),
          {"bottom": zg, "top": "type inletOutlet; inletValue uniform 1; value uniform 1;"})
    field(case, "alpha.solid", "volScalarField", "[0 0 0 0 0 0 0]", "uniform 0",
          {"bottom": zg, "top": "type inletOutlet; inletValue uniform 0; value uniform 0;"})
    field(case, "T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 503",
          {"bottom": "type fixedValue; value uniform 323;", "top": "type inletOutlet; inletValue uniform 503; value uniform 503;"})
    field(case, "p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 1e5",
          {"bottom": "type fixedFluxPressure; value uniform 1e5;", "top": "type totalPressure; p0 uniform 1e5; value uniform 1e5;"})
    field(case, "U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
          {"bottom": "type noSlip;", "top": "type pressureInletOutletVelocity; value uniform (0 0 0);"})


root = Path("cases")
adiabatic(root / "T1", 390, "melt to solid", -100, start_solid=False)
adiabatic(root / "T2", 410, "solid to melt", 100, start_solid=True)
column(root / "T3")
print("written", sorted(p.name for p in root.iterdir()))
