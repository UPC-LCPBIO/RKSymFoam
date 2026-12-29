#!/usr/bin/env python3
"""Write the cloud of one run: setup.py <target> <set>

target   molybdenum, silicon, mica or tedlar
set      shipped     the coefficients of cases/particleChannel
         physical    material constants of Wall et al. (1990), Table 2, no fit
         calibrated  as physical, with C fitted to the four critical velocities
"""
import csv, json, math, os, sys

REF = "../../libraries/lagrangianAdhesion/reference-data/"
RHO = 1350.0                      # ammonium fluorescein [kg/m3]
DELTA0 = 4e-10                    # only Hamaker/delta0^2 matters
C_SHIPPED = 0.5                   # a full Hertzian contact gives 2.87/6 = 0.478
T_IMPACT = 1e-6                   # every particle hits the wall at this time
DT = 5e-7
V_MIN, V_MAX, N_V = 0.02, 200.0, 801


def table(name):
    with open(REF + name) as f:
        return list(csv.DictReader(l for l in f if not l.startswith("#")))


def coefficients(target, kind):
    t1 = [r for r in table("wall1990-table1.csv")
          if r["target"] == target and not r["note"]]
    t2 = [r for r in table("wall1990-table2.csv") if r["target"] == target][0]
    d = [float(r["d_um"])*1e-6 for r in t1]
    e = [float(r["e"]) for r in t1]
    v = [float(r["Vcrit_m_s"]) for r in t1]

    if kind == "shipped":
        return d, e, v, 6.5e-20, 2e-10, C_SHIPPED

    # Contact force of a sphere, 2 pi r dGamma = Hamaker r/(6 delta0^2)
    H = 12*math.pi*DELTA0**2*float(t2["dGamma_J_m2"])
    # Wall's kappa is (1 - nu^2)/E, so that their sum is the compliance Ehat
    Ehat = (float(t2["kappa_p_e-10_m2_N"]) + float(t2["kappa_s_e-10_m2_N"]))*1e-10
    C = C_SHIPPED
    if kind == "calibrated":
        # Vcrit scales as C^(5/6): shift the mean of log(Vcrit) onto the data
        s = sum(math.log(vi/vcrit(di, ei, H, Ehat, C))
                for di, ei, vi in zip(d, e, v))/len(d)
        C *= math.exp(1.2*s)
    return d, e, v, H, Ehat, C


def vcrit(d, e, H, Ehat, C):
    """Velocity below which hardSphere deposits, its criterion solved for Un"""
    r = 0.5*d
    m = RHO*4/3*math.pi*r**3
    return (C*(Ehat**2/m**3)**0.2*H/DELTA0**2*r**0.8/e)**(5/6)


def main(target, kind):
    d, e, v, H, Ehat, C = coefficients(target, kind)
    speeds = [V_MIN*(V_MAX/V_MIN)**(i/(N_V - 1)) for i in range(N_V)]

    head = ("FoamFile\n{{\n  version 2.0; format ascii; class {}; object {};\n}}\n\n")
    with open("constant/particleTable", "w") as f:
        f.write(head.format(
            "GlobalIOList<kinematicParcelInjectionData>", "particleTable"))
        f.write("(\n")
        for i, di in enumerate(d):
            for j, u in enumerate(speeds):
                x = (i + 0.1 + 0.8*(j + 0.5)/N_V)*1e-3
                f.write(f"({x:.12g} {u*T_IMPACT:.12g} 4.7e-4) (0 {-u:.12g} 0)"
                        f" {di:.12g} {RHO} 1\n")
        f.write(")\n")

    patches = "".join(
        f"            floor{i} {{ type adhesion; e {ei}; mu 0; }}\n"
        for i, ei in enumerate(e))
    with open("constant/kinematicCloudProperties", "w") as f:
        f.write(head.format("dictionary", "kinematicCloudProperties") + f"""\
solution
{{
    active          true;
    coupled         false;
    transient       yes;
    cellValueSourceCorrection off;
    maxCo           0.3;
    interpolationSchemes {{ rho cell; U cellPoint; mu cell; }}
    integrationSchemes   {{ U Euler; }}
    sourceTerms {{ schemes {{ U semiImplicit 1; }} }}
}}
constantProperties {{ rho0 {RHO}; youngsModulus 1e9; poissonsRatio 0.33; }}
subModels
{{
    // No forces: Wall et al. extrapolated their velocities to the surface
    particleForces {{}}
    injectionModels
    {{
        table
        {{
            type            kinematicLookupTableInjection;
            massTotal       0;
            parcelBasisType fixed;
            nParticle       1;
            SOI             0;
            inputFile       "particleTable";
            duration        {0.5*DT};
            parcelsPerSecond {1.00001/DT};
            randomise       no;
        }}
    }}
    dispersionModel none;
    patchInteractionModel wallAdhesion;
    wallAdhesionCoeffs
    {{
        adhesionModel   hardSphere;
        Hamaker         {H:.10g};
        delta0          {DELTA0};
        Ehat            {Ehat:.10g};
        C               {C:.10g};
        deltaTdiff      1;
        patches
        (
{patches}            "(top|sides)" {{ type escape; }}
        );
    }}
    heatTransferModel none;
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel none;
}}
cloudFunctions {{}}
""")
    json.dump(dict(target=target, set=kind, d=d, e=e, vWall=v, Hamaker=H,
                   Ehat=Ehat, C=C, speeds=speeds,
                   vClosedForm=[vcrit(di, ei, H, Ehat, C) for di, ei in zip(d, e)]),
              open("case.json", "w"))


if __name__ == "__main__":
    main(*sys.argv[1:3])
