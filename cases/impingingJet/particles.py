#!/usr/bin/env python3
"""Particle stage: particles.py <d_um> <number of depositions to aim at>

Particles enter at random positions of a disc at height zt, where the concentration
is still that of the jet, and are followed until they deposit or leave the core.
"""
import json, math, random, sys
import numpy as np
import theory

d, target = float(sys.argv[1])*1e-6, float(sys.argv[2])
f = json.load(open("flow.json"))
beta, gamma = f["beta"], f["gamma"]
D = theory.D0(d)
J, y, c = theory.flux(d, beta, gamma)
delta = (D/beta)**(1/3)                          # concentration boundary layer
tc = delta**2/D
# Height above which the concentration is that of the jet, within 0.5%
zc = max(float(y[np.flatnonzero(np.abs(c - 1) > 0.005)[-1]]), 3*delta)
# Particles that diffuse above the height of entry are swept outwards, a loss of
# 2 (delta/zt)^3: 7% at 3 delta, 0.4% at 8 delta. The streamlines, r z = constant,
# spread the particles over a radius of 0.25 mm at zc
zt = max(zc, 8*delta)
rs = 0.25e-3*zc/zt
dt = (0.07*delta)**2/(2*D)                       # random displacement 0.07 delta
warm = 6*tc + zt/(beta*zt**2 + D/delta)          # initial transient, not counted
window = 15*tc
w = beta*zt**2*(1 - gamma*zt) \
    + D/theory.KT*(theory.RHOP - theory.RHOF)*math.pi/6*d**3*9.81
C0 = target/(J*450e-6*336e-6*window)             # concentration of the jet
perStep = max(1, round(C0*w*math.pi*rs**2*dt))
C0 = perStep/(w*math.pi*rs**2*dt)
end = round((warm + window)/dt)*dt

random.seed(1)
N = 20000
with open("constant/particleTable", "w") as t:
    t.write("FoamFile\n{\n  version 2.0; format ascii;\n  class "
            "GlobalIOList<kinematicParcelInjectionData>; object particleTable;\n}\n(\n")
    for _ in range(N):
        r, a = rs*math.sqrt(random.random()), 2*math.pi*random.random()
        t.write("(%.10g %.10g %.10g) (0 0 0) %.6g %g 1\n"
                % (r*math.cos(a), r*math.sin(a), zt, d, theory.RHOP))
    t.write(")\n")
with open("constant/kinematicCloudProperties", "w") as t:
    t.write(f"""FoamFile
{{
  version 2.0; format ascii; class dictionary; object kinematicCloudProperties;
}}
solution
{{
    active yes; coupled no; transient yes; cellValueSourceCorrection off; maxCo 1;
    interpolationSchemes {{ rho cell; U cell; mu cell; }}
    integrationSchemes   {{ U Euler; }}
    sourceTerms {{ schemes {{ U semiImplicit 1; }} }}
}}
constantProperties {{ rho0 {theory.RHOP}; youngsModulus 1e9; poissonsRatio 0.33; }}
subModels
{{
    particleForces {{}}
    injectionModels
    {{
        jet
        {{
            type            kinematicLookupTableInjection;
            massTotal       0;
            parcelBasisType fixed;
            nParticle       1;
            SOI             0;
            inputFile       "particleTable";
            duration        {2*end:.8g};
            parcelsPerSecond {(perStep + 0.01)/(N*dt):.10g};
            randomise       yes;
        }}
    }}
    dispersionModel none;
    patchInteractionModel localInteraction;
    localInteractionCoeffs
    {{
        patches ( ".*" {{ type rebound; e 1; mu 0; }} );
    }}
    heatTransferModel none; surfaceFilmModel none;
    stochasticCollisionModel none; collisionModel none;
}}
cloudFunctions
{{
    colloid
    {{
        type            colloidTransport;
        T               295.15;
        Hamaker         {theory.HAMAKER};
        lambda          {theory.LAMBDA};
        contactGap      {theory.CONTACT};
        steadyFlow      yes;
    }}
    edge {{ type removeParcels; log no; resetOnWrite no; resetOnStart no; faceZones (coreEdge); }}
}}
""")
s = open("system/controlDict.template").read()
open("system/controlDict", "w").write(
    s.replace("ENDTIME", "%.10g" % end).replace("DELTAT", "%.10g" % dt))
s = open("system/fvSolution").read()
if "frozenFlow" not in s:
    s = s.replace("RungeKutta\n{", "RungeKutta\n{\n    frozenFlow      yes;")
    open("system/fvSolution", "w").write(s)
json.dump(dict(d=d, C0=C0, warm=warm, end=end, dt=dt, zt=zt, delta=delta, J=J, tc=tc,
               perStep=perStep), open("particles.json", "w"))
print("d %.1f um  delta %.1f um  zt %.1f um  dt %.3g s  steps %d  end %.0f s  perStep %d  theory %.3g m/s"
      % (d*1e6, delta*1e6, zt*1e6, dt, round(end/dt), end, perStep, J))
