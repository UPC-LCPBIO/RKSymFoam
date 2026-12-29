#!/usr/bin/env python3
"""Deposition flux in the observed window of 450 x 336 um: extract.py <U> <results>"""
import glob, json, math, os, sys
import numpy as np
import theory

p, f = json.load(open("particles.json")), json.load(open("flow.json"))
t = np.vstack([np.loadtxt(n, ndmin=2) for n in
               glob.glob("postProcessing/lagrangian/kinematicCloud/colloid/*/deposits.dat")])
seen = (np.abs(t[:, 1]) < 225e-6) & (np.abs(t[:, 2]) < 168e-6) & (t[:, 0] > p["warm"])
T = p["end"] - p["warm"]
area = 450e-6*336e-6
n = int(seen.sum())
half = [int((seen & (t[:, 0] <= p["warm"] + T/2)).sum())]
half.append(n - half[0])
axis = seen & (np.hypot(t[:, 1], t[:, 2]) < 100e-6)
nAxis = int(axis.sum())
new = not os.path.exists(sys.argv[2])
with open(sys.argv[2], "a") as g:
    if new:
        g.write("d_um,U_m_s,n,flux_m_s,stderr_m_s,axisFlux_m_s,axisStderr_m_s,theoryAxis_m_s,"
                "nHalf1,nHalf2,beta\n")
    k, ka = 1/(p["C0"]*area*T), 1/(p["C0"]*math.pi*1e-8*T)
    g.write("%.1f,%s,%d,%.4g,%.2g,%.4g,%.2g,%.4g,%d,%d,%.5g\n" % (
        p["d"]*1e6, sys.argv[1], n, n*k, math.sqrt(n)*k, nAxis*ka, math.sqrt(nAxis)*ka,
        p["J"], *half, f["beta"]))
print(open(sys.argv[2]).read().splitlines()[-1])
