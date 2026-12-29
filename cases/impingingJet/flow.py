#!/usr/bin/env python3
"""Flow near the stagnation point: fit of Uz = -beta z^2 (1 - gamma z) on
the axis, written to flow.json. Needs the cell centres, postProcess -func writeCellCentres."""
import json, re, sys
import numpy as np


def field(name, n):
    s = open(name).read()
    s = s[s.index("internalField"):]
    s = s[s.index("(") + 1:]
    v = np.array(re.findall(r"[-+\d.]+(?:e[-+]?\d+)?", s[:s.index("\n)")]), float)
    return v.reshape(-1, n)


t = sys.argv[1]
C, U = field(t + "/C", 3), field(t + "/U", 3)
r = np.hypot(C[:, 0], C[:, 1])
# Within 0.05 mm of the axis, or the ring of cells nearest to it
rmax = max(0.05e-3, 1.01*r[r > 1e-7].min())
m = (r > 1e-7) & (r < rmax) & (C[:, 2] < 60e-6)
z = C[m, 2]
# Ur/r = beta z - 1.5 beta gamma z^2 by continuity
s = (U[m, 0]*C[m, 0] + U[m, 1]*C[m, 1])/r[m]**2
b = np.linalg.lstsq(np.c_[np.ones_like(z), -1.5*z], s/z, rcond=None)[0]
beta, gamma = b[0], b[1]/b[0]
w = beta*z**2*(1 - gamma*z)
far = z > 5e-6
print("beta = %.5g 1/(m s), gamma = %.4g 1/m; Ur within %.1f%%, Uz within %.1f%% (z > 5 um)"
      % (beta, gamma, 100*np.abs(s/(beta*z - 1.5*beta*gamma*z**2) - 1).max(),
         100*np.abs(-U[m, 2]/w - 1)[far].max()))
json.dump(dict(beta=beta, gamma=gamma), open("flow.json", "w"))
