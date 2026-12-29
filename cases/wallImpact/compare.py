#!/usr/bin/env python3
"""Critical velocity and rebound velocity against Wall et al. (1990)"""
import csv, math

REF = "../../libraries/lagrangianAdhesion/reference-data/wall1990-table1.csv"
rows = list(csv.DictReader(open("results/critical.csv")))
wall = {(r["target"], r["d_um"]): r for r in csv.DictReader(
    l for l in open(REF) if not l.startswith("#")) if not r["note"]}
imp = list(csv.DictReader(open("results/impacts.csv")))


def slope(x, y):
    x, y = [math.log(a) for a in x], [math.log(a) for a in y]
    mx, my = sum(x)/len(x), sum(y)/len(y)
    return sum((a - mx)*(b - my) for a, b in zip(x, y))/sum((a - mx)**2 for a in x)


sim = lambda r: math.sqrt(float(r["VcritSim_lo"])*float(r["VcritSim_hi"]))
bad = [r for r in rows if not float(r["VcritSim_lo"])
       <= float(r["VcritClosedForm"]) <= float(r["VcritSim_hi"])]
print(f"Implementation: {len(rows) - len(bad)} of {len(rows)} critical velocities"
      " bracket the closed form")

print("\nCritical velocity [m/s], simulated (measured), and exponent of d")
for s in ("shipped", "physical", "calibrated"):
    for t in ("molybdenum", "silicon", "mica", "tedlar"):
        q = [r for r in rows if r["set"] == s and r["target"] == t]
        d = [float(r["d_um"]) for r in q]
        v = [float(r["VcritWall"]) for r in q]
        w = [sim(r) for r in q]
        print(f"{s:11s}{t:11s}C {float(q[0]['C']):.3f}  "
              + "  ".join(f"{a:6.3f} ({b:4.2f})" for a, b in zip(w, v))
              + f"   ratio {min(a/b for a, b in zip(w, v)):.2f}-"
                f"{max(a/b for a, b in zip(w, v)):.2f}"
              + f"   d^{slope(d, w):.2f} (d^{slope(d, v):.2f})")

# Eq. (1) of Wall: Vr^2 = e^2 Vi^2 - 2 dE/m, their fit to the data below 20 m/s
print("\nRebound just above the measured critical velocity, calibrated set:"
      " Vr/Vi simulated (Wall, Eq. 1)")
for t in ("molybdenum", "silicon", "mica", "tedlar"):
    out = []
    for f in (1.1, 1.5, 2.0, 4.0):
        a, b = [], []
        for (tt, d), w in wall.items():
            if tt != t:
                continue
            V, e = float(w["Vcrit_m_s"]), float(w["e"])
            q = [r for r in imp if r["set"] == "calibrated" and r["target"] == t
                 and r["d_um"] == d]
            r = min(q, key=lambda r: abs(math.log(float(r["Vi_m_s"])/(f*V))))
            a.append(float(r["Vr_m_s"])/float(r["Vi_m_s"]))
            b.append(e*math.sqrt(1 - 1/f**2))
        out.append(f"{f} V*: {'/'.join(f'{x:.2f}' for x in a)} ({sum(b)/len(b):.2f})")
    print(f"{t:11s}" + "   ".join(out))
