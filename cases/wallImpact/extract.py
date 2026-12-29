#!/usr/bin/env python3
"""Append the outcome of the last run to results/impacts.csv and critical.csv"""
import csv, json, os, re

c = json.load(open("case.json"))
cloud = "4e-06/lagrangian/kinematicCloud/"


def field(name):
    s = open(cloud + name).read().split("// * *")[-1]
    s = re.sub(r"FoamFile\s*\{.*?\}", "", s, flags=re.S)
    body = s[s.index("(") + 1:s.rindex(")")]
    if name == "U":
        return [tuple(map(float, t.split())) for t in re.findall(r"\(([^()]*)\)", body)]
    return [float(t) for t in body.split()]


ids, U, dia = field("origId"), field("U"), field("d")
n = len(c["speeds"])
assert len(ids) == 4*n, f"{len(ids)} of {4*n} particles left"
out = {int(k): (u[1], di) for k, u, di in zip(ids, U, dia)}
first = min(out)

os.makedirs("results", exist_ok=True)
new = not os.path.exists("results/impacts.csv")
fi = open("results/impacts.csv", "a", newline="")
fc = open("results/critical.csv", "a", newline="")
wi, wc = csv.writer(fi), csv.writer(fc)
if new:
    wi.writerow("target set d_um Vi_m_s Vr_m_s".split())
    wc.writerow("target set d_um e C Hamaker_J Ehat_1_Pa VcritWall VcritSim_lo "
                "VcritSim_hi VcritClosedForm".split())
for i, d in enumerate(c["d"]):
    vr = []
    for j, vi in enumerate(c["speeds"]):
        u, di = out[first + i*n + j]
        assert abs(di/d - 1) < 1e-6
        assert u >= 0, "a particle has not reached the wall"
        vr.append(u)
        wi.writerow([c["target"], c["set"], f"{d*1e6:.2f}", f"{vi:.6g}", f"{u:.6g}"])
    k = sum(u == 0 for u in vr)
    assert all(u == 0 for u in vr[:k]), "deposition is not a threshold in Vi"
    wc.writerow([c["target"], c["set"], f"{d*1e6:.2f}", c["e"][i], f"{c['C']:.5g}",
                 f"{c['Hamaker']:.5g}", f"{c['Ehat']:.5g}", c["vWall"][i],
                 f"{c['speeds'][k-1]:.5g}" if k else "", f"{c['speeds'][k]:.5g}",
                 f"{c['vClosedForm'][i]:.5g}"])
