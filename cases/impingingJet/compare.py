#!/usr/bin/env python3
"""Deposition fluxes against theory.py and the experiments of Johnson & Tong"""
import csv, math

REF = "../../libraries/lagrangianAdhesion/reference-data/johnson2006-fig1.csv"
ref = {(float(r["d_um"]), float(r["U_m_s"])): r for r in csv.DictReader(
    l for l in open(REF) if not l.startswith("#"))}
rows = sorted(csv.DictReader(open("results/flux.csv")),
              key=lambda r: (float(r["d_um"]), float(r["U_m_s"])))
F = lambda x: "%6.1f" % (float(x)*1e8) if x else "     -"
print("Flux/C0 [1e-8 m/s]")
print("               on the axis            |           observed window")
print("d[um]  U[m/s]    RKSym  +-  theory   z |  RKSym  +-   J&T sim.  glass  quartz  exp./RKSym")
chi, ratio = [], []
for r in rows:
    q = ref[float(r["d_um"]), float(r["U_m_s"])]
    z = (float(r["axisFlux_m_s"]) - float(r["theoryAxis_m_s"]))/float(r["axisStderr_m_s"])
    chi.append(z)
    e = [float(q[k]) for k in ("glass_m_s", "quartz_m_s") if q[k]]
    R = math.exp(sum(map(math.log, e))/len(e))/float(r["flux_m_s"])
    ratio.append((float(r["d_um"]), R))
    print("%4s  %8s  %s %s %s %5.1f | %s %s   %s   %s  %s   %5.2f" % (
        r["d_um"], r["U_m_s"], F(r["axisFlux_m_s"]), "%4.1f" % (1e8*float(r["axisStderr_m_s"])),
        F(r["theoryAxis_m_s"]), z, F(r["flux_m_s"]), "%4.1f" % (1e8*float(r["stderr_m_s"])),
        F(q["sim_m_s"]), F(q["glass_m_s"]), F(q["quartz_m_s"]), R))
print("RKSym against theory: rms z = %.2f, mean deviation %+.1f%%" % (
    math.sqrt(sum(z*z for z in chi)/len(chi)),
    100*sum(float(r["axisFlux_m_s"])/float(r["theoryAxis_m_s"]) - 1 for r in rows)/len(rows)))
print("experiment/RKSym, geometric mean: %.2f, range %.2f-%.2f" % (
    math.exp(sum(math.log(R) for _, R in ratio)/len(ratio)),
    min(R for _, R in ratio), max(R for _, R in ratio)))
