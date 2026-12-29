#!/usr/bin/env python3
"""Mesh and flow of the impinging jet of Johnson & Tong (2006): setup.py [level]

A 1 mm capillary ends flush in the top of a cell of 1 mm height. The four outlets
of the experiment, 12.5 mm from the axis, are replaced by an opening all around at
4 mm: the flow below the jet does not depend on them.
"""
import math, sys

level = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
R0, R1, R2 = 0.3, 0.5, 4.0        # core with the observed area, jet, opening [mm]
H, L = 1.0, 1.5                   # cell height, capillary length [mm]
FIRST = 1.0e-3/level              # height of the first cell on the substratum [mm]
nc, n1, n2 = (max(2, round(k*level)) for k in (10, 5, 20))
nz, nL = round(56*level), round(16*level)

# Expansion ratio for the first cell height
lo, hi = 1.0 + 1e-9, 2.0
for _ in range(200):
    k = 0.5*(lo + hi)
    lo, hi = (k, hi) if FIRST*(k**nz - 1)/(k - 1) < H else (lo, k)
ratio, grade = k, k**(nz - 1)

ang = [math.pi/4 + i*math.pi/2 for i in range(4)]
levels = [(0, (R0, R1, R2)), (H, (R0, R1, R2)), (H + L, (R0, R1))]
verts, index = [], {}
for l, (z, radii) in enumerate(levels):
    for k, r in enumerate(radii):
        for i, a in enumerate(ang):
            index[l, k, i] = len(verts)
            verts.append((r*math.cos(a), r*math.sin(a), z))
V = lambda l, k, i: index[l, k, i % 4]

blocks, arcs, inlet, outlet, substratum, wall = [], [], [], [], [], []
for l, n, g in ((0, nz, grade), (1, nL, 1)):
    q = [V(l, 0, i) for i in range(4)] + [V(l + 1, 0, i) for i in range(4)]
    blocks.append((q, (nc, nc, n), g))
    for k, nr in ((0, n1), (1, n2)):
        if l == 1 and k == 1:
            continue
        for i in range(4):
            q = [V(m, a, b) for m in (l, l + 1)
                 for a, b in ((k, i), (k + 1, i), (k + 1, i + 1), (k, i + 1))]
            blocks.append((q, (nr, nc, n), f"{12 if k else 1} 1 {g:.8g}"))
for l, (z, radii) in enumerate(levels):
    for k, r in enumerate(radii):
        for i in range(4):
            a = ang[i] + math.pi/4
            b = r if k else 0.85*r            # flatter core, for better corner cells
            arcs.append((V(l, k, i), V(l, k, i + 1), b*math.cos(a), b*math.sin(a), z))
substratum.append([V(0, 0, i) for i in range(4)])
inlet.append([V(2, 0, i) for i in range(4)])
for i in range(4):
    for k in (0, 1):
        substratum.append([V(0, k, i), V(0, k + 1, i), V(0, k + 1, i + 1), V(0, k, i + 1)])
    inlet.append([V(2, 0, i), V(2, 1, i), V(2, 1, i + 1), V(2, 0, i + 1)])
    wall.append([V(1, 1, i), V(1, 2, i), V(1, 2, i + 1), V(1, 1, i + 1)])
    wall.append([V(1, 1, i), V(2, 1, i), V(2, 1, i + 1), V(1, 1, i + 1)])
    outlet.append([V(0, 2, i), V(1, 2, i), V(1, 2, i + 1), V(0, 2, i + 1)])

faces = lambda f: " ".join("(%d %d %d %d)" % tuple(q) for q in f)
with open("system/blockMeshDict", "w") as f:
    f.write("FoamFile\n{\n  version 2.0; format ascii; class dictionary; object blockMeshDict;\n}\n"
            "scale 1e-3;\nvertices\n(\n"
            + "".join("    (%.10g %.10g %.10g)\n" % v for v in verts) + ");\nblocks\n(\n")
    for q, n, g in blocks:
        g = g if isinstance(g, str) else f"1 1 {g:.8g}"
        f.write("    hex (%s) (%d %d %d) simpleGrading (%s)\n" % (" ".join(map(str, q)), *n, g))
    f.write(");\nedges\n(\n" + "".join("    arc %d %d (%.10g %.10g %.10g)\n" % a for a in arcs)
            + f""");
boundary
(
    inlet      {{ type patch; faces ({faces(inlet)}); }}
    outlet     {{ type patch; faces ({faces(outlet)}); }}
    substratum {{ type wall;  faces ({faces(substratum)}); }}
    wall       {{ type wall;  faces ({faces(wall)}); }}
);
""")
print("cells:", sum(a*b*c for _, (a, b, c), _ in blocks), " expansion per cell: %.4f" % ratio)
