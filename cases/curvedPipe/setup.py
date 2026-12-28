"""Mesh and fields for fully developed laminar flow in a curved (toroidal) pipe.

Validation of the secondary (Dean) flow produced by RKSymFoam/RKSymProjFoam in a
curved geometry, which the straight-channel cases do not exercise. A straight
O-grid pipe is meshed with blockMesh and its points are then bent onto a torus
arc, the same construction used by cases/bend90.

The friction factor is measured over the fully developed part of the arc and
compared with Ito's laminar correlation by compare.py.

Usage: setup.py [Re] [level], default Re = 1000, level = 0.7.
"""
import math
import re
import subprocess
import sys

Re = float(sys.argv[1]) if len(sys.argv) > 1 else 1000.0
level = float(sys.argv[2]) if len(sys.argv) > 2 else 0.7

D, R0, nu = 3.95e-3, 5.7, 1.5247e-05      # as cases/bend90
R = D/2
Rb = R0*R                                  # bend radius; curvature delta = 1/R0
Um = Re*nu/D
A = 1.5*math.pi                            # 270 degree arc
Li, Lb, Lo = 1*D, A*Rb, 1*D

nc, nr = round(10*level), round(12*level)
ni, nb, no = round(8*level), round(135*level), round(8*level)

header = ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
          '    class       %s;\n    object      %s;\n}\n\n')

# Straight pipe ---------------------------------------------------------------
a, b = 0.44*R, R/math.sqrt(2)
s = [0, Li, Li + Lb, Li + Lb + Lo]
v, blocks, edges = [], [], []
corners = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
for x in s:
    v += [(x, a*y, a*z) for y, z in corners] + [(x, b*y, b*z) for y, z in corners]
walls, ends = [], [[], []]
mid = [(0, -1), (1, 0), (0, 1), (-1, 0)]
for k, n in enumerate((ni, nb, no)):
    p, q = 8*k, 8*k + 8
    blocks.append((p, p+1, p+2, p+3, q, q+1, q+2, q+3, nc, nc, n, 1))
    for i in range(4):
        j = (i + 1) % 4
        blocks.append((p+4+i, p+4+j, p+j, p+i, q+4+i, q+4+j, q+j, q+i, nc, nr, n, 4))
        walls.append((p+4+i, p+4+j, q+4+j, q+4+i))
for k in range(4):
    for i in range(4):
        edges.append((8*k+4+i, 8*k+4+(i+1) % 4, s[k], R*mid[i][0], R*mid[i][1]))
for e, p in ((0, 0), (1, 24)):
    ends[e].append((p, p+1, p+2, p+3))
    ends[e] += [(p+4+i, p+4+(i+1) % 4, p+(i+1) % 4, p+i) for i in range(4)]


def faces(fs):
    return ' '.join('(%d %d %d %d)' % f for f in fs)


with open('system/blockMeshDict', 'w') as f:
    f.write(header % ('dictionary', 'blockMeshDict') + 'scale 1;\n\nvertices\n(\n')
    f.write('\n'.join('    (%.12g %.12g %.12g)' % p for p in v))
    f.write('\n);\n\nblocks\n(\n' + '\n'.join(
        '    hex (%d %d %d %d %d %d %d %d) (%d %d %d) simpleGrading (1 %g 1)' % h
        for h in blocks))
    f.write('\n);\n\nedges\n(\n' + '\n'.join(
        '    arc %d %d (%.12g %.12g %.12g)' % e for e in edges))
    f.write('\n);\n\nboundary\n(\n    inlet { type patch; faces (%s); }\n'
            '    outlet { type patch; faces (%s); }\n' % tuple(map(faces, ends)))
    f.write('    wall { type wall; faces (%s); }\n' % faces(walls))
    f.write(');\n')

# Transport and time settings -------------------------------------------------
with open('constant/transportProperties', 'w') as f:
    f.write(header % ('dictionary', 'transportProperties'))
    f.write('transportModel  Newtonian;\nnu              %.8g;\n' % nu)

dx = Lb/nb                                  # axial cell size along the arc
dt = 2*dx/Um                                # implicit scheme, axial Courant ~ 2
endTime = 5*(Li + Lb + Lo)/Um               # five flow-throughs
ctrl = open('system/controlDict.template').read()
for key, val in (('DELTAT', '%.6g' % dt), ('ENDTIME', '%.6g' % endTime),
                 ('WRITEINT', '%.6g' % (endTime/2))):
    ctrl = ctrl.replace(key, val)
open('system/controlDict', 'w').write(ctrl)

with open('log.blockMesh', 'w') as log:
    subprocess.run(['blockMesh'], stdout=log, stderr=log, check=True)


# Bend the points onto the torus ----------------------------------------------
def bend(x, y, z):
    """Position and axial direction, from axial and cross-sectional coordinates"""
    if x <= Li:
        return (x, y, z), (1, 0, 0)
    t = min((x - Li)/Rb, A)
    c, d = math.cos(t), math.sin(t)
    pos = (Li + (Rb + y)*d, -Rb + (Rb + y)*c, z)
    if x <= Li + Lb:
        return pos, (c, -d, 0)
    e = x - Li - Lb
    return (pos[0] + e*c, pos[1] - e*d, pos[2]), (c, -d, 0)


num = r'\(([-+\d.e]+) ([-+\d.e]+) ([-+\d.e]+)\)'
text = open('constant/polyMesh/points').read()
points = [tuple(map(float, p)) for p in re.findall(num, text)]
with open('constant/polyMesh/points', 'w') as f:
    f.write(header % ('vectorField', 'points') + '%d\n(\n' % len(points))
    f.write('\n'.join('(%.12g %.12g %.12g)' % bend(*p)[0] for p in points) + '\n)\n')

# Parabolic inlet profile -----------------------------------------------------
polyFaces = [tuple(map(int, m.split())) for m in
             re.findall(r'\d\(([\d ]+)\)', open('constant/polyMesh/faces').read())]
owner = [int(m) for m in re.findall(r'^(\d+)$', open('constant/polyMesh/owner')
         .read().split('(', 1)[1], re.M)]
neighbour = [int(m) for m in re.findall(r'^(\d+)$', open('constant/polyMesh/neighbour')
             .read().split('(', 1)[1], re.M)]
nCells = max(owner) + 1
bound = open('constant/polyMesh/boundary').read()


def patch(name):
    m = re.search(name + r'\s*\{.*?nFaces\s+(\d+);\s*startFace\s+(\d+);', bound, re.S)
    return range(int(m.group(2)), int(m.group(2)) + int(m.group(1)))


def faceCentreArea(f):
    p = [points[i] for i in f]
    m = [sum(c)/len(p) for c in zip(*p)]
    Ar, C = 0.0, [0.0, 0.0]
    for q, r in zip(p, p[1:] + p[:1]):
        t = 0.5*abs((q[1]-m[1])*(r[2]-m[2]) - (q[2]-m[2])*(r[1]-m[1]))
        Ar += t
        C = [C[i] + t*(q[i+1] + r[i+1] + m[i+1])/3 for i in (0, 1)]
    return C[0]/Ar, C[1]/Ar, Ar


def profile(y, z):
    return max(0.0, 2*Um*(1 - (y*y + z*z)/R**2))


inlet = [faceCentreArea(polyFaces[i]) for i in patch('inlet')]
scale = Um*math.pi*R**2/sum(profile(y, z)*Ar for y, z, Ar in inlet)

centre, count = [[0.0]*3 for _ in range(nCells)], [0]*nCells
for i, f in enumerate(polyFaces):
    for c in [owner[i]] + ([neighbour[i]] if i < len(neighbour) else []):
        for n in f:
            count[c] += 1
            for k in range(3):
                centre[c][k] += points[n][k]
cells = []
for c, n in zip(centre, count):
    x, y, z = (t/n for t in c)
    u, e = profile(y, z), bend(x, y, z)[1]
    cells.append('(%.8g %.8g 0)' % (u*e[0], u*e[1]))

with open('0.orig/U', 'w') as f:
    f.write(header % ('volVectorField', 'U') + 'dimensions      [0 1 -1 0 0 0 0];\n\n')
    f.write('internalField nonuniform List<vector>\n%d\n(\n%s\n);\n\n'
            % (nCells, '\n'.join(cells)))
    f.write('boundaryField\n{\n    inlet\n    {\n        type fixedValue;\n'
            '        value nonuniform List<vector>\n%d\n(\n%s\n);\n    }\n' % (
                len(inlet), '\n'.join('(%.10g 0 0)' % (scale*profile(y, z))
                                      for y, z, _ in inlet)))
    f.write('    outlet { type zeroGradient; }\n'
            '    wall { type noSlip; }\n}\n')

with open('case.json', 'w') as f:
    f.write('{"Re": %g, "De": %g, "R": %.8g, "Rb": %.8g, "R0": %g, "delta": %.8g,\n'
            ' "Um": %.8g, "nu": %.8g, "Li": %.8g, "Lb": %.8g, "Lo": %.8g,\n'
            ' "arc": %.8g, "nCells": %d, "level": %g, "dt": %.6g, "endTime": %.6g}\n'
            % (Re, Re/math.sqrt(R0), R, Rb, R0, 1/R0, Um, nu, Li, Lb, Lo,
               A, nCells, level, dt, endTime))

print('Re = %g, De = %.1f, delta = %.4f, Um = %.4f m/s' % (Re, Re/math.sqrt(R0), 1/R0, Um))
print('cells = %d, dt = %.3e s, endTime = %.3e s (%d steps)'
      % (nCells, dt, endTime, round(endTime/dt)))
