"""Mesh, inlet profile and particles for the 90 degree bend of

    Pui, D. Y. H., Romay-Novas, F., & Liu, B. Y. H. (1987). Experimental study of
    particle deposition in bends of circular cross section. Aerosol Science and
    Technology, 7(3), 301-315.

at Re = 1000 and curvature ratio 5.7 (glass tube). Usage: setup.py [level], with
level 1 (default), 2, ... for finer meshes.

A straight pipe is meshed with blockMesh, of which the points are then bent. The
pipe has a wall patch for the inlet section, the bend and the outlet section, as
deposition is only counted in the bend.
"""
import math
import re
import subprocess
import sys

level = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0

# Optional: target size of the first cell at the wall, in micrometres. The default
# keeps the original expansion ratio of 4. The particles here are 7-15 um across,
# so with the default the near-wall cell is larger than the particle it is meant
# to resolve; pass a smaller value to refine the wall layer at fixed cell count.
firstCell = float(sys.argv[2])*1e-6 if len(sys.argv) > 2 else None

D, Um, Rc, nu, rhop, rho = 3.95e-3, 3.86, 5.7, 1.5247e-05, 895.0, 1.2
R = D/2
Rb = Rc*R
Li, Lb, Lo = 3*D, 0.5*math.pi*Rb, 2.5*D
nc, nr = round(12*level), round(14*level)
ni, nb, no = round(28*level), round(70*level), round(22*level)


def expansionFor(firstCellSize, nCells, length):
    """blockMesh expansion ratio (last/first cell) giving this first cell size."""
    def first(ratio):
        k = ratio**(1.0/(nCells - 1))
        return length*(k - 1)/(k**nCells - 1) if abs(k - 1) > 1e-12 else length/nCells
    lo, hi = 1.0, 1e6
    for _ in range(200):
        mid_ = (lo*hi)**0.5
        if first(mid_) > firstCellSize:
            lo = mid_
        else:
            hi = mid_
    return (lo*hi)**0.5


b = R/math.sqrt(2)                          # O-grid inner square half-width
wallGrading = 4.0
if firstCell is not None:
    wallGrading = expansionFor(firstCell, nr, R - b)

nParcels = 3000                             # per Stokes number
stokes = [0.10, 0.17, 0.23, 0.28, 0.33, 0.37, 0.44, 0.57, 0.70, 0.90, 1.12]

header = ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
          '    class       %s;\n    object      %s;\n}\n\n')

# Straight pipe ---------------------------------------------------------------
a = 0.44*R
s = [0, Li, Li + Lb, Li + Lb + Lo]
v, blocks, edges = [], [], []
corners = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
for x in s:
    v += [(x, a*y, a*z) for y, z in corners] + [(x, b*y, b*z) for y, z in corners]
walls, ends = [[], [], []], [[], []]
mid = [(0, -1), (1, 0), (0, 1), (-1, 0)]
for k, n in enumerate((ni, nb, no)):
    p, q = 8*k, 8*k + 8
    blocks.append((p, p+1, p+2, p+3, q, q+1, q+2, q+3, nc, nc, n, 1))
    for i in range(4):
        j = (i + 1) % 4
        blocks.append((p+4+i, p+4+j, p+j, p+i, q+4+i, q+4+j, q+j, q+i, nc, nr, n,
                       wallGrading))
        walls[k].append((p+4+i, p+4+j, q+4+j, q+4+i))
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
    for name, w in zip(('wallInlet', 'bend', 'wallOutlet'), walls):
        f.write('    %s { type wall; faces (%s); }\n' % (name, faces(w)))
    f.write(');\n')

with open('log.blockMesh', 'w') as log:
    subprocess.run(['blockMesh'], stdout=log, stderr=log, check=True)


# Bend the points -------------------------------------------------------------
def bend(x, y, z):
    """Position and axial direction, from axial and cross-sectional coordinates"""
    if x <= Li:
        return (x, y, z), (1, 0, 0)
    if x >= Li + Lb:
        return (Li + Rb + y, -Rb - (x - Li - Lb), z), (0, -1, 0)
    t = (x - Li)/Rb
    c, d = math.cos(t), math.sin(t)
    return (Li + (Rb + y)*d, -Rb + (Rb + y)*c, z), (c, -d, 0)


num = r'\(([-+\d.e]+) ([-+\d.e]+) ([-+\d.e]+)\)'
text = open('constant/polyMesh/points').read()
points = [tuple(map(float, p)) for p in re.findall(num, text)]
with open('constant/polyMesh/points', 'w') as f:
    f.write(header % ('vectorField', 'points') + '%d\n(\n' % len(points))
    f.write('\n'.join('(%.12g %.12g %.12g)' % bend(*p)[0] for p in points) + '\n)\n')

# Parabolic velocity ----------------------------------------------------------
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
    A, C = 0.0, [0.0, 0.0]
    for q, r in zip(p, p[1:] + p[:1]):
        t = 0.5*abs((q[1]-m[1])*(r[2]-m[2]) - (q[2]-m[2])*(r[1]-m[1]))
        A += t
        C = [C[i] + t*(q[i+1] + r[i+1] + m[i+1])/3 for i in (0, 1)]
    return C[0]/A, C[1]/A, A


def profile(y, z):
    return max(0.0, 2*Um*(1 - (y*y + z*z)/R**2))


inlet = [faceCentreArea(polyFaces[i]) for i in patch('inlet')]
scale = Um*math.pi*R**2/sum(profile(y, z)*A for y, z, A in inlet)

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
            '    "(wallInlet|bend|wallOutlet)" { type noSlip; }\n}\n')


# Particles, distributed as the flux of the parabolic profile -----------------
def halton(i, base):
    f, r = 1.0, 0.0
    while i:
        f /= base
        r += f*(i % base)
        i //= base
    return r


pos = []
for i in range(1, nParcels + 1):
    r = R*math.sqrt(1 - math.sqrt(1 - halton(i, 2)))
    t = 2*math.pi*halton(i, 3)
    pos.append((1e-5, r*math.cos(t), r*math.sin(t)))
with open('constant/particlePositions', 'w') as f:
    f.write(header % ('vectorField', 'particlePositions') + '%d\n(\n' % nParcels)
    f.write('\n'.join('(%.8g %.8g %.8g)' % p for p in pos) + '\n)\n')

# St = rhop d^2 Um/(18 mu R), without slip correction
injectors = ''
for St in stokes:
    d = math.sqrt(18*rho*nu*R*St/(rhop*Um))
    injectors += ('''        St%03d
        {
            type            manualInjection;
            massTotal       0;
            parcelBasisType fixed;
            nParticle       1;
            SOI             0.02;
            positionsFile   "particlePositions";
            U0              (%g 0 0);
            sizeDistribution
            {
                type        fixedValue;
                fixedValueDistribution { value %.6g; }
            }
        }
''' % (round(100*St), Um, d))

with open('constant/kinematicCloudProperties', 'w') as f:
    f.write(header % ('dictionary', 'kinematicCloudProperties'))
    f.write(open('constant/kinematicCloudProperties.template').read()
            .replace('INJECTORS\n', injectors).replace('RHOP', '%g' % rhop))
print('cells:', nCells, ' wall patches: wallInlet, bend, wallOutlet')
