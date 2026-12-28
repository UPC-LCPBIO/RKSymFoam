"""Friction factor of the curved pipe, against Ito's laminar correlation.

    Ito, H. (1959). Friction factors for turbulent flow in curved pipes.
    Journal of Basic Engineering, 81, 123-134.

        f_c/f_s = 21.5 De / (1.56 + log10 De)^5.73,     13.5 < De < 2000

with De = Re sqrt(d/D), d the pipe diameter and D the coil diameter, i.e.
De = Re/sqrt(R0); f is the Fanning friction factor and f_s = 16/Re.

CAVEAT: Ito's correlation is a function of the Dean number alone. Canton, Orlu
& Schlatter (2017, Int. J. Heat Fluid Flow 66, 95-107) show that beyond very low
curvature no flow feature, the friction factor included, scales on De alone, and
that predicting f from De alone carries 17-340% uncertainty. This case has
delta = 1/5.7 = 0.175, which is strongly curved, so Ito is a sanity band here and
not a validation standard. Usage: compare.py [caseDir].
"""
import json
import math
import re
import sys

case = sys.argv[1] if len(sys.argv) > 1 else '.'
J = json.load(open(case + '/case.json'))
R, Rb, Li, Um, Re, De = J['R'], J['Rb'], J['Li'], J['Um'], J['Re'], J['De']

num = r'\(([-+\d.eE]+) ([-+\d.eE]+) ([-+\d.eE]+)\)'


def lastTime(d):
    ts = [t for t in __import__('os').listdir(d)
          if re.fullmatch(r'\d+(\.\d+)?', t) and float(t) > 0]
    return max(ts, key=float) if ts else None


def listBody(path):
    t = open(path).read()
    m = re.search(r'\n(\d+)\s*\n\(\s*\n?(.*?)\n\)', t, re.S)
    return m.group(2) if m else ''


def readScalar(path):
    return [float(x) for x in listBody(path).split()]


def readVector(path):
    return [tuple(map(float, g)) for g in re.findall(num, listBody(path))]


# Mesh: cell centres as the mean of their face centres
pts = [tuple(map(float, g)) for g in
       re.findall(num, open(case + '/constant/polyMesh/points').read())]
faces = [list(map(int, g.split())) for g in
         re.findall(r'\d+\(([\d ]+)\)', open(case + '/constant/polyMesh/faces').read())]
own = [int(m) for m in re.findall(r'^(\d+)$',
       open(case + '/constant/polyMesh/owner').read().split('(', 1)[1], re.M)]
nei = [int(m) for m in re.findall(r'^(\d+)$',
       open(case + '/constant/polyMesh/neighbour').read().split('(', 1)[1], re.M)]
nCells = max(own) + 1
acc = [[0.0, 0.0, 0.0] for _ in range(nCells)]
cnt = [0]*nCells
for i, f in enumerate(faces):
    fc = [sum(pts[n][k] for n in f)/len(f) for k in range(3)]
    for c in [own[i]] + ([nei[i]] if i < len(nei) else []):
        cnt[c] += 1
        for k in range(3):
            acc[c][k] += fc[k]
C = [[a/n for a in v] for v, n in zip(acc, cnt)]

t = lastTime(case)
if t is None:
    sys.exit('no time directory written')
p = readScalar('%s/%s/p' % (case, t))
U = readVector('%s/%s/U' % (case, t))

# Arc angle and local radius of every cell
cells = []
for (x, y, z), pv, uv in zip(C, p, U):
    th = math.atan2(x - Li, y + Rb) % (2*math.pi)   # atan2 wraps past 180 deg
    rho = math.hypot(x - Li, y + Rb)
    r = math.hypot(rho - Rb, z)
    cells.append((th, r, rho - Rb, pv, uv))

FIT = (math.radians(120), math.radians(220))     # fully developed window


def sections(th0, th1, nbin=20):
    """Mean kinematic pressure per angular bin, over cells inside the pipe."""
    w = (th1 - th0)/nbin
    tot, cnt_ = [0.0]*nbin, [0]*nbin
    for th, r, _, pv, _ in cells:
        if r <= R and th0 <= th < th1:
            k = min(int((th - th0)/w), nbin - 1)
            tot[k] += pv
            cnt_[k] += 1
    return [(th0 + (k + 0.5)*w, tot[k]/cnt_[k], cnt_[k])
            for k in range(nbin) if cnt_[k]]


def slope(pts):
    """Least-squares d(p)/ds against arc length, and the relative residual."""
    n = len(pts)
    xs = [Rb*q[0] for q in pts]
    ys = [q[1] for q in pts]
    mx, my = sum(xs)/n, sum(ys)/n
    sxx = sum((x - mx)**2 for x in xs)
    b = sum((x - mx)*(y - my) for x, y in zip(xs, ys))/sxx
    a = my - b*mx
    res = max(abs(y - (a + b*x)) for x, y in zip(xs, ys))
    return b, res/abs(b*(max(xs) - min(xs)))


pts = sections(*FIT)
dpds, res = slope(pts)
ds = Rb*(FIT[1] - FIT[0])

f = R*(-dpds)/Um**2                      # Fanning, from the wall force balance
fs = 16.0/Re
ito = 21.5*De/(1.56 + math.log10(De))**5.73

print('Re = %g   De = %.1f   delta = %.4f   Um = %.4f m/s' % (Re, De, 1/J['R0'], Um))
print('fit over %d bins, %d-%d deg, %d cells'
      % (len(pts), round(math.degrees(FIT[0])), round(math.degrees(FIT[1])),
         sum(q[2] for q in pts)))
print('d(p/rho)/ds = %.6g m/s^2 over %.6g m of arc, max fit residual %.2g of the drop'
      % (dpds, ds, res))
print('')
print('Fanning f (curved)   = %.6g' % f)
print('Fanning f (straight) = %.6g   (16/Re)' % fs)
print('f_c/f_s  computed    = %.4f' % (f/fs))
print('f_c/f_s  Ito (1959)  = %.4f   [De-only; see the caveat in this file]' % ito)
print('difference           = %+.1f %%' % (100*(f/fs/ito - 1)))

# Window sensitivity
print('\nwindow sensitivity (f_c/f_s):')
for lo, hi in ((110, 200), (120, 220), (130, 210), (150, 230)):
    q = sections(math.radians(lo), math.radians(hi))
    if len(q) > 3:
        b, _ = slope(q)
        print('  %3d-%3d deg : %.4f' % (lo, hi, R*(-b)/Um**2/fs))

# Axial-velocity peak displacement, a measure of the secondary flow
print('\n  angle   peak axial U   peak position (r/R, + = outer wall)')
for deg in (5, 30, 60, 90, 150, 210, 240):
    s = [c for c in cells if abs(c[0] - math.radians(deg)) < math.radians(2.5) and c[1] <= R]
    if not s:
        continue
    best = max(s, key=lambda c: math.hypot(c[4][0], c[4][1]))
    print('  %5d   %10.4f     %+6.3f' % (deg, math.hypot(best[4][0], best[4][1]),
                                         best[2]/R))
