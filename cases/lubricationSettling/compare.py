"""Settling trajectory against the analytic lubrication solution."""
import math
import os
import re
import sys

case = sys.argv[1] if len(sys.argv) > 1 else '.'
d, rhop, rhoc, nu = 1e-5, 895.0, 1.2, 1.5247e-5
a, mu = d/2, rhoc*nu
vt = (rhop - rhoc)*9.81*d**2/(18*mu)

ts = sorted((t for t in os.listdir(case) if re.fullmatch(r'\d+(\.\d+)?', t)), key=float)
traj = []
for t in ts:
    f = os.path.join(case, t, 'lagrangian', 'kinematicCloud', 'positions')
    if not os.path.exists(f):
        continue
    m = re.search(r'\(\s*([^()\s]+)\s+([^()\s]+)\s+([^()\s]+)\s*\)', open(f).read())
    if m:
        traj.append((float(t), float(m.group(2))))
if not traj:
    sys.exit('no particle positions written')

y0 = 200e-6
h0 = y0 - a


def analytic(t):
    """Invert h + a ln h = h0 + a ln h0 - vt t by bisection."""
    C = h0 + a*math.log(h0) - vt*t
    lo, hi = 1e-13, h0
    if lo + a*math.log(lo) - C > 0:
        return lo
    for _ in range(200):
        mid = 0.5*(lo + hi)
        if mid + a*math.log(mid) - C < 0:
            lo = mid
        else:
            hi = mid
    return 0.5*(lo + hi)


print('terminal velocity %.5g m/s, radius %.2f um' % (vt, a*1e6))
print('\n    t (s)     y (um)   analytic (um)   error %')
worst = 0.0
for t, y in traj[::10]:
    ya = analytic(t) + a
    e = 100*(y/ya - 1)
    print('%9.4f %10.3f %13.3f %10.2f' % (t, y*1e6, ya*1e6, e))
for t, y in traj:
    if y > 1.2*a:
        worst = max(worst, abs(100*(y/(analytic(t) + a) - 1)))
print('\nmax error %.2f %% over samples with gap > 0.2a' % worst)
print('final centroid %.3f um, particle radius %.3f um' % (traj[-1][1]*1e6, a*1e6))
