"""Compare the deposited fraction of parcels with the exact solution for
sedimentation from a unidirectional laminar flow in a plane channel.

A particle of negligible inertia entering at height y0 settles at its terminal
velocity Vts and travels with the local fluid velocity u(y), so it reaches the
lower wall after a distance

    x(y0) = (1/Vts) int_0^y0 u(y) dy .

With the parabolic profile of this case the particles entering below

    y* = s* h,   3 s*^2 - 2 s*^3 = kappa = L Vts /(Um h)

deposit within the channel. The parcels are injected uniformly over the inlet,
so the deposited fraction of parcels is s*. Weighted with the mass flux the
deposited fraction is kappa itself, for any unidirectional profile, which is the
classical result of

    Pich, J. (1972). Theory of gravitational deposition of particles from
    laminar flows in channels. Journal of Aerosol Science, 3(5), 351-361.
"""
import re
from math import pi, sqrt

h, L, Um = 0.01, 0.20, 0.02                 # geometry and mean velocity
rhop, g = 1000.0, 9.81                      # particle density and gravity


def value(f, key):
    return float(re.search(key + r'\s+([-\d.e+]+)', open(f).read()).group(1))


rho = value('constant/transportProperties', 'rho')
nu = value('constant/transportProperties', 'nu')
d = value('constant/kinematicCloudProperties', 'value')
mu = rho*nu

# Terminal velocity with the Schiller-Naumann drag of sphereDrag
Vts = 1e-6
for _ in range(200):
    Re = rho*Vts*d/mu
    Vts = (rhop - rho)*pi/6*d**3*g/(3*pi*mu*d*(1 + 0.15*Re**0.687))

kappa = L*Vts/(Um*h)

# Solve 3 s^2 - 2 s^3 = kappa on [0, 1]
lo, hi = 0.0, 1.0
for _ in range(80):
    s = 0.5*(lo + hi)
    lo, hi = (s, hi) if 3*s*s - 2*s**3 < kappa else (lo, s)

log = open('log.RKSymProjFoam').read()
block = re.findall(r'Parcel fate: patch walls(.*?)Parcel fate', log, re.S)[-1]
stick = int(re.search(r'- stick\s+=\s+(\d+)', block).group(1))
added = int(re.findall(r'parcels added\s+=\s+(\d+)', log)[-1])

print('terminal velocity Vts :', Vts)
print('settling parameter    :', kappa)
print('deposited fraction    :', stick/added, '  of', added, 'parcels')
print('exact fraction s*     :', s)
print('relative difference   : %+.2f %%' % (100*(stick/added/s - 1)))
