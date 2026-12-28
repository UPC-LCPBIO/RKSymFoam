"""Deposition efficiency of the bend, against the experiment of

    Pui, D. Y. H., Romay-Novas, F., & Liu, B. Y. H. (1987). Experimental study of
    particle deposition in bends of circular cross section. Aerosol Science and
    Technology, 7(3), 301-315,

Table 2, the runs at Re = 1000 with a glass tube (runs 8 to 21, curvature ratio
5.7). As in the experiment, only the particles deposited in the bend are counted.

Deposited parcels stay in the domain and are inactive, so they are read from the
last time directory and sorted by diameter, which identifies the Stokes number,
and by position, which identifies the section of the pipe.
"""
import math
import os
import re

D, Um, Rc, nu, rhop, rho = 3.95e-3, 3.86, 5.7, 1.5247e-05, 895.0, 1.2
R = D/2
Rb = Rc*R
Li = 3*D

# Table 2, runs 8 to 21: Stokes number and deposition efficiency in per cent
experiment = [
    (0.10, 1.5), (0.17, 3.3), (0.23, 13.3), (0.28, 24.5), (0.33, 31.7),
    (0.37, 37.7), (0.44, 44.6), (0.57, 59.2), (0.70, 69.3), (0.90, 91.3),
    (1.12, 94.8), (1.24, 96.9), (1.46, 94.6), (1.98, 96.9),
]


def field(name, time):
    path = os.path.join(time, 'lagrangian', 'kinematicCloud', name)
    text = open(path).read()
    text = text[text.index('('):]
    if '(' in text[1:text.index(')')]:
        return [tuple(map(float, m.split())) for m in
                re.findall(r'\(([-+\d.e ]+)\)', text)]
    return [float(v) for v in text[1:text.index(')')].split()]


times = sorted((t for t in os.listdir('.') if re.fullmatch(r'[\d.]+(e-?\d+)?', t)),
               key=float)
time = times[-1]

d = field('d', time)
active = field('active', time)
pos = field('positions' if os.path.exists(os.path.join(
    time, 'lagrangian/kinematicCloud/positions')) else 'coordinates', time)

# Every injector releases all the positions of the file
text = open('constant/particlePositions').read()
nInjected = int(re.search(r'\n(\d+)\n\(', text).group(1))

count = {}
for di, (x, y, z), a in zip(d, pos, active):
    key = round(di, 12)
    c = count.setdefault(key, [0, 0])
    if a:
        c[0] += 1                           # still in flight
    elif x >= Li and y >= -Rb:
        c[1] += 1                           # deposited in the bend, which starts
                                            # at x = Li and turns about (Li, -Rb)

print('time %s, %d parcels injected per Stokes number' % (time, nInjected))
print('%7s %9s %12s %12s %11s'
      % ('St', 'bend', 'experiment', 'difference', 'in flight'))

for di in sorted(count):
    St = rhop*di**2*Um/(18*rho*nu*R)
    nFlight, nBend = count[di]
    eta = 100.0*nBend/nInjected
    near = min(experiment, key=lambda e: abs(e[0] - St))
    tag = ('%11.1f %%%11.1f' % (near[1], eta - near[1])
           if abs(near[0] - St) < 0.02 else '%13s%12s' % ('-', '-'))
    print('%7.3f %8.1f %%%s %9.1f %%'
          % (St, eta, tag, 100.0*nFlight/nInjected))

print('\nParticles still in flight have not reached a wall or the outlet: the run'
      '\nis too short if their number is not small.')
