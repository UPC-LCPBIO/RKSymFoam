"""Kinetic energy conservation error of the Taylor-Green case.

The case has nu = 0, so the exact solution conserves kinetic energy and any
drift is numerical. Plots abs(E - E0)/E0 against time for every run found in
../validation. Writes results/energyConservation.png.
"""
import os

import matplotlib.pyplot as plt
import numpy as np

runDir = '../validation'
E0 = 0.25                       # analytic mean kinetic energy of the initial field

cases = ['icoFoam', 'RKSymFoam_BackwardEuler', 'RKSymFoam_Kutta',
         'RKSymProjFoam_BackwardEuler', 'RKSymProjFoam_Kutta']
style = {'icoFoam': ('#4C6E8F', '-', 'o'),
         'RKSymFoam_BackwardEuler': ('#8A7E5E', (0, (5, 2)), 's'),
         'RKSymFoam_Kutta': ('#6E8A5E', (0, (1, 1.5)), '^'),
         'RKSymProjFoam_BackwardEuler': ('#C2185B', '-', 'D'),
         'RKSymProjFoam_Kutta': ('#C2185B', (0, (4, 1.5)), 'v')}

fig, ax = plt.subplots(figsize=(7.1, 3.4), constrained_layout=True)
for case in cases:
    path = '%s/%s/postProcessing/kineticEnergy/0/volFieldValue.dat' % (runDir, case)
    if not os.path.exists(path):
        print('skipping %s, no energy data' % case)
        continue
    rows = [r.split() for r in open(path) if not r.startswith('#')]
    d = np.array([(float(p[0]), float(p[1])/2) for p in rows if len(p) == 2])
    rel = np.abs(d[:, 1] - E0)/E0
    colour, dash, mark = style[case]
    focal = case.startswith('RKSymProj')
    ax.plot(d[:, 0], rel, color=colour, ls=dash, marker=mark, markevery=12,
            markersize=3.4, lw=1.7 if focal else 1.1,
            label=case.replace('_', ', '), zorder=3 if focal else 2)
    print('%-30s max abs(E - E0)/E0 = %.3e' % (case, rel.max()))

ax.set_yscale('log')
ax.set_xlabel('Time')
ax.set_ylabel(r'Kinetic energy error  $|E - E_0| / E_0$')
ax.set_ylim(1e-15, 1e-1)
ax.set_yticks([1e-14, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2])
ax.margins(x=0.04)
ax.grid(True, axis='y', lw=0.4, alpha=0.35)
for side in ('top', 'right'):
    ax.spines[side].set_visible(False)
fig.legend(loc='outside lower center', ncols=3, fontsize=8, frameon=False)

os.makedirs('results', exist_ok=True)
fig.savefig('results/energyConservation.png', dpi=400)
print('wrote results/energyConservation.png')
