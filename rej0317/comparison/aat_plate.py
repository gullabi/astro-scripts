#!/usr/bin/env python3
"""Why V/I from the AAT is too low: the signal at the wave-plate angle 0 deg, and the scaled spectrum against FORS2.

usage (in this directory, with the data of this repository): python aat_plate.py     writes ../figures/aat_plate.png
Left: V/I as measured over 4000-6500 A in every one-minute exposure of 1996 (small dots: 95 and 185 deg; large: 0 deg, sign
reversed). With the plate at the right angle 0 deg would give 0.985 times the curve of 95/185 deg.
Right: V/I averaged over the rotation; the AAT also multiplied by the factor k of vi_scale.py.
"""
import glob
import json

import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'text.color': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.labelcolor': INK, 'legend.frameon': False})
K = json.load(open('data/k_aat1996_raw.json'))['k']
T = json.load(open('../aat/data/1996/plate_test.json'))[0]['plate_0']
run, plate, ph, y, fit = np.loadtxt('../aat/data/1996/signal_4000_6500.dat', unpack=True)
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.1))
a = ax[0]; r = plate != 0; o = np.argsort(ph)
a.plot(ph[r], 100 * y[r], '.', c=BLUE, ms=3, alpha=.45, label='plate at 95° or 185°')
a.plot(ph[o], 100 * fit[o], c=BLUE, lw=1.8)
a.plot(ph[~r], 100 * y[~r], 'o', c=ORANGE, ms=4.5, label='plate at 0°')
a.plot(ph[o], 100 * T['k'] * fit[o], c=ORANGE, lw=1.8, label='%.2f × the blue curve' % T['k'])
a.set_xlabel('rotation phase'); a.set_ylabel('V/I as measured, 4000–6500 Å (%)'); a.set_ylim(-1, 16); a.legend(fontsize=8, loc='upper left')
a.set_title('AAT 1996: a larger signal at 0° than at 95°/185°', loc='left', fontsize=10)
b = ax[1]
f = np.mean([np.loadtxt(x)[:, 2] for x in sorted(glob.glob('../fors2/data/rej0317_vi_phasebin?.dat'))], axis=0); wf = np.loadtxt('../fors2/data/rej0317_vi_phasebin0.dat')[:, 0]
w, v, _ = np.loadtxt('../aat/data/1996/vi_average.dat', unpack=True)


def smooth(x, q, s=25 / 2.3548):
    g = np.arange(3800, 6551, 5.); ok = np.isfinite(q); k = np.exp(-0.5 * ((x[None, ok] - g[:, None]) / s) ** 2); return g, 100 * (k * q[ok]).sum(1) / k.sum(1)


b.plot(*smooth(wf, f), c=BLUE, lw=2, label='FORS2 2024')
g, q = smooth(w, v)
b.plot(g, q, c=ORANGE, lw=1.4, ls='--', label='AAT 1996 as measured'); b.plot(g, K * q, c=ORANGE, lw=1.8, label='AAT 1996 × %.2f' % K)
b.set_xlabel('wavelength (Å)'); b.set_ylabel('V/I (%)'); b.set_ylim(0, 14); b.legend(fontsize=8, loc='upper left')
b.set_title('One factor brings the AAT to FORS2', loc='left', fontsize=10)
fig.tight_layout(); fig.savefig('../figures/aat_plate.png', dpi=180)
