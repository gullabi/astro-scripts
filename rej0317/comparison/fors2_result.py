#!/usr/bin/env python
"""The FORS2 result in one figure: V/I (highest and lowest exposure pair, average) and the flux against Gaia for each slit correction.

usage (in this directory, with the data of this repository): python fors2_result.py      writes ../figures/fors2_result.png
"""
import glob
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'text.color': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.labelcolor': INK, 'legend.frameon': False})


def boxcar(d, col, step=10.):
    e = np.arange(3800, 6601, step); c = (e[1:] + e[:-1]) / 2
    return c, np.array([np.nanmean(d[(d[:, 0] >= a) & (d[:, 0] < a + step), col]) for a in e[:-1]])


pairs = [boxcar(np.loadtxt(f), 3) for f in sorted(glob.glob('../fors2/data/rej0317_pairs/pair*.dat'))]
level = [np.nanmean(v[(w > 4300) & (w < 5700)]) for w, v in pairs]
fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.9))
for (w, v), c, n in ((pairs[int(np.argmax(level))], ORANGE, 'pair with the highest V/I'), (boxcar(np.loadtxt('../fors2/data/rej0317_vi_average.dat'), 3), INK, 'average of the 14 pairs'),
                     (pairs[int(np.argmin(level))], BLUE, 'pair with the lowest V/I')):
    ax[0].plot(w, 100 * v, c=c, lw=1.3, label=n)
    print('%-28s mean V/I 4300-5700 A: %.1f %%' % (n, 100 * np.nanmean(v[(w > 4300) & (w < 5700)])))
ax[0].axhline(0, c=GREY, lw=.8); ax[0].set(xlabel='wavelength (Å)', ylabel='V/I (%)'); ax[0].set_title('Circular polarization', loc='left', fontsize=10)
ax[0].set_ylim(None, 29); ax[0].legend(fontsize=8, loc='upper left')
f, g = np.loadtxt('../fors2/data/rej0317_flux.dat'), np.loadtxt('../gaia/data/xp_re0317.dat')
C = np.arange(3850, 6751, 100.); mean = lambda d, col: np.array([np.nanmean(d[(d[:, 0] > c - 50) & (d[:, 0] < c + 50), col]) for c in C])
for col, ls, n in ((1, '-', 'no slit correction'), (2, '--', 'seeing loss corrected'), (3, ':', 'and refraction')):
    r = mean(f, col) / mean(g, 1); ax[1].plot(C, r / r[(C > 4300) & (C < 6700)].mean(), c=ORANGE, ls=ls, lw=1.8, label=n)
ax[1].axhline(1, c=BLUE, lw=1.5); ax[1].text(6780, 1.008, 'Gaia', color=BLUE, ha='right'); ax[1].set(xlabel='wavelength (Å)', ylabel='FORS2 flux ÷ Gaia flux (mean 1)')
ax[1].set_title('Flux', loc='left', fontsize=10); ax[1].legend(fontsize=8, loc='upper left')
fig.tight_layout(); fig.savefig('../figures/fors2_result.png', dpi=200)
