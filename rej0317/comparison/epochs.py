#!/usr/bin/env python
"""V/I of RE J0317-853 in four epochs (1994-2024) at the low-field phase and averaged over the rotation, and band ratios.

usage (in this directory, with the data of this repository): python epochs.py
  writes ../figures/polarization_epochs.png and prints the band ratios
Data: FORS2 ../fors2/data; MSO, digitised, ../published/data (Vennes et al. 2003, Figs. 8 and 2); AAT 1996 and 1994, our reduction of the
raw frames, ../aat/data; for the ratios also the published AAT 1996 set. AAT values are as measured, without any correction of the wave plate.
Low-field phase = maximum of V/I: MSO phase 0.0, and for the others the phase bin with the largest mean V/I over 4300-5700 A.
The epochs share no ephemeris, so the maxima are compared. All curves are smoothed to 25 A FWHM.
"""
import glob
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BANDS = [(4300, 4700), (4850, 5150), (5300, 5550), (5600, 5850), (5950, 6100), (6150, 6500)]
BLUE, ORANGE, AQUA, INK, GREY = '#257de0', '#f47230', '#00b894', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'text.color': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.labelcolor': INK, 'legend.frameon': False})
grid = np.arange(4250, 6551, 5.)


def smooth(w, v, fwhm=25.):
    k = np.exp(-0.5 * ((w[None, :] - grid[:, None]) / (fwhm / 2.3548)) ** 2)
    return (k * v).sum(1) / k.sum(1)


def bins(files, col):
    out = []
    for f in sorted(files):
        d = np.loadtxt(f); ok = np.isfinite(d[:, col]) & (d[:, 0] > 4100) & (d[:, 0] < 6600)
        out.append((d[ok, 0], 100 * d[ok, col]))
    best = int(np.argmax([v[(w >= 4300) & (w <= 5700)].mean() for w, v in out])); s = [smooth(*b) for b in out]
    return s[best], np.mean(s, axis=0)


a = np.loadtxt('../published/data/v03_fig8_spectra.csv', delimiter=',', skiprows=1); b = np.loadtxt('../published/data/v03_fig2_spectra.csv', delimiter=',', skiprows=1)
c = np.loadtxt('../aat/data/1994/vi_average.dat')
low, avg = {}, {}
low['FORS2 2024'], avg['FORS2 2024'] = bins(glob.glob('../fors2/data/rej0317_vi_phasebin?.dat'), 2)
low['MSO 2000–01'] = smooth(a[a[:, 0] == 0, 1], a[a[:, 0] == 0, 2])
avg['MSO 2000–01'] = np.mean([smooth(b[b[:, 0] == p, 1], b[b[:, 0] == p, 2]) for p in np.unique(b[:, 0])], axis=0)
low['AAT 1996'], avg['AAT 1996'] = bins(glob.glob('../aat/data/1996/vi_phase?.dat'), 1)
avg['AAT 1994'] = smooth(c[:, 0], 100 * c[:, 1])
style = {'FORS2 2024': dict(c=BLUE, lw=2), 'MSO 2000–01': dict(c=AQUA, lw=2), 'AAT 1996': dict(c=ORANGE, lw=2),
         'AAT 1994': dict(c=ORANGE, lw=1.3, ls='--')}
low['AAT 1996 publ.'], avg['AAT 1996 publ.'] = bins(glob.glob('../published/data/aat1996_published_phase?.dat'), 1)
for title, d in (('low-field phase', low), ('phase average', avg)):
    print(title, '(ratio to MSO)', BANDS)
    for n, s in d.items():
        m = lambda q: np.array([q[(grid >= lo) & (grid <= hi)].mean() for lo, hi in BANDS])
        print('  %-15s' % n, np.round(m(s), 1), np.round(m(s) / m(d['MSO 2000–01']), 2))
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.3))
for x, d, t in ((ax[0], low, 'Low-field phase (maximum of V/I)'), (ax[1], avg, 'Average over the rotation')):
    for n in [n for n in style if n in d]:
        s = d[n]; x.plot(grid, s, label=n, **style[n])
    x.axhline(0, c=GREY, lw=.8); x.set_xlabel('wavelength (Å)'); x.set_title(t, loc='left', fontsize=10); x.legend(fontsize=8, loc='upper left')
    x.set_ylim(-0.5, None)
ax[0].set_ylabel('V/I (%)')
fig.tight_layout(); fig.savefig('../figures/polarization_epochs.png', dpi=200)
