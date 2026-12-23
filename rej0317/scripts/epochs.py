#!/usr/bin/env python
"""V/I of RE J0317-853 in four epochs (1994-2024) at the low-field phase and averaged over the rotation, and band ratios.

usage: epochs.py MSO_FIG8 MSO_FIG2 AAT1994 AAT1996_DIR FORS2_DIR OUT_PNG
  MSO_FIG8, MSO_FIG2   curves digitised from Vennes et al. 2003, Figs. 8 and 2 (csv: phase, wavelength [A], V/I [%])
  AAT1994              curve digitised from Ferrario et al. 1997, Fig. 2 (csv: wavelength [A], V/I as a fraction)
  AAT1996_DIR          eight phase spectra ph00.dat ... ph07.dat (wavelength [A], I, V/I as a fraction)
  FORS2_DIR            reduced set-up directory with *_phasebin0.dat ... 7 (masked_reduce.py)
Low-field phase = maximum of V/I: MSO phase 0.0, and for the others the phase bin with the largest mean V/I over 4300-5700 A.
The epochs share no ephemeris, so the maxima are compared. All curves are smoothed to 25 A FWHM.
"""
import glob, os, sys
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


fig8, fig2, f97, aat, fors, out = sys.argv[1:]
a = np.loadtxt(fig8, delimiter=',', skiprows=1); b = np.loadtxt(fig2, delimiter=',', skiprows=1); c = np.loadtxt(f97, delimiter=',', skiprows=1)
low, avg = {}, {}
low['FORS2 2024'], avg['FORS2 2024'] = bins(glob.glob(os.path.join(fors, '*_phasebin?.dat')), 2)
low['MSO 2000–01'] = smooth(a[a[:, 0] == 0, 1], a[a[:, 0] == 0, 2])
avg['MSO 2000–01'] = np.mean([smooth(b[b[:, 0] == p, 1], b[b[:, 0] == p, 2]) for p in np.unique(b[:, 0])], axis=0)
low['AAT 1996'], avg['AAT 1996'] = bins(glob.glob(os.path.join(aat, 'ph0?.dat')), 2)
avg['AAT 1994'] = smooth(c[:, 0], 100 * c[:, 1])
style = {'FORS2 2024': dict(c=BLUE, lw=2), 'MSO 2000–01': dict(c=AQUA, lw=2), 'AAT 1996': dict(c=ORANGE, lw=2),
         'AAT 1994': dict(c=ORANGE, lw=1.3, ls='--')}
for title, d in (('low-field phase', low), ('phase average', avg)):
    print(title, '(ratio to MSO)', BANDS)
    for n, s in d.items():
        m = lambda q: np.array([q[(grid >= lo) & (grid <= hi)].mean() for lo, hi in BANDS])
        print('  %-12s' % n, np.round(m(s), 1), np.round(m(s) / m(d['MSO 2000–01']), 2))
fig, ax = plt.subplots(1, 2, figsize=(9.6, 4.3))
for x, d, t in ((ax[0], low, 'Low-field phase (maximum of V/I)'), (ax[1], avg, 'Average over the rotation')):
    for n, s in d.items():
        x.plot(grid, s, label=n, **style[n])
    x.axhline(0, c=GREY, lw=.8); x.set_xlabel('wavelength (Å)'); x.set_title(t, loc='left', fontsize=10); x.legend(fontsize=8, loc='upper left')
    x.set_ylim(-0.5, None)
ax[0].set_ylabel('V/I (%)')
fig.tight_layout(); fig.savefig(out, dpi=200)
