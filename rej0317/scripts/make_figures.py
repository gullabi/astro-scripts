#!/usr/bin/env python
"""The two figures of the README.

usage: make_figures.py FORS2_FLUX RESOLUTION_JSON XP_DAT PAIR_MAX PAIR_MIN K_300V_JSON K_600B_JSON OUT_DIR
  FORS2_FLUX, RESOLUTION_JSON   fors2_flux.dat of flux_slope.py, resolution.json of masked_resolution.py
  XP_DAT                        xp_re0317.dat of gaia_xp.py
  PAIR_MAX, PAIR_MIN            pairNN.dat of masked_reduce.py nearest to the maximum and the minimum of V/I
  K_300V_JSON, K_600B_JSON      outputs of vi_scale.py -o
"""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from flux_slope import BANDS, refraction

BLUE, ORANGE, INK, GREY = '#257de0', '#f47230', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'text.color': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.labelcolor': INK, 'legend.frameon': False})
flux, reso, xpf, pmax, pmin, k3, k6, out = sys.argv[1:]


def smooth(w, f, width):   # running mean over width [A]
    n = max(int(round(width / np.median(np.diff(w)))), 1); g = np.ones(n); ok = np.isfinite(f)
    return np.convolve(np.where(ok, f, 0), g, 'same') / np.maximum(np.convolve(ok, g, 'same'), 1)


# 1. flux slope: I lambda^4, so a Rayleigh-Jeans spectrum is flat
w, _, Fg = np.loadtxt(flux, unpack=True); fr = json.load(open(reso))['frames']
lam = np.array([BANDS[b] for b in ('blue', 'green', 'red')])
fw = np.median([[f['lsf'][b]['spatial_fwhm_arcsec'] for b in ('blue', 'green', 'red')] for f in fr], axis=0)
p, q = np.polyfit(np.log(lam), np.log(fw), 1)
Fr = Fg / refraction(w, np.mean([f['airmass'] for f in fr]), 79., 4400., lambda x: np.exp(q) * x ** p)[1]
xp = np.loadtxt(xpf)
norm = lambda x, y: y / np.nanmean(y[np.abs(x - 5500) < 100])
fig, ax = plt.subplots(figsize=(7.2, 4.3))
g = np.linspace(3700, 6950, 200)
ax.fill_between(g, (g / 5500) ** (4 - 4.30), (g / 5500) ** (4 - 4.52), color='0.55', alpha=.55, lw=0, label='AAT 1996: power laws of its fitted slopes, −4.30 to −4.52')
ax.axhline(1, c=GREY, lw=1, ls=':', label='Rayleigh–Jeans, slope −4')
m = (xp[:, 0] >= 3700) & (xp[:, 0] <= 6950)
ax.plot(xp[m, 0], norm(xp[:, 0], xp[:, 1] * xp[:, 0] ** 4)[m], c=BLUE, lw=2, label='Gaia DR3 XP, no slit: −3.55')
m = (w >= 3700) & (w <= 6950)
ax.plot(w[m], smooth(w, norm(w, Fg * w ** 4), 30)[m], c=ORANGE, lw=1.6, label='FORS2 2024, seeing slit loss corrected: −3.80')
ax.plot(w[m], smooth(w, norm(w, Fr * w ** 4), 30)[m], c=ORANGE, lw=1.6, ls='--', label='FORS2 2024, differential refraction corrected too: −3.00')
ax.set_xlim(3650, 7000); ax.set_xlabel('wavelength (Å)'); ax.set_ylabel('$I\\,\\lambda^4$, relative to 5500 Å'); ax.legend(fontsize=8, loc='upper left')
ax.set_title('RE J0317−853: the 1996 spectrum falls to the red faster than the others', loc='left', fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(out, 'flux_slope.png'), dpi=200)

# 2. polarization level
fig, ax = plt.subplots(1, 2, figsize=(9.5, 4), gridspec_kw=dict(width_ratios=[1.25, 1]))
for f, c, lab in ((pmax, BLUE, 'near the maximum of V/I'), (pmin, ORANGE, 'near the minimum')):
    d = np.loadtxt(f); m = (d[:, 0] > 3750) & (d[:, 0] < 6550)
    ax[0].plot(d[m, 0], 100 * smooth(d[:, 0], d[:, 3], 15)[m], c=c, lw=1.4, label=lab)
ax[0].axhline(0, c=GREY, lw=.8); ax[0].set_xlabel('wavelength (Å)'); ax[0].set_ylabel('V/I (%)'); ax[0].legend(fontsize=8)
ax[0].set_title('FORS2 2024, two exposure pairs', loc='left', fontsize=10)
for f, c, mk, lab, dx in ((k3, BLUE, 'o', 'grism 300V, 14 pairs', -15), (k6, ORANGE, 's', 'grism 600B, 7 pairs (sky not masked)', 15)):
    r = json.load(open(f)); x = np.mean(r['bands'], axis=1) + dx
    ax[1].errorbar(x, r['k_band'], r['k_band_err'], fmt=mk, c=c, ms=6, lw=1.4, label=lab)
ax[1].axhline(1, c=GREY, lw=1, ls=':'); ax[1].text(3950, 1.02, 'same V/I in both data sets', color=GREY, fontsize=8)
ax[1].set_xlim(3750, 6650); ax[1].set_ylim(0.9, 2.5); ax[1].set_xlabel('wavelength (Å)'); ax[1].set_ylabel('V/I of FORS2 2024 ÷ V/I of AAT 1996'); ax[1].legend(fontsize=8, loc='upper left')
ax[1].set_title('Ratio to AAT 1996 at the same phases', loc='left', fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(out, 'polarization_level.png'), dpi=200)
