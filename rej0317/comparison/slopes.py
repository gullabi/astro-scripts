#!/usr/bin/env python3
"""The flux slope of RE J0317-853 in every data set, against a black body of 33 000 K.

usage (in this directory, with the data of this repository): python slopes.py        writes ../figures/flux_slopes.png
Each spectrum is divided by the same black body and by its own mean ratio to it, in 100 A bins. A flat line at 1 therefore
means "falls as a hot star does". 33 000 K is close to the published temperature (33 800 K, Vennes et al. 2003); from 25 000 to
50 000 K the black body changes by less than the grey band. The slope is that of a straight line through
ln(flux) against ln(wavelength) over 4300-6700 A, the range that all data sets but one cover: the CTIO spectrum ends at 6000 A,
so its slope is over 4300-5980 A, where Gaia has -3.79. The script also prints CTIO / Gaia in absolute flux.
FORS2: the correction of the light lost at the slit is the largest unknown, so three versions are shown.
"""
import csv

import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA, VIOLET, INK, GREY = '#257de0', '#f47230', '#00b894', '#7a4fd0', '#191919', '#666666'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GREY, 'text.color': INK,
                     'xtick.color': GREY, 'ytick.color': GREY, 'axes.labelcolor': INK, 'legend.frameon': False})
LO, HI = 4300., 6700.
EDGES = np.arange(3700., 6901., 100.); C = 0.5 * (EDGES[1:] + EDGES[:-1])
bb = lambda w, T: w ** -5. / np.expm1(1.438777e8 / (w * T))


def slope(w, f, lo=LO, hi=HI):
    m = (w >= lo) & (w <= hi) & np.isfinite(f) & (f > 0)
    return float(np.polyfit(np.log(w[m]), np.log(f[m]), 1)[0])


def ratio(w, f, T=33000.):
    y = np.array([np.nanmean((f / bb(w, T))[(w >= a) & (w < b)]) if ((w >= a) & (w < b)).sum() and w.min() <= a + 10 and w.max() >= b - 10 else np.nan
                  for a, b in zip(EDGES[:-1], EDGES[1:])])
    return y / np.nanmean(y[(C > LO) & (C < HI)])


gaia = np.loadtxt('../gaia/data/xp_re0317.dat')
fors = np.loadtxt('../fors2/data/rej0317_flux.dat')
mso = np.loadtxt('../published/data/v03_fig9_flux.csv', delimiter=',', skiprows=1)
pub = np.loadtxt('../published/data/aat1996_published_lowfield.dat')
aat = {(y, a): np.loadtxt('../aat/data/%s/flux_aperture%s.dat' % (y, a)) for y in ('1996', '1994') for a in 'AB'}
ctio, aat94 = (np.loadtxt('../published/data/f97_%s_flux.csv' % n, delimiter=',', skiprows=1) for n in ('fig1_ctio', 'fig2_aat'))
m0, m5 = mso[mso[:, 0] == 0], mso[mso[:, 0] == 0.5]
S = [('Gaia XP (no slit, mean of many visits)', [('data release 3', gaia[:, 0], gaia[:, 1], BLUE, '-')]),
     ('CTIO 1994 (Ferrario et al. 1997, Fig. 1)', [('as published (to 5980 Å)', ctio[:, 0], ctio[:, 1], VIOLET, '-')]),
     ('FORS2 2024', [('no slit correction', fors[:, 0], fors[:, 1], ORANGE, '-'), ('seeing loss corrected', fors[:, 0], fors[:, 2], ORANGE, '--'),
                     ('and refraction', fors[:, 0], fors[:, 3], ORANGE, ':')]),
     ('Mount Stromlo 2000–01 (Vennes et al. 2003, Fig. 9)', [('low-field phase', m0[:, 1], m0[:, 2], AQUA, '-'), ('opposite phase', m5[:, 1], m5[:, 2], AQUA, '--')]),
     ('AAT 1996', [('published', pub[:, 0], pub[:, 1], GREY, '-'), ('raw, aperture A', *aat['1996', 'A'].T, ORANGE, '-'),
                   ('raw, aperture B', *aat['1996', 'B'].T, ORANGE, '--')]),
     ('AAT 1994', [('published', aat94[:, 0], aat94[:, 1], GREY, '-'), ('raw, aperture A', *aat['1994', 'A'].T, ORANGE, '-'), ('raw, aperture B', *aat['1994', 'B'].T, ORANGE, '--')])]

g = np.linspace(LO, HI, 200)
hot = [slope(g, bb(g, T)) for T in (25000., 33000., 50000.)]
print('black body slopes, 25000, 33000, 50000 K: %.2f %.2f %.2f' % tuple(hot))
fig = plt.figure(figsize=(9.6, 12)); gs = fig.add_gridspec(len(S), 2, width_ratios=[2.5, 1], hspace=0.32, wspace=0.06)
bx = fig.add_subplot(gs[:, 1]); y0, ticks, rows = 0., [], []
for i, (title, cs) in enumerate(S):
    ax = fig.add_subplot(gs[i, 0])
    x = np.arange(3700., 6901., 5.); n = lambda T: bb(x, T) / bb(x, 33000.) / np.mean((bb(x, T) / bb(x, 33000.))[(x > LO) & (x < HI)])
    ax.fill_between(x, n(25000.), n(50000.), color='0.88', lw=0); ax.axhline(1, c=GREY, lw=.8)
    for name, w, f, c, ls in cs:
        s = slope(w, f, hi=min(HI, 5980. if w.max() < 6100 else HI)); ax.plot(C, ratio(w, f), c=c, ls=ls, lw=1.8, label=('%s: %.2f' % (name, s)).replace('-', '\u2212'))
        bx.plot(s, y0, 'o', c=c, ms=7, mfc=c if ls == '-' else 'white', mew=1.8); bx.text(s, y0 - .28, ('%.2f' % s).replace('-', '\u2212'), ha='center', fontsize=8, color=INK)
        ticks.append((y0, name)); rows.append((title, name, s)); y0 += 1
        print('%-52s %-28s %.2f' % (title, name, s))
    ax.set_ylim(.62, 1.62); ax.set_xlim(3700, 6900); ax.set_title(title, loc='left', fontsize=9.5); ax.legend(fontsize=8, loc='upper right', ncol=len(cs), columnspacing=1.2, handlelength=1.8)
    if i < len(S) - 1: ax.set_xticklabels([])
    y0 += .9
ax.set_xlabel('wavelength (Å)'); fig.text(.065, .5, 'flux ÷ black body of 33 000 K (each scaled to a mean of 1)', rotation=90, va='center', ha='center', color=INK)
bx.axvspan(hot[2], hot[0], color='0.88', lw=0); bx.axvline(-4, c=GREY, lw=1, ls=':'); bx.text(-4.03, -1.0, 'limit of any\nblack body', ha='right', va='center', fontsize=8, color=GREY)
bx.text(np.mean([hot[0], hot[2]]), -1.0, 'hot\nstars', ha='center', va='center', fontsize=8, color=GREY)
bx.set_xlim(-5.05, -2.6); bx.set_ylim(y0 - .6, -1.6); bx.set_yticks([]); bx.spines['left'].set_visible(False); bx.set_xlabel('slope, 4300–6700 Å'); bx.set_title('Slopes', loc='left', fontsize=9.5)
fig.savefig('../figures/flux_slopes.png', dpi=170, bbox_inches='tight')
with open('../figures/flux_slopes.tsv', 'w') as fo:
    csv.writer(fo, delimiter='\t', lineterminator='\n').writerows([('data set', 'version', 'slope 4300-6700 A')] + [(a, b, '%.2f' % c) for a, b, c in rows])

band = lambda a, q: np.nanmedian(a[np.abs(a[:, 0] - q) < 40, 1])
q = np.arange(4300, 5951, 150)
print('slope over 4300-5980 A: Gaia %.2f, CTIO %.2f' % (slope(gaia[:, 0], gaia[:, 1], hi=5980.), slope(ctio[:, 0], ctio[:, 1], hi=5980.)))
print('CTIO / Gaia, absolute, 4300-5950 A:', np.round([band(ctio, k) / (band(gaia, k) * 100) for k in q], 2))      # W m-2 nm-1 = 100 erg s-1 cm-2 A-1
print('AAT 1994 as published / Gaia, absolute, 4300-7000 A:', np.round([band(aat94, k) / (band(gaia, k) * 100) for k in range(4300, 7001, 300)], 2))
