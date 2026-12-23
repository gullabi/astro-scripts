#!/usr/bin/env python3
"""Is the V/I scale of FORS2 right? LP 790-29, observed on the same night as RE J0317-853, against published values.

usage (in this directory, with the data of this repository): python lp790_check.py        writes data/lp790_check.json and prints it
Broad-band instruments measure sum(V) / sum(I) over their band, in photons. So V/I of the FORS2 spectrum is averaged with
weights = photon spectrum of the star (its Gaia XP flux x wavelength) x passband.
  DIPol-UF R'  : Berdyugin et al. 2024, Table 2, mean of three epochs; passband of Berdyugin et al. 2022, Fig. 1
  EFOSC2 R     : Beuermann & Reinsch 2002, Table 1; Bessell R. The band reaches beyond the FORS2 spectrum (7650 A): there V/I is
                 taken constant at its value over 7450-7650 A
  FORS1        : Jordan & Friedrich 2002, in Beuermann & Reinsch 2002, Table 1: 5700-6500 A
  SPOL 1994    : Schmidt et al. 1995, Fig. 2, digitised; plain means over the bands used for RE J0317-853
IAU sign everywhere (positive for this star).
"""
import json

import numpy as np

w, _, _, v, ve, _ = np.loadtxt('data/lp790m29_vi_average.dat', unpack=True)
ok = np.isfinite(v); w, v, ve = w[ok], v[ok], ve[ok]
xw, xf, _ = np.loadtxt('../gaia/data/xp_lp790m29.dat', unpack=True)
red = (w > 7450) & (w < 7650)
grid = np.append(w, np.arange(w[-1] + 3.3, 9500, 3.3))
V, E = np.append(v, np.full(len(grid) - len(w), v[red].mean())), np.append(ve, np.zeros(len(grid) - len(w)))
photons = np.interp(grid, xw, xf * xw)
P = np.loadtxt('../published/data/dipol_passbands.dat')
# Bessell (1990) R, from the SVO filter service (Generic/Bessell.R)
BR = np.array([[5500, 0], [5600, .23], [5700, .74], [5800, .91], [5900, .98], [6000, 1], [6100, .98], [6200, .96], [6300, .93], [6400, .90], [6500, .86],
               [6600, .81], [6700, .78], [6800, .72], [6900, .67], [7000, .61], [7100, .56], [7200, .51], [7300, .46], [7400, .40], [7500, .35], [8000, .14], [8500, .03], [9000, 0]])
T = {"DIPol-UF R' 2022-24": (np.interp(grid, P[:, 0], P[:, 6], left=0, right=0), [9.196, 9.056, 9.219], .08),
     'EFOSC2 R 2000': (np.interp(grid, BR[:, 0], BR[:, 1], left=0, right=0), [9.1], .3),
     'FORS1 5700-6500 A 2000': (((grid >= 5700) & (grid <= 6500)) * 1., [9.5], .3)}
out = {}
for n, (t, pub, e) in T.items():
    k = photons * t; m = (k * V).sum() / k.sum(); p = np.mean(pub); e = e / len(pub) ** .5
    out[n] = dict(fors2_percent=100 * m, fors2_err=100 * np.sqrt((k ** 2 * E ** 2).sum()) / k.sum(), published_percent=float(p),
                  ratio=100 * m / p, ratio_err=100 * m / p * e / p)
    print('%-24s FORS2 %.2f %%, published %.2f %%, ratio %.3f +- %.3f' % (n, 100 * m, p, out[n]['ratio'], out[n]['ratio_err']))
s = np.loadtxt('../published/data/s95_vi_digitized.dat')
for lo, hi in ((5300, 5550), (5600, 5850), (5950, 6100), (6150, 6500)):
    a, b = 100 * v[(w >= lo) & (w < hi)].mean(), np.nanmean(s[(s[:, 0] >= lo) & (s[:, 0] < hi), 1])
    out['SPOL 1994 %d-%d A' % (lo, hi)] = dict(fors2_percent=a, published_percent=b, ratio=a / b)
    print('SPOL 1994 %d-%d A       FORS2 %.2f %%, SPOL %.2f %%, ratio %.2f' % (lo, hi, a, b, a / b))
json.dump(out, open('data/lp790_check.json', 'w'), indent=1)
