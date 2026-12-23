#!/usr/bin/env python3
"""Read the two flux spectra of RE J0317-853 in Ferrario et al. 1997 (MNRAS 292, 205) from the ADS scan.

Fig. 1 top: CTIO 4 m, 1994 January 26, 23 min, 4240-6000 A. Fig. 2 middle: AAT, 1994 October 10, as published, 4000-7200 A.
Both are absolute fluxes. Pages rendered at 300 dpi (pdftoppm -r 300 -f 3 -l 4 -png). In each column of pixels the script takes the
middle of the dark run nearest to the one before. Axes are set by the tick marks; positions are written below.
usage: python ferrario1997_flux.py page3_300dpi.png page4_300dpi.png     writes f97_fig1_ctio_flux.csv, f97_fig2_aat_flux.csv
"""
import sys
import numpy as np
from PIL import Image


def trace(page, x0, x1, top, bottom, start, jump):
    dark = np.array(Image.open(page).convert('L')) < 140
    x, y, last = np.arange(x0, x1), [], start
    for j in x:
        rows = np.where(dark[top:bottom, j])[0] + top
        runs = [(r[0] + r[-1]) / 2 for r in np.split(rows, np.where(np.diff(rows) > 1)[0] + 1)] if len(rows) else []
        best = min(runs, key=lambda r: abs(r - last), default=None)
        if best is None or abs(best - last) > jump: y.append(np.nan); continue
        y.append(best); last = best
    return x, np.array(y)


def save(name, w, f):
    ok = np.isfinite(f)
    np.savetxt(name, np.c_[w, f][ok], fmt='%.2f,%.4e', header='wavelength_A,f_lambda_erg_s_cm2_A', comments='')
    print(name, ok.sum(), 'points')


# Fig. 1: major ticks 4500, 5000, 5500, 6000 A at columns 811, 1185, 1557, 1932; 10, 8, 6, 4 e-15 at rows 329, 483, 635.5, 790
x, y = trace(sys.argv[1], 618, 1930, 262, 900, 290, 25)
save('f97_fig1_ctio_flux.csv', np.polyval(np.polyfit([811, 1185, 1557, 1932], [4500, 5000, 5500, 6000], 1), x),
     np.polyval(np.polyfit([329, 483, 635.5, 790], [10, 8, 6, 4], 1), y) * 1e-15)
# Fig. 2: frame 4000 and 7200 A at columns 637 and 1953; the page is slightly turned: zero at rows 1238.5 (left) and 1233 (right),
# 1e-14 at 888.5 and 881.5
x, y = trace(sys.argv[2], 655, 1950, 752, 1225, 850, 90)
zero, ten = np.interp(x, [637, 1953], [1238.5, 1233]), np.interp(x, [637, 1953], [888.5, 881.5])
save('f97_fig2_aat_flux.csv', np.interp(x, [637, 1953], [4000, 7200]), 1e-14 * (zero - y) / (zero - ten))
