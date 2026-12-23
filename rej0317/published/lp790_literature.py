#!/usr/bin/env python3
"""Digitise what the LP 790-29 check needs from two papers.

1. Berdyugin et al. 2022, A&A 657, A105, Fig. 1 (PDF page 2): the B'V'R' passbands of DIPol-UF. The page is drawn at 200 dpi and
   the coloured curves are traced. Solid curves: filters and dichroics; dashed: times the detector efficiency (used).
2. Schmidt et al. 1995, ApJ 443, 274, Fig. 2 (page 2 of the ADS scan): V of LP 790-29 with SPOL, 1994 May 7-8. The page is drawn
   at 600 dpi; in every column the dark run closest to that of the previous column is followed.
The axes are calibrated on tick marks at fixed pixel positions; the script stops if they are not where it expects them.

usage: python lp790_literature.py BERDYUGIN2022.pdf SCHMIDT1995.pdf OUT_DIR
Outputs: dipol_passbands.dat, s95_vi_digitized.dat (V/I in %, IAU sign). Needs pdftoppm (poppler), pillow, scipy.
"""
import glob
import os
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image
from scipy.ndimage import median_filter

Image.MAX_IMAGE_PIXELS = None
BE22, S95, OUT = sys.argv[1:]
os.makedirs(OUT, exist_ok=True)
tmp = tempfile.mkdtemp()


def page(pdf, dpi, mode):
    subprocess.run(['pdftoppm', '-r', str(dpi), '-f', '2', '-l', '2', mode, pdf, tmp + '/p%d' % dpi], check=True)
    return Image.open(glob.glob(tmp + '/p%d*' % dpi)[0])


def near(found, wanted, tol):
    assert all(np.min(np.abs(np.array(found) - t)) <= tol for t in wanted), 'axis ticks not found: %s' % list(found)


# ---- DIPol-UF: x 400 nm at column 972, 50 nm per 80.8 px; y 0 % at row 800, 6.45 px per %
img = np.asarray(page(BE22, 200, '-png').convert('RGB')).astype(float) / 255
s = img.sum(2)
near(np.where((s[790:799, 892:1538] < 1.5).sum(0) >= 6)[0] + 892, (972, 1053, 1133, 1295, 1376), 1)
near([y for y in range(150, 830) if (s[y, 893:906] < 1.5).sum() >= 6], (284, 413, 542, 671, 800), 1)
X = np.arange(895, 1535); lam = 4000 + (X - 972) * 500 / 80.8
r, g, b = img[..., 0], img[..., 1], img[..., 2]
cols = [lam]
for m in ((b > .55) & (r < .45) & (g < .45), (g > .55) & (r < .45) & (b < .45), (r > .55) & (g < .45) & (b < .45)):
    up, lo = np.full(len(X), np.nan), np.full(len(X), np.nan)
    for j, x in enumerate(X):
        yy = np.where(m[157:799, x])[0] + 157
        if len(yy):
            up[j] = yy.min(); gaps = np.where(np.diff(yy) > 2)[0]
            if len(gaps):                                      # the dashed curve below the solid one
                lo[j] = yy[gaps[-1] + 1:].mean()
    solid = np.where(np.isfinite(up), (800 - up) / 645, 0.0)
    q = (800 - lo) / 645 / np.where(solid > 0, solid, np.nan); good = np.isfinite(q) & (solid > 0.5)
    cols += [solid, solid * np.interp(np.arange(len(X)), np.where(good)[0], median_filter(q[good], 15, mode='nearest'))]
np.savetxt(OUT + '/dipol_passbands.dat', np.array(cols).T, fmt='%.4f',
           header="wave_A B'_solid B'_dashed V'_solid V'_dashed R'_solid R'_dashed (fractions; Berdyugin et al. 2022, Fig. 1)")

# ---- SPOL: x 4500 A at column 3011, 7000 A at 4200; V 0 at row 3972, 56.5 px per %
im = np.asarray(page(S95, 600, '-gray')) < 128
group = lambda t: [int(round(np.mean(q))) for q in np.split(np.array(t), np.where(np.diff(t) > 2)[0] + 1)]
near(group(np.where(im[5620:5662, 2845:4432].sum(0) >= 38)[0] + 2845), (3011, 3249, 3487, 3725, 3961, 4200), 2)
near(group([y for y in range(3412, 5665) if im[y, 4395:4432].sum() >= 33]), (3972, 4541, 5105), 2)
XS, prev, vs = np.arange(4392, 2890, -1), None, []
for x in XS:                                                   # from the red end, where no other curve is near
    yy = np.where(im[3452:4300, x])[0] + 3452
    yy = yy[(yy < 3968) | (yy > 3976)]                         # without the dashed zero line
    if len(yy) == 0:
        vs.append(np.nan); continue
    mids = np.array([0.5 * (q.min() + q.max()) for q in np.split(yy, np.where(np.diff(yy) > 12)[0] + 1)])
    k = 0 if prev is None else int(np.argmin(np.abs(mids - prev)))
    if prev is not None and abs(mids[k] - prev) > 120:
        vs.append(np.nan); continue
    prev = mids[k]; vs.append(prev)
w = 4500 + (XS - 3011) * 2500 / (4200 - 3011); v = (3972 - np.array(vs)) / 56.5; o = np.argsort(w)
np.savetxt(OUT + '/s95_vi_digitized.dat', np.c_[w[o], v[o]], fmt='%.1f %.3f',
           header='Schmidt et al. 1995, Fig. 2: LP 790-29, SPOL, 1994 May 7-8: wave_A  V/I (%), IAU sign')
