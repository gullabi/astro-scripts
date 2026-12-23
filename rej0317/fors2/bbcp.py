#!/usr/bin/env python
"""Broadband circular polarisation from a reduced FORS2 PMOS spectrum, as Bagnulo & Landstreet (2027, MNRAS 554, stag2129,
arXiv:2611.06548, Eq. 1): <V/I>_T = int (V/I) I T dlambda / int I T dlambda, T = the FORS filter curves b_HIGH, v_HIGH,
R_SPECIAL, I_BESS (ESO FORS webpages; files *.ascii, wave A and transmission).
Our V/I is in the IAU sign = -1 x ESO pipeline = -1 x Bagnulo & Landstreet, so the table also gives -<V/I> for comparison.
Also DIPol-UF's B', V', R' bands (Berdyugin et al. 2024, A&A, arXiv:2408.03614, Sect. 2: about 1000 A wide, centred on
4450, 5400 and 6400 A, sharp cut-off dichroics) as top hats of 1000 A.
usage: bbcp.py AVERAGE_DAT FILTER_DIR   (AVERAGE_DAT: reduce.py *_average.dat: wave, I, I_err, VI, VI_err, ...)
"""
import glob, json, os, sys
import numpy as np

d = np.loadtxt(sys.argv[1]); w, I, vi, e = d[:, 0], d[:, 1], d[:, 3], d[:, 4]
ok = np.isfinite(vi) & np.isfinite(e) & np.isfinite(I)
out = {}
curves = [(os.path.basename(f).split('+')[0], *np.loadtxt(f, unpack=True))
          for f in sorted(glob.glob(os.path.join(sys.argv[2], '*.ascii')))]
for name, c in (("DIPol_B'", 4450.), ("DIPol_V'", 5400.), ("DIPol_R'", 6400.)):
    wt = np.arange(c - 600., c + 601., 1.)
    curves.append((name, wt, (np.abs(wt - c) <= 500).astype(float)))
for name, wt, t in curves:
    T = np.interp(w, wt, t, left=0, right=0) * ok
    cover = float(np.trapezoid(np.interp(w[ok], wt, t, left=0, right=0), w[ok]) / np.trapezoid(t, wt))
    W = np.where(ok, I, 0) * T
    m = float(np.sum(np.where(ok, vi, 0) * W) / np.sum(W))
    s = float(np.sqrt(np.sum((np.where(ok, e, 0) * W) ** 2)) / np.sum(W))
    out[name] = dict(vi_iau_pct=100 * m, err_pct=100 * s, vi_bl_sign_pct=-100 * m,
                                                   filter_area_covered=cover)
json.dump(out, open('bbcp.json', 'w'), indent=1)
for k, v in out.items():
    print('%-10s V/I(IAU) %+.3f +- %.3f %%   B&L sign %+.3f %%   filter area covered %.2f' % (
        k, v['vi_iau_pct'], v['err_pct'], v['vi_bl_sign_pct'], v['filter_area_covered']))
