#!/usr/bin/env python3
"""Does the light lost at the slit change V/I? AAT 1996 test: the star was moved between apertures A and B, which give very different slopes.

In each wavelength band all exposures at 95 and 185 deg are fitted together with one V/I curve against rotation phase (4 harmonics), one
offset per aperture (transmission of the two beams) and one factor r: V/I in B = r x V/I in A. The error comes from 100 bootstrap
draws of whole runs. The colour of the flux is compared in the same way: counts in B / counts in A in the blue and in the red.
usage: python aperture_test.py OUT       reads OUT/beams.npz (from reduce.py 1996), writes OUT/aperture_test.tsv
"""
import sys
import numpy as np
from spectra import basis

out = sys.argv[1]
d = dict(np.load(out + '/beams.npz')); w = d['wave']
tot = (d['o'] + d['e'])[:, (w > 4300) & (w < 6500)].sum(1); star = d['obj'] == 'REJ0317'
m = star & (tot > 0.15 * np.median(tot[star])) & np.isin(d['plate'], (95., 185.))      # same selection as spectra.py
d = {k: v[m] for k, v in d.items() if k != 'wave'}
isa, sg, H = d['ap'] == 'A', np.where(d['plate'] == 95, 1., -1.), basis(d['phase'], 4)


def ratio(q, err, i):
    """r from the exposures i; the curve and r are fitted in turn until r stands still"""
    r, a, W = 1., isa[i], 1 / err[i]
    for _ in range(30):
        X = np.column_stack([a, ~a, H[i] * (sg[i] * np.where(a, 1, r))[:, None]])
        x = sg[i] * (H[i] @ np.linalg.lstsq(X * W[:, None], q[i] * W, rcond=None)[0][2:]); b = ~a
        new = np.linalg.lstsq(np.column_stack([np.ones(b.sum()), x[b]]) * W[b, None], q[i][b] * W[b], rcond=None)[0][1]
        if abs(new - r) < 1e-5:
            break
        r = new
    return new


rng = np.random.default_rng(1)
groups = [[np.flatnonzero(d['run'] == u) for u in np.unique(d['run'][(d['ap'] == a) & (sg == s)])] for a in 'AB' for s in (1, -1)]
draws = [np.concatenate([g[j] for g in groups for j in rng.integers(len(g), size=len(g))]) for _ in range(100)]
rows = []
for lo, hi in [(3800, 4200), (4200, 4600), (4600, 5000), (5000, 5400), (5400, 5800), (5800, 6200), (6200, 6600), (4000, 6500)]:
    s = (w >= lo) & (w < hi); o, e = d['o'][:, s].sum(1), d['e'][:, s].sum(1)
    q, err = (o - e) / (o + e), np.sqrt((d['var_o'] + d['var_e'])[:, s].sum(1)) / (o + e)
    n = (d['o'] + d['e'])[:, s].sum(1)
    rows.append((lo, hi, ratio(q, err, np.arange(len(q))), np.std([ratio(q, err, i) for i in draws]), n[~isa].sum() / n[isa].sum()))
    print('%d-%d A: V/I in B / A = %.3f +- %.3f, counts in B / A = %.2f' % rows[-1])
r, e = np.array([x[2:4] for x in rows[:7]]).T
print('mean of the seven narrow bands: %.3f +- %.3f; colour (red / blue) changes by a factor %.2f' % ((r / e ** 2).sum() / (1 / e ** 2).sum(), (1 / e ** 2).sum() ** -.5, rows[6][4] / rows[0][4]))
np.savetxt(out + '/aperture_test.tsv', rows, fmt='%d\t%d\t%.3f\t%.3f\t%.2f', header='from_A\tto_A\tVI_B/VI_A\terror\tcounts_B/counts_A', comments='')
