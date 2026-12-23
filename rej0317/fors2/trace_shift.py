#!/usr/bin/env python
"""Shift of the star along the PMOS slitlet between 3800 and 6800 A, per pair and beam.

Atmospheric dispersion moves the blue image towards the zenith. Its component along the slit shows as a shift of the
star's centroid with wavelength in the rectified frames (mapped_sci_pmos.fits of fors_pmos_science, kept by
reduce.py --keep-work); the component across the slit is what costs light. Expected along-slit shift between 3800 and
6800 A at airmass 2.2: about 2.4" cos(theta), theta = angle between the slit and the vertical (9 px at 0.252"/px for a
slit near the parallactic angle). The two Wollaston beams are split chromatically in opposite directions, so their
mean is the atmospheric part.
usage: trace_shift.py REDUCTION_DIR [-o trace_shift.json]   (REDUCTION_DIR: the cwd of reduce.py --keep-work)
"""
import argparse, glob, json, os
import numpy as np
from astropy.io import fits
from scipy.optimize import curve_fit

PIX = 0.252   # arcsec per binned pixel along the slit


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('red'); ap.add_argument('-o', '--out', default='trace_shift.json')
    a = ap.parse_args()
    w = np.loadtxt(glob.glob(os.path.join(a.red, 'reduced', '*', '*_average.dat'))[0])[:, 0]
    g = lambda y, A, y0, s, b: A * np.exp(-0.5 * ((y - y0) / s) ** 2) + b
    rows = []
    for d in sorted(glob.glob(os.path.join(a.red, 'work', '*', 'sci', 'pair*'))):
        t = fits.getdata(os.path.join(d, 'object_table_sci_pmos.fits'), 1)
        strips = [(r['object_1'], r['position'], r['position'] + r['length']) for r in t if np.isfinite(r['object_1'])]
        sh = []
        for ext in (1, 2):
            im = fits.getdata(os.path.join(d, 'mapped_sci_pmos.fits'), ext)
            if ext == 1:   # the target's two beams = the two strips with the most flux (other slitlets may hold field stars)
                strips = sorted(sorted(strips, key=lambda s: -np.nansum(im[s[1]:s[2]]))[:2], key=lambda s: -s[1])
            for y0, lo, hi in strips:
                if min(y0 - lo, hi - y0) < 15:   # the offset template puts the star near the strip end: profile truncated
                    sh.append(np.nan); continue
                ys = np.arange(lo, hi); c = []
                for lc in (3800., 6800.):
                    p = np.nansum(im[lo:hi][:, np.abs(w - lc) <= 60], 1)
                    c.append(curve_fit(g, ys, p, p0=[p.max(), y0, 5, 0])[0][1])
                sh.append(c[0] - c[1])
        rows.append(dict(pair=os.path.basename(d), shift_px=[None if np.isnan(x) else float(x) for x in sh]))   # [frame a beam U, L, frame b U, L]
    sh = np.array([[np.nan if x is None else x for x in r['shift_px']] for r in rows])
    mb = 0.5 * (sh[:, 0::2] + sh[:, 1::2]).mean(1)          # per pair, NaN where the star sat near the strip end
    ok = np.isfinite(mb)
    out = dict(pairs=rows, note='shift = centroid(3800) - centroid(6800) in px along the slit (NaN: star < 15 px from the '
                                'strip end); mean of the two beams = atmospheric part',
               mean_beams_px={r['pair']: float(x) for r, x in zip(rows, mb) if np.isfinite(x)},
               mean_beams_px_median=float(np.median(mb[ok])), mean_beams_arcsec_median=float(np.median(mb[ok]) * PIX),
               half_beam_difference_px=float(np.nanmedian(0.5 * (sh[:, 0::2] - sh[:, 1::2]))))
    json.dump(out, open(a.out, 'w'), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != 'pairs'}))


if __name__ == '__main__':
    main()
