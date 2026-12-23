#!/usr/bin/env python3
"""Reduce the raw AAT circular spectropolarimetry of RE J0317-853 (1994 October 10 and 1996 October 16) to beam spectra.

Set-up of both nights: 3.9 m AAT, RGO spectrograph (25 cm camera), Tektronix 1024^2 CCD, rotating superachromatic
quarter-wave plate, calcite block behind the slit. Two apertures (A, B) of the dekker, each split by the calcite in an
ordinary and an extraordinary beam: four spectra per frame. The star is in one aperture, the other holds sky, and the
star was moved between A and B during the night. The plate stood at 95 or 185 deg (opposite signs of V), and in a few
frames at 0 or 90 deg.

Steps, per exposure (1994: one frame = one 300 s exposure; 1996: one file = a cube of 12 exposures, one per 60 s):
 1. background (bias, dark, scattered light): median of the unexposed rows on both sides of each beam, smoothed in wavelength
 2. sum of the beam over +-HW pixels; cosmic rays are pixels more than 6 sigma from the smooth spatial profile, replaced by it
 3. sky: the same beam in the other aperture, scaled by the relative transmission of the apertures (dome flat in 1996;
    1 in 1994, when no dome flat was taken)
 4. wavelengths: Cu-Ar arc, 4th-order polynomial per aperture and beam, Ar and Cu lines in air
 5. time of mid-exposure -> BJD(TDB) -> rotation phase on the Gaia ephemeris (P = 725.72776 s, BJD_TDB 2457918.11198 = 0)
No flat field is applied: in the V/I the pixel response cancels between the plate positions, in I it is in the
standard-star response.

usage: python reduce.py 1994 raw/aat1994 out1994      python reduce.py 1996 raw/aat1996 out1996
writes OUT/beams.npz: wave (rebinned grid), and per exposure o, e (sky-subtracted counts), var,
       sky, plate angle, aperture, phase, bjd, airmass, exposure time, object, run, cycle; OUT/arc.txt (wavelength fit)
"""
import glob
import os
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from scipy.ndimage import median_filter, uniform_filter1d

P_ROT, BJD0 = 725.72776 / 86400, 2457918.11198
SITE = EarthLocation.from_geodetic(149.0661, -31.27704, 1164.0)      # from the FITS headers
STAR = SkyCoord('03h17m16.17s', '-85d32m25.5s')
LINES = np.array([7067.218, 6965.431, 6871.289, 6752.834, 6677.282, 6416.307, 6172.278, 6114.923, 5912.085, 5782.132,
                  5700.240, 5606.733, 5558.702, 5495.874, 5218.202, 5153.235, 5105.541, 5017.163, 4965.080, 4879.864,
                  4806.020, 4764.865, 4726.868, 4657.901, 4609.567, 4579.350, 4545.052, 4510.733, 4481.811, 4426.001,
                  4348.064, 4277.528, 4200.674, 4158.590, 4103.912, 4042.894, 3868.528, 3850.581, 3780.840, 3729.309,
                  3588.441, 3491.536])                                # Ar I, Ar II, Cu I, air (Angstrom)
# skip: 1994 runs 9, 10 (standard star outside the usual aperture positions), 35 (arc with a shifted window);
# 1996 run 1 (test exposure in daylight), 40 (stopped after 5 of 12 exposures, incomplete header)
CFG = {
    '1994': dict(cen={'A': (17.5, 25.5), 'B': (33.8, 41.8)}, hw=3.5, gaps=[(8, 13), (29.4, 29.6), (48, 56)], arcs=[24, 65, 76],
                 anchor=([137, 160, 237, 666, 692, 726, 758, 791, 871, 895], [6752.834, 6677.282, 6416.307, 4965.080, 4879.864,
                                                                          4764.865, 4657.901, 4545.052, 4277.528, 4200.674]),
                 dome=None, grid=(4180, 7120, 3.0), skip=[9, 10, 35]),
    '1996': dict(cen={'A': (11.8, 28.2), 'B': (43.9, 60.1)}, hw=6, gaps=[(1, 4), (19, 21), (35, 37), (51, 53), (68, 76)], arcs=[2, 22, 23, 41],
                 anchor=([5, 32, 90, 356, 511, 542, 604, 636, 696, 792, 803], [7067.218, 6965.431, 6752.834, 5782.132, 5218.202,
                                                                         5105.541, 4879.864, 4764.865, 4545.052, 4200.674, 4158.590]),
                 dome=[47, 48], grid=(3400, 7080, 4.0), skip=[1, 40])}
RN = 4.8                                                              # read noise (header RO_NOISE)


def load(fn, year):
    """list of (space, wavelength) images"""
    d = fits.getdata(fn).astype(float)
    if year == '1994':
        return [d.T]
    return list(d) if d.ndim == 3 else [d]


def beams(im, c):
    """background-subtracted counts of the four beams, and the variance; cosmic rays removed with the spatial profile"""
    y = np.arange(im.shape[0])
    gy, gv = [], []
    for a, b in c['gaps']:
        s = (y >= np.floor(a)) & (y <= np.ceil(b))
        gy.append(0.5 * (a + b)); gv.append(uniform_filter1d(median_filter(np.median(im[s], 0), 9), 31))
    out, var = {}, {}
    for ap in 'AB':
        for k, cen in zip('oe', c['cen'][ap]):
            rows = y[np.abs(y - cen) <= c['hw']]
            bg = interp_bg(rows, gy, gv)
            s = im[rows] - bg
            tot = median_filter(s.sum(0), 25)
            prof = np.array([median_filter(row, 25) for row in s]) / np.maximum(tot, 1)
            f = median_filter(s.sum(0), 5)
            for _ in range(3):                                       # flux from the pixels that are not flagged
                mod = prof * f
                sig = np.sqrt(np.maximum(mod, 0) + np.maximum(bg - 140, 0) + RN ** 2 + (0.08 * np.abs(mod)) ** 2)
                ok = (s - mod) < 6 * sig
                f = np.where(ok, s, 0).sum(0) / np.maximum(np.where(ok, prof, 0).sum(0), 0.2)
            out[ap + k] = np.where(ok, s, mod).sum(0)
            var[ap + k] = np.maximum(out[ap + k], 0) + len(rows) * RN ** 2
    return out, var


def interp_bg(rows, gy, gv):
    gv = np.array(gv)
    out = []
    for r in rows:
        i = int(np.clip(np.searchsorted(gy, r) - 1, 0, len(gy) - 2))
        w = (r - gy[i]) / (gy[i + 1] - gy[i])
        out.append((1 - w) * gv[i] + w * gv[i + 1])
    return np.array(out)


def centroid(s, x):
    i = int(round(x)); i = i - 2 + int(np.argmax(s[i - 2:i + 3])) if 3 <= i < len(s) - 3 else i
    if not 3 <= i < len(s) - 3 or s[i] < 40 or s[i] > 60000:
        return None
    w = s[i - 1:i + 2] - min(s[i - 3], s[i + 3])
    return float((w * np.arange(i - 1, i + 2)).sum() / w.sum()) if w.sum() > 0 else None


def wavesol(raw, c, year, log):
    """per aperture+beam: 4th-order polynomial wavelength(column), mean of the night's arcs"""
    sol = {}
    for r in c['arcs']:
        im = load('%s/RUN%04d.FTS' % (raw, r), year)[0]
        y = np.arange(im.shape[0])
        for ap in 'AB':
            for k, cen in zip('oe', c['cen'][ap]):
                s = im[np.abs(y - cen) <= 2].mean(0); s = s - np.percentile(s, 5)
                p = np.polyfit(c['anchor'][1], c['anchor'][0], 3)
                for it in range(4):
                    xy = [(centroid(s, np.polyval(p, l)), l) for l in LINES]
                    xy = np.array([q for q in xy if q[0] is not None])
                    p = np.polyfit(xy[:, 1], xy[:, 0], 4)
                    res = xy[:, 0] - np.polyval(p, xy[:, 1])
                    g = np.abs(res) < max(3 * 1.4826 * np.median(np.abs(res)), 0.15)
                    p = np.polyfit(xy[g, 1], xy[g, 0], 4)
                q = np.polyfit(xy[g, 0], xy[g, 1], 4)
                rms = np.std(xy[g, 1] - np.polyval(q, xy[g, 0]))
                log.write('run %d %s%s: %d lines, rms %.2f A, wavelength at columns 100, 500, 900: %.1f %.1f %.1f\n'
                          % (r, ap, k, g.sum(), rms, *np.polyval(q, [100, 500, 900])))
                sol.setdefault(ap + k, []).append(q)
    return {k: np.mean(v, 0) for k, v in sol.items()}


def rebin(w, f, edges):
    """flux-conserving rebinning of counts per pixel with pixel centres w (any order)"""
    o = np.argsort(w); w, f = w[o], f[o]
    e = np.concatenate([[1.5 * w[0] - 0.5 * w[1]], 0.5 * (w[1:] + w[:-1]), [1.5 * w[-1] - 0.5 * w[-2]]])
    return np.diff(np.interp(edges, e, np.concatenate([[0], np.cumsum(f)])))


def main():
    year, raw, out = sys.argv[1:4]
    c = CFG[year]; os.makedirs(out, exist_ok=True)
    log = open(out + '/arc.txt', 'w')
    sol = wavesol(raw, c, year, log); log.close()
    lo, hi, dl = c['grid']; edges = np.arange(lo, hi + dl / 2, dl); wave = 0.5 * (edges[1:] + edges[:-1])
    trans = {'o': 1.0, 'e': 1.0}                                      # transmission of aperture A relative to B
    if c['dome']:
        s = {k: 0 for k in ('Ao', 'Ae', 'Bo', 'Be')}
        for r in c['dome']:
            for im in load('%s/RUN%04d.FTS' % (raw, r), year):
                for k, v in beams(im, c)[0].items():
                    s[k] = s[k] + v
        trans = {k: float(np.median(s['A' + k][100:800] / s['B' + k][100:800])) for k in 'oe'}
        print('aperture A/B transmission', trans)
    R = []
    for fn in sorted(glob.glob(raw + '/RUN*.FTS')):
        h = fits.getheader(fn); run = int(os.path.basename(fn)[3:7]); name = h['OBJECT'].strip()
        if run in c['skip'] or name in ('CUAR', 'INTFF', 'DOMFF') or name.startswith('BIAS'):
            continue
        if year == '1996' and name.startswith('RUN_'):
            name = 'REJ0317'                                         # runs 5-21: no name typed in; same pointing and settings
        name = 'REJ0317' if name.startswith(('EUVE J0317', 'REJ0317')) else name
        ims = load(fn, year)
        expt = float(h['EXPOSED']); t0 = Time(h['UTDATE'].strip().replace(':', '-') + 'T' + h['UTSTART'].strip(), scale='utc', location=SITE)
        step = 60. if len(ims) > 1 else 0.                            # one exposure per 60 s (header PERIOD; missing for run 5)
        z0, z1 = float(h['ZDSTART']), float(h['ZDEND'])
        for i, im in enumerate(ims):
            b, v = beams(im, c)
            ap = 'A' if b['Ao'].sum() + b['Ae'].sum() > b['Bo'].sum() + b['Be'].sum() else 'B'
            sk = 'B' if ap == 'A' else 'A'
            row = dict(run=run, cycle=i, obj=name, plate=float(h['POLPLATE']), ap=ap, expt=expt,
                       airmass=1 / np.cos(np.radians(z0 + (z1 - z0) * (i + 0.5) / len(ims))))
            tm = t0 + (step * i + expt / 2) * u.s
            row['bjd'] = (tm.tdb + tm.light_travel_time(STAR)).jd
            row['phase'] = ((row['bjd'] - BJD0) / P_ROT) % 1
            x = np.arange(im.shape[1])
            for k in 'oe':
                f = trans[k] if ap == 'A' else 1 / trans[k]
                w = np.polyval(sol[ap + k], x); ws = np.polyval(sol[sk + k], x)
                sky = rebin(ws, median_filter(b[sk + k], 3), edges) * f
                row[k] = rebin(w, b[ap + k], edges) - sky
                row['sky_' + k] = sky
                row['var_' + k] = rebin(w, v[ap + k], edges) + rebin(ws, v[sk + k], edges)
            R.append(row)
    np.savez_compressed(out + '/beams.npz', wave=wave, **{k: np.array([r[k] for r in R]) for k in R[0]})
    print(len(R), 'exposures;', {n: sum(r['obj'] == n for r in R) for n in sorted({r['obj'] for r in R})})


if __name__ == '__main__':
    main()
