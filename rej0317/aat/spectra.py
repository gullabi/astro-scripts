#!/usr/bin/env python3
"""From the beam spectra of reduce.py to the final AAT products of RE J0317-853: V/I, wave-plate test, flux and slope.

V/I. Each exposure gives q = (o - e) / (o + e) = d + s E V/I. d is the unequal transmission of the two beams and s = +1 or
-1 for the plate at 95 or 185 deg, so half the difference of the two plate positions removes d. The sign is IAU (as the
published spectra). E is the efficiency of the plate, E = sin 2(95 deg - a) with a the angle between the plate's zero
mark and the position where the signal vanishes; the published reductions, and the column VI here, take E = 1.
Wave-plate test. A few exposures have the plate at 0 (or 90) deg. The ratio k of their signal to that at 95/185 deg, at the
same rotation phases, is sin 2a / sin 2(95 - a) up to the sign, which gives a and E without any standard star. A plate at the right angle (E = 1)
gives k = 0.985.
Flux. Response from a white dwarf standard of the night (CALSPEC), atmospheric extinction from formulae for the
altitude of the AAT; no correction for light lost at the slit, which turns out to be the problem.

usage: python spectra.py 1996 out1996 CALSPEC_FITS      (Feige 110)
       python spectra.py 1994 out1994 CALSPEC_FITS      (LDS 749B)
writes into the same directory: vi_phase?.dat (1996: 8 rotation phases), vi_average.dat, plate_test.json,
       flux_aperture?.dat, slopes.tsv (one line per run)
"""
import json
import sys

import numpy as np
from astropy.io import fits
from scipy.interpolate import LSQUnivariateSpline

STD = {'1996': 'FEIGE 110', '1994': 'LDS749B'}
SIGN = {'1996': 1, '1994': -1}      # which beam falls on the lower CCD rows differs between the two set-ups
BAND = {'1996': (4000, 6500), '1994': (4300, 6500)}
NH = {'1996': 4, '1994': 1}         # harmonics of the rotation; the 1994 exposures (300 s) smear the higher ones


def basis(ph, k):
    return np.column_stack([np.ones(len(ph))] + [f(2 * np.pi * j * ph) for j in range(1, k + 1) for f in (np.cos, np.sin)])


def efficiency(k):
    """plate angle a and efficiency at 95/185 deg from k = |signal(0 deg) / signal(95 deg)|"""
    r = np.radians(10.)
    th = np.arctan2(k * np.sin(r), k * np.cos(r) - 1)     # th = 2a
    return np.degrees(th) / 2, np.sin(th - r)


def fit(q, err, ph, pl, isa, k, use):
    """q = d(aperture) + s (harmonic series of the phase), from the 95 and 185 deg exposures"""
    X = np.column_stack([isa, ~isa, basis(ph, k) * np.where(pl == 95, 1, -1)[:, None]]).astype(float)
    good = use.copy()
    for _ in range(5):
        c = np.linalg.lstsq(X[good] / err[good, None], q[good] / err[good], rcond=None)[0]
        z = (q - X @ c) / err
        good = use & (np.abs(z) < 4 * np.std(z[good]))
    return c, np.std(z[good])


def plate_test(d, m, band, k):
    s = (d['wave'] >= band[0]) & (d['wave'] <= band[1])
    o, e = d['o'][m][:, s].sum(1), d['e'][m][:, s].sum(1)
    q, err = (o - e) / (o + e), np.sqrt((d['var_o'] + d['var_e'])[m][:, s].sum(1)) / (o + e)
    ph, pl, isa, run = d['phase'][m], d['plate'][m], d['ap'][m] == 'A', d['run'][m]
    ref = np.isin(pl, (95., 185.))
    c, sc = fit(q, err, ph, pl, isa, k, ref)
    x, y, w = basis(ph, k) @ c[2:], q - np.where(isa, c[0], c[1]), 1 / (err * sc) ** 2
    one = lambda t, sg: (float(sg * (w * x * y)[t].sum() / (w * x * x)[t].sum()), float((w * x * x)[t].sum() ** -.5))
    # control: every 95/185 run in turn against the fit of the others; should give 1. Its scatter is the real error per run
    kk = []
    for u in np.unique(run[ref]):
        t = run == u
        cu, _ = fit(q, err, ph, pl, isa, k, ref & ~t)
        xu, yu = (basis(ph, k) @ cu[2:]) * np.where(pl == 95, 1, -1), q - np.where(isa, cu[0], cu[1])
        kk.append(float((w * xu * yu)[t].sum() / (w * xu * xu)[t].sum()))
    out = {'band_A': band, 'control_95_185': dict(mean=float(np.mean(kk)), scatter_per_run=float(np.std(kk)), n_runs=len(kk))}
    for p0, sg in ((0., -1), (90., 1)):
        t = pl == p0
        if t.any():
            v, dv = one(t, sg)
            dv = max(dv, np.std(kk) / len(np.unique(run[t])) ** 0.5)
            a, E = efficiency(v)
            r = [1 / efficiency(z)[1] for z in (v - dv, v + dv)]
            out['plate_%d' % p0] = dict(k=v, k_err=dv, n_exposures=int(t.sum()), axis_deg=float(a), efficiency=float(E),
                                        correction=float(1 / E), correction_range=[float(min(r)), float(max(r))],
                                        per_run={str(u): round(one(t & (run == u), sg)[0], 3) for u in np.unique(run[t])})
    return out


def extinction(lam, h=1.164):
    """mag per airmass at altitude h [km] (Hayes & Latham 1975): Rayleigh, aerosol, and ozone in the visible as a Gaussian"""
    x = lam / 1e4
    n = 0.23465 + 107.6 / (146 - x ** -2.) + 0.93161 / (41 - x ** -2.)
    return (9.4977e-3 * x ** -4. * n ** 2 * np.exp(-h / 7.996) + 0.087 * x ** -0.8 * np.exp(-h / 1.5)
            + 0.035 * np.exp(-0.5 * ((lam - 5950) / 480) ** 2))


def calspec(fn, w, dl):
    """mean flux of the standard in the output bins, air wavelengths"""
    t = fits.getdata(fn, 1)
    vac, f = t['WAVELENGTH'].astype(float), t['FLUX'].astype(float)
    s2 = (1e4 / vac) ** 2
    air = vac / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2))
    c = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(air))])
    return np.diff(np.interp(np.append(w - dl / 2, w[-1] + dl / 2), air, c)) / dl


def slope(w, f, lo, hi=6950):
    g = (w >= lo) & (w <= hi) & (f > 0)
    return float(np.polyfit(np.log(w[g]), np.log(f[g]), 1)[0])


def main():
    year, out, std = sys.argv[1:4]
    d = dict(np.load(out + '/beams.npz')); w, dl = d['wave'], d['wave'][1] - d['wave'][0]
    I = d['o'] + d['e']; s = (w > 4300) & (w < 6500); tot = I[:, s].sum(1)
    star = d['obj'] == 'REJ0317'
    m = star & (tot > 0.15 * np.median(tot[star]))          # drop exposures lost to cloud
    print(year, ': %d of %d exposures used' % (m.sum(), star.sum()))

    # ---- wave-plate test
    B = [BAND[year]] + ([(4000, 4700), (4700, 5300), (5300, 5900), (5900, 6500)] if year == '1996' else [])
    T = [plate_test(d, m, b, NH[year]) for b in B]
    json.dump(T, open(out + '/plate_test.json', 'w'), indent=1)
    print(json.dumps(T[0], indent=1))

    # ---- V/I per pixel: harmonic fit per wavelength bin for the average; 8 phase bins for 1996
    def binned(sel):
        """half the difference of the two plate positions, apertures averaged by weight; q from summed counts"""
        num = den = 0
        for ap in 'AB':
            q, v = {}, {}
            for p in (95., 185.):
                t = sel & (d['ap'] == ap) & (d['plate'] == p)
                if t.sum() < 2:
                    break
                o, e = d['o'][t].sum(0), d['e'][t].sum(0)
                q[p], v[p] = (o - e) / (o + e), (d['var_o'] + d['var_e'])[t].sum(0) / (o + e) ** 2
            if len(q) == 2:
                va = 0.25 * (v[95.] + v[185.]); num = num + 0.5 * (q[95.] - q[185.]) / va; den = den + 1 / va
        return SIGN[year] * num / den, den ** -.5
    head = 'wave_air_A  VI (as measured, plate efficiency taken as 1)  VI_err\nRE J0317-853, AAT %s; IAU sign; V/I as a fraction; ' % year
    if year == '1996':
        P = []
        for j in range(8):
            sel = m & (np.abs((d['phase'] - j / 8 + 0.5) % 1 - 0.5) <= 1 / 16)
            v, e = binned(sel); P.append((v, e))
            np.savetxt('%s/vi_phase%d.dat' % (out, j), np.c_[w, v, e], fmt='%.1f %.5f %.5f', header=head + 'Gaia phase %.3f +- 1/16, %d exposures' % (j / 8, sel.sum()))
        avg, err = np.mean([p[0] for p in P], 0), np.sqrt(np.sum([p[1] ** 2 for p in P], 0)) / 8
        b = (w >= 4300) & (w <= 5700)
        print('mean V/I 4300-5700 A per phase bin (%):', [round(100 * float(p[0][b].mean()), 1) for p in P])
    else:
        t = m & np.isin(d['plate'], (95., 185.))
        q = (d['o'] - d['e']) / I; er = np.sqrt(d['var_o'] + d['var_e']) / I; avg, err = np.zeros(len(w)), np.zeros(len(w))
        X = np.column_stack([d['ap'] == 'A', d['ap'] == 'B', basis(d['phase'], 1) * np.where(d['plate'] == 95, 1, -1)[:, None]]).astype(float)[t]
        for j in range(len(w)):
            W = 1 / er[t, j]; C = np.linalg.inv((X * W[:, None] ** 2).T @ X)
            avg[j] = SIGN[year] * (C @ ((X * W[:, None] ** 2).T @ q[t, j]))[2]; err[j] = C[2, 2] ** .5
    if year == '1996':                                       # exposures one by one, for the figure of the plate test
        b = (w >= 4000) & (w <= 6500); o, e = d['o'][m][:, b].sum(1), d['e'][m][:, b].sum(1); q = (o - e) / (o + e)
        c, _ = fit(q, np.sqrt((d['var_o'] + d['var_e'])[m][:, b].sum(1)) / (o + e), d['phase'][m], d['plate'][m], d['ap'][m] == 'A', 4, np.isin(d['plate'][m], (95., 185.)))
        y = (q - np.where(d['ap'][m] == 'A', c[0], c[1])) * np.where(d['plate'][m] == 95, 1, -1)
        np.savetxt(out + '/signal_4000_6500.dat', np.c_[d['run'][m], d['plate'][m], d['phase'][m], y, basis(d['phase'][m], 4) @ c[2:]], fmt='%d %d %.4f %.5f %.5f',
                   header='run  plate_deg  Gaia_phase  signal (V/I as measured, 4000-6500 A)  fit to the 95 and 185 deg exposures at this phase')
    np.savetxt(out + '/vi_average.dat', np.c_[w, avg, err], fmt='%.1f %.5f %.5f', header=head + 'average over the rotation')
    print('rotation average of V/I, 4300-5700 A: %.2f %%' % (100 * avg[(w >= 4300) & (w <= 5700)].mean()))

    # ---- flux
    k = extinction(w); F = I / d['expt'][:, None] * 10 ** (0.4 * k * d['airmass'][:, None])
    t = (d['obj'] == STD[year]); S = np.log(np.maximum(np.median(F[t], 0), 1e-9) / calspec(std, w, dl))
    g = (w > w[0] + 15) & (w < w[-1] - 15)
    for a, b in ((6850, 6960), (4800, 4920), (4290, 4390), (4060, 4140), (3940, 4000), (3860, 3920), (6500, 6620)):
        g &= ~((w > a) & (w < b))                            # hydrogen lines of the standard, telluric B band
    R = np.exp(LSQUnivariateSpline(w[g], S[g], np.arange(w[0] + 250, w[-1] - 200, 250.))(w)); F = F / R
    lo = 3700 if year == '1996' else 4250
    med = lambda f, c: np.median(f[np.abs(w - c) <= 50])
    rows = []
    for u in np.unique(d['run'][m]):
        t = m & (d['run'] == u); f = F[t].mean(0)
        rows.append((u, d['ap'][t][0], d['plate'][t][0], d['airmass'][t].mean(), slope(w, f, lo), slope(w, f, 4250), med(f, 4300) / med(f, 6800), med(f, 5500)))
    with open(out + '/slopes.tsv', 'w') as fo:
        fo.write('run\taperture\tplate\tairmass\tslope_%d_6950\tslope_4250_6950\tI4300/I6800\tF5500\n' % lo)
        for r in rows:
            fo.write('%d\t%s\t%d\t%.2f\t%.2f\t%.2f\t%.2f\t%.3e\n' % r)
    for ap in 'AB':
        x = np.array([r[4] for r in rows if r[1] == ap]); y = np.array([r[5] for r in rows if r[1] == ap])
        f = F[m & (d['ap'] == ap)].mean(0)
        np.savetxt('%s/flux_aperture%s.dat' % (out, ap), np.c_[w, f], fmt='%.1f %.4e',
                   header='wave_air_A  F_lambda (erg/cm2/s/A; no slit-loss correction): mean of all RE J0317-853 exposures in aperture %s, AAT %s' % (ap, year))
        print('aperture %s: %d runs, slope %d-6950 A: median %.2f, range %.2f to %.2f; 4250-6950 A: median %.2f' % (ap, len(x), lo, np.median(x), x.min(), x.max(), np.median(y)))


if __name__ == '__main__':
    main()
