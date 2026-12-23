#!/usr/bin/env python
"""Flux-calibrate the RE J0317-853 FORS2 2024 300V PMOS I with a 300V MOS standard and measure its slope.

usage: flux_slope.py STD_DIR STATIC_DIR FORS_AVERAGE RESOLUTION_JSON [-o OUT] [--acq ACQ_FILES]
                     [--ref-ratio R]
  STD_DIR          output of stdred.py (std_spectrum.dat, std_info.json)
  STATIC_DIR       files/ of the standard's eso_fetch.py download (EXTINCT_TABLE, STD_FLUX_CATALOG, STD_FLUX_TABLE)
  FORS_AVERAGE     *_average.dat of the RE J0317 300V reduction (wave_air_A, I [ADU/s], ...); pairs/ and *_phasebin?.dat
                   beside it are used too
  RESOLUTION_JSON  masked_resolution.py output (per-frame spatial FWHM of the star in three bands, airmass)
  ACQ_FILES        files/ of the acquisition download (B_HIGH through-slit images)
  R                I(3800)/I(6800) of another spectrum; the script then also gives the centring wavelength at which
                   differential refraction alone would turn the FORS2 ratio into R

Method:
  response S = C_std / (F_ref 10^(-0.4 k X_std)); F_ref = the standard's flux in the FORS2 STD_FLUX_CATALOG, smoothed to
  12 A (check: the 50 A STD_FLUX_TABLE); k = EXTINCT_TABLE (Paranal); ln S is fitted by a least-squares cubic spline
  (knots every 200/300/500 A) outside the standard's Balmer lines and the telluric bands.
  F_RE = C_RE / (S 10^(-0.4 k X_RE)), X_RE = mean airmass of the frames; then / T_slit, the fraction of a Gaussian (or
  Moffat beta 3) star of the measured spatial FWHM(lambda) (per frame, power law through the three bands) in the 2.01"
  slitlet, centred; then the across-slit refraction (slit angle to the vertical 68-81 deg from trace_shift.py, centring
  wavelength from the B_HIGH acquisition), as cases.
  Slope = unweighted least-squares slope of ln I vs ln lambda over 3700-6950 A; ratio = median I over 3800 +- 50 A / median
  over 6800 +- 50 A.
Outputs: flux_slope.json, fors2_flux.dat, response.dat, flux_slope.png.
"""
import argparse, glob, json, os
import numpy as np
from astropy.io import fits
from scipy.interpolate import LSQUnivariateSpline
from scipy.ndimage import gaussian_filter1d
from scipy.special import erf

SLIT = 2.01          # arcsec, RE J0317 PMOS slitlet (ESO INS MOS2 WID)
BANDS = {'blue': 4100., 'green': 5000., 'red': 6260.}   # centres of masked_resolution.py's column bands (420-560, 700-850, 1100-1250 px)
LINES = [(6563, 110), (4861, 110), (4340, 90), (4102, 70), (3970, 50), (3889, 35), (3835, 25), (3798, 20), (3770, 15)]
TELL = [(6860, 6935), (7160, 7330), (7590, 7700)]


def slope_ratio(w, I, lo=3700., hi=6950., hw=50., red=6800.):
    m = (w >= lo) & (w <= hi) & np.isfinite(I) & (I > 0)
    p = np.polyfit(np.log(w[m]), np.log(I[m]), 1)[0]
    r = np.nanmedian(I[np.abs(w - 3800) <= hw]) / np.nanmedian(I[np.abs(w - red) <= hw])
    return float(p), float(r)


def ref_flux(static):
    """EG21 from the FORS2 STD_FLUX_CATALOG (wave in nm) and the 50 A STD_FLUX_TABLE (1e-16 cgs)."""
    cat = glob.glob(os.path.join(static, '*.fits'))
    hd = {fits.getheader(f).get('HIERARCH ESO PRO CATG'): f for f in cat}
    c = fits.open(hd['STD_FLUX_CATALOG'])
    ext = [int(r[0]) for r in c[1].data if str(r[1]).strip() == 'EG21'][0]
    w = c[ext].data['WAVE'] * 10.; f = c[ext].data['FLUX']
    t = fits.open(hd['STD_FLUX_TABLE']); assert t[0].header['HIERARCH ESO OBS TARG NAME'].strip() == 'EG21'
    e = fits.open(hd['EXTINCT_TABLE'])[1].data
    return (w, f), (t[1].data['WAVE'], t[1].data['FLUX'] * 1e-16), (e['WAVE'], e['EXTINCTION'])


def mask_std(w):
    m = np.ones(w.size, bool)
    for c, h in LINES:
        m &= np.abs(w - c) > h
    for a, b in TELL:
        m &= (w < a) | (w > b)
    return m


def response(wc, C, ref, ext, X, dk, fwhm=12.):
    wr, fr = ref
    step = np.median(np.diff(wr))
    frs = gaussian_filter1d(fr, fwhm / 2.355 / step)
    F = np.interp(wc, wr, frs)
    k = np.interp(wc, *ext)
    S = C / (F * 10 ** (-0.4 * k * X))
    m = mask_std(wc) & (wc > 3450) & (wc < 7300) & (S > 0)
    knots = np.arange(wc[m][0] + dk, wc[m][-1] - dk / 2, dk)
    knots = knots[[np.any(np.abs(wc[m] - q) < dk / 2) for q in knots]]
    sp = LSQUnivariateSpline(wc[m], np.log(S[m]), knots, k=3)
    return sp, S, m


def response_binned(wc, C, table, ext, X, dk):
    """check: counts integrated in the table's 50 A bins / tabulated flux, same spline."""
    wt, ft = table
    Cb = np.array([np.mean(C[np.abs(wc - q) <= 25]) if np.any(np.abs(wc - q) <= 25) else np.nan for q in wt])
    S = Cb / (ft * 10 ** (-0.4 * np.interp(wt, *ext) * X))
    m = np.isfinite(S) & mask_std(wt) & (wt > 3450) & (wt < 7300)
    knots = np.arange(wt[m][0] + dk, wt[m][-1] - dk / 2, dk)
    return LSQUnivariateSpline(wt[m], np.log(S[m]), knots, k=3)


def slit_throughput(res, w, prof='gauss'):
    """mean over frames of the fraction of the star in the slitlet, centred; FWHM(lambda) = power law through the bands."""
    xs = np.linspace(-40, 40, 8001)
    T = []
    for fr in res['frames']:
        lf = fr['lsf']
        lam = np.array([BANDS[b] for b in ('blue', 'green', 'red')])
        fw = np.array([lf[b]['spatial_fwhm_arcsec'] for b in ('blue', 'green', 'red')])
        a, b = np.polyfit(np.log(lam), np.log(fw), 1)
        fwl = np.exp(b) * w ** a
        if prof == 'gauss':
            s = fwl / 2.355
            T.append(erf(SLIT / 2 / (np.sqrt(2) * s)))
        else:   # circular Moffat beta 3: its marginal across the slit is (1 + x^2/alpha^2)^-(beta - 1/2)
            beta = 3.
            fg = np.linspace(fwl.min(), fwl.max(), 50)
            al = fg / (2 * np.sqrt(2 ** (1 / beta) - 1))
            mx = (1 + xs[None, :] ** 2 / al[:, None] ** 2) ** -(beta - 0.5)
            frac = mx[:, np.abs(xs) <= SLIT / 2].sum(1) / mx.sum(1)
            T.append(np.interp(fwl, fg, frac))
    return np.mean(T, axis=0)


def n_air(lam, P=744., Tc=13.):
    """refractive index - 1 (Filippenko 1982, PASP 94, 715, without water vapour); P in hPa."""
    s2 = (1e4 / lam) ** 2
    n0 = (64.328 + 29498.1 / (146 - s2) + 255.4 / (41 - s2)) * 1e-6
    Pm = P * 0.750062
    return n0 * Pm * (1 + (1.049 - 0.0157 * Tc) * 1e-6 * Pm) / (720.883 * (1 + 0.003661 * Tc))


def refraction(w, X, angle_deg, lam0, fwhm_fn):
    """across-slit offset of the star relative to lam0 for a slit at angle_deg from the vertical, and the throughput it
    leaves for a Gaussian star (FWHM fwhm_fn(w)) in the slitlet, divided by the centred throughput."""
    z = np.arccos(1 / X)
    d = (n_air(w) - n_air(lam0)) * np.tan(z) * 206265. * np.sin(np.radians(angle_deg))
    s = fwhm_fn(w) / 2.355
    Toff = 0.5 * (erf((SLIT / 2 - d) / (np.sqrt(2) * s)) + erf((SLIT / 2 + d) / (np.sqrt(2) * s)))
    return d, Toff / erf(SLIT / 2 / (np.sqrt(2) * s))


def through_slit(acq, chip='Norma III', fwhm_px=13.7, scale=0.25):
    """across-slit position of the star in the B_HIGH through-slit acquisition images (files/ of an eso_fetch import):
    slit edges at half the plateau, star centre from a Gaussian of fixed FWHM (the blue-band seeing of the science frames,
    3.46" = 13.7 px) fitted to the inner slit pixels; offset = star centre - slit centre."""
    from scipy.optimize import curve_fit
    from scipy.ndimage import gaussian_filter
    import subprocess, io
    res = {}
    for f in sorted(glob.glob(os.path.join(acq, '*.fits*'))):
        raw = subprocess.run(['gzip', '-dc', f], capture_output=True).stdout if f.endswith('.Z') else open(f, 'rb').read()
        hd = fits.open(io.BytesIO(raw)); h = hd[0].header
        if h.get('HIERARCH ESO DPR TYPE') != 'SLIT' or h.get('HIERARCH ESO DET CHIP1 ID') != chip:
            continue
        d = hd[0].data.astype(float); d -= np.median(d)
        s = gaussian_filter(d, 3); s[:, :30] = 0; s[:, -30:] = 0
        y, x = np.unravel_index(np.argmax(s), s.shape)
        prof = np.median(d[y - 27:y + 28, x - 20:x + 21], 0) * 55
        xs = np.arange(x - 20, x + 21)
        top = np.median(prof[prof > 0.5 * prof.max()])
        i = np.where(prof > 0.5 * top)[0]; l, r = i[0], i[-1]
        el = xs[l] - (prof[l] - 0.5 * top) / max(prof[l] - prof[l - 1], 1)   # half-plateau crossings, linear interpolation
        er = xs[r] + (prof[r] - 0.5 * top) / max(prof[r] - prof[r + 1], 1)
        inner = slice(l + 2, r - 1)
        sg = fwhm_px / 2.355
        q, cv = curve_fit(lambda u, A, c: A * np.exp(-0.5 * ((u - c) / sg) ** 2), xs[inner], prof[inner], p0=[top, 0.5 * (el + er)])
        res[os.path.basename(f)] = dict(slit_px=[float(el), float(er)], width_arcsec=float((er - el) * scale),
                                        star_px=float(q[0 + 1]), offset_arcsec=float((q[1] - 0.5 * (el + er)) * scale),
                                        offset_err_arcsec=float(np.sqrt(cv[1, 1]) * scale), filter=h.get('HIERARCH ESO INS FILT1 NAME'),
                                        airmass=h.get('HIERARCH ESO TEL AIRM START'), profile=[float(v) for v in prof])
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('std'); ap.add_argument('static'); ap.add_argument('fors'); ap.add_argument('res')
    ap.add_argument('-o', '--out', default='.')
    ap.add_argument('--acq', help="files/ of the acquisition download (eso_fetch.py --cat ACQUISITION): through-slit images")
    ap.add_argument('--ref-ratio', type=float, help='I(3800)/I(6800) of another spectrum to compare with')
    a = ap.parse_args()
    info = json.load(open(os.path.join(a.std, 'std_info.json')))
    wc, C = np.loadtxt(os.path.join(a.std, 'std_spectrum.dat'), unpack=True)
    ref, table, ext = ref_flux(a.static)
    res = json.load(open(a.res))
    X_re = float(np.mean([f['airmass'] for f in res['frames']]))
    D = np.loadtxt(a.fors); w, Ic = D[:, 0], D[:, 1]
    out = dict(_meta=dict(std=info, X_re=X_re, n_frames=len(res['frames'])),
               definition='slope: lsq ln I vs ln lambda 3700-6950 A; ratio: median I(3800+-50)/median I(6800+-50)')
    out['rayleigh_jeans_ratio'] = (6800 / 3800) ** 4
    out['X_std'] = info['airmass']; out['X_re'] = X_re
    kfun = lambda q: np.interp(q, *ext)
    out['k_3800_6800'] = [float(kfun(3800)), float(kfun(6800))]
    variants = {}
    Tg = slit_throughput(res, w, 'gauss'); Tm = slit_throughput(res, w, 'moffat')
    base = None
    for dk in (200., 300., 500.):
        sp, S, m = response(wc, C, ref, ext, info['airmass'], dk)
        F = Ic / np.exp(sp(w)) / 10 ** (-0.4 * kfun(w) * X_re)
        if dk == 300.:
            base = (sp, S, m, F)
        for lab, T in (('noslit', 1.), ('slit_gauss', Tg), ('slit_moffat3', Tm)):
            s_, r_ = slope_ratio(w, F / T)
            variants['cat_dk%d_%s' % (dk, lab)] = dict(slope=s_, ratio=r_, slope_3700_6000=slope_ratio(w, F / T, hi=6000.)[0])
    spb = response_binned(wc, C, table, ext, info['airmass'], 300.)
    Fb = Ic / np.exp(spb(w)) / 10 ** (-0.4 * kfun(w) * X_re)
    for lab, T in (('noslit', 1.), ('slit_gauss', Tg)):
        s_, r_ = slope_ratio(w, Fb / T)
        variants['table50_dk300_%s' % lab] = dict(slope=s_, ratio=r_, slope_3700_6000=slope_ratio(w, Fb / T, hi=6000.)[0])
    # extinction: +-10 % in k (the k difference 3800-6800 enters with X_re - X_std)
    sp, S, m, F = base
    for f in (0.9, 1.1):
        Fk = Ic / np.exp(sp(w)) / 10 ** (-0.4 * f * kfun(w) * X_re) * 10 ** (-0.4 * (f - 1) * kfun(w) * info['airmass'])
        s_, r_ = slope_ratio(w, Fk / Tg)
        variants['cat_dk300_slit_gauss_k%.1f' % f] = dict(slope=s_, ratio=r_)
    out['variants'] = variants
    out['slit_throughput_gauss'] = {str(q): float(np.interp(q, w, Tg)) for q in (3800, 5000, 6800)}
    out['slit_throughput_moffat3'] = {str(q): float(np.interp(q, w, Tm)) for q in (3800, 5000, 6800)}
    sp, S, m, F = base
    Fg = F / Tg
    s0, r0 = slope_ratio(w, Fg)
    out['fors2'] = dict(slope=s0, ratio=r0, response='catalogue, knots 300 A', slit='gauss (centred)')
    # per pair (same response; no slit correction): the slit losses vary between pairs, the slope should not if they are grey
    pdir = os.path.join(os.path.dirname(os.path.abspath(a.fors)), 'pairs')
    cal = F / Ic
    out['pairs_noslit'] = {}
    for p in sorted(glob.glob(os.path.join(pdir, 'pair*.dat'))):
        q = np.loadtxt(p)
        s_, r_ = slope_ratio(w, q[:, 1] * cal)
        out['pairs_noslit'][os.path.basename(p)[:-4]] = dict(slope=s_, ratio=r_, I5500=float(np.nanmedian(q[np.abs(w - 5500) < 100, 1])))
    # across-slit refraction. Slit angle from the vertical: |ADA POSANG - PARANG| is 11-22 deg over the sequence if POSANG
    # were the sky PA; the star's shift along the slit (trace_shift.py: 1.4-2.2 px between 3800 and 6800 A, against 9 px
    # for a slit near the parallactic angle) says 68-81 deg (POSANG = -PA). Centring wavelength: the acquisition and
    # through-slit images are B_HIGH (440 nm); +-200 A covers the guide drift.
    lam = np.array([BANDS[b] for b in ('blue', 'green', 'red')])
    fw = np.median([[fr['lsf'][b]['spatial_fwhm_arcsec'] for b in ('blue', 'green', 'red')] for fr in res['frames']], axis=0)
    pa, pb = np.polyfit(np.log(lam), np.log(fw), 1)
    fwf = lambda q: np.exp(pb) * q ** pa
    z = np.arccos(1 / X_re)
    out['refraction_dR_3800_6800_arcsec'] = float((n_air(3800.) - n_air(6800.)) * np.tan(z) * 206265.)
    cases = {}
    for ang in (11., 68., 79., 81.):
        for lam0 in (4200., 4400., 4600., 5500.):
            d, Tr = refraction(w, X_re, ang, lam0, fwf)
            s_, r_ = slope_ratio(w, Fg / Tr)
            cases['angle%d_lam0_%d' % (ang, lam0)] = dict(offset_3800_6800_arcsec=[float(np.interp(q, w, d)) for q in (3800, 6800)],
                                                          slope=s_, ratio=r_)
        # centring wavelength at which the corrected FORS2 ratio would equal --ref-ratio, and the offset at 4400 A it implies
        if a.ref_ratio is None:
            continue
        l0s = np.arange(4000., 6600., 25.)
        rr = np.array([slope_ratio(w, Fg / refraction(w, X_re, ang, l0, fwf)[1])[1] for l0 in l0s])
        hit = np.where(np.diff(np.sign(rr - a.ref_ratio)))[0]
        l0n = float(l0s[hit[0]]) if hit.size else None
        cases['angle%d_lam0_for_ref_ratio' % ang] = dict(
            lam0=l0n, offset_at_4400_arcsec=None if l0n is None else float((n_air(4400.) - n_air(l0n)) * np.tan(z) * 206265. * np.sin(np.radians(ang))))
    out['refraction'] = dict(note='FORS2 (gauss slit correction) further corrected for the across-slit offset of the star, '
                                  'centred at lam0; angle = slit to vertical', cases=cases)
    if a.acq:
        out['through_slit'] = through_slit(a.acq)
    # slopes over the blue and the red half
    out['segments'] = {lab: {'3700-5200': slope_ratio(x, y, hi=5200.)[0], '5400-6950': slope_ratio(x, y, lo=5400.)[0]}
                       for lab, (x, y) in (('fors2_noslit', (w, F)), ('fors2_slit_gauss', (w, Fg)))}
    # rotational phase: FORS2 phase bins (beside FORS_AVERAGE), no slit correction
    out['fors2_phasebins_noslit'] = {f.split('_')[-1][:-4]: dict(zip(('slope', 'ratio'), slope_ratio(w, np.loadtxt(f)[:, 1] * cal)))
                                     for f in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(a.fors)), '*_phasebin?.dat')))}
    # inside the GRISM_TABLE range (3450-6600 A, no second-order overlap): slope 3700-6550, ratio 3800/6500
    out['common_3700_6550'] = {lab: dict(zip(('slope', 'ratio_3800_6500'), slope_ratio(x, y, hi=6550., red=6500.)))
                               for lab, (x, y) in (('fors2_noslit', (w, F)), ('fors2_slit_gauss', (w, Fg)))}
    # second order (no order-sorting filter): its share at lam scales with the first-order counts at lam/2; RE J0317's
    # C(lam/2)/C(lam) relative to EG21's gives the part the EG21 response does not remove
    Cm = lambda x, y, q: np.nanmedian(y[np.abs(x - q) <= 15])
    out['second_order_ratio_re_over_std'] = {str(q): float((Cm(w, Ic, q / 2) / Cm(w, Ic, q)) / (Cm(wc, C, q / 2) / Cm(wc, C, q)))
                                             for q in (6800., 6900., 7000.) if w[-1] >= q and wc[-1] >= q}
    Tr = refraction(w, X_re, 79., 4400., fwf)[1]
    np.savetxt(os.path.join(a.out, 'fors2_flux.dat'), np.c_[w, F, Fg, Fg / Tr], fmt='%.3f %.6e %.6e %.6e',
               header='wave_air_A  relative F_lambda: no slit correction | seeing slit loss corrected | and differential refraction '
                      '(slit 79 deg from the vertical, star centred at 4400 A)')
    np.savetxt(os.path.join(a.out, 'response.dat'), np.c_[wc, S, np.exp(sp(wc)), m], fmt='%.3f %.6e %.6e %d',
               header='wave_air_A S_raw S_spline used')
    json.dump(out, open(os.path.join(a.out, 'flux_slope.json'), 'w'), indent=1)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(3, 1, figsize=(7, 10), gridspec_kw=dict(height_ratios=[1, 2.2, 1.3]))
    ax[0].plot(wc, S / np.exp(sp(wc)), lw=.5, c='0.6', label='EG21 response / its spline (dots: pixels used)')
    ax[0].plot(wc[m], (S / np.exp(sp(wc)))[m], '.', ms=1, c='k')
    ax[0].set_ylim(0.8, 1.2); ax[0].set_xlim(3500, 7200); ax[0].legend(fontsize=7); ax[0].set_ylabel('S / fit')
    n = lambda q, I: I / np.nanmedian(I[np.abs(q - 5500) < 50])
    ax[1].loglog(w, n(w, F), c='C1', lw=.6, label='FORS2 2024, no slit correction: slope %.2f, ratio %.1f'
                 % (variants['cat_dk300_noslit']['slope'], variants['cat_dk300_noslit']['ratio']))
    ax[1].loglog(w, n(w, Fg), c='C3', lw=.8, label='FORS2, seeing slit loss (centred): slope %.2f, ratio %.1f' % (s0, r0))
    rc = out['refraction']['cases']['angle79_lam0_4400']
    ax[1].loglog(w, n(w, Fg / Tr), c='C0', lw=.7, ls='--', label='FORS2, + refraction (slit 79 deg, centred 4400 A): slope %.2f, ratio %.1f'
                 % (rc['slope'], rc['ratio']))
    ww = np.linspace(3700, 6950, 50)
    ax[1].loglog(ww, (ww / 5500) ** -4., c='0.5', ls='-.', lw=.7, label='Rayleigh-Jeans, lambda^-4')
    ax[1].set_xlim(3600, 7100); ax[1].set_ylim(0.25, 4); ax[1].set_ylabel('I / I(5500)'); ax[1].legend(fontsize=6.5)
    if out.get('fors2_phasebins_noslit'):
        ax[2].plot(range(len(out['fors2_phasebins_noslit'])), [v['slope'] for v in out['fors2_phasebins_noslit'].values()], 'o', c='C1',
                   label='FORS2 2024, 8 phase bins (no slit correction)')
    ax[2].set_ylabel('slope 3700-6950 A'); ax[2].set_xlabel('phase bin')
    ax[2].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, 'flux_slope.png'), dpi=150)
    print(json.dumps({k: out[k] for k in ('fors2', 'X_std', 'X_re')}, indent=1))
    for k, v in variants.items():
        print(k, v)


if __name__ == '__main__':
    main()
