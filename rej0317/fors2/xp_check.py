#!/usr/bin/env python
"""Gaia XP checks of the RE J0317-853 I slope.

usage: xp_check.py XP_DIR STATIC_DIR FLUX_SLOPE_DIR RE_AVERAGE LP_RED_DIR [-o OUT]
  XP_DIR          gaia_xp.py output (xp_re0317, xp_lb9802, xp_lp464m57, xp_eg21 .dat)
  STATIC_DIR      files/ of the EG21 download (STD_FLUX_CATALOG, EXTINCT_TABLE)
  FLUX_SLOPE_DIR  flux_slope.py output (response.dat: the EG21 MOS response)
  RE_AVERAGE      RE J0317 300V *_average.dat (ADU/s), with its mean airmass given by --x-re
  LP_RED_DIR      reduce.py output of the PMOS 300V reference LP 464-57 (reduced/*/..._average.dat, work/*/frames.json)
1. Slope and I(3800)/I(6800) of each XP spectrum (definition of flux_slope.py); XP of EG21 against its tabulated flux
   (the XP calibration at the two windows for a hot WD).
2. PMOS-mode response from LP 464-57: S_P = C_LP / (F_XP 10^(-0.4 k X_LP)); its ratio to the EG21 MOS response, both
   averaged in 100 A bins (XP resolution), gives the PMOS-vs-MOS tilt (including LP 464-57's own slit loss).
3. RE J0317 calibrated with S_P (cubic in ln lambda, no slit correction): slope and ratio. The ratio depends on this fit
   (4.8-9.2 for degree 1-3 and other bin ranges), since LP 464-57's XP has S/N ~3 at 3800 A.
Outputs: xp_check.json, xp_check.png.
"""
import argparse, glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flux_slope import slope_ratio, ref_flux  # noqa: E402

EDGES = np.arange(3650., 7051., 100.)   # 100 A bins, 3650-7050 A


def binned(w, f):
    c = 0.5 * (EDGES[1:] + EDGES[:-1])
    return c, np.array([np.nanmean(f[(w >= a) & (w < b)]) for a, b in zip(EDGES[:-1], EDGES[1:])])


def main():
    ap = argparse.ArgumentParser()
    for k in ('xp', 'static', 'fs', 're', 'lp'):
        ap.add_argument(k)
    ap.add_argument('--x-re', type=float, default=2.2049, help='mean airmass of the RE J0317 frames (flux_slope.json X_re)')
    ap.add_argument('-o', '--out', default='.')
    a = ap.parse_args()
    xp = {n: np.loadtxt(os.path.join(a.xp, 'xp_%s.dat' % n)) for n in ('re0317', 'lb9802', 'lp464m57', 'eg21')}
    ref, table, ext = ref_flux(a.static)
    k = lambda q: np.interp(q, *ext)
    out = {'xp': {n: dict(zip(('slope', 'ratio'), slope_ratio(d[:, 0], d[:, 1]))) for n, d in xp.items()}}
    # 1. XP of EG21 against its tabulated flux (catalogue, binned like XP)
    wr, fr = ref
    _, fx = binned(xp['eg21'][:, 0], xp['eg21'][:, 1]); c, fc = binned(wr, fr)
    q = fx / fc
    out['eg21_xp_over_catalogue'] = dict(r3800_over_r6800=float(np.interp(3800, c, q) / np.interp(6800, c, q)),
                                         slope=float(np.polyfit(np.log(c), np.log(q), 1)[0]))
    out['eg21_catalogue'] = dict(zip(('slope', 'ratio'), slope_ratio(wr, fr)))
    # 2. PMOS response from LP 464-57
    lpf = glob.glob(os.path.join(a.lp, 'reduced', '*', '*_average.dat'))[0]
    L = np.loadtxt(lpf); wl, Cl = L[:, 0], L[:, 1]
    fj = json.load(open(glob.glob(os.path.join(a.lp, 'work', '*', 'frames.json'))[0]))
    X_lp = float(np.mean([s['airm'] for s in fj['sci']]))
    _, Clb = binned(wl, Cl); _, Flb = binned(xp['lp464m57'][:, 0], xp['lp464m57'][:, 1])
    SP = Clb / (Flb * 10 ** (-0.4 * k(c) * X_lp))
    R = np.loadtxt(os.path.join(a.fs, 'response.dat'))   # wave, S_raw, S_spline, used (EG21 MOS)
    _, SM = binned(R[:, 0], R[:, 2])
    tilt = (SP / SM) / np.nanmedian(SP / SM)
    ok = np.isfinite(tilt)
    out['X_lp'] = X_lp
    out['pmos_over_mos'] = dict(bins_A=c.tolist(), tilt=[None if not np.isfinite(t) else float(t) for t in tilt],
                                r3800_over_r6800=float(np.interp(3800, c[ok], tilt[ok]) / np.interp(6800, c[ok], tilt[ok])),
                                slope=float(np.polyfit(np.log(c[ok]), np.log(tilt[ok]), 1)[0]))
    # 3. RE J0317 with the PMOS response (smooth: cubic in ln lambda through the binned S_P)
    D = np.loadtxt(a.re); w, Ic = D[:, 0], D[:, 1]
    pp = np.polyfit(np.log(c[ok]), np.log(SP[ok]), 3)
    Fp = Ic / np.exp(np.polyval(pp, np.log(w))) / 10 ** (-0.4 * k(w) * a.x_re)
    out['re0317_fors2_pmos_response'] = dict(zip(('slope', 'ratio'), slope_ratio(w, Fp)))
    json.dump(out, open(os.path.join(a.out, 'xp_check.json'), 'w'), indent=1)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(7, 8), gridspec_kw=dict(height_ratios=[2.2, 1]))
    n = lambda x, y: y / np.nanmedian(y[np.abs(x - 5500) < 50])
    d = xp['re0317']
    ax[0].loglog(w, n(w, Fp), c='C2', lw=.8, label='FORS2 2024, LP 464-57 PMOS response: slope %.2f, ratio %.1f'
                 % tuple(out['re0317_fors2_pmos_response'].values()))
    ax[0].loglog(d[:, 0], n(d[:, 0], d[:, 1]), c='C3', lw=1.6, label='Gaia DR3 XP (slitless): slope %.2f, ratio %.1f'
                 % (out['xp']['re0317']['slope'], out['xp']['re0317']['ratio']))
    ax[0].fill_between(d[:, 0], n(d[:, 0], d[:, 1] - d[:, 2]), n(d[:, 0], d[:, 1] + d[:, 2]), color='C3', alpha=.2, lw=0)
    ww = np.linspace(3700, 6950, 50)
    ax[0].loglog(ww, (ww / 5500) ** -4., c='0.5', ls='-.', lw=.7, label='Rayleigh-Jeans, lambda^-4')
    ax[0].set_xlim(3600, 7100); ax[0].set_ylim(0.25, 4); ax[0].set_ylabel('RE J0317 I / I(5500)'); ax[0].legend(fontsize=7)
    ax[1].plot(c, tilt, 'o-', c='C2', ms=3, label='PMOS response (LP 464-57 / XP) / MOS response (EG21)')
    ax[1].plot(c, q / np.nanmedian(q), 's-', c='C0', ms=3, label='EG21: XP / tabulated flux')
    ax[1].axhline(1, c='0.5', lw=.5); ax[1].set_xlim(3600, 7100); ax[1].set_ylim(0.6, 1.4)
    ax[1].set_xlabel('wavelength (A)'); ax[1].set_ylabel('ratio / median'); ax[1].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, 'xp_check.png'), dpi=150)
    print(json.dumps({k_: v for k_, v in out.items() if k_ != 'pmos_over_mos'}, indent=1))
    print('pmos_over_mos', out['pmos_over_mos']['r3800_over_r6800'], out['pmos_over_mos']['slope'])


if __name__ == '__main__':
    main()
