#!/usr/bin/env python
"""Effective spectral resolution of the RE J0317-853 FORS2 300V PMOS data (2.01" slitlets).

(1) lamp lines along the target trace in the 2.01" and 1.0" arcs (calib.sof): fit of a box of width Wslit (px)
    convolved with a Gaussian (sigma_o, optics + detector) and integrated over pixels, to the strongest isolated lines;
    Wslit(1.0") and Wslit(2.01") check the scale (expected ratio 2.01) and give sigma_o;
(2) the [O I] 5577 sky line in the clean sky rows of the science frames (a uniformly filled 2.01" slit, like the arc);
(3) the target's spatial profile along the slit per frame (Gaussian FWHM in three bands, 0.252"/px) = seeing at the
    slit incl. guiding; with it, the star's line-spread function = (seeing profile x slit window of width Wslit,
    centred or offset) * Gaussian(sigma_o), its FWHM in px and in A (local dispersion of the arc solution);
The frame-averaged LSF of a phase bin is not computed (the per-frame range is given).
usage: masked_resolution.py IMPORT_DIR REDUCTION_DIR [-o resolution.json]
"""
import argparse, json, os, sys, warnings
import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import masked_reduce as mr  # noqa: E402

warnings.filterwarnings("ignore", message="All-NaN slice")
PIX = 0.252   # arcsec per binned pixel along the slit (ESO INS PIXSCALE 0.126 x 2)


def box_gauss(x, x0, w, s, a, b):
    """pixel-integrated box (width w) convolved with a Gaussian (sigma s), amplitude a (peak of the box), background b."""
    def F(u):  # integral of the box*Gauss profile from -inf to u (box centred at 0)
        def G(t):
            return t * 0.5 * (1 + erf(t / (np.sqrt(2) * s))) + s / np.sqrt(2 * np.pi) * np.exp(-0.5 * (t / s) ** 2)
        return G(u + w / 2) - G(u - w / 2)
    return a * (F(x - x0 + 0.5) - F(x - x0 - 0.5)) + b


def fit_line(s, p, hw=12):
    j = np.arange(p - hw, p + hw + 1).astype(float); v = s[p - hw:p + hw + 1]
    r = least_squares(lambda q: box_gauss(j, *q) - v, [p, 6.0, 0.8, v.max(), np.median(np.r_[v[:3], v[-3:]])],
                      bounds=([p - 3, 1.0, 0.2, 0, -np.inf], [p + 3, 14.0, 4.0, np.inf, np.inf]))
    q = r.x
    # FWHM of the fitted (unpixelised) model on a fine grid
    xf = np.linspace(-15, 15, 3001)
    yf = box_gauss(xf + q[0], q[0], q[1], q[2], 1.0, 0.0)
    above = xf[yf >= 0.5 * yf.max()]
    return dict(x=float(q[0]), w=float(q[1]), sigma=float(q[2]), fwhm=float(above[-1] - above[0]))


def lsf_fwhm(seeing_px_disp, wslit, sigma_o, offset=0.0, beta=None):
    """FWHM (px) of the star's LSF: Gaussian (or Moffat beta) seeing of FWHM seeing_px_disp truncated by the slit
    window [offset - wslit/2, offset + wslit/2], convolved with Gaussian sigma_o."""
    x = np.linspace(-30, 30, 6001); dx = x[1] - x[0]
    if beta is None:
        sg = seeing_px_disp / 2.3548
        prof = np.exp(-0.5 * ((x + offset) / sg) ** 2)
    else:
        al = seeing_px_disp / (2 * np.sqrt(2 ** (1 / beta) - 1))
        prof = (1 + ((x + offset) / al) ** 2) ** (-beta)
    prof = prof * (np.abs(x) <= wslit / 2)
    k = np.exp(-0.5 * (x / sigma_o) ** 2)
    c = np.convolve(prof, k, mode='same') * dx
    above = x[c >= 0.5 * c.max()]
    return float(above[-1] - above[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rawdir'); ap.add_argument('reddir'); ap.add_argument('-o', '--out', default='resolution.json')
    a = ap.parse_args()
    setup = os.path.basename(sorted(os.listdir(os.path.join(a.reddir, 'reduced')))[0])
    RED = os.path.join(a.reddir, 'reduced', setup); W = os.path.join(a.reddir, 'work', setup)
    meta = [l.split() for l in open(os.path.join(RED, 'frames', 'frames.txt')) if not l.startswith('#')]
    cols = [l for l in open(os.path.join(RED, 'frames', 'frames.txt')) if l.startswith('# IDX')][0][1:].split()
    meta = [dict(zip(cols, m)) for m in meta]
    bias = [mr.find_raw(a.rawdir, f) for f in mr.sof_list(os.path.join(W, 'bias.sof'), 'BIAS')]
    mb = np.median([mr.read_fits(f)[0] for f in bias], axis=0)
    flats, arcs = {}, {}
    for f in mr.sof_list(os.path.join(W, 'calib.sof'), 'SCREEN_FLAT_PMOS'):
        d, h = mr.read_fits(mr.find_raw(a.rawdir, f)); flats.setdefault(round(h['HIERARCH ESO INS MOS10 WID'], 2), []).append(d - mb)
    for f in mr.sof_list(os.path.join(W, 'calib.sof'), 'LAMP_PMOS'):
        d, h = mr.read_fits(mr.find_raw(a.rawdir, f)); arcs.setdefault(round(h['HIERARCH ESO INS MOS10 WID'], 2), []).append(d - mb)
    linecat = mr.find_raw(a.rawdir, mr.sof_list(os.path.join(W, 'calib.sof'), 'MASTER_LINECAT')[0])
    from astropy.io import fits
    cat = np.array(fits.open(linecat)[1].data['WLEN'], float)
    geo = mr.Geometry(np.median(flats[2.01], axis=0))
    out = dict(pixel_scale_arcsec=PIX, arcs={}, sky={}, frames=[])
    # target trace (median over frames) and per-frame spatial profiles
    yc = {k: [] for k in mr.STRIPS}
    prof_rows = []
    sky_sum = {k: 0 for k in mr.STRIPS}
    for m in meta:
        d, h = mr.read_fits(mr.find_raw(a.rawdir, m['RAWFILE'])); d = d - mb
        rec = dict(idx=int(m['IDX']), dimm=float(h['HIERARCH ESO TEL AMBI FWHM START']), ia_fwhm=float(h['HIERARCH ESO TEL IA FWHM']),
                   airmass=float(h['HIERARCH ESO TEL AIRM START']), fwhm_px={})
        for k in mr.STRIPS:
            G = geo.g[k]; y0 = G['y0']; ny = G['nf'].shape[0]
            S = d[y0:y0 + ny][:, mr.XS] / G['nf']
            for (lo, hi), lab in (((420, 560), 'blue'), ((700, 850), 'green'), ((1100, 1250), 'red')):
                prof = np.nanmedian(S[:, lo - mr.XS[0]:hi - mr.XS[0]], axis=1)
                yy = y0 + np.arange(ny); ok = np.isfinite(prof)
                yy, prof = yy[ok], prof[ok]
                j = int(np.argmax(prof))
                r = least_squares(lambda q: q[0] * np.exp(-0.5 * ((yy - q[1]) / q[2]) ** 2) + q[3] - prof,
                                  [prof[j] - np.median(prof), yy[j], 5.0, np.median(prof)])
                rec['fwhm_px'][f'{k}_{lab}'] = float(2.3548 * abs(r.x[2]))
                if lab == 'green':
                    yc[k].append(r.x[1])
            # sky spectrum: rows >= 28 px from the trace (as the extraction)
            far = np.abs((y0 + np.arange(ny))[:, None] - np.median(yc[k][-1:])) >= 28
            sky_sum[k] = sky_sum[k] + np.nanmedian(np.where(far, S, np.nan), axis=0)
        out['frames'].append(rec)
    # arcs
    disp = {}
    for wid, L in sorted(arcs.items()):
        arc = np.mean(L, axis=0)
        res = {}
        for k in mr.STRIPS:
            ycm = np.full(len(mr.XS), np.median(yc[k]))
            sol = mr.arc_solution(arc, ycm, cat) if wid == 2.01 else None
            if sol is not None:
                disp[k] = np.gradient(sol['lam'])
            s = np.zeros(arc.shape[1])
            y = int(round(np.median(yc[k])))
            s[mr.XS] = np.median(arc[y - 3:y + 4, mr.XS], axis=0)
            fits_ = []
            for xg, lam in ((570, 4358.3), (913, 5460.7), (1039, 5875.6), (1278, 6678.2)):
                p = xg - 3 + int(np.argmax(s[xg - 3:xg + 4]))
                fits_.append(dict(lam=lam, **fit_line(s, p)))
            res[k] = fits_
        out['arcs'][str(wid)] = res
    w2 = np.median([f['w'] for k in mr.STRIPS for f in out['arcs']['2.01'][k]])
    w1 = np.median([f['w'] for k in mr.STRIPS for f in out['arcs']['1.0'][k]]) if '1.0' in out['arcs'] else np.nan
    so = np.median([f['sigma'] for k in mr.STRIPS for f in out['arcs']['2.01'][k]])
    so1 = np.median([f['sigma'] for k in mr.STRIPS for f in out['arcs']['1.0'][k]]) if '1.0' in out['arcs'] else np.nan
    arcfwhm2 = np.median([f['fwhm'] for k in mr.STRIPS for f in out['arcs']['2.01'][k]])
    arcfwhm1 = np.median([f['fwhm'] for k in mr.STRIPS for f in out['arcs']['1.0'][k]]) if '1.0' in out['arcs'] else np.nan
    # sky 5577 in the science frames
    for k in mr.STRIPS:
        s = np.zeros(2048); s[mr.XS] = sky_sum[k]
        p = 940 + int(np.argmax(s[940:965]))
        out['sky'][k] = fit_line(s, p)
    D = {k: {lab: float(np.median(disp[k][(x - mr.XS[0])])) for lab, x in (('blue', 490), ('green', 775), ('red', 1175))}
         for k in disp}
    # per-frame star LSF (dispersion-direction seeing = spatial FWHM x Wslit/2.01" / (2.01"/PIX) ... in px:
    # the slit is w2 px wide in the dispersion direction and 2.01"/PIX px along the slit -> anamorphic factor
    anam = w2 / (2.01 / PIX)
    lsf = []
    for rec in out['frames']:
        rr = {}
        for lab in ('blue', 'green', 'red'):
            fs = np.median([rec['fwhm_px'][f'{k}_{lab}'] for k in mr.STRIPS])
            fs_corr = np.sqrt(max(fs ** 2 - (2.3548 * so) ** 2, 1.0))   # remove the optics part (same sigma assumed)
            seeing_disp = fs_corr * anam
            fw = {f'gauss_off{o}': lsf_fwhm(seeing_disp, w2, so, offset=o * w2) for o in (0.0, 0.25)}
            fw.update({'moffat3_off0.0': lsf_fwhm(seeing_disp, w2, so, beta=3.0)})
            rr[lab] = dict(spatial_fwhm_arcsec=float(fs * PIX), lsf_fwhm_px=fw,
                           lsf_fwhm_A={kk: float(v * np.mean([D[k][lab] for k in D])) for kk, v in fw.items()})
        rec['lsf'] = rr
        lsf.append(rr)
    summ = dict(arc_2p01_box_px=float(w2), arc_1p0_box_px=float(w1), box_ratio=float(w2 / w1), sigma_o_px=float(so),
                sigma_o_px_1p0=float(so1), arc_fwhm_px_2p01=float(arcfwhm2), arc_fwhm_px_1p0=float(arcfwhm1),
                sky5577_fwhm_px={k: out['sky'][k]['fwhm'] for k in out['sky']},
                dispersion_A_per_px=D, anamorphic=float(anam),
                arc_fwhm_A_2p01={lab: float(arcfwhm2 * np.mean([D[k][lab] for k in D])) for lab in ('blue', 'green', 'red')},
                seeing_spatial_arcsec_median={lab: float(np.median([r[lab]['spatial_fwhm_arcsec'] for r in lsf])) for lab in ('blue', 'green', 'red')},
                seeing_spatial_arcsec_range={lab: [float(np.min([r[lab]['spatial_fwhm_arcsec'] for r in lsf])),
                                                   float(np.max([r[lab]['spatial_fwhm_arcsec'] for r in lsf]))] for lab in ('blue', 'green', 'red')},
                star_lsf_fwhm_A_median={lab: {kk: float(np.median([r[lab]['lsf_fwhm_A'][kk] for r in lsf])) for kk in lsf[0][lab]['lsf_fwhm_A']}
                                        for lab in ('blue', 'green', 'red')},
                star_lsf_fwhm_A_range={lab: [float(np.min([r[lab]['lsf_fwhm_A']['gauss_off0.0'] for r in lsf])),
                                             float(np.max([r[lab]['lsf_fwhm_A']['gauss_off0.0'] for r in lsf]))] for lab in ('blue', 'green', 'red')},
                dimm_median=float(np.median([r['dimm'] for r in out['frames']])),
                ia_fwhm_median=float(np.median([r['ia_fwhm'] for r in out['frames']])))
    out['summary'] = summ
    json.dump(out, open(a.out, 'w'), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
