#!/usr/bin/env python
"""Masked-sky box re-reduction of the RE J0317-853 FORS2 300V PMOS frames (2024-10-31).

Why: fors_pmos_science --skylocal=TRUE (FORS 5.8.8 mos_subtract_sky) fits the sky over every row of the slitlet with no
object mask, so the target's seeing wings pull the sky up and the extracted I down; |V/I| is inflated (by about 6 %
here). This script redoes the extraction with the sky taken only from clean rows >= SKYD px from the trace and repeats
the polarimetry of combine.py unchanged.

Steps
 1. master bias = median of the 20 bias frames the pipeline used (work/<setup>/bias.sof of the reduction run);
    read noise in ADU from frames.json of the reduction run (bias differences); gain ESO DET OUT1 CONAD.
 2. slit illumination: median of the screen flats listed in calib.sof with the science slit width
    (ESO INS MOS10 WID = 2.01; the 1.0" flats of 2024-10-30 are skipped), per column a 5-column median, divided by
    the strip plateau: only the along-slit illumination is corrected (no spectral flat).
 3. per frame and beam strip (L: lower raw-CCD y = F_L, U: upper = F_U): trace = smoothed-profile peak per column,
    then a clipped cubic in x; box +-HW px (fractional edge rows); sky per column from rows with |y - yc| >= SKYD
    inside the strip (3 rows margin), 'median' or 'linear' (clipped straight line in y);
    cosmic rays in the box: pixels > 6 sigma above a 21-column median profile model are replaced by the model
    (2 iterations); variance = Poisson (gain) + read noise, plus the sky-estimate variance.
 4. wavelength: own arc solution per beam (the 2.01" LAMP_PMOS frames of calib.sof, mean; arc spectrum along the
    median target trace, rows +-3; lines of the MASTER_LINECAT; clipped quartic in x, rms ~0.1-0.4 A), zero point
    per beam from the [O I] 5577 sky line in the clean sky rows (as combine.py does with one common shift).
    (Transferring the pipeline scale by cross-correlating box and pipeline spectra was tried and failed: the
    spectrum has no sharp features at 25 A resolution.) Reused from the pipeline: only its output wavelength grid
    (frames/frameNN_beams.dat column 1, 3.3 A bins), onto which the spectra are resampled, and the frame list,
    pairs, BJDs and sof lists.
    Box fluxes (ADU per raw column) -> ADU/s per 3.3 A bin on the pipeline grid (linear interpolation of the flux
    density, exposure time from the header; variance (1-t)^2 v_j + t^2 v_j+1): the units of combine.py.
 5. polarimetry exactly as combine.py: R per frame, pair V/I (difference method), eps = clipped (5 sigma) weighted
    mean over pairs of (R45 + R315)/2, per-frame VI = s (R - eps), phase bins (P = 725.7 s, T0 = BJD_TDB 2460614.0,
    8 bins, frame mid-times from the reduction run's frames.txt), I = mean of F_U + F_L over the bin's frames.
    IAU sign (= -1 x ESO pipeline).
Outputs (current directory or --out): reduced/<setup>/frames/frameNN_beams.dat, pairs/pairNN.dat,
<tag>_phasebinK.dat, <tag>_average.dat (same columns as combine.py), masked_reduce.json (all numbers), and for each sensitivity variant variants/<name>/<tag>_phasebinK.dat.
usage: masked_reduce.py IMPORT_DIR REDUCTION_DIR [--hw 20] [--skyd 28] [--sky median|linear]
                        [--variants hw:skyd:sky,...] [--out DIR] [--nframes N]
"""
import argparse, glob, io, json, os, subprocess, sys
import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter, uniform_filter1d

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from polmath import ratio, pair_vi, wmean  # noqa: E402  (same conventions as combine.py)

VSIGN = 'IAU (= -1 x ESO pipeline / Bagnulo&Landstreet)'
STRIPS = {'L': (20, 102), 'U': (112, 194)}      # raw rows of the target's two slitlets
XS = np.arange(300, 1600)                         # raw columns used (about 3400-7700 A)
PIPE_BIN = 3.3                                    # A per bin of the pipeline products


def read_fits(path):
    """data, header of a raw frame (.fits or Unix-compressed .fits.Z, decompressed with gzip -dc)."""
    if path.endswith('.Z'):
        raw = subprocess.run(['gzip', '-dc', path], check=True, capture_output=True).stdout
        h = fits.open(io.BytesIO(raw))
    else:
        h = fits.open(path)
    return h[0].data.astype(float), h[0].header


def find_raw(rawdir, name):
    base = os.path.basename(name).replace('.fits.Z', '').replace('.fits', '')
    for pat in (f'{rawdir}/files/{base}.fits.Z', f'{rawdir}/files/{base}.fits', f'{rawdir}/{base}.fits',
                f'{rawdir}/{base}.fits.Z', f'{rawdir}/raw/{base}.fits'):
        if os.path.exists(pat):
            return pat
    raise FileNotFoundError(base)


def sof_list(path, cat):
    return [l.split()[0] for l in open(path) if l.strip() and l.split()[1] == cat]


def polyfit_clip(x, y, deg, nsig=3.0, it=5):
    ok = np.isfinite(y)
    for _ in range(it):
        c = np.polyfit(x[ok], y[ok], deg)
        r = y - np.polyval(c, x)
        s = 1.4826 * np.nanmedian(np.abs(r[ok]))
        new = np.isfinite(y) & (np.abs(r) < nsig * max(s, 1e-6))
        if new.sum() == ok.sum():
            break
        ok = new
    return c, ok


class Geometry:
    """strip edges per column and normalised along-slit illumination from the 2.01" screen flats."""

    def __init__(self, flat):
        self.g = {}
        for k, (lo, hi) in STRIPS.items():
            ib, it, nf = [], [], []
            for x in XS:
                cf = np.median(flat[:, x - 2:x + 3], axis=1)
                pl = np.median(cf[lo + 8:hi - 8]); seg = cf[lo - 10:hi + 10] > 0.75 * pl
                # contiguous run of rows above 0.75 x the plateau that contains the strip centre (not the
                # first and last such row, which could include the neighbouring slitlet and the gap between them)
                c0 = (hi - lo) // 2 + 10
                b0 = c0
                while b0 > 0 and seg[b0 - 1]:
                    b0 -= 1
                t0 = c0
                while t0 < len(seg) - 1 and seg[t0 + 1]:
                    t0 += 1
                b, t = lo - 10 + b0, lo - 10 + t0 + 1
                ib.append(b); it.append(t)
                col = np.full(hi - lo + 20, np.nan)
                col[b - (lo - 10):t - (lo - 10)] = cf[b:t] / pl
                nf.append(col)
            # edges vary slowly with x: clipped straight line fitted where the gaps between slitlets are dark
            # (x >= 750; in the blue the faint flat does not show the gaps), extrapolated to the blue
            xn = (XS - 950.0) / 650.0; red = XS >= 750
            ib = np.ceil(np.polyval(polyfit_clip(xn[red], np.array(ib, float)[red], 1, nsig=2.5)[0], xn) - 1e-6).astype(int)
            it = np.floor(np.polyval(polyfit_clip(xn[red], np.array(it, float)[red], 1, nsig=2.5)[0], xn) + 1e-6).astype(int)
            nf = np.array(nf).T
            rows = (lo - 10 + np.arange(nf.shape[0]))[:, None]
            nf = np.where((rows >= ib[None, :]) & (rows < it[None, :]), nf, np.nan)
            self.g[k] = dict(y0=lo - 10, ib=ib, it=it, nf=nf)  # nf [row, col]


def extract_frame(d, var_adu2, geo, variants, rn_adu):
    """box fluxes for one bias-subtracted frame. d, var in ADU. Returns {variant: {beam: dict}} plus trace info."""
    out = {v['name']: {} for v in variants}
    info = {}
    for k in STRIPS:
        G = geo.g[k]; y0 = G['y0']; ny = G['nf'].shape[0]
        yy = (y0 + np.arange(ny))[:, None] * np.ones((1, len(XS)))
        nf = G['nf']
        valid = np.isfinite(nf) & (nf > 0.05)
        S = np.where(valid, d[y0:y0 + ny][:, XS] / np.where(valid, nf, 1.0), np.nan)
        V = np.where(valid, var_adu2[y0:y0 + ny][:, XS] / np.where(valid, nf, 1.0) ** 2, np.nan)
        # trace: peak of the 5-row smoothed profile per column, then a clipped cubic
        sm = uniform_filter1d(np.nan_to_num(S), 5, axis=0, mode='nearest')
        inner = (yy >= G['ib'][None, :] + 3) & (yy <= G['it'][None, :] - 4)
        pk = np.argmax(np.where(inner, sm, -np.inf), axis=0)
        # sub-pixel: parabola through the peak
        j = np.clip(pk, 1, ny - 2); a_, b_, c_ = sm[j - 1, np.arange(len(XS))], sm[j, np.arange(len(XS))], sm[j + 1, np.arange(len(XS))]
        den = a_ - 2 * b_ + c_
        frac = np.where(np.abs(den) > 0, 0.5 * (a_ - c_) / np.where(den != 0, den, 1), 0.0)
        ycraw = y0 + j + np.clip(frac, -1, 1)
        xn = (XS - 950.0) / 650.0
        cpar, okt = polyfit_clip(xn, ycraw, 3)
        yc = np.polyval(cpar, xn)
        info[k] = dict(trace_coef=cpar.tolist(), trace_rms=float(np.std((ycraw - yc)[okt])), yc=yc)
        dy = yy - yc[None, :]
        for v in variants:
            hw, skyd = v['hw'], v['skyd']
            far = inner & (np.abs(dy) >= skyd) & valid
            nsky = far.sum(axis=0)
            if v['sky'] == 'median':
                Sf = np.where(far, S, np.nan)
                sky = np.nanmedian(Sf, axis=0)
                skyrow = np.broadcast_to(sky, S.shape)
                vsky = (np.pi / 2) * np.nanmean(np.where(far, V, np.nan), axis=0) / np.maximum(nsky, 1)
                vsky_rows = np.broadcast_to(vsky, S.shape)
            else:  # clipped straight line in y per column (vectorised weighted LSQ, 2 clip passes)
                w = far.astype(float)
                for _ in range(3):
                    sw = w.sum(0); sy = (w * yy).sum(0); syy = (w * yy * yy).sum(0)
                    sS = (w * np.nan_to_num(S)).sum(0); syS = (w * yy * np.nan_to_num(S)).sum(0)
                    det = sw * syy - sy * sy
                    bsl = (sw * syS - sy * sS) / det; asl = (sS - bsl * sy) / sw
                    model = asl[None, :] + bsl[None, :] * yy
                    r = np.where(far, S - model, np.nan)
                    sig = 1.4826 * np.nanmedian(np.abs(r), axis=0)
                    w = (far & (np.abs(S - model) < 3 * sig[None, :])).astype(float)
                skyrow = model
                # variance of the line at the aperture rows ~ mean pixel variance / n_used (leading term)
                vsky = np.nanmean(np.where(far, V, np.nan), axis=0) / np.maximum(w.sum(0), 1)
                vsky_rows = np.broadcast_to(vsky, S.shape)   # leverage of the line ignored (small: rows on both sides)
            wap = np.clip(hw + 0.5 - np.abs(dy), 0.0, 1.0) * valid
            Ssub = S - skyrow
            # cosmic rays in the box: profile model from a 21-column running median of the normalised box image
            fl = np.nansum(wap * np.nan_to_num(Ssub), axis=0)
            ncr = 0
            for _ in range(2):
                prof = np.where(wap > 0, np.nan_to_num(Ssub) / np.where(fl != 0, fl, np.nan)[None, :], np.nan)
                pm = median_filter(np.nan_to_num(prof), size=(1, 21), mode='nearest')
                model = pm * fl[None, :]
                bad = (wap > 0) & ((Ssub - model) > 6 * np.sqrt(np.maximum(V, rn_adu ** 2)))
                ncr += int(bad.sum())
                Ssub = np.where(bad, model, Ssub)
                fl = np.nansum(wap * np.nan_to_num(Ssub), axis=0)
            nap = wap.sum(axis=0)
            var = np.nansum(wap ** 2 * np.nan_to_num(V), axis=0) + np.nansum(wap * np.sqrt(np.nan_to_num(vsky_rows)), axis=0) ** 2
            out[v['name']][k] = dict(flux=fl, var=var, sky=np.nanmedian(np.where(far, S, np.nan), axis=0),
                                     nsky=nsky, nap=nap, ncr=ncr)
    return out, info


def line_centroid(s, p, hw=7):
    """centroid of the part above half maximum of an arc / sky line near pixel p (local background subtracted)"""
    j = np.arange(p - hw, p + hw + 1)
    b = np.median(np.r_[s[p - 16:p - 9], s[p + 10:p + 17]])
    v = s[j] - b
    m = v > 0.5 * v.max()
    if v.max() <= 0 or m.sum() == 0:
        return np.nan, np.nan
    return float((j[m] * v[m]).sum() / v[m].sum()), float(v.max())


# first-guess identifications (raw binned column -> air A) of four strong lamp lines, from this setup's 2.01" arcs
ARC_SEED = [(570, 4358.328), (913, 5460.735), (1039, 5875.671), (1278, 6678.151)]


def arc_solution(arc, yc, cat):
    """lambda(x) along the trace: arc spectrum = median of rows round(yc)+-3 per column, peaks centroided, matched to
    the MASTER_LINECAT wavelengths, quartic fitted with clipping."""
    from scipy.signal import find_peaks
    s = np.zeros(arc.shape[1])
    for j, x in enumerate(XS):
        y = int(round(yc[j])); s[x] = np.median(arc[y - 3:y + 4, x])
    pk, _ = find_peaks(s, prominence=100, distance=5)
    pk = pk[(pk > XS[0] + 20) & (pk < XS[-1] - 20)]
    xc = np.array([line_centroid(s, p)[0] for p in pk])
    xc = xc[np.isfinite(xc)]
    c = np.polyfit([a for a, b in ARC_SEED], [b for a, b in ARC_SEED], 2)
    for it in range(4):
        lam = np.polyval(c, xc); pr = []
        for l in cat:
            j = int(np.argmin(np.abs(lam - l)))
            if abs(lam[j] - l) < 12:
                pr.append((xc[j], l))
        pr = np.array(pr)
        c, ok = polyfit_clip(pr[:, 0], pr[:, 1], 3 if it < 2 else 4, nsig=3)
    r = pr[:, 1] - np.polyval(c, pr[:, 0])
    return dict(coef=c.tolist(), nlines=int(ok.sum()), rms_A=float(np.std(r[ok])),
                lines=[[float(x), float(l), float(rr), bool(o)] for (x, l), rr, o in zip(pr, r, ok)],
                lam=np.polyval(c, XS.astype(float)))


def skyline_offset(lam, sky, line, hw=25.0):
    """centroid offset [A] of a sky emission line (part above 20 % of the peak, as combine.py sky_line_offset)."""
    m = np.abs(lam - line) < hw
    c = (np.abs(lam - line) > hw + 5) & (np.abs(lam - line) < 2 * hw + 10)
    v = sky[m] - np.nanmedian(sky[c])
    v = np.where(v > 0.2 * np.nanmax(v), v, 0.0)
    return float((lam[m] * v).sum() / v.sum() - line)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rawdir'); ap.add_argument('reddir')
    ap.add_argument('--hw', type=int, default=20); ap.add_argument('--skyd', type=int, default=28)
    ap.add_argument('--sky', choices=['median', 'linear'], default='median')
    ap.add_argument('--variants', default='12:28:median,16:28:median,24:28:median,20:34:median,30:36:median,20:28:linear,20:24:median')
    ap.add_argument('--out', default='.')
    ap.add_argument('--wmax', type=float, default=0, help='extend the output grid from 6600 A to this wavelength [A]')
    ap.add_argument('--nframes', type=int, default=0, help='debug: only the first N frames')
    a = ap.parse_args()
    setup = os.path.basename(glob.glob(os.path.join(a.reddir, 'reduced', '*'))[0])
    RED = os.path.join(a.reddir, 'reduced', setup); W = os.path.join(a.reddir, 'work', setup)
    cfg = json.load(open(os.path.join(a.reddir, 'REDUCTION.json')))['config']
    P, T0 = float(cfg['period'] or 1e9), 2460614.0      # no period in setups.json: a star that does not rotate
    tag = f"{cfg['slug']}_{setup}"
    variants = [dict(name='main', hw=a.hw, skyd=a.skyd, sky=a.sky)]
    for s in [s for s in a.variants.split(',') if s]:
        hw, sd, sk = s.split(':')
        variants.append(dict(name=f'hw{hw}_skyd{sd}_{sk}', hw=int(hw), skyd=int(sd), sky=sk))
    FJ = json.load(open(os.path.join(W, 'frames.json')))
    rn_adu = float(FJ['rn_adu'])
    meta = [l.split() for l in open(os.path.join(RED, 'frames', 'frames.txt')) if not l.startswith('#')]
    cols = [l for l in open(os.path.join(RED, 'frames', 'frames.txt')) if l.startswith('# IDX')][0][1:].split()
    meta = [dict(zip(cols, m)) for m in meta]
    if a.nframes:
        meta = meta[:a.nframes]
    # ---- master bias, flat
    bias = [find_raw(a.rawdir, f) for f in sof_list(os.path.join(W, 'bias.sof'), 'BIAS')]
    mb = np.median([read_fits(f)[0] for f in bias], axis=0)
    flats_all = [find_raw(a.rawdir, f) for f in sof_list(os.path.join(W, 'calib.sof'), 'SCREEN_FLAT_PMOS')]
    h_sci = read_fits(find_raw(a.rawdir, meta[0]['RAWFILE']))[1]
    wid = h_sci['HIERARCH ESO INS MOS10 WID']
    flats = []
    for f in flats_all:
        dd, hh = read_fits(f)
        if abs(hh['HIERARCH ESO INS MOS10 WID'] - wid) < 0.01:
            flats.append(dd - mb)
    geo = Geometry(np.median(flats, axis=0))
    gain = float(h_sci['HIERARCH ESO DET OUT1 CONAD'])  # e-/ADU
    # ---- extraction
    E = {}
    tracei = {}
    for m in meta:
        i = int(m['IDX'])
        d, h = read_fits(find_raw(a.rawdir, m['RAWFILE']))
        assert abs(float(h['HIERARCH ESO INS RETA4 ROT']) - float(m['RETA'])) < 1e-3
        d = d - mb
        var = np.maximum(d, 0) / gain + rn_adu ** 2
        E[i], tracei[i] = extract_frame(d, var, geo, variants, rn_adu)
        E[i]['exptime'] = float(h['EXPTIME']); E[i]['reta'] = float(m['RETA']); E[i]['bjd'] = float(m['BJD_TDB_MID'])
        print('frame', i, 'extracted; CR px in box', {k: E[i]['main'][k]['ncr'] for k in STRIPS}, flush=True)
    idx = sorted(E)
    # ---- wavelength: own arc solution (2.01" arcs of calib.sof, MASTER_LINECAT) per beam along the median trace,
    #      zero point from the [O I] 5577 sky line per beam (as combine.py), resampled onto the pipeline grid
    PB = {i: np.loadtxt(os.path.join(RED, 'frames', f'frame{i:02d}_beams.dat')) for i in idx}
    wp = PB[idx[0]][:, 0]          # pipeline grid (arc scale + combine.py's 5577 shift), 3.3 A bins
    npipe = len(wp)
    wp = np.r_[wp, wp[-1] + PIPE_BIN * np.arange(1, max(int((a.wmax - wp[-1]) / PIPE_BIN), 0) + 1)]
    linecat = find_raw(a.rawdir, sof_list(os.path.join(W, 'calib.sof'), 'MASTER_LINECAT')[0])
    cat = np.array(fits.open(linecat)[1].data['WLEN'], float)
    arcs = []
    for f in sof_list(os.path.join(W, 'calib.sof'), 'LAMP_PMOS'):
        dd, hh = read_fits(find_raw(a.rawdir, f))
        if abs(hh['HIERARCH ESO INS MOS10 WID'] - wid) < 0.01:
            arcs.append(dd - mb)
    arc = np.mean(arcs, axis=0)
    wcal = {}
    for k in STRIPS:
        ycm = np.median([tracei[i][k]['yc'] for i in idx], axis=0)
        wcal[k] = arc_solution(arc, ycm, cat)
        sky = np.nanmedian([E[i]['main'][k]['sky'] for i in idx], axis=0)
        off = {f'{l:.0f}': skyline_offset(wcal[k]['lam'], sky, l) for l in (5577.338, 6300.304, 6363.776)}
        wcal[k]['sky_offset_arc_scale_A'] = off
        wcal[k]['shift_A'] = -off['5577']
        wcal[k]['lam'] = wcal[k]['lam'] + wcal[k]['shift_A']
        wcal[k]['sky_residual_after_shift_A'] = {kk: vv + wcal[k]['shift_A'] for kk, vv in off.items()}
        print(f'beam {k}: arc lines {wcal[k]["nlines"]}, rms {wcal[k]["rms_A"]:.2f} A; 5577 shift {wcal[k]["shift_A"]:+.2f} A; '
              f'6300 residual {wcal[k]["sky_residual_after_shift_A"]["6300"]:+.2f} A', flush=True)
    # ---- resample to the pipeline grid, ADU/s per 3.3 A bin
    def resample(i, k, rec):
        lam = wcal[k]['lam']
        dldx = np.gradient(lam)
        dens = rec['flux'] / dldx; vd = rec['var'] / dldx ** 2
        f = np.interp(wp, lam, dens, left=np.nan, right=np.nan) * PIPE_BIN / E[i]['exptime']
        # variance of the linear interpolate: (1-t)^2 v_j + t^2 v_j+1 (covariance between bins not kept)
        j = np.clip(np.searchsorted(lam, wp) - 1, 0, len(lam) - 2)
        t = (wp - lam[j]) / (lam[j + 1] - lam[j])
        v = ((1 - t) ** 2 * vd[j] + t ** 2 * vd[j + 1]) * (PIPE_BIN / E[i]['exptime']) ** 2
        v = np.where((wp < lam[0]) | (wp > lam[-1]), np.nan, v)
        return f, np.sqrt(v)
    results = {}
    for v in variants:
        frames = {}
        for i in idx:
            FU, EU = resample(i, 'U', E[i][v['name']]['U']); FL, EL = resample(i, 'L', E[i][v['name']]['L'])
            frames[i] = dict(FU=FU, EU=EU, FL=FL, EL=EL, reta=E[i]['reta'], bjd=E[i]['bjd'])
        results[v['name']] = polarimetry(frames, idx, RED, wp, P, T0, tag, cfg,
                                         os.path.join(a.out, 'reduced', setup) if v['name'] == 'main'
                                         else os.path.join(a.out, 'variants', v['name']), v, write_all=v['name'] == 'main')
    # ---- diagnostics: I ratio pipeline/box per band, sky-line positions on the transferred scale
    diag = {'I_pipe_over_box': {}}
    for lo, hi in ((4000, 4500), (4500, 5000), (5000, 5600), (5600, 6000), (6000, 6500)):
        m = (wp[:npipe] >= lo) & (wp[:npipe] < hi)
        r = []
        for i in idx:
            Ib = (results['main']['frames'][i]['FU'] + results['main']['frames'][i]['FL'])[:npipe]
            Ip = PB[i][:, 1] + PB[i][:, 3]
            r.append(np.nanmedian(Ip[m]) / np.nanmedian(Ib[m]))
        diag['I_pipe_over_box'][f'{lo}-{hi}'] = dict(median=float(np.median(r)), min=float(np.min(r)), max=float(np.max(r)))
    out = dict(
        what='masked-sky box re-reduction, FORS2 300V 2024-10-31 (masked_reduce.py)',
        setup=setup, n_frames=len(idx), n_bias=len(bias), n_flat_used=len(flats), n_flat_listed=len(flats_all),
        slit_width_arcsec=wid, gain_e_per_adu=gain, rn_adu=rn_adu, strips=STRIPS, columns=[int(XS[0]), int(XS[-1])],
        period_s=P, t0_bjd=T0, sign=VSIGN,
        variants=variants, wavelength={k: {kk: vv for kk, vv in wcal[k].items() if kk != 'lam'} for k in wcal},
        trace_rms_px={k: float(np.median([tracei[i][k]['trace_rms'] for i in idx])) for k in STRIPS},
        trace_center_px={k: float(np.median([np.median(tracei[i][k]['yc']) for i in idx])) for k in STRIPS},
        cr_pixels_replaced=int(sum(E[i]['main'][k]['ncr'] for i in idx for k in STRIPS)),
        nsky_rows_median={k: float(np.median([np.median(E[i]['main'][k]['nsky']) for i in idx])) for k in STRIPS},
        diagnostics=diag,
        summary={vn: results[vn]['summary'] for vn in results})
    json.dump(out, open(os.path.join(a.out, 'masked_reduce.json'), 'w'), indent=1, default=float)
    print(json.dumps(out['summary']['main'], indent=1, default=float))


def polarimetry(frames, idx, RED, wave, P, T0, tag, cfg, outdir, v, write_all):
    """combine.py's polarimetry (pairs, eps, per-frame V/I, phase bins) on the masked-sky beam spectra."""
    os.makedirs(outdir, exist_ok=True)
    for i in idx:
        f = frames[i]
        f['R'], f['VR'] = ratio(f['FU'], f['EU'] ** 2, f['FL'], f['EL'] ** 2)
    pairs = []
    for k in range(100):
        fn = os.path.join(RED, 'pairs', f'pair{k:02d}.dat')
        if not os.path.exists(fn):
            break
        l = open(fn).readline()
        a_, b_ = [int(s) for s in l.split('frames [')[1].split(']')[0].split(',')]
        if a_ not in frames or b_ not in frames:
            continue
        fa, fb = frames[a_], frames[b_]
        p45, p315 = (fa, fb) if round(fa['reta']) == 45 else (fb, fa)
        assert round(p315['reta']) == 315
        V, VV = pair_vi(p45['R'], p45['VR'], p315['R'], p315['VR'])
        eps = 0.5 * (p45['R'] + p315['R'])
        I = 0.5 * (fa['FU'] + fa['FL'] + fb['FU'] + fb['FL'])
        VI_ = 0.25 * (fa['EU'] ** 2 + fa['EL'] ** 2 + fb['EU'] ** 2 + fb['EL'] ** 2)
        pairs.append(dict(k=k, frames=[a_, b_], V=V, VV=VV, eps=eps, I=I, VI=VI_, bjd=0.5 * (fa['bjd'] + fb['bjd']),
                          order=f"{int(fa['reta'])},{int(fb['reta'])}"))
    epsm, epsv, _ = wmean([p['eps'] for p in pairs], [p['VV'] for p in pairs], clip=5.0)
    Vm, VVm, _ = wmean([p['V'] for p in pairs], [p['VV'] for p in pairs], clip=None)
    Im, VIm, _ = wmean([p['I'] for p in pairs], [p['VI'] for p in pairs], clip=None)
    for i in idx:
        f = frames[i]
        s = 1.0 if round(f['reta']) == 45 else -1.0
        f['VIF'] = s * (f['R'] - epsm)
        f['VIF_V'] = f['VR'] + epsv
    if write_all:
        os.makedirs(os.path.join(outdir, 'frames'), exist_ok=True); os.makedirs(os.path.join(outdir, 'pairs'), exist_ok=True)
        for i in idx:
            f = frames[i]
            np.savetxt(os.path.join(outdir, 'frames', f'frame{i:02d}_beams.dat'),
                       np.c_[wave, f['FU'], f['EU'], f['FL'], f['EL'], f['VIF'], np.sqrt(f['VIF_V'])],
                       fmt='%.3f %.6e %.3e %.6e %.3e %.6f %.6f',
                       header=f'{cfg["target"]} {cfg["grism"]} frame {i:02d} RETA4 {f["reta"]:.0f} BJD_TDB_mid {f["bjd"]:.6f}\n'
                              f'MASKED-SKY BOX extraction (hw {v["hw"]} px, sky rows >= {v["skyd"]} px from the trace, {v["sky"]}); '
                              f'F_U = larger raw-CCD y; ADU/s per bin, not flux calibrated.\n'
                              f'VI_FRAME = s*(R-eps), {VSIGN}.\nwave_air_A F_U F_U_err F_L F_L_err VI_frame VI_frame_err')
        for p in pairs:
            np.savetxt(os.path.join(outdir, 'pairs', f'pair{p["k"]:02d}.dat'),
                       np.c_[wave, p['I'], np.sqrt(p['VI']), p['V'], np.sqrt(p['VV'])], fmt='%.3f %.6e %.3e %.6f %.6f',
                       header=f'{cfg["target"]} {cfg["grism"]} pair {p["k"]} frames {p["frames"]} order(RETA) {p["order"]} '
                              f'BJD_TDB_mid {p["bjd"]:.6f}\nMASKED-SKY BOX; V/I difference method, {VSIGN}\n'
                              'wave_air_A I(ADU/s/bin) I_err VI VI_err')
        np.savetxt(os.path.join(outdir, f'{tag}_average.dat'), np.c_[wave, Im, np.sqrt(VIm), Vm, np.sqrt(VVm), epsm],
                   fmt='%.3f %.6e %.3e %.6f %.6f %.6f',
                   header=f'{cfg["target"]} {cfg["grism"]} MASKED-SKY BOX, {len(pairs)} pairs, weighted mean (no clip).\n'
                          f'V/I sign: {VSIGN}\nwave_air_A I I_err VI VI_err eps_instrumental')
    nb = 8
    bins = []
    for b in range(nb):
        lo, hi = b / nb, (b + 1) / nb
        fs = [i for i in idx if lo <= ((frames[i]['bjd'] - T0) * 86400 / P) % 1 < hi]
        ps = [p for p in pairs if lo <= ((p['bjd'] - T0) * 86400 / P) % 1 < hi]
        nw = len(wave)
        vf, vfv, _ = wmean([frames[i]['VIF'] for i in fs], [frames[i]['VIF_V'] for i in fs]) if fs else (
            np.full(nw, np.nan), np.full(nw, np.nan), 0)
        vp, vpv, _ = wmean([p['V'] for p in ps], [p['VV'] for p in ps]) if ps else (
            np.full(nw, np.nan), np.full(nw, np.nan), 0)
        If = np.nanmean([frames[i]['FU'] + frames[i]['FL'] for i in fs], axis=0) if fs else np.full(nw, np.nan)
        np.savetxt(os.path.join(outdir, f'{tag}_phasebin{b}.dat'),
                   np.c_[wave, If, vf, np.sqrt(vfv), vp, np.sqrt(vpv)], fmt='%.3f %.6e %.6f %.6f %.6f %.6f',
                   header=f'{cfg["target"]} {cfg["grism"]} phase bin {b}: [{lo:.3f},{hi:.3f}) with P={P} s, '
                          f'ARBITRARY T0 = BJD_TDB {T0} (no reliable absolute ephemeris).\n'
                          f'per-frame estimates: {len(fs)} frames; per-pair (difference method): {len(ps)} pairs '
                          f'(pair phase = mid-time; a pair spans ~0.2 P).\nMASKED-SKY BOX extraction (hw {v["hw"]} px, '
                          f'sky >= {v["skyd"]} px, {v["sky"]}); V/I sign {VSIGN}\n'
                          'wave_air_A I_frames(ADU/s/bin) VI_perframe VI_perframe_err VI_pairs VI_pairs_err')
        bins.append(dict(b=b, nf=len(fs), np=len(ps)))
    band = (wave > 4000) & (wave < 6400)
    summ = dict(n_pairs=len(pairs), eps_median=float(np.nanmedian(epsm[band])),
                median_sigma_VI_avg=float(np.nanmedian(np.sqrt(VVm[band]))), phasebins=bins)
    return dict(frames=frames, summary=summ)


if __name__ == '__main__':
    main()
