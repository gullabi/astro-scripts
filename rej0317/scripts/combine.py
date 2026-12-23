#!/usr/bin/env python
"""Polarimetric combination + products for a FORS2 PMOS circular-polarimetry run reduced by pmosred.py.

python combine.py RUN

Reads the per-pair fors_pmos_science products (work/<RUN>/sci/*/reduced_sci_pmos.fits, reduced_error_sci_pmos.fits,
object_table_sci_pmos.fits, reduced_sky_sci_pmos.fits, reduced_v_sci_pmos.fits), identifies the target beams, and
computes (see polmath.py for the conventions):
  * per-frame beam spectra F_U, F_L (+1 sigma), BJD_TDB mid-exposure
  * per-pair V/I by the difference method, Stokes I
  * per-frame V/I by beam swapping with the instrumental term eps(lambda) from both retarder angles
  * null spectra from consecutive pairs
  * weighted averages (kappa-clipped for non-variable stars), empirical vs formal errors
  * cross-check against the pipeline's own V/I (reduced_v_sci_pmos)
  * phase bins if a period is given (RE J0317-853)
Writes FITS + ASCII + PNG into ./reduced/<outsub>/ (current directory).
V/I is delivered in the IAU convention:
  VI = 1/2 [R(45) - R(315)], R = (F_U - F_L)/(F_U + F_L), F_U = beam at larger raw-CCD y (= pipeline 'ordinary'),
  which is -1 x the ESO pipeline / Bagnulo & Landstreet V/I.
"""
import sys, os, json, glob, datetime
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import EarthLocation, SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from runs import RUNS
from polmath import ratio, pair_vi, wmean

HERE = os.path.dirname(os.path.abspath(__file__))
PARANAL = EarthLocation.from_geodetic(lon=-70.4045 * u.deg, lat=-24.6272 * u.deg, height=2635 * u.m)
T0_BJD = 2460614.0  # ARBITRARY phase zero for RE J0317-853 (BJD_TDB); not an ephemeris
VSIGN = 'IAU (= -1 x ESO pipeline / Bagnulo&Landstreet)'


def bjd_tdb(mjd_utc, ra, dec):
    t = Time(mjd_utc, format='mjd', scale='utc', location=PARANAL)
    c = SkyCoord(ra * u.deg, dec * u.deg)
    return (t.tdb + t.light_travel_time(c, kind='barycentric')).jd


def wave_of(h, n):
    return h['CRVAL1'] + h.get('CD1_1', h.get('CDELT1')) * (np.arange(n) + 1 - h.get('CRPIX1', 1.0))


TARGET_SLITS = None


def target_rows(objtab, flux):
    """rows (U, L) of the target in reduced_sci for one frame: brightest extracted object, and the brightest
    object in the other slit of the same pair_id.  U = slit with larger ytop (higher on the raw CCD)."""
    t = Table(objtab)
    med = np.nanmedian(flux, axis=1)
    rowcols = [c for c in t.colnames if c.startswith('row_')]
    entries = []  # (row, slit index in table)
    for i in range(len(t)):
        for c in rowcols:
            v = t[c][i]
            if not np.ma.is_masked(v) and v is not None and int(v) >= 0:
                entries.append((int(v), i, c.split('_')[1]))
    if TARGET_SLITS:  # per-run override: restrict to the target's slit pair (brightest object may be a field star)
        entries = [e for e in entries if int(t['slit_id'][e[1]]) in TARGET_SLITS]
    best = max(entries, key=lambda e: med[e[0]])
    i0 = best[1]
    pid = t['pair_id'][i0]
    other = [e for e in entries if t['pair_id'][e[1]] == pid and e[1] != i0]
    if not other:
        raise RuntimeError('partner beam not found')
    e2 = max(other, key=lambda e: med[e[0]])
    a, b = (best, e2) if t['ytop'][best[1]] > t['ytop'][e2[1]] else (e2, best)
    info = dict(slit_U=int(t['slit_id'][a[1]]), slit_L=int(t['slit_id'][b[1]]), ytop_U=float(t['ytop'][a[1]]),
                ytop_L=float(t['ytop'][b[1]]), obj_U=float(t[f'object_{a[2]}'][a[1]]),
                obj_L=float(t[f'object_{b[2]}'][b[1]]), objn_U=a[2])
    return a[0], b[0], info


def sky_line_offset(wave, sky, line=5577.338, hw=30.0):
    """centroid offset [A] of the [O I] 5577 sky line in the rectified sky model summed over both target slits
    (the line image is the box-shaped slit image; continuum = median of 30-60 A away; NaN if undetected)."""
    m = (wave > line - hw) & (wave < line + hw)
    c = ((wave > line - 2 * hw) & (wave < line - hw)) | ((wave > line + hw) & (wave < line + 2 * hw))
    if m.sum() < 7 or c.sum() < 5:
        return np.nan
    s = sky[m] - np.nanmedian(sky[c])
    noise = 1.4826 * np.nanmedian(np.abs(sky[c] - np.nanmedian(sky[c]))) + 1e-9
    if np.nanmax(s) < 5 * noise:
        return np.nan
    s = np.where(s > 0.2 * np.nanmax(s), s, 0.0)
    return float((wave[m] * s).sum() / s.sum() - line)


def load_run(run):
    W = os.path.join(os.getcwd(), 'work', run)
    F = json.load(open(os.path.join(W, 'frames.json')))
    groups = json.load(open(os.path.join(W, 'sci_groups.json')))
    sci = F['sci']
    frames = {}
    pipe = {}
    for name, idx in groups:
        d = os.path.join(W, 'sci', name)
        if not os.path.exists(os.path.join(d, 'reduced_sci_pmos.fits')):
            print('missing', name)
            continue
        rs = fits.open(os.path.join(d, 'reduced_sci_pmos.fits'))
        re_ = fits.open(os.path.join(d, 'reduced_error_sci_pmos.fits'))
        ot = fits.open(os.path.join(d, 'object_table_sci_pmos.fits'))
        sk = fits.open(os.path.join(d, 'mapped_sky_sci_pmos.fits'))
        for k in range(1, len(rs)):
            h = rs[k].header
            mjd = float(h['MJD-OBS'])
            i = min(range(len(sci)), key=lambda j: abs(sci[j]['mjd'] - mjd))
            assert abs(sci[i]['mjd'] - mjd) * 86400 < 1, 'frame match failed'
            if i in frames and name.startswith('single'):
                continue  # keep the version reduced within its proper pair
            fl = rs[k].data.astype(float)
            er = re_[k].data.astype(float)
            rU, rL, info = target_rows(ot[k].data, fl)
            wave = wave_of(h, fl.shape[1])
            skyd = sk[k].data.astype(float)
            tt = Table(ot[k].data)
            skyrows = []
            for j in range(len(tt)):
                if int(tt['slit_id'][j]) in (info['slit_U'], info['slit_L']):
                    p0, ln = int(tt['position'][j]), int(tt['length'][j])
                    skyrows.append(np.nansum(skyd[p0 + 3:p0 + ln - 3], axis=0))
            frames[i] = dict(i=i, group=name, wave=wave, FU=fl[rU], EU=er[rU], FL=fl[rL], EL=er[rL],
                             skyU=skyrows[0], skyL=skyrows[1], reta=float(h['HIERARCH ESO INS RETA4 ROT']),
                             mjd=mjd, exptime=float(h['EXPTIME']), info=info)
        if name.startswith('pair'):
            v = fits.open(os.path.join(d, 'reduced_v_sci_pmos.fits'))[0]
            ve = fits.open(os.path.join(d, 'reduced_error_v_sci_pmos.fits'))[0] if os.path.exists(
                os.path.join(d, 'reduced_error_v_sci_pmos.fits')) else None
            otp = Table.read(os.path.join(d, 'object_table_pol_sci_pmos.fits'))
            rows = [r for r in otp['row_stokes_1'] if not np.ma.is_masked(r)] if 'row_stokes_1' in otp.colnames else []
            # pipeline Stokes row of the target: the one whose slit holds our U beam
            fr = frames[idx[0]]
            col = 'row_stokes_' + fr['info']['objn_U']
            sel = [int(otp[col][j]) for j in range(len(otp))
                   if int(otp['slit_id'][j]) == fr['info']['slit_U'] and not np.ma.is_masked(otp[col][j])]
            rr = sel[0] if sel else 0
            pipe[name] = dict(V=v.data[rr].astype(float), wave=wave_of(v.header, v.data.shape[1]))
    return F, frames, pipe


def main(run):
    global T0_BJD
    R = RUNS[run]
    T0_BJD = R.get('t0_bjd', 2460614.0)  # per-run ARBITRARY phase zero (default: the RE J0317-853 one)
    global TARGET_SLITS
    TARGET_SLITS = R.get('target_slits')
    F, frames, pipe = load_run(run)
    sci = F['sci']
    ra, dec = None, None
    h0 = fits.getheader(sci[0]['raw'])
    ra, dec = float(h0['RA']), float(h0['DEC'])
    out = os.path.join(os.getcwd(), 'reduced', R['outsub'])
    os.makedirs(out, exist_ok=True)
    os.makedirs(os.path.join(out, 'frames'), exist_ok=True)
    os.makedirs(os.path.join(out, 'pairs'), exist_ok=True)
    idx = sorted(frames)
    wave = frames[idx[0]]['wave']
    for i in idx:
        assert np.allclose(frames[i]['wave'], wave), 'wavelength grids differ between pair reductions'
    nw = len(wave)
    if R.get('wrange'):  # optional valid range (arc scale): beam spectra set to NaN outside (e.g. FORS1 1999 red edge)
        bad = (wave < R['wrange'][0]) | (wave > R['wrange'][1])
        for i in idx:
            for key in ('FU', 'EU', 'FL', 'EL'):
                frames[i][key] = np.where(bad, np.nan, frames[i][key])
    tag = f"{R['slug']}_{R['outsub']}"
    # ---- per-frame quantities
    for i in idx:
        f = frames[i]
        f['bjd'] = float(bjd_tdb(f['mjd'] + f['exptime'] / 2 / 86400, ra, dec))
        f['R'], f['VR'] = ratio(f['FU'], f['EU'] ** 2, f['FL'], f['EL'] ** 2)
        f['sky5577'] = sky_line_offset(wave, f['skyU'] + f['skyL'])
        f['sky6300'] = sky_line_offset(wave, f['skyU'] + f['skyL'], line=6300.304)
        f['paired'] = any(i in p for p in F['pairs'])
    # ---- wavelength zero point from the [O I] 5577 sky line (constant shift, no resampling)
    off5577 = np.nanmedian([frames[i]['sky5577'] for i in idx])
    off6300 = np.nanmedian([frames[i]['sky6300'] for i in idx])
    wshift = -off5577 if np.isfinite(off5577) else 0.0
    wave_arc = wave.copy()
    wave = wave + wshift
    # ---- pairs
    pairs = []
    for k, (a, b) in enumerate(F['pairs']):
        if a not in frames or b not in frames:
            continue
        fa, fb = frames[a], frames[b]
        p45, p315 = (fa, fb) if round(fa['reta']) == 45 else (fb, fa)
        assert round(p315['reta']) == 315
        V, VV = pair_vi(p45['R'], p45['VR'], p315['R'], p315['VR'])
        eps = 0.5 * (p45['R'] + p315['R'])
        I = 0.5 * (fa['FU'] + fa['FL'] + fb['FU'] + fb['FL'])
        VI_ = 0.25 * (fa['EU'] ** 2 + fa['EL'] ** 2 + fb['EU'] ** 2 + fb['EL'] ** 2)
        name = 'pair%02d' % k
        pv = pipe.get(name)
        pc = dict()
        if pv is not None:
            m = np.isfinite(V) & np.isfinite(pv['V']) & (wave > 3800)
            pc = dict(corr=float(np.corrcoef(V[m], pv['V'][m])[0, 1]),
                      maxabs_sum=float(np.nanmax(np.abs(V[m] + pv['V'][m]))),
                      rms_sum=float(np.sqrt(np.nanmean((V[m] + pv['V'][m]) ** 2))))
        pairs.append(dict(k=k, frames=[a, b], V=V, VV=VV, eps=eps, I=I, VI=VI_,
                          bjd=0.5 * (fa['bjd'] + fb['bjd']),
                          span=(max(fa['mjd'], fb['mjd']) - min(fa['mjd'], fb['mjd'])) * 86400 + fb['exptime'],
                          order=f"{int(fa['reta'])},{int(fb['reta'])}", pipe=pv, pipecmp=pc))
    npair = len(pairs)
    variable = R.get('period') is not None
    clip = R.get('clip', None if variable else 5.0)  # per-run override
    # ---- averages
    Vm, VVm, nrejV = wmean([p['V'] for p in pairs], [p['VV'] for p in pairs], clip=clip)
    Im, VIm, _ = wmean([p['I'] for p in pairs], [p['VI'] for p in pairs], clip=clip)
    Vstack = np.array([p['V'] for p in pairs])
    emp = np.nanstd(Vstack, axis=0, ddof=1) / np.sqrt(npair) if npair > 1 else np.full(nw, np.nan)
    # eps: instrumental term, average over pairs (time variability of V cancels to first order because the
    # angle order alternates (315,45),(45,315),...)
    epsm, epsv, nrejE = wmean([p['eps'] for p in pairs], [p['VV'] for p in pairs], clip=5.0)
    # ---- null from consecutive pairs
    nulls = []
    for j in range(0, npair - 1, 2):
        pa, pb = pairs[j], pairs[j + 1]
        nulls.append(dict(pairs=[pa['k'], pb['k']], N=0.5 * (pa['V'] - pb['V']), NV=0.25 * (pa['VV'] + pb['VV']),
                          bjd=0.5 * (pa['bjd'] + pb['bjd'])))
    if nulls:
        Nm, NVm, _ = wmean([n['N'] for n in nulls], [n['NV'] for n in nulls], clip=None)
    else:
        Nm, NVm = np.full(nw, np.nan), np.full(nw, np.nan)
    # ---- per-frame V/I by beam swapping
    for i in idx:
        f = frames[i]
        s = 1.0 if round(f['reta']) == 45 else -1.0
        f['VIF'] = s * (f['R'] - epsm)
        f['VIF_V'] = f['VR'] + epsv
    # ---- statistics
    band = (wave > 4000) & (wave < 6400)
    stats = dict(run=run, n_frames=len(idx), n_pairs=npair, n_nullgroups=len(nulls),
                 nrej_V_clip=nrejV, median_sigma_VI_avg=float(np.nanmedian(np.sqrt(VVm[band]))),
                 median_emp_over_formal=float(np.nanmedian(emp[band] / np.sqrt(VVm[band]))) if npair > 2 else None,
                 null_chi2_red=float(np.nanmean(Nm[band] ** 2 / NVm[band])) if nulls else None,
                 null_rms=float(np.sqrt(np.nanmean(Nm[band] ** 2))) if nulls else None,
                 eps_median=float(np.nanmedian(epsm[band])),
                 eps_pair_scatter_over_formal=float(np.nanmedian(
                     np.nanstd([p['eps'] for p in pairs], axis=0, ddof=1)[band] / np.nanmedian(
                         np.sqrt([p['VV'][band] for p in pairs]), axis=0))) if npair > 2 else None,
                 sky5577_offset_A=[round(frames[i]['sky5577'], 2) for i in idx],
                 sky6300_offset_A=[round(frames[i]['sky6300'], 2) for i in idx],
                 pipeline_corr=[round(p['pipecmp'].get('corr', np.nan), 5) for p in pairs],
                 pipeline_rms_of_sum=[float('%.2e' % p['pipecmp'].get('rms_sum', np.nan)) for p in pairs],
                 beams=frames[idx[0]]['info'], wave_shift_A=float(wshift),
                 sky6300_residual_after_shift_A=float(off6300 + wshift))
    # ---- headers
    def conv_header(h):
        h['VSIGN'] = (VSIGN, 'sign of V/I in this file')
        h['VDEF'] = ('VI=0.5*[R(RETA=45)-R(RETA=315)]', 'difference method per pair')
        h['RDEF'] = ('R=(F_U-F_L)/(F_U+F_L)', 'normalised beam difference of one frame')
        h['BEAM_U'] = ('larger raw-CCD y (pipeline top=ordinary)', 'F_U')
        h['BEAM_L'] = ('smaller raw-CCD y (pipeline bottom)', 'F_L')
        h['SLIT_U'] = (frames[idx[0]]['info']['slit_U'], 'pipeline slit_id of F_U')
        h['SLIT_L'] = (frames[idx[0]]['info']['slit_L'], 'pipeline slit_id of F_L')
        h['RETAKEY'] = ('HIERARCH ESO INS RETA4 ROT', '45 or 315 (=-45) deg, quarter-wave plate')
        h['PIPESIGN'] = (-1, 'ESO fors_pmos_science V/I = PIPESIGN x this V/I')
        h['FLUXCAL'] = ('NONE', 'I in ADU/s per bin, flat-fielded, response NOT removed')
        h['WAVEREF'] = ('AIR', 'wavelengths in air, Angstrom, not barycentric corrected')
        h['OBJECT'] = R['target']
        h['PROG'] = R['prog']
        h['GRISM'] = R['grism']
        h['CHIP'] = R['chip']
        h['INSTRUME'] = R.get('instrument', 'FORS2')
        h['REDDATE'] = datetime.date.today().isoformat()
        h['REDCODE'] = ('pmosred.py, combine.py', 'ESO FORS 5.8.8 via esorex (fors-kit 5.8.8)')
        h['CRVAL1'] = wave[0]
        h['CDELT1'] = wave[1] - wave[0]
        h['CRPIX1'] = 1.0
        h['CTYPE1'] = 'AWAV'
        h['WAVESHFT'] = (round(float(wshift), 3), 'A added to arc scale (from [OI]5577 sky line)')
        if np.isfinite(off6300):
            h['SKY6300R'] = (round(float(off6300 + wshift), 3), 'A, residual of [OI]6300 after shift')
        h['CUNIT1'] = 'Angstrom'
        if variable:
            h['PERIOD'] = (R['period'], 's, rotation period used for phases')
            h['T0BJD'] = (T0_BJD, 'ARBITRARY phase zero, BJD_TDB; not an ephemeris')
        return h

    # ---- frames file
    ph = fits.Header()
    conv_header(ph)
    meta = Table()
    meta['IDX'] = idx
    meta['RAWFILE'] = [os.path.basename(sci[i]['raw']) for i in idx]
    meta['DATE_OBS'] = [sci[i]['date'] for i in idx]
    meta['MJD_OBS'] = [frames[i]['mjd'] for i in idx]
    meta['EXPTIME'] = [frames[i]['exptime'] for i in idx]
    meta['BJD_TDB_MID'] = [frames[i]['bjd'] for i in idx]
    meta['RETA'] = [frames[i]['reta'] for i in idx]
    meta['PAIRED'] = [frames[i]['paired'] for i in idx]
    meta['NCR'] = [sci[i].get('ncr', -1) for i in idx]
    meta['SKY5577_OFF'] = [frames[i]['sky5577'] for i in idx]
    meta['AIRMASS'] = [sci[i].get('airm') or np.nan for i in idx]
    meta['FWHM_DIMM'] = [sci[i].get('seeing') or np.nan for i in idx]
    if variable:
        meta['PHASE'] = [((frames[i]['bjd'] - T0_BJD) * 86400 / R['period']) % 1 for i in idx]
    hl = [fits.PrimaryHDU(header=ph), fits.BinTableHDU(meta, name='FRAMES')]
    for key, nm in [('FU', 'F_U'), ('EU', 'F_U_ERR'), ('FL', 'F_L'), ('EL', 'F_L_ERR'), ('VIF', 'VI_FRAME')]:
        hh = conv_header(fits.Header())
        hl.append(fits.ImageHDU(np.array([frames[i][key] for i in idx], dtype=np.float32), header=hh, name=nm))
    hl.append(fits.ImageHDU(np.array([np.sqrt(frames[i]['VIF_V']) for i in idx], dtype=np.float32),
                            header=conv_header(fits.Header()), name='VI_FRAME_ERR'))
    hl.append(fits.ImageHDU(np.array([epsm, np.sqrt(epsv)], dtype=np.float32), header=conv_header(fits.Header()),
                            name='EPS'))
    fits.HDUList(hl).writeto(os.path.join(out, f'{tag}_frames.fits'), overwrite=True)
    with open(os.path.join(out, 'frames', 'frames.txt'), 'w') as fo:
        fo.write(f'# {R["target"]} {R["grism"]} {R["prog"]}: per-frame metadata. BJD_TDB at mid-exposure (MJD-OBS + EXPTIME/2).\n')
        fo.write('# ' + ' '.join(meta.colnames) + '\n')
        for r in meta:
            fo.write(' '.join(str(x) for x in r) + '\n')
    for n, i in enumerate(idx):
        f = frames[i]
        hdr = (f'{R["target"]} {R["grism"]} frame {n:02d} raw {os.path.basename(sci[i]["raw"])} RETA4 {f["reta"]:.0f} '
               f'BJD_TDB_mid {f["bjd"]:.6f} exptime {f["exptime"]:.1f}s paired {f["paired"]}\n'
               f'F_U = beam at larger raw-CCD y (pipeline ordinary, slit {f["info"]["slit_U"]}); F_L = other beam; '
               f'ADU/s per bin, flat-fielded, not flux calibrated.\n'
               f'VI_FRAME = s*(R-eps), s=+1 (45) / -1 (315), IAU sign ({VSIGN}).\n'
               'wave_air_A F_U F_U_err F_L F_L_err VI_frame VI_frame_err')
        np.savetxt(os.path.join(out, 'frames', f'frame{n:02d}_beams.dat'),
                   np.c_[wave, f['FU'], f['EU'], f['FL'], f['EL'], f['VIF'], np.sqrt(f['VIF_V'])],
                   fmt='%.3f %.6e %.3e %.6e %.3e %.6f %.6f', header=hdr)
    # ---- pairs file
    pm = Table()
    pm['PAIR'] = [p['k'] for p in pairs]
    pm['FRAME_A'] = [p['frames'][0] for p in pairs]
    pm['FRAME_B'] = [p['frames'][1] for p in pairs]
    pm['ORDER'] = [p['order'] for p in pairs]
    pm['BJD_TDB_MID'] = [p['bjd'] for p in pairs]
    pm['SPAN_S'] = [p['span'] for p in pairs]
    pm['MED_VI_4000_6400'] = [float(np.nanmedian(p['V'][band])) for p in pairs]
    pm['PIPE_CORR'] = [p['pipecmp'].get('corr', np.nan) for p in pairs]
    if variable:
        pm['PHASE'] = [((p['bjd'] - T0_BJD) * 86400 / R['period']) % 1 for p in pairs]
    hl = [fits.PrimaryHDU(header=conv_header(fits.Header())), fits.BinTableHDU(pm, name='PAIRS')]
    for key, nm, fn in [('I', 'I', None), ('VI', 'I_ERR', np.sqrt), ('V', 'VI', None), ('VV', 'VI_ERR', np.sqrt)]:
        arr = np.array([fn(p[key]) if fn else p[key] for p in pairs], dtype=np.float32)
        hl.append(fits.ImageHDU(arr, header=conv_header(fits.Header()), name=nm))
    if pipe:
        hl.append(fits.ImageHDU(np.array([p['pipe']['V'] if p['pipe'] is not None else np.full(nw, np.nan)
                                          for p in pairs], dtype=np.float32),
                                header=conv_header(fits.Header()), name='VI_PIPELINE_RAWSIGN'))
    fits.HDUList(hl).writeto(os.path.join(out, f'{tag}_pairs.fits'), overwrite=True)
    for p in pairs:
        np.savetxt(os.path.join(out, 'pairs', f'pair{p["k"]:02d}.dat'),
                   np.c_[wave, p['I'], np.sqrt(p['VI']), p['V'], np.sqrt(p['VV'])], fmt='%.3f %.6e %.3e %.6f %.6f',
                   header=f'{R["target"]} {R["grism"]} pair {p["k"]} frames {p["frames"]} order(RETA) {p["order"]} '
                          f'BJD_TDB_mid {p["bjd"]:.6f} span {p["span"]:.0f}s\nV/I difference method, {VSIGN}\n'
                          'wave_air_A I(ADU/s/bin) I_err VI VI_err')
    # ---- average
    at = Table()
    at['WAVE'] = wave
    at['I'] = Im
    at['I_ERR'] = np.sqrt(VIm)
    at['VI'] = Vm
    at['VI_ERR'] = np.sqrt(VVm)
    at['VI_ERR_EMP'] = emp
    at['NULL'] = Nm
    at['NULL_ERR'] = np.sqrt(NVm)
    at['EPS'] = epsm
    hh = conv_header(fits.Header())
    hh['NPAIR'] = npair
    hh['NNULL'] = (len(nulls), 'null groups (consecutive pair couples)')
    hh['CLIP'] = (str(clip), 'per-pixel kappa clip of pairs in the average')
    hh['BJDFIRST'] = min(frames[i]['bjd'] for i in idx)
    hh['BJDLAST'] = max(frames[i]['bjd'] for i in idx)
    if variable:
        hh['COMMENT'] = 'Target varies with rotation: the average is a time average over the sequence only.'
    fits.HDUList([fits.PrimaryHDU(header=hh), fits.BinTableHDU(at, name='AVERAGE')]).writeto(
        os.path.join(out, f'{tag}_average.fits'), overwrite=True)
    np.savetxt(os.path.join(out, f'{tag}_average.dat'), np.c_[wave, Im, np.sqrt(VIm), Vm, np.sqrt(VVm), emp, Nm,
                                                               np.sqrt(NVm), epsm],
               fmt='%.3f %.6e %.3e %.6f %.6f %.6f %.6f %.6f %.6f',
               header=f'{R["target"]} {R.get("instrument", "FORS2")} {R["grism"]} {R["prog"]}, {npair} pairs, weighted mean (clip {clip}).\n'
                      f'V/I sign: {VSIGN}; VI = 0.5[R(45)-R(315)], R=(F_U-F_L)/(F_U+F_L), F_U = larger raw-CCD y.\n'
                      'I in ADU/s per bin (flat-fielded, not flux calibrated). NULL = mean of 0.5(V_pair(2j)-V_pair(2j+1)).\n'
                      'wave_air_A I I_err VI VI_err VI_err_empirical NULL NULL_err eps_instrumental')
    # ---- phase bins
    if variable:
        P = R['period']
        nb = 8
        pb = []
        for b in range(nb):
            lo, hi = b / nb, (b + 1) / nb
            fs = [i for i in idx if lo <= ((frames[i]['bjd'] - T0_BJD) * 86400 / P) % 1 < hi]
            ps = [p for p in pairs if lo <= ((p['bjd'] - T0_BJD) * 86400 / P) % 1 < hi]
            vf, vfv, _ = wmean([frames[i]['VIF'] for i in fs], [frames[i]['VIF_V'] for i in fs]) if fs else (
                np.full(nw, np.nan), np.full(nw, np.nan), 0)
            vp, vpv, _ = wmean([p['V'] for p in ps], [p['VV'] for p in ps]) if ps else (
                np.full(nw, np.nan), np.full(nw, np.nan), 0)
            If = np.nanmean([frames[i]['FU'] + frames[i]['FL'] for i in fs], axis=0) if fs else np.full(nw, np.nan)
            pb.append(dict(b=b, lo=lo, hi=hi, nf=len(fs), np=len(ps), vf=vf, vfe=np.sqrt(vfv), vp=vp, vpe=np.sqrt(vpv),
                           I=If))
            np.savetxt(os.path.join(out, f'{tag}_phasebin{b}.dat'),
                       np.c_[wave, If, vf, np.sqrt(vfv), vp, np.sqrt(vpv)], fmt='%.3f %.6e %.6f %.6f %.6f %.6f',
                       header=f'{R["target"]} {R["grism"]} phase bin {b}: [{lo:.3f},{hi:.3f}) with P={P} s, '
                              f'ARBITRARY T0 = BJD_TDB {T0_BJD} (no reliable absolute ephemeris).\n'
                              f'per-frame estimates: {len(fs)} frames; per-pair (difference method): {len(ps)} pairs '
                              f'(pair phase = mid-time; a pair spans ~0.2 P).\nV/I sign {VSIGN}\n'
                              'wave_air_A I_frames(ADU/s/bin) VI_perframe VI_perframe_err VI_pairs VI_pairs_err')
        t = Table()
        t['BIN'] = [p['b'] for p in pb]
        t['PHASE_LO'] = [p['lo'] for p in pb]
        t['PHASE_HI'] = [p['hi'] for p in pb]
        t['N_FRAMES'] = [p['nf'] for p in pb]
        t['N_PAIRS'] = [p['np'] for p in pb]
        hl = [fits.PrimaryHDU(header=conv_header(fits.Header())), fits.BinTableHDU(t, name='BINS')]
        for key, nm in [('vf', 'VI_PERFRAME'), ('vfe', 'VI_PERFRAME_ERR'), ('vp', 'VI_PAIRS'), ('vpe', 'VI_PAIRS_ERR'),
                        ('I', 'I')]:
            hl.append(fits.ImageHDU(np.array([p[key] for p in pb], dtype=np.float32), header=conv_header(fits.Header()),
                                    name=nm))
        fits.HDUList(hl).writeto(os.path.join(out, f'{tag}_phasebins.fits'), overwrite=True)
        stats['phasebins'] = [(p['b'], p['nf'], p['np']) for p in pb]
    # ---- plots
    plot(out, tag, R, wave, Im, VIm, Vm, VVm, Nm, NVm, epsm, pairs, frames, idx, variable,
         pb if variable else None)
    json.dump(stats, open(os.path.join(out, f'{tag}_stats.json'), 'w'), indent=1, default=str)
    print(json.dumps({k: v for k, v in stats.items() if k not in ('sky5577_offset_A', 'pipeline_rms_of_sum')},
                     default=str))
    print('sky5577 offsets', stats['sky5577_offset_A'])
    print('sky6300 offsets', stats['sky6300_offset_A'])
    return stats


def smooth(y, n=3):
    if n <= 1:
        return y
    k = np.ones(n) / n
    return np.convolve(np.nan_to_num(y), k, mode='same')


def plot(out, tag, R, wave, Im, VIm, Vm, VVm, Nm, NVm, epsm, pairs, frames, idx, variable, pb):
    m = wave > 3600
    fig, ax = plt.subplots(3, 1, figsize=(11, 9), sharex=True, gridspec_kw=dict(height_ratios=[1, 1.3, 1]))
    ax[0].plot(wave[m], Im[m], 'k', lw=0.8)
    ax[0].set_ylabel('I [ADU/s/bin]\n(not flux calibrated)')
    ax[0].set_title(f"{R['target']}  {R.get('instrument', 'FORS2')} {R['grism']}  {R['prog']}  ({len(pairs)} pairs)")
    ax[1].fill_between(wave[m], 100 * (Vm - np.sqrt(VVm))[m], 100 * (Vm + np.sqrt(VVm))[m], color='C0', alpha=0.3,
                       lw=0)
    ax[1].plot(wave[m], 100 * Vm[m], 'C0', lw=0.8, label='V/I, mean of pairs (difference method)')
    ax[1].axhline(0, color='0.5', lw=0.5)
    ax[1].set_ylabel('V/I [%]  (IAU sign)')
    ax[1].legend(loc='best', fontsize=8)
    ax[2].plot(wave[m], 100 * Nm[m], 'C3', lw=0.8, label='null N (mean over pair couples)')
    ax[2].plot(wave[m], 100 * np.sqrt(NVm[m]), 'k:', lw=0.6, label='+-1 sigma')
    ax[2].plot(wave[m], -100 * np.sqrt(NVm[m]), 'k:', lw=0.6)
    ax[2].plot(wave[m], 100 * epsm[m], 'C2', lw=0.6, alpha=0.7, label='instrumental eps (not a null)')
    ax[2].axhline(0, color='0.5', lw=0.5)
    ax[2].set_ylabel('[%]')
    ax[2].set_xlabel('air wavelength [A]')
    ax[2].legend(loc='best', fontsize=8)
    if variable:
        ax[2].text(0.01, 0.03, 'null includes real rotational variability between pairs', transform=ax[2].transAxes,
                   fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(out, f'{tag}_I_VI_null.png'), dpi=110)
    plt.close()
    # per-pair V/I stack
    fig, ax = plt.subplots(figsize=(11, 6))
    off = 0
    step = max(0.02, 4 * np.nanmedian(np.abs(Vm[m]))) if not variable else 0.1
    for p in pairs:
        ax.plot(wave[m], 100 * (p['V'][m] + off), lw=0.6)
        ax.text(wave[m][-1] + 20, 100 * off, f"p{p['k']}", fontsize=7, va='center')
        off -= step
    ax.set_xlabel('air wavelength [A]')
    ax.set_ylabel(f'V/I [%] (IAU), pairs offset by {100 * step:.0f}%')
    ax.set_title(f"{R['target']} {R['grism']}: V/I per pair (time increases downwards)")
    plt.tight_layout()
    plt.savefig(os.path.join(out, f'{tag}_VI_pairs.png'), dpi=110)
    plt.close()
    if variable and pb is not None:
        fig, ax = plt.subplots(len(pb), 1, figsize=(10, 2.0 * len(pb)), sharex=True)
        for a, p in zip(ax, pb):
            if p['nf']:
                a.plot(wave[m], 100 * smooth(p['vf'])[m], 'C0', lw=0.8, label=f"per-frame ({p['nf']} frames)")
            if p['np']:
                a.plot(wave[m], 100 * smooth(p['vp'])[m], 'C1', lw=0.8, alpha=0.8, label=f"pairs ({p['np']})")
            a.axhline(0, color='0.5', lw=0.5)
            a.set_ylabel(f"phase {p['lo']:.3f}-{p['hi']:.3f}\nV/I [%]", fontsize=8)
            a.legend(loc='upper left', fontsize=7)
        ax[0].set_title(f"{R['target']} {R['grism']}: phase bins, P = {R['period']} s, ARBITRARY T0 = BJD_TDB {T0_BJD} "
                        f"(3-bin boxcar for display)", fontsize=9)
        ax[-1].set_xlabel('air wavelength [A]')
        plt.tight_layout()
        plt.savefig(os.path.join(out, f'{tag}_phasebins.png'), dpi=100)
        plt.close()
        # dynamic per-frame V/I
        ph = np.array([((frames[i]['bjd'] - T0_BJD) * 86400 / R['period']) for i in idx])
        V2 = np.array([frames[i]['VIF'] for i in idx])
        fig, ax = plt.subplots(figsize=(10, 6))
        ax.imshow(100 * V2[:, m], aspect='auto', origin='lower', cmap='RdBu_r', vmin=-15, vmax=15,
                  extent=[wave[m][0], wave[m][-1], 0, len(idx)])
        ax.set_yticks(np.arange(len(idx)) + 0.5)
        ax.set_yticklabels([f'{x:.2f}' for x in ph], fontsize=6)
        ax.set_ylabel('cycle number since arbitrary T0 (per frame)')
        ax.set_xlabel('air wavelength [A]')
        ax.set_title(f"{R['target']} {R['grism']}: per-frame V/I [%] (beam swapping), time upwards")
        plt.tight_layout()
        plt.savefig(os.path.join(out, f'{tag}_VI_perframe_dynamic.png'), dpi=100)
        plt.close()


if __name__ == '__main__':
    main(sys.argv[1])
