#!/usr/bin/env python
"""Science-grade reduction driver for FORS2 PMOS circular spectropolarimetry (quarter-wave plate).

Steps (python pmosred.py RUN STEP [STEP ...]; STEP in prep, bias, calib, sci, all):
  prep  : select frames (runs.py windows), write frames.json, CR-clean the science frames (crclean.py)
  bias  : esorex fors_bias  -> MASTER_BIAS
  calib : esorex fors_pmos_calib (screen flats + arcs at both retarder angles) -> normalised flat, curvature,
          slit location, dispersion solution, wavelength map
  sci   : esorex fors_pmos_science once per PAIR of consecutive exposures at retarder angles -45/+45
          (flat-field, local sky subtraction, optimal extraction, both beams of each frame); the pipeline's own
          V/I per pair is kept for cross-checking.  Single unpaired frames are reduced together with the nearest
          frame of opposite angle only for their beam spectra (flag PAIRED=False).
The polarimetry itself (difference method, per-frame beam swapping, null, averages, phase bins) is done by
combine.py from the per-frame beam spectra.
Work directory: ./work/<RUN>/ under the current directory (scratch, large; reduce.py deletes the bulk).
All esorex calls under nice -n 10.  ESO pipeline: $ESOPIPE (prefix with bin/esorex and lib/esopipes-plugins/fors-*).
"""
import sys, os, glob, json, subprocess, shutil
import numpy as np
from astropy.io import fits
from astropy.time import Time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from runs import RUNS
import crclean

HERE = os.path.dirname(os.path.abspath(__file__))
ESO = os.environ.get('ESOPIPE', os.path.join(os.getcwd(), 'esopipe'))
ESOREX = os.path.join(ESO, 'bin', 'esorex')


def plugin_dir():
    c = glob.glob(os.path.join(ESO, 'lib', 'esopipes-plugins', 'fors-*'))
    return c[0] if c else None


def hdr(f):
    return fits.getheader(f)


def in_win(date, win):
    return win is None or win[0] <= date[:16] <= win[1]


def select(run):
    R = RUNS[run]
    sd = R['rawdir']
    sel = dict(sci=[], flat=[], arc=[], bias=[], static={})
    for f in sorted(glob.glob(os.path.join(sd, '*.fits'))):
        h = hdr(f)
        pc = h.get('HIERARCH ESO PRO CATG', '')
        if pc:
            g = h.get('HIERARCH ESO INS GRIS1 NAME', '')
            ch = h.get('HIERARCH ESO DET CHIP1 ID', '')
            if pc in ('GRISM_TABLE', 'MASTER_LINECAT') and g != R['grism']:
                continue
            if pc == 'MASTER_DISTORTION_TABLE' and (g != R['grism'] or (ch and ch != R['chip'])):
                continue
            sel['static'][pc] = f
            continue
        if h.get('NAXIS', 0) != 2:
            continue
        typ = h.get('HIERARCH ESO DPR TYPE', '')
        chip = h.get('HIERARCH ESO DET CHIP1 ID', '')
        if chip != R['chip']:
            continue
        date = h.get('DATE-OBS', '')
        gris = h.get('HIERARCH ESO INS GRIS1 NAME', '')
        if typ in R.get('sci_types', ['OBJECT']) and gris == R['grism'] and in_win(date, R['sci']) and \
                h.get('HIERARCH ESO DPR TECH', '') == 'POLARIMETRY':
            sel['sci'].append(f)
        elif typ == 'FLAT,LAMP' and gris == R['grism'] and in_win(date, R.get('calflat', R['cal'])) and \
                (R.get('flat_reta') is None or round(reta_of(h)) % 360 in R['flat_reta']):
            sel['flat'].append(f)
        elif typ == 'WAVE,LAMP' and gris == R['grism'] and in_win(date, R['cal']):
            sel['arc'].append(f)
        elif typ == 'BIAS' and in_win(date, R['bias']):
            sel['bias'].append(f)
    # keep only calibration frames with the science frames' shape (NAXIS1, NAXIS2); calibrations
    # from the eso_fetch TAP fallback (old FORS1 data) mix readout windows, which broke crclean.bias_stats
    if sel['sci']:
        shp = (hdr(sel['sci'][0]).get('NAXIS1'), hdr(sel['sci'][0]).get('NAXIS2'))
        for k in ('bias', 'flat', 'arc'):
            sel[k] = [f for f in sel[k] if (hdr(f).get('NAXIS1'), hdr(f).get('NAXIS2')) == shp]
    sel['bias'] = sel['bias'][:20]
    for k, v in R.get('static_override', {}).items():  # e.g. FORS1 1999: no CalSelector static calibrations
        sel['static'][k] = v
    return sel


def reta_of(h):
    """quarter-wave retarder angle [deg]: INS RETA4 ROT if present (FORS2, FORS1 >= ~2001); otherwise (FORS1 1999)
    INS RETA4 POSANG - INS WOLL POSANG, mod 360 (gives 45/315 for the 1999 science and calibration frames).
    The pipeline's own POSANG fallback (fors_pmos_science.c l.3675-3683) needs ADA POSANG and doubles the angle, so pmosred writes RETA4 ROT into the
    CR-cleaned copies instead."""
    if 'HIERARCH ESO INS RETA4 ROT' in h:
        return float(h['HIERARCH ESO INS RETA4 ROT'])
    return (float(h['HIERARCH ESO INS RETA4 POSANG']) - float(h.get('HIERARCH ESO INS WOLL POSANG', 0.0))) % 360


def wd(run):
    d = os.path.join(os.getcwd(), 'work', run)
    os.makedirs(d, exist_ok=True)
    return d


def esorex(recipe, sof, outdir, params=(), log=None):
    os.makedirs(outdir, exist_ok=True)
    cmd = ['nice', '-n', '10', ESOREX, f'--recipe-dir={plugin_dir()}', f'--output-dir={outdir}',
           f'--log-dir={outdir}', '--log-file=esorex.log', '--suppress-prefix=TRUE', '--msg-level=warning',
           recipe] + list(params) + [sof]
    env = dict(os.environ)
    env['LD_LIBRARY_PATH'] = os.path.join(ESO, 'lib') + ':' + env.get('LD_LIBRARY_PATH', '')
    env['OMP_NUM_THREADS'] = '2'
    r = subprocess.run(cmd, cwd=outdir, env=env, capture_output=True, text=True)
    with open(os.path.join(outdir, f'{recipe}.cmd.txt'), 'w') as fo:
        fo.write(' '.join(cmd) + '\n\nSTDOUT\n' + r.stdout + '\nSTDERR\n' + r.stderr)
    if r.returncode != 0:
        raise RuntimeError(f'{recipe} failed (rc {r.returncode}), see {outdir}/esorex.log\n' + r.stderr[-2000:])
    return r


def write_sof(path, items):
    with open(path, 'w') as f:
        for fn, tag in items:
            f.write(f'{fn} {tag}\n')
    return path


def step_prep(run):
    R = RUNS[run]
    W = wd(run)
    sel = select(run)
    sci = []
    for f in sel['sci']:
        h = hdr(f)
        sci.append(dict(raw=f, date=h['DATE-OBS'], mjd=float(h['MJD-OBS']), exptime=float(h['EXPTIME']),
                        reta=round(reta_of(h), 2), tpl_start=h.get('HIERARCH ESO TPL START', ''),
                        expno=h.get('HIERARCH ESO TPL EXPNO', None), airm=h.get('HIERARCH ESO TEL AIRM START', None),
                        seeing=h.get('HIERARCH ESO TEL AMBI FWHM START', None)))
    sci.sort(key=lambda r: r['mjd'])
    print(f'{run}: {len(sci)} science, {len(sel["flat"])} flats, {len(sel["arc"])} arcs, {len(sel["bias"])} bias, '
          f'static {sorted(sel["static"])}')
    # CR cleaning
    os.makedirs(os.path.join(W, 'crclean'), exist_ok=True)
    mb, rn = crclean.bias_stats(sel['bias'][:10])
    for r in sci:
        out = os.path.join(W, 'crclean', os.path.basename(r['raw']))
        if not os.path.exists(out):
            r['ncr'] = crclean.clean(r['raw'], out, mb, rn)
            if 'HIERARCH ESO INS RETA4 ROT' not in hdr(r['raw']):
                with fits.open(out, mode='update') as hd:
                    hd[0].header['HIERARCH ESO INS RETA4 ROT'] = (float(round(r['reta'])),
                                                                  'added: RETA4 POSANG - WOLL POSANG (pmosred)')
        else:
            r['ncr'] = int(fits.getheader(out).get('CRNPIX', -1))
        r['clean'] = out
        print(f"  {os.path.basename(r['raw'])} reta {r['reta']:5.1f} exp {r['exptime']:.0f} CR pixels {r['ncr']}")
    # pairing: consecutive frames with opposite angles, gap < 2*exptime + 240 s, each frame used once
    pairs, used = [], set()
    for i in range(len(sci) - 1):
        if i in used:
            continue
        a, b = sci[i], sci[i + 1]
        dt = (b['mjd'] - a['mjd']) * 86400
        if (a['reta'] % 180) != (b['reta'] % 180) and dt < 2 * a['exptime'] + 240:
            pairs.append([i, i + 1])
            used.update([i, i + 1])
    singles = [i for i in range(len(sci)) if i not in used]
    json.dump(dict(run=run, cfg=R, sel=sel, sci=sci, pairs=pairs, singles=singles, rn_adu=rn),
              open(os.path.join(W, 'frames.json'), 'w'), indent=1)
    print(f'  pairs {pairs}\n  singles {singles}  read noise {rn:.2f} ADU')


def load(run):
    return json.load(open(os.path.join(wd(run), 'frames.json')))


def step_bias(run):
    W = wd(run)
    F = load(run)
    sof = write_sof(os.path.join(W, 'bias.sof'), [(f, 'BIAS') for f in F['sel']['bias']])
    esorex('fors_bias', sof, os.path.join(W, 'bias'))


def static_items(F, keys):
    st = F['sel']['static']
    return [(st[k], k) for k in keys if k in st]


def step_calib(run, extra=()):
    W = wd(run)
    F = load(run)
    items = [(f, 'SCREEN_FLAT_PMOS') for f in F['sel']['flat']] + [(f, 'LAMP_PMOS') for f in F['sel']['arc']]
    items += [(os.path.join(W, 'bias', 'master_bias.fits'), 'MASTER_BIAS')]
    items += static_items(F, ['GRISM_TABLE', 'MASTER_LINECAT', 'MASTER_DISTORTION_TABLE'])
    sof = write_sof(os.path.join(W, 'calib.sof'), items)
    out = os.path.join(W, 'calib')
    if os.path.isdir(out):
        shutil.rmtree(out)
    esorex('fors_pmos_calib', sof, out, params=list(extra) + list(RUNS[run].get('calib_params', [])))


SCI_PARAMS = ['--flatfield=TRUE', '--skylocal=TRUE', '--ext_mode=1', '--skyalign=-1', '--ext_radius=24', '--time_normalise=TRUE']


def step_sci(run, extra=()):
    W = wd(run)
    F = load(run)
    C = os.path.join(W, 'calib')
    cal = [(os.path.join(W, 'bias', 'master_bias.fits'), 'MASTER_BIAS'),
           (os.path.join(C, 'master_norm_flat_pmos.fits'), 'MASTER_NORM_FLAT_PMOS'),
           (os.path.join(C, 'curv_coeff_pmos.fits'), 'CURV_COEFF_PMOS'),
           (os.path.join(C, 'slit_location_pmos.fits'), 'SLIT_LOCATION_PMOS'),
           (os.path.join(C, 'disp_coeff_pmos.fits'), 'DISP_COEFF_PMOS')]
    cal += static_items(F, ['GRISM_TABLE'])
    sci = F['sci']
    groups = [('pair%02d' % k, p) for k, p in enumerate(F['pairs'])]
    # unpaired frames: reduce with the nearest frame of the opposite angle (beam spectra only)
    for s in F['singles']:
        opp = [j for j in range(len(sci)) if (sci[j]['reta'] % 180) != (sci[s]['reta'] % 180)]
        j = min(opp, key=lambda j: abs(sci[j]['mjd'] - sci[s]['mjd']))
        groups.append(('single%02d' % s, sorted([s, j])))
    for name, idx in groups:
        out = os.path.join(W, 'sci', name)
        if os.path.exists(os.path.join(out, 'reduced_sci_pmos.fits')):
            continue
        items = [(sci[i]['clean'], 'SCIENCE_PMOS') for i in idx] + cal
        sof = write_sof(os.path.join(W, f'sci_{name}.sof'), items)
        try:
            esorex('fors_pmos_science', sof, out, params=SCI_PARAMS + list(extra) + list(RUNS[run].get('sci_params', [])))
            print(f'  {name} ok')
        except RuntimeError as e:
            print(f'  {name} FAILED: {str(e)[:300]}')
    json.dump(groups, open(os.path.join(W, 'sci_groups.json'), 'w'))


if __name__ == '__main__':
    run = sys.argv[1]
    steps = sys.argv[2:]
    if steps == ['all']:
        steps = ['prep', 'bias', 'calib', 'sci']
    for s in steps:
        globals()['step_' + s](run)
