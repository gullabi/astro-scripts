#!/usr/bin/env python
"""Reduce one FORS2 MOS spectrophotometric standard (one exposure) downloaded with eso_fetch.py.

usage (IMPORT_DIR: directory in which eso_fetch.py --cat CALIB was run; writes into the current directory):
  stdred.py IMPORT_DIR [--chip "Norma III"] [--endwavelength 7100]
Steps: uncompress the raw frames of CHIP (default: the chip of RE J0317's 300V science, "Norma III") into ./raw/;
esorex fors_bias, fors_calib (screen flats + arc), fors_science on the STANDARD_MOS frame with the science parameters
of pmosred.py (flat field, local sky, optimal extraction, time normalised), so the standard is extracted as the PMOS
target is. Writes std_spectrum.dat (wave_air_A, ADU/s of the brightest slit) and std_info.json (object, airmass,
seeing, exposure, slit, recipe versions). Bulky intermediates are deleted. ESOPIPE = prefix of the ESO build.
"""
import argparse, glob, json, os, shutil, subprocess, sys
import numpy as np
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import pmosred  # noqa: E402  (esorex(), write_sof(), SCI_PARAMS)
from reduce import uncompress  # noqa: E402


# fors_pmos_science parameters; fors_science has no --time_normalise (its reduced spectra are per second, checked by BUNIT)
SCI = [p for p in pmosred.SCI_PARAMS if not p.startswith('--time_normalise')]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('import_dir'); ap.add_argument('--chip', default='Norma III')
    ap.add_argument('--endwavelength', type=float, help='extraction end (A) for fors_calib (default: GRISM_TABLE)')
    a = ap.parse_args()
    uncompress(os.path.join(a.import_dir, 'files'), 'all')
    alld = os.path.abspath('all')
    sel = dict(std=[], flat=[], arc=[], bias=[], static={})
    for f in sorted(glob.glob(os.path.join(alld, '*.fits'))):
        h = fits.getheader(f)
        pc = h.get('HIERARCH ESO PRO CATG', '')
        if pc:
            sel['static'][pc] = f
            continue
        if h.get('HIERARCH ESO DET CHIP1 ID') != a.chip:
            continue
        t = h.get('HIERARCH ESO DPR TYPE')
        key = {'STD': 'std', 'FLAT,LAMP': 'flat', 'WAVE,LAMP': 'arc', 'BIAS': 'bias'}.get(t)
        if key:
            sel[key].append(f)
    assert len(sel['std']) == 1, sel['std']
    print({k: len(v) for k, v in sel.items()})
    W = os.path.abspath('work'); os.makedirs(W, exist_ok=True)
    st = [(sel['static'][k], k) for k in ('GRISM_TABLE', 'MASTER_LINECAT') if k in sel['static']]
    pmosred.esorex('fors_bias', pmosred.write_sof(W + '/bias.sof', [(f, 'BIAS') for f in sel['bias']]), W + '/bias')
    mb = (W + '/bias/master_bias.fits', 'MASTER_BIAS')
    items = [(f, 'SCREEN_FLAT_MOS') for f in sel['flat']] + [(f, 'LAMP_MOS') for f in sel['arc']] + [mb] + st
    ew = ['--endwavelength=%g' % a.endwavelength] if a.endwavelength else []
    pmosred.esorex('fors_calib', pmosred.write_sof(W + '/calib.sof', items), W + '/calib', params=ew)
    C = W + '/calib/'
    # the specphot mask is LSS-like (slits in one column): fors_calib writes *_long_mos products and no curvature
    lg = '_long' if os.path.exists(C + 'disp_coeff_long_mos.fits') else ''
    items = [(sel['std'][0], 'STANDARD_MOS'), mb]
    for p in ('master_norm_flat', 'slit_location', 'disp_coeff') + (() if lg else ('curv_coeff',)):
        items.append((C + p + lg + '_mos.fits', p.upper() + lg.upper() + '_MOS'))
    items += st + [(sel['static'][k], k) for k in ('EXTINCT_TABLE', 'STD_FLUX_TABLE')]   # required with STANDARD_MOS
    pmosred.esorex('fors_science', pmosred.write_sof(W + '/sci.sof', items), W + '/sci', params=SCI)   # fors_science takes the range from the calibration
    red = glob.glob(W + '/sci/reduced_std_mos.fits')[0]
    d = fits.getdata(red); h = fits.getheader(red)
    row = int(np.nanargmax(np.nansum(d, axis=1)))   # the standard's slit
    wave = h['CRVAL1'] + h['CD1_1'] * (np.arange(d.shape[1]) + 1 - h.get('CRPIX1', 1))
    ok = d[row] != 0
    np.savetxt('std_spectrum.dat', np.c_[wave[ok], d[row][ok]], fmt='%.3f %.6e',
               header='%s FORS2 %s MOS, slit row %d of reduced_std_mos.fits (fors_science, stdred.SCI)\n'
               'wave_air_A ADU/s (flat-fielded, not flux calibrated)' % (fits.getheader(sel['std'][0]).get('HIERARCH ESO OBS TARG NAME'), h.get('HIERARCH ESO INS GRIS1 NAME'), row))
    raw = fits.getheader(sel['std'][0])
    info = dict(object=raw.get('HIERARCH ESO OBS TARG NAME'), date_obs=raw['DATE-OBS'], chip=a.chip,
                exptime=raw['EXPTIME'], airmass=0.5 * (raw['HIERARCH ESO TEL AIRM START'] + raw['HIERARCH ESO TEL AIRM END']),
                dimm_fwhm=raw.get('HIERARCH ESO TEL AMBI FWHM START'), slit_arcsec=raw.get('HIERARCH ESO INS MOS1 WID'),
                posang=raw.get('HIERARCH ESO ADA POSANG'), parang=raw.get('HIERARCH ESO TEL PARANG START'),
                n=dict((k, len(v)) for k, v in sel.items() if k != 'static'), static=sorted(sel['static']),
                slit_row=row, n_rows=int(d.shape[0]), sci_params=SCI, calib_params=ew,
                esorex=subprocess.run([pmosred.ESOREX, '--version'], capture_output=True, text=True).stdout.splitlines()[:2])
    json.dump(info, open('std_info.json', 'w'), indent=1)
    shutil.copy(red, 'reduced_std_mos.fits')
    shutil.rmtree('all')
    for p in glob.glob(W + '/**/*.fits', recursive=True):
        os.remove(p)
    print(json.dumps(info))


if __name__ == '__main__':
    main()
