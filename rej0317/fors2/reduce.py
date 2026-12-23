#!/usr/bin/env python
"""Reduce one FORS PMOS circular-spectropolarimetry setup downloaded with eso_fetch.py.

usage (writes into the current directory):
  reduce.py IMPORT_DIR NAME [--setups setups.json] [--keep-work]
IMPORT_DIR  directory in which eso_fetch.py was run (files/*.fits[.Z], science.csv)
NAME        setup name; per-setup overrides (target name, period, calib_params, target_slits, clip, ...) come from
            setups.json[NAME] (optional entries; runs.py lists the keys)
Steps: uncompress the raw frames into ./raw/; build RUNS[NAME] from the headers (chip = DET CHIP1 ID of the CHIP1 science
frames, grism, programme, instrument; all science frames of that chip and grism; flats, arcs and biases as associated by
the ESO calselector, no time windows unless setups.json gives them); pmosred.py prep, bias, calib, sci; combine.py.
Outputs: ./reduced/<NAME>/ (combine.py products: *_average.dat, *_stats.json, frames/, pairs/, FITS, PNG),
./work/<NAME>/ logs, sof files and frames.json only (the bulky intermediates are deleted unless --keep-work),
REDUCTION.json (configuration, frame counts, esorex and recipe versions). Exit 0 if combine.py produced an average.
Environment: ESOPIPE = prefix of the ESO pipeline build (bin/esorex, lib/esopipes-plugins/fors-5.8.8).
"""
import argparse, csv, glob, json, os, shutil, subprocess, sys
from astropy.io import fits

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import runs  # noqa: E402


def uncompress(src_dir, dst):
    os.makedirs(dst, exist_ok=True)
    n = 0
    for f in sorted(glob.glob(os.path.join(src_dir, '*'))):
        b = os.path.basename(f)
        if b.endswith('.fits.Z'):
            out = os.path.join(dst, b[:-2])
            if not os.path.exists(out):
                with open(out, 'wb') as fo:
                    subprocess.run(['uncompress', '-c', f], stdout=fo, check=True)
        elif b.endswith('.fits'):
            out = os.path.join(dst, b)
            if not os.path.exists(out):
                shutil.copy(f, out)
        else:
            continue
        n += 1
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('import_dir'); ap.add_argument('name')
    ap.add_argument('--setups', default=os.path.join(HERE, 'setups.json'))
    ap.add_argument('--keep-work', action='store_true')
    a = ap.parse_args()
    over = json.load(open(a.setups)).get(a.name, {}) if os.path.exists(a.setups) else {}
    raw = os.path.abspath('raw')
    nraw = uncompress(os.path.join(a.import_dir, 'files'), raw)
    sci = list(csv.DictReader(open(os.path.join(a.import_dir, 'science.csv'))))
    c1 = [r for r in sci if 'CHIP1' in r['origfile']] or sci
    h = fits.getheader(os.path.join(raw, c1[0]['dp_id'] + '.fits'))
    R = dict(target=over.get('target', h.get('OBJECT', '?')), prog=c1[0]['prog_id'],
             grism=h['HIERARCH ESO INS GRIS1 NAME'], chip=h['HIERARCH ESO DET CHIP1 ID'],
             instrument=h.get('INSTRUME', 'FORS2'), rawdir=raw, outsub=a.name, setdir='',
             slug=over.get('slug', over.get('target', h.get('OBJECT', 'obj')).split(' (')[0].lower().replace(' ', '_')),
             sci=None, cal=None, bias=None, period=None)
    R.update({k: v for k, v in over.items() if not k.startswith('_')})
    for k in ('sci', 'cal', 'calflat', 'bias', 'wrange', 'target_slits', 'flat_reta'):
        if isinstance(R.get(k), list):
            R[k] = tuple(R[k])
    runs.RUNS[a.name] = R
    import pmosred, combine
    try:
        return run_steps(a, R, raw, nraw, pmosred, combine)
    finally:  # also after a failure: remove the uncompressed raw frames or the bulky intermediates
        if not a.keep_work:
            shutil.rmtree(raw, ignore_errors=True)
            for f in glob.glob(os.path.join('work', a.name, '**', '*.fits'), recursive=True):
                os.remove(f)


def run_steps(a, R, raw, nraw, pmosred, combine):
    print(f'reduce.py: {a.name}: {nraw} raw files, chip {R["chip"]}, {R["grism"]}, {R["prog"]}, target {R["target"]}')
    for step in ('prep', 'bias', 'calib', 'sci'):
        print(f'--- {step}', flush=True)
        getattr(pmosred, 'step_' + step)(a.name)
    print('--- combine', flush=True)
    combine.main(a.name)
    ver = subprocess.run([pmosred.ESOREX, '--version'], capture_output=True, text=True).stdout.splitlines()[:2]
    F = pmosred.load(a.name)
    av = glob.glob(os.path.join('reduced', a.name, '*_average.dat'))
    info = dict(name=a.name, import_dir=a.import_dir, config={k: v for k, v in R.items() if k != 'rawdir'},
                n_raw=nraw, n_sci=len(F['sci']), n_pairs=len(F['pairs']), singles=F['singles'],
                n_flat=len(F['sel']['flat']), n_arc=len(F['sel']['arc']), n_bias=len(F['sel']['bias']),
                static=sorted(F['sel']['static']), esorex=ver, plugin=os.path.basename(pmosred.plugin_dir() or ''),
                averages=sorted(os.path.basename(x) for x in av))
    json.dump(info, open('REDUCTION.json', 'w'), indent=1, default=str)
    print(f'reduce.py: done, averages {info["averages"]}')
    return 0 if av else 1


if __name__ == '__main__':
    sys.exit(main())
