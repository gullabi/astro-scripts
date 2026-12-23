#!/usr/bin/env python3
"""Fetch the raw science frames of one ESO instrument setup and their associated calibrations.

Writes into the current directory: run it in an empty one per data set.

usage:
  eso_fetch.py --ra DEG --dec DEG --prog PROG_ID --from ISO --to ISO [--gris GRIS_300V] [--instrument FORS2]
               [--radius DEG] [--no-calib] [--tries N]
Steps:
  1. ESO TAP (archive.eso.org/tap_obs, table dbo.raw): science frames of PROG_ID in [FROM, TO] whose region intersects a
     circle (RA, DEC, RADIUS) [and gris_path = GRIS] -> science.csv (both CCD chips are separate dp_ids).
  2. ESO calselector v1 (Raw2Raw associations) for EVERY science dp_id -> calsel/<dp_id>.xml; the union of the
     associated files (by dp_id) is the calibration set. HTTP 404 is not retried. If the calselector associates nothing
     (old FORS1 data), the calibrations come from a TAP query instead (biases, and flats and arcs of the same grism, from
     0.5 d before the first to 1.5 d after the last science frame) -> calib_fallback.csv. Static calibrations
     (GRISM_TABLE, MASTER_LINECAT) are not in that table: name them with --extra-dpids.
  3. Download each file once from dataportal.eso.org/dataPortal/file/<dp_id> into files/ (name from the server's
     Content-Disposition, e.g. FORS2.2022-01-01T06:32:21.911.fits.Z), with retries; a file counts as good when its size
     equals Content-Length and it starts with the FITS ("SIMPLE") or Unix-compress (1f 9d) magic.
Outputs: science.csv, calsel/, files/, MANIFEST.tsv (dp_id, role, category, file, bytes, sha256), FAILED.tsv (if any),
fetch.log. Exit 0 if every file was fetched, 1 otherwise (FAILED.tsv lists the rest), 2 on a query error.
Needs curl (uses HTTPS_PROXY and the system CA settings of the environment).
"""
import argparse, csv, hashlib, io, os, subprocess, sys, time, urllib.parse
import xml.etree.ElementTree as ET

TAP = 'https://archive.eso.org/tap_obs/sync'
CALSEL = 'https://archive.eso.org/calselector/v1/associations?dp_id=%s&mode=Raw2Raw&responseformat=votable'
FILE = 'https://dataportal.eso.org/dataPortal/file/%s'
VO = '{http://www.ivoa.net/xml/VOTable/v1.3}'


def log(msg):
    line = '%s %s' % (time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), msg)
    print(line, flush=True)
    with open('fetch.log', 'a') as f:
        f.write(line + '\n')


def curl(args, tries, what):
    for k in range(tries):
        r = subprocess.run(['curl', '-sS', '-L', '--fail', '--max-time', '600'] + args, capture_output=True)
        if r.returncode == 0:
            return r.stdout
        if r.returncode == 22 and b' 404' in r.stderr:   # permanent (e.g. calselector for old FORS1 frames): no retry
            log('%s: HTTP 404, not retried' % what)
            return None
        log('retry %d/%d %s: curl exit %d %s' % (k + 1, tries, what, r.returncode, r.stderr.decode(errors='replace').strip()))
        time.sleep(2 ** (k + 1))
    return None


def tap(query, tries):
    out = curl(['--data-urlencode', 'REQUEST=doQuery', '--data-urlencode', 'LANG=ADQL', '--data-urlencode', 'FORMAT=csv',
                '--data-urlencode', 'QUERY=' + query, TAP], tries, 'TAP')
    if out is None or out.lstrip().startswith(b'<'):
        sys.exit('eso_fetch: TAP query failed: %s' % (out or b'')[:500].decode(errors='replace'))
    return list(csv.DictReader(io.StringIO(out.decode())))


def calsel(dp, tries):
    fn = os.path.join('calsel', dp + '.xml')
    if not os.path.exists(fn):
        out = curl([CALSEL % urllib.parse.quote(dp)], tries, 'calselector ' + dp)
        if out is None:
            return None
        open(fn, 'wb').write(out)
    root = ET.parse(fn).getroot()
    fields = [f.get('name') for f in root.iter(VO + 'FIELD')]
    rows = []
    for tr in root.iter(VO + 'TR'):
        d = dict(zip(fields, [td.text for td in tr.findall(VO + 'TD')]))
        url = d.get('access_url') or ''
        if '/dataPortal/file/' not in url:   # e.g. the ASSOCIATION_TREE row links to the calselector itself (HTTP 401)
            continue
        rows.append((url.rstrip('/').split('/')[-1].split('=')[-1], d.get('semantics'), d.get('eso_category'),
                     int(d.get('content_length') or 0)))
    return rows


def download(dp, tries):
    """Return (file name, bytes, sha256) or None."""
    for k in range(tries):
        hdr = 'files/.%s.hdr' % dp
        tmp = 'files/.%s.part' % dp
        r = subprocess.run(['curl', '-sS', '-L', '--fail', '--max-time', '1800', '-D', hdr, '-o', tmp, FILE % dp],
                           capture_output=True)
        ok = r.returncode == 0 and os.path.exists(tmp)
        name, clen = None, None
        if ok:
            for line in open(hdr, errors='replace'):
                low = line.lower()
                if low.startswith('content-disposition') and 'filename=' in low:
                    name = line.split('filename=')[-1].strip().strip('"')
                if low.startswith('content-length'):
                    clen = int(line.split(':')[1])   # the last one (after proxy and redirects) wins
            size = os.path.getsize(tmp)
            magic = open(tmp, 'rb').read(6)
            if clen is not None and size != clen:
                ok = False; why = 'size %d != Content-Length %d' % (size, clen)
            elif not (magic.startswith(b'SIMPLE') or magic[:2] == b'\x1f\x9d'):
                ok = False; why = 'not FITS or .Z (magic %r)' % magic
        else:
            why = 'curl exit %d %s' % (r.returncode, r.stderr.decode(errors='replace').strip())
        if ok:
            name = os.path.basename(name or dp + '.fits')
            os.replace(tmp, os.path.join('files', name))
            os.remove(hdr)
            h = hashlib.sha256(open(os.path.join('files', name), 'rb').read()).hexdigest()
            return name, size, h
        log('retry %d/%d %s: %s' % (k + 1, tries, dp, why))
        for f in (tmp, hdr):
            if os.path.exists(f):
                os.remove(f)
        time.sleep(2 ** (k + 1))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--ra', type=float, required=True); ap.add_argument('--dec', type=float, required=True)
    ap.add_argument('--radius', type=float, default=0.05)
    ap.add_argument('--prog', required=True); ap.add_argument('--instrument', default='FORS2')
    ap.add_argument('--from', dest='t0', required=True); ap.add_argument('--to', dest='t1', required=True)
    ap.add_argument('--gris'); ap.add_argument('--no-calib', action='store_true')
    ap.add_argument('--cat', default='SCIENCE', help="dp_cat of the frames to fetch (CALIB for a standard star)")
    ap.add_argument('--tries', type=int, default=5)
    ap.add_argument('--extra-dpids', nargs='*', default=[], help='further files to fetch by dp_id, e.g. static calibrations '
                    '(GRISM_TABLE, MASTER_LINECAT) that the TAP fallback does not find')
    a = ap.parse_args()
    os.makedirs('files', exist_ok=True); os.makedirs('calsel', exist_ok=True)
    q = ("SELECT dp_id, prog_id, object, date_obs, exposure, ins_mode, gris_path, filter_path, tpl_id, tpl_expno, "
         "tpl_nexp, release_date, access_estsize, origfile FROM dbo.raw WHERE instrument='%s' AND prog_id='%s' "
         "AND dp_cat='%s' AND date_obs BETWEEN '%s' AND '%s' "
         "AND INTERSECTS(s_region, CIRCLE('ICRS', %r, %r, %r))=1" % (a.instrument, a.prog, a.cat, a.t0, a.t1, a.ra, a.dec, a.radius))
    if a.gris:
        q += " AND gris_path='%s'" % a.gris
    q += ' ORDER BY date_obs, dp_id'
    log('TAP: ' + q)
    sci = tap(q, a.tries)
    if not sci:
        sys.exit('eso_fetch: no science frames found')
    with open('science.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(sci[0].keys())); w.writeheader(); w.writerows(sci)
    log('%d science frames (%s)' % (len(sci), ', '.join(sorted({r['gris_path'] for r in sci}))))
    want = {r['dp_id']: ('science', 'SCIENCE', int(float(r['access_estsize'] or 0)) * 1024) for r in sci}
    failed = []
    if not a.no_calib:
        for r in sci:
            rows = calsel(r['dp_id'], a.tries)
            if rows is None:
                failed.append((r['dp_id'], 'calselector', 'query failed')); continue
            for dp, sem, cat, size in rows:
                if dp and dp not in want:
                    want[dp] = ('calib', cat or sem or '?', size)
        log('%d files with calibrations (union over %d calselector queries)' % (len(want), len(sci)))
        if all(v[0] == 'science' for v in want.values()):
            # no calselector association (old FORS1 data): same-instrument calibrations from the archive,
            # biases and the same grism's flats and arcs between 0.5 d before the first and 1.5 d after the last science frame
            t0 = min(r['date_obs'] for r in sci); t1 = max(r['date_obs'] for r in sci)
            from datetime import datetime, timedelta
            f = lambda t, d: (datetime.fromisoformat(t[:19]) + timedelta(days=d)).isoformat()[:19]
            gris = sorted({r['gris_path'] for r in sci})[0]
            q = ("SELECT dp_id, dp_type, date_obs, gris_path, access_estsize FROM dbo.raw WHERE instrument='%s' AND dp_cat='CALIB' "
                 "AND date_obs BETWEEN '%s' AND '%s' AND (dp_type LIKE '%%BIAS%%' OR (gris_path='%s' AND (dp_type LIKE '%%FLAT%%' "
                 "OR dp_type LIKE '%%WAVE%%'))) ORDER BY date_obs" % (a.instrument, f(t0, -0.5), f(t1, 1.5), gris))
            log('calselector gave no calibrations; TAP fallback: ' + q)
            cal = tap(q, a.tries)
            with open('calib_fallback.csv', 'w', newline='') as fo:
                if cal:
                    w = csv.DictWriter(fo, fieldnames=list(cal[0].keys())); w.writeheader(); w.writerows(cal)
            for r in cal:
                want.setdefault(r['dp_id'], ('calib', r['dp_type'], int(float(r['access_estsize'] or 0)) * 1024))
            log('%d calibration frames from the TAP fallback' % len(cal))
            if cal:  # the fallback replaces the calselector: its failed queries are not missing files
                nq = sum(1 for x in failed if x[1] == 'calselector')
                failed = [x for x in failed if x[1] != 'calselector']
                log('%d calselector query failures superseded by the TAP fallback' % nq)
    for dp in a.extra_dpids:
        want.setdefault(dp, ('calib', 'EXTRA', 0))
    man = []
    for i, (dp, (role, cat, est)) in enumerate(sorted(want.items())):
        res = download(dp, a.tries)
        if res is None:
            failed.append((dp, role, cat)); log('FAILED %s (%s %s)' % (dp, role, cat)); continue
        man.append((dp, role, cat) + res)
        log('%d/%d %s %s %d bytes' % (i + 1, len(want), dp, cat, res[1]))
    with open('MANIFEST.tsv', 'w') as f:
        f.write('dp_id\trole\tcategory\tfile\tbytes\tsha256\n')
        for m in man:
            f.write('\t'.join(map(str, m)) + '\n')
    if failed:
        with open('FAILED.tsv', 'w') as f:
            f.write('dp_id\trole\tcategory\n')
            for x in failed:
                f.write('\t'.join(x) + '\n')
    log('done: %d files, %.1f MB, %d failed' % (len(man), sum(m[4] for m in man) / 1e6, len(failed)))
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
