#!/usr/bin/env python3
"""Download raw AAT frames from the public AAT archive at Data Central (https://archives.datacentral.org.au).

No account is needed for these nights. The archive's search page does not list the time-series cubes of 1996 October 16
(only the arcs and the flat), but every run can be requested by its number, which is what this script does.
aat_id = YYYYMMDD, CCD number (1), run number (5 digits).

usage: python fetch.py NIGHT RUNS OUTDIR
       python fetch.py 19941010 3-95 raw/aat1994
       python fetch.py 19961016 1-60 raw/aat1996       (runs that do not exist are reported and skipped)
Writes OUTDIR/RUNnnnn.FTS and OUTDIR/log.tsv (one line per frame, from the FITS headers) and OUTDIR/SHA256.
"""
import concurrent.futures as cf
import hashlib
import io
import json
import os
import sys
import tarfile
import time
import urllib.request

URL = 'https://archives.datacentral.org.au/api/download/'
KEYS = ['OBJECT', 'UTDATE', 'UTSTART', 'UTEND', 'ELAPSED', 'CYCLES', 'PERIOD', 'POLPLATE', 'POLCALIB', 'GRATID', 'SLITWIDE',
        'ZDSTART', 'NAXIS1', 'NAXIS2', 'NAXIS3']


def get(aid, out):
    fn = os.path.join(out, 'RUN%04d.FTS' % (aid % 100000))
    if not os.path.exists(fn):
        req = urllib.request.Request(URL, json.dumps({'aat_ids': [aid]}).encode(), {'Content-Type': 'application/json'})
        for t in range(3):
            try:
                b = urllib.request.urlopen(req, timeout=90).read()
                with tarfile.open(fileobj=io.BytesIO(b)) as tf:
                    m = tf.getmembers()
                    if not m:
                        return aid, None
                    data = tf.extractfile(m[0]).read()
                with open(fn, 'wb') as f:
                    f.write(data)
                break
            except Exception as e:
                err = e
                time.sleep(3)
        else:
            return aid, str(err)
    return aid, fn


if __name__ == '__main__':
    from astropy.io import fits
    night, runs, out = sys.argv[1:4]
    a, b = (int(x) for x in runs.split('-'))
    os.makedirs(out, exist_ok=True)
    ids = [int(night) * 1000000 + 100000 + r for r in range(a, b + 1)]
    with cf.ThreadPoolExecutor(6) as ex:
        res = sorted(ex.map(lambda i: get(i, out), ids))
    with open(out + '/log.tsv', 'w') as lg, open(out + '/SHA256', 'w') as sh:
        lg.write('\t'.join(['file'] + KEYS) + '\n')
        for i, fn in res:
            if not fn or not os.path.exists(fn):
                print('not available:', i, fn or '')
                continue
            h = fits.getheader(fn)
            lg.write('\t'.join([os.path.basename(fn)] + [str(h.get(k, '')) for k in KEYS]) + '\n')
            sh.write('%s  %s\n' % (hashlib.sha256(open(fn, 'rb').read()).hexdigest(), os.path.basename(fn)))
