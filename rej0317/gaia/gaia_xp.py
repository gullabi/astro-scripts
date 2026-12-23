#!/usr/bin/env python
"""Gaia DR3 XP spectra, externally calibrated (GaiaXPy calibrate, 336-1020 nm every 2 nm), for the slope comparison and the
checks of the FORS2 data. Needs network (Gaia archive) and gaiaxpy >= 3.
usage: gaia_xp.py NAME=SOURCE_ID ...      writes xp_<NAME>.dat (wave_A, flux W m^-2 nm^-1, error) and gaia_xp.json
"""
import json, sys
import numpy as np
from gaiaxpy import calibrate

pairs = [a.split('=') for a in sys.argv[1:]]
df, sampling = calibrate([sid for _, sid in pairs], release='dr3', sampling=np.arange(336, 1021, 2.), truncation=False, save_file=False)
w = sampling * 10.
out = {}
for name, sid in pairs:
    r = df[df['source_id'].astype(str) == sid].iloc[0]
    f, e = np.array(r['flux']), np.array(r['flux_error'])
    np.savetxt('xp_%s.dat' % name, np.c_[w, f, e], fmt='%.1f %.6e %.6e', header='Gaia DR3 %s XP calibrated: wave_A flux error' % sid)
    out[name] = dict(source_id=sid)
json.dump(out, open('gaia_xp.json', 'w'), indent=1)
print(out)
