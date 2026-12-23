#!/usr/bin/env python
"""Scale factor k between two sets of V/I spectra of RE J0317-853: k = (FORS2 V/I) / (reference V/I), from exposure pairs.

usage: vi_scale.py REF_PREFIX PAIRS_DIR FRAMES_TXT [--offset -0.10] [--wmax 6550] [-o OUT.json]
  REF_PREFIX  reference spectra REF_PREFIX0.dat, 1.dat, ... equally spaced over one rotation, starting at reference phase 0
              (columns: wavelength in air [A], V/I as a fraction, IAU sign), e.g. ../aat/data/1996/vi_phase
  PAIRS_DIR   pairs/ of reduce.py or masked_reduce.py (pairNN.dat: wave, I, I_err, V/I, V/I_err)
  FRAMES_TXT  frames/frames.txt of reduce.py (mid-exposure times)
  --offset    Gaia phase - reference phase: -0.10 for our AAT reduction (the ephemeris is off by that much in
              1996; found by minimising the residual), 0.244 +- 0.02 for the published one
Method: V/I is averaged in broad bands. The reference band values are interpolated in phase with their Fourier series and
averaged over the phases of the two frames of each pair (a pair measures the mean of the V/I at its two exposures).
k = sum(ref * fors) / sum(ref^2) over pairs, per band and over all bands; errors from a bootstrap over the pairs. Then a
fit of scale and zero point together, to see whether an additive offset could replace the scale.
Pairs are used, not phase bins: a bin of a few 45 s frames may hold only one retarder angle, and then its V/I rests on
the instrumental term measured from all the other frames.
"""
import argparse, glob, json, os
import numpy as np

P, T0 = 725.72776, 2457918.11198   # s; BJD_TDB of a maximum of the Gaia G light curve
BANDS = [(3750, 4250), (4250, 4750), (4750, 5250), (5250, 5650), (5650, 5950), (5950, 6250), (6250, 6550)]


def band_means(w, v, bands):
    return np.array([np.nanmean(v[(w >= a) & (w < b)]) for a, b in bands])


def at_phase(values, phase):
    """trigonometric interpolation of equally spaced phase samples (first axis)"""
    n = len(values); c = np.fft.rfft(values, axis=0) / n
    f = np.full(len(c), 2.); f[0] = 1.; f[-1] = 1. if n % 2 == 0 else 2.
    return np.real((f * np.exp(2j * np.pi * np.arange(len(c)) * phase))[:, None] * c).sum(0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ref'); ap.add_argument('pairs'); ap.add_argument('frames')
    ap.add_argument('--offset', type=float, default=0.); ap.add_argument('--wmax', type=float, default=6550.)
    ap.add_argument('-o', '--out', help='write the k values here')
    a = ap.parse_args()
    bands = [b for b in BANDS if b[1] <= a.wmax]
    ref = np.array([band_means(d[:, 0], d[:, 1], bands) for d in map(np.loadtxt, sorted(glob.glob(a.ref + '?.dat')))])
    bjd = [float(l.split()[5]) for l in open(a.frames) if not l.startswith('#')]
    phase = [((t - T0) * 86400 / P) % 1 for t in bjd]
    x, y = [], []
    for f in sorted(glob.glob(os.path.join(a.pairs, 'pair*.dat'))):
        head = next(l for l in open(f) if 'frames [' in l)
        ij = [int(i) for i in head.split('frames [')[1].split(']')[0].split(',')]
        d = np.loadtxt(f)
        x.append(np.mean([at_phase(ref, phase[i] - a.offset) for i in ij], axis=0)); y.append(band_means(d[:, 0], d[:, 3], bands))
    x, y = np.array(x), np.array(y); n = len(x)
    boot = np.random.default_rng(1).integers(0, n, (3000, n))
    kb = (x * y).sum(0) / (x * x).sum(0)
    eb = np.std([(x[r] * y[r]).sum(0) / (x[r] ** 2).sum(0) for r in boot], axis=0)
    k = (x * y).sum() / (x * x).sum(); e = np.std([(x[r] * y[r]).sum() / (x[r] ** 2).sum() for r in boot])
    print('%d pairs: k = %.2f +- %.2f, rms residual %.2f %% (V/I)' % (n, k, e, 100 * np.sqrt(np.mean((y - k * x) ** 2))))
    for b, u, v in zip(bands, kb, eb):
        print('  %d-%d A: k = %.2f +- %.2f' % (*b, u, v))
    s, z = np.polyfit(x.ravel(), y.ravel(), 1)
    es, ez = np.std([np.polyfit(x[r].ravel(), y[r].ravel(), 1) for r in boot], axis=0)
    print('scale and zero point together: scale %.2f +- %.2f, zero point %+.2f +- %.2f %%' % (s, es, 100 * z, 100 * ez))

    if a.out:
        json.dump(dict(n_pairs=n, k=float(k), k_err=float(e), bands=bands, k_band=kb.tolist(), k_band_err=eb.tolist(), scale=float(s),
                       scale_err=float(es), zero=float(z), zero_err=float(ez)), open(a.out, 'w'), indent=1)


if __name__ == '__main__':
    main()
