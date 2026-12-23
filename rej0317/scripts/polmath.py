"""Polarimetric combination of FORS PMOS circular-polarimetry beam spectra (quarter-wave plate at +-45 deg).

RAW CONVENTION (no sign fixed to any external data):
  F_U = beam whose slit spectrum lies at LARGER y on the raw CCD frame (FITS row index, 1-based NAXIS2 axis);
        in the ESO pipeline products this is the 'top' slit spectrum of the pair, which the FORS pipeline
        manual calls the ordinary beam.
  F_L = the other beam (smaller raw-CCD y; pipeline 'extraordinary').
  R(alpha) = (F_U - F_L) / (F_U + F_L) for one exposure at retarder angle alpha = HIERARCH ESO INS RETA4 ROT
             (45 or 315 = -45 deg).
  Difference method, one pair (Bagnulo et al. 2009, PASP 121, 993):
       VI_RAW = 1/2 [ R(45) - R(315) ]
  Per-frame (beam swapping with both retarder angles):
       eps(lambda) = < 1/2 [R(45) + R(315)] >_pairs    (instrumental, angle-independent part)
       VI_RAW_k   = s_k [ R_k - eps ],  s_k = +1 for 45 deg, -1 for 315 deg
  Null (two consecutive pairs a, b):  NULL = 1/2 [ VI_RAW(a) - VI_RAW(b) ]   (= Bagnulo 2009 null for N=2,
       up to sign).  For a star whose V changes between the pairs (RE J0317-853) this contains real variability.
"""
import numpy as np


def ratio(fu, vu, fl, vl):
    s = fu + fl
    with np.errstate(divide='ignore', invalid='ignore'):
        r = (fu - fl) / s
        vr = 4.0 * (fl ** 2 * vu + fu ** 2 * vl) / s ** 4
    return r, vr


def pair_vi(r45, v45, r315, v315):
    return 0.5 * (r45 - r315), 0.25 * (v45 + v315)


def wmean(x, v, axis=0, clip=None):
    """inverse-variance weighted mean over axis with optional per-pixel kappa clipping around the median
    (clip in units of each element's own sigma). Returns mean, variance, n_rejected."""
    x = np.asarray(x, float)
    v = np.asarray(v, float)
    good = np.isfinite(x) & np.isfinite(v) & (v > 0)
    nrej = 0
    if clip is not None and x.shape[axis] >= 3:
        med = np.nanmedian(np.where(good, x, np.nan), axis=axis, keepdims=True)
        bad = np.abs(x - med) > clip * np.sqrt(np.where(good, v, np.inf))
        nrej = int((bad & good).sum())
        good &= ~bad
    w = np.where(good, 1.0 / np.where(good, v, 1.0), 0.0)
    sw = w.sum(axis=axis)
    with np.errstate(divide='ignore', invalid='ignore'):
        m = (w * np.where(good, x, 0.0)).sum(axis=axis) / sw
        var = 1.0 / sw
    return m, var, nrej
