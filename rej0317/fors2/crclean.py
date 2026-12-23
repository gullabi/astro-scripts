"""Cosmic-ray cleaning of raw FORS PMOS science frames before the ESO pipeline.

Method: L.A.Cosmic (van Dokkum 2001, PASP 113, 1420) as implemented in astroscrappy
(McCully et al. 2018, Zenodo 10.5281/zenodo.1482019).  Run on (raw - median bias) in ADU with the gain
(CONAD, e-/ADU) from the header and the read noise measured from bias-frame differences.  Flagged pixels
are replaced by astroscrappy's cleaned values (median-filter interpolation), the median bias is added back,
and the frame is written as float32 with the ORIGINAL header (plus HISTORY/CRCLEAN keywords), so the ESO
pipeline treats it as the raw frame.  The CR mask is written next to it (<name>.crmask.fits).
"""
import numpy as np
from astropy.io import fits
import astroscrappy


def bias_stats(bias_files):
    stack = np.array([fits.getdata(f).astype(np.float32) for f in bias_files])
    mb = np.median(stack, axis=0)
    # read noise from differences of consecutive biases, central region, robust sigma
    ny, nx = mb.shape
    sl = (slice(ny // 4, 3 * ny // 4), slice(nx // 4, 3 * nx // 4))
    rn = []
    for a, b in zip(stack[:-1], stack[1:]):
        d = (a - b)[sl]
        rn.append(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2))
    return mb, float(np.median(rn))


def clean(raw, out, mbias, rn_adu, sigclip=5.0, objlim=6.0, sigfrac=0.3):
    hd = fits.open(raw)
    h = hd[0].header.copy()
    d = hd[0].data.astype(np.float32)
    gain = float(h.get('HIERARCH ESO DET OUT1 CONAD', 1.0))  # e-/ADU
    img = d - mbias
    mask, cleaned = astroscrappy.detect_cosmics(img, gain=gain, readnoise=rn_adu * gain, sigclip=sigclip,
                                                objlim=objlim, sigfrac=sigfrac, satlevel=60000.0 * gain,
                                                niter=4, cleantype='medmask', fsmode='median', verbose=False)
    # astroscrappy 1.3 returns 'cleaned' in the input units (ADU); checked on synthetic data
    outd = np.where(mask, cleaned + mbias, d).astype(np.float32)
    for k in ('BZERO', 'BSCALE', 'BLANK'):
        if k in h:
            del h[k]
    h['CRCLEAN'] = (True, 'L.A.Cosmic (astroscrappy) applied before pipeline')
    h['CRNPIX'] = (int(mask.sum()), 'pixels replaced as cosmic rays')
    h['CRSIGCL'] = (sigclip, 'astroscrappy sigclip')
    h['CROBJLIM'] = (objlim, 'astroscrappy objlim')
    h['CRRONADU'] = (round(rn_adu, 3), 'read noise [ADU] from bias differences')
    h.add_history('Cosmic rays cleaned by crclean.py; original raw: ' + raw.split('/')[-1])
    fits.PrimaryHDU(outd, h).writeto(out, overwrite=True, output_verify='silentfix')
    fits.PrimaryHDU(mask.astype(np.uint8)).writeto(out.replace('.fits', '.crmask.fits'), overwrite=True)
    return int(mask.sum())
