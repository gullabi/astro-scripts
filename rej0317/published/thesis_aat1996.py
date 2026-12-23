#!/usr/bin/env python3
"""The published reduction of the AAT 1996 spectra of RE J0317-853, read from the vector figures of Külebi (2010, PhD
thesis, Heidelberg, doi:10.11588/heidok.00011363), Figs. 5.1 and 5.2.

In both figures every data point is a vertex of the plotted line (1401 points, 3500-7000 A every 2.5 A), so this gives the
data themselves, not a tracing. The axes are calibrated on the tick marks.
  Fig. 5.1 (p. 115 of the PDF): low-field phase, flux and V/I.
  Fig. 5.2 (p. 116): eight phases, V/I. The fluxes of this figure are shifted vertically by unknown amounts, so their
  slopes cannot be measured; they are not written.
The thesis phase is not the Gaia phase: Gaia phase = thesis phase + 0.244 +- 0.02.

usage: python thesis_aat1996.py da_submitted.pdf OUT_DIR
Get the PDF with a browser from https://archiv.ub.uni-heidelberg.de/volltextserver/11363/
Outputs: aat1996_published_lowfield.dat (wavelength, flux, V/I), aat1996_published_phase0.dat ... 7.dat (wavelength, V/I)
Needs pymupdf.
"""
import os
import sys

import numpy as np
import pymupdf

WAVE = 3500 + 2.5 * np.arange(1401)


def curves_and_ticks(page):
    """black curves of 1401 vertices (the data; models are blue or red), and the left ends of the horizontal ticks"""
    c, t = [], []
    for g in page.get_drawings():
        it = g['items']
        if len(it) == 1400 and g['color'] == (0, 0, 0):
            c.append(np.array([it[0][1].y] + [x[2].y for x in it]))
        elif len(it) == 1 and g['type'] == 's' and it[0][0] == 'l' and g['rect'].height < 0.01 and 2 < g['rect'].width < 3:
            t.append((g['rect'].x0, g['rect'].y0))
    left = min(x for x, _ in t)
    return c, sorted({round(y, 2) for x, y in t if abs(x - left) < 0.1})


doc, out = pymupdf.open(sys.argv[1]), sys.argv[2]
os.makedirs(out, exist_ok=True)
src = 'RE J0317-853, AAT 1996, published reduction: Kuelebi 2010 (PhD thesis), Fig. %s; V/I as a fraction, IAU sign\n'

(vi, fl), t = curves_and_ticks(doc[114])
t = np.array(t); assert len(t) == 11, t                  # flux 800, 600, 400, 200; V/I 0.20, 0.15 ... -0.10
F = np.polyval(np.polyfit(t[:4], [800, 600, 400, 200], 1), fl)
V = np.polyval(np.polyfit(t[4:], np.arange(0.20, -0.11, -0.05), 1), vi)
np.savetxt(out + '/aat1996_published_lowfield.dat', np.c_[WAVE, F, V], fmt='%.1f %.2f %.5f',
           header=src % '5.1' + 'wave_A  F_lambda (1e-16 erg/cm2/s/A)  VI; low-field phase')

c, t = curves_and_ticks(doc[115])
t = np.array([y for y in t if y > 484]).reshape(8, 3)[::-1]    # V/I panels from the bottom: +0.1, 0, -0.1
for j in range(8):
    V = np.polyval(np.polyfit(t[j], [0.1, 0, -0.1], 1), c[j])
    np.savetxt(out + '/aat1996_published_phase%d.dat' % j, np.c_[WAVE, V], fmt='%.1f %.5f',
               header=src % '5.2' + 'wave_A  VI; thesis phase %.3f, Gaia phase %.3f' % (j / 8, (j / 8 + 0.244) % 1))
    print('thesis phase %.3f: mean V/I 4300-5700 A %.2f %%' % (j / 8, 100 * V[(WAVE >= 4300) & (WAVE <= 5700)].mean()))
g = (WAVE >= 3700) & (WAVE <= 6950)
print('low-field flux: slope of ln F against ln wavelength, 3700-6950 A: %.2f' % np.polyfit(np.log(WAVE[g]), np.log(F[g]), 1)[0])
