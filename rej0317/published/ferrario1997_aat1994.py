#!/usr/bin/env python3
"""Digitize the AAT 1994 circular polarization of RE J0317-853 from Ferrario et al. 1997 (MNRAS 292, 205).

AAT RGO spectrograph + rotating super-achromatic quarter-wave plate, 1994 Oct 10, 4200-7200 A, ~10 A resolution;
sixteen 628 s pairs, each ~0.87 of the 725 s period (Table 1, Sect. 2.2). The ADS scan has no vector layer, so the
page is rendered at 300 dpi (pdftoppm -r 300 -f 4 -l 5) and traced:
- Fig. 2 top (phase-averaged V/I spectrum): page 4 at 300 dpi; frame columns 635.5 and 1953; y ticks 0 at row
  749.5 and 0.12 at row 258.5 (13 ticks every 0.01); x major ticks 4000, 5000, 6000, 7000 A at columns 635.5, 1049,
  1457.5, 1869.5 (read from the tick marks; a linear fit is used). Each column inside the frame gives the mean row of
  its dark pixels (the plotted line), which is the local mean of the drawn spectrum.
- Fig. 3 top (wavelength-averaged V/I, 4200-6500 A, of each 628 s pair, %): page 5 at 300 dpi; the filled circles
  are found as blobs of dark pixels; y axis from the tick marks 4 and 7 %.
usage: python ferrario1997_aat1994.py page4_300dpi.png page5_300dpi.png  (writes f97_fig2_vi.csv, f97_fig3_points.csv,
       f97_check.png)
"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = np.array(Image.open(sys.argv[1]).convert('L')) < 140
xt = np.array([635.5, 1049.0, 1457.5, 1869.5]); lt = np.array([4000.0, 5000.0, 6000.0, 7000.0])
cx = np.polyfit(xt, lt, 1)
y0, y12 = 749.5, 258.5
rows = []
for x in range(650, 1940):               # skip ~15 px at each frame (tick marks)
    r = np.nonzero(d[263:745, x])[0] + 263   # inside the frame, clear of the top ticks and the zero line
    if len(r):
        rows.append((np.polyval(cx, x), (y0 - r.mean()) / (y0 - y12) * 0.12))
f2 = np.array(rows)
np.savetxt('f97_fig2_vi.csv', f2, fmt='%.4f', delimiter=',', header='wavelength_A,VI_fraction', comments='')

# Fig. 3 top: frame columns 705-707 and 1795-1797, top row 250 (page 5, 300 dpi); the major y ticks (integers, longer
# marks) are found on the left frame; the filled circles are what survives an opening with a 15 px disc (the curve is ~3 px wide)
e = np.array(Image.open(sys.argv[2]).convert('L')) < 140
L, R, T, B = 708, 1794, 258, 690   # inside the frame (rows 250-253 and 693 are its lines)
t = e[T:B, L:L + 26].sum(1)   # major ticks are ~26 px long, minor ~13
maj = np.nonzero(t >= 20)[0]
groups = np.split(maj, np.nonzero(np.diff(maj) > 2)[0] + 1)
trow = np.array([g.mean() + T for g in groups])           # rows of 7, 6, 5, 4 % (top to bottom)
cy = np.polyfit(trow, [7.0, 6.0, 5.0, 4.0][:len(trow)], 1)
yy, xx = np.mgrid[-7:8, -7:8]
blob = ndimage.binary_opening(e[T + 4:B - 4, L + 30:R - 30], structure=(xx ** 2 + yy ** 2 <= 49))  # removes the thin curve
lab, n = ndimage.label(blob)
pts = []
for i, sl in enumerate(ndimage.find_objects(lab)):
    h, w = sl[0].stop - sl[0].start, sl[1].stop - sl[1].start
    if 15 <= h <= 34 and 15 <= w <= 34:
        pts.append((sl[1].start + w / 2 + L + 30, np.polyval(cy, sl[0].start + h / 2 + T + 4)))
pts = np.array(sorted(pts))
np.savetxt('f97_fig3_points.csv', pts, fmt='%.3f', delimiter=',', header='column_px,mean_VI_4200_6500_percent', comments='')

fig, ax = plt.subplots(1, 2, figsize=(13, 4))
ax[0].plot(f2[:, 0], f2[:, 1] * 100, 'k-', lw=0.5)
ax[0].set(xlabel='wavelength (A)', ylabel='V/I (%)', title='Ferrario+97 Fig. 2: AAT 1994, phase averaged')
ax[1].plot(pts[:, 0], pts[:, 1], 'ko')
ax[1].set(xlabel='column (px)', ylabel='<V/I> 4200-6500 A (%)', title='Fig. 3 top: %d points' % len(pts))
fig.tight_layout(); fig.savefig('f97_check.png', dpi=110)
s = (f2[:, 0] >= 4200) & (f2[:, 0] <= 6500)
print('y tick rows', np.round(trow, 1), '-> %/px', cy[0])
print('Fig. 2 mean V/I 4200-6500 A: %.2f %%; 4300-5700 A: %.2f %%' % (100 * f2[s, 1].mean(),
      100 * f2[(f2[:, 0] >= 4300) & (f2[:, 0] <= 5700), 1].mean()))
print('Fig. 3: %d points, mean %.2f %%, range %.2f-%.2f %%' % (len(pts), pts[:, 1].mean(), pts[:, 1].min(), pts[:, 1].max()))
