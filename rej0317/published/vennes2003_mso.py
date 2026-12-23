#!/usr/bin/env python3
"""Digitize the circular polarization and the flux of RE J0317-853 from Vennes et al. 2003 (ApJ 593, 1040), Figs. 2, 8 and 9.

Mount Stromlo 74-inch + SPOL, 2000 Oct - 2001 Feb; phase 0 = maximum of the 4300-5700 A mean V/I (= the low-field,
185 MG phase). All three figures are vector graphics in the publisher PDF, so the data are read from the drawing paths
(PyMuPDF), not traced on a raster. Axis calibration from the tick marks of each panel (constants below, read from the
paths; the tick labels are glyph outlines, checked by eye on a 100 dpi rendering):
  Fig. 2 left : phase 0 at x 93.18, 2 at x 293.40 (frame); <V/I> 0 % at y 702.92, 10 % at y 559.94 (major ticks).
  Fig. 2 right: 4500 A at x 354.00, 6500 A at x 520.85; zero (dashed) lines at y 703.03 (phase 0.1), 663.01 (0.3),
                622.99 (0.5), 582.86 (0.7), 542.84 (0.9); 10 % = 19.95 pt (glyphs of the labels "0.0" and "10.0"
                centred at y 702.5 and 682.5, i.e. on the major tick 703.03 and the minor tick 683.08).
  Fig. 8 top  : 4500 A at x 369.69, 6500 A at x 540.92; zero (dashed) at y 81.35 (phase 0.5) and 130.65 (phase 0.0);
                10 % = 12.30 pt (label glyphs "+10.", "0.", "-10." centred at y 68.5, 80.5, 93.5 and 117.5, 130.5,
                142.5, i.e. on the ticks 68.95, 81.35, 93.65 and 118.35, 130.65, 143.05).
  Fig. 9 top  : (f_lambda lambda^4, relative) 4500 A at x 369.93, 6500 A at x 541.16; 1.0 at y 512.39 (phase 0.5) and 561.68
                (phase 0.0), 0.5 at y 537.09 and 586.39.
In Figs. 8 and 9 the observed spectra are histogram steps and the model curves sloped lines; only step chains are kept.
Glyph strokes of tick labels are removed by keeping only connected chains longer than 5 pt in x.
usage: python vennes2003_mso.py vennes_2003_apj593_1040.pdf   (writes v03_fig2_phase.csv, v03_fig2_spectra.csv,
       v03_fig8_spectra.csv, v03_fig9_flux.csv and v03_check.png in the current directory)
"""
import sys
import numpy as np
import pymupdf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

doc = pymupdf.open(sys.argv[1])


def chains(page, box, minlen=5.0):
    """Connected polylines of stroked line segments inside box (x0, y0, x1, y1), with x-extent > minlen."""
    out = []
    for d in page.get_drawings():
        if d['type'] != 's' or (d.get('dashes') or '[] 0') != '[] 0':
            continue
        cur = []
        for it in d['items']:
            if it[0] != 'l':
                continue
            a, b = it[1], it[2]
            if not (box[0] <= a.x <= box[2] and box[1] <= a.y <= box[3] and box[0] <= b.x <= box[2] and box[1] <= b.y <= box[3]):
                if cur: out.append(cur); cur = []
                continue
            if cur and (abs(cur[-1][2] - a.x) > 1e-3 or abs(cur[-1][3] - a.y) > 1e-3):
                out.append(cur); cur = []
            cur.append((a.x, a.y, b.x, b.y))
        if cur: out.append(cur)
    keep = []
    for c in out:
        xs = [s[0] for s in c] + [s[2] for s in c]
        if max(xs) - min(xs) > minlen:
            keep.append(np.array(c))
    return keep


def polyline_xy(segs):
    """Points of the segments, with each vertical step replaced by its mean (histogram steps -> one value per step)."""
    pts = []
    for x0, y0, x1, y1 in segs:
        pts.append((0.5 * (x0 + x1), 0.5 * (y0 + y1)) if abs(x1 - x0) > 1e-3 else None)
    return [p for p in pts if p is not None]


def wl(x, xa, xb):
    return 4500.0 + (x - xa) / (xb - xa) * 2000.0


# Fig. 2 left: filled squares
p = doc[3]
pts = []
for d in p.get_drawings():
    r = d['rect']
    if d['type'] == 'f' and 90 < r.x0 and r.x1 < 296 and 500 < r.y0 and r.y1 < 705 and r.width < 3 and r.height < 3:
        pts.append(((0.5 * (r.x0 + r.x1) - 93.18) / (293.40 - 93.18) * 2.0, (702.92 - 0.5 * (r.y0 + r.y1)) / (702.92 - 559.94) * 10.0))
pts = np.array(sorted(pts))
np.savetxt('v03_fig2_phase.csv', pts, fmt='%.4f', delimiter=',', header='phase,mean_VI_4300_5700_percent', comments='')

# Fig. 2 right: five phase spectra
base = {0.1: 703.03, 0.3: 663.01, 0.5: 622.99, 0.7: 582.86, 0.9: 542.84}
rows = []
for c in chains(p, (329.5, 503.5, 528.7, 702.9)):
    xy = polyline_xy(c)
    ym = np.median([q[1] for q in xy])
    ph = min(base, key=lambda k: abs((base[k] - ym) - 15.0))  # each chain belongs to one spectrum, 0-30 pt above its zero
    for x, y in xy:
        rows.append((ph, wl(x, 354.00, 520.85), (base[ph] - y) / 19.95 * 10.0))
r2 = np.array(sorted(rows))
np.savetxt('v03_fig2_spectra.csv', r2, fmt='%.4f', delimiter=',', header='phase,wavelength_A,VI_percent', comments='')

# Fig. 8 top panel (offset dipole): phases 0.5 and 0.0; the model curves are thinner lines and are dropped by width
p = doc[6]
widths = {}
rows = []
base8 = {0.5: 81.35, 0.0: 130.65}
for d in p.get_drawings():
    widths[round(d.get('width') or 0, 3)] = widths.get(round(d.get('width') or 0, 3), 0) + 1
for c in chains(p, (353.0, 57.0, 566.2, 155.0)):
    ax_al = np.mean((np.abs(c[:, 0] - c[:, 2]) < 1e-3) | (np.abs(c[:, 1] - c[:, 3]) < 1e-3))
    if ax_al < 0.9:      # the data are drawn as histogram steps; the model curves have sloped segments
        continue
    xy = polyline_xy(c)
    ph = 0.5 if np.median([q[1] for q in xy]) < 106.0 else 0.0
    for x, y in xy:
        rows.append((ph, wl(x, 369.69, 540.92), (base8[ph] - y) / 12.30 * 10.0))
r8 = np.array(sorted(rows))
np.savetxt('v03_fig8_spectra.csv', r8, fmt='%.4f', delimiter=',', header='phase,wavelength_A,VI_percent', comments='')

# Fig. 9 top panel (offset dipole): f_lambda lambda^4 at phases 0.5 and 0.0; written as relative f_lambda
rows = []
one = {0.5: 512.39, 0.0: 561.68}
for c in chains(p, (352.5, 487.9, 567.0, 586.2)):
    ax_al = np.mean((np.abs(c[:, 0] - c[:, 2]) < 1e-3) | (np.abs(c[:, 1] - c[:, 3]) < 1e-3))
    if ax_al < 0.9:
        continue
    xy = polyline_xy(c)
    ph = 0.5 if np.median([q[1] for q in xy]) < 537.0 else 0.0
    for x, y in xy:
        lam = 4500.0 + (x - 369.93) / (541.16 - 369.93) * 2000.0
        rows.append((ph, lam, (1.0 + (one[ph] - y) / 24.7 * 0.5) * (lam / 5500.0) ** -4))
r9 = np.array(sorted(q for q in rows if q[1] < 6705))   # the data end at 6700 A; beyond is the frame
np.savetxt('v03_fig9_flux.csv', r9, fmt='%.4f', delimiter=',', header='phase,wavelength_A,relative_f_lambda', comments='')

fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
ax[0].plot(pts[:, 0], pts[:, 1], 'k.', ms=3)
ax[0].set(xlabel='phase', ylabel='<V/I> 4300-5700 A (%)', title='Vennes+03 Fig. 2 left (%d points)' % len(pts))
for ph in base:
    s = r2[:, 0] == ph
    ax[1].plot(r2[s, 1], r2[s, 2] + ph * 50, lw=0.6, label='%.1f' % ph)
ax[1].set(xlabel='wavelength (A)', ylabel='V/I (%) + 50 x phase', title='Fig. 2 right')
for ph in base8:
    s = r8[:, 0] == ph
    ax[2].plot(r8[s, 1], r8[s, 2], lw=0.6, label='phase %.1f' % ph)
ax[2].axhline(0, color='k', lw=0.5)
ax[2].legend(); ax[2].set(xlabel='wavelength (A)', ylabel='V/I (%)', title='Fig. 8 top (data only)')
fig.tight_layout(); fig.savefig('v03_check.png', dpi=110)
for ph in sorted(base):
    q = (r2[:, 0] == ph) & (r2[:, 1] > 4300) & (r2[:, 1] < 5700)
    print('Fig. 2 right phase %.1f: mean V/I 4300-5700 A %.2f %%' % (ph, r2[q, 2].mean()))
for ph in sorted(base8):
    q = (r8[:, 0] == ph) & (r8[:, 1] > 4300) & (r8[:, 1] < 5700)
    print('Fig. 8 phase %.1f: mean V/I 4300-5700 A %.2f %%' % (ph, r8[q, 2].mean()))
print('fig2 points', len(pts), 'fig2 spectra', len(r2), 'fig8', len(r8), 'stroke widths p7', widths)
for ph in (0.0, 0.5):
    q = (r9[:, 0] == ph) & (r9[:, 1] >= 4300) & (r9[:, 1] <= 6700)
    print('Fig. 9 phase %.1f: %d points, slope of ln f against ln wavelength, 4300-6700 A: %.2f' % (ph, q.sum(), np.polyfit(np.log(r9[q, 1]), np.log(r9[q, 2]), 1)[0]))
