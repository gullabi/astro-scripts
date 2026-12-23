# Values read from published figures

No raw data of the Mount Stromlo spectra are public as far as we know, so they are read from the figures. The same is done for the published AAT
results, to compare them with our own reduction. The papers are not copied here.

| script | source | how | output in `data/` |
|---|---|---|---|
| `vennes2003_mso.py` | Vennes et al. 2003, ApJ 593, 1040, Figs. 2, 8, 9 (publisher's PDF) | the curves are vector lines: exact values | `v03_*.csv`: V/I and relative flux of Mount Stromlo |
| `thesis_aat1996.py` | Külebi 2010, PhD thesis, Figs. 5.1, 5.2 ([PDF](https://archiv.ub.uni-heidelberg.de/volltextserver/11363/), download it in a browser) | vector lines: exact values | `aat1996_published_*.dat`: V/I in 8 phases; flux and V/I at the low-field phase |
| `ferrario1997_aat1994.py` | Ferrario et al. 1997, MNRAS 292, 205, Figs. 2, 3 (ADS scan) | traced on the scan | `f97_*.csv`: V/I of 1994 |
| `ferrario1997_flux.py` | the same paper, Figs. 1, 2 | traced on the scan | `f97_fig1_ctio_flux.csv`, `f97_fig2_aat_flux.csv`: absolute flux of CTIO and AAT, 1994 |
| `lp790_literature.py` | Berdyugin et al. 2022, A&A 657, A105, Fig. 1; Schmidt et al. 1995, ApJ 443, 274, Fig. 2 (ADS scan) | traced on the drawn page | `dipol_passbands.dat`; `s95_vi_digitized.dat` (LP 790-29 with SPOL) |

```sh
python vennes2003_mso.py vennes2003.pdf                       # writes into the current directory
python thesis_aat1996.py da_submitted.pdf data
pdftoppm -r 300 -f 4 -l 5 -png ferrario1997.pdf f97 && python ferrario1997_aat1994.py f97-*4.png f97-*5.png
pdftoppm -r 300 -f 3 -l 4 -png ferrario1997.pdf f97 && python ferrario1997_flux.py f97-*3.png f97-*4.png
python lp790_literature.py berdyugin2022.pdf schmidt1995.pdf data
```

The axes are calibrated on the tick marks. The positions are written in each script, and the scripts for the thesis and for LP 790-29 stop if the ticks
are not there.

**Known limits.** In Fig. 5.2 of the thesis the eight flux curves are shifted by unknown amounts, so their slopes cannot be measured; only
V/I is taken. The flux of the low-field phase (Fig. 5.1) has a true zero. The flux of Vennes et al. is relative.
