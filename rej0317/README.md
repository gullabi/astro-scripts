# RE J0317−853: disagreements between data sets

RE J0317−853 (V CL Oct) is a hot, massive, strongly magnetic white dwarf that rotates every 725.7 s. Its field covers
roughly 180–800 MG, so its optical spectrum has no simple Balmer lines, and the light is circularly polarized by up to
about 20 %.

We compared our reduction of VLT/FORS2 spectropolarimetry from 2024 with earlier optical data. There are two disagreements:

1. **Flux slope.** The flux measured at the Anglo-Australian Telescope (AAT) in 1996 falls towards the red more steeply than
   FORS2, more steeply than the Gaia spectrum, and more steeply than a Rayleigh–Jeans spectrum. We think the 1996 slope is
   instrumental, but we have not shown how.
2. **Polarization level.** Four epochs of circular polarization V/I (AAT 1994, AAT 1996, Mount Stromlo 2000–01, FORS2 2024)
   show the same features at different levels, and the differences depend on wavelength. FORS2 agrees with Mount Stromlo in
   the blue. The AAT agrees with Mount Stromlo in the red. FORS2 and the AAT agree nowhere: FORS2 is 1.4 to 1.7 times higher.
   The evidence we have favours the FORS2 level.

This page describes the evidence, what we have ruled out, and what is still open. The scripts behind the FORS2 and Gaia
numbers are in [`scripts/`](scripts/). The AAT 1996 data files are not public and are not included.

## The data

| data | date | set-up | what matters here |
|---|---|---|---|
| AAT, RGO spectrograph | 1996 October 16–17 | 250B grating, 3350–7080 Å, ~7 Å resolution, ~1 min time resolution | the star never rises above airmass 1.71 at this site; Jordan & Burleigh (1999); Külebi (2010), Chapter 5 |
| AAT, RGO spectrograph | 1994 October | ~10 Å resolution; exposures of 628 s | each exposure covers 87 % of a rotation, so only the phase average is useful; Ferrario et al. (1997) |
| Mount Stromlo (MSO) 74-inch, SPOL polarimeter | 2000 October – 2001 February | V/I at several phases | Vennes et al. (2003) |
| VLT FORS2, grism 300V | 2024 October 31 | 28 × 45 s, 14 exposure pairs, 2.01″ slitlets, ~25 Å resolution | airmass 2.2, seeing 3.1–3.5″ in the spectra; ESO programme 114.27BU.001 |
| VLT FORS2, grism 600B | 2024 October 30–31 | 16 × 45 s, 7 exposure pairs, ~10 Å resolution | airmass 2.2–2.3; same programme |
| Gaia DR3 XP spectrum | mean of the mission's transits | 3360–10 200 Å, very low resolution | **no slit**, so no slit losses; an average over rotation |

An *exposure pair* is two consecutive exposures with the quarter-wave plate at 45° and 315°. V/I comes from the difference
of the two, which cancels most instrumental polarization.

The AAT 1994 and Mount Stromlo curves were digitised from the published figures. The AAT 1996 V/I comes from the figures of
Külebi (2010).

Three other white dwarfs serve as checks. EG 21 is the flux standard (programme 60.A-9203(E), 2024 November 4).
LP 790-29 and LP 464-57 are magnetic white dwarfs with published circular polarization, observed with FORS2 in the same
programme and mode as RE J0317−853.

## Discrepancy 1: the flux slope

We measure the slope *p* of I ∝ λ^*p* over 3700–6950 Å (least squares in ln I against ln λ), and the ratio of the median
flux in 3800 ± 50 Å to that in 6800 ± 50 Å. A Rayleigh–Jeans spectrum, the limit for a very hot black body, has
*p* = −4 and a ratio of 10.3.

| spectrum | slope *p* | I(3800)/I(6800) |
|---|---|---|
| AAT 1996 (range over 10 flux-calibrated files) | −4.30 to −4.52 | 11.9–13.8 |
| FORS2 2024, no slit correction | −3.63 | 7.8 |
| FORS2 2024, corrected for light lost to seeing | −3.80 | 8.7 |
| FORS2 2024, corrected for differential refraction as well | −3.00 | 6.1 |
| Gaia DR3 XP | −3.55 | 8.9 |

![I times wavelength to the fourth power for Gaia, FORS2 and the fitted slopes of the AAT spectrum](figures/flux_slope.png)

*Flux multiplied by λ⁴, so a Rayleigh–Jeans spectrum is flat. The grey band shows power laws with the slopes fitted to the
AAT spectra; it is not the AAT spectrum. The dips are mostly broad magnetic lines; FORS2 also shows telluric oxygen near 6280
and 6870 Å, and some of Gaia's small wiggles may come from its very low resolution.*

**FORS2 has its own problem.** At airmass 2.2 the atmosphere spreads the star by 2.4″ between 3800 and 6800 Å, more than
the 2.01″ slitlet width, and the slit was far from the direction of that spread (77–81° away). The star was centred in the
slit in a blue filter (4400 Å), so red light should have been lost. Correcting for this gives −3.00; leaving it out gives
−3.80. The Gaia value lies between them. FORS2 alone therefore does not fix the slope, but no version of it reaches the
AAT value.

**Why we trust Gaia most here**

- It has no slit.
- For EG 21, the Gaia ratio of 3800 to 6800 Å is 0.95 of the tabulated one. Correcting for this raises RE J0317−853's ratio
  to 9.4, still well below the AAT's 11.9–13.8.
- The companion LB 9802, 7″ away, would have to supply 42 % of the red flux to explain the difference. Gaia flags no blended
  transits for the star.

**What we have ruled out**

- *Rotation.* The slope changes with phase by only 0.1 in the AAT data and 0.2 in FORS2. The AAT–Gaia difference is about
  0.8 or more.
- *The FORS2 calibration choices.* Changing the response fit, the seeing profile, the flux table, or the extinction by
  ±10 % keeps the seeing-corrected slope between −3.72 and −3.84.
- *A slow change of the star,* as far as we can see: the Gaia colours show no trend over 2015–2019. There is no Gaia
  measurement in 1996.

**Likeliest cause (not tested).** Red light lost to differential refraction at the AAT: the airmass was at least 1.71, and a
star centred in the blue loses its red light at the slit edge. That steepens the spectrum in the observed direction. To
test it we would need the slit angle, the slit width, the guiding wavelength and the standard star of those nights.

**One open point on the FORS2 side.** LP 464-57, compared with its own Gaia spectrum, suggests that the polarimetric mode
is about 16 % low at 3800 Å relative to 6800 Å. That would raise the FORS2 ratio to about 9–10, still below the AAT. The
Gaia spectrum of LP 464-57 is noisy there (signal-to-noise about 3), so this is weak evidence.

## Discrepancy 2: the polarization level

![V/I of RE J0317-853 in four epochs, at the low-field phase and averaged over the rotation](figures/polarization_epochs.png)

*V/I in four epochs, smoothed to 25 Å. Left: the low-field phase, when the weaker-field side (about 185 MG) faces us and V/I is
largest. AAT 1994 is missing there because its exposures were too long. Right: the average over the rotation.*

The epochs have no common ephemeris that is good enough over 30 years, so the left panel compares the maximum of each data
set. Relative to Mount Stromlo (MSO) at the low-field phase:

| band (Å) | MSO V/I | AAT 1996 ÷ MSO | FORS2 ÷ MSO |
|---|---|---|---|
| 4300–4700 | 11.9 % | 0.63 | **1.01** |
| 4850–5150 | 12.1 % | 0.66 | **1.06** |
| 5300–5550 | 10.5 % | 0.76 | 1.23 |
| 5600–5850 | 15.3 % | 0.82 | 1.31 |
| 5950–6100 | 10.1 % | 0.82 | 1.46 |
| 6150–6500 | 6.6 % | **0.94** | 1.57 |

So Mount Stromlo sides with FORS2 in the blue and with the AAT in the red. The phase averages show the same pattern (FORS2 ÷
MSO from 1.01 to 1.63, AAT 1996 ÷ MSO from 0.71 to 0.97). AAT 1994 and AAT 1996 agree with each other within about 10 %.

### FORS2 against AAT 1996 in detail

For these two we can compare each FORS2 exposure pair with the AAT V/I at the same rotational phases. The ratio *k* is FORS2
divided by AAT, from the 14 pairs of grism 300V; the errors are only the scatter between pairs.

| band (Å) | 3750–4250 | 4250–4750 | 4750–5250 | 5250–5650 | 5650–5950 | 5950–6250 | 6250–6550 | all |
|---|---|---|---|---|---|---|---|---|
| *k* | 1.39 ± 0.01 | 1.43 ± 0.03 | 1.57 ± 0.02 | 1.57 ± 0.03 | 1.59 ± 0.02 | 1.60 ± 0.03 | 1.69 ± 0.04 | **1.55 ± 0.02** |

- One factor describes the difference well at all phases: after scaling, 0.7 % in V/I (rms) remains.
- A constant offset cannot replace the factor. Fitting both gives a factor of 1.67 ± 0.03 and an offset of −0.7 % in V/I.
- The factor rises mildly from blue to red.
- Grism 600B gives the same factor as 300V within 6 % up to 5650 Å, and 11 % more at 5650–5950 Å, when both are reduced in
  the same way.

### Which level is right?

**FORS2 is probably right.** LP 790-29 has about 10 % circular polarization. FORS2 observed it on the same night as
RE J0317−853, with the same grism and mode. Our reduction agrees with three
other red measurements (FORS1 is the twin of FORS2, so the first two weigh more):

| instrument | year | FORS2 2024 ÷ this |
|---|---|---|
| DIPol-UF, R′ band (Berdyugin et al. 2024) | 2022–24 | 1.010 ± 0.009 |
| EFOSC2, R band (Beuermann & Reinsch 2002) | 2000 | 1.02 ± 0.03 |
| FORS1 (Beuermann & Reinsch 2002) | 2000 | 1.02 ± 0.03 |

LP 464-57, a weaker signal of about 1 %, agrees with the values of Bagnulo & Landstreet (2027) from the same frames within
about 10 %. In the way V/I is measured here, errors of the wave plate can only lower |V/I|, not raise it (Bagnulo et al. 2009).
What these stars do not test is what was special about RE J0317−853: high airmass, poor seeing, a wider slitlet and a companion
7″ away. The one effect we did find, starlight in the pipeline's sky estimate, raised V/I by about 8 % and is corrected in the
300V numbers above.

**Mount Stromlo is probably low in the red.** Its polarimeter, SPOL, also observed LP 790-29 in 1994 (Schmidt et al. 1995).
FORS2 divided by SPOL shows the same trend for both stars:

| band (Å) | LP 790-29 | RE J0317−853 |
|---|---|---|
| 5300–5550 | 1.25 | 1.23 |
| 5600–5850 | 1.30 | 1.31 |
| 5950–6100 | 1.42 | 1.46 |
| 6150–6500 | 1.52 | 1.57 |

The two stars and the two telescopes differ; the polarimeter is the same. We do not know the mechanism, and LP 790-29 could
have changed since 1994.

**The AAT is then low by a factor of about 1.4–1.7 at every wavelength,** in 1994 and in 1996. The likeliest reason is its
circular-polarization scale, but we have found no published calibration of it and no standard star from those nights.

- *Dilution by unpolarized light* would also make the lines in the flux spectrum shallower by the same factor. They are at most
  1.2 times shallower. The companion LB 9802 would have to supply 23–36 % of the light; the spectra allow about 4 ± 3 %.
- *Smearing by rotation* lowers the AAT 1996 amplitude by only a few per cent.

**Did the star change instead?** We cannot exclude it, but it would need a coincidence. V/I would have to grow by nearly the same
factor at all phases between 1996 and 2000, while the flux features stayed at the same wavelengths (within 1–3 Å in the blue
and about 5 Å in the red) and the V/I peak near 5700 Å did not move. Those positions depend on the magnetic field. It would
also leave the red Mount Stromlo level unexplained.

**Are the two problems linked?** Not by simple added light. Unpolarized red light in the 1996 spectra would lower V/I in the
red, but it would also flatten the 1996 slope. The 1996 slope is too steep, not too flat.

## What would settle it

- **For the AAT data:** the observing log, raw frames or standards of October 1996 (or 1994). For the slope: slit angle, slit
  width, guiding and the flux standard. For the polarization: any star of known circular polarization, and how the
  polarization efficiency was calibrated.
- **For Mount Stromlo and SPOL:** a measured, not calculated, circular-polarization efficiency against wavelength, above all
  redward of 5300 Å.
- **For the star:** a new epoch of RE J0317−853, with a stable polarized white dwarf observed in the same night.
- **For FORS2:** an independent reduction of the RE J0317−853 frames of programme 114.27BU.001.

## Conventions

These cause most of the confusion when data sets are compared:

- **Sign of V/I:** IAU. This is −1 × the ESO pipeline and −1 × Bagnulo & Landstreet.
- **Wavelengths:** in air, in Å. V/I in the files is a fraction, not a percentage.
- **Phase:** *P* = 725.72776 s; phase 0 is a maximum of the Gaia G light curve at BJD(TDB) 2457918.11198. V/I is largest
  near phase 0.5 and smallest near phase 0. The phases of the 1996 data are Gaia phase = AAT phase + 0.244 ± 0.02. We
  obtained this offset by matching the V/I curves, so the 1996 and 2024 curves are aligned by construction.
  Changing it by ±0.02 leaves *k* the same within 0.01.
- **Phase bins:** the phase-binned files written by the scripts use an arbitrary phase zero. Prefer the exposure pairs for
  V/I: some bins hold only a few frames at one wave-plate angle, and their V/I is less reliable.
- **FORS2 flux:** the reduced I is in counts per second. Only the output of `flux_slope.py` is flux calibrated, and only in
  relative units.

## The scripts

| script | what it does |
|---|---|
| `eso_fetch.py` | downloads raw frames and their calibrations from the ESO archive |
| `build_esopipe.sh` | builds the ESO FORS pipeline 5.8.8 from ESO's kit |
| `reduce.py` | reduces one polarimetric set-up, from raw frames to V/I per pair, per phase bin and averaged |
| `pmosred.py`, `combine.py`, `polmath.py`, `crclean.py`, `runs.py`, `setups.json` | the parts `reduce.py` uses: pipeline calls, polarimetry, cosmic rays, settings |
| `masked_reduce.py` | redoes the 300V extraction with a clean sky |
| `masked_resolution.py` | measures seeing and spectral resolution from the frames |
| `trace_shift.py` | measures how far the star moves along the slit with wavelength (this gives the slit direction) |
| `stdred.py` | reduces the flux standard EG 21 |
| `flux_slope.py` | flux-calibrates the 300V spectrum and measures the slope with each slit correction |
| `gaia_xp.py`, `xp_check.py` | download the Gaia spectra; compare them with FORS2 |
| `bbcp.py` | broad-band polarization, for comparison with published values |
| `vi_scale.py` | the ratio *k* between FORS2 and AAT 1996 |
| `epochs.py` | the comparison of the four epochs, and its figure |
| `slope_figure.py` | the flux-slope figure |

### Running them

You need Python with `requirements.txt`, `curl`, `uncompress`, and the ESO FORS pipeline. Set `ESOPIPE` to the pipeline's
install directory. Each script writes into the current directory, so use an empty one per step. Below, `S` is the path to
`scripts/`, and each comment names the directory to work in.

```sh
# raw_300V  (raw_600B: the same with --gris GRIS_600B)
python $S/eso_fetch.py --ra 49.31602858 --dec -85.54043285 --prog 114.27BU.001 \
    --from 2024-10-30T12:00 --to 2024-10-31T12:00 --gris GRIS_300V
# raw_eg21
python $S/eso_fetch.py --ra 47.61329194 --dec -68.60199 --prog "60.A-9203(E)" \
    --from 2024-11-04T00:00 --to 2024-11-04T12:00 --gris GRIS_300V --cat CALIB
# raw_lp464
python $S/eso_fetch.py --ra 1.83801 --dec 12.50448 --prog 114.27BU.001 \
    --from 2024-10-29T12:00 --to 2024-10-30T12:00 --gris GRIS_300V --cat CALIB
# raw_acq  (images of the star through the slit)
python $S/eso_fetch.py --ra 49.31602858 --dec -85.54043285 --prog 114.27BU.001 \
    --from 2024-10-31T00:30 --to 2024-10-31T00:52 --cat ACQUISITION --no-calib

# red_300V, red_300V_7100, red_600B, red_lp464, std_eg21
python $S/reduce.py ../raw_300V rej0317m853_300V_2024-10-30
python $S/reduce.py ../raw_300V rej0317m853_300V_2024-10-30_to7100 --keep-work && python $S/trace_shift.py .
python $S/reduce.py ../raw_600B rej0317m853_600B_2024-10-30
python $S/reduce.py ../raw_lp464 lp464m57_300V_2024-10-29
python $S/stdred.py ../raw_eg21 --endwavelength 7100

# masked  (300V with a clean sky)
python $S/masked_reduce.py ../raw_300V ../red_300V --out .
python $S/masked_resolution.py ../raw_300V ../red_300V -o resolution.json

# xp
python $S/gaia_xp.py re0317=4613612951211823104 lb9802=4613612951211823616 \
    lp464m57=2766234439302571904 eg21=4646535078125821568

# slope
python $S/flux_slope.py ../std_eg21 ../raw_eg21/files ../red_300V_7100/reduced/*/*_average.dat \
    ../masked/resolution.json --acq ../raw_acq/files
python $S/xp_check.py ../xp ../raw_eg21/files . ../red_300V_7100/reduced/*/*_average.dat ../red_lp464

# ratio k, with your own comparison spectra in REF
python $S/vi_scale.py REF ../masked/reduced/*/pairs ../red_300V/reduced/*/frames/frames.txt -o k_300V.json
```

`vi_scale.py` and `epochs.py` need the earlier V/I data, which are not here: the AAT 1996 spectra, and curves digitised from
Ferrario et al. (1997) and Vennes et al. (2003). The FORS2 and Gaia values can be reproduced from this repository alone. The
scripts for the LP 790-29 check are not included yet.

These scripts are cleaned copies of our working ones. After cleaning we reran `flux_slope.py`, `xp_check.py`, `vi_scale.py`,
`epochs.py` and `slope_figure.py` on our reduced data, and the first two gave the same numbers as before. We also tested `eso_fetch.py`
on the acquisition images. The other scripts were not rerun from this copy; in them only paths, comments and an unused
option changed.

## References

- Bagnulo, S. & Landstreet, J. D. 2027, MNRAS 554, stag2129 ([arXiv:2611.06548](https://arxiv.org/abs/2611.06548)): FORS2 polarization of LP 464-57
- Bagnulo, S. et al. 2009, PASP 121, 993: circular polarimetry with FORS
- Barstow, M. A. et al. 1995, MNRAS 277, 971: discovery of RE J0317−853
- Berdyugin, A. V. et al. 2024, A&A 690, A10 ([arXiv:2408.03614](https://arxiv.org/abs/2408.03614)): broad-band polarimetry of white dwarfs
- Beuermann, K. & Reinsch, K. 2002, A&A 381, 487: polarimetry of LP 790-29
- Ferrario, L. et al. 1997, MNRAS 292, 205: AAT spectropolarimetry of 1994
- Filippenko, A. V. 1982, PASP 94, 715: differential refraction
- Hamuy, M. et al. 1992, PASP 104, 533: spectrophotometric standards
- Jordan, S. & Burleigh, M. R. 1999, ASP Conf. Ser. 169, 235: the 1996 AAT spectropolarimetry
- Külebi, B. 2010, PhD thesis (ADS 2010PhDT.......553K): the 1996 AAT data
- Külebi, B. et al. 2010, A&A 524, A36: parallax and mass of RE J0317−853
- Schmidt, G. D. et al. 1995, ApJ 443, 274: SPOL spectropolarimetry of LP 790-29
- Vennes, S. et al. 2003, ApJ 593, 1040: Mount Stromlo spectropolarimetry of 2000–01

Based on observations collected at the European Southern Observatory under programmes 114.27BU.001 and 60.A-9203(E). This
work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by
the Gaia Data Processing and Analysis Consortium (DPAC). Funding for the DPAC has been provided by national institutions, in
particular the institutions participating in the Gaia Multilateral Agreement.
