# RE J0317−853: two disagreements between data sets

RE J0317−853 (V CL Oct) is a hot, massive, strongly magnetic white dwarf that rotates every 725.7 s. Its field covers
roughly 180–800 MG, so its optical spectrum has no simple Balmer lines, and the light is circularly polarized by up to
about 20 %.

We compared two sets of optical spectropolarimetry: one from the Anglo-Australian Telescope (AAT) in 1996 and one from
FORS2 on the VLT in 2024. They disagree in two ways:

1. **Flux slope.** The 1996 flux falls towards the red more steeply than FORS2, more steeply than the Gaia spectrum, and
   more steeply than a Rayleigh–Jeans spectrum. We think the 1996 slope is instrumental, but we have not shown how.
2. **Polarization level.** At the same rotational phases the circular polarization V/I is about 1.55 times larger in 2024
   than in 1996. The curves have a similar shape. We do not know which level is right, or whether the star changed.

This page describes the evidence, what we have ruled out, and what is still open. The scripts behind the FORS2 and Gaia
numbers are in [`scripts/`](scripts/). The 1996 spectra are not public and are not included; only numbers measured from
them are given.

## The data

| data | date | set-up | what matters here |
|---|---|---|---|
| AAT, RGO spectrograph | 1996 October 16–17 | 250B grating, 3350–7080 Å, ~7 Å resolution, ~1 min time resolution | the star never rises above airmass 1.71 at this site; described in Külebi (2010), Chapter 5 |
| VLT FORS2, grism 300V | 2024 October 31 | 28 × 45 s, 14 exposure pairs, 2.01″ slitlets, ~25 Å resolution | airmass 2.2, seeing 3.1–3.5″ in the spectra; ESO programme 114.27BU.001 |
| VLT FORS2, grism 600B | 2024 October 30–31 | 16 × 45 s, 7 exposure pairs, ~10 Å resolution | airmass 2.2–2.3; same programme |
| Gaia DR3 XP spectrum | mean of the mission's transits | 3360–10 200 Å, very low resolution | **no slit**, so no slit losses; an average over rotation |

An *exposure pair* is two consecutive exposures with the quarter-wave plate at 45° and 315°. V/I comes from the difference
of the two, which cancels most instrumental polarization.

Two white dwarfs serve as checks: EG 21, the flux standard (programme 60.A-9203(E), 2024 November 4), and
LP 464-57 = WD 0004+122, a magnetic white dwarf with known circular polarization, observed in the same mode as
RE J0317−853.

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

We averaged V/I in broad bands and compared each FORS2 exposure pair with the AAT V/I at the same rotational phases. The
ratio *k* is FORS2 divided by AAT; *k* = 1 would mean agreement.

| band (Å) | *k*, grism 300V | *k*, grism 600B |
|---|---|---|
| 3750–4250 | 1.39 ± 0.01 | 1.48 ± 0.02 |
| 4250–4750 | 1.43 ± 0.03 | 1.53 ± 0.06 |
| 4750–5250 | 1.57 ± 0.02 | 1.70 ± 0.05 |
| 5250–5650 | 1.57 ± 0.03 | 1.76 ± 0.06 |
| 5650–5950 | 1.59 ± 0.02 | 1.96 ± 0.08 |
| 5950–6250 | 1.60 ± 0.03 | 2.13 ± 0.09 |
| 6250–6550 | 1.69 ± 0.04 | – |
| **all** | **1.55 ± 0.02** | **1.80 ± 0.07** |

The errors are the scatter between exposure pairs only. As an example, the exposure pair nearest the polarization maximum
has a mean V/I over 5650–5800 Å of 22.3 % in FORS2; the AAT value at the same phases is 13.6 %.

![FORS2 V/I near maximum and minimum, and the ratio to AAT per band](figures/polarization_level.png)

*Left: FORS2 V/I (300V) of the exposure pairs nearest the maximum and the minimum. Right: the ratio to the AAT V/I per band.*

**What the ratio looks like**

- One factor describes the 300V data well: after scaling, the remaining difference is 0.7 % in V/I (rms).
- A constant offset cannot replace the factor. Fitting both gives a factor of 1.67 ± 0.03 and an offset of −0.7 % in V/I.
- The factor grows from blue to red in both grisms, so it is not a single number either.
- The two grisms differ. Part of this is the sky subtraction. The ESO pipeline fits the sky over rows that contain
  starlight, which makes |V/I| too large. We redid the 300V data with a clean sky, which lowered *k* from 1.68 to 1.55. We
  have not redone 600B, so its *k* is probably too high.

**Checks on the FORS2 level**

- LP 464-57 was observed in the same mode. Our V/I agrees with that of Bagnulo & Landstreet (2027) from the same frames to
  within about 10 % (0.76, 0.78 and 0.98 % in *b*, *v* and *R*, against their 0.76, 0.83 and 0.90 %).
- Independent broad-band polarimetry of that star with another instrument (Berdyugin et al. 2024) gives similar values:
  0.81–0.98, 0.68–0.79 and 1.18–1.27 % in slightly different bands. The star varies, so this is a rough check.
- Errors of the wave plate with wavelength can only lower |V|, and by less than 1 %.

These checks support the FORS2 scale to roughly 10 %, not 50 %. They do not cover the high polarization of RE J0317−853.

**What we have ruled out on the AAT side**

- *Dilution by the companion.* It would have to supply 23–36 % of the light; the spectra allow about 4 ± 3 %.
- *Smearing by rotation.* The AAT spectra are averaged over eighths of a rotation, which lowers the amplitude by only a few
  per cent.

**What is left**

| explanation | for | against, or missing |
|---|---|---|
| The AAT circular-polarization scale is too low by about 1.5 | one factor fits most of the difference; the AAT flux slope also looks wrong | we have no polarized standard from those nights; the factor changes with wavelength |
| The star changed between 1996 and 2024 | nothing in the FORS2 checks excludes it | a similar curve with a different level would need an explanation; no measurement in between that we have compared |
| The FORS2 scale is too high | the pipeline sky effect was real | that effect is only about 8 %; LP 464-57 agrees with others |

**Are the two problems linked?** Not by simple added light. Unpolarized light added to the 1996 spectra would lower V/I. To
make *k* grow towards the red, that light would have to be red, and it would then flatten the 1996 slope. The 1996
slope is too steep, not too flat.

## What would settle it

- **For the AAT data:** the observing log, raw frames or standards of 1996 October 16–17. For the slope: slit angle, slit
  width, guiding and the flux standard. For the polarization: any star of known circular polarization, and how the
  polarization efficiency was calibrated.
- **For the level of V/I:** another epoch with enough time resolution. Vennes et al. (2003) observed the star with a
  different spectropolarimeter in 2000–2002; we have not compared the levels. The AAT spectra of 1994 (Ferrario et al.
  1997) used exposures of about 10 minutes, almost a full rotation, so they cannot decide it.
- **For FORS2:** an independent reduction of programme 114.27BU.001, and a clean-sky reduction of the 600B frames.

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
| `vi_scale.py` | the ratio *k* |
| `make_figures.py` | the two figures |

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

`vi_scale.py` needs a second set of V/I spectra spread over one rotation. We used the AAT data, which are not here, so the
values of *k* cannot be reproduced from this repository alone. The FORS2 and Gaia values can.

These scripts are cleaned copies of our working ones. After cleaning we reran `flux_slope.py`, `xp_check.py`, `vi_scale.py`
and `make_figures.py` on our reduced data, and the first two gave the same numbers as before. We also tested `eso_fetch.py`
on the acquisition images. The other scripts were not rerun from this copy; in them only paths, comments and an unused
option changed.

## References

- Bagnulo, S. et al. 2009, PASP 121, 993: circular polarimetry with FORS
- Bagnulo, S. & Landstreet, J. D. 2027, MNRAS 554, stag2129 ([arXiv:2611.06548](https://arxiv.org/abs/2611.06548)): FORS2 polarization of LP 464-57
- Barstow, M. A. et al. 1995, MNRAS 277, 971: discovery of RE J0317−853
- Berdyugin, A. V. et al. 2024, A&A 690, A10 ([arXiv:2408.03614](https://arxiv.org/abs/2408.03614)): broad-band polarimetry of white dwarfs
- Ferrario, L. et al. 1997, MNRAS 292, 205: AAT spectropolarimetry of 1994
- Filippenko, A. V. 1982, PASP 94, 715: differential refraction
- Hamuy, M. et al. 1992, PASP 104, 533: spectrophotometric standards
- Külebi, B. 2010, PhD thesis (ADS 2010PhDT.......553K): the 1996 AAT data
- Külebi, B. et al. 2010, A&A 524, A36: parallax and mass of RE J0317−853
- Vennes, S. et al. 2003, ApJ 593, 1040: spectropolarimetry of 2000–2002

Based on observations collected at the European Southern Observatory under programmes 114.27BU.001 and 60.A-9203(E). This
work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by
the Gaia Data Processing and Analysis Consortium (DPAC). Funding for the DPAC has been provided by national institutions, in
particular the institutions participating in the Gaia Multilateral Agreement.
