# RE J0317−853 with FORS2: does this reduction make sense?

RE J0317−853 (V CL Oct) is a hot, massive, strongly magnetic white dwarf that rotates every 725.7 s (Barstow et al. 1995). Its field covers
roughly 180–800 MG, so its optical spectrum has no simple Balmer lines, and the light is circularly polarized by up to
about 20 %.

We reduced the VLT/FORS2 spectropolarimetry of 2024 October 31 from the raw frames in the ESO archive. **We would like to know whether the reduction makes
sense**, because the result disagrees with the other observations of this star:

| | FORS2 2024 | the others |
|---|---|---|
| **Flux slope** *p* (F ∝ λ^*p*, 4300–6700 Å) | −2.8 to −4.0, depending on the slit correction | Gaia −3.5; CTIO −3.7; Mount Stromlo −4.5 to −4.7; AAT −3.0 to −4.7 |
| **Circular polarization** V/I | mean 7.6 % (4300–5700 Å); 2 to 13 % during the rotation | FORS2 is 1.38 times the AAT of 1996 at all wavelengths; it equals Mount Stromlo in the blue and is 1.6 times higher at 6300 Å |

Our present view: the FORS2 polarization is probably right and its flux slope is not usable. Both need a second pair of eyes.

## The FORS2 reduction

![FORS2 V/I, and FORS2 flux divided by the Gaia flux](figures/fors2_result.png)

*Left: V/I in 10 Å bins; it changes as the star rotates. Right: the FORS2 flux divided by the Gaia flux, for each step of the slit correction.*

The observations belong to the programme of Schreiber, Bagnulo, Parsons, Landstreet and van Roestel (114.27BU.001, "The origin of white dwarf
magnetic fields"). They are public in the ESO archive. The reduction here is ours, and they are not responsible for it.

The data are 28 exposures of 45 s with grism 300V and a 2″ slit, with the quarter-wave plate at 45° and 315° in turn: 14 pairs. The airmass was 2.2 and the
seeing in the spectra 3.1–3.5″. The steps are:

1. **Basic reduction:** cosmic rays (L.A.Cosmic), then the ESO FORS pipeline 5.8.8 for bias, flat field and wavelengths.
2. **Extraction, our own (for V/I):** ±20 pixels around the star, with the sky taken only from pixels at least 7″ away. The flux still uses the
   pipeline's extraction.
3. **V/I:** half the difference of the beam ratio between the two plate positions, for each pair. The sign is IAU, opposite to the ESO pipeline.
4. **Flux:** response from the standard star EG 21, observed four nights later through a 5″ slit, then corrections for seeing and refraction at the slit.

Scripts, commands and reduced data: [`fors2/`](fors2/).

### What we would like checked

1. **Sky.** The pipeline takes the sky from the whole slit. In this seeing that includes light of the star, and it raises V/I by about 6 %. Is our cleaner sky the
   right remedy?
2. **Scale of V/I.** No circular-polarization standard was observed that night, and we do not correct the known imperfection of the wave plate with wavelength. We
   rely on the white dwarf LP 790-29 instead (below). Is that enough?
3. **Flux.** The slit was about 79° from the vertical, so refraction moved red light out of it. Our correction for this overshoots: the slope goes from
   −4.0 to −2.8. Is there a better way, or should the flux be given up?
4. **Anything we missed** in how the pipeline was used. An independent reduction of programme 114.27BU.001 would be the best test.

### What supports the polarization

LP 790-29 is a white dwarf with about 10 % circular polarization. FORS2 observed it on the same night with the same set-up:

| instrument | year | FORS2 2024 ÷ this |
|---|---|---|
| DIPol-UF, R′ band (Berdyugin et al. 2024) | 2022–24 | 1.010 ± 0.005 |
| EFOSC2, R band (Beuermann & Reinsch 2002) | 2000 | 1.02 ± 0.03 |
| FORS1 (Beuermann & Reinsch 2002) | 2000 | 1.02 ± 0.03 |

The errors are those of the measurements; they do not include the uncertainty of our averaging over each band. A third star, LP 464-57, with only
about 1 % polarization, agrees with Bagnulo & Landstreet (2027) within about 10 %. Errors of the wave plate can only lower |V/I|, not raise it (Bagnulo et al. 2009).

What this does not test is what was special about RE J0317−853 that night: high airmass, poor seeing and a companion 7″ away.

## The other observations

FORS2 is one of six data sets. We also went back to the raw frames of the AAT. The main result there: **its wave plate was probably set at the wrong
angle**, in both years. This lowers V/I by the same factor at all wavelengths, and it explains most or all of the difference from FORS2.

| data | date | set-up | what matters here |
|---|---|---|---|
| CTIO 4 m, spectrum without polarization | 1994 January 26 | 4240–6000 Å, 23 min | digitised from Ferrario et al. (1997) |
| AAT, RGO spectrograph | 1994 October 10 | 270R grating, exposures of 300 s | each exposure covers 41 % of a rotation; Ferrario et al. (1997) |
| AAT, RGO spectrograph | 1996 October 16 | 250B grating, 3350–7080 Å, one exposure per minute, ~2″ slit | airmass 1.71–2.0; Jordan & Burleigh (1999), Külebi (2010) |
| Mount Stromlo (MSO) 74-inch, SPOL | 2000 October – 2001 February | 2.4″ slit, fixed east–west | digitised from Vennes et al. (2003) |
| VLT FORS2, grism 300V | 2024 October 31 | 28 × 45 s, 14 exposure pairs, 2″ slit | airmass 2.2, seeing 3.1–3.5″ in the spectra |
| Gaia DR3 XP spectrum | mean of the mission's transits | 3360–10 200 Å, very low resolution | **no slit**; an average over the rotation |

## Discrepancy 1: the flux slope

![Every data set divided by the same black body, and the slope of each](figures/flux_slopes.png)

*Left: every spectrum divided by the same black body of 33 000 K, close to the star's published temperature (33 800 K, Vennes et al.
2003). A flat line at 1 falls towards the red as a hot star does. The grey band covers 25 000–50 000 K. Right: the slope
of each spectrum, in the order of the legends on the left.*

The slope is *p* in F ∝ λ^*p*, measured over 4300–6700 Å, the range that all data but CTIO cover. Black bodies between 25 000 and
50 000 K have −3.4 to −3.7, and no black body, however hot, falls faster than −4. The star is not
a black body, so the band is a guide, not a fit.

| spectrum | slope |
|---|---|
| **Gaia DR3** | **−3.53** |
| CTIO 1994, as published (4300–5980 Å; Gaia has −3.79 in this range) | **−3.71** |
| FORS2 2024: no slit correction / seeing loss corrected / refraction corrected too | −3.84 / −4.02 / −2.84 |
| Mount Stromlo 2000–01: low-field phase / opposite phase | −4.69 / −4.47 |
| AAT 1996, as published | −4.56 |
| AAT 1996, our reduction: aperture A / aperture B | −4.65 / −2.97 |
| AAT 1994, as published | −3.05 |
| AAT 1994, our reduction: aperture A / aperture B | −4.53 / −4.33 |

**Why the slit spectra are wrong.** From the southern hemisphere's observatories this star (declination −85.5°) is always low in the sky.
The atmosphere then spreads its light into a short spectrum along the vertical: 2.4″ between 3800 and 6800 Å for FORS2. A narrow slit that is
not vertical cuts off one end of it. Which end depends on how the star was centred.

The AAT 1996 frames show this directly. The star was moved between two apertures, A and B, every few minutes.
In A the slope per run is −3.6 to −6.0; in B it is −2.4 to −3.3. The star cannot do that in minutes, and the flux
standard was observed in A only. The published slope is close to that of aperture A alone. It says nothing about the star.

For FORS2 the size of the correction is as uncertain as the slope itself, so FORS2 cannot settle it either. For Mount Stromlo we have no
raw data; the same effect is likely there, but we have not shown it.

**Use Gaia for the slope.** It has no slit, and it reproduces the tabulated flux ratio 3800/6800 Å of the standard star EG 21 within 5 %.
Two older measurements support it:

- *CTIO 1994.* Its flux agrees with Gaia's within 5 % everywhere between 4300 and 5950 Å, in absolute units and 20 years earlier.
  The AAT flux published for October of the same year is 30 % lower than Gaia's from 4600 to 5800 Å and equal to it at 7000 Å.
- *Photometry of 1994* (Barstow et al. 1995), which has no slit: B − V = −0.16 and V − R = 0.01 give a slope of about −3.1 ± 0.3
  between 4400 and 6400 Å. The error is large because the star varies by ±0.1 mag and the filters were not observed at the same time. Slopes
  of −4.5 are excluded.

### Was this noticed before?

In part. We read the papers that publish optical spectra of this star:

- **Barstow et al. (1995)** say so directly. Their spectrum from the ESO NTT was 30–40 % too low, and its blue and red halves did not join,
  "indicating that there is a problem with the flux calibration". They blamed the low altitude of the star. They also distrusted their SAAO spectrum, to a lesser
  degree, and took the temperature from the ultraviolet instead.
- **Ferrario et al. (1997)** call the spectrum "very steep, consistent with a high effective temperature". Their Fig. 9 shows the CTIO and AAT
  spectra side by side with visibly different slopes; the text does not comment on it.
- **Jordan & Burleigh (1999), Vennes et al. (2003) and Külebi (2010)** do not mention the slope. Their results rest on the lines, the polarization
  and, for the temperature, mostly the ultraviolet, so a wrong optical slope did little harm.

We found no paper that compares the slopes of the different data sets, or that points out that some are steeper than any black body. We searched the later
literature by keyword only, so we may have missed one.

## Discrepancy 2: the polarization level

The slope problem does not cause this one. V/I is a ratio of two beams through the same slit, so light lost at the slit cancels. The AAT 1996 data
confirm it: between apertures A and B the colour of the flux changes by a factor of 2.5, but V/I stays the same (B ÷ A = 1.005 ± 0.010, the mean of seven
bands from 3800 to 6600 Å; [`aat/aperture_test.py`](aat/aperture_test.py)).

![V/I in four epochs, at the low-field phase and averaged over the rotation](figures/polarization_epochs.png)

*V/I as measured, smoothed to 25 Å. Left: the low-field phase, when the weaker-field side (about 185 MG) faces us and V/I is
largest. AAT 1994 is missing there because its exposures were too long. Right: the average over the rotation. The AAT curves are our
reduction of the raw frames.*

Relative to Mount Stromlo at the low-field phase:

| band (Å) | MSO V/I | AAT 1996 ÷ MSO, our reduction | AAT 1996 ÷ MSO, published | FORS2 ÷ MSO |
|---|---|---|---|---|
| 4300–4700 | 11.9 % | 0.71 | 0.63 | **1.01** |
| 4850–5150 | 12.1 % | 0.79 | 0.67 | **1.06** |
| 5300–5550 | 10.5 % | 0.87 | 0.76 | 1.23 |
| 5600–5850 | 15.3 % | **0.99** | 0.82 | 1.31 |
| 5950–6100 | 10.1 % | **1.04** | 0.82 | 1.46 |
| 6150–6500 | 6.6 % | **1.08** | **0.94** | 1.57 |

### The AAT: one factor, and a likely cause

![Left: V/I against phase for two wave-plate settings. Right: AAT spectrum times 1.38 against FORS2](figures/aat_plate.png)

*Left: each dot is one exposure of about a minute. Right: V/I averaged over the rotation; the AAT × 1.38 falls on FORS2.*

- **FORS2 ÷ AAT 1996 = 1.38 ± 0.01**, from 14 exposure pairs compared at the same rotation phases. The factor is the same at all
  wavelengths (1.36–1.43 in seven bands from 3750 to 6550 Å) and at all phases (0.4 % in V/I remains).
- For the *published* AAT values the factor is 1.55, rising from 1.39 in the blue to 1.69 in the red. Part of the old disagreement therefore came from
  that reduction. We do not know which step.
- AAT 1994 and AAT 1996 agree with each other within about 10 %.

**The cause is probably the angle of the wave plate.** V/I is measured with a quarter-wave plate that is turned between two positions 90° apart.
The signal is largest only if these positions are 45° from the axis of the polarizer. The AAT used 95° and 185°.
A few exposures were made at 0° or 90°. If 95° and 185° were right, these would show 0.985 of the normal signal. They show more:

| night | plate | signal ÷ signal at 95°/185° | true V/I ÷ measured V/I |
|---|---|---|---|
| 1996 | 0° (46 exposures) | 1.20 ± 0.03 | 1.60 (1.45–1.76) |
| 1994 | 0° (one exposure) | 1.19 ± 0.08 | 1.55 (1.23–1.92) |
| 1994 | 90° (one exposure) | 1.24 ± 0.08 | 1.79 (1.43–2.18) |

So the best angle was about 20° away, and the AAT values must be raised. This test uses the AAT data alone. Its correction agrees with the 1.38 that FORS2 asks for at
1.5 times the error. The correction is much less certain than the test itself, because a small error in the measured ratio
becomes a large one in the factor. It also assumes that only the angle was wrong.

**What else could lower the AAT values?** Unpolarized light from the companion, LB 9802, would have to supply about a quarter of
the light; it would then also make the lines in the flux spectrum shallower, and they are not shallow enough. Rotation during the
exposures lowers the 1996 values by only a few per cent.

### Mount Stromlo: probably low in the red

Its polarimeter, SPOL, also observed LP 790-29, in 1994 (Schmidt et al. 1995). FORS2 divided by SPOL shows the same trend for both stars:

| band (Å) | LP 790-29 | RE J0317−853 |
|---|---|---|
| 5300–5550 | 1.25 | 1.23 |
| 5600–5850 | 1.30 | 1.31 |
| 5950–6100 | 1.41 | 1.46 |
| 6150–6500 | 1.52 | 1.57 |

Two stars, two telescopes, one polarimeter. We do not know the mechanism, and LP 790-29 could have changed since 1994. The agreement of the AAT with Mount
Stromlo in the red would then be a coincidence of two errors.

### Could the star have changed?

We cannot exclude it, but nothing asks for it. After one constant factor, the 1996 and 2024 spectra agree in every feature, at
every phase.

## What else would help

- **AAT:** a polarization standard, or a note on how the zero of the wave plate was set in 1994–96. Who observed may
  remember: J. Bailey, L. Ferrario and D. Wickramasinghe (1994); M. Burleigh, S. Jordan and P. Rainger (1996).
- **SPOL:** a measured circular-polarization efficiency against wavelength, above all redward of 5300 Å.
- **Slope:** a spectrum through a wide slit (5″ or more) at the parallactic angle, with a standard at the same airmass.

## Where everything is

| folder | data | contents |
|---|---|---|
| [`aat/`](aat/) | AAT 1994 October 10 and 1996 October 16 | download of the raw frames, reduction, wave-plate test |
| [`fors2/`](fors2/) | VLT/FORS2 2024 October 31 | download, reduction with the ESO pipeline, clean-sky extraction, flux calibration, check with LP 790-29 |
| [`gaia/`](gaia/) | Gaia DR3 | download of the calibrated spectra |
| [`published/`](published/) | Mount Stromlo 2000–01, CTIO 1994, and the published AAT and LP 790-29 results | values read from the figures of the papers |
| [`comparison/`](comparison/) | all of the above | the comparisons and the figures of this page |

Each folder has a README that says where the data come from, how to run the scripts, which corrections are made and what is
known to be wrong. The reduced spectra are in the `data/` subfolders. Raw frames and papers are not copied here; the READMEs say how
to get them. With the reduced data included, the figures can be redrawn without any download:

```sh
pip install -r requirements.txt
cd comparison && python fors2_result.py && python slopes.py && python epochs.py && python aat_plate.py
```

## Conventions

- **Sign of V/I:** IAU. This is −1 × the ESO pipeline and −1 × Bagnulo & Landstreet.
- **Wavelengths:** in air, in Å. V/I in the files is a fraction, not a percentage, except where the header says so.
- **Phase:** *P* = 725.72776 s; phase 0 is a maximum of the Gaia G light curve at BJD(TDB) 2457918.11198. V/I is largest
  near phase 0.5. In 1996 this ephemeris is off: the AAT phases computed with it must be lowered by 0.10 to match FORS2, about 2.5 times the
  error expected from the period. We found this shift by matching the V/I curves. The published AAT phases are Gaia phase − 0.244.
- **Phase bins of FORS2** use another, arbitrary zero. Use the exposure pairs to compare V/I at a given phase.

## References

- Bagnulo, S. & Landstreet, J. D. 2027, MNRAS 554, stag2129 ([arXiv:2611.06548](https://arxiv.org/abs/2611.06548)): FORS2 polarization of LP 464-57
- Bagnulo, S. et al. 2009, PASP 121, 993: circular polarimetry with FORS
- Barstow, M. A. et al. 1995, MNRAS 277, 971: discovery of RE J0317−853
- Berdyugin, A. V. et al. 2022, A&A 657, A105: the DIPol-UF passbands
- Berdyugin, A. V. et al. 2024, A&A 690, A10 ([arXiv:2408.03614](https://arxiv.org/abs/2408.03614)): broad-band polarimetry of white dwarfs
- Beuermann, K. & Reinsch, K. 2002, A&A 381, 487: polarimetry of LP 790-29
- Ferrario, L. et al. 1997, MNRAS 292, 205: AAT spectropolarimetry of 1994
- Filippenko, A. V. 1982, PASP 94, 715: differential refraction
- Hamuy, M. et al. 1992, PASP 104, 533: spectrophotometric standards
- Jordan, S. & Burleigh, M. R. 1999, ASP Conf. Ser. 169, 235: the 1996 AAT spectropolarimetry
- Külebi, B. 2010, PhD thesis, Heidelberg ([archive](https://archiv.ub.uni-heidelberg.de/volltextserver/11363/)): the 1996 AAT data
- Schmidt, G. D. et al. 1995, ApJ 443, 274: SPOL spectropolarimetry of LP 790-29
- Vennes, S. et al. 2003, ApJ 593, 1040: Mount Stromlo spectropolarimetry of 2000–01

This work uses data of the Anglo-Australian Telescope from the AAT archive at Data Central. Based on observations collected at the European Southern Observatory under programmes 114.27BU.001 and 60.A-9203(E). This
work has made use of data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by
the Gaia Data Processing and Analysis Consortium (DPAC). Funding for the DPAC has been provided by national institutions, in
particular the institutions participating in the Gaia Multilateral Agreement.
