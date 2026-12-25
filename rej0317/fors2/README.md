# VLT/FORS2, 2024: raw frames to V/I and flux

RE J0317−853 was observed with FORS2 on 2024 October 31 (programme 114.27BU.001) through a quarter-wave plate and a Wollaston prism, which splits the light
into two beams: 28 exposures of 45 s with grism 300V, with the plate at 45° and 315° in turn. Two exposures with
opposite angles make a pair; there are 14 pairs.

The observations belong to the programme of Schreiber, Bagnulo, Parsons, Landstreet and van Roestel (114.27BU.001, "The origin of white dwarf
magnetic fields"). They are public in the ESO archive. The reduction here is ours, and they are not responsible for it.

## What you need

- Python with the packages of [`../requirements.txt`](../requirements.txt).
- The ESO FORS pipeline 5.8.8. Unpack `fors-kit-5.8.8` from the [ESO pipeline page](https://www.eso.org/sci/software/pipelines/) and build it
  (Linux; needs a C/C++ compiler and the libcurl development package):

```sh
bash build_esopipe.sh fors-kit-5.8.8 $HOME/esopipe && export ESOPIPE=$HOME/esopipe
```

## From zero to the final data

`$F` is this directory. Everything is written to the current directory, so use an empty one. No ESO account is needed.

```sh
F=$PWD; mkdir work && cd work
# 1. raw frames and their calibrations, from the ESO archive
get() { mkdir -p raw/$1 && (cd raw/$1 && shift && python $F/eso_fetch.py "$@"); }
get rej0317  --ra 49.31602858 --dec -85.54043285 --prog 114.27BU.001 --from 2024-10-30T12:00 --to 2024-10-31T12:00 --gris GRIS_300V
get lp790m29 --ra 159.73154174 --dec -20.68245392 --prog 114.27BU.001 --from 2024-10-30T12:00 --to 2024-10-31T12:00 --gris GRIS_300V
get eg21     --ra 47.61329194 --dec -68.60199 --prog "60.A-9203(E)" --from 2024-11-04T00:00 --to 2024-11-04T12:00 --gris GRIS_300V --cat CALIB
get lp464m57 --ra 1.83801 --dec 12.50448 --prog 114.27BU.001 --from 2024-10-29T12:00 --to 2024-10-30T12:00 --gris GRIS_300V --cat CALIB
get acq      --ra 49.31602858 --dec -85.54043285 --prog 114.27BU.001 --from 2024-10-31T00:30 --to 2024-10-31T00:52 --cat ACQUISITION --no-calib

# 2. ESO pipeline
run() { mkdir -p $1 && (cd $1 && shift && python $F/reduce.py "$@"); }
run red_rej0317 ../raw/rej0317 rej0317m853_300V_2024-10-30 --keep-work
run red_7100    ../raw/rej0317 rej0317m853_300V_2024-10-30_to7100 --keep-work
run red_lp790   ../raw/lp790m29 lp790m29_300V_2024-10-30 --keep-work
run red_lp464   ../raw/lp464m57 lp464m57_300V_2024-10-29
mkdir -p std_eg21 && (cd std_eg21 && python $F/stdred.py ../raw/eg21)

# 3. extraction with a clean sky: the final V/I
mkdir -p masked masked_lp790
(cd masked && python $F/masked_reduce.py ../raw/rej0317 ../red_rej0317 --variants '' &&
              python $F/masked_resolution.py ../raw/rej0317 ../red_rej0317 -o resolution.json)
(cd masked_lp790 && python $F/masked_reduce.py ../raw/lp790m29 ../red_lp790 --wmax 7650 --variants '')

# 4. flux and slope of RE J0317-853
AV=$(ls $PWD/red_7100/reduced/*/*_average.dat); mkdir -p slope
(cd red_7100 && python $F/trace_shift.py .)
(cd slope && python $F/flux_slope.py ../std_eg21 ../raw/eg21/files $AV ../masked/resolution.json --acq ../raw/acq/files &&
             python $F/xp_check.py $F/../gaia/data ../raw/eg21/files . $AV ../red_lp464)

# 5. check of the V/I scale, from the data in this repository
cd $F && python lp790_check.py
```

## What the scripts do

| script | what it does |
|---|---|
| `eso_fetch.py` | finds the science frames in the ESO archive, asks ESO which calibrations belong to them, downloads all |
| `reduce.py` | runs one data set through `pmosred.py` and `combine.py`; special settings are in `setups.json` |
| `pmosred.py` | cosmic rays (`crclean.py`, L.A.Cosmic), then the ESO recipes for bias, calibration and science |
| `combine.py`, `polmath.py` | V/I from the two beams, averages, phase bins, checks |
| `masked_reduce.py` | repeats the extraction with a clean sky (below); **its V/I is the final one** |
| `masked_resolution.py` | seeing and spectral resolution from the frames themselves |
| `stdred.py` | reduces the flux standard EG 21 like the target |
| `flux_slope.py` | flux calibration, slit corrections, slope |
| `xp_check.py` | Gaia slopes; flux calibration through a second star, LP 464-57 |
| `trace_shift.py` | how far the star moves along the slit with colour, which gives the direction of the slit |
| `lp790_check.py` | V/I of LP 790-29 against published values |
| `runs.py`, `bbcp.py` | settings and helpers |

## Polarization: the method

For each frame *R* = (*F*₁ − *F*₂)/(*F*₁ + *F*₂) from the two beams. For a pair, V/I = ½[*R*(45°) − *R*(315°)]. Whatever is the same in both
exposures, such as the different transmission of the beams, cancels. The sign is IAU, which is −1 × the ESO pipeline.

**Clean sky.** The ESO recipe takes the sky from the whole slit, including the wings of the star's image. With 3″ seeing this puts starlight
into the sky, lowers I and raises V/I by about 6 %. `masked_reduce.py` uses only sky at least 28 pixels (7″) from the star and sums the star over
±20 pixels. Other widths change V/I by 0.6 % or less.

**Not corrected:** the known imperfection of the wave plate with wavelength, and there was no circular-polarization standard that night. The check with LP 790-29
covers both within its accuracy.

## Flux: the method

1. Counts ÷ response from EG 21 (2024 November 4, 5″ slit; fluxes of Hamuy et al. 1992), with the mean extinction of Paranal.
2. Correction for light lost at the 2″ slit in the measured seeing. Slope over 3700–6950 Å: −3.63 before, −3.80 after.
3. Correction for refraction (Filippenko 1982). At airmass 2.2 the star's red image lies 2.4″ from its blue image. The star was centred in blue light. It moved
   only 0.35–0.55″ along the slit, not 2.4″, so the slit was about 79° from the vertical and the red light was partly cut off. Slope after this
   correction: −3.00.

Step 3 overcorrects: the result is too flat for any hot star. The truth lies between steps 2 and 3. So this observation cannot fix the slope of the
star. (The slopes in the main README are over 4300–6700 Å and therefore differ.)

## Files in `data/`

| file | contents |
|---|---|
| `rej0317_vi_average.dat` | V/I averaged over the 14 pairs |
| `rej0317_vi_phasebin0.dat` … `7` | V/I in 8 phase bins, with an **arbitrary phase zero** (BJD 2460614.0) |
| `rej0317_pairs/pair00.dat` … `13` | V/I per pair; use these to compare at a given phase |
| `rej0317_frames.txt` | time, plate angle, airmass and seeing per exposure |
| `rej0317_seeing.json` | seeing and resolution measured in the spectra |
| `rej0317_flux.dat` | relative flux after steps 1, 2 and 3 |
| `eg21_response.dat` | response from the flux standard |
| `lp790m29_vi_average.dat`, `lp790_check.json` | LP 790-29 and its comparison with published values |
| `lp464m57_vi_average.dat` | LP 464-57, ESO pipeline |

The first lines of each file name its columns. V/I is a fraction.

`setups.json` also has settings for the 600B grism, used on the same night. Those data are not included.
