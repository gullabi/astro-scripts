# AAT 1994 and 1996: raw frames to V/I and flux

Both nights used the 3.9 m Anglo-Australian Telescope, the RGO spectrograph and a rotating quarter-wave plate. A calcite block behind the slit splits
the light into two beams, so each frame has four spectra: two beams in each of two apertures, A and B. The star is in
one aperture and the other sees the sky.

| | 1994 October 10 | 1996 October 16 |
|---|---|---|
| observers (from the headers) | Bailey, Wickramasinghe, Ferrario | Burleigh, Jordan, Rainger |
| grating, range used | 270R, 4180–7120 Å | 250B, 3400–7080 Å |
| RE J0317−853 | 38 exposures of 300 s (runs 37–64, 66–75) | 33 files of 12 exposures of 53.9 s, one per minute (runs 3–21, 26–39) |
| flux standard | LDS 749B | Feige 110, in aperture A only |
| wave plate | 95°, 185°; once 0° and 90° | 95°, 185°; 0° in runs 3, 4, 6, 29 |

## From zero to the final data

```sh
# 1. raw frames, 93 + 48 files, from the public AAT archive at Data Central; no account needed
python fetch.py 19941010 3-95 raw/aat1994
python fetch.py 19961016 1-50 raw/aat1996          # runs 49 and 50 do not exist and are reported
# 2. flux standards (CALSPEC, STScI)
B=https://archive.stsci.edu/hlsps/reference-atlases/cdbs/current_calspec
mkdir -p std && for s in feige110 lds749b; do curl -o std/${s}_stisnic_008.fits $B/${s}_stisnic_008.fits; done
# 3. beams
python reduce.py 1994 raw/aat1994 out1994
python reduce.py 1996 raw/aat1996 out1996
# 4. V/I, wave-plate test, flux, slopes
python spectra.py 1994 out1994 std/lds749b_stisnic_008.fits
python spectra.py 1996 out1996 std/feige110_stisnic_008.fits
# 5. does the slit change V/I?
python aperture_test.py out1996
```

The archive's search page lists only the arcs and the flat field of 1996. The spectra themselves are there, but have to be requested by run
number, which `fetch.py` does. Steps 3 and 4 take about a minute each.

## What `reduce.py` does

1. **Background** (bias and scattered light): the median of unexposed rows on both sides of each beam.
2. **Extraction:** the sum over the beam, with cosmic rays replaced by the smooth spatial profile.
3. **Sky:** the same beam in the other aperture, scaled by the relative transmission of the apertures (0.995 and 1.001 from the dome
   flat of 1996; taken as 1 in 1994).
4. **Wavelengths:** copper–argon arcs, one polynomial per beam; the lines scatter by 0.4–0.7 Å (1994) and 0.6–1.0 Å (1996).
5. **Time:** middle of the exposure, corrected to the barycentre, then to rotation phase.

No flat field is applied. In V/I the pixel response cancels between the two plate positions.
Skipped frames: 1994 runs 9, 10 and 35 (star outside the usual position, shifted arc); 1996 runs 1 (test) and 40 (stopped after 5
exposures). Exposures with less than 15 % of the usual light are dropped too (5 in 1996).

## What `spectra.py` does

**V/I.** Each exposure gives *q* = (*o* − *e*)/(*o* + *e*) from the two beams. Half the difference of *q* between 95° and 185°
is V/I; it cancels the different transmission of the beams. For 1996 this is done in 8 phase bins. In 1994 an exposure covers 41 % of a
rotation, so only the average over the rotation is given. **V/I in the files is as measured. It is not corrected for the wave-plate angle.**

**Wave-plate test.** If the plate is at angle θ and its true zero is at *a*, the signal is proportional to sin 2(θ − *a*). The
observers meant 95° and 185° to be the best positions, that is *a* near 50°. The ratio of the signal at 0° to that at 95° then gives *a* and the loss:

| *a* | signal at 0° ÷ 95° (absolute) | part of V/I measured at 95°/185° |
|---|---|---|
| 50° (right) | 0.985 | 1.00 |
| 24.3° (what 1996 gives) | 1.20 | 0.62 |

The signal at 95°/185° is described by a smooth curve in rotation phase and the exposures at 0° are compared with it. As a control,
each normal run is compared with the curve of all others: the mean is 0.99, with a scatter of 0.07 per run. That
scatter sets the error of the test.

What could mislead it: the test assumes that the plate is a perfect quarter-wave plate. If it were not, the loss would be larger still, and the test
would not see it. The 0° exposures of 1996 have no partner at 90°, so the transmission of the beams is taken from the other runs; leaving
it free gives the same ratio (1.25 ± 0.06). Without any sky subtraction the ratio falls to 1.08–1.12, so it depends on the sky being right.

**Apertures A and B (1996).** `aperture_test.py` compares V/I in the two apertures. The flux colour changes by a factor of 2.5 between them, but V/I
agrees: B ÷ A = 1.005 ± 0.010, the mean of seven bands of 400 Å. So the light lost at the slit does not change V/I. In one broad band, 4000–6500 Å, the ratio is
1.055 ± 0.017, because the colour changes the weight of each wavelength.

**Flux.** Counts are corrected for atmospheric extinction and divided by the response from the standard star. Light lost at the slit is
**not** corrected, and it dominates: see the slopes per run in `slopes.tsv`. Do not use these fluxes for the slope of the star. Our 1994
slope (−4.3 to −4.5) also differs from the published one (−3.05); we do not know which steps cause this.

## Files in `data/1994` and `data/1996`

| file | contents |
|---|---|
| `vi_average.dat` | V/I averaged over the rotation, with errors |
| `vi_phase0.dat` … `7` (1996) | V/I in phase bins centred on *n*/8 of the Gaia ephemeris; subtract 0.10 to line up with FORS2 |
| `plate_test.json` | the wave-plate test, for the whole range and (1996) in four bands |
| `aperture_test.tsv` (1996) | V/I and counts in aperture B ÷ A, per band |
| `signal_4000_6500.dat` (1996) | signal of every exposure, for the figure |
| `flux_apertureA.dat`, `B` | mean flux per aperture |
| `slopes.tsv` | slope of every run |
| `arc.txt` | arc fits |
