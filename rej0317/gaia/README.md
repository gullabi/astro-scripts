# Gaia: spectra without a slit

`gaia_xp.py` downloads the mean low-resolution (XP) spectra of Gaia DR3 and calibrates them with Gaia's own tool, GaiaXPy. No
correction of ours is applied. No account is needed.

```sh
python gaia_xp.py re0317=4613612951211823104 lb9802=4613612951211823616 lp464m57=2766234439302571904 \
    eg21=4646535078125821568 lp790m29=3553682127126319360
```

The results are in `data/`: wavelength (Å), flux and error (W m⁻² nm⁻¹).

| star | why it is here |
|---|---|
| RE J0317−853 | the target |
| LB 9802 | its companion, 7″ away; to see whether it contaminates the target |
| EG 21 | flux standard; tests Gaia's calibration: its flux ratio 3800/6800 Å is 0.95 of the tabulated one |
| LP 464-57, LP 790-29 | polarized stars observed with FORS2; their spectra are needed to calibrate or weight those data |

**Limits.** The resolution is very low, so wiggles of a few per cent are not real lines. The spectrum averages many visits at random rotation
phases, while the ground-based spectra cover one or a few rotations. The slope of this star does change with phase, but by about 0.1–0.2,
much less than the disagreements between the data sets.
