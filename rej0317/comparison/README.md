# The comparisons

These scripts use only the `data/` folders of this repository. Run them in this directory.

| script | what it does | result |
|---|---|---|
| `fors2_result.py` | the FORS2 result: V/I, and flux divided by Gaia's for each slit correction | `../figures/fors2_result.png` |
| `slopes.py` | divides every spectrum by the same black body and measures its slope over 4300–6700 Å (CTIO: 4300–5980 Å); prints the ratio to Gaia in absolute flux for CTIO and the published AAT 1994 | `../figures/flux_slopes.png`, `.tsv` |
| `epochs.py` | V/I of the four epochs, smoothed to 25 Å, and ratios to Mount Stromlo per band. Low-field phase = the largest mean V/I over 4300–5700 Å in each set | `../figures/polarization_epochs.png` |
| `vi_scale.py` | the factor *k* = FORS2 ÷ AAT. AAT values are interpolated to the phases of the two exposures of each FORS2 pair; errors come from the scatter between pairs | `data/k_*.json` |
| `aat_plate.py` | the figure of the wave-plate test | `../figures/aat_plate.png` |

```sh
F=../fors2/data
python vi_scale.py ../aat/data/1996/vi_phase $F/rej0317_pairs $F/rej0317_frames.txt --offset -0.10 -o data/k_aat1996_raw.json
python vi_scale.py ../published/data/aat1996_published_phase $F/rej0317_pairs $F/rej0317_frames.txt --offset 0.244 -o data/k_aat1996_published.json
python fors2_result.py; python slopes.py; python epochs.py; python aat_plate.py
```

**The phase shift.** `--offset` is Gaia phase minus the phase of the AAT set. It is chosen to give the smallest remaining difference: for our AAT
reduction 0.42 % in V/I at −0.10, against 0.51 % at −0.12 and 0.68 % at −0.08. *k* itself stays between 1.37 and 1.39 from −0.06 to
−0.14.
