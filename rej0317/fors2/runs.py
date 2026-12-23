"""Run definitions for pmosred.py / combine.py.

RUNS is filled at run time by reduce.py from one eso_fetch.py download plus the per-setup overrides in setups.json. Keys used:
  target, prog, grism, chip, instrument, rawdir (uncompressed raw + static calibration frames), outsub,
  sci / cal / calflat / bias: DATE-OBS windows (None = all frames of that type in rawdir; the calselector already
  picked the calibrations), period [s] and t0_bjd (phase bins), clip (kappa clip of the average; None for variable
  stars), wrange, calib_params, sci_params (extra fors_pmos_science parameters), sci_types (DPR TYPE of the
  science frames, default ['OBJECT']; ['STD'] for a programme's standard star), target_slits, flat_reta,
  static_override.
"""
RUNS = {}
