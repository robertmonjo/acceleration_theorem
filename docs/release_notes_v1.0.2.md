# acceleration_theorem 1.0.2

Reproducibility package for the paper *Theorem: finite affine cosmic time produces an apparent acceleration for isotropic comoving observers* (R. Monjo).

## Contents

- `scripts/`: one Python script per result of the paper. Each script cites the paper by the LaTeX label of the statement it checks and states its claims as `assert` statements. `scripts/run_all.py` runs all of them, block by block, and exits with status zero only if every check passes.
- `scripts/constants.py`: unit conversions computed from their definitions, physical constants, and every value taken from the literature, each with its unit and source (Riess et al. 2022 and 2016, Planck 2018, Valcin et al. 2021, Brout et al. 2022, DESI DR2, Luongo and Muccino 2024, Fixsen 2009, and the hyperconical papers of 2018 and 2023). It also holds the closed forms of the theorem at `k = 1` and `ϱ = 1`. The scripts take their inputs from this module.
- `data/`: the cosmic-chronometer measurements, with the journal and DOI of each, and their covariance.
- `lean/`: the Lean 4 formalisation of the algebraic and analytic steps. `lake build` checks every result, and `lean/Audit.lean` lists the axioms each one uses; none uses `sorry`.
- `figures/`: the cusp surface of the counterexample, produced by `scripts/fig_cusp_visualisation.py`.

## Changes since 1.0.1

- `scripts/check_ladder_readings.py` and `scripts/check_clock_viewpoints.py` use published inputs only: the apparent readings are those of the cosmic chronometers and the Planck age, and the clock comparison runs over three Planck readings.
- `scripts/check_chronometers.py` and `scripts/check_chronometers_apparent.py` take the age of the oldest globular clusters with its total error of 0.25 Gyr.
- `scripts/check_split_lapse.py` checks the junction below z = 0.07, where the chronometer fit with the split lapse is that of the apparent reading.
- `scripts/check_optical_truncation_and_inverse.py` compares the first three cosmographic coefficients (c_1, q_0, j_0) with the measured ones and checks how the fitted jerk depends on the range of the fit, up to the largest redshift of the data (`Z_MAX_LM2024 = 2.33` in `scripts/constants.py`).

## Running

```
pip install -r requirements.txt
python scripts/run_all.py
cd lean && lake exe cache get && lake build && lake env lean Audit.lean
```

`scripts/check_ladder_cosmography.py` reads the Pantheon+ and SH0ES data releases, which are not redistributed here. It takes their directories as arguments and is not part of `run_all.py`.

## Verification of this release

`scripts/run_all.py` passes its 109 scripts with Python 3.12.3 and the versions pinned in `requirements.txt`. `lake build` completes with the toolchain in `lean/lean-toolchain`, and `lean/Audit.lean` reports 139 results that depend only on `propext`, `Classical.choice` and `Quot.sound`.
