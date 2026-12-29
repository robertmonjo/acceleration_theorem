# acceleration_theorem 1.0.3

Reproducibility package for the paper *Theorem: finite affine cosmic time produces an apparent acceleration for isotropic comoving observers* (R. Monjo).

## Contents

- `scripts/`: one Python script per result of the paper. Each script cites the paper by the LaTeX label of the statement it checks and states its claims as `assert` statements. `scripts/run_all.py` runs all of them, block by block, and exits with status zero only if every check passes.
- `scripts/constants.py`: unit conversions computed from their definitions, physical constants, and every value taken from the literature, each with its unit and source (Riess et al. 2022 and 2016, Planck 2018, Valcin et al. 2021, Brout et al. 2022, DESI DR2, Luongo and Muccino 2024, Fixsen 2009, and the hyperconical papers of 2018 and 2023). It also holds the closed forms of the theorem at `k = 1` and `ϱ = 1`. The scripts take their inputs from this module.
- `data/`: the cosmic-chronometer measurements, with the journal and DOI of each, and their covariance.
- `lean/`: the Lean 4 formalisation of the algebraic and analytic steps. `lake build` checks every result, and `lean/Audit.lean` lists the axioms each one uses; none uses `sorry`.
- `figures/`: the cusp surface of the counterexample, produced by `scripts/fig_cusp_visualisation.py`.

## Changes since 1.0.2

- `scripts/check_curvature_range.py` is new. It checks the range `1 ≤ k < 4` of the curvature parameter: the edge of the reconstruction is a sphere of areal radius `sqrt(1 - k/4)` at infinite redshift, on the equator at `k = 2`; its Ricci scalar is `-8k/((4 - k) t²)`, which diverges as `k → 4`; for `k > 4` there is no edge and the antipode has a finite redshift.
- `scripts/check_theorem_any_k.py` checks the signature on the whole chart, up to the edge `γ_k = arccos(1 - k/2)`, for `1 ≤ k < 4`.
- `scripts/check_weyl_invariant.py` takes its numerical controls at `k = 1`, `3` and `3/2`, inside that range.
- `README.md` states the same range.

## Running

```
pip install -r requirements.txt
python scripts/run_all.py
cd lean && lake exe cache get && lake build && lake env lean Audit.lean
```

`scripts/check_ladder_cosmography.py` reads the Pantheon+ and SH0ES data releases, which are not redistributed here. It takes their directories as arguments and is not part of `run_all.py`.

## Verification of this release

`scripts/run_all.py` passes its 110 scripts with Python 3.12.3 and the versions pinned in `requirements.txt`. `lake build` completes with the toolchain in `lean/lean-toolchain`, and `lean/Audit.lean` reports 139 results that depend only on `propext`, `Classical.choice` and `Quot.sound`.
