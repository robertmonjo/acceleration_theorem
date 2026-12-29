# acceleration_theorem

Symbolic and formal verification of the apparent acceleration theorem in the hyperconical universe.

## The result

A universe with a finite-time origin, simply connected spatial sections and isotropy about every comoving observer has round three-spheres as slices. A global clock affine along the comoving lines, with the slices realised as concentric spheres in `R^{1,4}`, makes them sweep the cone `|y| = νt`, with `k := ν^{-2} ≥ 1` and linear expansion. An observer on it cannot describe the events isometrically with a single flat three-space, and the reconstruction `g` that results is radially inhomogeneous.

**The reconstruction does not accelerate.** With `τ := t√g₀₀`, the proper time of the comoving line since `t = 0`, it takes the comoving synchronous form

```
g = dτ² − τ² (dχ² + S(χ)² dΩ²),        S := r'/√g₀₀,        S(χ) = χ + (1 − k)χ³/6 + O(χ⁵)
```

a coasting metric with scale factor `τ`: the comoving congruence is geodesic, shear-free and irrotational, with `θ = 3/τ` and `R_{μν}U^μU^ν = 0`. Along the past light cone `1 + z = τ₀/τ_e = e^{χ_e}`, so the redshift is exactly a ratio of proper times, and the transverse comoving (optical) distance is `D_M = D_L/(1+z) = S(χ_e)`; in the comoving arc `d`, `D_M = r'/√g₀₀ = d + (1/2 − k/6) d³ + O(d⁵)`. The base distance, the one the identification below acts on, is the arc itself, `d(z) = z − z²/2 + z⁴/4 + (k/24 − 1/4)z⁵ + O(z⁶)`, with two-jet `q_base = 0` and `j_base = 2` for every `k ≥ 1`, as in ApJ 2024 and PRD 2018. The alternative is the optical base `D_M`, with `q_base = 0` and `j_base = k − 1`; the two agree through second order and differ at third order unless `k = 3`. In either base `q_base = 0` is the parity of the base distance in `χ`, and `j_base` is the sectional curvature at the observer of the comoving space `dχ² + B(χ)²dΩ²`, with `B` the base distance written in `χ`: `2` for the arc, `k − 1` for `D_M`. The second is the curvature of `g` itself: with the identity `F`, the projected metric below is `g` in the optical base, with Ricci scalar `−6k/τ²` at the observer, and in the arc base a different coasting metric, with `−18/τ²`, the value of `g` at `k = 3`.

**The apparent acceleration comes from the radial identification**, the rule `F(d) = d + c₁d² + c₂d³ + …` by which the observer turns comoving position into distance. It defines the projected metric

```
g' = dτ² − τ² (dχ² + S_app(χ)² dΩ²),        S_app := F(d)
```

which has the same comoving congruence, still coasting with `R'_{μν}U^μU^ν = 0`, and the same redshift, `1 + z = e^{χ_e}`, while its luminosity distance gives `D_L'/(1+z) = D_app = F(d)`; with the identity `F` it returns the base distance `d`. In the optical base `S_app := S F(d)/d` and `D_app = D_M F(d)/d`. When the observables are those of `g'`, the inferred two-jet is, for every `k`,

```
q_app = −2c₁          j_app = 2 − 2c₁ + 12c₁² − 6c₂
```

For a general base the shift is `q_app − q_base = −2c₁` and `j_app = j_base − 2c₁ − 6c₁q_base + 12c₁² − 6c₂`; the optical base gives `j_app = k − 1 − 2c₁ + 12c₁² − 6c₂`.

Isotropy makes the identification `Φ(x) = h(|x|)x`, and `Φ` is `C²` at the observer if and only if `c₁ = 0`. In the projected metric the same coefficient is a curvature concentrated at the observer: the comoving space of `g'` has scalar curvature `³R' = −16c₁/χ + O(1)`, and `g'` is `C¹` at the observer exactly when `c₁ = 0`. Apparent acceleration, `q_app < 0`, is the stronger condition `c₁ > 0`, since `c₁ < 0` gives deceleration.

The sign is read off the projection factor `Δ(τ, γ')`, a function of the proper time `τ` of the comoving line and of the angle `γ'`, evaluated along the past light cone, where `τ/τ₀ = 1/(1+z)`. At the observer `c₁ = √k α dΔ/dγ'`, and the total derivative splits into a cone term and a slice term, `dΔ/dγ' = (dτ/dγ') ∂_τΔ + ∂_γ'Δ`, with `dτ/dγ' = −ντ₀`. If `∂_τΔ ≤ 0 ≤ ∂_γ'Δ` at the observer, not both zero, then `c₁ > 0`. The first case is a past-magnifying factor, which magnifies the slices that the size law makes smaller, as a chart calibrated on the present slice does; the second is a pole ahead of the observer. Neither follows from the metric: the factor `Δ = τ/τ₀` gives `c₁ < 0`. The perspective factor `Δ = (1 + ζ)/((τ/τ₀) cos γ' + ζ)` has `c₁ = α/(1 + ζ)` for every `k`, with the pole `ζ` in `Z_k = [0, 1]` for `k ≤ 2` and `Z_k = (ζ_k, 1]`, `ζ_k > 0`, for `k > 2`, so `α/2 ≤ c₁ ≤ α`.

A factor with a simple pole on the edge `γ' = γ_k` of the chart and an even remainder has the sign without further choice: if `Δ = (x₀ − x_e)/(x − x_e) E(γ')` with `x` the angle or the proper time, which vanishes on the edge, `x₀` and `x_e` its values at the observer and at the edge, and `E` even with `E(0) = 1`, then `c₁ = √k α (dx/dγ')/(x_e − x₀) > 0`. In the angle with `E = 1` this is the edge factor `(1 − γ'/γ_k)^{-1}`, with `c₁ = √k α/γ_k` and shape `ϱ = 1`; in the proper time with `E = 1/cos γ'` (finite on the chart for `k ≤ 2`) it is the perspective factor at `ζ = 0`, with `c₁ = α` and `ϱ = √k γ_k`. The evenness of `E` is what fixes the sign: `(1 − γ'²/γ_k²)^{-1}` also diverges on the chart only at the edge, but its mirror pole at `−γ_k` cancels the slope and gives `c₁ = 0`.

The identification is given on the observer's past light cone, and the cone does not fix how it is continued off it: with a lapse `A(τ)` along the constant-`τ` slices, `g_A = A² dτ² − τ²(dχ² + S_A² dΩ²)` keeps `1 + z = 1/τ_e` and, with the unique areal function `S_A = D_app ∘ z_A`, the distance `D_app`, so the jet lemma and the sign do not depend on `A`. Its comoving clocks read `H_A = (1+z)/A`, with `R_uu = 3 q_A H_A²` and `q_A = d ln A/d ln τ` (`check_lapse_continuation.py`). `A = 1` is the projected metric `g'`, homothetic, whose clocks read `H₀(1+z)`; the comoving space is flat if and only if `A = (1+z)/H_app`, and then the clocks read the inferred Hubble function `H_app`, which is the clock assumption of the theorem. With `H_app = H₀E(z)`, the flat comparator without radiation that osculates the power class at `k = 1` (`Ω_m = 0.306312`), the 38 cosmic chronometers with their covariance give `H₀ = 68.7 ± 2.6 km/s/Mpc`, `χ² = 23.8` for 37 degrees of freedom, `1.6σ` below the distance ladder (`0.8σ` to `1.3σ` in the subsets); the ages of the oldest globular clusters, `13.32 ± 0.25 Gyr`, read in the clock time with formation at `11 ≤ z_f ≤ 30`, give `H₀` between `68.2 ± 1.3` and `69.8 ± 1.3`, which contains the chronometers, with the ladder `1.9σ` above (`check_chronometers_apparent.py`). The clocks of `g'` read instead `H₀(1+z)`: the same data give `H₀ = 62.7 ± 2.3`, `4.0σ` below the ladder, a distance that comes from extrapolating the coasting shape to `z = 0`, since the chronometer data favour `H₀E(z)` only by `Δχ² = 2.1`. A spatially flat ΛCDM fit gives `H₀ = 66.3 (−4.6, +4.5)` with `Ω_m` free and `68.2 ± 2.5` with `Ω_m = 0.315` fixed (`check_chronometers.py`). Fitted to the exact values `H₀(1+z)` at the chronometer redshifts, the flat ΛCDM shape with `Ω_m = 0.3153` returns `1.084 H₀`, the ratio `68.2/62.7` of the two fits to the data; with one `τ₀` for the ladder and the chronometers, `χ² = 16.2` before any Planck number enters, and each reading of those numbers can only add to it (`check_hubble_readings.py`).

Fitting a flat Friedmann comparator to second order, the attributed densities are, for every `k`,

```
Ω_m = 4c₂ − 8c₁²
Ω_r = 6c₁² − c₁ + 1/2 − 3c₂
Ω_Λ = 2c₁² + c₁ − c₂ + 1/2
```

The radiation-free locus `Ω_r = 0` is `c₂ = 2c₁² − c₁/3 + 1/6`, and on it `Ω_m = 2(1 + q_app)/3` and `j_app = 1`. In the optical base the densities carry `k`, `Ω_m = 2 − 2k/3 + 4c₂ − 8c₁²`, `Ω_r = 6c₁² − c₁ + (k − 2)/2 − 3c₂`, `Ω_Λ = 2c₁² + c₁ − c₂ + k/6`, with the locus `c₂ = 2c₁² − c₁/3 + (k − 2)/6`, and on it the same two relations hold.

Within the power class `c₂ = c₁²/2 + √k c₁/(2γ_k) + k w₃`, with `γ_k = arccos(1 − k/2)` and `1 ≤ k < 4`, the least attributed radiation is reached at `c₁* = 1/9 + √k/(6γ_k)`, which at `k = 1` gives `q_app = −2/9 − 1/π = −0.540532…`, and it vanishes exactly when `k w₃ = 1/6 − ϖ²/216`, `ϖ = 2 + 3√k/γ_k`. That coefficient is positive on `1 ≤ k < 4` and largest at `k = 1`, so the double root needs an artanh envelope `u⋆ artanh(u/u⋆)`, `w₃ = 1/(3u⋆²)`; at `k = 1`, `w₃ = 0.057101` and `u⋆ = 6π√2/√(32π² − 36π − 81) = 2.4161133…`. The identity envelope, `w₃ = 0`, is excluded there by reality. In the optical base the condition is `k w₃ = (k − 2)/6 − ϖ²/216`, which at `k = 1` is `w₃ = −0.276232`, an arctan envelope `u₀ arctan(u/u₀)` with `u₀ = 6π√2/√(40π² + 36π + 81) = 1.0985053…`. Two scripts, `check_sigma_t_envelope.py` and `check_prd2018_constants.py`, reproduce constants published in ApJ 2024 and PRD 2018, which also took the arc `d` as the base distance.

## Running the checks

Tested with Python 3.12.3 and the exact versions pinned in `requirements.txt`.

```
pip install -r requirements.txt
python scripts/run_all.py            # every check
python scripts/run_all.py C D        # only the blocks named
```

`run_all.py` runs every check it lists, block by block, and exits with code 0 if all of them pass. Each of those scripts states its claims as `assert` statements and fails if a result moves.

## Layout

```
scripts/       the symbolic and numerical checks, and run_all.py
lean/          the Lean 4 formalisation; see lean/README.md
figures/       the cusp surface of the counterexample, static and animated
data/          the cosmic-chronometer measurements and their covariance
```

`scripts/constants.py` holds the unit conversions, computed from their definitions, every value taken from the literature with its unit and source, and the closed forms of the theorem at `k = 1` and `ϱ = 1`. The scripts take their inputs from it. `scripts/check_ladder_cosmography.py` reads the Pantheon+ and SH0ES data releases, which are not redistributed here, and is therefore not part of `run_all.py`.

`data/cc_chronometers.csv` lists the 38 chronometer measurements used by `check_chronometers.py`, with the journal and DOI of each, in the order of `data/cc_covariance.csv`. The covariance adds to the published errors the initial-mass-function, stellar-library and population-synthesis terms common to the Moresco 2012, 2015 and 2016 points (Moresco et al. 2020) and the published correlations between the three points of Loubser et al. 2025b, applied to their total errors.

The figures are produced by `scripts/fig_cusp_visualisation.py`, which is not a check and therefore does not appear in `run_all.py`. The manuscript is not part of this repository; the scripts refer to its equations by label.

## Formal verification

Beyond the symbolic checks, the algebraic core of the theorem is **proved in Lean 4**: ten modules with 139 public theorems, plus 7 private auxiliary lemmas used inside `HyperconeChart.lean`. `lean/Audit.lean` holds one `#print axioms` line for each of the 139 public theorems, and every one of them depends only on the three axioms Lean itself admits; there is no `sorry` in the source. They cover the jet lemma for an arbitrary base two-jet and its instances for the arc base and the optical alternative, the sign of `c₁` from the total derivative of the projection factor along the cone, the `C²` dichotomy, the packing argument behind closedness, the attributed densities with uniqueness (for any base jerk, and in the forms above for `j_base = 2` and `j_base = k − 1`), the radiation-free locus, the tangency to it, and the whole chain from the metric to the Weyl component.

Some inputs are definitions or hypotheses there, not derivations. The base two-jet `(q_base, j_base) = (0, 2)` enters as a hypothesis: Lean checks that the series `z − z²/2 + 0·z³` has that two-jet, and `z − z²/2 + (1/2 − k/6)z³` the optical one `(0, k − 1)`, not that the metric produces the series. The split of `dΔ/dγ'` into the cone term in `τ` and the slice term, the synchronous form, the projected metric `g'` and its curvature defect are checked by the Python scripts and are not formalised. `c1Crit` is a **definition**, `1/9 + √k/(6γ_k)`; what is proved about it is that it is the vertex of the attributed radiation along the power class, that the least attributed radiation vanishes exactly at `k w₃ = 1/6 − ϖ²/216` in the arc base and at `k w₃ = (k − 2)/6 − ϖ²/216` in the optical one, that the first `w₃` is positive for `0 < k ≤ 4`, strictly largest at `k = 1` on `1 ≤ k ≤ 4`, and the second negative for `1 ≤ k ≤ 2`, that `c1Crit` is positive for every `k > 0`, and that `−2 c1Crit(1) = −2/9 − 1/π`. That the physical jet lies on the power class and at its double root is a hypothesis of the manuscript, and is not formalised.

```
cd lean
lake exe cache get      # first time only
lake build
lake env lean Audit.lean
```

`Audit.lean` prints, for each result, which axioms it depends on. The only acceptable ones are `propext`, `Classical.choice` and `Quot.sound`; if `sorryAx` appears, that result is not proved. [`lean/README.md`](lean/README.md) has the detail, and also says **what is not proved and why**: manifolds and conformal invariance are needed, and Mathlib does not have them yet.

## The checks

One row per script, generated from `scripts/run_all.py`, which is what runs them. Each script carries its own `assert` and fails if a result moves.

### A. Setting, cone and hypotheses

| script | what it checks |
|---|---|
| `check_quadric_selection.py` | the cone selected by the two hypotheses |
| `check_affine_clock.py` | ambient time as an affine parameter of the comoving lines |
| `check_minimality_and_k.py` | independence and minimality of the hypotheses |
| `check_curvature_range.py` | range of k: the edge is a sphere of areal radius sqrt(1 - k/4) at infinite redshift, on the equator at k = 2, with Ricci scalar -8k/((4 - k) t^2), so that k = 4 is excluded; for k > 4 the antipode is reached at a finite redshift |

### B. The observer's reconstruction

| script | what it checks |
|---|---|
| `check_ricci_base.py` | R(t,0) = -6k H_0^2 and R_UU = 0 identically |
| `check_projection_parity.py` | no projection of a fixed sphere has a quadratic term: c_1 is an effect of the light cone, not of the curvature of a slice |
| `check_raychaudhuri_terms.py` | the five terms of Raychaudhuri: the congruence is geodesic, shear-free and irrotational, so the equation reduces to thetadot = -theta^2/3 |
| `check_ricci_match.py` | the Ricci comparison that selects k = 1 |
| `check_weyl_component.py` | the Weyl component, exactly, at k = 1 |
| `check_weyl_series_k.py` | the Weyl component by series, general k |
| `check_weyl_invariant.py` | the Weyl invariant, truncating before contracting |
| `check_weyl_lean_conventions.py` | Weyl, Ricci and the scalar in the exact conventions of the Lean development |

### C. Redshift and the base two-jet

| script | what it checks |
|---|---|
| `check_redshift.py` | 1+z = t_0/(t_e sqrt(g00(r'_e))) from the homothety |
| `check_u_normalisation.py` | u = nu gamma', and not sqrt(k) gamma' |
| `check_base_jet_steps.py` | the steps of Appendix A: the arc has j = 2, the optical base D_M has j_base = k - 1 |
| `check_ubase_all_k.py` | the comoving arc d(z) = z - z^2/2 + 0 z^3, for every k |
| `check_zhat_cosmography.py` | the emitter-observer exchange symmetry |
| `check_jbase.py` | the comoving cosmography: the arc has q = 0 and j = 2 |
| `check_dbase_orders.py` | how far the k independence of the arc d(z) reaches |
| `check_approximate_homogeneity.py` | q_app = q_base - 2c_1, and the margin in s |
| `check_smooth_hypothesis.py` | what each hypothesis carries: linear expansion gives q_base = 0, the round slice gives the jerk |
| `check_qbase_of_k.py` | q_base = 0 for every k: j = 2 for the arc, j_base = k - 1 for the optical base |

### D. The jet of the identification, and regularity

| script | what it checks |
|---|---|
| `projection_jet.py` | the jet of the identification |
| `check_proofs_bc.py` | the jet lemma and the attributed densities |
| `check_projection_regularity.py` | the C^2 dichotomy, and the inferred jet of two maps against the jet lemma |
| `check_odd_family.py` | the classical azimuthal maps are odd, hence c_1 = 0 |
| `check_why_not_c2.py` | parity is broken by the light cone, not by the projection |
| `check_split_table.py` | the cumulants split into a slice term and a cone term; every entry of the split table, and the three classes as three divisions of the same total |
| `check_k_is_not_a_unit.py` | k is K/H^2 of the ambient slices, invariant under units; FLRW's k=+1 is a sign, the paper's k=1 is Omega_K=-1, the null cone |
| `check_local_density_selects_k.py` | at the observer the reconstruction is a w=-1/3 fluid with 8 pi G rho = 3k H^2: k is the local density parameter, and critical density is k=1 |
| `check_theorem_any_k.py` | the reconstruction is Lorentzian on its chart for every k in [1, 4), q_base = 0 and j_base = k - 1 for every k, and the radiation-free relations do not depend on k |
| `check_cone_cumulants.py` | with the factor read in the proper time tau/tau0 = 1/(1+z), the perspective factor has c_1 = alpha/(1+zeta) and varrho = gamma_k/(1+zeta) at k = 1, the conformal chart times (tau0/tau)^s has varrho = gamma_k/(6s); the positive factor that is not expansive lies below one on 0.5275 < gamma' < 1.0357; the arctan envelope keeps F(d) > d for alpha > 0.038517 |
| `check_projected_metric.py` | the reconstruction in comoving synchronous form, chi = log(1+z), D_M = S(chi); the projected metric: geodesic shear-free congruence, same redshift, D_L/(1+z) = D_app, and the curvature defect -16 c_1/chi at the observer |
| `check_arc_base.py` | the arc base: j_base = 2 is the sectional curvature of the reference space for every k; densities, locus and jerk independent of k; the double root at k = 1 is the artanh u_star = 2.416113; the reference Ricci scalar is -6k/tau^2 with D_M and -18/tau^2 with the arc |
| `check_edge_factor.py` | edge factors: 1/Delta a polynomial vanishing only at the edge gives Delta = (1 - gamma'/gamma_k)^(-n), c_1 = sqrt(k) n alpha/gamma_k > 0 and varrho = 1; a pole behind the observer gives c_1 < 0 |
| `check_simple_pole_edge.py` | a simple pole on the edge in the angle or in the proper time: c_1 = sqrt(k) alpha/gamma_k and alpha (the perspective factor at zeta = 0); a pole simple in gamma'^2 gives c_1 = 0 |
| `check_chronometers.py` | the comoving clocks: 38 chronometers with their covariance give H0 = 62.7 +- 2.3, 4.0 sigma below the distance ladder; subsets, source weights, and the ages of the oldest globular clusters |
| `check_hubble_readings.py` | a flat LCDM fit to clocks that follow H0(1+z) returns 1.084 H0 at the chronometer redshifts; joint chi2 of ladder, chronometers and Planck under three readings of the Planck numbers, floor 16.2 without Planck |
| `check_homothetic_clocks.py` | with a homothety whose orbits are the comoving lines, 1+z = s_0/s_e and the chronometers read H = (1+z)/s_0 for any lapse A(chi) and areal radius; a lapse depending on tau departs by 20 per cent |
| `check_plasma_clock_direction.py` | slower plasma clocks raise theta* and lower the LCDM age: clocks of g in the plasma inflate theta* by 1.9 or more; age_LCDM = tau0 needs plasma clocks 2.2 per cent faster than the projected ones |
| `check_clock_viewpoints.py` | chronometers read with the clocks of g or with H_app: at H0 = 73.04 fixed chi2 = 45.2 and 26.6; consistency Q and full chi2 of ladder, chronometers, Planck and globular clusters for two ladder, two clock and three Planck readings |
| `check_integrated_time.py` | a lapse A(tau) = (1+z)/(tau0 H_app) keeps 1+z = tau0/tau, makes the chronometers read H_app and the radial coordinate give D_app (so no spatial projection is left); d ln A/d ln tau = q_app(z); keeping both applies the apparent history twice (distances +9 to +11 per cent) |
| `check_ladder_readings.py` | the ladder against the Planck age read as tau0, 2.1 sigma, and against the apparent-shape readings of the chronometers and the Planck age, mean 67.93 +- 0.11, 4.9 sigma |
| `check_split_lapse.py` | Appendix app:densities: a lapse joined to (1+z)/H_app by an exact C-infinity cutoff equals it bit for bit from z_b = 0.05 < 0.07 on, is 1 near the observer (R_uu = 0 with its derivatives), has a transient q_A = -1.24 in the junction, keeps the jet of g', gives the integrated-time acoustic horizon, and leaves the chronometer fit that of the apparent reading for z_b <= 0.07 |
| `check_clock_escape_routes.py` | the cost of each way out of the chronometer test: a conical point of solid angle 0.74 x 4 pi, a formation drift of 0.7 Gyr by z = 1, a stellar-clock drift of 3.8e-11 per yr, or a lapse along the constant-tau slices, which the past cone cannot tell from the comoving extension |
| `check_lapse_continuation.py` | Proposition prop:extension, symbolic: for g_A = A^2 dtau^2 - tau^2 (dchi^2 + S^2 dOmega^2) the comoving congruence is geodesic, R_uu = 3 q_A H_A^2 with H_A = (1+z)/A, and d ln A/d ln tau = q_A for any A and S; numerical radial null geodesics for two lapses give 1+z = 1/tau_e and dchi/dtau = A/tau; the flat member needs dD_app/dz > 0 (A = 0 where it vanishes) |
| `check_chronometers_apparent.py` | the chronometers under Assumption ass:comoving-clocks read H_app (osculating comparator, Omega_m = 0.306312): H0 = 68.74 +- 2.56, chi2 23.77, 1.55 sigma below the ladder; subsets 0.8-1.3 sigma; without correlations 1.3-1.6 sigma, without systematics 2.3-2.5 sigma; the globular clusters give 68.2-69.8; 37 dof, eight Simon 2005 points, Loubser 2025b correlations 0.78-0.93, Delta chi2 = 0.2 to Omega_m = 0.315 |
| `check_local_hubble_slope.py` | Section sec:localH0: a first-order coefficient lambda of the identification gives H0 = 1/(lambda tau0), q_app = q_base - 2 c1/lambda and A(1) = lambda; Omega_r^attr = (j_app - 1)/2, so the contact fixes j_app = 1; H0 t_A0 = 1 with q_app and j_app kept (b = 0.224321) moves D_M(1090) by +7.1 per cent at fixed tau0 |
| `check_arc_inverse.py` | the exact inverse problem in the arc base: alpha_2 = -0.0951, and a positive exponent over the whole chart for the artanh envelope and for 0 <= w_5 <= 0.8399; the only solution bounded at the observer is the exact match, the others growing like C gamma_k/gamma'^2 |
| `check_optical_base.py` | alternative: with the optical distance as base, q_base = 0 and j_base = k-1; c_1, the sign and the contact point c_1^* are unchanged, only the envelope coefficient the double root needs moves |
| `check_optical_exchange_symmetry.py` | alternative: the emitter-observer exchange symmetry is exact in the optical base, for every k |
| `check_optical_matching_and_envelope.py` | alternative: jet, densities, matching quadratic and critical envelope in the optical base, and the common-envelope bound in both bases |
| `check_optical_truncation_and_inverse.py` | the truncated fit against the cosmographic hierarchy in both bases (c_1, q, j), its dependence on the range of the fit, and the exact inverse problem in the optical base |
| `check_oblique_cone.py` | round slices do not give the cone by themselves: a tilted cone has round slices and straight causal comoving lines for k > 1; the radial comoving observers exclude it, and at k = 1 causality does |
| `check_redshift_from_homothety.py` | t d_t is a homothetic vector of the observer metric, so g(xi,p) is conserved along null geodesics and the redshift law follows |
| `check_expansive_is_independent.py` | the slice term is a consequence of regularity on the slices, while expansiveness is independent: a regular, positive factor giving an inferred acceleration can still contract inside the chart |
| `check_growth_local_vs_global.py` | of a growth condition, the value at the observer follows from the size law, while growth on the whole chart is independent and matters only for the sign at every finite distance |
| `check_past_is_smaller_from_metric.py` | the earlier slice is smaller: at a fixed comoving label the proper radial distance on the slice of ambient time t is t/t_0 of its value today, with no k and no curvature in it; the proper-time form tau/tau_0 is in check_projected_metric.py |
| `check_minimal_condition_and_alpha.py` | acceleration needs only d_gamma' Delta > 0 at the observer; the critical exponent is 1/6 + pi/27 exactly; and varrho = gamma_k/gamma_0 places the pole relative to the chart edge |
| `check_time_normalisation_law.py` | once the angular profile is fixed, q_app = 2m with m the time elasticity of the normalisation; the power law is the scale-free choice and is not the angular power class |
| `check_conformal_orders_and_envelope.py` | conformality graded by order: vacuous, then c_1 = 0, then the cubic at K/12; growth is independent of the first; and the two published envelopes are the inverse of the conformal chart |
| `check_general_conformal_factor.py` | for the conformal chart the variables separate: its angular profile is fixed and all the freedom is one function of time; the perspective family is not inside that class and parts from it at the cubic coefficient |
| `check_conformal_chart_any_curvature.py` | the conformal chart of a slice of constant curvature K has jet r + (K/12) r^3, so it expands exactly when K > 0; the exponent alpha moves the cubic coefficient and can never create the quadratic one |
| `check_stereographic_is_conformal.py` | conformality has one rotationally symmetric solution, rho = 2R tan(r/2R): the stereographic chart is the only one that preserves the angles an observer measures |
| `check_curvature_does_not_fix_growth.py` | positive curvature is a cubic effect and does not orient a projection: orthographic and equal-area contract; the pole is what makes the perspective maps expand |
| `check_c2_classification.py` | which functions are C^2 and which are not |
| `check_zeta_domain.py` | the extent of the slice confines the perspective pole to zeta in (-1,1], so c_1 >= alpha/2; regularity on the cone narrows it to Z_k, in check_cone_cumulants.py |
| `check_sign_derived.py` | the perspective factor gives c_1 = alpha/(1+zeta) for every k, positive whenever zeta > -1 |
| `check_finite_baseline_sign.py` | the secant q_sec(D) < 0 at every finite D, including at c_1 = 0 |
| `check_mock_observations.py` | simulated SNe Ia and CMB: q < 0 in every window, with c_1 = 0 exactly |
| `check_published_maps_inventory.py` | the 6 published projections fall in the single family and all give c_1 > 0 |
| `check_two_mechanisms_differ.py` | the perspective c_1 carries no sqrt(k) and the pole c_1 does: they agree only at k = 1 |
| `check_tprime_null_condition.py` | t'(0) = -nu t_0 comes from d log t = -dr', not from dt = -dr' |
| `check_dbase_series_z5.py` | the arc d(z) to z^5: the cubic vanishes and k enters only at fifth order |
| `check_adm_lapse.py` | the ADM lapse is N = sqrt(g00 + r'^2), not sqrt(g00): the cross term brings a shift |
| `check_dL_jet_coefficients.py` | d_L = z + (1/2+c_1)z^2 + (c_2-k/6)z^3: the jets, decoupled by order |
| `check_closedness_weakening.py` | homogeneity in the closedness lemma weakens to inf vol(B(x,r)) > 0 |
| `check_general_no_cone.py` | without the cone: the shift q_app - q_base = -2c_1 survives, the numbers do not |
| `check_smooth_finite_time_insufficient.py` | smooth + finite time + affine clock does NOT give closedness: the cusp |
| `check_artanh_domain.py` | the domain of the artanh envelope: d_* = 0.9014 (alpha=1/2), 0.7306 (alpha=1) |
| `check_envelope_expansive.py` | which published envelopes satisfy F(u) >= u: arctan does NOT |
| `check_qsec_published_maps.py` | q_sec < 0 for ALL published projections: the composite, not the envelope |
| `check_weyl_cartan_independent.py` | Weyl by the Cartan route, with no Christoffels: confirms Appendices app:weyl and app:ricci |
| `check_cusp_is_dynamical.py` | the cusp as a dynamical manifold: V -> 0 yes, homogeneous no, compact no |
| `check_plain_vs_cumulant_ratio.py` | varrho = gamma_k(2D_2/D_1 - D_1): the plain ratio minus the parabola |
| `check_varrho_from_dL_interval.py` | varrho from (J_2,J_3) depends on j and w_3 only through j + 6k w_3 |

### E. The attributed densities

| script | what it checks |
|---|---|
| `check_family_free.py` | Omega_m and Omega_r as functions of (c_1, c_2), with no class assumed |

### F. The class and the tangency

| script | what it checks |
|---|---|
| `check_general_theorem.py` | scale, slope and shift: the parabola of coefficient 1/2 |
| `check_second_order_hypothesis.py` | the two-jet hypothesis, L_2 affine in L_1 |
| `check_envelope_not_group.py` | the group is the inner factor, not the whole ratio |
| `check_general_reduction.py` | the tangency proposition with a generic f |
| `check_tangency_meaning.py` | the double root as a tangency |
| `check_hubble_omega.py` | the Hubble tension read in Omega_m and Omega_Lambda |
| `check_table_varrho.py` | every entry of Table tab:varrho and the comparison that follows it |
| `check_local_global_pairing.py` | local against local and global against global |
| `check_omega_q_identity.py` | Omega_m = 2(1+q_0)/3 is an identity of the comparator |
| `check_projection_independence.py` | what depends on the projection and what does not |
| `check_varrho_bound.py` | the bound on varrho from non-negativity of the densities |
| `check_envelope_constant.py` | the constant the envelope contributes is k w_3 |
| `check_envelope_conditions.py` | the conditions on W: w_2 is degenerate with varrho; the critical envelope is an arctan |
| `check_sigma_t_envelope.py` | the sigma_t published in CQG 2023 (Appendix A of Ref. MonjoCS2023) is the radiation-free envelope of the arc base, in closed form |
| `check_prd2018_constants.py` | w_3 = -1/12 reproduces omega_r, omega_m and omega_Lambda of PRD 2018 (arc base), for every k |
| `check_c1_chain_rule.py` | alpha goes to the factor or to the exponent, never to both |
| `check_props_42_43_steps.py` | every step of Propositions 4.2 and 4.3 |
| `check_jet_lemma_steps.py` | every step of the jet lemma, including the jet-to-coefficient dictionary |
| `check_pole_angle_family.py` | varrho = gamma_k/gamma_0: every projection of the programme in one family |
| `check_constant_impact.py` | which figures depend on that constant: none of the published ones |
| `check_general_family.py` | exp(alpha g) is not the most general form without the group law |
| `check_group_cauchy.py` | with the group law, Cauchy gives exp(alpha g) |

### G. Tools

| script | what it checks |
|---|---|
| `verify_lemmas.py` | cross-check of the lemmas |

## References

- R. Monjo, *Study of the observational compatibility of an inhomogeneous cosmology with linear expansion according to SNe Ia*, Phys. Rev. D **96**, 103505 (2017).
- R. Monjo, *Geometric interpretation of the dark energy from projected hyperconical universes*, Phys. Rev. D **98**, 043508 (2018).
- R. Monjo, *Study of the Lagrangian formalism with an inhomogeneous universe*, Class. Quantum Grav. **37**, 205015 (2020).
- R. Monjo, *Spacetime closedness theorem for homogeneous Lorentzian foliations*, J. Geom. Phys. (2026), preprint doi:10.2139/ssrn.6883056.
