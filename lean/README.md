# Lean 4 formalisation of the apparent acceleration theorem

## Checking it

```
lake exe cache get      # first time only
lake build
lake env lean Audit.lean
```

`Audit.lean` prints, for each result, which axioms it depends on. **The only acceptable ones are `propext`, `Classical.choice` and `Quot.sound`.** If `sorryAx` appears, that result is not proved.

**State: 10 modules and 139 public theorems, plus 7 private auxiliary lemmas in `HyperconeChart.lean`. `Audit.lean` has one `#print axioms` line per public theorem (139 lines); all 139 depend on the three axioms alone, no `sorryAx` appears, and there is no `sorry` in the source.** Built with the toolchain of `lean-toolchain` (Lean v4.29.0-rc8) and the Mathlib commit pinned in `lakefile.lean`.

## Modules

| file | manuscript | what is proved |
|---|---|---|
| `JetLemma.lean` | `lem:jet` | the cosmographic dictionary and its inverses, composition with an **exact** remainder, the two jet identities for an arbitrary base two-jet, their instance for the arc base `d` of the manuscript (`q_base = 0`, `j_base = 2`, the two-jet of `z − z²/2 + 0·z³`) and for the optical alternative `D_M` (`j_base = k − 1`, the two-jet of `z − z²/2 + (1/2 − k/6)z³`), the inversion `(q₀,j₀) → (c₁,c₂)` |
| `ProjectionFactor.lean` | `def:projfactor`, `prop:sign`, `prop:finite` | `u(γ)=γ+αΔ'(0)γ²+o(γ²)` as an `IsLittleO`, the sign of `c₁` from the total derivative of the factor along the cone, `q_sec`, the expansive envelope |
| `Regularity.lean` | `prop:regularity` | the `C²` ⟺ `c₁=0` dichotomy, **in full**, with the bracket and both directions |
| `Closedness.lean` | `prop:closedness` | **the packing argument, proved** |
| `Densities.lean` | `prop:densities`, `cor:bridge` | the attributed densities for any base jerk: existence **and uniqueness**, and with the arc base, `j_base = 2`, the forms `Ω_m = 4c₂ − 8c₁²`, `Ω_r = 6c₁² − c₁ + 1/2 − 3c₂`, `Ω_Λ = 2c₁² + c₁ − c₂ + 1/2`, independent of `k`; with the optical alternative, `j_base = k − 1`, the forms `Ω_m = 2 − 2k/3 + 4c₂ − 8c₁²`, `Ω_r = 6c₁² − c₁ + (k−2)/2 − 3c₂`, `Ω_Λ = 2c₁² + c₁ − c₂ + k/6`; the locus, `Ω_m = ⅔(1+q_app)`, `j_app = 1` |
| `Reduction.lean` | `prop:tangency`, `cor:double-root-acceleration` | the **second derivative test** (which Mathlib lacks), the tangency; `c1Crit` is a **definition**, proved to be the vertex of the attributed radiation along the power class, with the double root at `k w₃ = 1/6 − ϖ²/216` in the arc base, **positive for `0 < k ≤ 4`** (through `γ_k > 3√k/4`) and **strictly largest at `k = 1` on `1 ≤ k ≤ 4`** (`w3CritArc_lt_one`, through `4πx ≤ sin x (8πx − 18x + 3π)` on `[π/6, π/2]`), and at `k w₃ = (k−2)/6 − ϖ²/216` in the optical one, negative for `1 ≤ k ≤ 2`; `c₁^crit > 0` and `q^crit < 0` for every `k > 0`, and `q^crit = −2/9 − 1/π` at `k = 1` |
| `MainTheorem.lean` | `prop:shift`, `thm:generalform` | the shift `q_app ≤ q_base`, and with the base two-jet of the cone `q_app = −2c₁`, the inferred jerk and the densities in the arc base, the bridge in either base, and the tolerance to irregularity, with the geometry as fields of a structure |
| `Curvature.lean` | Appendices A.2 and B.2 | **Christoffel, Riemann, Ricci, Weyl**, which Mathlib lacks, and the convention theorems |
| `HyperconeChart.lean` | `eq:metric` | the metric without square roots, the inverse **proved**, the derivatives **proved**, the Christoffels **proved**, and their derivatives in **all four** directions |
| `HyperconeCurvature.lean` | Appendices A.2 and B.2 | Riemann, Ricci (all 16 components), the scalar, and **`C_tγtγ = sin²γ/(3cos γ(2−cos γ))`**, computed from the metric with no step assumed |

## Decisions worth knowing

**Nothing is truncated.** Where the manuscript writes `+O(z⁴)`, the Lean writes the identity with the remainder explicit; where it writes `+O(γ'³)`, it writes an `IsLittleO` that uses only the order-1 jet of `Δ`, which is what the footnote to `prop:sign` asks for.

**The angular chart.** `eq:metric` carries `√(1−r'²)` in every entry, and differentiating that in Lean is impractical. With `r' = sin γ`, which is the manuscript's `r' = ν sin γ'` at `ν = 1`, the metric becomes `(2cos γ − 1)dt² − 2t sin γ dt dγ − t²dγ² − t²sin²γ dΩ²`, with no roots left. The target is `C_tγtγ = sin²γ / (3 cos γ (2 − cos γ))`. The curvature is computed in the ambient time `t` of `eq:metric`; the change to the proper time `τ = t√g₀₀` of the comoving lines, which gives the synchronous form of `prop:synchronous`, is not part of the Lean development.

**The projection factor.** In the manuscript `Δ(τ, γ')` is a function of the proper time `τ` of the comoving line and of the angle, evaluated on the past light cone, where `τ/τ₀ = 1/(1+z)`. In `ProjectionFactor.lean`, `Δ` is that restriction, a function of `γ'` alone, and the sign of `c₁` is proved from the sign of its total derivative at the observer. The chain rule of `eq:sign`, which splits that derivative into the cone term `(dτ/dγ')∂_τΔ` and the slice term `∂_γ'Δ`, and the value `dτ/dγ' = −ντ₀` at the observer, are checked symbolically by the Python scripts and are not formalised.

**Three things Mathlib did not have, and had to be built:**

- the whole of `Curvature.lean`: Mathlib has no curvature, only Riemannian metrics and path lengths.
- `second_deriv_nonneg_of_isLocalMin`: there is `IsLocalMin.deriv_eq_zero` but **no second derivative test**.
- `compactSpace_of_ballFloor`: the packing argument in full.

**What is a hypothesis, and why.** In `Closedness.lean`, `ProperSpace X` is what Hopf-Rinow gives for a complete Riemannian manifold, and Mathlib has no Riemannian Hopf-Rinow; `IsFiniteMeasure μ` is the finite volume of the leaf, which comes from a separate step that does not use the geometry of the leaf. In `MainTheorem.lean`, the fields of `Reconstruction` are the geometric inputs, and the base two-jet of the arc `d`, `q_base = 0` and `j_base = 2`, enters as a hypothesis. In `Reduction.lean`, `c1Crit` is defined, not derived: that the physical jet lies on the power class at its double root is a hypothesis of the manuscript. In the arc base the critical envelope coefficient is proved positive on `0 < k ≤ 4` and strictly largest at `k = 1` on `1 ≤ k ≤ 4` (`w3CritArc_lt_one`, `double_root_arc_largest_at_one`). In the optical base its negativity is proved on `1 ≤ k ≤ 2` only, which is not sharp: it changes sign at `k = 2.58343`, checked numerically.

## What is left

**The bridge to Appendix A.2 is closed.** `weyl_tgtg` proves the identity, and two by-products fix the conventions: `scal_at_observer` gives the `-6k/t²` of B.2, the scalar of the Lagrangian analysis, which the reference spacetime of the optical base reproduces and that of the arc base does not (`scripts/check_arc_base.py`, part E), and `weyl_tgtg_pos` gives `C_tγtγ > 0`, the sign of `eq:weyl`.

**Checked symbolically, not in Lean:** the comoving synchronous form (`prop:synchronous`), the projected metric `g'` with `D_L'/(1+z) = D_app` (`prop:projected`), and the curvature defect `³R' = −16c₁/χ + O(1)` at the observer (`rem:defect`). They are asserted by `scripts/check_projected_metric.py`.

**Genuinely blocked:** `prop:cone`, `lem:geometry` and `prop:k-selection`. They need manifolds, conformal invariance of the Weyl tensor, and diffeomorphisms preserving causal cones. That is building differential geometry, not adding one more piece.

## Three tactical traps

1. **`field_simp` leaves side goals** of the form `(…) ∨ True` that **the `<;>` chain never reaches**. A **separate** `all_goals simp` line at the end is needed.
2. **The Pythagorean identity, in both variables.** The `(2,2)` case of the Ricci tensor needs `cos²θ = 1 − sin²θ` as well as `sin²γ = 1 − cos²γ`, and without it the failure looks like a `ring` error.
3. **Associativity.** `simp` leaves `t²·(sin²γ·sin²x)` while the natural lemma builds `t²·sin²γ·sin²x`. The answer is not more tactics but **probing the exact shape** with a temporary file and `trace_state`, and building the term in that order.
