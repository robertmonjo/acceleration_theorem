/-
Tangency to the radiation-free locus, and the double root.

Manuscript: `prop:tangency` (`eq:tangency`) and the matching quadratic of Appendix
`app:reduction` (`eq:critpower`), with the sign of the inferred deceleration at its double root.

Mathlib has a first-derivative test at a local extremum but no second-derivative test,
so the one needed here is proved: if a function has a local minimum at an interior point
and a second derivative there, that second derivative is not negative. Everything in
`prop:tangency` follows from it applied to the gap `ℓ - f`.
-/
import Mathlib.Analysis.Calculus.LocalExtr.Basic
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import AccelerationTheorem.Densities

namespace AccelerationTheorem

open Set Filter Topology

/-! ### A second-derivative test at a local minimum -/

/-- If `g` has a local minimum at `c`, is differentiable near `c`, and its derivative is
itself differentiable at `c`, then that second derivative is not negative.

Mathlib has `IsLocalMin.deriv_eq_zero` but no second-order companion, so this is the
missing step of `prop:tangency`. -/
theorem second_deriv_nonneg_of_isLocalMin {g : ℝ → ℝ} {c A δ : ℝ} (hδ : 0 < δ)
    (hdiff : ∀ x ∈ Ioo (c - δ) (c + δ), DifferentiableAt ℝ g x)
    (hmin : ∀ x ∈ Ioo (c - δ) (c + δ), g c ≤ g x)
    (hA : HasDerivAt (deriv g) A c) : 0 ≤ A := by
  by_contra hneg
  push_neg at hneg
  -- the derivative vanishes at an interior local minimum
  have hnhds : Ioo (c - δ) (c + δ) ∈ 𝓝 c := by
    refine Ioo_mem_nhds ?_ ?_ <;> linarith
  have hloc : IsLocalMin g c := by
    filter_upwards [hnhds] with x hx using hmin x hx
  have hd0 : deriv g c = 0 := hloc.deriv_eq_zero
  -- the slope of the derivative tends to `A < 0`, so the derivative is negative just to
  -- the right of `c`
  have hslope : Tendsto (slope (deriv g) c) (𝓝[≠] c) (𝓝 A) :=
    hasDerivAt_iff_tendsto_slope.mp hA
  have hev : ∀ᶠ y in 𝓝[≠] c, slope (deriv g) c y < 0 :=
    hslope.eventually_lt_const hneg
  rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hev
  obtain ⟨η, hη, hball⟩ := hev
  set b := c + min (η / 2) (δ / 2) with hb
  have hmin_pos : 0 < min (η / 2) (δ / 2) := lt_min (by linarith) (by linarith)
  have hcb : c < b := by rw [hb]; linarith
  have hbδ : b < c + δ := by
    have : min (η / 2) (δ / 2) ≤ δ / 2 := min_le_right _ _
    simp only [hb]; linarith
  -- on `(c, b)` the derivative is negative
  have hderiv_neg : ∀ x ∈ Ioo c b, deriv g x < 0 := by
    intro x hx
    have hxc : x ≠ c := ne_of_gt hx.1
    have hdist : dist x c < η := by
      rw [Real.dist_eq, abs_of_pos (by linarith [hx.1])]
      have : min (η / 2) (δ / 2) ≤ η / 2 := min_le_left _ _
      have := hx.2
      simp only [hb] at this
      linarith
    have hsl := hball hdist hxc
    rw [slope_def_field, hd0] at hsl
    have hxpos : 0 < x - c := by linarith [hx.1]
    have hq : (deriv g x - 0) / (x - c) < 0 := by simpa [sub_zero] using hsl
    by_contra hc
    push_neg at hc
    have : 0 ≤ (deriv g x - 0) / (x - c) :=
      div_nonneg (by linarith) (le_of_lt hxpos)
    linarith
  -- hence `g` strictly decreases on `[c, b]`, contradicting the minimum
  have hcont : ContinuousOn g (Icc c b) := by
    intro x hx
    have hxmem : x ∈ Ioo (c - δ) (c + δ) := ⟨by linarith [hx.1], by linarith [hx.2, hbδ]⟩
    exact ((hdiff x hxmem).continuousAt).continuousWithinAt
  have hanti : StrictAntiOn g (Icc c b) := by
    refine strictAntiOn_of_deriv_neg (convex_Icc c b) hcont ?_
    intro x hx
    rw [interior_Icc] at hx
    exact hderiv_neg x hx
  have hlt : g b < g c := hanti (left_mem_Icc.mpr hcb.le) (right_mem_Icc.mpr hcb.le) hcb
  have hge : g c ≤ g b := hmin b ⟨by linarith, hbδ⟩
  linarith

/-! ### Tangency to the locus

Manuscript `prop:tangency`: a differentiable class `f` that meets the locus `ℓ` from
below at an interior point does so tangentially. -/

variable {f ℓ : ℝ → ℝ} {c δ : ℝ}

/-- First order: the class and the locus share their slope at the contact point. -/
theorem tangency_deriv_eq (hδ : 0 < δ)
    (hle : ∀ x ∈ Ioo (c - δ) (c + δ), f x ≤ ℓ x)
    (heq : f c = ℓ c)
    (hf : DifferentiableAt ℝ f c) (hl : DifferentiableAt ℝ ℓ c) :
    deriv f c = deriv ℓ c := by
  have hnhds : Ioo (c - δ) (c + δ) ∈ 𝓝 c := by
    refine Ioo_mem_nhds ?_ ?_ <;> linarith
  have hloc : IsLocalMin (fun x => ℓ x - f x) c := by
    filter_upwards [hnhds] with x hx
    have := hle x hx
    simp only [heq, sub_self]
    linarith
  have hd := hloc.deriv_eq_zero
  have hd2 : deriv (fun x => ℓ x - f x) c = deriv ℓ c - deriv f c := deriv_sub hl hf
  rw [hd2] at hd
  linarith

/-- Second order: the class bends no more sharply than the locus at the contact point.
Manuscript: the inequality of `eq:tangency`.

Differentiability is asked globally, which is what the class `C²` of the manuscript
supplies on its domain, and which makes `deriv (ℓ - f) = deriv ℓ - deriv f` hold as an
identity of functions. -/
theorem tangency_second_deriv_le (hδ : 0 < δ)
    (hle : ∀ x ∈ Ioo (c - δ) (c + δ), f x ≤ ℓ x)
    (heq : f c = ℓ c)
    (hfd : Differentiable ℝ f) (hld : Differentiable ℝ ℓ)
    {A B : ℝ} (hA : HasDerivAt (deriv f) A c) (hB : HasDerivAt (deriv ℓ) B c) :
    A ≤ B := by
  set g : ℝ → ℝ := fun y => ℓ y - f y with hg
  have hgd : ∀ x ∈ Ioo (c - δ) (c + δ), DifferentiableAt ℝ g x :=
    fun x _ => (hld x).sub (hfd x)
  have hgmin : ∀ x ∈ Ioo (c - δ) (c + δ), g c ≤ g x := by
    intro x hx
    have := hle x hx
    simp only [hg, heq, sub_self]
    linarith
  have hderiv_eq : deriv g = fun y => deriv ℓ y - deriv f y := by
    funext y
    exact deriv_sub (hld y) (hfd y)
  have hBA : HasDerivAt (deriv g) (B - A) c := by
    rw [hderiv_eq]
    exact hB.sub hA
  have := second_deriv_nonneg_of_isLocalMin hδ hgd hgmin hBA
  linarith

/-! ### The double root gives apparent acceleration

Manuscript, Appendix `app:reduction`. -/

/-- The chart angle `γ_k = arccos(1 - k/2)`. -/
noncomputable def gammaK (k : ℝ) : ℝ := Real.arccos (1 - k / 2)

/-- For `k > 0` the chart angle is positive. -/
theorem gammaK_pos {k : ℝ} (hk : 0 < k) : 0 < gammaK k := by
  unfold gammaK
  rw [Real.arccos_pos]
  linarith

/-- For `0 < k ≤ 4` the chart angle exceeds `3√k/4`: with `x = 3√k/4 ∈ [0, π]`,
`cos x ≥ 1 - x²/2 = 1 - 9k/32 > 1 - k/2`, and `arccos` is strictly decreasing. -/
theorem gammaK_gt {k : ℝ} (hk : 0 < k) (h4 : k ≤ 4) : 3 * Real.sqrt k / 4 < gammaK k := by
  have hs0 : 0 ≤ Real.sqrt k := Real.sqrt_nonneg k
  have hsq : Real.sqrt k ^ 2 = k := Real.sq_sqrt hk.le
  have hs2 : Real.sqrt k ≤ 2 := by nlinarith
  have hx0 : 0 ≤ 3 * Real.sqrt k / 4 := by positivity
  have hxpi : 3 * Real.sqrt k / 4 ≤ Real.pi := by linarith [Real.two_le_pi]
  have hcos : 1 - (3 * Real.sqrt k / 4) ^ 2 / 2 ≤ Real.cos (3 * Real.sqrt k / 4) :=
    Real.one_sub_sq_div_two_le_cos
  have hlt : 1 - k / 2 < Real.cos (3 * Real.sqrt k / 4) := by nlinarith
  unfold gammaK
  calc 3 * Real.sqrt k / 4 = Real.arccos (Real.cos (3 * Real.sqrt k / 4)) :=
        (Real.arccos_cos hx0 hxpi).symm
    _ < Real.arccos (1 - k / 2) :=
        Real.arccos_lt_arccos (by linarith) hlt (Real.cos_le_one _)

/-- At `k = 1` the chart angle is `π/3`. -/
theorem gammaK_one : gammaK 1 = Real.pi / 3 := by
  unfold gammaK
  have : (1 : ℝ) - 1 / 2 = Real.cos (Real.pi / 3) := by
    rw [Real.cos_pi_div_three]; norm_num
  rw [this, Real.arccos_cos (by positivity) (by linarith [Real.pi_pos])]

/-- The critical first coefficient of `eq:critpower`.

This is a **definition**. Below, `c1Crit_eq_varpi` and `attributed_radiation_min` prove that
it is the vertex of the attributed radiation along the power class `c₂ = f(c₁)`, which is
where the double root of the matching quadratic sits. That the physical jet lies on this
class, and at its double root, is the one-parameter reduction of the manuscript, which is
a hypothesis there and is not derived here. -/
noncomputable def c1Crit (k : ℝ) : ℝ := 1 / 9 + Real.sqrt k / (6 * gammaK k)

/-- It is positive for every `k > 0`, so the double root gives acceleration there. -/
theorem c1Crit_pos {k : ℝ} (hk : 0 < k) : 0 < c1Crit k := by
  have hg := gammaK_pos hk
  have hs : 0 < Real.sqrt k := Real.sqrt_pos.mpr hk
  unfold c1Crit
  have : 0 < Real.sqrt k / (6 * gammaK k) := div_pos hs (by linarith)
  linarith

/-- Manuscript, Appendix `app:reduction`: the inferred deceleration at the double
root is negative. -/
theorem qCrit_neg {k : ℝ} (hk : 0 < k) : -2 * c1Crit k < 0 := by
  have := c1Crit_pos hk
  linarith

/-- And its value at `k = 1` is `-2/9 - 1/π`. -/
theorem qCrit_at_one : -2 * c1Crit 1 = -2 / 9 - 1 / Real.pi := by
  unfold c1Crit
  rw [gammaK_one, Real.sqrt_one]
  have hpi : Real.pi ≠ 0 := ne_of_gt Real.pi_pos
  field_simp
  ring

/-! ### The power class and the critical envelope

Manuscript, Appendix `app:reduction`. Along the power class
`f(c₁) = c₁²/2 + √k c₁/(2γ_k) + k w₃` the attributed radiation is the quadratic
`(9c₁² - ϖ c₁)/2 + ω_r`, with `ϖ = 2 + 3√k/γ_k`, and `ω_r = 1/2 - 3k w₃` in the arc base,
`ω_r = (k-2)/2 - 3k w₃` in the optical one. Its vertex is `c1Crit` in both, and its value
there vanishes exactly at the critical envelope coefficient: `k w₃ = 1/6 - ϖ²/216`, positive
on `0 < k ≤ 4`, in the arc base; `k w₃ = (k-2)/6 - ϖ²/216`, negative on `1 ≤ k ≤ 2`, in the
optical one. -/

/-- The linear coefficient `ϖ = 2 + 3√k/γ_k` of the matching quadratic. -/
noncomputable def varpi (k : ℝ) : ℝ := 2 + 3 * Real.sqrt k / gammaK k

/-- The power class, `ϱ = 1`, with envelope coefficient `w₃`. Manuscript `eq:fclass`. -/
noncomputable def powerClass (k w3 c1 : ℝ) : ℝ :=
  c1 ^ 2 / 2 + Real.sqrt k * c1 / (2 * gammaK k) + k * w3

/-- The constant of the matching quadratic in the arc base, `ω_r = 1/2 - 3k w₃`. -/
noncomputable def omegaRArc (k w3 : ℝ) : ℝ := 1 / 2 - 3 * k * w3

/-- The constant of the matching quadratic in the optical base, `ω_r = (k-2)/2 - 3k w₃`. -/
noncomputable def omegaR (k w3 : ℝ) : ℝ := (k - 2) / 2 - 3 * k * w3

/-- `c1Crit` is the vertex `ϖ/18` of the matching quadratic. -/
theorem c1Crit_eq_varpi (k : ℝ) : c1Crit k = varpi k / 18 := by
  unfold c1Crit varpi; ring

/-- Along the power class, the attributed radiation of the arc base is
`(9c₁² - ϖ c₁)/2 + ω_r`. Manuscript `eq:attributed` restricted to `eq:fclass`. -/
theorem OmegaR_on_powerClass_arc (k w3 c1 : ℝ) :
    OmegaR 2 c1 (powerClass k w3 c1) = (9 * c1 ^ 2 - varpi k * c1) / 2 + omegaRArc k w3 := by
  unfold OmegaR powerClass varpi omegaRArc; ring

/-- Its value at the vertex is `ω_r - ϖ²/72`, the least attributed radiation in the class. -/
theorem OmegaR_at_c1Crit_arc (k w3 : ℝ) :
    OmegaR 2 (c1Crit k) (powerClass k w3 (c1Crit k)) = omegaRArc k w3 - varpi k ^ 2 / 72 := by
  rw [OmegaR_on_powerClass_arc, c1Crit_eq_varpi]; ring

/-- The vertex is the minimum of the attributed radiation over the class. -/
theorem attributed_radiation_min_arc (k w3 c : ℝ) :
    OmegaR 2 (c1Crit k) (powerClass k w3 (c1Crit k)) ≤ OmegaR 2 c (powerClass k w3 c) := by
  rw [OmegaR_on_powerClass_arc, OmegaR_on_powerClass_arc, c1Crit_eq_varpi]
  nlinarith [sq_nonneg (c - varpi k / 18)]

/-- **The double root, arc base.** The least attributed radiation vanishes exactly at the
critical envelope coefficient `k w₃ = 1/6 - ϖ²/216`. -/
theorem double_root_iff_arc (k w3 : ℝ) :
    OmegaR 2 (c1Crit k) (powerClass k w3 (c1Crit k)) = 0 ↔
      k * w3 = 1 / 6 - varpi k ^ 2 / 216 := by
  rw [OmegaR_at_c1Crit_arc]
  unfold omegaRArc
  constructor <;> intro h <;> linarith

/-- In the arc base the critical envelope coefficient is positive on `0 < k ≤ 4`: an
artanh-type envelope `u⋆ artanh(u/u⋆)`, with `w₃ = 1/(3u⋆²)`, is real there, and the
identity envelope `w₃ = 0` is not critical at any such `k`. Its maximum over `1 ≤ k ≤ 4`
is at `k = 1`: `w3CritArc_lt_one` below. -/
theorem w3Crit_arc_pos {k w3 : ℝ} (hk : 0 < k) (h4 : k ≤ 4)
    (h : k * w3 = 1 / 6 - varpi k ^ 2 / 216) : 0 < w3 := by
  have hg := gammaK_pos hk
  have hgt := gammaK_gt hk h4
  have hs : 0 ≤ Real.sqrt k := Real.sqrt_nonneg k
  have hq0 : 0 ≤ 3 * Real.sqrt k / gammaK k := div_nonneg (by linarith) hg.le
  have hq4 : 3 * Real.sqrt k / gammaK k < 4 := by
    rw [div_lt_iff₀ hg]; linarith
  have hv : varpi k < 6 := by unfold varpi; linarith
  have hv2 : 2 ≤ varpi k := by unfold varpi; linarith
  have hv36 : varpi k ^ 2 < 36 := by nlinarith
  have hkw : 0 < k * w3 := by rw [h]; linarith
  exact pos_of_mul_pos_right hkw hk.le

/-- Along the power class, the attributed radiation of the optical base is
`(9c₁² - ϖ c₁)/2 + ω_r`. Manuscript `eq:attributed` restricted to `eq:fclass`. -/
theorem OmegaR_on_powerClass (k w3 c1 : ℝ) :
    OmegaR (k - 1) c1 (powerClass k w3 c1) = (9 * c1 ^ 2 - varpi k * c1) / 2 + omegaR k w3 := by
  unfold OmegaR powerClass varpi omegaR; ring

/-- Its value at the vertex is `ω_r - ϖ²/72`, the least attributed radiation in the class. -/
theorem OmegaR_at_c1Crit (k w3 : ℝ) :
    OmegaR (k - 1) (c1Crit k) (powerClass k w3 (c1Crit k)) = omegaR k w3 - varpi k ^ 2 / 72 := by
  rw [OmegaR_on_powerClass, c1Crit_eq_varpi]; ring

/-- The vertex is the minimum of the attributed radiation over the class. -/
theorem attributed_radiation_min (k w3 c : ℝ) :
    OmegaR (k - 1) (c1Crit k) (powerClass k w3 (c1Crit k))
      ≤ OmegaR (k - 1) c (powerClass k w3 c) := by
  rw [OmegaR_on_powerClass, OmegaR_on_powerClass, c1Crit_eq_varpi]
  nlinarith [sq_nonneg (c - varpi k / 18)]

/-- **The double root, optical base.** The least attributed radiation vanishes exactly at
the critical envelope coefficient `k w₃ = (k-2)/6 - ϖ²/216`. -/
theorem double_root_iff (k w3 : ℝ) :
    OmegaR (k - 1) (c1Crit k) (powerClass k w3 (c1Crit k)) = 0 ↔
      k * w3 = (k - 2) / 6 - varpi k ^ 2 / 216 := by
  rw [OmegaR_at_c1Crit]
  unfold omegaR
  constructor <;> intro h <;> linarith

/-- In the optical base the critical envelope coefficient is negative on `1 ≤ k ≤ 2`: an
arctan-type envelope `u₀ arctan(u/u₀)`, with `w₃ = -1/(3u₀²)`, is real there. The bound
`k ≤ 2` is sufficient, not sharp: the coefficient changes sign at `k = 2.58343`, which is
checked numerically, not here. -/
theorem w3Crit_neg {k w3 : ℝ} (h1 : 1 ≤ k) (h2 : k ≤ 2)
    (h : k * w3 = (k - 2) / 6 - varpi k ^ 2 / 216) : w3 < 0 := by
  have hg := gammaK_pos (by linarith : (0 : ℝ) < k)
  have hs : 0 ≤ Real.sqrt k := Real.sqrt_nonneg k
  have hq : 0 ≤ 3 * Real.sqrt k / gammaK k := div_nonneg (by linarith) (le_of_lt hg)
  have hv : 2 ≤ varpi k := by unfold varpi; linarith
  have hv2 : 4 ≤ varpi k ^ 2 := by nlinarith
  have hkw : k * w3 < 0 := by rw [h]; linarith
  by_contra hw
  push_neg at hw
  have := mul_nonneg (by linarith : (0 : ℝ) ≤ k) hw
  linarith

/-- At `k = 1`, `ϖ = 2 + 9/π`. -/
theorem varpi_one : varpi 1 = 2 + 9 / Real.pi := by
  unfold varpi
  rw [gammaK_one, Real.sqrt_one]
  ring

/-- At `k = 1` the double root of the arc base needs `w₃ = 1/6 - (2 + 9/π)²/216`
(numerically `0.057101`). -/
theorem double_root_at_one_arc (w3 : ℝ) :
    OmegaR 2 (c1Crit 1) (powerClass 1 w3 (c1Crit 1)) = 0 ↔
      w3 = 1 / 6 - (2 + 9 / Real.pi) ^ 2 / 216 := by
  rw [double_root_iff_arc, varpi_one]
  constructor <;> intro h <;> linarith

/-- At `k = 1` the double root of the optical base needs `w₃ = -1/6 - (2 + 9/π)²/216`
(numerically `-0.276232`). -/
theorem double_root_at_one (w3 : ℝ) :
    OmegaR (1 - 1) (c1Crit 1) (powerClass 1 w3 (c1Crit 1)) = 0 ↔
      w3 = -1 / 6 - (2 + 9 / Real.pi) ^ 2 / 216 := by
  rw [double_root_iff, varpi_one]
  constructor <;> intro h <;> linarith

/-! ### The critical coefficient of the arc base is largest at `k = 1`

On `1 < k ≤ 4` the critical envelope coefficient of the arc base, `w₃ = (1/6 - ϖ²/216)/k`,
is strictly below its value at `k = 1`. With `s = √k` and `γ = γ_k` it factorises as
`w₃ = (4/s - 3/γ)(8/s + 3/γ)/216`. The second factor decreases strictly with `k`; the
first is positive by `gammaK_gt` and, since `s = 2 sin(γ/2)`, it is at most its value
`4 - 9/π` at `k = 1` because `4πx ≤ sin x (8πx - 18x + 3π)` on `[π/6, π/2]`. -/

/-- `t - t³/6 ≤ sin t` for `t ≥ 0`. -/
theorem sub_cube_div_six_le_sin {t : ℝ} (ht : 0 ≤ t) : t - t ^ 3 / 6 ≤ Real.sin t := by
  have hd : ∀ x : ℝ, HasDerivAt (fun x => Real.sin x - x + x ^ 3 / 6)
      (Real.cos x - 1 + x ^ 2 / 2) x := by
    intro x
    have h1 := ((Real.hasDerivAt_sin x).sub (hasDerivAt_id' x)).add
      ((hasDerivAt_pow 3 x).div_const 6)
    convert h1 using 1
    push_cast
    ring
  have hmono : Monotone (fun x => Real.sin x - x + x ^ 3 / 6) := by
    apply monotone_of_deriv_nonneg
    · intro x
      exact (hd x).differentiableAt
    · intro x
      rw [(hd x).deriv]
      have := Real.one_sub_sq_div_two_le_cos (x := x)
      linarith
  have h := hmono ht
  norm_num at h
  linarith

set_option maxHeartbeats 1000000 in
/-- The inequality behind the maximum: `4πx ≤ sin x (8πx - 18x + 3π)` on `[π/6, π/2]`,
with equality at `π/6`. Near `π/6` it follows from `cos t ≥ 1 - t²/2` and
`sin t ≥ t - t³/6` with `t = x - π/6`; beyond `π/6 + 19/20` from `sin x ≥ 2x/π`. -/
theorem sin_mul_bound {x : ℝ} (h1 : Real.pi / 6 ≤ x) (h2 : x ≤ Real.pi / 2) :
    4 * Real.pi * x ≤ Real.sin x * (8 * Real.pi * x - 18 * x + 3 * Real.pi) := by
  have hpi1 := Real.pi_gt_d2
  have hpi2 := Real.pi_lt_d2
  have hpi0 : 0 < Real.pi := Real.pi_pos
  have hx0 : 0 < x := by linarith
  have hD : 0 < 8 * Real.pi * x - 18 * x + 3 * Real.pi := by nlinarith
  by_cases hsplit : x ≤ Real.pi / 6 + 19 / 20
  · obtain ⟨t, ht0, ht1, rfl⟩ : ∃ t, 0 ≤ t ∧ t ≤ 19 / 20 ∧ x = Real.pi / 6 + t :=
      ⟨x - Real.pi / 6, by linarith, by linarith, by ring⟩
    have hsin : Real.sin (Real.pi / 6 + t)
        = 1 / 2 * Real.cos t + Real.sqrt 3 / 2 * Real.sin t := by
      rw [Real.sin_add, Real.sin_pi_div_six, Real.cos_pi_div_six]
    have hc := Real.one_sub_sq_div_two_le_cos (x := t)
    have hs := sub_cube_div_six_le_sin ht0
    have hr : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
    have hr0 : 0 ≤ Real.sqrt 3 := Real.sqrt_nonneg 3
    have hr1 : 1.732 ≤ Real.sqrt 3 := by nlinarith
    have hsinP : 1 / 2 * (1 - t ^ 2 / 2) + Real.sqrt 3 / 2 * (t - t ^ 3 / 6)
        ≤ Real.sin (Real.pi / 6 + t) := by
      rw [hsin]
      have := mul_le_mul_of_nonneg_left hs (by positivity : (0 : ℝ) ≤ Real.sqrt 3 / 2)
      linarith
    have hDt : 8 * Real.pi * (Real.pi / 6 + t) - 18 * (Real.pi / 6 + t) + 3 * Real.pi
        = 4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18) := by ring
    have hPD : (1 / 2 * (1 - t ^ 2 / 2) + Real.sqrt 3 / 2 * (t - t ^ 3 / 6))
          * (4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18)) - 4 * Real.pi * (Real.pi / 6 + t)
        = t * ((Real.sqrt 3 / 2 - t / 4 - Real.sqrt 3 * t ^ 2 / 12)
          * (4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18)) - 9) := by ring
    have hq : 0 ≤ 1 / 2 - t ^ 2 / 12 := by nlinarith
    have hElow : 1.732 * (1 / 2 - t ^ 2 / 12) - t / 4
        ≤ Real.sqrt 3 / 2 - t / 4 - Real.sqrt 3 * t ^ 2 / 12 := by
      nlinarith [mul_le_mul_of_nonneg_right hr1 hq]
    have hElow0 : 0 ≤ 1.732 * (1 / 2 - t ^ 2 / 12) - t / 4 := by nlinarith
    have hDlow : 4 * 3.14 ^ 2 / 3 + t * (8 * 3.14 - 18)
        ≤ 4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18) := by nlinarith
    have hDlow0 : 0 ≤ 4 * 3.14 ^ 2 / 3 + t * (8 * 3.14 - 18) := by nlinarith
    have hpoly : 9 ≤ (1.732 * (1 / 2 - t ^ 2 / 12) - t / 4)
        * (4 * 3.14 ^ 2 / 3 + t * (8 * 3.14 - 18)) := by
      nlinarith [mul_nonneg ht0 (sub_nonneg.2 ht1),
        mul_nonneg (mul_nonneg ht0 ht0) (sub_nonneg.2 ht1)]
    have hED : 9 ≤ (Real.sqrt 3 / 2 - t / 4 - Real.sqrt 3 * t ^ 2 / 12)
        * (4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18)) :=
      le_trans hpoly (mul_le_mul hElow hDlow hDlow0 (le_trans hElow0 hElow))
    have hmain : 4 * Real.pi * (Real.pi / 6 + t)
        ≤ (1 / 2 * (1 - t ^ 2 / 2) + Real.sqrt 3 / 2 * (t - t ^ 3 / 6))
          * (4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18)) := by
      nlinarith [mul_nonneg ht0 (sub_nonneg.2 hED)]
    rw [hDt]
    rw [hDt] at hD
    calc 4 * Real.pi * (Real.pi / 6 + t)
        ≤ (1 / 2 * (1 - t ^ 2 / 2) + Real.sqrt 3 / 2 * (t - t ^ 3 / 6))
          * (4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18)) := hmain
      _ ≤ Real.sin (Real.pi / 6 + t) * (4 * Real.pi ^ 2 / 3 + t * (8 * Real.pi - 18)) :=
        mul_le_mul_of_nonneg_right hsinP hD.le
  · push_neg at hsplit
    have hJ := Real.mul_le_sin hx0.le h2
    have h2D : 4 * Real.pi ^ 2 ≤ 2 * (8 * Real.pi * x - 18 * x + 3 * Real.pi) := by
      nlinarith [mul_nonneg (sub_nonneg.2 hsplit.le) (by linarith : (0 : ℝ) ≤ 16 * Real.pi - 36),
        mul_nonneg (sub_nonneg.2 hpi1.le) (sub_nonneg.2 hpi2.le)]
    have hJD : 4 * Real.pi * x ≤ 2 / Real.pi * x * (8 * Real.pi * x - 18 * x + 3 * Real.pi) := by
      rw [show 2 / Real.pi * x * (8 * Real.pi * x - 18 * x + 3 * Real.pi)
          = 2 * x * (8 * Real.pi * x - 18 * x + 3 * Real.pi) / Real.pi by ring,
        le_div_iff₀ hpi0]
      have hprod := mul_nonneg hx0.le (sub_nonneg.2 h2D)
      have e : 2 * x * (8 * Real.pi * x - 18 * x + 3 * Real.pi) - 4 * Real.pi * x * Real.pi
          = x * (2 * (8 * Real.pi * x - 18 * x + 3 * Real.pi) - 4 * Real.pi ^ 2) := by ring
      linarith
    have := mul_le_mul_of_nonneg_right hJ hD.le
    linarith

/-- The factorisation `(1/6 - (2 + 3s/γ)²/216)/s² = (4/s - 3/γ)(8/s + 3/γ)/216`. -/
theorem w3_factor {s g : ℝ} (hs : s ≠ 0) (hg : g ≠ 0) :
    (1 / 6 - (2 + 3 * s / g) ^ 2 / 216) / s ^ 2 = (4 / s - 3 / g) * (8 / s + 3 / g) / 216 := by
  field_simp
  ring

/-- The critical envelope coefficient of the arc base as a function of `k`,
`w₃ = (1/6 - ϖ²/216)/k`, the solution of `double_root_iff_arc`. -/
noncomputable def w3CritArc (k : ℝ) : ℝ := (1 / 6 - varpi k ^ 2 / 216) / k

/-- Its value at `k = 1`. -/
theorem w3CritArc_one : w3CritArc 1 = 1 / 6 - (2 + 9 / Real.pi) ^ 2 / 216 := by
  unfold w3CritArc
  rw [varpi_one, div_one]

/-- **The maximum at `k = 1`.** On `1 < k ≤ 4` the critical envelope coefficient of the arc
base is strictly smaller than at `k = 1`. -/
theorem w3CritArc_lt_one {k : ℝ} (h1 : 1 < k) (h4 : k ≤ 4) : w3CritArc k < w3CritArc 1 := by
  have hk : 0 < k := by linarith
  have hpi0 : 0 < Real.pi := Real.pi_pos
  have hgt := gammaK_gt hk h4
  have hg0 := gammaK_pos hk
  have hgpi : gammaK k ≤ Real.pi := Real.arccos_le_pi _
  have hg3 : Real.pi / 3 < gammaK k := by
    rw [← gammaK_one]
    unfold gammaK
    exact Real.arccos_lt_arccos (by linarith) (by linarith) (by norm_num)
  have hcos : Real.cos (gammaK k) = 1 - k / 2 := by
    unfold gammaK
    exact Real.cos_arccos (by linarith) (by linarith)
  have hsq : Real.sqrt k ^ 2 = k := Real.sq_sqrt hk.le
  have hs0 : 0 < Real.sqrt k := Real.sqrt_pos.mpr hk
  rw [w3CritArc_one]
  unfold w3CritArc varpi
  obtain ⟨s, hs_eq⟩ : ∃ s, Real.sqrt k = s := ⟨_, rfl⟩
  obtain ⟨g, hg_eq⟩ : ∃ g, gammaK k = g := ⟨_, rfl⟩
  rw [hs_eq, hg_eq]
  rw [hs_eq] at hsq hs0 hgt
  rw [hg_eq] at hgt hg0 hgpi hg3 hcos
  have hs1 : 1 < s := by nlinarith
  -- `s = 2 sin(γ/2)`
  have hhalf : Real.sin (g / 2) = s / 2 := by
    have h2 := Real.cos_two_mul (g / 2)
    rw [show 2 * (g / 2) = g by ring, hcos] at h2
    have hsc := Real.sin_sq_add_cos_sq (g / 2)
    have hsn : 0 ≤ Real.sin (g / 2) :=
      Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith)
    have hsq2 : Real.sin (g / 2) ^ 2 = (s / 2) ^ 2 := by nlinarith
    exact le_antisymm (by nlinarith) (by nlinarith)
  have hkey := sin_mul_bound (x := g / 2) (by linarith) (by linarith)
  rw [hhalf] at hkey
  -- the first factor
  have hA0 : 0 < 4 / s - 3 / g := by
    have : 3 / g < 4 / s := by rw [div_lt_div_iff₀ hg0 hs0]; linarith
    linarith
  have hA : 4 / s - 3 / g ≤ 4 - 9 / Real.pi := by
    have e : 4 / s - 3 / g - (4 - 9 / Real.pi)
        = (4 * Real.pi * g - 3 * Real.pi * s - 4 * Real.pi * s * g + 9 * s * g)
          / (Real.pi * s * g) := by
      field_simp
      ring
    have hden : 0 < Real.pi * s * g := by positivity
    have hnum : 4 * Real.pi * g - 3 * Real.pi * s - 4 * Real.pi * s * g + 9 * s * g ≤ 0 := by
      nlinarith
    have : (4 * Real.pi * g - 3 * Real.pi * s - 4 * Real.pi * s * g + 9 * s * g)
        / (Real.pi * s * g) ≤ 0 := by
      rw [div_le_iff₀ hden, zero_mul]
      exact hnum
    linarith
  -- the second factor
  have hB0 : 0 < 8 / s + 3 / g := by positivity
  have hB : 8 / s + 3 / g < 8 + 9 / Real.pi := by
    have h8 : 8 / s < 8 := by rw [div_lt_iff₀ hs0]; linarith
    have h3 : 3 / g < 9 / Real.pi := by rw [div_lt_div_iff₀ hg0 hpi0]; linarith
    linarith
  have hA1 : 0 < 4 - 9 / Real.pi := lt_of_lt_of_le hA0 hA
  have hAB : (4 / s - 3 / g) * (8 / s + 3 / g) < (4 - 9 / Real.pi) * (8 + 9 / Real.pi) :=
    calc (4 / s - 3 / g) * (8 / s + 3 / g) ≤ (4 - 9 / Real.pi) * (8 / s + 3 / g) :=
          mul_le_mul_of_nonneg_right hA hB0.le
      _ < (4 - 9 / Real.pi) * (8 + 9 / Real.pi) := mul_lt_mul_of_pos_left hB hA1
  have hfac := w3_factor hs0.ne' hg0.ne'
  rw [hsq] at hfac
  rw [hfac]
  have hrhs : 1 / 6 - (2 + 9 / Real.pi) ^ 2 / 216
      = (4 - 9 / Real.pi) * (8 + 9 / Real.pi) / 216 := by ring
  rw [hrhs]
  linarith

/-- In the language of the double root: if the least attributed radiation vanishes at
`(k, w₃)` with `1 < k ≤ 4` and at `(1, w₃')`, then `w₃ < w₃'`. Since the least attributed
radiation is `≤ 0` exactly when `w₃` is at least the critical value, a coefficient common to
every curvature of the range for which the class reaches the radiation-free locus at all of
them is at least the value at `k = 1`, and the least such is critical at `k = 1` only. -/
theorem double_root_arc_largest_at_one {k w3 w3' : ℝ} (h1 : 1 < k) (h4 : k ≤ 4)
    (h : OmegaR 2 (c1Crit k) (powerClass k w3 (c1Crit k)) = 0)
    (h' : OmegaR 2 (c1Crit 1) (powerClass 1 w3' (c1Crit 1)) = 0) : w3 < w3' := by
  have hk : 0 < k := by linarith
  rw [double_root_iff_arc] at h
  rw [double_root_at_one_arc] at h'
  have hw : w3 = w3CritArc k := by
    unfold w3CritArc
    rw [eq_div_iff hk.ne', mul_comm]
    exact h
  rw [hw, h', ← w3CritArc_one]
  exact w3CritArc_lt_one h1 h4

end AccelerationTheorem
