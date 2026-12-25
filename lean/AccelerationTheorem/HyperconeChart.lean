/-
The reconstruction metric of the manuscript, in the chart that removes the square roots.

Manuscript `eq:metric` at `k = 1`, `t₀ = 1`, is written in `(t, r', θ, φ)` and carries
`b(r') = √(1-r'²)` everywhere. Substituting `r' = sin γ`, which is the relation
`r' = ν sin γ'` of the manuscript at `ν = 1`, turns every entry into a polynomial in
`t`, `sin γ` and `cos γ`:

    g = (2cos γ - 1)dt² - 2t sin γ dt dγ - t²dγ² - t²sin²γ(dθ² + sin²θ dφ²)

That the pullback agrees with `eq:metric` is checked in
`scripts/check_weyl_cartan_independent.py`. The point of the change is that Lean can
differentiate this: no `sqrt`,
only `sin`, `cos` and polynomials.

This module supplies the metric, its inverse, and the proof that the inverse is one. The
curvature is assembled on top of it with the definitions of `Curvature.lean`.
-/
import AccelerationTheorem.Curvature
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace AccelerationTheorem.Hypercone

open Real AccelerationTheorem.Curvature

set_option linter.unusedSectionVars false

/-! ### The chart and its admissible region -/

/-- The region of the chart on which the metric is non-degenerate: the observer's time is
positive, the angle is strictly inside the chart, and the polar angle is not on the axis.

At `k = 1` the chart edge is `γ_k = π/3`, where `cos γ = 1/2`, so `cos γ > 1/2 > 0`
throughout; the condition `cos γ ≠ 0` below is therefore weaker than the manuscript's and
is all the algebra needs. -/
structure Admissible (t γ θ : ℝ) : Prop where
  ht : t ≠ 0
  hc : Real.cos γ ≠ 0
  hs : Real.sin γ ≠ 0
  hsθ : Real.sin θ ≠ 0

/-- `2 - cos γ` never vanishes, since `cos γ ≤ 1`. -/
theorem two_sub_cos_ne_zero (γ : ℝ) : 2 - Real.cos γ ≠ 0 := by
  have h := Real.cos_le_one γ
  intro hz
  have : Real.cos γ = 2 := by linarith [hz]
  linarith [this, h]

/-- `2 - cos γ` is in fact positive. -/
theorem two_sub_cos_pos (γ : ℝ) : 0 < 2 - Real.cos γ := by
  have h := Real.cos_le_one γ
  linarith

/-! ### The metric -/

/-- The metric of `eq:metric` in the angular chart, as a matrix of values at a point. -/
noncomputable def gm (t γ θ : ℝ) : Idx → Idx → ℝ := fun i j =>
  if i = 0 ∧ j = 0 then 2 * Real.cos γ - 1
  else if (i = 0 ∧ j = 1) ∨ (i = 1 ∧ j = 0) then -(t * Real.sin γ)
  else if i = 1 ∧ j = 1 then -t ^ 2
  else if i = 2 ∧ j = 2 then -(t ^ 2 * Real.sin γ ^ 2)
  else if i = 3 ∧ j = 3 then -(t ^ 2 * Real.sin γ ^ 2 * Real.sin θ ^ 2)
  else 0

/-- The inverse metric, in closed form. -/
noncomputable def gi (t γ θ : ℝ) : Idx → Idx → ℝ := fun i j =>
  if i = 0 ∧ j = 0 then 1 / (Real.cos γ * (2 - Real.cos γ))
  else if (i = 0 ∧ j = 1) ∨ (i = 1 ∧ j = 0) then
    -(Real.sin γ / (t * Real.cos γ * (2 - Real.cos γ)))
  else if i = 1 ∧ j = 1 then
    -((2 * Real.cos γ - 1) / (t ^ 2 * Real.cos γ * (2 - Real.cos γ)))
  else if i = 2 ∧ j = 2 then -(1 / (t ^ 2 * Real.sin γ ^ 2))
  else if i = 3 ∧ j = 3 then -(1 / (t ^ 2 * Real.sin γ ^ 2 * Real.sin θ ^ 2))
  else 0

/-- The metric is symmetric. -/
theorem gm_symm (t γ θ : ℝ) (i j : Idx) : gm t γ θ i j = gm t γ θ j i := by
  fin_cases i <;> fin_cases j <;> simp [gm]

/-- So is the inverse. -/
theorem gi_symm (t γ θ : ℝ) (i j : Idx) : gi t γ θ i j = gi t γ θ j i := by
  fin_cases i <;> fin_cases j <;> simp [gi]

/-- **The inverse is an inverse.** `g^{ie} g_{ej} = δ^i_j` on the admissible region.

This is the first thing that has to be true before any curvature is written, and it is
the step where the closed form above is earned rather than asserted. -/
theorem gi_mul_gm (t γ θ : ℝ) (h : Admissible t γ θ) (i j : Idx) :
    (∑ e : Idx, gi t γ θ i e * gm t γ θ e j) = if i = j then 1 else 0 := by
  have ht := h.ht
  have hc := h.hc
  have hs := h.hs
  have hsθ := h.hsθ
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  fin_cases i <;> fin_cases j <;>
    simp [gi, gm, Fin.sum_univ_four] <;> field_simp <;> (try rw [hsq]) <;> ring


/-! ### The partial derivatives of the metric

`dgm m i j` is `∂_m g_{ij}`, with `m = 0` the time direction, `m = 1` the angle and
`m = 2` the polar angle. Each is given in closed form and then **proved** to be the
derivative of the corresponding component. This is the bridge between the algebra of
`Curvature.lean` and this particular metric: from here on, nothing about the curvature of
the reconstruction is assumed. -/

/-- `∂_m g_{ij}` in closed form. -/
noncomputable def dgm (t γ θ : ℝ) : Idx → Idx → Idx → ℝ := fun m i j =>
  if m = 0 then
    if (i = 0 ∧ j = 1) ∨ (i = 1 ∧ j = 0) then -Real.sin γ
    else if i = 1 ∧ j = 1 then -(2 * t)
    else if i = 2 ∧ j = 2 then -(2 * t * Real.sin γ ^ 2)
    else if i = 3 ∧ j = 3 then -(2 * t * Real.sin γ ^ 2 * Real.sin θ ^ 2)
    else 0
  else if m = 1 then
    if i = 0 ∧ j = 0 then -(2 * Real.sin γ)
    else if (i = 0 ∧ j = 1) ∨ (i = 1 ∧ j = 0) then -(t * Real.cos γ)
    else if i = 2 ∧ j = 2 then -(2 * t ^ 2 * Real.sin γ * Real.cos γ)
    else if i = 3 ∧ j = 3 then -(2 * t ^ 2 * Real.sin γ * Real.cos γ * Real.sin θ ^ 2)
    else 0
  else if m = 2 then
    if i = 3 ∧ j = 3 then -(2 * t ^ 2 * Real.sin γ ^ 2 * Real.sin θ * Real.cos θ)
    else 0
  else 0

/-- **The time entries of `dgm` are the time derivatives of the metric.** -/
theorem hasDerivAt_gm_time (γ θ t : ℝ) (i j : Idx) :
    HasDerivAt (fun x => gm x γ θ i j) (dgm t γ θ 0 i j) t := by
  fin_cases i <;> fin_cases j <;> simp [gm, dgm] <;>
    first
      | exact hasDerivAt_const _ _
      | simpa using ((hasDerivAt_id t).mul_const (Real.sin γ)).neg
      | simpa using (hasDerivAt_pow 2 t).neg
      | simpa using ((hasDerivAt_pow 2 t).mul_const (Real.sin γ ^ 2)).neg
      | simpa using
          (((hasDerivAt_pow 2 t).mul_const (Real.sin γ ^ 2)).mul_const (Real.sin θ ^ 2)).neg

/-- **The angle entries of `dgm` are the angle derivatives of the metric.** -/
theorem hasDerivAt_gm_angle (t θ γ : ℝ) (i j : Idx) :
    HasDerivAt (fun x => gm t x θ i j) (dgm t γ θ 1 i j) γ := by
  have hs : HasDerivAt Real.sin (Real.cos γ) γ := Real.hasDerivAt_sin γ
  have hc : HasDerivAt Real.cos (-Real.sin γ) γ := Real.hasDerivAt_cos γ
  have hs2 : HasDerivAt (fun x => Real.sin x ^ 2) (2 * Real.sin γ * Real.cos γ) γ := by
    simpa [mul_comm, mul_assoc, mul_left_comm] using hs.pow 2
  fin_cases i <;> fin_cases j <;> simp [gm, dgm] <;>
    first
      | exact hasDerivAt_const _ _
      | simpa using hc.const_mul (2 : ℝ)
      | simpa using (hs.const_mul t).neg
      | simpa [mul_comm, mul_assoc, mul_left_comm] using (hs2.const_mul (t ^ 2)).neg
      | simpa [mul_comm, mul_assoc, mul_left_comm] using
          ((hs2.const_mul (t ^ 2)).mul_const (Real.sin θ ^ 2)).neg

/-- **The polar entries of `dgm` are the polar derivatives of the metric.** -/
theorem hasDerivAt_gm_polar (t γ θ : ℝ) (i j : Idx) :
    HasDerivAt (fun x => gm t γ x i j) (dgm t γ θ 2 i j) θ := by
  have hs : HasDerivAt Real.sin (Real.cos θ) θ := Real.hasDerivAt_sin θ
  have hs2 : HasDerivAt (fun x => Real.sin x ^ 2) (2 * Real.sin θ * Real.cos θ) θ := by
    simpa [mul_comm, mul_assoc, mul_left_comm] using hs.pow 2
  fin_cases i <;> fin_cases j <;> simp [gm, dgm] <;>
    first
      | exact hasDerivAt_const _ _
      | simpa [mul_comm, mul_assoc, mul_left_comm] using
          (((hs2.const_mul (Real.sin γ ^ 2)).const_mul (t ^ 2))).neg

/-! ### The Christoffel symbols

Given in closed form and then **proved** equal to `christoffel` applied to the inverse
metric and the derivatives above. All sixty-four components are checked, not only the
thirteen that do not vanish. -/

/-- The connection coefficients of the reconstruction in the angular chart. -/
noncomputable def Gam (t γ θ : ℝ) : Idx → Idx → Idx → ℝ := fun a b c =>
  if a = 0 then
    if b = 1 ∧ c = 1 then
      t * (1 - Real.cos γ) / (Real.cos γ * (2 - Real.cos γ))
    else if b = 2 ∧ c = 2 then
      t * (1 - Real.cos γ) * Real.sin γ ^ 2 / (Real.cos γ * (2 - Real.cos γ))
    else if b = 3 ∧ c = 3 then
      t * (1 - Real.cos γ) * Real.sin γ ^ 2 * Real.sin θ ^ 2 /
        (Real.cos γ * (2 - Real.cos γ))
    else 0
  else if a = 1 then
    if (b = 0 ∧ c = 1) ∨ (b = 1 ∧ c = 0) then 1 / t
    else if b = 1 ∧ c = 1 then
      Real.sin γ * (Real.cos γ - 1) / (Real.cos γ * (2 - Real.cos γ))
    else if b = 2 ∧ c = 2 then
      -(Real.sin γ * (Real.cos γ ^ 2 - Real.cos γ + 1)) /
        (Real.cos γ * (2 - Real.cos γ))
    else if b = 3 ∧ c = 3 then
      -(Real.sin γ * (Real.cos γ ^ 2 - Real.cos γ + 1) * Real.sin θ ^ 2) /
        (Real.cos γ * (2 - Real.cos γ))
    else 0
  else if a = 2 then
    if (b = 0 ∧ c = 2) ∨ (b = 2 ∧ c = 0) then 1 / t
    else if (b = 1 ∧ c = 2) ∨ (b = 2 ∧ c = 1) then Real.cos γ / Real.sin γ
    else if b = 3 ∧ c = 3 then -(Real.sin θ * Real.cos θ)
    else 0
  else
    if (b = 0 ∧ c = 3) ∨ (b = 3 ∧ c = 0) then 1 / t
    else if (b = 1 ∧ c = 3) ∨ (b = 3 ∧ c = 1) then Real.cos γ / Real.sin γ
    else if (b = 2 ∧ c = 3) ∨ (b = 3 ∧ c = 2) then Real.cos θ / Real.sin θ
    else 0

/-- **The closed forms are the Christoffel symbols of this metric.** -/
theorem christoffel_eq_Gam (t γ θ : ℝ) (h : Admissible t γ θ) (a b c : Idx) :
    christoffel (gi t γ θ) (dgm t γ θ) a b c = Gam t γ θ a b c := by
  have ht := h.ht
  have hc := h.hc
  have hs := h.hs
  have hsθ := h.hsθ
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp [christoffel, gi, dgm, Gam, Fin.sum_univ_four] <;> field_simp <;>
      (try rw [hsq]) <;> (try ring)
  all_goals simp

/-! ### Derivatives of the Christoffel symbols

The Riemann tensor needs `dGam m a b c = partial_m Gam^a_bc`. The four directions are done
separately because they behave differently: the chart has no dependence on the azimuth at
all, the time dependence is affine or inverse, and only the polar directions carry the
trigonometric quotients.

Here the time direction; as with the metric, each closed form is **proved** to be the
derivative, for all sixty-four components. -/

/-- The time derivatives of the connection coefficients. -/
noncomputable def dGamT (t γ θ : ℝ) : Idx → Idx → Idx → ℝ := fun a b c =>
  if a = 0 then
    if b = 1 ∧ c = 1 then (1 - Real.cos γ) / (Real.cos γ * (2 - Real.cos γ))
    else if b = 2 ∧ c = 2 then
      (1 - Real.cos γ) * Real.sin γ ^ 2 / (Real.cos γ * (2 - Real.cos γ))
    else if b = 3 ∧ c = 3 then
      (1 - Real.cos γ) * Real.sin γ ^ 2 * Real.sin θ ^ 2 / (Real.cos γ * (2 - Real.cos γ))
    else 0
  else if a = 1 then
    if (b = 0 ∧ c = 1) ∨ (b = 1 ∧ c = 0) then -(t ^ 2)⁻¹ else 0
  else if a = 2 then
    if (b = 0 ∧ c = 2) ∨ (b = 2 ∧ c = 0) then -(t ^ 2)⁻¹ else 0
  else
    if (b = 0 ∧ c = 3) ∨ (b = 3 ∧ c = 0) then -(t ^ 2)⁻¹ else 0

/-- **The closed forms are the time derivatives of the connection.** -/
theorem hasDerivAt_Gam_time (γ θ t : ℝ) (ht : t ≠ 0) (a b c : Idx) :
    HasDerivAt (fun x => Gam x γ θ a b c) (dGamT t γ θ a b c) t := by
  fin_cases a <;> fin_cases b <;> fin_cases c <;> simp [Gam, dGamT] <;>
    first
      | exact hasDerivAt_const _ _
      | exact hasDerivAt_inv ht
      | simpa using
          (((hasDerivAt_id t).mul_const (1 - Real.cos γ)).div_const
            (Real.cos γ * (2 - Real.cos γ)))
      | simpa using
          ((((hasDerivAt_id t).mul_const (1 - Real.cos γ)).mul_const
            (Real.sin γ ^ 2)).div_const (Real.cos γ * (2 - Real.cos γ)))
      | simpa using
          (((((hasDerivAt_id t).mul_const (1 - Real.cos γ)).mul_const
            (Real.sin γ ^ 2)).mul_const (Real.sin θ ^ 2)).div_const
            (Real.cos γ * (2 - Real.cos γ)))


/-! ### The angular direction

Every component that depends on the polar angle `γ` is a quotient with the **same**
denominator `cos γ (2 - cos γ)`, so a single quotient lemma serves them all; what changes
is the numerator. The closed forms below were reduced to polynomials in `cos γ` with a
symbolic-algebra check and are **proved** here, not assumed. -/

/-- The derivative of the common denominator. -/
theorem hasDerivAt_D (γ : ℝ) :
    HasDerivAt (fun x => Real.cos x * (2 - Real.cos x))
      (2 * Real.sin γ * (Real.cos γ - 1)) γ := by
  have h := (Real.hasDerivAt_cos γ).mul ((Real.hasDerivAt_cos γ).const_sub 2)
  convert h using 1; ring

/-- The quotient rule, specialised to that denominator. -/
theorem hasDerivAt_divD {f : ℝ → ℝ} {f' γ : ℝ} (hf : HasDerivAt f f' γ)
    (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => f x / (Real.cos x * (2 - Real.cos x)))
      ((f' * (Real.cos γ * (2 - Real.cos γ)) - f γ * (2 * Real.sin γ * (Real.cos γ - 1)))
        / (Real.cos γ * (2 - Real.cos γ)) ^ 2) γ :=
  hf.div (hasDerivAt_D γ) (mul_ne_zero hc (two_sub_cos_ne_zero γ))

/-- The cotangent, which Mathlib carries for `tan` but not in this form. It is used in
both angular directions, and is the only place where `sin ≠ 0` is needed. -/
theorem hasDerivAt_cot {x : ℝ} (hs : Real.sin x ≠ 0) :
    HasDerivAt (fun y => Real.cos y / Real.sin y) (-(Real.sin x ^ 2)⁻¹) x := by
  have h := (Real.hasDerivAt_cos x).div (Real.hasDerivAt_sin x) hs
  convert h using 1
  have hpy : Real.sin x ^ 2 + Real.cos x ^ 2 = 1 := Real.sin_sq_add_cos_sq x
  field_simp
  nlinarith [hpy]

private theorem dGamG_t_gg (t γ : ℝ) (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => t * (1 - Real.cos x) / (Real.cos x * (2 - Real.cos x)))
      (t * Real.sin γ * (Real.cos γ ^ 2 - 2 * Real.cos γ + 2) /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)) γ := by
  have hf : HasDerivAt (fun x => t * (1 - Real.cos x)) (t * Real.sin γ) γ := by
    have h := ((Real.hasDerivAt_cos γ).const_sub 1).const_mul t
    convert h using 1; ring
  have h := hasDerivAt_divD hf hc
  convert h using 1
  have h2 := two_sub_cos_ne_zero γ
  field_simp; ring

private theorem dGamG_t_thth (t γ : ℝ) (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => t * (1 - Real.cos x) * Real.sin x ^ 2 /
        (Real.cos x * (2 - Real.cos x)))
      (t * Real.sin γ * (Real.cos γ - 1) * (Real.cos γ ^ 3 - 3 * Real.cos γ ^ 2 - 2) /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)) γ := by
  have hf : HasDerivAt (fun x => t * (1 - Real.cos x) * Real.sin x ^ 2)
      (t * Real.sin γ * Real.sin γ ^ 2 +
        t * (1 - Real.cos γ) * (2 * Real.sin γ * Real.cos γ)) γ := by
    have h := (((Real.hasDerivAt_cos γ).const_sub 1).const_mul t).mul
      ((Real.hasDerivAt_sin γ).pow 2)
    convert h using 1
    simp only [Pi.pow_apply]; ring
  have h := hasDerivAt_divD hf hc
  convert h using 1
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  field_simp
  rw [hsq]; ring

private theorem dGamG_t_phph (t θ γ : ℝ) (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => t * (1 - Real.cos x) * Real.sin x ^ 2 * Real.sin θ ^ 2 /
        (Real.cos x * (2 - Real.cos x)))
      (t * Real.sin γ * (Real.cos γ - 1) * (Real.cos γ ^ 3 - 3 * Real.cos γ ^ 2 - 2) *
        Real.sin θ ^ 2 / (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)) γ := by
  have hf : HasDerivAt (fun x => t * (1 - Real.cos x) * Real.sin x ^ 2 * Real.sin θ ^ 2)
      ((t * Real.sin γ * Real.sin γ ^ 2 +
        t * (1 - Real.cos γ) * (2 * Real.sin γ * Real.cos γ)) * Real.sin θ ^ 2) γ := by
    have h := ((((Real.hasDerivAt_cos γ).const_sub 1).const_mul t).mul
      ((Real.hasDerivAt_sin γ).pow 2)).mul_const (Real.sin θ ^ 2)
    convert h using 1
    simp only [Pi.pow_apply]; ring
  have h := hasDerivAt_divD hf hc
  convert h using 1
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  field_simp
  rw [hsq]; ring

private theorem dGamG_g_gg (γ : ℝ) (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => Real.sin x * (Real.cos x - 1) / (Real.cos x * (2 - Real.cos x)))
      ((Real.cos γ - 1) * (Real.cos γ ^ 2 + 2) /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)) γ := by
  have hf : HasDerivAt (fun x => Real.sin x * (Real.cos x - 1))
      (Real.cos γ * (Real.cos γ - 1) + Real.sin γ * -Real.sin γ) γ := by
    have h := (Real.hasDerivAt_sin γ).mul ((Real.hasDerivAt_cos γ).sub_const 1)
    convert h using 1
  have h := hasDerivAt_divD hf hc
  convert h using 1
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  field_simp
  rw [hsq]; ring

/-- The inner polynomial `cos²γ - cos γ + 1` and its derivative, shared by the last two. -/
private theorem hasDerivAt_inner (γ : ℝ) :
    HasDerivAt (fun x => Real.cos x ^ 2 - Real.cos x + 1)
      (2 * Real.cos γ * -Real.sin γ - -Real.sin γ) γ := by
  have h := (((Real.hasDerivAt_cos γ).pow 2).sub (Real.hasDerivAt_cos γ)).add_const 1
  convert h using 1; ring

private theorem dGamG_g_thth (γ : ℝ) (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => -(Real.sin x * (Real.cos x ^ 2 - Real.cos x + 1)) /
        (Real.cos x * (2 - Real.cos x)))
      ((Real.cos γ ^ 5 - 4 * Real.cos γ ^ 4 + Real.cos γ ^ 3 + Real.cos γ ^ 2 +
          2 * Real.cos γ - 2) / (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)) γ := by
  have hf : HasDerivAt (fun x => -(Real.sin x * (Real.cos x ^ 2 - Real.cos x + 1)))
      (-(Real.cos γ * (Real.cos γ ^ 2 - Real.cos γ + 1) +
        Real.sin γ * (2 * Real.cos γ * -Real.sin γ - -Real.sin γ))) γ :=
    ((Real.hasDerivAt_sin γ).mul (hasDerivAt_inner γ)).neg
  have h := hasDerivAt_divD hf hc
  convert h using 1
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  field_simp
  rw [hsq]; ring

private theorem dGamG_g_phph (θ γ : ℝ) (hc : Real.cos γ ≠ 0) :
    HasDerivAt (fun x => -(Real.sin x * (Real.cos x ^ 2 - Real.cos x + 1) *
        Real.sin θ ^ 2) / (Real.cos x * (2 - Real.cos x)))
      ((Real.cos γ ^ 5 - 4 * Real.cos γ ^ 4 + Real.cos γ ^ 3 + Real.cos γ ^ 2 +
          2 * Real.cos γ - 2) * Real.sin θ ^ 2 /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)) γ := by
  have hf : HasDerivAt
      (fun x => -(Real.sin x * (Real.cos x ^ 2 - Real.cos x + 1) * Real.sin θ ^ 2))
      (-((Real.cos γ * (Real.cos γ ^ 2 - Real.cos γ + 1) +
        Real.sin γ * (2 * Real.cos γ * -Real.sin γ - -Real.sin γ)) * Real.sin θ ^ 2)) γ :=
    (((Real.hasDerivAt_sin γ).mul (hasDerivAt_inner γ)).mul_const (Real.sin θ ^ 2)).neg
  have h := hasDerivAt_divD hf hc
  convert h using 1
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  field_simp
  rw [hsq]; ring

/-- The derivatives of the connection in the polar direction `γ`. -/
noncomputable def dGamG (t γ θ : ℝ) : Idx → Idx → Idx → ℝ := fun a b c =>
  if a = 0 then
    if b = 1 ∧ c = 1 then
      t * Real.sin γ * (Real.cos γ ^ 2 - 2 * Real.cos γ + 2) /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
    else if b = 2 ∧ c = 2 then
      t * Real.sin γ * (Real.cos γ - 1) * (Real.cos γ ^ 3 - 3 * Real.cos γ ^ 2 - 2) /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
    else if b = 3 ∧ c = 3 then
      t * Real.sin γ * (Real.cos γ - 1) * (Real.cos γ ^ 3 - 3 * Real.cos γ ^ 2 - 2) *
        Real.sin θ ^ 2 / (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
    else 0
  else if a = 1 then
    if b = 1 ∧ c = 1 then
      (Real.cos γ - 1) * (Real.cos γ ^ 2 + 2) /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
    else if b = 2 ∧ c = 2 then
      (Real.cos γ ^ 5 - 4 * Real.cos γ ^ 4 + Real.cos γ ^ 3 + Real.cos γ ^ 2 +
        2 * Real.cos γ - 2) / (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
    else if b = 3 ∧ c = 3 then
      (Real.cos γ ^ 5 - 4 * Real.cos γ ^ 4 + Real.cos γ ^ 3 + Real.cos γ ^ 2 +
        2 * Real.cos γ - 2) * Real.sin θ ^ 2 /
        (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
    else 0
  else if a = 2 then
    if (b = 1 ∧ c = 2) ∨ (b = 2 ∧ c = 1) then -(Real.sin γ ^ 2)⁻¹ else 0
  else
    if (b = 1 ∧ c = 3) ∨ (b = 3 ∧ c = 1) then -(Real.sin γ ^ 2)⁻¹ else 0

/-- **The closed forms are the polar derivatives of the connection.** -/
theorem hasDerivAt_Gam_angle (t θ γ : ℝ) (hc : Real.cos γ ≠ 0) (hs : Real.sin γ ≠ 0)
    (a b c : Idx) :
    HasDerivAt (fun x => Gam t x θ a b c) (dGamG t γ θ a b c) γ := by
  fin_cases a <;> fin_cases b <;> fin_cases c <;> simp [Gam, dGamG] <;>
    first
      | exact hasDerivAt_const _ _
      | exact hasDerivAt_cot hs
      | exact dGamG_t_gg t γ hc
      | exact dGamG_t_thth t γ hc
      | exact dGamG_t_phph t θ γ hc
      | exact dGamG_g_gg γ hc
      | exact dGamG_g_thth γ hc
      | exact dGamG_g_phph θ γ hc
  all_goals simp

/-! ### The azimuthal direction

The chart does not depend on the azimuth at all, so every component is constant in it. -/

/-- **The connection is azimuth independent.** -/
theorem hasDerivAt_Gam_azimuth (t γ θ φ : ℝ) (a b c : Idx) :
    HasDerivAt (fun _ : ℝ => Gam t γ θ a b c) 0 φ :=
  hasDerivAt_const _ _

/-! ### The direction of `θ` -/

/-- The derivatives of the connection in the direction of `θ`. -/
noncomputable def dGamH (t γ θ : ℝ) : Idx → Idx → Idx → ℝ := fun a b c =>
  if a = 0 then
    if b = 3 ∧ c = 3 then
      t * (1 - Real.cos γ) * Real.sin γ ^ 2 * (2 * Real.sin θ * Real.cos θ) /
        (Real.cos γ * (2 - Real.cos γ))
    else 0
  else if a = 1 then
    if b = 3 ∧ c = 3 then
      -(Real.sin γ * (Real.cos γ ^ 2 - Real.cos γ + 1) * (2 * Real.sin θ * Real.cos θ)) /
        (Real.cos γ * (2 - Real.cos γ))
    else 0
  else if a = 2 then
    if b = 3 ∧ c = 3 then -(Real.cos θ * Real.cos θ - Real.sin θ * Real.sin θ) else 0
  else
    if (b = 2 ∧ c = 3) ∨ (b = 3 ∧ c = 2) then -(Real.sin θ ^ 2)⁻¹ else 0

/-- **The closed forms are the `θ` derivatives of the connection.** -/
theorem hasDerivAt_Gam_polar (t γ θ : ℝ) (hsθ : Real.sin θ ≠ 0) (a b c : Idx) :
    HasDerivAt (fun x => Gam t γ x a b c) (dGamH t γ θ a b c) θ := by
  fin_cases a <;> fin_cases b <;> fin_cases c <;> simp [Gam, dGamH] <;>
    first
      | exact hasDerivAt_const _ _
      | simpa using ((Real.hasDerivAt_sin θ).mul (Real.hasDerivAt_cos θ)).neg
      | exact hasDerivAt_cot hsθ
      | simpa using
          ((((Real.hasDerivAt_sin θ).pow 2).const_mul
            (t * (1 - Real.cos γ) * Real.sin γ ^ 2)).div_const
            (Real.cos γ * (2 - Real.cos γ)))
      | simpa using
          (((((Real.hasDerivAt_sin θ).pow 2).const_mul
            (Real.sin γ * (Real.cos γ ^ 2 - Real.cos γ + 1))).neg).div_const
            (Real.cos γ * (2 - Real.cos γ)))
  all_goals simp

/-! ### The four directions together

`dGam m a b c = ∂_m Γ^a_bc`, which is what `riemannUp` consumes. -/

/-- The full derivative array of the connection. -/
noncomputable def dGam (t γ θ : ℝ) : Idx → Idx → Idx → Idx → ℝ := fun m a b c =>
  if m = 0 then dGamT t γ θ a b c
  else if m = 1 then dGamG t γ θ a b c
  else if m = 2 then dGamH t γ θ a b c
  else 0

end AccelerationTheorem.Hypercone
