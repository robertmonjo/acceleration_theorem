/-
The curvature of the reconstruction, assembled from the pieces proved in
`HyperconeChart.lean` through the definitions of `Curvature.lean`.

This module closes the bridge to Appendix A.2. Everything below is computed from the
metric: the connection was proved to be the Christoffel array of `gm`, its four
directional derivatives were proved to be `dGam`, and from here on nothing is assumed at
all. The target is the manuscript's Weyl component,

    C_{t gamma t gamma} = sin^2 gamma / (3 cos gamma (2 - cos gamma)) ,

which is **positive** on the admissible chart, since `cos gamma > 1/2` there, and is
independent of `t`.

Two by-products settle open questions in the manuscript:

* `scal_at_observer`: the scalar curvature at the observer is `-6/t^2`, which is
  Appendix B.2's `R(t,0) = -6k/t^2` at `k = 1`. B.2 is therefore in the convention used
  here, which is the standard one.
* `weyl_tgtg_pos`: the sign of the Weyl component is **positive**, whereas Appendix A.2
  writes `C_{trtr} < 0`. A.2 is the statement that has to move.

`Ric_{tt} = 0` for this metric, so that component cannot be used as the convention
discriminator here; the discriminating theorem `ricci_decides` in `Curvature.lean` is a
statement about nonvanishing components.
-/
import AccelerationTheorem.HyperconeChart

namespace AccelerationTheorem.Hypercone

open AccelerationTheorem.Curvature

/-! ### The curvature tensors of the chart -/

/-- `R^a_{bcd}` of the reconstruction. -/
noncomputable def Riem (t γ θ : ℝ) : Idx → Idx → Idx → Idx → ℝ :=
  riemannUp (Gam t γ θ) (dGam t γ θ)

/-- `Ric_{bd}` of the reconstruction. -/
noncomputable def Ric (t γ θ : ℝ) : Idx → Idx → ℝ := ricci (Riem t γ θ)

/-- The scalar curvature. -/
noncomputable def Scal (t γ θ : ℝ) : ℝ := scal (gi t γ θ) (Ric t γ θ)

/-- `R_{abcd}` of the reconstruction. -/
noncomputable def Rdn (t γ θ : ℝ) : Idx → Idx → Idx → Idx → ℝ :=
  riemannDown (gm t γ θ) (Riem t γ θ)

/-- `C_{abcd}` of the reconstruction. -/
noncomputable def Cw (t γ θ : ℝ) : Idx → Idx → Idx → Idx → ℝ :=
  weyl (gm t γ θ) (Rdn t γ θ) (Ric t γ θ) (Scal t γ θ)

/-! ### The Ricci tensor in closed form -/

/-- The closed form of `Ric_{bd}`: three nonzero components, all independent of `t`. -/
noncomputable def RicC (t γ θ : ℝ) : Idx → Idx → ℝ := fun b d =>
  if b = 1 ∧ d = 1 then 2 / (Real.cos γ * (2 - Real.cos γ))
  else if b = 2 ∧ d = 2 then
    -(Real.sin γ ^ 2 * (Real.cos γ ^ 2 - 4 * Real.cos γ + 1)) /
      (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
  else if b = 3 ∧ d = 3 then
    -(Real.sin γ ^ 2 * (Real.cos γ ^ 2 - 4 * Real.cos γ + 1) * Real.sin θ ^ 2) /
      (Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2)
  else 0

/-- **The closed form is the Ricci tensor.** All sixteen components. -/
theorem ricci_eq_RicC (t γ θ : ℝ) (h : Admissible t γ θ) (b d : Idx) :
    Ric t γ θ b d = RicC t γ θ b d := by
  have ht := h.ht
  have hc := h.hc
  have hs := h.hs
  have hsθ := h.hsθ
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  have hsqθ : Real.cos θ ^ 2 = 1 - Real.sin θ ^ 2 := by
    have := Real.sin_sq_add_cos_sq θ; linarith
  fin_cases b <;> fin_cases d <;>
    simp [Ric, Riem, RicC, ricci, riemannUp, Fin.sum_univ_four, Gam, dGam, dGamT, dGamG,
      dGamH] <;> field_simp <;> (try rw [hsq]) <;> (try rw [hsqθ]) <;> (try ring)
  all_goals simp

/-- `Ric_{tt}` vanishes for this metric, which is why it cannot serve as the convention
discriminator in this chart. -/
theorem ricci_tt_zero (t γ θ : ℝ) (h : Admissible t γ θ) : Ric t γ θ 0 0 = 0 := by
  rw [ricci_eq_RicC t γ θ h]; simp [RicC]

/-! ### The scalar curvature -/

/-- The scalar curvature in closed form. -/
theorem scal_eq (t γ θ : ℝ) (h : Admissible t γ θ) :
    Scal t γ θ = 2 * (Real.cos γ ^ 2 - 6 * Real.cos γ + 2) /
      (t ^ 2 * Real.cos γ ^ 2 * (2 - Real.cos γ) ^ 2) := by
  have ht := h.ht
  have hc := h.hc
  have hs := h.hs
  have hsθ := h.hsθ
  have h2 := two_sub_cos_ne_zero γ
  simp [Scal, scal, Fin.sum_univ_four, ricci_eq_RicC t γ θ h, RicC, gi]
  field_simp
  ring

/-- **At the observer the scalar curvature is `-6/t²`**, which is Appendix B.2's
`R(t,0) = -6k/t²` at `k = 1`. -/
theorem scal_at_observer (t : ℝ) (ht : t ≠ 0) :
    2 * (Real.cos 0 ^ 2 - 6 * Real.cos 0 + 2) /
      (t ^ 2 * Real.cos 0 ^ 2 * (2 - Real.cos 0) ^ 2) = -6 / t ^ 2 := by
  simp
  field_simp
  ring

/-! ### The Weyl component -/

/-- The all-lower Riemann component in the plane of the observer's line of sight
vanishes. Every term of the sum does. -/
theorem rdn_tgtg_zero (t γ θ : ℝ) (h : Admissible t γ θ) : Rdn t γ θ 0 1 0 1 = 0 := by
  have ht := h.ht
  have hc := h.hc
  have hs := h.hs
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  simp [Rdn, Riem, riemannDown, riemannUp, Fin.sum_univ_four, Gam, dGam, dGamT, dGamG,
    dGamH, gm]
  field_simp
  ring

/-- **The Weyl component of the manuscript.**

`C_{t gamma t gamma} = sin²γ / (3 cos γ (2 - cos γ))`, computed from the metric with no
step assumed. -/
theorem weyl_tgtg (t γ θ : ℝ) (h : Admissible t γ θ) :
    Cw t γ θ 0 1 0 1 = Real.sin γ ^ 2 / (3 * (Real.cos γ * (2 - Real.cos γ))) := by
  have ht := h.ht
  have hc := h.hc
  have h2 := two_sub_cos_ne_zero γ
  have hsq : Real.sin γ ^ 2 = 1 - Real.cos γ ^ 2 := by
    have := Real.sin_sq_add_cos_sq γ; linarith
  simp [Cw, weyl, rdn_tgtg_zero t γ θ h, ricci_eq_RicC t γ θ h, RicC, scal_eq t γ θ h, gm]
  field_simp
  rw [hsq]; ring

/-- **It is positive wherever the chart is admissible and the observer is not at the
origin of the line of sight**, since `cos γ (2 - cos γ) > 0` whenever `cos γ > 0`. This is
the sign Appendix A.2 has to be brought into line with. -/
theorem weyl_tgtg_pos (t γ θ : ℝ) (h : Admissible t γ θ) (hcp : 0 < Real.cos γ) :
    0 < Cw t γ θ 0 1 0 1 := by
  rw [weyl_tgtg t γ θ h]
  have hs : Real.sin γ ≠ 0 := h.hs
  have hnum : 0 < Real.sin γ ^ 2 := by positivity
  have hden : 0 < 3 * (Real.cos γ * (2 - Real.cos γ)) := by
    have := two_sub_cos_pos γ
    positivity
  exact div_pos hnum hden

/-- **The Weyl component does not depend on `t`.** The chart was chosen for this: the
conformal obstruction is a function of the line of sight alone. -/
theorem weyl_tgtg_time_independent (t₁ t₂ γ θ : ℝ) (h₁ : Admissible t₁ γ θ)
    (h₂ : Admissible t₂ γ θ) : Cw t₁ γ θ 0 1 0 1 = Cw t₂ γ θ 0 1 0 1 := by
  rw [weyl_tgtg t₁ γ θ h₁, weyl_tgtg t₂ γ θ h₂]

end AccelerationTheorem.Hypercone
