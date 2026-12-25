/-
The two main theorems, assembled.

Manuscript: `prop:shift` (`eq:generalshift`) and `thm:generalform` (`eq:qappneg`), together
with the parts of `lem:jet`, `prop:densities`, `cor:bridge` and `cor:irregular` that use the
base two-jet.

The pieces they rest on are proved in the other modules. What cannot be proved in Lean
today is the Lorentzian geometry: Mathlib has no globally hyperbolic spacetimes, no
Cauchy hypersurfaces, no Weyl tensor and no ADM decomposition. Those inputs therefore
appear as named fields of the structure below, and the theorems say exactly what follows
from them and from the proved algebra.

Reading the structure is the honest way to see the division of labour: every field is
something the manuscript establishes by geometry, and every theorem below is something
Lean checks.
-/
import AccelerationTheorem.JetLemma
import AccelerationTheorem.ProjectionFactor
import AccelerationTheorem.Densities
import Mathlib.Tactic.Linarith

namespace AccelerationTheorem

/-- What an observer's reconstruction supplies, once the geometry has been done.

The first two fields are the base two-jet, which Appendix `app:basejet` computes from the
cone; the next two are the jet of the radial identification; the last is the sign that
`prop:sign` derives from the projection factor. -/
structure Reconstruction where
  /-- Quadratic coefficient of the base distance series. -/
  B2 : ℝ
  /-- Cubic coefficient of the base distance series. -/
  B3 : ℝ
  /-- First jet coefficient of the identification. -/
  c1 : ℝ
  /-- Second jet coefficient of the identification. -/
  c2 : ℝ
  /-- Manuscript `eq:signineq`: a monotone projection factor gives `c₁ ≥ 0`. -/
  c1_nonneg : 0 ≤ c1

namespace Reconstruction

variable (R : Reconstruction)

/-- The deceleration the observer infers. -/
noncomputable def qApp : ℝ := qOf (A2Of R.B2 R.c1)

/-- The jerk the observer infers. -/
noncomputable def jApp : ℝ := jOf (A2Of R.B2 R.c1) (A3Of R.B2 R.B3 R.c1 R.c2)

/-- The deceleration of the base. -/
noncomputable def qBase : ℝ := qOf R.B2

/-- The jerk of the base. -/
noncomputable def jBase : ℝ := jOf R.B2 R.B3

/-! ### The general form -/

/-- **Manuscript `eq:generalshift`.** A projection can only lower the deceleration an
observer infers. No property of the base is used. -/
theorem qApp_le_qBase : R.qApp ≤ R.qBase :=
  AccelerationTheorem.qApp_le_qBase R.B2 R.c1_nonneg

/-- The shift is exactly `-2c₁`, affine in the base and with no cross term. -/
theorem qApp_shift : R.qApp - R.qBase = -2 * R.c1 :=
  AccelerationTheorem.qApp_affine_in_base R.B2 R.c1

/-- And the jerk shift, manuscript `eq:jetgeneral`. -/
theorem jApp_shift :
    R.jApp = R.jBase - 2 * R.c1 - 6 * R.c1 * R.qBase + 12 * R.c1 ^ 2 - 6 * R.c2 :=
  AccelerationTheorem.jApp_eq R.B2 R.B3 R.c1 R.c2

/-! ### The homogeneous form

The cone contributes two numbers. With the arc base of the manuscript they are
`q_base = 0` and `j_base = 2`, for every `k` (`eq:basejets`); with them the inferred
deceleration is not merely lowered but negative as soon as `c₁ > 0`. The optical
alternative `D_M` has the same `q_base = 0` and `j_base = k - 1`; the results that use only
`hq` hold for both. -/

variable (hq : R.qBase = 0) (hj : R.jBase = 2)

include hq in
/-- **Manuscript `lem:jet`, first boxed equation**, which is `eq:qappneg`. -/
theorem qApp_eq_neg_two_c1 : R.qApp = -2 * R.c1 :=
  AccelerationTheorem.qApp_at_base hq R.c1

include hq in
/-- With the baseline at zero, the observer never infers deceleration. -/
theorem qApp_nonpos : R.qApp ≤ 0 :=
  AccelerationTheorem.qApp_nonpos hq R.c1_nonneg

include hq in
/-- And infers acceleration as soon as the projection factor grows at the observer. -/
theorem qApp_neg (hc : 0 < R.c1) : R.qApp < 0 :=
  AccelerationTheorem.qApp_neg hq hc

include hq hj in
/-- **Manuscript `lem:jet`, second boxed equation**, with the arc base. -/
theorem jApp_eq : R.jApp = 2 - 2 * R.c1 + 12 * R.c1 ^ 2 - 6 * R.c2 :=
  AccelerationTheorem.jApp_arc hq hj R.c1 R.c2

include hq in
/-- **Manuscript `lem:jet`, the inversion: the jet is observable.** -/
theorem c1_observable {q0 : ℝ} (h : R.qApp = q0) : R.c1 = -q0 / 2 :=
  AccelerationTheorem.c1_of_q0 hq R.c1 q0 h

include hq hj in
/-- And then the second coefficient too. -/
theorem c2_observable {j0 : ℝ} (h : R.jApp = j0) :
    R.c2 = (2 - 2 * R.c1 + 12 * R.c1 ^ 2 - j0) / 6 :=
  AccelerationTheorem.c2_of_j0 hq hj R.c1 R.c2 j0 h

include hj in
/-- **Manuscript `prop:densities`, the attributed densities.** Second-order matching to a
flat comparator determines the pair, and with the arc base the values are those of
`eq:densities`: `Ω_m = 4c₂ - 8c₁²` and `Ω_r = 6c₁² - c₁ + 1/2 - 3c₂`, for every `k`. -/
theorem densities {Om Or : ℝ}
    (h1 : hCompCoeff1 Om Or = hAppCoeff1 R.c1)
    (h2 : hCompCoeff2 Om Or = hAppCoeff2 R.jBase R.c1 R.c2) :
    Om = 4 * R.c2 - 8 * R.c1 ^ 2 ∧
    Or = 6 * R.c1 ^ 2 - R.c1 + 1 / 2 - 3 * R.c2 := by
  rw [hj] at h2
  obtain ⟨hm, hr⟩ := densities_unique h1 h2
  exact ⟨hm.trans (OmegaM_arc R.c1 R.c2), hr.trans (OmegaR_arc R.c1 R.c2)⟩

include hq in
/-- **Manuscript `cor:bridge`.** With no radiation sector the matter density is fixed by
the inferred deceleration alone, whatever the base jerk. -/
theorem OmegaM_from_qApp (hloc : R.c2 = locus R.jBase R.c1) :
    OmegaM R.jBase R.c1 R.c2 = 2 / 3 * (1 + R.qApp) := by
  rw [hloc, OmegaM_on_locus, qApp_eq_neg_two_c1 R hq]

include hq in
/-- **Manuscript `cor:bridge`**, the jerk: on the radiation-free locus the inferred jerk is
`1`, for every `k` and in either base. -/
theorem jApp_on_locus_eq_one (hloc : R.c2 = locus R.jBase R.c1) : R.jApp = 1 := by
  rw [jApp_shift R, hq, hloc]
  linear_combination AccelerationTheorem.jApp_on_locus R.jBase R.c1

end Reconstruction

/-! ### Tolerance to irregularity

Manuscript `cor:irregular`: because the shift is affine in the base with no cross term, a
departure from homogeneity enters additively and cannot cancel the projection. -/

/-- If the base deceleration is small compared with the projection, the observer still
infers acceleration. Manuscript: `q_app ≤ q_base - α` whenever `c₁ ≥ α/2`. -/
theorem qApp_neg_of_small_base {R : Reconstruction} {α : ℝ}
    (hc : α / 2 ≤ R.c1) (hbase : |R.qBase| < α) : R.qApp < 0 := by
  have hshift := R.qApp_shift
  have h1 : R.qBase < α := (abs_lt.mp hbase).2
  linarith

end AccelerationTheorem
