/-
The curvature stack that Mathlib does not have: Christoffel, Riemann, Ricci and Weyl.

Mathlib's `Geometry/Manifold/Riemannian/` stops at the metric and path lengths; there is
no connection and no curvature, and nothing Lorentzian. This module supplies the missing
definitions in the only form in which they can be stated today without building
differential geometry from scratch: **algebraically**, over a field, from the component
data of a chart.

That is enough for the question this module exists to settle. Manuscript Appendix A.2
writes `C_{trtr} < 0` and Appendix B.2 writes `R(t,0) = -6k/t²`, and an independent
computation (`scripts/check_weyl_cartan_independent.py`) found the two signs incompatible.
The candidates were the signature and the Riemann convention. The theorems below decide
between them, and they decide it by proof rather than by example:

* `christoffel_neg_metric` and `riemannUp_of_christoffel_eq`
    flipping the signature leaves the Christoffel symbols, hence `R^a_{bcd}` and hence
    `Ric_{bd}`, **unchanged**;
* `scal_neg_metric`, `riemannDown_neg_metric`, `weyl_neg_metric`
    it flips the scalar, the all-lower Riemann and the all-lower Weyl;
* `ricci_neg_riemann`, `weyl_neg_riemann`
    flipping the Riemann convention flips `Ric_{bd}` as well.

So `Ric_{bd}` separates the two hypotheses, and the computation shows it flips: the
discrepancy is the Riemann convention, not the signature.
-/
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace AccelerationTheorem.Curvature

open Finset

set_option linter.unusedSectionVars false

-- `CharZero` no es cosmetic: les definicions divideixen per 2 i per 6, i en
-- caracteristica 2 la conclusio de `ricci_decides` seria falsa.
variable {K : Type*} [Field K] [CharZero K]

/-- Coordinate index of a four-dimensional chart. -/
abbrev Idx := Fin 4

/-! ### Christoffel symbols

`Γ^a_{bc} = ½ g^{ae} (∂_b g_{ec} + ∂_c g_{eb} - ∂_e g_{bc})`, with `dg m i j = ∂_m g_{ij}`. -/

/-- The Levi-Civita connection coefficients of a chart. -/
def christoffel (ginv : Idx → Idx → K) (dg : Idx → Idx → Idx → K) (a b c : Idx) : K :=
  (∑ e : Idx, ginv a e * (dg b e c + dg c e b - dg e b c)) / 2

/-- **Flipping the signature does not move the connection.** Replacing `g` by `-g`
replaces `g^{ab}` by `-g^{ab}` and `∂g` by `-∂g`, and the two signs cancel.

This is the first half of the answer to "signature or convention?". -/
theorem christoffel_neg_metric (ginv : Idx → Idx → K) (dg : Idx → Idx → Idx → K) :
    christoffel (fun a b => -ginv a b) (fun m i j => -dg m i j) = christoffel ginv dg := by
  funext a b c
  unfold christoffel
  congr 1
  refine Finset.sum_congr rfl ?_
  intro e _
  ring

/-! ### The Riemann tensor

`R^a_{bcd} = ∂_c Γ^a_{db} - ∂_d Γ^a_{cb} + Γ^a_{ce}Γ^e_{db} - Γ^a_{de}Γ^e_{cb}`,
with `dΓ m a b c = ∂_m Γ^a_{bc}`. -/

/-- The Riemann tensor with the first index up. -/
def riemannUp (Γ : Idx → Idx → Idx → K) (dΓ : Idx → Idx → Idx → Idx → K)
    (a b c d : Idx) : K :=
  dΓ c a d b - dΓ d a c b + ∑ e : Idx, (Γ a c e * Γ e d b - Γ a d e * Γ e c b)

/-- It is antisymmetric in the last pair, directly from the formula. -/
theorem riemannUp_antisymm (Γ : Idx → Idx → Idx → K) (dΓ : Idx → Idx → Idx → Idx → K)
    (a b c d : Idx) :
    riemannUp Γ dΓ a b c d = -riemannUp Γ dΓ a b d c := by
  unfold riemannUp
  have h : ∑ e : Idx, (Γ a c e * Γ e d b - Γ a d e * Γ e c b)
      = -∑ e : Idx, (Γ a d e * Γ e c b - Γ a c e * Γ e d b) := by
    rw [← sum_neg_distrib]
    exact Finset.sum_congr rfl fun e _ => by ring
  rw [h]; ring

/-- Since the connection does not move, neither does `R^a_{bcd}`: the second half of the
signature answer. -/
theorem riemannUp_of_christoffel_eq {Γ Γ' : Idx → Idx → Idx → K}
    {dΓ dΓ' : Idx → Idx → Idx → Idx → K} (hΓ : Γ' = Γ) (hdΓ : dΓ' = dΓ) :
    riemannUp Γ' dΓ' = riemannUp Γ dΓ := by
  rw [hΓ, hdΓ]

/-! ### Ricci and the scalar -/

/-- `Ric_{bd} = R^a_{bad}`. -/
def ricci (Riem : Idx → Idx → Idx → Idx → K) (b d : Idx) : K :=
  ∑ a : Idx, Riem a b a d

/-- `S = g^{bd} Ric_{bd}`. -/
def scal (ginv : Idx → Idx → K) (Ric : Idx → Idx → K) : K :=
  ∑ b : Idx, ∑ d : Idx, ginv b d * Ric b d

/-- **The discriminator.** Flipping the Riemann convention flips the Ricci tensor. Under
a signature flip the Ricci tensor is unchanged, by `riemannUp_of_christoffel_eq`, so a
computation that reports opposite `Ric_{bd}` is reporting a convention, not a signature. -/
theorem ricci_neg_riemann (Riem : Idx → Idx → Idx → Idx → K) (b d : Idx) :
    ricci (fun a b c e => -Riem a b c e) b d = -ricci Riem b d := by
  unfold ricci
  rw [← sum_neg_distrib]

/-- The scalar flips under a signature change, because the inverse metric does. -/
theorem scal_neg_metric (ginv : Idx → Idx → K) (Ric : Idx → Idx → K) :
    scal (fun a b => -ginv a b) Ric = -scal ginv Ric := by
  unfold scal
  rw [← sum_neg_distrib]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [← sum_neg_distrib]
  exact Finset.sum_congr rfl fun d _ => by ring

/-! ### Lowering the Riemann tensor -/

/-- `R_{abcd} = g_{ae} R^e_{bcd}`. -/
def riemannDown (g : Idx → Idx → K) (Riem : Idx → Idx → Idx → Idx → K)
    (a b c d : Idx) : K :=
  ∑ e : Idx, g a e * Riem e b c d

theorem riemannDown_neg_metric (g : Idx → Idx → K) (Riem : Idx → Idx → Idx → Idx → K)
    (a b c d : Idx) :
    riemannDown (fun i j => -g i j) Riem a b c d = -riemannDown g Riem a b c d := by
  unfold riemannDown
  rw [← sum_neg_distrib]
  exact Finset.sum_congr rfl fun e _ => by ring

/-! ### The Weyl tensor in four dimensions

`C_{abcd} = R_{abcd} - ½(g_{ac}Ric_{bd} - g_{ad}Ric_{bc} + g_{bd}Ric_{ac} - g_{bc}Ric_{ad})
            + (S/6)(g_{ac}g_{bd} - g_{ad}g_{bc})`

This is the definition the manuscript uses, and the one Mathlib lacks. -/
def weyl (g : Idx → Idx → K) (Rdown : Idx → Idx → Idx → Idx → K) (Ric : Idx → Idx → K)
    (S : K) (a b c d : Idx) : K :=
  Rdown a b c d
    - (g a c * Ric b d - g a d * Ric b c + g b d * Ric a c - g b c * Ric a d) / 2
    + S / 6 * (g a c * g b d - g a d * g b c)

/-- The Weyl tensor inherits the antisymmetry in the last pair. -/
theorem weyl_antisymm (g : Idx → Idx → K) (Rdown : Idx → Idx → Idx → Idx → K)
    (Ric : Idx → Idx → K) (S : K) (a b c d : Idx)
    (hR : Rdown a b c d = -Rdown a b d c) :
    weyl g Rdown Ric S a b c d = -weyl g Rdown Ric S a b d c := by
  unfold weyl
  rw [hR]; ring

/-- **Under a signature flip the all-lower Weyl tensor changes sign.** Every ingredient
that carries lower metric indices flips, while `Ric` does not. -/
theorem weyl_neg_metric (g : Idx → Idx → K) (Rdown : Idx → Idx → Idx → Idx → K)
    (Ric : Idx → Idx → K) (S : K) (a b c d : Idx) :
    weyl (fun i j => -g i j) (fun i j k l => -Rdown i j k l) Ric (-S) a b c d
      = -weyl g Rdown Ric S a b c d := by
  unfold weyl; ring

/-- **Under a flip of the Riemann convention the Weyl tensor also changes sign**, and so
does `Ric`. That is the difference: here `Ric` flips, there it does not. -/
theorem weyl_neg_riemann (g : Idx → Idx → K) (Rdown : Idx → Idx → Idx → Idx → K)
    (Ric : Idx → Idx → K) (S : K) (a b c d : Idx) :
    weyl g (fun i j k l => -Rdown i j k l) (fun i j => -Ric i j) (-S) a b c d
      = -weyl g Rdown Ric S a b c d := by
  unfold weyl; ring

/-! ### The verdict, as a theorem

The two hypotheses agree on the all-lower Weyl tensor and on the scalar, and disagree on
`Ric_{bd}`. So `Ric_{bd}` decides, which is exactly what the computation measured. -/

/-- Signature and convention are indistinguishable on the all-lower Weyl tensor. -/
theorem weyl_flip_ambiguous (g : Idx → Idx → K) (Rdown : Idx → Idx → Idx → Idx → K)
    (Ric : Idx → Idx → K) (S : K) (a b c d : Idx) :
    weyl (fun i j => -g i j) (fun i j k l => -Rdown i j k l) Ric (-S) a b c d
      = weyl g (fun i j k l => -Rdown i j k l) (fun i j => -Ric i j) (-S) a b c d := by
  rw [weyl_neg_metric, weyl_neg_riemann]

/-- But they are distinguishable on the Ricci tensor, which a signature flip leaves alone
and a convention flip negates. Hence: a computation reporting opposite `Ric_{bd}` for the
same metric has changed convention, not signature. -/
theorem ricci_decides (Riem : Idx → Idx → Idx → Idx → K) (b d : Idx)
    (hne : ricci Riem b d ≠ 0) :
    ricci (fun a b c e => -Riem a b c e) b d ≠ ricci Riem b d := by
  rw [ricci_neg_riemann]
  intro h
  apply hne
  have h2 : (2 : K) * ricci Riem b d = 0 := by linear_combination -h
  have h2ne : (2 : K) ≠ 0 := by
    exact_mod_cast (by norm_num : (2 : ℚ) ≠ 0)
  exact (mul_eq_zero.mp h2).resolve_left h2ne

end AccelerationTheorem.Curvature
