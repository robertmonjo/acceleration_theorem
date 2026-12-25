/-
The densities a flat comparator attributes, and the radiation-free bridge.

Manuscript: `prop:densities` (`eq:densities`) and `cor:bridge` (`eq:locus`,
`eq:prediction`), with the expansion of Appendix `app:densities`.

Second-order matching of the inferred Hubble function to the comparator is a pair of
equations in `(Ω_m, Ω_r)`. Both directions are proved here: the stated pair solves the
system, and it is the only pair that does. The quadratic terms of the second equation
cancel against the square of the first, which is why the solution is unique.

Everything is stated for a base with `q_base = 0` and an arbitrary base jerk `jb`. The
manuscript's base is the comoving arc `d`, with `jb = 2`; the `_arc` results give the
formulas of `eq:densities` and `eq:locus`, which then do not depend on `k`. The `_optical`
results give them for the alternative base `D_M`, with `jb = k - 1`.
-/
import AccelerationTheorem.JetLemma
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace AccelerationTheorem

/-! ### The two matching equations -/

/-- Coefficient of `z` in `H_app/H₀`. Manuscript, Appendix `app:densities`. -/
noncomputable def hAppCoeff1 (c1 : ℝ) : ℝ := 1 - 2 * c1

/-- Coefficient of `z²` in `H_app/H₀`, for a base with `q_base = 0` and jerk `jb`.
With the arc base, `jb = 2`, it is `1 - c₁ + 4c₁² - 3c₂`. -/
noncomputable def hAppCoeff2 (jb c1 c2 : ℝ) : ℝ := jb / 2 - c1 + 4 * c1 ^ 2 - 3 * c2

/-- The two coefficients are those of a flat comparator `H/H₀ = 1 + (1+q)z + (j-q²)z²/2`
evaluated at the inferred jet of `lem:jet`: they follow from the jet lemma. -/
theorem hAppCoeffs_from_jet {B2 B3 jb : ℝ} (hq : qOf B2 = 0) (hj : jOf B2 B3 = jb)
    (c1 c2 : ℝ) :
    hAppCoeff1 c1 = 1 + qOf (A2Of B2 c1) ∧
    hAppCoeff2 jb c1 c2 =
      (jOf (A2Of B2 c1) (A3Of B2 B3 c1 c2) - (qOf (A2Of B2 c1)) ^ 2) / 2 := by
  rw [qApp_at_base hq, jApp_at_base hq hj]
  unfold hAppCoeff1 hAppCoeff2
  constructor <;> ring

/-- Coefficient of `z` in the comparator `H/H₀`, with flatness imposed. -/
noncomputable def hCompCoeff1 (Om Or : ℝ) : ℝ := 3 / 2 * Om + 2 * Or

/-- Coefficient of `z²` in the comparator `H/H₀`, with flatness imposed. -/
noncomputable def hCompCoeff2 (Om Or : ℝ) : ℝ :=
  3 / 2 * Om + 3 * Or - 9 / 8 * Om ^ 2 - 3 * Om * Or - 2 * Or ^ 2

/-- The attributed matter density, for base jerk `jb`. -/
noncomputable def OmegaM (jb c1 c2 : ℝ) : ℝ := (4 - 2 * jb) / 3 + 4 * c2 - 8 * c1 ^ 2

/-- The attributed radiation density, for base jerk `jb`. -/
noncomputable def OmegaR (jb c1 c2 : ℝ) : ℝ := 6 * c1 ^ 2 - c1 + (jb - 1) / 2 - 3 * c2

/-- **Manuscript `eq:densities`**, matter: with the arc base, `jb = 2`. -/
theorem OmegaM_arc (c1 c2 : ℝ) : OmegaM 2 c1 c2 = 4 * c2 - 8 * c1 ^ 2 := by
  unfold OmegaM; ring

/-- **Manuscript `eq:densities`**, radiation: with the arc base, `jb = 2`. -/
theorem OmegaR_arc (c1 c2 : ℝ) : OmegaR 2 c1 c2 = 6 * c1 ^ 2 - c1 + 1 / 2 - 3 * c2 := by
  unfold OmegaR; ring

/-- **Manuscript, Appendix `app:densities`**, the cosmological term by flatness, with the
arc base. -/
theorem OmegaLambda_arc (c1 c2 : ℝ) :
    1 - OmegaM 2 c1 c2 - OmegaR 2 c1 c2 = 2 * c1 ^ 2 + c1 - c2 + 1 / 2 := by
  unfold OmegaM OmegaR; ring

/-- Matter with the optical alternative, `jb = k - 1`. -/
theorem OmegaM_optical (k c1 c2 : ℝ) :
    OmegaM (k - 1) c1 c2 = 2 - 2 * k / 3 + 4 * c2 - 8 * c1 ^ 2 := by
  unfold OmegaM; ring

/-- Radiation with the optical alternative, `jb = k - 1`. -/
theorem OmegaR_optical (k c1 c2 : ℝ) :
    OmegaR (k - 1) c1 c2 = 6 * c1 ^ 2 - c1 + (k - 2) / 2 - 3 * c2 := by
  unfold OmegaR; ring

/-- The cosmological term by flatness, with the optical alternative. -/
theorem OmegaLambda_optical (k c1 c2 : ℝ) :
    1 - OmegaM (k - 1) c1 c2 - OmegaR (k - 1) c1 c2 = 2 * c1 ^ 2 + c1 - c2 + k / 6 := by
  unfold OmegaM OmegaR; ring

/-! ### Existence: the stated pair matches -/

theorem densities_match_order_one (jb c1 c2 : ℝ) :
    hCompCoeff1 (OmegaM jb c1 c2) (OmegaR jb c1 c2) = hAppCoeff1 c1 := by
  unfold hCompCoeff1 hAppCoeff1 OmegaM OmegaR; ring

theorem densities_match_order_two (jb c1 c2 : ℝ) :
    hCompCoeff2 (OmegaM jb c1 c2) (OmegaR jb c1 c2) = hAppCoeff2 jb c1 c2 := by
  unfold hCompCoeff2 hAppCoeff2 OmegaM OmegaR; ring

/-! ### Uniqueness

The quadratic part of the second comparator coefficient is exactly half the square of
the first, so the first equation linearises the second. -/

/-- The algebraic identity behind the uniqueness: the quadratic part of `hCompCoeff2` is
half the square of `hCompCoeff1`. -/
theorem quadratic_part_is_half_square (Om Or : ℝ) :
    9 / 8 * Om ^ 2 + 3 * Om * Or + 2 * Or ^ 2 = 1 / 2 * (hCompCoeff1 Om Or) ^ 2 := by
  unfold hCompCoeff1; ring

/-- Matching through order `z²` determines the pair, for any base jerk `jb`. -/
theorem densities_unique {jb c1 c2 Om Or : ℝ}
    (h1 : hCompCoeff1 Om Or = hAppCoeff1 c1)
    (h2 : hCompCoeff2 Om Or = hAppCoeff2 jb c1 c2) :
    Om = OmegaM jb c1 c2 ∧ Or = OmegaR jb c1 c2 := by
  unfold hCompCoeff1 hAppCoeff1 at h1
  unfold hCompCoeff2 hAppCoeff2 at h2
  have hOr : Or = OmegaR jb c1 c2 := by
    unfold OmegaR
    linear_combination h2 - h1 + (1 / 2) * (3 / 2 * Om + 2 * Or + (1 - 2 * c1)) * h1
  have hOm : Om = OmegaM jb c1 c2 := by
    unfold OmegaM
    rw [hOr] at h1
    unfold OmegaR at h1
    linarith
  exact ⟨hOm, hOr⟩

/-! ### The radiation-free bridge

Manuscript `cor:bridge`: imposing `Ω_r = 0` confines the jet to a locus, and on it the
densities and the jerk are fixed by the deceleration alone, whatever the base jerk. -/

/-- The radiation-free locus, for base jerk `jb`. -/
noncomputable def locus (jb c1 : ℝ) : ℝ := 2 * c1 ^ 2 - c1 / 3 + (jb - 1) / 6

/-- **Manuscript `eq:locus`**: with the arc base, `ℓ(c₁) = 2c₁² - c₁/3 + 1/6`. -/
theorem locus_arc (c1 : ℝ) : locus 2 c1 = 2 * c1 ^ 2 - c1 / 3 + 1 / 6 := by
  unfold locus; ring

/-- With the optical alternative, `ℓ(c₁) = 2c₁² - c₁/3 + (k-2)/6`. -/
theorem locus_optical (k c1 : ℝ) : locus (k - 1) c1 = 2 * c1 ^ 2 - c1 / 3 + (k - 2) / 6 := by
  unfold locus; ring

/-- Vanishing attributed radiation is exactly the locus. -/
theorem OmegaR_eq_zero_iff (jb c1 c2 : ℝ) : OmegaR jb c1 c2 = 0 ↔ c2 = locus jb c1 := by
  unfold OmegaR locus
  constructor <;> intro h <;> linarith

/-- On the locus, the matter density is fixed by the deceleration:
`Ω_m = ⅔(1 + q_app)` with `q_app = -2c₁`, whatever the base jerk. Manuscript
`eq:prediction`. -/
theorem OmegaM_on_locus (jb c1 : ℝ) :
    OmegaM jb c1 (locus jb c1) = 2 / 3 * (1 + (-2 * c1)) := by
  unfold OmegaM locus; ring

/-- And the cosmological term, by flatness: `Ω_Λ = ⅓(1 - 2q_app)`. -/
theorem OmegaLambda_on_locus (jb c1 : ℝ) :
    1 - OmegaM jb c1 (locus jb c1) - OmegaR jb c1 (locus jb c1)
      = 1 / 3 * (1 - 2 * (-2 * c1)) := by
  unfold OmegaM OmegaR locus; ring

/-- On the locus the inferred jerk `jb - 2c₁ + 12c₁² - 6c₂` is `1`, whatever the value of
`c₁` and of the base jerk. Manuscript `eq:prediction`, third entry. -/
theorem jApp_on_locus (jb c1 : ℝ) :
    jb - 2 * c1 + 12 * c1 ^ 2 - 6 * locus jb c1 = 1 := by
  unfold locus; ring

/-- The attributed radiation measures the vertical distance to the locus.
Manuscript `eq:attributed`. -/
theorem OmegaR_eq_three_mul_gap (jb c1 c2 : ℝ) :
    OmegaR jb c1 c2 = 3 * (locus jb c1 - c2) := by
  unfold OmegaR locus; ring

end AccelerationTheorem
