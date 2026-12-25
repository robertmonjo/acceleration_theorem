/-
The projection factor, the sign of `c₁`, and the secant deceleration.

Manuscript: `def:projfactor`, `prop:sign` (`eq:sign`, `eq:signineq`), and the secant
form of `prop:finite`.

The projection factor of the manuscript is a function of the proper time `τ` of the comoving
line and of the angle `γ'`. Here `Δ` is its restriction to the past light cone, a function of
`γ'` alone, and `d` is its total derivative there; the chain rule of `eq:sign` that splits `d`
into a cone term and a slice term is not formalised. The core analytic content of `prop:sign`
is that

    u(γ) = γ · Δ(γ)^α    has the expansion    u(γ) = γ + α Δ'(0) γ² + o(γ²),

and that is proved here as a genuine little-o statement, not as a truncation. Only the
one-jet of `Δ` at the observer is used, which is what the manuscript's footnote insists
on: the inequality `c₁ ≥ 0` is not strict, and strict monotonicity of `Δ` does not make
it so.
-/
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace AccelerationTheorem

open Asymptotics Filter Topology

/-! ### The expansion of the identification variable -/

/-- The identification variable of `def:projfactor`: `u = γ' Δ(γ')^α`. -/
noncomputable def uVar (Δ : ℝ → ℝ) (α : ℝ) (γ : ℝ) : ℝ := γ * (Δ γ) ^ α

/-- The derivative of `γ ↦ Δ(γ)^α` at the observer, where `Δ = 1`. -/
theorem hasDerivAt_pow_factor {Δ : ℝ → ℝ} {d α : ℝ} (h0 : Δ 0 = 1)
    (hΔ : HasDerivAt Δ d 0) :
    HasDerivAt (fun γ => (Δ γ) ^ α) (α * d) 0 := by
  have hne : Δ 0 ≠ 0 := by rw [h0]; norm_num
  have h := HasDerivAt.rpow_const (p := α) hΔ (Or.inl hne)
  rw [h0, Real.one_rpow] at h
  simpa [mul_comm] using h

/-- Manuscript `prop:sign`, Step 1, as an exact asymptotic statement:

`u(γ) = γ + α Δ'(0) γ² + o(γ²)`.

Only the value and the first derivative of `Δ` at the observer are used. -/
theorem uVar_expansion {Δ : ℝ → ℝ} {d α : ℝ} (h0 : Δ 0 = 1) (hΔ : HasDerivAt Δ d 0) :
    (fun γ => uVar Δ α γ - γ - (α * d) * γ ^ 2) =o[𝓝 0] fun γ => γ ^ 2 := by
  have hw : HasDerivAt (fun γ => (Δ γ) ^ α) (α * d) 0 := hasDerivAt_pow_factor h0 hΔ
  have hw0 : (Δ (0 : ℝ)) ^ α = 1 := by rw [h0]; simp
  -- the definition of the derivative, written as a little-o
  have hlo : (fun γ : ℝ => (Δ γ) ^ α - 1 - (α * d) * γ) =o[𝓝 0] fun γ : ℝ => γ := by
    have h := hw.isLittleO
    simpa [hw0, sub_zero, smul_eq_mul, mul_comm] using h
  -- multiplying a little-o by the identity raises the order by one
  have hid : (fun γ : ℝ => γ) =O[𝓝 0] fun γ : ℝ => γ := isBigO_refl _ _
  have hmul := hid.mul_isLittleO hlo
  refine hmul.congr' ?_ ?_
  · filter_upwards with γ
    simp only [uVar]
    ring
  · filter_upwards with γ
    ring

/-! ### The sign of the first coefficient

Manuscript `eq:sign`: `c₁ = √k α ∂_{γ'}Δ|₀`, and `eq:signineq` reads off the sign. -/

/-- The first jet coefficient of the identification, as `eq:sign` defines it. -/
noncomputable def c1Of (k α d : ℝ) : ℝ := Real.sqrt k * (α * d)

/-- Manuscript `eq:signineq`, first two inequalities: a monotone projection factor
gives a non-negative first coefficient. -/
theorem c1Of_nonneg {k α d : ℝ} (hα : 0 ≤ α) (hd : 0 ≤ d) : 0 ≤ c1Of k α d := by
  unfold c1Of
  exact mul_nonneg (Real.sqrt_nonneg k) (mul_nonneg hα hd)

/-- And the inferred deceleration is then not positive: `q_app = -2c₁ ≤ 0`. -/
theorem qApp_of_c1_nonpos {k α d : ℝ} (hα : 0 ≤ α) (hd : 0 ≤ d) :
    -2 * c1Of k α d ≤ 0 := by
  have := c1Of_nonneg (k := k) hα hd
  linarith

/-- Strict only when the factor actually grows at the observer. This is the content of
the footnote to `prop:sign`: `Δ` strictly increasing is not enough, the one-jet at the
observer is what decides. -/
theorem qApp_of_c1_neg {k α d : ℝ} (hk : 0 < k) (hα : 0 < α) (hd : 0 < d) :
    -2 * c1Of k α d < 0 := by
  have hs : 0 < Real.sqrt k := Real.sqrt_pos.mpr hk
  have : 0 < c1Of k α d := by
    unfold c1Of
    exact mul_pos hs (mul_pos hα hd)
  linarith

/-! ### The secant deceleration at a finite baseline

Manuscript: `prop:finite` states that the inferred distance exceeds the base one at every
finite distance. The quantity behind that statement is the secant deceleration of the
identification,

    q_sec(D) := -2 (F(D) - D) / D² ,

whose limit at `D → 0⁺` is `q_app`. What the sign of `q_sec` needs is not the jet but
only that the identification is expansive at that distance. -/

/-- The secant deceleration over a baseline of length `D`. -/
noncomputable def qSec (F : ℝ → ℝ) (D : ℝ) : ℝ := -2 * (F D - D) / D ^ 2

/-- At every positive distance where the identification is expansive, the secant
deceleration is negative: the observer infers acceleration there, with no reference to
the jet at the observer. -/
theorem qSec_neg {F : ℝ → ℝ} {D : ℝ} (hD : 0 < D) (hF : D < F D) : qSec F D < 0 := by
  unfold qSec
  have hnum : -2 * (F D - D) < 0 := by linarith
  have hden : 0 < D ^ 2 := by positivity
  exact div_neg_of_neg_of_pos hnum hden

/-- Conversely the secant vanishes exactly when the identification fixes that distance. -/
theorem qSec_eq_zero_iff {F : ℝ → ℝ} {D : ℝ} (hD : 0 < D) :
    qSec F D = 0 ↔ F D = D := by
  unfold qSec
  have hden : (D : ℝ) ^ 2 ≠ 0 := by positivity
  constructor
  · intro h
    have := (div_eq_zero_iff.mp h).resolve_right hden
    linarith
  · intro h
    rw [h]
    simp

/-! ### From the projection factor to expansiveness

Manuscript `eq:expand` gives `Δ(γ') > 1` for `γ' > 0`, hence `u > γ'`; if the envelope
does not contract, the identification is expansive and the previous lemma applies. The
envelope hypothesis is stated here explicitly because `def:projfactor` does not contain
it. -/

/-- If the projection factor exceeds one and the exponent is positive, the
identification variable exceeds the angle. Manuscript: `u > γ'`. -/
theorem uVar_gt {Δ : ℝ → ℝ} {α γ : ℝ} (hγ : 0 < γ) (hα : 0 < α) (hΔ : 1 < Δ γ) :
    γ < uVar Δ α γ := by
  have hpow : 1 < (Δ γ) ^ α := Real.one_lt_rpow_iff_of_pos (by linarith) |>.mpr (Or.inl ⟨hΔ, hα⟩)
  calc γ = γ * 1 := (mul_one γ).symm
    _ < γ * (Δ γ) ^ α := by exact mul_lt_mul_of_pos_left hpow hγ

/-- With a non-contracting envelope, the inferred distance exceeds the base one, which
is the hypothesis `qSec_neg` consumes. -/
theorem expansive_of_envelope {Δ 𝓕 : ℝ → ℝ} {α γ : ℝ}
    (hγ : 0 < γ) (hα : 0 < α) (hΔ : 1 < Δ γ)
    (henv : ∀ u : ℝ, u ≤ 𝓕 u) :
    γ < 𝓕 (uVar Δ α γ) :=
  lt_of_lt_of_le (uVar_gt hγ hα hΔ) (henv _)

end AccelerationTheorem
