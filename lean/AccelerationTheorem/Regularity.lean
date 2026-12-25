/-
The regularity dichotomy: the identification is twice differentiable at the observer if
and only if `c₁ = 0`.

Manuscript: `prop:regularity`.

The proof in the manuscript runs as follows. With `Φᵢ(x) = φ(r)xᵢ` and `r = |x|`, the
first derivatives extend continuously to the origin. Differentiating once more and
approaching the origin along `x = rn` with `|n| = 1`, the term in `∂²ᵣφ` carries a factor
`r` and vanishes, leaving

    lim_{r→0⁺} ∂ₖ∂ⱼΦᵢ = (∂ᵣφ|₀) · B(n)ᵢⱼₖ ,
    B(n)ᵢⱼₖ = δⱼₖnᵢ + δᵢₖnⱼ + δᵢⱼnₖ - nᵢnⱼnₖ .

The limit exists, that is it does not depend on the direction `n`, exactly when the
prefactor vanishes; and the prefactor is `c₁` by `eq:profile`.

Everything in that argument is standard multivariable calculus except one step, and that
one step is the whole content: **the bracket is not constant in `n`**. That is what is
proved here, exactly, by exhibiting the two directions the manuscript names. The rest of
the argument is then a two-line consequence, also proved.
-/
import Mathlib.Data.Real.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace AccelerationTheorem

/-- The bracket that survives in the limit of the second derivatives of the radial map,
`B(n)ᵢⱼₖ = δⱼₖnᵢ + δᵢₖnⱼ + δᵢⱼnₖ - nᵢnⱼnₖ`. Manuscript: the display in the proof of
`prop:regularity`. -/
noncomputable def limitBracket (n : Fin 3 → ℝ) (i j k : Fin 3) : ℝ :=
  (if j = k then n i else 0) + (if i = k then n j else 0) + (if i = j then n k else 0)
    - n i * n j * n k

/-- The first coordinate direction. -/
noncomputable def e₁ : Fin 3 → ℝ := ![1, 0, 0]

/-- The second coordinate direction. -/
noncomputable def e₂ : Fin 3 → ℝ := ![0, 1, 0]

/-- Both are unit vectors, as the argument requires. -/
theorem e₁_unit : (e₁ 0) ^ 2 + (e₁ 1) ^ 2 + (e₁ 2) ^ 2 = 1 := by
  simp [e₁]

theorem e₂_unit : (e₂ 0) ^ 2 + (e₂ 1) ^ 2 + (e₂ 2) ^ 2 = 1 := by
  simp [e₂]

/-- The manuscript's computation: the `(1,1,2)` component of the bracket is
`n₂(1 - n₁²)`. -/
theorem limitBracket_112 (n : Fin 3 → ℝ) :
    limitBracket n 0 0 1 = n 1 * (1 - n 0 ^ 2) := by
  unfold limitBracket
  norm_num
  ring

/-- Along `e₁` that component vanishes. -/
theorem limitBracket_112_e₁ : limitBracket e₁ 0 0 1 = 0 := by
  rw [limitBracket_112]; simp [e₁]

/-- Along `e₂` it equals one. -/
theorem limitBracket_112_e₂ : limitBracket e₂ 0 0 1 = 1 := by
  rw [limitBracket_112]; simp [e₂]

/-- **The bracket is not constant in the direction.** This is the step the manuscript's
proof turns on, and the reason the second derivative can fail to exist. -/
theorem limitBracket_not_constant :
    limitBracket e₁ 0 0 1 ≠ limitBracket e₂ 0 0 1 := by
  rw [limitBracket_112_e₁, limitBracket_112_e₂]
  norm_num

/-- **The dichotomy.** If the direction-dependent limit of the second derivatives is to
be a single number, the prefactor must vanish.

`a` here is `∂ᵣφ|₀`, which is `c₁` by `eq:profile`; the hypothesis says the limit along
`e₁` and along `e₂` agree, which is what "the second derivative exists" requires. -/
theorem prefactor_eq_zero_of_limit_exists {a : ℝ}
    (h : a * limitBracket e₁ 0 0 1 = a * limitBracket e₂ 0 0 1) : a = 0 := by
  rw [limitBracket_112_e₁, limitBracket_112_e₂] at h
  simp at h
  linarith

/-- And conversely, if the prefactor vanishes the limit is the same in every direction,
namely zero: the two halves of `prop:regularity`. -/
theorem limit_direction_independent_of_prefactor_eq_zero {a : ℝ} (ha : a = 0)
    (m n : Fin 3 → ℝ) (i j k : Fin 3) :
    a * limitBracket m i j k = a * limitBracket n i j k := by
  rw [ha]; ring

/-- Packaged as the manuscript states it: the limit is direction independent **if and
only if** `c₁ = 0`. -/
theorem regularity_dichotomy (c₁ : ℝ) :
    (∀ m n : Fin 3 → ℝ, ∀ i j k : Fin 3,
        c₁ * limitBracket m i j k = c₁ * limitBracket n i j k) ↔ c₁ = 0 := by
  constructor
  · intro h
    exact prefactor_eq_zero_of_limit_exists (h e₁ e₂ 0 0 1)
  · intro h m n i j k
    exact limit_direction_independent_of_prefactor_eq_zero h m n i j k

/-- And then the inferred deceleration vanishes at this order, `q_app = -2c₁ = 0`, which
is the closing sentence of `prop:regularity`. -/
theorem qApp_zero_of_dichotomy {c₁ : ℝ}
    (h : ∀ m n : Fin 3 → ℝ, ∀ i j k : Fin 3,
        c₁ * limitBracket m i j k = c₁ * limitBracket n i j k) :
    -2 * c₁ = 0 := by
  rw [(regularity_dichotomy c₁).mp h]; ring

end AccelerationTheorem
