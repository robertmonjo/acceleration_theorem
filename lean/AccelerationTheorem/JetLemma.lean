/-
The jet lemma of the apparent acceleration theorem.

Manuscript: `theorem.tex`, Lemma `lem:jet` and Eq. `eq:jetgeneral`.

The lemma is pure algebra on the first three coefficients of a distance series, and
that is how it is formalised here: no property of the base enters, exactly as the
paper's proof records.

Three things are proved, matching the three steps of the paper:

* `cosmographic_roundtrip_q`, `cosmographic_roundtrip_j`
    Step 1. Reading a two-jet off the coefficients inverts writing the coefficients
    from a two-jet.
* `compose_expansion`
    Step 2. The composition `F (d z)` equals `z + A₂z² + A₃z³` plus a remainder that
    carries an explicit factor `z⁴`. This is an identity, not a truncation assumed.
* `qApp_eq`, `jApp_eq`
    Step 3. Equation `eq:jetgeneral`.

and then the specialisation `qApp_at_base`, `jApp_at_base` to a base with `q_base = 0` and
an arbitrary base jerk `j_base`, its instance `jApp_arc` for the arc base of the manuscript
(`j_base = 2`) and `jApp_optical` for the optical alternative (`j_base = k - 1`), and the
inversion `c1_of_q0`, `c2_of_j0`.
-/
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith

namespace AccelerationTheorem

/-! ### The cosmographic dictionary between a two-jet and the series coefficients -/

/-- Quadratic coefficient of the comparator series carrying deceleration `q`.
Manuscript: `eq:cosmog`, `B₂ = -(1+q)/2`. -/
noncomputable def B2Of (q : ℝ) : ℝ := -(1 + q) / 2

/-- Cubic coefficient of the comparator series carrying two-jet `(q, j)`.
Manuscript: `eq:cosmog`, `B₃ = (2 + 4q + 3q² - j)/6`. -/
noncomputable def B3Of (q j : ℝ) : ℝ := (2 + 4 * q + 3 * q ^ 2 - j) / 6

/-- Deceleration read off a quadratic coefficient: `q = -2B₂ - 1`. -/
noncomputable def qOf (B2 : ℝ) : ℝ := -2 * B2 - 1

/-- Jerk read off the two coefficients: `j = 12B₂² + 4B₂ - 6B₃ + 1`. -/
noncomputable def jOf (B2 B3 : ℝ) : ℝ := 12 * B2 ^ 2 + 4 * B2 - 6 * B3 + 1

theorem cosmographic_roundtrip_q (q : ℝ) : qOf (B2Of q) = q := by
  unfold qOf B2Of; ring

theorem cosmographic_roundtrip_j (q j : ℝ) : jOf (B2Of q) (B3Of q j) = j := by
  unfold jOf B2Of B3Of; ring

/-- The dictionary is injective in the first slot: `B₂` determines `q`. -/
theorem B2Of_injective {q q' : ℝ} (h : B2Of q = B2Of q') : q = q' := by
  have := congrArg qOf h
  rwa [cosmographic_roundtrip_q, cosmographic_roundtrip_q] at this

/-! ### Step 2: composing the base series with the identification -/

/-- The base distance series truncated at the cubic term: `d(z) = z + B₂z² + B₃z³`. -/
noncomputable def dSeries (B2 B3 z : ℝ) : ℝ := z + B2 * z ^ 2 + B3 * z ^ 3

/-- The radial identification normalised as in `eq:jetnorm`: `F(d) = d + c₁d² + c₂d³`. -/
noncomputable def Fmap (c1 c2 d : ℝ) : ℝ := d + c1 * d ^ 2 + c2 * d ^ 3

/-- Quadratic coefficient of the inferred series. Manuscript: `A₂ = B₂ + c₁`. -/
noncomputable def A2Of (B2 c1 : ℝ) : ℝ := B2 + c1

/-- Cubic coefficient of the inferred series. Manuscript: `A₃ = B₃ + 2c₁B₂ + c₂`. -/
noncomputable def A3Of (B2 B3 c1 c2 : ℝ) : ℝ := B3 + 2 * c1 * B2 + c2

/-- The remainder of the composition, divided by `z⁴`. Its explicit form is what makes
`compose_expansion` an identity rather than a truncation. -/
noncomputable def composeRemainder (B2 B3 c1 c2 z : ℝ) : ℝ :=
  (B2 ^ 2 * c1 + 3 * B2 * c2 + 2 * B3 * c1)
  + (3 * B2 ^ 2 * c2 + 2 * B2 * B3 * c1 + 3 * B3 * c2) * z
  + (B2 ^ 3 * c2 + 6 * B2 * B3 * c2 + B3 ^ 2 * c1) * z ^ 2
  + (3 * B2 ^ 2 * B3 * c2 + 3 * B3 ^ 2 * c2) * z ^ 3
  + (3 * B2 * B3 ^ 2 * c2) * z ^ 4
  + (B3 ^ 3 * c2) * z ^ 5

/-- Step 2 of the proof, as an exact identity: composing the base series with the
identification reproduces the coefficients `A₂`, `A₃` and leaves a remainder divisible
by `z⁴`. Nothing is discarded. -/
theorem compose_expansion (B2 B3 c1 c2 z : ℝ) :
    Fmap c1 c2 (dSeries B2 B3 z)
      = z + A2Of B2 c1 * z ^ 2 + A3Of B2 B3 c1 c2 * z ^ 3
        + z ^ 4 * composeRemainder B2 B3 c1 c2 z := by
  unfold Fmap dSeries A2Of A3Of composeRemainder; ring

/-! ### Step 3: the jet lemma -/

/-- Manuscript `eq:jetgeneral`, first identity: `q_app = q_base - 2c₁`.
No property of the base is used. -/
theorem qApp_eq (B2 c1 : ℝ) : qOf (A2Of B2 c1) = qOf B2 - 2 * c1 := by
  unfold qOf A2Of; ring

/-- Manuscript `eq:jetgeneral`, second identity:
`j_app = j_base - 2c₁ - 6c₁q_base + 12c₁² - 6c₂`. No property of the base is used. -/
theorem jApp_eq (B2 B3 c1 c2 : ℝ) :
    jOf (A2Of B2 c1) (A3Of B2 B3 c1 c2)
      = jOf B2 B3 - 2 * c1 - 6 * c1 * qOf B2 + 12 * c1 ^ 2 - 6 * c2 := by
  unfold jOf qOf A2Of A3Of; ring

/-- The shift of the deceleration is affine in the base value with no cross term in
`c₁`: this is what `cor:irregular` relies on. -/
theorem qApp_affine_in_base (B2 c1 : ℝ) :
    qOf (A2Of B2 c1) - qOf B2 = -2 * c1 := by
  rw [qApp_eq]; ring

/-! ### Step 4: the values used in the manuscript

The base distance of the manuscript is the comoving arc `d`, whose two-jet is `q_base = 0`
and `j_base = 2` for every `k` (`eq:basejets`); the alternative it compares with is the
transverse comoving distance `D_M`, with `q_base = 0` and `j_base = k - 1` (Appendix
`app:basejet`). The results below are stated for `q_base = 0` and an arbitrary base jerk
`jb`, and then for each base. -/

variable {jb c1 c2 : ℝ}

/-- With `q_base = 0`, the inferred deceleration is `q_app = -2c₁`, for every `k`.
Manuscript: first boxed equation of `lem:jet`. -/
theorem qApp_at_base (h : qOf B2 = 0) (c1 : ℝ) :
    qOf (A2Of B2 c1) = -2 * c1 := by
  rw [qApp_eq, h]; ring

/-- With `q_base = 0` and base jerk `jb`, the inferred jerk is
`j_app = jb - 2c₁ + 12c₁² - 6c₂`. -/
theorem jApp_at_base (hq : qOf B2 = 0) (hj : jOf B2 B3 = jb) (c1 c2 : ℝ) :
    jOf (A2Of B2 c1) (A3Of B2 B3 c1 c2) = jb - 2 * c1 + 12 * c1 ^ 2 - 6 * c2 := by
  rw [jApp_eq, hq, hj]; ring

/-- **Manuscript `lem:jet`, second boxed equation.** With the arc base, `q_base = 0` and
`j_base = 2`, the inferred jerk is `j_app = 2 - 2c₁ + 12c₁² - 6c₂`, for every `k`. -/
theorem jApp_arc (hq : qOf B2 = 0) (hj : jOf B2 B3 = 2) (c1 c2 : ℝ) :
    jOf (A2Of B2 c1) (A3Of B2 B3 c1 c2) = 2 - 2 * c1 + 12 * c1 ^ 2 - 6 * c2 :=
  jApp_at_base hq hj c1 c2

/-- The same with the optical alternative, `q_base = 0` and `j_base = k - 1`:
`j_app = k - 1 - 2c₁ + 12c₁² - 6c₂`. -/
theorem jApp_optical {k : ℝ} (hq : qOf B2 = 0) (hj : jOf B2 B3 = k - 1) (c1 c2 : ℝ) :
    jOf (A2Of B2 c1) (A3Of B2 B3 c1 c2) = k - 1 - 2 * c1 + 12 * c1 ^ 2 - 6 * c2 :=
  jApp_at_base hq hj c1 c2

/-- The optical base series `D_M(z) = z - z²/2 + (1/2 - k/6) z³` has `q_base = 0`. -/
theorem qOf_optical_base : qOf (-1 / 2) = 0 := by
  unfold qOf; ring

/-- The optical base series `D_M(z) = z - z²/2 + (1/2 - k/6) z³` has `j_base = k - 1`.
Manuscript `eq:dmz`. -/
theorem jOf_optical_base (k : ℝ) : jOf (-1 / 2) (1 / 2 - k / 6) = k - 1 := by
  unfold jOf; ring

/-- The arc base `d(z) = z - z²/2 + 0·z³` of the manuscript (`eq:basejets`) has `q_base = 0`
(`qOf_optical_base`, the same quadratic coefficient) and `j_base = 2` for every `k`; it agrees
with the optical base only at `k = 3`. -/
theorem jOf_arc : jOf (-1 / 2) 0 = 2 := by
  unfold jOf; ring

/-- The jet is observable: `q₀` determines `c₁`. -/
theorem c1_of_q0 (hq : qOf B2 = 0) (c1 q0 : ℝ) (h : qOf (A2Of B2 c1) = q0) :
    c1 = -q0 / 2 := by
  rw [qApp_at_base hq] at h; linarith

/-- The jet is observable: `(q₀, j₀)` then determines `c₂`. With the arc base, `jb = 2`,
this is the inversion displayed in `lem:jet`. -/
theorem c2_of_j0 (hq : qOf B2 = 0) (hj : jOf B2 B3 = jb) (c1 c2 j0 : ℝ)
    (h : jOf (A2Of B2 c1) (A3Of B2 B3 c1 c2) = j0) :
    c2 = (jb - 2 * c1 + 12 * c1 ^ 2 - j0) / 6 := by
  rw [jApp_at_base hq hj] at h; linarith

/-! ### The sign, once `c₁ ≥ 0` is known

`prop:sign` supplies `c₁ ≥ 0` from the projection factor. Combined with the jet lemma
this gives the inequality of the general theorem, `eq:generalshift`. -/

/-- Manuscript `eq:generalshift`: a projection can only lower the inferred deceleration. -/
theorem qApp_le_qBase (B2 : ℝ) {c1 : ℝ} (hc1 : 0 ≤ c1) :
    qOf (A2Of B2 c1) ≤ qOf B2 := by
  rw [qApp_eq]; linarith

/-- And with a baseline at zero, the inferred deceleration is not positive. -/
theorem qApp_nonpos (h : qOf B2 = 0) {c1 : ℝ} (hc1 : 0 ≤ c1) :
    qOf (A2Of B2 c1) ≤ 0 := by
  rw [qApp_at_base h]; linarith

/-- Strictly negative as soon as the first coefficient does not vanish. -/
theorem qApp_neg (h : qOf B2 = 0) {c1 : ℝ} (hc1 : 0 < c1) :
    qOf (A2Of B2 c1) < 0 := by
  rw [qApp_at_base h]; linarith

end AccelerationTheorem
