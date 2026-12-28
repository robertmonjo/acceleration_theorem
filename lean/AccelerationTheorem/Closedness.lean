/-
Spatial closedness without homogeneity: the packing argument, proved.

Manuscript: the closedness of the slices under conditions weaker than homogeneity, Section
`sec:assumptions`, with a floor on the volume of the balls of fixed radius.

This is the step that the Lean development of Ref. [MonjoJGP] carries as a field of a
structure (`finiteVolume_implies_closed`) rather than as a theorem. Here it is proved.

What is assumed, and why:

* `ProperSpace X` is exactly what Hopf--Rinow supplies for a complete Riemannian
  manifold, and it is what the proof invokes at that point (since `(Σ,h)` is complete,
  Hopf--Rinow implies that closed metric balls are compact).
  Mathlib has no Riemannian Hopf--Rinow, so the conclusion of that theorem enters as a
  hypothesis here.
* `IsFiniteMeasure μ` is the finite slice volume, which follows from the finite-time Big
  Bang and regularity (Definition `def:foliation`); that derivation uses no property of the slice
  geometry and is a separate step.

Everything else is proved: the ball floor bounds the size of every separated set, a
largest one exists and is a net, so the slice is bounded, and properness closes it.
-/
import Mathlib.MeasureTheory.Measure.Typeclasses.Finite
import Mathlib.MeasureTheory.Constructions.BorelSpace.Metric
import Mathlib.Topology.MetricSpace.ProperSpace
import Mathlib.Order.ConditionallyCompleteLattice.Finset

namespace AccelerationTheorem

open MeasureTheory Metric Set
open scoped ENNReal NNReal

set_option linter.unusedSectionVars false

variable {X : Type*} [MetricSpace X] [MeasurableSpace X] [OpensMeasurableSpace X]

/-- A finite set of points pairwise farther apart than `2r`: the separated set of the
packing argument. -/
def Separated (r : ℝ) (s : Finset X) : Prop :=
  ∀ x ∈ s, ∀ y ∈ s, x ≠ y → 2 * r < dist x y

/-- Two closed balls of radius `r` about points more than `2r` apart are disjoint. This
is the only geometric input of the argument. -/
theorem closedBall_disjoint_of_dist_gt {x y : X} {r : ℝ} (h : 2 * r < dist x y) :
    Disjoint (closedBall x r) (closedBall y r) := by
  rw [Set.disjoint_left]
  intro z hzx hzy
  rw [mem_closedBall] at hzx hzy
  have h1 : dist x z ≤ r := by rwa [dist_comm] at hzx
  have : dist x y ≤ 2 * r := by
    calc dist x y ≤ dist x z + dist z y := dist_triangle x z y
      _ ≤ r + r := add_le_add h1 hzy
      _ = 2 * r := by ring
  linarith

/-- **The packing bound.** The balls of a separated set are disjoint, so the floor `v₀`
on each of them multiplies up against the total volume.

This is the displayed chain of the packing argument. -/
theorem card_mul_le_measure_univ (μ : Measure X)
    {r : ℝ} {v₀ : ℝ≥0∞} (hfloor : ∀ x : X, v₀ ≤ μ (closedBall x r))
    {s : Finset X} (hs : Separated r s) :
    (s.card : ℝ≥0∞) * v₀ ≤ μ Set.univ := by
  have hdisj : (s : Set X).PairwiseDisjoint fun x => closedBall x r := by
    intro x hx y hy hxy
    exact closedBall_disjoint_of_dist_gt (hs x hx y hy hxy)
  have hmeas : ∀ x ∈ s, MeasurableSet (closedBall x r) := fun _ _ => measurableSet_closedBall
  have hEq : μ (⋃ x ∈ s, closedBall x r) = ∑ x ∈ s, μ (closedBall x r) :=
    measure_biUnion_finset hdisj hmeas
  have hlow : ∑ _x ∈ s, v₀ ≤ ∑ x ∈ s, μ (closedBall x r) :=
    Finset.sum_le_sum fun x _ => hfloor x
  have hconst : ∑ _x ∈ s, v₀ = (s.card : ℝ≥0∞) * v₀ := by
    rw [Finset.sum_const, nsmul_eq_mul]
  calc (s.card : ℝ≥0∞) * v₀ = ∑ _x ∈ s, v₀ := hconst.symm
    _ ≤ ∑ x ∈ s, μ (closedBall x r) := hlow
    _ = μ (⋃ x ∈ s, closedBall x r) := hEq.symm
    _ ≤ μ Set.univ := measure_mono (subset_univ _)

/-- The same bound in real numbers, where the finiteness of the measure lets one
divide. -/
theorem card_le_real_bound (μ : Measure X) [IsFiniteMeasure μ]
    {r : ℝ} {v₀ : ℝ≥0∞} (hv : v₀ ≠ 0) (hvt : v₀ ≠ ⊤)
    (hfloor : ∀ x : X, v₀ ≤ μ (closedBall x r))
    {s : Finset X} (hs : Separated r s) :
    (s.card : ℝ) ≤ (μ Set.univ).toReal / v₀.toReal := by
  have hbound := card_mul_le_measure_univ μ hfloor hs
  have hlhs : ((s.card : ℝ≥0∞) * v₀) ≠ ⊤ := by
    exact ENNReal.mul_ne_top (by simp) hvt
  have hreal : ((s.card : ℝ≥0∞) * v₀).toReal ≤ (μ Set.univ).toReal :=
    ENNReal.toReal_le_toReal hlhs (measure_ne_top μ Set.univ) |>.mpr hbound
  rw [ENNReal.toReal_mul, ENNReal.toReal_natCast] at hreal
  have hvpos : 0 < v₀.toReal := ENNReal.toReal_pos hv hvt
  exact (le_div_iff₀ hvpos).mpr hreal

/-- A separated set of the largest possible size exists: the ball floor caps them all. -/
theorem exists_maximal_separated (μ : Measure X) [IsFiniteMeasure μ]
    {r : ℝ} {v₀ : ℝ≥0∞} (hv : v₀ ≠ 0) (hvt : v₀ ≠ ⊤)
    (hfloor : ∀ x : X, v₀ ≤ μ (closedBall x r)) :
    ∃ s : Finset X, Separated r s ∧ ∀ t : Finset X, Separated r t → t.card ≤ s.card := by
  classical
  set T : Set ℕ := {n | ∃ s : Finset X, Separated r s ∧ s.card = n} with hT
  have hne : T.Nonempty := ⟨0, ∅, by simp [Separated], by simp⟩
  have hbdd : BddAbove T := by
    refine ⟨⌈(μ Set.univ).toReal / v₀.toReal⌉₊, ?_⟩
    rintro n ⟨s, hs, rfl⟩
    have h1 := card_le_real_bound μ hv hvt hfloor hs
    have h2 : (s.card : ℝ) ≤ (⌈(μ Set.univ).toReal / v₀.toReal⌉₊ : ℝ) :=
      le_trans h1 (Nat.le_ceil _)
    exact_mod_cast h2
  obtain ⟨s, hs, hcard⟩ := Nat.sSup_mem hne hbdd
  refine ⟨s, hs, fun t ht => ?_⟩
  rw [hcard]
  exact le_csSup hbdd ⟨t, ht, rfl⟩

/-- A largest separated set is a `2r`-net: no point can be farther than `2r` from all of
it, for then it could be adjoined and the set would not be largest. -/
theorem exists_mem_dist_le {r : ℝ} (hr : 0 < r) {s : Finset X}
    (hmax : ∀ t : Finset X, Separated r t → t.card ≤ s.card) (hs : Separated r s)
    (y : X) : ∃ x ∈ s, dist x y ≤ 2 * r := by
  classical
  by_contra! hcon
  have hynot : y ∉ s := by
    intro hy
    have h := hcon y hy
    rw [dist_self] at h
    linarith
  have hsep : Separated r (insert y s) := by
    intro a ha b hb hab
    rcases Finset.mem_insert.mp ha with rfl | ha'
    · rcases Finset.mem_insert.mp hb with rfl | hb'
      · exact absurd rfl hab
      · rw [dist_comm]; exact hcon b hb'
    · rcases Finset.mem_insert.mp hb with rfl | hb'
      · exact hcon a ha'
      · exact hs a ha' b hb' hab
  have hle := hmax _ hsep
  rw [Finset.card_insert_of_notMem hynot] at hle
  omega

/-- **Spatial closedness without homogeneity.**

A slice of finite volume whose geometry is uniformly non-degenerate, in the sense of a
floor `v₀` on the volume of the balls of radius `r`, is compact. Homogeneity is not used: what the argument consumes is the
floor `v₀`, which homogeneity supplied as an equality between ball volumes. -/
theorem compactSpace_of_ballFloor [ProperSpace X] (μ : Measure X) [IsFiniteMeasure μ]
    {r : ℝ} (hr : 0 < r) {v₀ : ℝ≥0∞} (hv : v₀ ≠ 0) (hvt : v₀ ≠ ⊤)
    (hfloor : ∀ x : X, v₀ ≤ μ (closedBall x r)) :
    CompactSpace X := by
  classical
  obtain ⟨s, hs, hmax⟩ := exists_maximal_separated μ hv hvt hfloor
  have hcover : (Set.univ : Set X) ⊆ ⋃ x ∈ s, closedBall x (2 * r) := by
    intro y _
    obtain ⟨x, hx, hxy⟩ := exists_mem_dist_le hr hmax hs y
    exact Set.mem_biUnion hx (mem_closedBall.mpr (by rwa [dist_comm]))
  have hbdd : Bornology.IsBounded (Set.univ : Set X) := by
    refine Bornology.IsBounded.subset ?_ hcover
    exact (Bornology.isBounded_biUnion_finset s).mpr fun x _ => Metric.isBounded_closedBall
  have hcpt : IsCompact (Set.univ : Set X) :=
    Metric.isCompact_of_isClosed_isBounded isClosed_univ hbdd
  exact isCompact_univ_iff.mp hcpt

end AccelerationTheorem
