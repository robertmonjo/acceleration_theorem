/-
Axiom audit of the development: prints the axioms each public theorem depends on.

If a line shows `sorryAx`, that result is NOT proved. The only acceptable axioms are the three
standard ones of Lean: `propext`, `Classical.choice`, `Quot.sound`.

One `#print axioms` line per public `theorem` declaration of `AccelerationTheorem/` (139 in all).
The 7 `private theorem` auxiliaries of `HyperconeChart.lean` cannot be named from here; they
are covered through the public theorems that use them.
-/
import AccelerationTheorem

-- JetLemma
#print axioms AccelerationTheorem.cosmographic_roundtrip_q
#print axioms AccelerationTheorem.cosmographic_roundtrip_j
#print axioms AccelerationTheorem.B2Of_injective
#print axioms AccelerationTheorem.compose_expansion
#print axioms AccelerationTheorem.qApp_eq
#print axioms AccelerationTheorem.jApp_eq
#print axioms AccelerationTheorem.qApp_affine_in_base
#print axioms AccelerationTheorem.qApp_at_base
#print axioms AccelerationTheorem.jApp_at_base
#print axioms AccelerationTheorem.jApp_optical
#print axioms AccelerationTheorem.jApp_arc
#print axioms AccelerationTheorem.qOf_optical_base
#print axioms AccelerationTheorem.jOf_optical_base
#print axioms AccelerationTheorem.jOf_arc
#print axioms AccelerationTheorem.c1_of_q0
#print axioms AccelerationTheorem.c2_of_j0
#print axioms AccelerationTheorem.qApp_le_qBase
#print axioms AccelerationTheorem.qApp_nonpos
#print axioms AccelerationTheorem.qApp_neg

-- ProjectionFactor
#print axioms AccelerationTheorem.hasDerivAt_pow_factor
#print axioms AccelerationTheorem.uVar_expansion
#print axioms AccelerationTheorem.c1Of_nonneg
#print axioms AccelerationTheorem.qApp_of_c1_nonpos
#print axioms AccelerationTheorem.qApp_of_c1_neg
#print axioms AccelerationTheorem.qSec_neg
#print axioms AccelerationTheorem.qSec_eq_zero_iff
#print axioms AccelerationTheorem.uVar_gt
#print axioms AccelerationTheorem.expansive_of_envelope

-- Closedness
#print axioms AccelerationTheorem.closedBall_disjoint_of_dist_gt
#print axioms AccelerationTheorem.card_mul_le_measure_univ
#print axioms AccelerationTheorem.card_le_real_bound
#print axioms AccelerationTheorem.exists_maximal_separated
#print axioms AccelerationTheorem.exists_mem_dist_le
#print axioms AccelerationTheorem.compactSpace_of_ballFloor

-- Densities
#print axioms AccelerationTheorem.hAppCoeffs_from_jet
#print axioms AccelerationTheorem.OmegaM_optical
#print axioms AccelerationTheorem.OmegaR_optical
#print axioms AccelerationTheorem.OmegaLambda_optical
#print axioms AccelerationTheorem.densities_match_order_one
#print axioms AccelerationTheorem.densities_match_order_two
#print axioms AccelerationTheorem.quadratic_part_is_half_square
#print axioms AccelerationTheorem.densities_unique
#print axioms AccelerationTheorem.locus_optical
#print axioms AccelerationTheorem.OmegaM_arc
#print axioms AccelerationTheorem.OmegaR_arc
#print axioms AccelerationTheorem.OmegaLambda_arc
#print axioms AccelerationTheorem.locus_arc
#print axioms AccelerationTheorem.OmegaR_eq_zero_iff
#print axioms AccelerationTheorem.OmegaM_on_locus
#print axioms AccelerationTheorem.OmegaLambda_on_locus
#print axioms AccelerationTheorem.jApp_on_locus
#print axioms AccelerationTheorem.OmegaR_eq_three_mul_gap

-- Reduction
#print axioms AccelerationTheorem.second_deriv_nonneg_of_isLocalMin
#print axioms AccelerationTheorem.tangency_deriv_eq
#print axioms AccelerationTheorem.tangency_second_deriv_le
#print axioms AccelerationTheorem.gammaK_pos
#print axioms AccelerationTheorem.gammaK_gt
#print axioms AccelerationTheorem.gammaK_one
#print axioms AccelerationTheorem.c1Crit_pos
#print axioms AccelerationTheorem.qCrit_neg
#print axioms AccelerationTheorem.qCrit_at_one
#print axioms AccelerationTheorem.c1Crit_eq_varpi
#print axioms AccelerationTheorem.OmegaR_on_powerClass
#print axioms AccelerationTheorem.OmegaR_at_c1Crit
#print axioms AccelerationTheorem.attributed_radiation_min
#print axioms AccelerationTheorem.double_root_iff
#print axioms AccelerationTheorem.OmegaR_on_powerClass_arc
#print axioms AccelerationTheorem.OmegaR_at_c1Crit_arc
#print axioms AccelerationTheorem.attributed_radiation_min_arc
#print axioms AccelerationTheorem.double_root_iff_arc
#print axioms AccelerationTheorem.w3Crit_arc_pos
#print axioms AccelerationTheorem.w3Crit_neg
#print axioms AccelerationTheorem.varpi_one
#print axioms AccelerationTheorem.double_root_at_one
#print axioms AccelerationTheorem.double_root_at_one_arc
#print axioms AccelerationTheorem.sub_cube_div_six_le_sin
#print axioms AccelerationTheorem.sin_mul_bound
#print axioms AccelerationTheorem.w3_factor
#print axioms AccelerationTheorem.w3CritArc_one
#print axioms AccelerationTheorem.w3CritArc_lt_one
#print axioms AccelerationTheorem.double_root_arc_largest_at_one

-- MainTheorem
#print axioms AccelerationTheorem.Reconstruction.qApp_le_qBase
#print axioms AccelerationTheorem.Reconstruction.qApp_shift
#print axioms AccelerationTheorem.Reconstruction.jApp_shift
#print axioms AccelerationTheorem.Reconstruction.qApp_eq_neg_two_c1
#print axioms AccelerationTheorem.Reconstruction.qApp_nonpos
#print axioms AccelerationTheorem.Reconstruction.qApp_neg
#print axioms AccelerationTheorem.Reconstruction.jApp_eq
#print axioms AccelerationTheorem.Reconstruction.c1_observable
#print axioms AccelerationTheorem.Reconstruction.c2_observable
#print axioms AccelerationTheorem.Reconstruction.densities
#print axioms AccelerationTheorem.Reconstruction.OmegaM_from_qApp
#print axioms AccelerationTheorem.Reconstruction.jApp_on_locus_eq_one
#print axioms AccelerationTheorem.qApp_neg_of_small_base

-- Curvature
#print axioms AccelerationTheorem.Curvature.christoffel_neg_metric
#print axioms AccelerationTheorem.Curvature.riemannUp_antisymm
#print axioms AccelerationTheorem.Curvature.riemannUp_of_christoffel_eq
#print axioms AccelerationTheorem.Curvature.ricci_neg_riemann
#print axioms AccelerationTheorem.Curvature.scal_neg_metric
#print axioms AccelerationTheorem.Curvature.riemannDown_neg_metric
#print axioms AccelerationTheorem.Curvature.weyl_antisymm
#print axioms AccelerationTheorem.Curvature.weyl_neg_metric
#print axioms AccelerationTheorem.Curvature.weyl_neg_riemann
#print axioms AccelerationTheorem.Curvature.weyl_flip_ambiguous
#print axioms AccelerationTheorem.Curvature.ricci_decides

-- HyperconeChart
#print axioms AccelerationTheorem.Hypercone.two_sub_cos_ne_zero
#print axioms AccelerationTheorem.Hypercone.two_sub_cos_pos
#print axioms AccelerationTheorem.Hypercone.gm_symm
#print axioms AccelerationTheorem.Hypercone.gi_symm
#print axioms AccelerationTheorem.Hypercone.gi_mul_gm
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_gm_time
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_gm_angle
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_gm_polar
#print axioms AccelerationTheorem.Hypercone.christoffel_eq_Gam
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_Gam_time
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_D
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_divD
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_cot
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_Gam_angle
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_Gam_azimuth
#print axioms AccelerationTheorem.Hypercone.hasDerivAt_Gam_polar

-- Regularity
#print axioms AccelerationTheorem.e₁_unit
#print axioms AccelerationTheorem.e₂_unit
#print axioms AccelerationTheorem.limitBracket_112
#print axioms AccelerationTheorem.limitBracket_112_e₁
#print axioms AccelerationTheorem.limitBracket_112_e₂
#print axioms AccelerationTheorem.limitBracket_not_constant
#print axioms AccelerationTheorem.prefactor_eq_zero_of_limit_exists
#print axioms AccelerationTheorem.limit_direction_independent_of_prefactor_eq_zero
#print axioms AccelerationTheorem.regularity_dichotomy
#print axioms AccelerationTheorem.qApp_zero_of_dichotomy

-- HyperconeCurvature
#print axioms AccelerationTheorem.Hypercone.ricci_eq_RicC
#print axioms AccelerationTheorem.Hypercone.ricci_tt_zero
#print axioms AccelerationTheorem.Hypercone.scal_eq
#print axioms AccelerationTheorem.Hypercone.scal_at_observer
#print axioms AccelerationTheorem.Hypercone.rdn_tgtg_zero
#print axioms AccelerationTheorem.Hypercone.weyl_tgtg
#print axioms AccelerationTheorem.Hypercone.weyl_tgtg_pos
#print axioms AccelerationTheorem.Hypercone.weyl_tgtg_time_independent
