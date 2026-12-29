"""Run every registered check, symbolic and numerical, and report.

    python scripts/run_all.py            everything
    python scripts/run_all.py A C        only the blocks named

Exit code 0 if everything passes. Each script carries its own `assert`; what is collected
here is its exit code and its running time.
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

BLOCKS = [
    ("A", "Setting, cone and hypotheses", [
        ("check_quadric_selection.py", "the cone selected by the two hypotheses"),
        ("check_affine_clock.py", "ambient time as an affine parameter of the comoving lines"),
        ("check_minimality_and_k.py", "independence and minimality of the hypotheses"),
        ("check_curvature_range.py",
         "range of k: the edge is a sphere of areal radius sqrt(1 - k/4) at infinite redshift, on the equator at k = 2, with Ricci scalar -8k/((4 - k) t^2), so that k = 4 is excluded; for k > 4 the antipode is reached at a finite redshift"),
    ]),
    ("B", "The observer's reconstruction", [
        ("check_ricci_base.py", "R(t,0) = -6k H_0^2 and R_UU = 0 identically"),
        ("check_projection_parity.py",
         "no projection of a fixed sphere has a quadratic term: c_1 is an effect of "
         "the light cone, not of the curvature of a slice"),
        ("check_raychaudhuri_terms.py",
         "the five terms of Raychaudhuri: the congruence is geodesic, shear-free and "
         "irrotational, so the equation reduces to thetadot = -theta^2/3"),
        ("check_ricci_match.py", "the Ricci comparison that selects k = 1"),
        ("check_weyl_component.py", "the Weyl component, exactly, at k = 1"),
        ("check_weyl_series_k.py", "the Weyl component by series, general k"),
        ("check_weyl_invariant.py", "the Weyl invariant, truncating before contracting"),
        ("check_weyl_lean_conventions.py",
         "Weyl, Ricci and the scalar in the exact conventions of the Lean development"),
    ]),
    ("C", "Redshift and the base two-jet", [
        ("check_redshift.py", "1+z = t_0/(t_e sqrt(g00(r'_e))) from the homothety"),
        ("check_u_normalisation.py", "u = nu gamma', and not sqrt(k) gamma'"),
        ("check_base_jet_steps.py",
         "the steps of Appendix A: the arc has j = 2, the optical base D_M has j_base = k - 1"),
        ("check_ubase_all_k.py", "the comoving arc d(z) = z - z^2/2 + 0 z^3, for every k"),
        ("check_zhat_cosmography.py", "the emitter-observer exchange symmetry"),
        ("check_jbase.py", "the comoving cosmography: the arc has q = 0 and j = 2"),
        ("check_dbase_orders.py", "how far the k independence of the arc d(z) reaches"),
        ("check_approximate_homogeneity.py", "q_app = q_base - 2c_1, and the margin in s"),
        ("check_smooth_hypothesis.py",
         "what each hypothesis carries: linear expansion gives q_base = 0, the round slice gives the jerk"),
        ("check_qbase_of_k.py",
         "q_base = 0 for every k: j = 2 for the arc, j_base = k - 1 for the optical base"),
    ]),
    ("D", "The jet of the identification, and regularity", [
        ("projection_jet.py", "the jet of the identification"),
        ("check_proofs_bc.py", "the jet lemma and the attributed densities"),
        ("check_projection_regularity.py",
         "the C^2 dichotomy, and the inferred jet of two maps against the jet lemma"),
        ("check_odd_family.py", "the classical azimuthal maps are odd, hence c_1 = 0"),
        ("check_why_not_c2.py", "parity is broken by the light cone, not by the projection"),
        ("check_split_table.py",
         "the cumulants split into a slice term and a cone term; every entry of "
         "the split table, and the three classes as three divisions of the same "
         "total"),
        ("check_k_is_not_a_unit.py",
         "k is K/H^2 of the ambient slices, invariant under units; FLRW's k=+1 is a "
         "sign, the paper's k=1 is Omega_K=-1, the null cone"),
        ("check_local_density_selects_k.py",
         "at the observer the reconstruction is a w=-1/3 fluid with 8 pi G rho = "
         "3k H^2: k is the local density parameter, and critical density is k=1"),
        ("check_theorem_any_k.py",
         "the reconstruction is Lorentzian on its chart for every k in [1, 4), q_base = 0 and "
         "j_base = k - 1 for every k, and the radiation-free relations do not depend on k"),
        ("check_cone_cumulants.py",
         "with the factor read in the proper time tau/tau0 = 1/(1+z), the perspective factor has "
         "c_1 = alpha/(1+zeta) and varrho = gamma_k/(1+zeta) at k = 1, the conformal chart times "
         "(tau0/tau)^s has varrho = gamma_k/(6s); the positive factor that is not expansive lies below one on "
         "0.5275 < gamma' < 1.0357; the arctan envelope keeps F(d) > d for alpha > 0.038517"),
        ("check_projected_metric.py",
         "the reconstruction in comoving synchronous form, chi = log(1+z), D_M = S(chi); the projected "
         "metric: geodesic shear-free congruence, same redshift, D_L/(1+z) = D_app, and the curvature "
         "defect -16 c_1/chi at the observer"),
        ("check_arc_base.py",
         "the arc base: j_base = 2 is the sectional curvature of the reference space for every k; "
         "densities, locus and jerk independent of k; the double root at k = 1 is the artanh u_star = 2.416113; "
         "the reference Ricci scalar is -6k/tau^2 with D_M and -18/tau^2 with the arc"),
        ("check_edge_factor.py",
         "edge factors: 1/Delta a polynomial vanishing only at the edge gives Delta = (1 - gamma'/gamma_k)^(-n), "
         "c_1 = sqrt(k) n alpha/gamma_k > 0 and varrho = 1; a pole behind the observer gives c_1 < 0"),
        ("check_simple_pole_edge.py",
         "a simple pole on the edge in the angle or in the proper time: c_1 = sqrt(k) alpha/gamma_k and alpha "
         "(the perspective factor at zeta = 0); a pole simple in gamma'^2 gives c_1 = 0"),
        ("check_chronometers.py",
         "the comoving clocks: 38 chronometers with their covariance give H0 = 62.7 +- 2.3, 4.0 sigma below the "
         "distance ladder; subsets, source weights, and the ages of the oldest globular clusters"),
        ("check_hubble_readings.py",
         "a flat LCDM fit to clocks that follow H0(1+z) returns 1.084 H0 at the chronometer redshifts; joint chi2 "
         "of ladder, chronometers and Planck under three readings of the Planck numbers, floor 16.2 without Planck"),
        ("check_homothetic_clocks.py",
         "with a homothety whose orbits are the comoving lines, 1+z = s_0/s_e and the chronometers read "
         "H = (1+z)/s_0 for any lapse A(chi) and areal radius; a lapse depending on tau departs by 20 per cent"),
        ("check_plasma_clock_direction.py",
         "slower plasma clocks raise theta* and lower the LCDM age: clocks of g in the plasma inflate theta* by "
         "1.9 or more; age_LCDM = tau0 needs plasma clocks 2.2 per cent faster than the projected ones"),
        ("check_clock_viewpoints.py",
         "chronometers read with the clocks of g or with H_app: at H0 = 73.04 fixed chi2 = 45.2 and 26.6; consistency "
         "Q and full chi2 of ladder, chronometers, Planck and globular clusters for two ladder, two clock and three "
         "Planck readings"),
        ("check_integrated_time.py",
         "a lapse A(tau) = (1+z)/(tau0 H_app) keeps 1+z = tau0/tau, makes the chronometers read H_app and the radial "
         "coordinate give D_app (so no spatial projection is left); d ln A/d ln tau = q_app(z); keeping both "
         "applies the apparent history twice (distances +9 to +11 per cent)"),
        ("check_ladder_readings.py",
         "the ladder against the Planck age read as tau0, 2.1 sigma, and against the apparent-shape readings of the "
         "chronometers and the Planck age, mean 67.93 +- 0.11, 4.9 sigma"),
        ("check_split_lapse.py",
         "Appendix app:densities: a lapse joined to (1+z)/H_app by an exact C-infinity cutoff equals it bit for bit "
         "from z_b = 0.05 < 0.07 on, is 1 near the observer (R_uu = 0 with its derivatives), has a transient "
         "q_A = -1.24 in the junction, keeps the jet of g', gives the integrated-time acoustic horizon, and leaves the "
         "chronometer fit that of the apparent reading for z_b <= 0.07"),
        ("check_clock_escape_routes.py",
         "the cost of each way out of the chronometer test: a conical point of solid angle 0.74 x 4 pi, a "
         "formation drift of 0.7 Gyr by z = 1, a stellar-clock drift of 3.8e-11 per yr, or a lapse along the "
         "constant-tau slices, which the past cone cannot tell from the comoving extension"),
        ("check_lapse_continuation.py",
         "Proposition prop:extension, symbolic: for g_A = A^2 dtau^2 - tau^2 (dchi^2 + S^2 dOmega^2) the comoving "
         "congruence is geodesic, R_uu = 3 q_A H_A^2 with H_A = (1+z)/A, and d ln A/d ln tau = q_A for any A and S; "
         "numerical radial null geodesics for two lapses give 1+z = 1/tau_e and dchi/dtau = A/tau; the flat member "
         "needs dD_app/dz > 0 (A = 0 where it vanishes)"),
        ("check_chronometers_apparent.py",
         "the chronometers under Assumption ass:comoving-clocks read H_app (osculating comparator, Omega_m = "
         "0.306312): H0 = 68.74 +- 2.56, chi2 23.77, 1.55 sigma below the ladder; subsets 0.8-1.3 sigma; without "
         "correlations 1.3-1.6 sigma, without systematics 2.3-2.5 sigma; the globular clusters give 68.2-69.8; "
         "37 dof, eight Simon 2005 points, Loubser 2025b correlations 0.78-0.93, Delta chi2 = 0.2 to Omega_m = 0.315"),
        ("check_local_hubble_slope.py",
         "Section sec:localH0: a first-order coefficient lambda of the identification gives H0 = 1/(lambda tau0), "
         "q_app = q_base - 2 c1/lambda and A(1) = lambda; Omega_r^attr = (j_app - 1)/2, so the contact fixes j_app = 1; "
         "H0 t_A0 = 1 with q_app and j_app kept (b = 0.224321) moves D_M(1090) by +7.1 per cent at fixed tau0"),
        ("check_arc_inverse.py",
         "the exact inverse problem in the arc base: alpha_2 = -0.0951, and a positive exponent over the "
         "whole chart for the artanh envelope and for 0 <= w_5 <= 0.8399; the only solution bounded at the "
         "observer is the exact match, the others growing like C gamma_k/gamma'^2"),
        ("check_optical_base.py",
         "alternative: with the optical distance as base, q_base = 0 and j_base = k-1; c_1, the sign and the "
         "contact point c_1^* are unchanged, only the envelope coefficient the double root needs moves"),
        ("check_optical_exchange_symmetry.py",
         "alternative: the emitter-observer exchange symmetry is exact in the optical base, for every k"),
        ("check_optical_matching_and_envelope.py",
         "alternative: jet, densities, matching quadratic and critical envelope in the optical base, and the common-envelope bound in both bases"),
        ("check_optical_truncation_and_inverse.py",
         "the truncated fit against the cosmographic hierarchy in both bases (c_1, q, j), its dependence on the range of the fit, "
         "and the exact inverse problem in the optical base"),
        ("check_oblique_cone.py",
         "round slices do not give the cone by themselves: a tilted cone has round "
         "slices and straight causal comoving lines for k > 1; the radial comoving "
         "observers exclude it, and at k = 1 causality does"),
        ("check_redshift_from_homothety.py",
         "t d_t is a homothetic vector of the observer metric, so g(xi,p) is "
         "conserved along null geodesics and the redshift law follows"),
        ("check_expansive_is_independent.py",
         "the slice term is a consequence of regularity on the slices, while "
         "expansiveness is independent: a regular, positive factor giving an "
         "inferred acceleration can still contract inside the chart"),
        ("check_growth_local_vs_global.py",
         "of a growth condition, the value at the observer follows from the size "
         "law, while growth on the whole chart is independent and matters only "
         "for the sign at every finite distance"),
        ("check_past_is_smaller_from_metric.py",
         "the earlier slice is smaller: at a fixed comoving label the proper radial "
         "distance on the slice of ambient time t is t/t_0 of its value today, with no k "
         "and no curvature in it; the proper-time form tau/tau_0 is in check_projected_metric.py"),
        ("check_minimal_condition_and_alpha.py",
         "acceleration needs only d_gamma' Delta > 0 at the observer; the "
         "critical exponent is 1/6 + pi/27 exactly; and varrho = gamma_k/gamma_0 "
         "places the pole relative to the chart edge"),
        ("check_time_normalisation_law.py",
         "once the angular profile is fixed, q_app = 2m with m the time "
         "elasticity of the normalisation; the power law is the scale-free "
         "choice and is not the angular power class"),
        ("check_conformal_orders_and_envelope.py",
         "conformality graded by order: vacuous, then c_1 = 0, then the cubic at "
         "K/12; growth is independent of the first; and the two published "
         "envelopes are the inverse of the conformal chart"),
        ("check_general_conformal_factor.py",
         "for the conformal chart the variables separate: its angular profile is "
         "fixed and all "
         "the freedom is one function of time; the perspective family is not inside "
         "that class and parts from it at the cubic coefficient"),
        ("check_conformal_chart_any_curvature.py",
         "the conformal chart of a slice of constant curvature K has jet "
         "r + (K/12) r^3, so it expands exactly when K > 0; the exponent alpha "
         "moves the cubic coefficient and can never create the quadratic one"),
        ("check_stereographic_is_conformal.py",
         "conformality has one rotationally symmetric solution, rho = 2R tan(r/2R): "
         "the stereographic chart is the only one that preserves the angles an "
         "observer measures"),
        ("check_curvature_does_not_fix_growth.py",
         "positive curvature is a cubic effect and does not orient a projection: "
         "orthographic and equal-area contract; the pole is what makes the "
         "perspective maps expand"),
        ("check_c2_classification.py", "which functions are C^2 and which are not"),
        ("check_zeta_domain.py",
         "the extent of the slice confines the perspective pole to zeta in (-1,1], "
         "so c_1 >= alpha/2; regularity on the cone narrows it to Z_k, in check_cone_cumulants.py"),
        ("check_sign_derived.py",
         "the perspective factor gives c_1 = alpha/(1+zeta) for every k, positive whenever zeta > -1"),
        ("check_finite_baseline_sign.py",
         "the secant q_sec(D) < 0 at every finite D, including at c_1 = 0"),
        ("check_mock_observations.py",
         "simulated SNe Ia and CMB: q < 0 in every window, with c_1 = 0 exactly"),
        ("check_published_maps_inventory.py",
         "the 6 published projections fall in the single family and all give c_1 > 0"),
        ("check_two_mechanisms_differ.py",
         "the perspective c_1 carries no sqrt(k) and the pole c_1 does: they agree only at k = 1"),
        ("check_tprime_null_condition.py",
         "t'(0) = -nu t_0 comes from d log t = -dr', not from dt = -dr'"),
        ("check_dbase_series_z5.py",
         "the arc d(z) to z^5: the cubic vanishes and k enters only at fifth order"),
        ("check_adm_lapse.py",
         "the ADM lapse is N = sqrt(g00 + r'^2), not sqrt(g00): the cross term brings a shift"),
        ("check_dL_jet_coefficients.py",
         "d_L = z + (1/2+c_1)z^2 + (c_2-k/6)z^3: the jets, decoupled by order"),
        ("check_closedness_weakening.py",
         "homogeneity in the closedness lemma weakens to inf vol(B(x,r)) > 0"),
        ("check_general_no_cone.py",
         "without the cone: the shift q_app - q_base = -2c_1 survives, the numbers do not"),
        ("check_smooth_finite_time_insufficient.py",
         "smooth + finite time + affine clock does NOT give closedness: the cusp"),
        ("check_artanh_domain.py",
         "the domain of the artanh envelope: d_* = 0.9014 (alpha=1/2), 0.7306 (alpha=1)"),
        ("check_envelope_expansive.py",
         "which published envelopes satisfy F(u) >= u: arctan does NOT"),
        ("check_qsec_published_maps.py",
         "q_sec < 0 for ALL published projections: the composite, not the envelope"),
        ("check_weyl_cartan_independent.py",
         "Weyl by the Cartan route, with no Christoffels: confirms Appendices app:weyl and app:ricci"),
        ("check_cusp_is_dynamical.py",
         "the cusp as a dynamical manifold: V -> 0 yes, homogeneous no, compact no"),
        ("check_plain_vs_cumulant_ratio.py",
         "varrho = gamma_k(2D_2/D_1 - D_1): the plain ratio minus the parabola"),
        ("check_varrho_from_dL_interval.py",
         "varrho from (J_2,J_3) depends on j and w_3 only through j + 6k w_3"),
    ]),
    ("E", "The attributed densities", [
        ("check_family_free.py",
         "Omega_m and Omega_r as functions of (c_1, c_2), with no class assumed"),
    ]),
    ("F", "The class and the tangency", [
        ("check_general_theorem.py",
         "scale, slope and shift: the parabola of coefficient 1/2"),
        ("check_second_order_hypothesis.py", "the two-jet hypothesis, L_2 affine in L_1"),
        ("check_envelope_not_group.py", "the group is the inner factor, not the whole ratio"),
        ("check_general_reduction.py", "the tangency proposition with a generic f"),
        ("check_tangency_meaning.py", "the double root as a tangency"),
        ("check_hubble_omega.py", "the Hubble tension read in Omega_m and Omega_Lambda"),
        ("check_table_varrho.py", "every entry of Table tab:varrho and the comparison that follows it"),
        ("check_local_global_pairing.py", "local against local and global against global"),
        ("check_omega_q_identity.py",
         "Omega_m = 2(1+q_0)/3 is an identity of the comparator"),
        ("check_projection_independence.py",
         "what depends on the projection and what does not"),
        ("check_varrho_bound.py",
         "the bound on varrho from non-negativity of the densities"),
        ("check_envelope_constant.py", "the constant the envelope contributes is k w_3"),
        ("check_envelope_conditions.py",
         "the conditions on W: w_2 is degenerate with varrho; the critical envelope is an arctan"),
        ("check_sigma_t_envelope.py",
         "the sigma_t published in CQG 2023 (Appendix A of Ref. MonjoCS2023) is the radiation-free envelope of the arc base, in closed form"),
        ("check_prd2018_constants.py",
         "w_3 = -1/12 reproduces omega_r, omega_m and omega_Lambda of PRD 2018 (arc base), for every k"),
        ("check_c1_chain_rule.py",
         "alpha goes to the factor or to the exponent, never to both"),
        ("check_props_42_43_steps.py", "every step of Propositions 4.2 and 4.3"),
        ("check_jet_lemma_steps.py",
         "every step of the jet lemma, including the jet-to-coefficient dictionary"),
        ("check_pole_angle_family.py",
         "varrho = gamma_k/gamma_0: every projection of the programme in one family"),
        ("check_constant_impact.py",
         "which figures depend on that constant: none of the published ones"),
        ("check_general_family.py",
         "exp(alpha g) is not the most general form without the group law"),
        ("check_group_cauchy.py", "with the group law, Cauchy gives exp(alpha g)"),
    ]),
    ("G", "Tools", [
        ("verify_lemmas.py", "cross-check of the lemmas"),
    ]),
]


def main():
    want = [a.upper() for a in sys.argv[1:]] or [b[0] for b in BLOCKS]
    total = ok = 0
    failed = []
    t0 = time.time()
    for letter, title, items in BLOCKS:
        if letter not in want:
            continue
        print(f"\n{letter}. {title}")
        print("-" * 78)
        for script, what in items:
            # an entry may carry arguments
            parts = script.split()
            path = os.path.join(HERE, parts[0])
            if not os.path.exists(path):
                print(f"  {script:<34} ABSENT")
                failed.append(script)
                total += 1
                continue
            t = time.time()
            r = subprocess.run([sys.executable, path] + parts[1:],
                               capture_output=True, text=True)
            dt = time.time() - t
            total += 1
            if r.returncode == 0:
                ok += 1
                print(f"  {script:<34} ok    {dt:6.1f}s   {what}")
            else:
                failed.append(script)
                print(f"  {script:<34} FAIL  {dt:6.1f}s   {what}")
                tail = (r.stderr or r.stdout).strip().splitlines()[-3:]
                for line in tail:
                    print(f"       {line[:100]}")
    print("\n" + "=" * 78)
    print(f"{ok}/{total} checks pass in {time.time()-t0:.0f}s")
    if failed:
        print("failing: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
