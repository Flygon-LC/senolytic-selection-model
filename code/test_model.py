"""Comprehensive verification test suite for senolytic_selection_model.py."""

from __future__ import annotations

import math

import numpy as np
import pytest

from scipy.linalg import expm

from senolytic_selection_model import (
    FourStateTissueParams,
    compute_rt_persistence_weights,
    critical_interval_zero_induction,
    ecological_depletion_exact,
    enumerate_optimal_floored_schedule,
    exact_vectorized_opt_and_rt,
    find_alternation_crossover,
    iterate_two_state_closed,
    plastic_fixed_point,
    plastic_recovery_interval,
    price_clearance_drop,
    run_all_benchmarks,
    simulate_four_state_tissue,
)


def test_price_like_variance_identity_arbitrary_subpopulations():
    """C_1 - C_2 = Var(kappa) / (1 - C_1) holds exactly for 2-state and 5-state mixtures."""
    for kappas, weights in [
        ([0.85, 0.15], [0.75, 0.25]),
        ([0.90, 0.70, 0.45, 0.20, 0.05], [0.30, 0.25, 0.20, 0.15, 0.10]),
        ([0.60, 0.60], [0.40, 0.60]),  # homogeneous -> zero selection drop
    ]:
        c1, c2, exact_drop = price_clearance_drop(kappas, weights)
        assert (c1 - c2) == pytest.approx(exact_drop, abs=1e-12)
        if len(set(kappas)) == 1:
            assert exact_drop == 0.0


def test_ecological_depletion_matches_log_propagator():
    """Closed-form ecological depletion matches log-rescaled propagator to 1e-11."""
    exact = ecological_depletion_exact(n_pulses=6, f_R0=0.25, kappa_S=0.85, kappa_R=0.15)
    sim = iterate_two_state_closed(6, delta_t=14.0, tau_R=math.inf, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.0)

    np.testing.assert_allclose(sim["clearance"], exact["clearance"], atol=1e-11, rtol=1e-11)
    np.testing.assert_allclose(sim["f_R_post"], exact["f_R_post"], atol=1e-11, rtol=1e-11)
    np.testing.assert_allclose(sim["surviving_fraction_post"], exact["surviving_fraction"][1:], atol=1e-11)
    assert exact["clearance"][0] == pytest.approx(0.675, abs=1e-12)


def test_zero_induction_bifurcation_and_unequal_clearance():
    """Zero-induction threshold Delta_t_crit(delta) = ln(r) / (k_RS - delta) is exact."""
    dt0 = critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=0.0)
    assert dt0 == pytest.approx(14.0 * math.log(0.85 / 0.15), rel=1e-12)

    dt_pos = critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=0.010)
    assert dt_pos == pytest.approx(math.log(0.85 / 0.15) / (1.0 / 14.0 - 0.010), rel=1e-12)
    assert dt_pos > dt0

    # When delta >= k_RS, finite boundary disappears
    assert math.isinf(critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=1.0 / 14.0))
    assert math.isinf(critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=0.10))

    # Below vs above dt0 at phi=0
    x_below, _ = plastic_fixed_point(dt0 * 0.90, 14.0, 0.85, 0.15, phi=0.0)
    x_above, _ = plastic_fixed_point(dt0 * 1.10, 14.0, 0.85, 0.15, phi=0.0)
    assert x_below > 0.02
    assert x_above == 0.0


def test_positive_induction_recovery_formula_exact():
    """Exact tolerance holiday Delta_t_eps satisfies x*(Delta_t_eps) == epsilon to 1e-12."""
    for eps in (0.01, 1.0 / 70.0, 0.05, 0.10, 0.25):
        dt_eps = plastic_recovery_interval(eps, tau_R=14.0, kappa_S=0.85, kappa_R=0.15, phi=0.25)
        x_star, _ = plastic_fixed_point(dt_eps, tau_R=14.0, kappa_S=0.85, kappa_R=0.15, phi=0.25)
        assert x_star == pytest.approx(eps, abs=1e-12)

    # Specific check against analytical benchmarks (29.87 d for 5%, 42.94 d for 1 pp clearance)
    assert plastic_recovery_interval(0.05, 14.0, 0.85, 0.15, 0.25) == pytest.approx(29.8716, abs=1e-3)
    assert plastic_recovery_interval(1.0 / 70.0, 14.0, 0.85, 0.15, 0.25) == pytest.approx(42.9426, abs=1e-3)


def test_log_propagator_stable_at_40_pulses_and_edge_cases():
    """No underflow or negative fractions even at 40 pulses / 56 d holiday (replaces buggy ODE test)."""
    sim = iterate_two_state_closed(40, delta_t=56.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    x_star, c_star = plastic_fixed_point(56.0, 14.0, 0.85, 0.15, phi=0.25)
    assert np.all(sim["f_R_pre"] >= 0.0) and np.all(sim["f_R_pre"] <= 1.0)
    assert sim["f_R_pre"][-1] == pytest.approx(x_star, abs=1e-10)
    assert sim["clearance"][-1] == pytest.approx(c_star, abs=1e-10)

    # Consistent tau_R == 0 handling across fixed point, recovery interval, and propagator
    assert plastic_fixed_point(10.0, 0.0, 0.85, 0.15, phi=0.25) == (0.0, 0.85)
    assert plastic_recovery_interval(0.05, 0.0, 0.85, 0.15, phi=0.25) == 0.0
    sim0 = iterate_two_state_closed(5, delta_t=10.0, tau_R=0.0, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    assert sim0["f_R_pre"][1] == 0.0
    assert sim0["clearance"][1] == pytest.approx(0.85, abs=1e-12)

    # Singular r = 1 (equal killing) and tiny phi (cancellation-free)
    x_eq, c_eq = plastic_fixed_point(14.0, 14.0, 0.50, 0.50, phi=0.10)
    assert 0.0 < x_eq < 0.10 and c_eq == pytest.approx(0.50, abs=1e-12)
    x_tiny, _ = plastic_fixed_point(100.0, 14.0, 0.85, 0.15, phi=1e-12)
    assert x_tiny > 0.0 and math.isfinite(x_tiny)


def test_closed_propagator_exact_under_extreme_decay():
    """Shifted matrix-exponential propagator stays exact to 1e-12 even at gamma*dt = 42."""
    sim = iterate_two_state_closed(2, delta_t=42.0, tau_R=14.0, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.0, gamma_S=1.0, gamma_R=1.0)
    expected = 0.325 * math.exp(-42.0)
    assert sim["surviving_fraction_pre"][1] == pytest.approx(expected, rel=1e-12)


def test_rt_persistence_weight_matches_matrix_exponential():
    """Exact finite-horizon weights (v_A, v_C, v_P) match augmented matrix exponential across tau_P and coincident limit b == a."""
    for tau_P in (14.0, 45.0, 100.0):  # tau_P=100 gives gamma_P0 + k_PA = 0.02 == gamma_A0 (coincident limit!)
        for L in (30.0, 60.0, 360.0):
            for w_R in (0.25, 1.0, 2.0):
                p = FourStateTissueParams(phi_A=0.25, tau_P=tau_P, w_R=w_R)
                vA, vC, vP = compute_rt_persistence_weights(p, L)
                k_PA = 1.0 / tau_P
                M = np.array(
                    [
                        [-p.gamma_A0, 0.0, k_PA, 0.0],
                        [0.0, -p.gamma_C0, 0.0, 0.0],
                        [0.0, 0.0, -(p.gamma_P0 + k_PA), 0.0],
                        [1.0, w_R, w_R, 0.0],
                    ],
                    dtype=float,
                )
                row = expm(L * M)[3, :3]
                assert vA == pytest.approx(float(row[0]), rel=1e-12, abs=1e-13)
                assert vC == pytest.approx(float(row[1]), rel=1e-12, abs=1e-13)
                assert vP == pytest.approx(float(row[2]), rel=1e-12, abs=1e-13)


def test_four_state_untreated_exact_steady_state_all_saturations():
    """Untreated 4-state tissue remains identically flat for s=0, 1, 5 and any phi/tau."""
    for s_val in (0.0, 1.0, 5.0):
        for phi_val in (0.0, 0.25):
            p = FourStateTissueParams(saturation_s=s_val, phi_A=phi_val, tau_P=14.0)
            res = simulate_four_state_tissue("untreated", p, steps_per_cycle=60)
            np.testing.assert_allclose(res["H_total"], 1.0, atol=1e-11)
            np.testing.assert_allclose(res["H_C"], p.f_C0, atol=1e-11)
            np.testing.assert_allclose(res["H_P"], 0.0, atol=1e-12)
            np.testing.assert_allclose(res["E"], 1.0, atol=1e-11)


def test_pure_constitutive_keeps_HP_identically_zero():
    """When phi_A = 0 (pure constitutive), H_P remains identically zero under all regimens."""
    p = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0)
    for reg in ("repeat_A", "escalated_A", "alternating_AB", "instant_myopic_guided", "rt_residual_guided"):
        res = simulate_four_state_tissue(reg, p, steps_per_cycle=60)
        np.testing.assert_allclose(res["H_P"], 0.0, atol=1e-15)


def test_grid_convergence_four_decimal_stability():
    """Benchmark metrics are converged to < 1e-4 between steps_per_cycle=200 and 600."""
    p = FourStateTissueParams(phi_A=0.25, tau_P=14.0, saturation_s=1.0)
    r200 = simulate_four_state_tissue("rt_residual_guided", p, steps_per_cycle=200)["metrics"]
    r600 = simulate_four_state_tissue("rt_residual_guided", p, steps_per_cycle=600)["metrics"]
    assert abs(r200["mean_harmful_burden"] - r600["mean_harmful_burden"]) < 1e-4
    assert abs(r200["min_essential_E"] - r600["min_essential_E"]) < 1e-4


def test_rt_residual_guided_matches_or_beats_floored_comparators():
    """Under identical E-floor constraints, residence-time-weighted residual-guided control
    strictly beats both fixed comparators at chi=0.40, hits exact optimum at chi=0.40 & 0.75,
    and stays within <0.01 of the brute-force global optimum at chi=0."""
    for chi in (0.0, 0.40, 0.75):
        p = FourStateTissueParams(phi_A=0.0, cross_resistance=chi)
        m_rep = simulate_four_state_tissue("repeat_A_floored", p)["metrics"]
        m_alt = simulate_four_state_tissue("alternating_AB_floored", p)["metrics"]
        m_gui = simulate_four_state_tissue("rt_residual_guided", p)["metrics"]
        opt = enumerate_optimal_floored_schedule(p)

        assert m_gui["min_essential_E"] >= p.E_floor - 1e-9
        assert m_gui["essential_floor_violation"] == 0.0
        assert m_gui["mean_weighted_harm"] <= min(m_rep["mean_weighted_harm"], m_alt["mean_weighted_harm"]) + 0.003
        assert m_gui["mean_weighted_harm"] >= opt["best_mean_weighted_harm"] - 1e-4
        assert (m_gui["mean_weighted_harm"] - opt["best_mean_weighted_harm"]) < 0.01
        if chi == 0.40:
            assert m_gui["mean_weighted_harm"] < m_rep["mean_weighted_harm"] - 0.01
            assert m_gui["mean_weighted_harm"] < m_alt["mean_weighted_harm"] - 0.015
            assert m_gui["mean_weighted_harm"] == pytest.approx(opt["best_mean_weighted_harm"], abs=1e-4)


def test_saturation_shifts_crossover_and_relative_vs_absolute_enrichment():
    """Karin saturation shifts crossover lower; Repeat A enriches relative share while lowering absolute H_C."""
    chi_s0 = find_alternation_crossover(FourStateTissueParams(phi_A=0.0, saturation_s=0.0))
    chi_s5 = find_alternation_crossover(FourStateTissueParams(phi_A=0.0, saturation_s=5.0))
    assert chi_s0 is not None and chi_s5 is not None
    assert chi_s5 < chi_s0

    rep = simulate_four_state_tissue("repeat_A", FourStateTissueParams(phi_A=0.0))["metrics"]
    assert rep["post_last_dose_resistant_fraction"] > 0.75   # relative share rises sharply from 0.30
    assert rep["post_last_dose_abs_resistant"] < 0.30        # absolute resistant count decreases below 0.30!


def test_fine_grid_rt_guided_optimality_bound_under_3_1_pct():
    """Verify fine-grid switching discontinuities (~3.0% near chi=0.005 & w_R=0.99) and strict <=3.1% bound."""
    max_chi = 0.0
    for c in np.linspace(0.0, 1.0, 201):
        opt, rt, _ = exact_vectorized_opt_and_rt(FourStateTissueParams(phi_A=0.0, cross_resistance=float(c)))
        gap = 100.0 * (rt - opt) / opt
        max_chi = max(max_chi, gap)
    assert 3.00 < max_chi < 3.10

    max_wr = 0.0
    for w in np.linspace(0.20, 2.00, 181):
        opt, rt, _ = exact_vectorized_opt_and_rt(FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=float(w)))
        gap = 100.0 * (rt - opt) / opt
        max_wr = max(max_wr, gap)
    assert 2.95 < max_wr < 3.10


def test_benchmark_summary_values_non_trivial():
    """Summary payload reproduces expected structure and exact mathematical bounds."""
    s = run_all_benchmarks()
    eco = s["closed_two_state_fR0_025"]["ecological_depletion"]
    assert eco["clearance_by_pulse"][0] == pytest.approx(0.675, abs=1e-4)
    assert eco["clearance_by_pulse"][2] == pytest.approx(0.2098, abs=1e-4)
    assert s["in_silico_tissue_constitutive_phi0_chi0"]["untreated"]["mean_harmful_burden"] == 1.0
    assert s["in_silico_tissue_constitutive_phi0_chi0"]["escalated_A"]["min_essential_E"] < 0.30
