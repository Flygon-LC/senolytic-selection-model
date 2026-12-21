"""Automated verification tests for senolytic_selection_model.py."""

from __future__ import annotations

import math

import numpy as np
import pytest

from senolytic_selection_model import (
    TissueRegimenParams,
    TwoStateParams,
    critical_interval,
    ecological_depletion_exact,
    iterate_plastic_map,
    plastic_fixed_point,
    run_all_benchmarks,
    simulate_tissue_regimen,
    simulate_two_state_pulses,
)


def test_ecological_depletion_matches_ode_simulation():
    """Analytical ecological-depletion formula matches numerical ODE simulation to 1e-10."""
    params = TwoStateParams(f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.0, tau_R=math.inf)
    exact = ecological_depletion_exact(n_pulses=6, f_R0=0.25, kappa_S=0.85, kappa_R=0.15)
    sim = simulate_two_state_pulses(params, n_pulses=6, delta_t=14.0)

    np.testing.assert_allclose(sim["clearance"], exact["clearance"], atol=1e-10, rtol=1e-10)
    np.testing.assert_allclose(sim["f_R_post"], exact["f_R_post"], atol=1e-10, rtol=1e-10)
    assert exact["clearance"][0] == pytest.approx(0.675, abs=1e-12)
    assert np.all(np.diff(exact["clearance"]) < 0)


def test_plastic_ratchet_bifurcation_threshold():
    """At phi=0, persistent enrichment exists iff delta_t < tau_R * ln(q_R / q_S)."""
    tau_R = 14.0
    dt_crit = critical_interval(tau_R=tau_R, kappa_S=0.85, kappa_R=0.15)
    assert dt_crit == pytest.approx(14.0 * math.log(0.85 / 0.15), rel=1e-12)

    x_below, c_below = plastic_fixed_point(dt_crit * 0.90, tau_R, 0.85, 0.15, phi=0.0)
    assert x_below > 0.02
    assert c_below < 0.85

    x_above, c_above = plastic_fixed_point(dt_crit * 1.10, tau_R, 0.85, 0.15, phi=0.0)
    assert x_above == 0.0
    assert c_above == pytest.approx(0.85, abs=1e-12)


def test_plastic_map_matches_ode_and_converges_to_fixed_point():
    """Continuous-time ODE matches exact pulse map to 1e-9 and converges to quadratic fixed point."""
    params = TwoStateParams(f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25, tau_R=14.0)
    for dt in (5.0, 14.0, 28.0, 56.0):
        sim = simulate_two_state_pulses(params, n_pulses=8, delta_t=dt, steps_per_cycle=20)
        mp = iterate_plastic_map(8, dt, 14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
        np.testing.assert_allclose(sim["f_R_pre"], mp["f_R_pre"], atol=1e-9, rtol=1e-9)
        np.testing.assert_allclose(sim["clearance"], mp["clearance"], atol=1e-9, rtol=1e-9)

        x_star, c_star = plastic_fixed_point(dt, 14.0, 0.85, 0.15, phi=0.25)
        mp_long = iterate_plastic_map(60, dt, 14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
        assert mp_long["f_R_pre"][-1] == pytest.approx(x_star, abs=1e-10)
        assert mp_long["clearance"][-1] == pytest.approx(c_star, abs=1e-10)


def test_holiday_spacing_restores_clearance():
    """Longer pulse spacing relative to tau_R monotonically improves steady-state clearance."""
    clearances = [
        plastic_fixed_point(dt, tau_R=14.0, kappa_S=0.85, kappa_R=0.15, phi=0.25)[1]
        for dt in (7.0, 14.0, 21.0, 35.0, 56.0)
    ]
    assert all(clearances[i] < clearances[i + 1] for i in range(len(clearances) - 1))


def test_untreated_tissue_is_exact_steady_state():
    """Untreated tissue control remains identically flat at H=1.0, f_HB=f_HB0, E=1.0."""
    for tau_p in (math.inf, 14.0):
        p = TissueRegimenParams(tau_plastic=tau_p)
        res = simulate_tissue_regimen("untreated", p)
        np.testing.assert_allclose(res["H_total"], 1.0, atol=1e-10)
        np.testing.assert_allclose(res["f_HB"], p.f_HB0, atol=1e-10)
        np.testing.assert_allclose(res["E"], 1.0, atol=1e-10)


def test_tissue_regimens_constitutive_vs_plastic_vs_cross_resistant():
    """Demonstrates mechanism-dependent regimen performance without competitive suppression."""
    p_const = TissueRegimenParams(tau_plastic=math.inf, cross_resistance=0.0)
    c_rep = simulate_tissue_regimen("repeat_A", p_const)
    c_alt = simulate_tissue_regimen("alternating_AB", p_const)
    c_esc = simulate_tissue_regimen("escalated_A", p_const)
    c_gui = simulate_tissue_regimen("residual_guided", p_const)

    # Repeat A enriches post-pulse H_B sharply above baseline (0.30) and leaves higher burden than A/B
    assert c_rep["metrics"]["post_pulse12_HB_fraction"] > 0.80
    assert c_alt["metrics"]["mean_harmful_burden"] < c_rep["metrics"]["mean_harmful_burden"] - 0.05
    assert c_alt["metrics"]["mean_HB_fraction"] < c_rep["metrics"]["mean_HB_fraction"] - 0.25
    # Escalated A severely violates essential-lineage safety floor (0.70)
    assert c_esc["metrics"]["min_essential_E"] < 0.35
    assert c_esc["metrics"]["essential_floor_violation"] > 0.20
    # Residual-guided strictly satisfies essential-lineage safety floor (zero violation)
    assert c_gui["metrics"]["min_essential_E"] >= p_const.E_floor - 1e-9
    assert c_gui["metrics"]["essential_floor_violation"] == 0.0
    assert c_gui["metrics"]["doses_administered"] < c_alt["metrics"]["doses_administered"]

    # High cross-resistance erodes alternating A/B advantage (worse than repeat A at chi=0.75)
    p_cross = TissueRegimenParams(tau_plastic=math.inf, cross_resistance=0.75)
    x_alt = simulate_tissue_regimen("alternating_AB", p_cross)
    assert x_alt["metrics"]["mean_harmful_burden"] > c_alt["metrics"]["mean_harmful_burden"] + 0.08
    assert x_alt["metrics"]["mean_harmful_burden"] > c_rep["metrics"]["mean_harmful_burden"]

    # Fast-relaxing plasticity: repeat A beats blind alternation when Drug B is narrower on H_A
    p_fast = TissueRegimenParams(tau_plastic=14.0, cross_resistance=0.0)
    f_rep = simulate_tissue_regimen("repeat_A", p_fast)
    f_alt = simulate_tissue_regimen("alternating_AB", p_fast)
    f_gui = simulate_tissue_regimen("residual_guided", p_fast)
    assert f_rep["metrics"]["mean_harmful_burden"] < f_alt["metrics"]["mean_harmful_burden"]
    assert f_gui["metrics"]["min_essential_E"] >= p_fast.E_floor - 1e-9


def test_summary_runner_produces_complete_payload():
    payload = run_all_benchmarks()
    assert "ecological_depletion_in_vitro" in payload
    assert "plastic_memory_threshold" in payload
    assert "tissue_constitutive_orthogonal_chi0" in payload
    assert "tissue_constitutive_cross_resistant_chi075" in payload
    assert "tissue_fast_plastic_tau14_chi0" in payload
