"""Minimal two-compartment and multi-senotype repeated-pulse selection model.

Companion reproducible code for:
    Bradshaw, A. D. (2026). "Senolytic selection without proliferation:
    why repeated killing can reshape the residual senescent-cell pool."

Scientific scope
----------------
This module implements minimal, analytically transparent compartmental models
of non-proliferating senescent-cell pools subjected to intermittent
("hit-and-run") senolytic pulses. It is a theoretical and experimental-design
framework for distinguishing selection mechanisms and comparing scheduling
rules, not a clinical dosing calculator.

Key analytical results verified in test_model.py
------------------------------------------------
1. Pure ecological depletion (no division, no plasticity, no influx):
   After n identical pulses with survival fractions q_S = 1 - kappa_S and
   q_R = 1 - kappa_R (q_S < q_R), the resistant fraction is
       f_R(n) = 1 / [1 + ((1 - f_R0) / f_R0) * (q_S / q_R)^n],
   and pulse-(n+1) apparent clearance decays strictly monotonically to kappa_R.
2. Reversible plastic state protection with relaxation time tau_R = 1 / k_RS
   and inter-pulse interval Delta_t (in vitro, eta = 0, gamma_S = gamma_R,
   k_SR = 0): let alpha = exp(-Delta_t / tau_R) and r = q_R / q_S > 1.
   The pre-pulse resistant fraction x_k satisfies the exact map
       x_{k+1} = alpha * [r * x_k + phi * (1 - x_k)] / [r * x_k + (1 - x_k)].
   When induction phi = 0, a non-zero persistent resistant state is sustained
   if and only if
       alpha * r > 1   <=>   Delta_t < tau_R * ln((1 - kappa_R) / (1 - kappa_S)).
   When phi > 0, the unique positive fixed point solves
       (r - 1) * x^2 + [1 - alpha * (r - phi)] * x - alpha * phi = 0.
3. In vivo tissue turnover initialized at exact untreated steady state
   (H_A* + H_B* = 1, E* = 1) with two harmful senotypes (H_A, H_B), tunable
   cross-resistance chi in [0, 1], and a structurally essential p16-high
   lineage E (Grosse et al., 2020) protected by an exact one-step safety gate
   (1 - kappa_E) * E >= E_floor.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.integrate import solve_ivp


# ---------------------------------------------------------------------------
# 1. Exact analytical functions for the minimal 2-compartment S/R pulse model
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TwoStateParams:
    """Parameters for the minimal sensitive (S) / resistant (R) pulse model."""

    f_R0: float = 0.25        # Initial resistant fraction before pulse 1
    kappa_S: float = 0.85     # Drug A kill fraction on sensitive state S
    kappa_R: float = 0.15     # Drug A kill fraction on resistant state R
    phi: float = 0.0          # Drug-induced S -> R conversion fraction among surviving S
    tau_R: float = 14.0       # State-memory relaxation time constant (days), tau_R = 1 / k_RS
    k_SR: float = 0.0         # Spontaneous baseline S -> R rate (1/day)
    eta: float = 0.0          # Upstream new senescent-cell entry rate (normalized/day)
    p0: float = 0.25          # Resistant fraction among newly entering senescent cells
    gamma_S: float = 0.0      # Endogenous immune clearance rate of S (1/day)
    gamma_R: float = 0.0      # Endogenous immune clearance rate of R (1/day)

    @property
    def q_S(self) -> float:
        return 1.0 - self.kappa_S

    @property
    def q_R(self) -> float:
        return 1.0 - self.kappa_R

    @property
    def survival_ratio(self) -> float:
        return self.q_R / self.q_S


def ecological_depletion_exact(
    n_pulses: int,
    f_R0: float = 0.25,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
) -> Dict[str, np.ndarray]:
    """Exact closed-form trajectory for pure ecological depletion (no division/plasticity/influx)."""
    q_S = 1.0 - kappa_S
    q_R = 1.0 - kappa_R
    ratio = q_S / q_R

    cycles = np.arange(0, n_pulses + 1)
    if f_R0 <= 0.0:
        f_R = np.zeros_like(cycles, dtype=float)
    elif f_R0 >= 1.0:
        f_R = np.ones_like(cycles, dtype=float)
    else:
        odds0 = (1.0 - f_R0) / f_R0
        f_R = 1.0 / (1.0 + odds0 * (ratio ** cycles))

    clearance = kappa_S * (1.0 - f_R[:-1]) + kappa_R * f_R[:-1]
    total_surviving = (1.0 - f_R0) * (q_S ** cycles) + f_R0 * (q_R ** cycles)

    return {
        "cycles": cycles,
        "f_R_pre": f_R[:-1],
        "f_R_post": f_R[1:],
        "clearance": clearance,
        "total_surviving": total_surviving,
    }


def critical_interval(tau_R: float, kappa_S: float = 0.85, kappa_R: float = 0.15) -> float:
    """Exact ratchet threshold Delta_t_crit = tau_R * ln((1 - kappa_R) / (1 - kappa_S))."""
    q_S = 1.0 - kappa_S
    q_R = 1.0 - kappa_R
    return float(tau_R * math.log(q_R / q_S))


def plastic_fixed_point(
    delta_t: float,
    tau_R: float,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
    phi: float = 0.0,
) -> Tuple[float, float]:
    """Exact steady-state pre-pulse resistant fraction x* and steady-state clearance C*.

    Solves (r - 1) x^2 + [1 - alpha (r - phi)] x - alpha * phi = 0 on [0, 1],
    where alpha = exp(-delta_t / tau_R) and r = (1 - kappa_R) / (1 - kappa_S).
    """
    q_S = 1.0 - kappa_S
    q_R = 1.0 - kappa_R
    r = q_R / q_S
    if tau_R > 0 and math.isfinite(tau_R):
        alpha = math.exp(-delta_t / tau_R)
    elif math.isinf(tau_R):
        alpha = 1.0
    else:
        alpha = 0.0

    if phi == 0.0:
        if alpha * r <= 1.0:
            x_star = 0.0
        else:
            x_star = (alpha * r - 1.0) / (r - 1.0)
    else:
        a = r - 1.0
        b = 1.0 - alpha * (r - phi)
        c = -alpha * phi
        disc = max(0.0, b * b - 4.0 * a * c)
        x_star = (-b + math.sqrt(disc)) / (2.0 * a)

    x_star = min(max(x_star, 0.0), 1.0)
    c_star = kappa_S * (1.0 - x_star) + kappa_R * x_star
    return x_star, c_star


def iterate_plastic_map(
    n_pulses: int,
    delta_t: float,
    tau_R: float,
    f_R0: float = 0.05,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
    phi: float = 0.25,
) -> Dict[str, np.ndarray]:
    """Exact compositional pulse-to-pulse recurrence (free of absolute-count underflow)."""
    q_S = 1.0 - kappa_S
    q_R = 1.0 - kappa_R
    r = q_R / q_S
    alpha = math.exp(-delta_t / tau_R) if (tau_R > 0 and math.isfinite(tau_R)) else 1.0

    x = float(f_R0)
    fR_pre: List[float] = []
    fR_post: List[float] = []
    clearance: List[float] = []

    for _ in range(n_pulses):
        fR_pre.append(x)
        clearance.append(kappa_S * (1.0 - x) + kappa_R * x)
        x_post = (r * x + phi * (1.0 - x)) / (r * x + (1.0 - x))
        fR_post.append(x_post)
        x = alpha * x_post

    return {
        "f_R_pre": np.asarray(fR_pre, dtype=float),
        "f_R_post": np.asarray(fR_post, dtype=float),
        "clearance": np.asarray(clearance, dtype=float),
    }


def simulate_two_state_pulses(
    params: TwoStateParams,
    n_pulses: int = 8,
    delta_t: float = 14.0,
    steps_per_cycle: int = 100,
) -> Dict[str, np.ndarray]:
    """Simulate the continuous-time 2-state S/R ODE model with discrete senolytic pulses."""
    k_RS = (1.0 / params.tau_R) if (params.tau_R > 0 and math.isfinite(params.tau_R)) else 0.0

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        S, R = y
        dS = (1.0 - params.p0) * params.eta - params.gamma_S * S - params.k_SR * S + k_RS * R
        dR = params.p0 * params.eta - params.gamma_R * R + params.k_SR * S - k_RS * R
        return np.array([dS, dR], dtype=float)

    S = 1.0 - params.f_R0
    R = params.f_R0

    t_hist: List[float] = []
    S_hist: List[float] = []
    R_hist: List[float] = []
    fR_pre: List[float] = []
    fR_post: List[float] = []
    clearance: List[float] = []
    N_pre: List[float] = []
    N_post: List[float] = []

    for k in range(n_pulses):
        t0 = k * delta_t
        N_before = S + R
        f_before = R / N_before if N_before > 1e-300 else 0.0
        fR_pre.append(f_before)
        N_pre.append(N_before)

        t_hist.append(t0)
        S_hist.append(S)
        R_hist.append(R)

        S_surv = params.q_S * S
        R_surv = params.q_R * R
        S_after = (1.0 - params.phi) * S_surv
        R_after = R_surv + params.phi * S_surv
        N_after = S_after + R_after

        clearance.append(1.0 - (N_after / N_before) if N_before > 1e-300 else 0.0)
        fR_post.append(R_after / N_after if N_after > 1e-300 else 0.0)
        N_post.append(N_after)

        S, R = S_after, R_after

        t_eval = np.linspace(t0, t0 + delta_t, steps_per_cycle + 1)
        sol = solve_ivp(rhs, (t0, t0 + delta_t), [S, R], t_eval=t_eval, rtol=1e-11, atol=1e-15)
        t_hist.extend(sol.t.tolist())
        S_hist.extend(sol.y[0].tolist())
        R_hist.extend(sol.y[1].tolist())
        S, R = float(sol.y[0, -1]), float(sol.y[1, -1])

    t_arr = np.asarray(t_hist, dtype=float)
    S_arr = np.asarray(S_hist, dtype=float)
    R_arr = np.asarray(R_hist, dtype=float)
    N_arr = S_arr + R_arr
    fR_arr = np.divide(R_arr, N_arr, out=np.zeros_like(N_arr), where=N_arr > 1e-300)

    return {
        "t": t_arr,
        "S": S_arr,
        "R": R_arr,
        "N": N_arr,
        "f_R": fR_arr,
        "f_R_pre": np.asarray(fR_pre, dtype=float),
        "f_R_post": np.asarray(fR_post, dtype=float),
        "clearance": np.asarray(clearance, dtype=float),
        "N_pre": np.asarray(N_pre, dtype=float),
        "N_post": np.asarray(N_post, dtype=float),
    }


# ---------------------------------------------------------------------------
# 2. Multi-senotype in vivo tissue model initialized at exact steady state
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class TissueRegimenParams:
    """In vivo tissue-context model at exact untreated steady state (H_A* + H_B* = 1, E* = 1).

    Influx rates are pinned to exact untreated equilibrium:
        eta_A = gamma_HA * (1 - f_HB0),   eta_B = gamma_HB * f_HB0,
    so untreated trajectories stay identically flat at H_total = 1.0, f_HB = f_HB0, E = 1.0.
    """

    f_HB0: float = 0.30            # Untreated steady-state Drug-A-resistant harmful fraction
    gamma_HA: float = 0.020        # Endogenous clearance of H_A (1/day; 50-day mean residence)
    gamma_HB: float = 0.010        # Slower immune clearance of immune-evasive H_B (100-day mean)
    phi_induce: float = 0.20       # Drug-A-induced H_A -> H_B conversion among surviving H_A
    tau_plastic: float = math.inf  # Relaxation timescale H_B -> H_A (inf = constitutive senotypes)
    kappa_hi: float = 0.85         # Primary-target kill fraction
    kappa_lo: float = 0.10         # Resistant-subpopulation kill fraction
    kappa_B_on_HA: float = 0.25    # Drug B collateral kill on H_A
    cross_resistance: float = 0.0  # chi in [0, 1]: 0 = orthogonal Drug B; 1 = full cross-resistance
    kappa_E_base: float = 0.11     # Collateral kill on essential p16-high lineage E per standard pulse
    kappa_E_high: float = 0.30     # Collateral kill under escalated-dose monotherapy
    rho_E: float = 0.0055          # Slow replacement rate of essential lineage E (1/day)
    E_floor: float = 0.70          # Structural integrity floor for essential lineage E

    @property
    def eta_A(self) -> float:
        return self.gamma_HA * (1.0 - self.f_HB0)

    @property
    def eta_B(self) -> float:
        return self.gamma_HB * self.f_HB0


def simulate_tissue_regimen(
    regimen: str,
    params: TissueRegimenParams = TissueRegimenParams(),
    n_cycles: int = 12,
    delta_t: float = 30.0,
    steps_per_cycle: int = 60,
) -> Dict[str, object]:
    """Simulate a 12-cycle (1-year) in vivo tissue regimen.

    Supported regimens:
      - 'untreated'      : No pulses (exact steady state H = 1, f_HB = f_HB0, E = 1)
      - 'repeat_A'       : Fixed Drug A every cycle
      - 'escalated_A'    : Escalated-dose Drug A every cycle (modest extra H_B kill, high E loss)
      - 'alternating_AB' : Blind Drug A / Drug B alternation every cycle
      - 'residual_guided': Mechanism-aware adaptive senolysis without competitive suppression:
                           enforces exact one-step essential-lineage safety barrier
                           (1 - kappa_E_base) * E >= E_floor, skips dosing when harmful
                           burden is already low (H < 0.22), and selects Drug B whenever
                           pre-pulse resistant share f_HB > 0.45 (otherwise Drug A).
    """
    k_rev = (1.0 / params.tau_plastic) if (params.tau_plastic > 0 and math.isfinite(params.tau_plastic)) else 0.0

    H_A = 1.0 - params.f_HB0
    H_B = params.f_HB0
    E = 1.0
    eta_A = params.eta_A
    eta_B = params.eta_B

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        ha, hb, e = y
        excess_hb = max(0.0, hb - params.f_HB0 * (ha + hb))
        dha = eta_A - params.gamma_HA * ha + k_rev * excess_hb
        dhb = eta_B - params.gamma_HB * hb - k_rev * excess_hb
        de = params.rho_E * (1.0 - e)
        return np.array([dha, dhb, de], dtype=float)

    t_hist: List[float] = []
    HA_hist: List[float] = []
    HB_hist: List[float] = []
    E_hist: List[float] = []
    actions: List[str] = []
    cycle_clearance: List[float] = []
    fHB_post_pulses: List[float] = []

    chi = params.cross_resistance
    kappa_B_on_HB = params.kappa_hi * (1.0 - chi) + params.kappa_lo * chi
    kappa_B_on_HA = params.kappa_B_on_HA
    e_safe_threshold = params.E_floor / (1.0 - params.kappa_E_base)

    for k in range(n_cycles):
        t0 = k * delta_t
        H_before = H_A + H_B
        f_HB = H_B / H_before if H_before > 1e-12 else 0.0

        t_hist.append(t0)
        HA_hist.append(H_A)
        HB_hist.append(H_B)
        E_hist.append(E)

        if regimen == "untreated":
            action = "none"
        elif regimen == "repeat_A":
            action = "A"
        elif regimen == "escalated_A":
            action = "A_high"
        elif regimen == "alternating_AB":
            action = "A" if k % 2 == 0 else "B"
        elif regimen == "residual_guided":
            if E < e_safe_threshold:
                action = "hold_E"
            elif H_before < 0.22:
                action = "hold_low"
            elif f_HB > 0.45:
                action = "B"
            else:
                action = "A"
        else:
            raise ValueError(f"Unknown regimen: {regimen}")

        actions.append(action)

        if action == "A":
            ha_surv = (1.0 - params.kappa_hi) * H_A
            hb_surv = (1.0 - params.kappa_lo) * H_B
            H_A = (1.0 - params.phi_induce) * ha_surv
            H_B = hb_surv + params.phi_induce * ha_surv
            E = (1.0 - params.kappa_E_base) * E
        elif action == "A_high":
            ha_surv = (1.0 - min(0.92, params.kappa_hi + 0.07)) * H_A
            hb_surv = (1.0 - min(0.26, params.kappa_lo + 0.14)) * H_B
            phi_hi = min(0.35, params.phi_induce + 0.10)
            H_A = (1.0 - phi_hi) * ha_surv
            H_B = hb_surv + phi_hi * ha_surv
            E = (1.0 - params.kappa_E_high) * E
        elif action == "B":
            H_A = (1.0 - kappa_B_on_HA) * H_A
            H_B = (1.0 - kappa_B_on_HB) * H_B
            E = (1.0 - params.kappa_E_base) * E

        H_after = H_A + H_B
        cycle_clearance.append(1.0 - H_after / H_before if H_before > 1e-12 else 0.0)
        fHB_post_pulses.append(H_B / H_after if H_after > 1e-12 else 0.0)

        t_eval = np.linspace(t0, t0 + delta_t, steps_per_cycle + 1)
        sol = solve_ivp(rhs, (t0, t0 + delta_t), [H_A, H_B, E], t_eval=t_eval, rtol=1e-10, atol=1e-12)
        t_hist.extend(sol.t.tolist())
        HA_hist.extend(sol.y[0].tolist())
        HB_hist.extend(sol.y[1].tolist())
        E_hist.extend(sol.y[2].tolist())
        H_A, H_B, E = float(sol.y[0, -1]), float(sol.y[1, -1]), float(sol.y[2, -1])

    t_arr = np.asarray(t_hist, dtype=float)
    HA_arr = np.asarray(HA_hist, dtype=float)
    HB_arr = np.asarray(HB_hist, dtype=float)
    H_arr = HA_arr + HB_arr
    E_arr = np.asarray(E_hist, dtype=float)
    fHB_arr = np.divide(HB_arr, H_arr, out=np.zeros_like(H_arr), where=H_arr > 1e-12)

    horizon = n_cycles * delta_t
    mean_harmful = float(np.trapezoid(H_arr, t_arr) / horizon)
    mean_HB_frac = float(np.trapezoid(fHB_arr, t_arr) / horizon)
    min_E = float(np.min(E_arr))
    E_deficit_auc = float(np.trapezoid(np.maximum(0.0, params.E_floor - E_arr), t_arr) / horizon)
    n_doses = sum(1 for a in actions if a in {"A", "A_high", "B"})

    return {
        "regimen": regimen,
        "t": t_arr,
        "H_A": HA_arr,
        "H_B": HB_arr,
        "H_total": H_arr,
        "E": E_arr,
        "f_HB": fHB_arr,
        "actions": actions,
        "cycle_clearance": np.asarray(cycle_clearance, dtype=float),
        "f_HB_post_pulses": np.asarray(fHB_post_pulses, dtype=float),
        "metrics": {
            "mean_harmful_burden": round(mean_harmful, 4),
            "mean_HB_fraction": round(mean_HB_frac, 4),
            "post_pulse12_HB_fraction": round(float(fHB_post_pulses[-1]), 4),
            "min_essential_E": round(min_E, 4),
            "essential_floor_violation": round(E_deficit_auc, 4),
            "doses_administered": n_doses,
        },
    }


def run_all_benchmarks() -> Dict[str, object]:
    """Compute all manuscript quantitative benchmark tables and summary statistics."""
    eco = ecological_depletion_exact(n_pulses=6, f_R0=0.25, kappa_S=0.85, kappa_R=0.15)

    dt_crit = critical_interval(tau_R=14.0, kappa_S=0.85, kappa_R=0.15)
    sim_short = iterate_plastic_map(n_pulses=6, delta_t=7.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    sim_med = iterate_plastic_map(n_pulses=6, delta_t=21.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    sim_hol = iterate_plastic_map(n_pulses=6, delta_t=42.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)

    x_short, c_short = plastic_fixed_point(7.0, 14.0, 0.85, 0.15, phi=0.25)
    x_med, c_med = plastic_fixed_point(21.0, 14.0, 0.85, 0.15, phi=0.25)
    x_hol, c_hol = plastic_fixed_point(42.0, 14.0, 0.85, 0.15, phi=0.25)

    regimens = ("untreated", "repeat_A", "escalated_A", "alternating_AB", "residual_guided")
    constitutive_ortho = {
        r: simulate_tissue_regimen(r, TissueRegimenParams(tau_plastic=math.inf, cross_resistance=0.0))["metrics"]
        for r in regimens
    }
    constitutive_cross = {
        r: simulate_tissue_regimen(r, TissueRegimenParams(tau_plastic=math.inf, cross_resistance=0.75))["metrics"]
        for r in regimens
    }
    fast_plastic = {
        r: simulate_tissue_regimen(r, TissueRegimenParams(tau_plastic=14.0, cross_resistance=0.0))["metrics"]
        for r in regimens
    }

    return {
        "ecological_depletion_in_vitro": {
            "params": {"f_R0": 0.25, "kappa_S": 0.85, "kappa_R": 0.15},
            "clearance_by_pulse": [round(float(x), 4) for x in eco["clearance"]],
            "f_R_post_by_pulse": [round(float(x), 4) for x in eco["f_R_post"]],
        },
        "plastic_memory_threshold": {
            "tau_R_days": 14.0,
            "ln_qR_over_qS": round(math.log(0.85 / 0.15), 4),
            "delta_t_crit_phi0_days": round(dt_crit, 2),
            "phi_025_steady_state": {
                "delta_t_7d": {
                    "f_R_pre_star": round(x_short, 4),
                    "clearance_star": round(c_short, 4),
                    "pulse6_clearance": round(float(sim_short["clearance"][-1]), 4),
                },
                "delta_t_21d": {
                    "f_R_pre_star": round(x_med, 4),
                    "clearance_star": round(c_med, 4),
                    "pulse6_clearance": round(float(sim_med["clearance"][-1]), 4),
                },
                "delta_t_42d": {
                    "f_R_pre_star": round(x_hol, 4),
                    "clearance_star": round(c_hol, 4),
                    "pulse6_clearance": round(float(sim_hol["clearance"][-1]), 4),
                },
            },
        },
        "tissue_constitutive_orthogonal_chi0": constitutive_ortho,
        "tissue_constitutive_cross_resistant_chi075": constitutive_cross,
        "tissue_fast_plastic_tau14_chi0": fast_plastic,
    }


if __name__ == "__main__":
    summary = run_all_benchmarks()
    out_path = Path(__file__).resolve().parent / "model_summary.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
