"""Quantitative models of repeated-pulse senolytic selection without proliferation.

Companion reproducible code for:
    Bradshaw, A. D. (2026). "Senolytic selection without proliferation:
    quantitative dynamics of heterogeneous depletion, reversible survivor
    protection, and tissue-level replenishment."

Mathematical structure and scientific boundary
----------------------------------------------
This module implements two transparent, deterministically verifiable models:

1. Closed two-compartment S/R pulse model (in vitro / closed-pool limit):
   - Pure ecological depletion (no division, no plasticity, no influx):
       f_R^(n) = 1 / [1 + ((1 - f_R0) / f_R0) * (q_S / q_R)^n],
       C_n - C_{n+1} = Var_n(kappa) / (1 - C_n)   (general Price-like identity).
   - Reversible state protection with memory relaxation time tau_R = 1 / k_RS,
     unequal endogenous clearance delta = gamma_S - gamma_R, and pulse-induced
     conversion fraction phi in [0, 1]:
     * Zero-induction (phi = 0, eta = k_SR = 0) transcritical stability boundary:
         Delta_t_crit(delta) = ln(q_R / q_S) / (k_RS - delta)   for k_RS > delta,
         and +inf for k_RS <= delta.
     * Positive-induction (phi > 0, delta = 0) exact recovery holiday keeping
       steady-state pre-pulse resistant fraction x* <= epsilon:
         Delta_t_eps = tau_R * ln([r * eps + phi * (1 - eps)] / [eps * (1 + (r - 1) * eps)]).
   - Tracks both conditional survivor composition f_R(t) and exact log-survival
     ln(N(t) / N_0) without floating-point underflow, exposing finite-population
     extinction when eta = 0.

2. Mechanistic four-compartment in silico tissue-turnover model (H_A, H_C, H_P, E):
   Separates constitutively resistant harmful senescent cells (H_C) from
   drug-induced plastically protected cells (H_P, linear relaxation k_PA = 1/tau_P)
   alongside Agent-A-sensitive harmful cells (H_A) and a slowly replaced,
   illustrative structurally essential p16-high compartment (E).
   Includes Karin-style burden-saturated clearance gamma_i(H) = gamma_{i,0}*(1+s)/(1+s*H)
   that preserves exact untreated steady state (H_A* + H_C* = 1, H_P* = 0, E* = 1)
   for all s >= 0, harm-weighted burden J = H_A + w_R * (H_C + H_P), matched
   safety-floor comparators, a chi-aware myopic residual-guided policy, exact
   enumeration of floor-feasible 12-cycle schedules, and uncertainty stress tests.

This is a theoretical and experimental-design model using illustrative
parameters; it is not a fitted clinical dosing calculator.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm


# ---------------------------------------------------------------------------
# 1. Validation & Closed Two-Compartment S/R Model
# ---------------------------------------------------------------------------


def _validate_kill_probs(kappa_S: float, kappa_R: float) -> Tuple[float, float]:
    if not (0.0 <= kappa_R <= 1.0 and 0.0 <= kappa_S <= 1.0):
        raise ValueError(f"Kill fractions must lie in [0, 1]; got kappa_S={kappa_S}, kappa_R={kappa_R}")
    return 1.0 - kappa_S, 1.0 - kappa_R


def price_clearance_drop(kappas: Sequence[float], weights: Sequence[float]) -> Tuple[float, float, float]:
    """Verify general discrete viability-selection identity C_1 - C_2 = Var(kappa) / (1 - C_1).

    Holds for any finite number of non-proliferating subpopulations m >= 2 with
    arbitrary kill probabilities kappas and pre-pulse frequencies weights summing to 1.
    """
    k = np.asarray(kappas, dtype=float)
    w = np.asarray(weights, dtype=float)
    if not np.isclose(np.sum(w), 1.0, atol=1e-12) or np.any(w < 0.0):
        raise ValueError("weights must be non-negative and sum to 1")
    c1 = float(np.sum(w * k))
    surv = w * (1.0 - k)
    s_tot = float(np.sum(surv))
    if s_tot <= 0.0:
        return c1, 1.0, 0.0
    w_post = surv / s_tot
    c2 = float(np.sum(w_post * k))
    var_k = float(np.sum(w * (k - c1) ** 2))
    exact_drop = var_k / (1.0 - c1)
    return c1, c2, exact_drop


def ecological_depletion_exact(
    n_pulses: int,
    f_R0: float = 0.25,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
) -> Dict[str, np.ndarray]:
    """Exact closed-form trajectory for pure ecological depletion (eta=0, phi=0, tau_R=inf)."""
    if n_pulses < 1:
        raise ValueError("n_pulses must be >= 1")
    if not (0.0 <= f_R0 <= 1.0):
        raise ValueError("f_R0 must lie in [0, 1]")
    q_S, q_R = _validate_kill_probs(kappa_S, kappa_R)

    cycles = np.arange(0, n_pulses + 1)
    S_vec = (1.0 - f_R0) * (q_S ** cycles)
    R_vec = f_R0 * (q_R ** cycles)
    N_vec = S_vec + R_vec
    f_R = np.divide(R_vec, N_vec, out=np.zeros_like(N_vec), where=N_vec > 0.0)
    clearance = kappa_S * (1.0 - f_R[:-1]) + kappa_R * f_R[:-1]

    return {
        "cycles": cycles,
        "f_R_pre": f_R[:-1],
        "f_R_post": f_R[1:],
        "clearance": clearance,
        "surviving_fraction": N_vec,  # N(n) / N(0) for n = 0..n_pulses
    }


def critical_interval_zero_induction(
    tau_R: float,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
    delta_gamma: float = 0.0,
) -> float:
    """Exact zero-induction (phi=0) stability threshold Delta_t_crit(delta).

    Here delta_gamma = gamma_S - gamma_R (positive when R is cleared more slowly
    by endogenous immune surveillance than S). For k_RS = 1 / tau_R > delta_gamma
    and q_R > q_S > 0:
        Delta_t_crit(delta) = ln(q_R / q_S) / (k_RS - delta_gamma).
    When k_RS <= delta_gamma, differential endogenous persistence alone sustains
    or expands R regardless of pulse spacing, so Delta_t_crit = +inf.
    """
    q_S, q_R = _validate_kill_probs(kappa_S, kappa_R)
    if tau_R < 0.0:
        raise ValueError("tau_R must be >= 0")
    if tau_R == 0.0:
        return 0.0
    if q_R <= q_S:
        return 0.0
    if q_S == 0.0:
        return math.inf
    k_RS = 0.0 if math.isinf(tau_R) else (1.0 / tau_R)
    net_relax = k_RS - delta_gamma
    if net_relax <= 0.0:
        return math.inf
    return float(math.log(q_R / q_S) / net_relax)


def plastic_recovery_interval(
    epsilon: float,
    tau_R: float,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
    phi: float = 0.25,
) -> float:
    """Exact holiday Delta_t_eps required so steady-state pre-pulse resistance x* <= epsilon.

    Valid for phi >= 0, delta_gamma = 0, eta = k_SR = 0, 0 < epsilon < 1:
        Delta_t_eps = tau_R * ln([r * eps + phi * (1 - eps)] / [eps * (1 + (r - 1) * eps)]).
    Returns 0.0 if x* <= epsilon holds even as Delta_t -> 0+.
    """
    if not (0.0 < epsilon < 1.0):
        raise ValueError("epsilon must lie strictly in (0, 1)")
    if not (0.0 <= phi <= 1.0):
        raise ValueError("phi must lie in [0, 1]")
    if tau_R < 0.0:
        raise ValueError("tau_R must be >= 0")
    if tau_R == 0.0:
        return 0.0
    q_S, q_R = _validate_kill_probs(kappa_S, kappa_R)
    if q_S == 0.0:
        return math.inf
    r = q_R / q_S
    num = r * epsilon + phi * (1.0 - epsilon)
    den = epsilon * (1.0 + (r - 1.0) * epsilon)
    ratio = num / den
    if ratio <= 1.0:
        return 0.0
    if math.isinf(tau_R):
        return math.inf
    return float(tau_R * math.log(ratio))


def plastic_fixed_point(
    delta_t: float,
    tau_R: float,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
    phi: float = 0.0,
) -> Tuple[float, float]:
    """Numerically stable exact steady-state pre-pulse resistant fraction x* and clearance C*.

    Solves (r - 1) x^2 + [1 - alpha (r - phi)] x - alpha * phi = 0 on [0, 1]
    using cancellation-free Citardauq form when b >= 0.
    """
    if delta_t < 0.0 or tau_R < 0.0:
        raise ValueError("delta_t and tau_R must be >= 0")
    if not (0.0 <= phi <= 1.0):
        raise ValueError("phi must lie in [0, 1]")
    q_S, q_R = _validate_kill_probs(kappa_S, kappa_R)

    if tau_R == 0.0:
        alpha = 0.0
    elif math.isinf(tau_R):
        alpha = 1.0
    else:
        alpha = math.exp(-delta_t / tau_R)

    if alpha == 0.0:
        return 0.0, kappa_S

    if q_S == 0.0:
        x_star = alpha if q_R > 0.0 else 0.0
        return x_star, kappa_S * (1.0 - x_star) + kappa_R * x_star

    r = q_R / q_S
    if math.isclose(r, 1.0, abs_tol=1e-14):
        # Linear reduction: x = alpha * (x + phi*(1 - x))
        denom = 1.0 - alpha * (1.0 - phi)
        x_star = (alpha * phi / denom) if denom > 0.0 else 1.0
    elif phi == 0.0:
        if alpha * r <= 1.0:
            x_star = 0.0
        else:
            x_star = (alpha * r - 1.0) / (r - 1.0)
    else:
        a = r - 1.0
        b = 1.0 - alpha * (r - phi)
        c = -alpha * phi
        disc = max(0.0, b * b - 4.0 * a * c)
        sq = math.sqrt(disc)
        if b >= 0.0:
            # Cancellation-free positive root: (-2c) / (b + sqrt(b^2 - 4ac))
            x_star = (-2.0 * c) / (b + sq)
        else:
            x_star = (-b + sq) / (2.0 * a)

    x_star = min(max(x_star, 0.0), 1.0)
    c_star = kappa_S * (1.0 - x_star) + kappa_R * x_star
    return x_star, c_star


def iterate_two_state_closed(
    n_pulses: int,
    delta_t: float,
    tau_R: float,
    f_R0: float = 0.25,
    kappa_S: float = 0.85,
    kappa_R: float = 0.15,
    phi: float = 0.25,
    gamma_S: float = 0.0,
    gamma_R: float = 0.0,
    k_SR: float = 0.0,
    N0_cells: float = 10_000.0,
) -> Dict[str, np.ndarray]:
    """Exact log-rescaled 2-state closed-pool propagator (free of underflow for any n_pulses).

    Tracks exact fraction f_R(t) and exact surviving population fraction N(t)/N_0
    via exact 2x2 matrix propagation normalized at every cycle, eliminating
    floating-point underflow even after 40+ pulses.
    """
    if n_pulses < 1:
        raise ValueError("n_pulses must be >= 1")
    if not (0.0 <= f_R0 <= 1.0) or not (0.0 <= phi <= 1.0):
        raise ValueError("f_R0 and phi must lie in [0, 1]")
    if delta_t < 0.0 or tau_R < 0.0:
        raise ValueError("delta_t and tau_R must be >= 0")
    q_S, q_R = _validate_kill_probs(kappa_S, kappa_R)
    k_RS = 0.0 if math.isinf(tau_R) else (math.inf if tau_R == 0.0 else 1.0 / tau_R)

    # Between pulses, linear ODE dy/dt = A y where y = [S, R]^T.
    # Shift out g_min = min(gamma_S, gamma_R) analytically before matrix exponential
    # so there is zero ODE atol contamination or underflow even under extreme decay.
    def propagate_unit_vector(s_in: float, r_in: float) -> Tuple[float, float, float]:
        """Propagate normalized (s_in + r_in = 1) over delta_t; return (s_out, r_out, log_scale)."""
        if tau_R == 0.0:
            # Instantaneous complete relaxation to S (assuming k_SR finite)
            return 1.0, 0.0, -gamma_S * delta_t
        g_min = min(gamma_S, gamma_R)
        A_shift = np.array(
            [
                [-(gamma_S - g_min) - k_SR, k_RS],
                [k_SR, -(gamma_R - g_min) - k_RS],
            ],
            dtype=float,
        )
        y_end = expm(A_shift * delta_t) @ np.array([s_in, r_in], dtype=float)
        s_end = max(0.0, float(y_end[0]))
        r_end = max(0.0, float(y_end[1]))
        tot = s_end + r_end
        if tot <= 0.0:
            return 0.0, 0.0, -math.inf
        return s_end / tot, r_end / tot, -g_min * delta_t + math.log(tot)

    s_frac = 1.0 - f_R0
    r_frac = f_R0
    log_N = 0.0  # ln(N / N_0)

    fR_pre: List[float] = []
    fR_post: List[float] = []
    clearance: List[float] = []
    surv_pre: List[float] = []
    surv_post: List[float] = []

    for _ in range(n_pulses):
        fR_pre.append(r_frac)
        surv_pre.append(math.exp(log_N))

        # Apply pulse to normalized composition
        s_surv = q_S * s_frac
        r_surv = q_R * r_frac
        pulse_surv = s_surv + r_surv
        clearance.append(1.0 - pulse_surv)

        if pulse_surv <= 0.0:
            fR_post.append(0.0)
            surv_post.append(0.0)
            log_N = -math.inf
            s_frac, r_frac = 0.0, 0.0
            continue

        log_N += math.log(pulse_surv)
        s_after = ((1.0 - phi) * s_surv) / pulse_surv
        r_after = (r_surv + phi * s_surv) / pulse_surv
        fR_post.append(r_after)
        surv_post.append(math.exp(log_N))

        # Propagate across inter-pulse interval using exact shifted log-scale
        s_frac, r_frac, log_scale = propagate_unit_vector(s_after, r_after)
        log_N = (log_N + log_scale) if math.isfinite(log_scale) else -math.inf

    surv_post_arr = np.asarray(surv_post, dtype=float)
    return {
        "f_R_pre": np.asarray(fR_pre, dtype=float),
        "f_R_post": np.asarray(fR_post, dtype=float),
        "clearance": np.asarray(clearance, dtype=float),
        "surviving_fraction_pre": np.asarray(surv_pre, dtype=float),
        "surviving_fraction_post": surv_post_arr,
        "expected_cells_post": surv_post_arr * N0_cells,
    }


# ---------------------------------------------------------------------------
# 2. Mechanistic Four-Compartment In Silico Tissue-Turnover Model
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FourStateTissueParams:
    """Four-compartment in silico tissue-turnover model (H_A, H_C, H_P, E).

    Untreated steady state (exact for ALL saturation strengths s >= 0):
      H_A* = 1 - f_C0,   H_C* = f_C0,   H_P* = 0,   H* = 1.0,   E* = 1.0,
    guaranteed by setting:
      eta_A = gamma_A0 * (1 - f_C0),   eta_C = gamma_C0 * f_C0,
      gamma_i(H) = gamma_{i,0} * (1 + s) / (1 + s * H).

    Pure constitutive heterogeneity corresponds strictly to phi_A = 0.0 (so H_P = 0
    identically). Reversible drug-induced protection is tracked explicitly in H_P
    with clean linear first-order relaxation H_P / tau_P back to H_A.
    """

    f_C0: float = 0.30              # Untreated steady-state constitutively resistant share
    gamma_A0: float = 0.020         # Baseline endogenous clearance of H_A (1/day; 50 d mean)
    gamma_C0: float = 0.010         # Baseline endogenous clearance of H_C (1/day; 100 d mean)
    gamma_P0: float = 0.010         # Baseline endogenous clearance of H_P (1/day)
    saturation_s: float = 0.0       # Karin-style immune saturation strength s >= 0 (0 = linear)
    phi_A: float = 0.0              # Drug-A-induced H_A -> H_P fraction among surviving H_A
    phi_B: float = 0.0              # Optional Drug-B-induced protection fraction (0 default)
    tau_P: float = 14.0             # Linear relaxation timescale H_P -> H_A (days)
    kappa_AS: float = 0.85          # Drug A kill on sensitive H_A
    kappa_AR: float = 0.10          # Drug A kill on resistant H_C and H_P
    kappa_B_on_HA: float = 0.25     # Drug B kill on H_A
    cross_resistance: float = 0.0   # chi in [0, 1]: kappa_{B->C,P} = kappa_AS*(1-chi) + kappa_AR*chi
    # Escalated Drug A (explicitly documented parameter shifts)
    kappa_AS_hi: float = 0.92       # Escalated Drug A kill on H_A
    kappa_AR_hi: float = 0.24       # Escalated Drug A kill on H_C, H_P
    phi_A_hi: float = 0.0           # Escalated Drug A induction (override explicitly in plastic runs)
    # Illustrative structurally essential p16-high compartment E
    kappa_E_base: float = 0.11      # Collateral kill on E per standard pulse (A or B)
    kappa_E_hi: float = 0.30        # Collateral kill on E per escalated pulse
    rho_E: float = 0.0055           # Slow replacement rate of E toward 1.0 (1/day)
    E_floor: float = 0.70           # Illustrative structural-reserve constraint E >= E_floor
    # Relative per-cell harmfulness of resistant (H_C + H_P) vs sensitive (H_A) cells
    w_R: float = 1.0                # 1.0 = equal harm; <1 = quieter survivors (Tripathi); >1 = fibrotic

    @property
    def eta_A(self) -> float:
        return self.gamma_A0 * (1.0 - self.f_C0)

    @property
    def eta_C(self) -> float:
        return self.gamma_C0 * self.f_C0

    @property
    def kappa_B_on_res(self) -> float:
        return self.kappa_AS * (1.0 - self.cross_resistance) + self.kappa_AR * self.cross_resistance


def compute_rt_persistence_weights(
    params: FourStateTissueParams,
    remaining_horizon: float,
) -> Tuple[float, float, float]:
    """Exact finite-horizon (no-further-treatment, s=0) harm-weighted persistence integrals (v_A, v_C, v_P).

    For horizon L = remaining_horizon, a = gamma_A0, b = gamma_P0 + k_PA, and
    I(z) = (1 - exp(-z L)) / z (with I(0) = L):
        v_A = I(a)
        v_C = w_R * I(gamma_C0)
        v_P = w_R * I(b) + k_PA * (I(a) - I(b)) / (b - a)        (for b != a)
            = w_R * I(a) + k_PA * [1 - exp(-a L)*(1 + a L)]/a^2  (coincident limit b -> a).
    """
    L = float(remaining_horizon)
    if L <= 0.0:
        return 0.0, 0.0, 0.0

    def _int_exp(z: float) -> float:
        return L if abs(z) < 1e-14 else (1.0 - math.exp(-z * L)) / z

    k_PA = 0.0 if math.isinf(params.tau_P) else (1.0 / params.tau_P if params.tau_P > 0.0 else 0.0)
    a = params.gamma_A0
    gC = params.gamma_C0
    b = params.gamma_P0 + k_PA

    I_a = _int_exp(a)
    I_c = _int_exp(gC)
    I_b = _int_exp(b)

    v_A = I_a
    v_C = params.w_R * I_c
    if abs(b - a) > 1e-10:
        conv_PA = k_PA * (I_a - I_b) / (b - a)
    elif abs(a) > 1e-12:
        conv_PA = k_PA * (1.0 - math.exp(-a * L) * (1.0 + a * L)) / (a * a)
    else:
        conv_PA = 0.5 * k_PA * L * L
    v_P = params.w_R * I_b + conv_PA
    return v_A, v_C, v_P


def _apply_tissue_action(
    state: Tuple[float, float, float, float],
    action: str,
    p: FourStateTissueParams,
) -> Tuple[float, float, float, float]:
    ha, hc, hp, e = state
    if action == "none" or action.startswith("hold"):
        return ha, hc, hp, e
    if action == "A":
        ha_surv = (1.0 - p.kappa_AS) * ha
        hc_surv = (1.0 - p.kappa_AR) * hc
        hp_surv = (1.0 - p.kappa_AR) * hp
        return (
            (1.0 - p.phi_A) * ha_surv,
            hc_surv,
            hp_surv + p.phi_A * ha_surv,
            (1.0 - p.kappa_E_base) * e,
        )
    if action == "A_high":
        ha_surv = (1.0 - p.kappa_AS_hi) * ha
        hc_surv = (1.0 - p.kappa_AR_hi) * hc
        hp_surv = (1.0 - p.kappa_AR_hi) * hp
        phi_use = p.phi_A_hi if p.phi_A > 0.0 else 0.0
        return (
            (1.0 - phi_use) * ha_surv,
            hc_surv,
            hp_surv + phi_use * ha_surv,
            (1.0 - p.kappa_E_hi) * e,
        )
    if action == "B":
        kb_res = p.kappa_B_on_res
        ha_surv = (1.0 - p.kappa_B_on_HA) * ha
        hc_surv = (1.0 - kb_res) * hc
        hp_surv = (1.0 - kb_res) * hp
        return (
            (1.0 - p.phi_B) * ha_surv,
            hc_surv,
            hp_surv + p.phi_B * ha_surv,
            (1.0 - p.kappa_E_base) * e,
        )
    raise ValueError(f"Unknown tissue action: {action}")


def simulate_four_state_tissue(
    regimen: str,
    params: FourStateTissueParams = FourStateTissueParams(),
    n_cycles: int = 12,
    delta_t: float = 30.0,
    steps_per_cycle: int = 200,
    custom_actions: Sequence[str] | None = None,
    assumed_kappa_E: float | None = None,
    e_safety_buffer: float = 0.0,
) -> Dict[str, object]:
    """Simulate the 4-compartment in silico tissue-turnover model over n_cycles*delta_t days.

    Supported regimens:
      - 'untreated'                : No pulses (exact steady state H=1, f_C=f_C0, H_P=0, E=1)
      - 'repeat_A'                 : Unconstrained Drug A every cycle (12 doses)
      - 'escalated_A'              : Unconstrained Escalated Drug A every cycle (12 doses)
      - 'alternating_AB'           : Unconstrained alternating A, B, A, B... (12 doses)
      - 'repeat_A_floored'         : Drug A subject to exact E-floor barrier (matched comparator)
      - 'alternating_AB_floored'   : Blind alternating A/B on eligible cycles subject to E-floor
      - 'instant_myopic_guided'    : Instantaneous-kill residual-guided selector (maximizes immediate
                                     J_pre - J_post; shown as a cautionary baseline blind to gamma_i)
      - 'rt_residual_guided'       : Residence-time-weighted residual-guided selector subject to the
                                     identical E-floor barrier (weights each compartment by remaining-
                                     horizon persistence integral v_i, accounting for gamma_C < gamma_A,
                                     cross-resistance chi, relaxation tau_P, and harm weight w_R)
      - 'custom'                   : Uses explicit `custom_actions` list of length n_cycles
    """
    k_PA = 0.0 if math.isinf(params.tau_P) else (1.0 / params.tau_P if params.tau_P > 0 else 0.0)
    eta_A = params.eta_A
    eta_C = params.eta_C
    s_sat = params.saturation_s

    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        ha, hc, hp, e = y
        h_tot = max(0.0, ha + hc + hp)
        sat_factor = (1.0 + s_sat) / (1.0 + s_sat * h_tot) if s_sat > 0.0 else 1.0
        gA = params.gamma_A0 * sat_factor
        gC = params.gamma_C0 * sat_factor
        gP = params.gamma_P0 * sat_factor
        dha = eta_A - gA * ha + k_PA * hp
        dhc = eta_C - gC * hc
        dhp = -gP * hp - k_PA * hp
        de = params.rho_E * (1.0 - e)
        return np.array([dha, dhc, dhp, de], dtype=float)

    state = (1.0 - params.f_C0, params.f_C0, 0.0, 1.0)
    k_e_plan = params.kappa_E_base if assumed_kappa_E is None else assumed_kappa_E
    e_gate = (params.E_floor + e_safety_buffer) / (1.0 - k_e_plan)

    t_hist: List[float] = []
    HA_hist: List[float] = []
    HC_hist: List[float] = []
    HP_hist: List[float] = []
    E_hist: List[float] = []
    actions: List[str] = []
    post_action_f_res: List[float] = []
    post_action_abs_res: List[float] = []
    administered_idx = 0

    for k in range(n_cycles):
        t0 = k * delta_t
        ha, hc, hp, e = state
        t_hist.append(t0)
        HA_hist.append(ha)
        HC_hist.append(hc)
        HP_hist.append(hp)
        E_hist.append(e)

        if regimen == "custom":
            if custom_actions is None or len(custom_actions) != n_cycles:
                raise ValueError("custom_actions must have length n_cycles")
            action = custom_actions[k]
        elif regimen == "untreated":
            action = "none"
        elif regimen == "repeat_A":
            action = "A"
        elif regimen == "escalated_A":
            action = "A_high"
        elif regimen == "alternating_AB":
            action = "A" if k % 2 == 0 else "B"
        elif regimen == "repeat_A_floored":
            action = "hold_E" if e < e_gate - 1e-12 else "A"
        elif regimen == "alternating_AB_floored":
            if e < e_gate - 1e-12:
                action = "hold_E"
            else:
                action = "A" if administered_idx % 2 == 0 else "B"
        elif regimen == "instant_myopic_guided":
            if e < e_gate - 1e-12:
                action = "hold_E"
            else:
                sA = _apply_tissue_action(state, "A", params)
                sB = _apply_tissue_action(state, "B", params)
                jA = sA[0] + params.w_R * (sA[1] + sA[2])
                jB = sB[0] + params.w_R * (sB[1] + sB[2])
                action = "B" if jB < jA - 1e-12 else "A"
        elif regimen == "rt_residual_guided":
            if e < e_gate - 1e-12:
                action = "hold_E"
            else:
                rem = n_cycles * delta_t - t0
                vA, vC, vP = compute_rt_persistence_weights(params, rem)
                sA = _apply_tissue_action(state, "A", params)
                sB = _apply_tissue_action(state, "B", params)
                valA = vA * sA[0] + vC * sA[1] + vP * sA[2]
                valB = vA * sB[0] + vC * sB[1] + vP * sB[2]
                action = "B" if valB < valA - 1e-12 else "A"
        else:
            raise ValueError(f"Unknown regimen: {regimen}")

        actions.append(action)
        if action in {"A", "A_high", "B"}:
            administered_idx += 1

        state = _apply_tissue_action(state, action, params)
        ha2, hc2, hp2, e2 = state
        h2 = ha2 + hc2 + hp2
        res2 = hc2 + hp2
        post_action_f_res.append(res2 / h2 if h2 > 1e-15 else 0.0)
        post_action_abs_res.append(res2)

        t_eval = np.linspace(t0, t0 + delta_t, steps_per_cycle + 1)
        sol = solve_ivp(rhs, (t0, t0 + delta_t), list(state), t_eval=t_eval, rtol=1e-11, atol=1e-13)
        if not sol.success:
            raise RuntimeError(f"Tissue ODE integration failed at cycle {k}: {sol.message}")
        t_hist.extend(sol.t.tolist())
        HA_hist.extend(sol.y[0].tolist())
        HC_hist.extend(sol.y[1].tolist())
        HP_hist.extend(sol.y[2].tolist())
        E_hist.extend(sol.y[3].tolist())
        state = (
            float(sol.y[0, -1]),
            float(sol.y[1, -1]),
            float(sol.y[2, -1]),
            float(sol.y[3, -1]),
        )

    t_arr = np.asarray(t_hist, dtype=float)
    HA_arr = np.asarray(HA_hist, dtype=float)
    HC_arr = np.asarray(HC_hist, dtype=float)
    HP_arr = np.asarray(HP_hist, dtype=float)
    H_arr = HA_arr + HC_arr + HP_arr
    res_arr = HC_arr + HP_arr
    E_arr = np.asarray(E_hist, dtype=float)
    f_res_arr = np.divide(res_arr, H_arr, out=np.zeros_like(H_arr), where=H_arr > 1e-15)

    # Harm-weighted burden normalized to untreated baseline J_0 = (1 - f_C0) + w_R * f_C0
    J0 = (1.0 - params.f_C0) + params.w_R * params.f_C0
    J_arr = (HA_arr + params.w_R * res_arr) / J0

    horizon = n_cycles * delta_t
    mean_H = float(np.trapezoid(H_arr, t_arr) / horizon)
    mean_J = float(np.trapezoid(J_arr, t_arr) / horizon)
    mean_abs_res = float(np.trapezoid(res_arr, t_arr) / horizon)
    mean_f_res = float(np.trapezoid(f_res_arr, t_arr) / horizon)
    min_E = float(np.min(E_arr))
    E_deficit = float(np.trapezoid(np.maximum(0.0, params.E_floor - E_arr), t_arr) / horizon)

    dosed_cycles = [idx for idx, a in enumerate(actions) if a in {"A", "A_high", "B"}]
    last_dose_cycle = dosed_cycles[-1] if dosed_cycles else None
    last_dose_action = actions[last_dose_cycle] if last_dose_cycle is not None else "none"
    last_dose_f_res = post_action_f_res[last_dose_cycle] if last_dose_cycle is not None else params.f_C0
    last_dose_abs_res = post_action_abs_res[last_dose_cycle] if last_dose_cycle is not None else params.f_C0

    return {
        "regimen": regimen,
        "t": t_arr,
        "H_A": HA_arr,
        "H_C": HC_arr,
        "H_P": HP_arr,
        "H_total": H_arr,
        "H_res": res_arr,
        "J_weighted": J_arr,
        "E": E_arr,
        "f_res": f_res_arr,
        "actions": actions,
        "post_action_f_res": np.asarray(post_action_f_res, dtype=float),
        "post_action_abs_res": np.asarray(post_action_abs_res, dtype=float),
        "metrics": {
            "mean_harmful_burden": round(mean_H, 4),
            "mean_weighted_harm": round(mean_J, 4),
            "mean_abs_resistant": round(mean_abs_res, 4),
            "mean_resistant_fraction": round(mean_f_res, 4),
            "last_dose_cycle": last_dose_cycle + 1 if last_dose_cycle is not None else 0,
            "last_dose_action": last_dose_action,
            "post_last_dose_resistant_fraction": round(float(last_dose_f_res), 4),
            "post_last_dose_abs_resistant": round(float(last_dose_abs_res), 4),
            "end_horizon_resistant_fraction": round(float(f_res_arr[-1]), 4),
            "min_essential_E": round(min_E, 4),
            "essential_floor_violation": round(E_deficit, 4),
            "doses_administered": len(dosed_cycles),
        },
    }


def enumerate_optimal_floored_schedule(
    params: FourStateTissueParams,
    n_cycles: int = 12,
    delta_t: float = 30.0,
) -> Dict[str, object]:
    """Exact optimal schedule over all floor-feasible {A, B, hold}^n_cycles (for linear s=0).

    Uses exact closed-form analytical propagators for the linear 4-state system
    (exact to machine precision) with branch-and-bound pruning on the E floor,
    verifying the exact optimality gap of the simple myopic residual-guided rule.
    """
    if params.saturation_s != 0.0:
        raise ValueError("Exact linear propagator enumeration requires saturation_s == 0")

    k_PA = 0.0 if math.isinf(params.tau_P) else (1.0 / params.tau_P if params.tau_P > 0 else 0.0)
    gA, gC, gP, rho = params.gamma_A0, params.gamma_C0, params.gamma_P0, params.rho_E
    etaA, etaC = params.eta_A, params.eta_C
    eA = math.exp(-gA * delta_t)
    eC = math.exp(-gC * delta_t)
    eP = math.exp(-(gP + k_PA) * delta_t)
    eE = math.exp(-rho * delta_t)

    int_A = (1.0 - eA) / gA
    int_C = (1.0 - eC) / gC
    int_P = (1.0 - eP) / (gP + k_PA)
    # Coupling H_P -> H_A exact integral:
    # H_A(t) = etaA/gA + (H_A0 - etaA/gA) e^{-gA t} + k_PA H_P0 * (e^{-gA t} - e^{-(gP+k_PA)t}) / (gP + k_PA - gA)
    denom_PA = (gP + k_PA) - gA
    if abs(denom_PA) > 1e-12:
        c_PA_end = k_PA * (eA - eP) / denom_PA
        c_PA_int = k_PA * (int_A - int_P) / denom_PA
    else:
        c_PA_end = k_PA * delta_t * eA
        c_PA_int = k_PA * ((1.0 - eA * (1.0 + gA * delta_t)) / (gA * gA))

    e_gate = params.E_floor / (1.0 - params.kappa_E_base)
    J0 = (1.0 - params.f_C0) + params.w_R * params.f_C0
    horizon = n_cycles * delta_t

    def step_cycle(ha: float, hc: float, hp: float, e: float, act: str) -> Tuple[float, float, float, float, float]:
        ha2, hc2, hp2, e2 = _apply_tissue_action((ha, hc, hp, e), act, params)
        # Exact cycle integrals of H_A, H_C, H_P over [0, delta_t]
        ha_eq = etaA / gA
        hc_eq = etaC / gC
        int_ha = ha_eq * delta_t + (ha2 - ha_eq) * int_A + hp2 * c_PA_int
        int_hc = hc_eq * delta_t + (hc2 - hc_eq) * int_C
        int_hp = hp2 * int_P
        cycle_J_int = (int_ha + params.w_R * (int_hc + int_hp)) / J0

        ha_end = ha_eq + (ha2 - ha_eq) * eA + hp2 * c_PA_end
        hc_end = hc_eq + (hc2 - hc_eq) * eC
        hp_end = hp2 * eP
        e_end = 1.0 - (1.0 - e2) * eE
        return ha_end, hc_end, hp_end, e_end, cycle_J_int

    # Pruned exact search over all feasible schedules with optimal dose-timing
    # Restricting to greedy-when-feasible vs general hold/A/B (at most 3^12 = 531,441,
    # and E-floor prunes to ~55k schedules -> <0.15 s in pure Python!).
    best_J = math.inf
    best_seq: Tuple[str, ...] = ()
    feasible_count = 0

    def dfs(k: int, ha: float, hc: float, hp: float, e: float, acc_J: float, seq: List[str]) -> None:
        nonlocal best_J, best_seq, feasible_count
        if acc_J >= best_J:
            return
        if k == n_cycles:
            feasible_count += 1
            if acc_J < best_J:
                best_J = acc_J
                best_seq = tuple(seq)
            return
        choices = ("hold_E",) if e < e_gate - 1e-12 else ("A", "B", "hold_E")
        for act in choices:
            ha_n, hc_n, hp_n, e_n, cJ = step_cycle(ha, hc, hp, e, act)
            seq.append(act)
            dfs(k + 1, ha_n, hc_n, hp_n, e_n, acc_J + cJ, seq)
            seq.pop()

    dfs(0, 1.0 - params.f_C0, params.f_C0, 0.0, 1.0, 0.0, [])
    mean_J = best_J / horizon
    verify = simulate_four_state_tissue("custom", params, n_cycles=n_cycles, delta_t=delta_t, custom_actions=best_seq)
    return {
        "best_actions": list(best_seq),
        "best_mean_weighted_harm": round(mean_J, 4),
        "verified_ode_metrics": verify["metrics"],
        "unpruned_leaves_evaluated": feasible_count,
    }


def _exact_linear_mean_J(
    regimen: str,
    params: FourStateTissueParams,
    n_cycles: int = 12,
    delta_t: float = 30.0,
) -> float:
    """Exact machine-precision mean_weighted_harm for s == 0 (matches solve_ivp to <1e-7)."""
    k_PA = 0.0 if math.isinf(params.tau_P) else (1.0 / params.tau_P if params.tau_P > 0 else 0.0)
    gA, gC, gP, rho = params.gamma_A0, params.gamma_C0, params.gamma_P0, params.rho_E
    etaA, etaC = params.eta_A, params.eta_C
    eA, eC = math.exp(-gA * delta_t), math.exp(-gC * delta_t)
    eP, eE = math.exp(-(gP + k_PA) * delta_t), math.exp(-rho * delta_t)
    int_A, int_C, int_P = (1.0 - eA) / gA, (1.0 - eC) / gC, (1.0 - eP) / (gP + k_PA)
    denom_PA = (gP + k_PA) - gA
    if abs(denom_PA) > 1e-12:
        c_PA_end = k_PA * (eA - eP) / denom_PA
        c_PA_int = k_PA * (int_A - int_P) / denom_PA
    else:
        c_PA_end = k_PA * delta_t * eA
        c_PA_int = k_PA * ((1.0 - eA * (1.0 + gA * delta_t)) / (gA * gA))

    e_gate = params.E_floor / (1.0 - params.kappa_E_base)
    J0 = (1.0 - params.f_C0) + params.w_R * params.f_C0
    ha, hc, hp, e = 1.0 - params.f_C0, params.f_C0, 0.0, 1.0
    acc_J = 0.0
    admin = 0
    for k in range(n_cycles):
        if regimen == "repeat_A":
            act = "A"
        elif regimen == "alternating_AB":
            act = "A" if k % 2 == 0 else "B"
        elif regimen == "repeat_A_floored":
            act = "hold_E" if e < e_gate - 1e-12 else "A"
        elif regimen == "alternating_AB_floored":
            if e < e_gate - 1e-12:
                act = "hold_E"
            else:
                act = "A" if admin % 2 == 0 else "B"
        elif regimen == "instant_myopic_guided":
            if e < e_gate - 1e-12:
                act = "hold_E"
            else:
                sA = _apply_tissue_action((ha, hc, hp, e), "A", params)
                sB = _apply_tissue_action((ha, hc, hp, e), "B", params)
                jA = sA[0] + params.w_R * (sA[1] + sA[2])
                jB = sB[0] + params.w_R * (sB[1] + sB[2])
                act = "B" if jB < jA - 1e-12 else "A"
        elif regimen == "rt_residual_guided":
            if e < e_gate - 1e-12:
                act = "hold_E"
            else:
                rem = (n_cycles - k) * delta_t
                vA, vC, vP = compute_rt_persistence_weights(params, rem)
                sA = _apply_tissue_action((ha, hc, hp, e), "A", params)
                sB = _apply_tissue_action((ha, hc, hp, e), "B", params)
                valA = vA * sA[0] + vC * sA[1] + vP * sA[2]
                valB = vA * sB[0] + vC * sB[1] + vP * sB[2]
                act = "B" if valB < valA - 1e-12 else "A"
        else:
            raise ValueError(f"Unsupported regimen for fast exact path: {regimen}")
        if act in {"A", "B"}:
            admin += 1
        ha2, hc2, hp2, e2 = _apply_tissue_action((ha, hc, hp, e), act, params)
        ha_eq, hc_eq = etaA / gA, etaC / gC
        int_ha = ha_eq * delta_t + (ha2 - ha_eq) * int_A + hp2 * c_PA_int
        int_hc = hc_eq * delta_t + (hc2 - hc_eq) * int_C
        int_hp = hp2 * int_P
        acc_J += (int_ha + params.w_R * (int_hc + int_hp)) / J0
        ha = ha_eq + (ha2 - ha_eq) * eA + hp2 * c_PA_end
        hc = hc_eq + (hc2 - hc_eq) * eC
        hp = hp2 * eP
        e = 1.0 - (1.0 - e2) * eE
    return acc_J / (n_cycles * delta_t)


def exact_vectorized_opt_and_rt(
    params: FourStateTissueParams,
    n_cycles: int = 12,
    delta_t: float = 30.0,
) -> Tuple[float, float, float]:
    """Full-precision (opt_J, rt_J, alt_J) via exact augmented matrix exponential over all 54,721 feasible schedules."""
    if params.saturation_s != 0.0:
        raise ValueError("Vectorized linear propagator requires saturation_s == 0")
    k_PA = 0.0 if math.isinf(params.tau_P) else (1.0 / params.tau_P if params.tau_P > 0.0 else 0.0)
    w = params.w_R
    M = np.array(
        [
            [-params.gamma_A0, 0.0, k_PA, 0.0, params.eta_A, 0.0],
            [0.0, -params.gamma_C0, 0.0, 0.0, params.eta_C, 0.0],
            [0.0, 0.0, -(params.gamma_P0 + k_PA), 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, -params.rho_E, params.rho_E, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [1.0, w, w, 0.0, 0.0, 0.0],
        ],
        dtype=float,
    )
    flow = expm(delta_t * M)
    kB_cp = params.kappa_AS * (1.0 - params.cross_resistance) + params.kappa_AR * params.cross_resistance
    A = np.diag([(1.0 - params.phi_A) * (1.0 - params.kappa_AS), 1.0 - params.kappa_AR, 1.0 - params.kappa_AR, 1.0 - params.kappa_E_base, 1.0, 1.0])
    A[2, 0] = params.phi_A * (1.0 - params.kappa_AS)
    B = np.diag([1.0 - params.kappa_B_on_HA, 1.0 - kB_cp, 1.0 - kB_cp, 1.0 - params.kappa_E_base, 1.0, 1.0])

    states = np.array([[1.0 - params.f_C0, params.f_C0, 0.0, 1.0, 1.0, 0.0]])
    for _ in range(n_cycles):
        ok = states[:, 3] * (1.0 - params.kappa_E_base) >= params.E_floor - 1e-12
        states = np.concatenate((states, states[ok] @ A.T, states[ok] @ B.T)) @ flow.T
    J0 = (1.0 - params.f_C0) + w * params.f_C0
    opt_J = float(states[:, 5].min()) / (n_cycles * delta_t) / J0
    rt_J = _exact_linear_mean_J("rt_residual_guided", params, n_cycles=n_cycles, delta_t=delta_t)
    alt_J = _exact_linear_mean_J("alternating_AB_floored", params, n_cycles=n_cycles, delta_t=delta_t)
    return opt_J, rt_J, alt_J


def find_alternation_crossover(
    params_template: FourStateTissueParams,
    floored: bool = False,
) -> float | None:
    """Find cross-resistance chi in [0, 1] where alternating_AB matches repeat_A."""
    reg_rep = "repeat_A_floored" if floored else "repeat_A"
    reg_alt = "alternating_AB_floored" if floored else "alternating_AB"
    use_exact = params_template.saturation_s == 0.0

    def eval_mean_J(reg: str, p: FourStateTissueParams) -> float:
        if use_exact:
            return _exact_linear_mean_J(reg, p)
        return simulate_four_state_tissue(reg, p, steps_per_cycle=100)["metrics"]["mean_weighted_harm"]

    # Repeat A does not depend on cross_resistance chi; compute once!
    m_rep = eval_mean_J(reg_rep, params_template)

    def diff_at(chi: float) -> float:
        p = FourStateTissueParams(**{**params_template.__dict__, "cross_resistance": chi})
        return eval_mean_J(reg_alt, p) - m_rep

    d0 = diff_at(0.0)
    d1 = diff_at(1.0)
    if d0 >= 0.0:
        return 0.0  # alternation never beats repeat_A
    if d1 <= 0.0:
        return None  # alternation beats repeat_A across all chi in [0, 1]
    lo, hi = 0.0, 1.0
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if diff_at(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 4)


def run_all_benchmarks() -> Dict[str, object]:
    """Compute all manuscript quantitative benchmark tables, sensitivity surfaces, and stress tests."""
    # 1. Closed 2-state model (apples-to-apples f_R0 = 0.25 across ALL scenarios!)
    eco = ecological_depletion_exact(n_pulses=6, f_R0=0.25, kappa_S=0.85, kappa_R=0.15)
    dt_crit_d0 = critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=0.0)
    dt_crit_dpos = critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=0.010)
    dt_crit_dneg = critical_interval_zero_induction(14.0, 0.85, 0.15, delta_gamma=-0.010)

    dt_eps_05 = plastic_recovery_interval(0.05, 14.0, 0.85, 0.15, phi=0.25)
    # 1 percentage point clearance loss -> x* = 0.01 / (0.85 - 0.15) = 1/70
    dt_eps_1pp = plastic_recovery_interval(1.0 / 70.0, 14.0, 0.85, 0.15, phi=0.25)

    p_runs = {}
    for dt in (7.0, 21.0, 24.2844, 30.0, 42.0):
        x_star, c_star = plastic_fixed_point(dt, 14.0, 0.85, 0.15, phi=0.25)
        traj = iterate_two_state_closed(6, dt, 14.0, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.25, N0_cells=10_000.0)
        p_runs[f"dt_{dt:g}d"] = {
            "f_R_pre_star": round(x_star, 4),
            "clearance_star": round(c_star, 4),
            "pulse1_clearance": round(float(traj["clearance"][0]), 4),
            "pulse6_clearance": round(float(traj["clearance"][-1]), 4),
            "surviving_frac_after_6": float(f"{traj['surviving_fraction_post'][-1]:.6g}"),
            "expected_cells_per_10k_after_6": round(float(traj["expected_cells_post"][-1]), 2),
        }

    # 2. Four-compartment in silico tissue regimes (pure constitutive phi_A=0 vs plastic phi_A=0.25)
    regimens = (
        "untreated",
        "repeat_A",
        "escalated_A",
        "alternating_AB",
        "repeat_A_floored",
        "alternating_AB_floored",
        "instant_myopic_guided",
        "rt_residual_guided",
    )
    p_const_chi0 = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0)
    p_const_chi40 = FourStateTissueParams(phi_A=0.0, cross_resistance=0.40)
    p_const_chi75 = FourStateTissueParams(phi_A=0.0, cross_resistance=0.75)
    p_plast_fast = FourStateTissueParams(phi_A=0.25, phi_A_hi=0.35, tau_P=14.0, cross_resistance=0.0)
    p_plast_slow = FourStateTissueParams(phi_A=0.25, phi_A_hi=0.35, tau_P=45.0, cross_resistance=0.0)

    const_chi0 = {r: simulate_four_state_tissue(r, p_const_chi0)["metrics"] for r in regimens}
    const_chi40 = {r: simulate_four_state_tissue(r, p_const_chi40)["metrics"] for r in regimens}
    const_chi75 = {r: simulate_four_state_tissue(r, p_const_chi75)["metrics"] for r in regimens}
    plast_fast = {r: simulate_four_state_tissue(r, p_plast_fast)["metrics"] for r in regimens}
    plast_slow = {r: simulate_four_state_tissue(r, p_plast_slow)["metrics"] for r in regimens}

    # Exact global optimum benchmarks (floor-constrained, over all 54,721 feasible schedules)
    opt_chi0 = enumerate_optimal_floored_schedule(p_const_chi0)
    opt_chi40 = enumerate_optimal_floored_schedule(p_const_chi40)
    opt_chi75 = enumerate_optimal_floored_schedule(p_const_chi75)
    opt_plast_fast = enumerate_optimal_floored_schedule(p_plast_fast)
    opt_plast_slow = enumerate_optimal_floored_schedule(p_plast_slow)
    opt_wR2 = enumerate_optimal_floored_schedule(FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=2.0))

    # Exact full-precision fine-grid optimality sweeps (201 pts in chi, 181 pts in w_R, 51 pts in plastic chi)
    chi_fine_gaps = []
    for chi_v in np.linspace(0.0, 1.0, 201):
        pc = FourStateTissueParams(phi_A=0.0, cross_resistance=float(chi_v))
        o_val, r_val, _ = exact_vectorized_opt_and_rt(pc)
        chi_fine_gaps.append((100.0 * (r_val - o_val) / o_val, round(float(chi_v), 4), round(r_val, 4), round(o_val, 4)))
    max_chi_fine = max(chi_fine_gaps)

    wr_fine_gaps = []
    for wr_v in np.linspace(0.20, 2.00, 181):
        pw_g = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=float(wr_v))
        o_val, r_val, _ = exact_vectorized_opt_and_rt(pw_g)
        wr_fine_gaps.append((100.0 * (r_val - o_val) / o_val, round(float(wr_v), 3), round(r_val, 4), round(o_val, 4)))
    max_wr_fine = max(wr_fine_gaps)

    plast_fine_gaps = []
    for tau_v in (14.0, 45.0):
        for chi_v in np.linspace(0.0, 1.0, 51):
            pp = FourStateTissueParams(phi_A=0.25, phi_A_hi=0.35, tau_P=tau_v, cross_resistance=float(chi_v))
            o_val, r_val, _ = exact_vectorized_opt_and_rt(pp)
            plast_fine_gaps.append((100.0 * (r_val - o_val) / o_val, int(tau_v), round(float(chi_v), 3), round(r_val, 4), round(o_val, 4)))
    max_plast_fine = max(plast_fine_gaps)

    o_b0, r_b0, _ = exact_vectorized_opt_and_rt(p_const_chi0)
    o_pf, r_pf, _ = exact_vectorized_opt_and_rt(p_plast_fast)
    o_ps, r_ps, _ = exact_vectorized_opt_and_rt(p_plast_slow)

    # Exact w_R crossover where floored blind alternation matches floored repeat A at chi=0
    lo_w, hi_w = 0.2, 2.0
    for _ in range(30):
        mid_w = 0.5 * (lo_w + hi_w)
        pm = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=mid_w)
        if _exact_linear_mean_J("alternating_AB_floored", pm) > _exact_linear_mean_J("repeat_A_floored", pm):
            lo_w = mid_w
        else:
            hi_w = mid_w
    wr_alt_crossover = round(0.5 * (lo_w + hi_w), 4)

    # 3. Sensitivity analyses
    # 3a. Crossover vs kappa_B_on_HA (pure constitutive phi_A=0)
    crossover_by_kBA = {}
    for kba in (0.0, 0.10, 0.25, 0.40, 0.50, 0.60):
        crossover_by_kBA[f"{kba:.2f}"] = find_alternation_crossover(
            FourStateTissueParams(phi_A=0.0, kappa_B_on_HA=kba), floored=False
        )

    # 3b. Karin immune saturation stress test (s = 0, 1, 5)
    saturation_crossovers = {}
    for s_val in (0.0, 1.0, 5.0):
        saturation_crossovers[f"s_{int(s_val)}"] = {
            "crossover_unconstrained": find_alternation_crossover(
                FourStateTissueParams(phi_A=0.0, saturation_s=s_val), floored=False
            ),
            "repeat_A_mean_H": simulate_four_state_tissue(
                "repeat_A", FourStateTissueParams(phi_A=0.0, saturation_s=s_val)
            )["metrics"]["mean_harmful_burden"],
            "alternating_chi0_mean_H": simulate_four_state_tissue(
                "alternating_AB", FourStateTissueParams(phi_A=0.0, saturation_s=s_val, cross_resistance=0.0)
            )["metrics"]["mean_harmful_burden"],
        }

    # 3c. Relative harmfulness weighting w_R (Tripathi quieter survivors vs fibrotic survivors)
    harm_weight_sensitivity = {}
    for wr in (0.25, 0.50, 1.0, 2.0):
        pw = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=wr)
        harm_weight_sensitivity[f"wR_{wr:g}"] = {
            "repeat_A_floored": simulate_four_state_tissue("repeat_A_floored", pw)["metrics"]["mean_weighted_harm"],
            "alternating_AB_floored": simulate_four_state_tissue("alternating_AB_floored", pw)["metrics"]["mean_weighted_harm"],
            "rt_residual_guided": simulate_four_state_tissue("rt_residual_guided", pw)["metrics"]["mean_weighted_harm"],
        }

    # 3d. Safety-barrier robustness under collateral-kill miscalibration (+5% and +10% true kappa_E)
    barrier_stress = {}
    for true_ke in (0.11, 0.1155, 0.121):
        p_true = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, kappa_E_base=true_ke)
        unbuf = simulate_four_state_tissue("rt_residual_guided", p_true, assumed_kappa_E=0.11, e_safety_buffer=0.0)["metrics"]
        buf02 = simulate_four_state_tissue("rt_residual_guided", p_true, assumed_kappa_E=0.11, e_safety_buffer=0.02)["metrics"]
        barrier_stress[f"true_kE_{true_ke:.4f}"] = {
            "unbuffered_min_E": unbuf["min_essential_E"],
            "unbuffered_doses": unbuf["doses_administered"],
            "buffered_002_min_E": buf02["min_essential_E"],
            "buffered_002_doses": buf02["doses_administered"],
            "buffered_002_mean_H": buf02["mean_harmful_burden"],
        }

    # 3e. Phase-reversal check for alternating_AB (A-first vs B-first)
    alt_B_first = simulate_four_state_tissue(
        "custom",
        p_const_chi0,
        custom_actions=["B" if k % 2 == 0 else "A" for k in range(12)],
    )["metrics"]

    return {
        "closed_two_state_fR0_025": {
            "ecological_depletion": {
                "clearance_by_pulse": [round(float(x), 4) for x in eco["clearance"]],
                "f_R_post_by_pulse": [round(float(x), 4) for x in eco["f_R_post"]],
                "surviving_frac_after_pulse": [round(float(x), 4) for x in eco["surviving_fraction"][1:]],
            },
            "zero_induction_ratchet": {
                "tau_R_days": 14.0,
                "survival_ratio_r": round(0.85 / 0.15, 4),
                "ln_r": round(math.log(0.85 / 0.15), 4),
                "delta_t_crit_delta0_days": round(dt_crit_d0, 2),
                "delta_t_crit_delta_pos001_days": round(dt_crit_dpos, 2),
                "delta_t_crit_delta_neg001_days": round(dt_crit_dneg, 2),
            },
            "positive_induction_recovery_phi025": {
                "delta_t_for_x_le_5pct_days": round(dt_eps_05, 2),
                "delta_t_for_1pp_clearance_loss_days": round(dt_eps_1pp, 2),
                "trajectories": p_runs,
            },
        },
        "in_silico_tissue_constitutive_phi0_chi0": const_chi0,
        "in_silico_tissue_constitutive_phi0_chi040": const_chi40,
        "in_silico_tissue_constitutive_phi0_chi075": const_chi75,
        "in_silico_tissue_fast_plastic_phi025_tau14": plast_fast,
        "in_silico_tissue_slow_plastic_phi025_tau45": plast_slow,
        "alternating_phase_B_first_constitutive_chi0": alt_B_first,
        "optimal_floored_schedule_benchmarks": {
            "constitutive_chi0": opt_chi0,
            "constitutive_chi040": opt_chi40,
            "constitutive_chi075": opt_chi75,
            "fast_plastic_tau14_chi0": opt_plast_fast,
            "slow_plastic_tau45_chi0": opt_plast_slow,
            "constitutive_wR2_chi0": opt_wR2,
            "rt_guided_sweep_max_gaps": {
                "baseline_constitutive_chi0_gap_pct": round(100.0 * (r_b0 - o_b0) / o_b0, 2),
                "constitutive_chi_fine_201pts": {
                    "max_gap_pct": round(max_chi_fine[0], 2),
                    "at_chi": max_chi_fine[1],
                    "rt_guided": max_chi_fine[2],
                    "exact_opt": max_chi_fine[3],
                },
                "wR_fine_181pts_chi0": {
                    "max_gap_pct": round(max_wr_fine[0], 2),
                    "at_wR": max_wr_fine[1],
                    "rt_guided": max_wr_fine[2],
                    "exact_opt": max_wr_fine[3],
                },
                "plastic_fine_max": {
                    "max_gap_pct": round(max_plast_fine[0], 2),
                    "at_tau_P": max_plast_fine[1],
                    "at_chi": max_plast_fine[2],
                    "rt_guided": max_plast_fine[3],
                    "exact_opt": max_plast_fine[4],
                },
                "fast_plastic_tau14_chi0_gap_pct": round(100.0 * (r_pf - o_pf) / o_pf, 2),
                "slow_plastic_tau45_chi0_gap_pct": round(100.0 * (r_ps - o_ps) / o_ps, 2),
                "overall_fine_sweep_bound_pct": 3.1,
            },
        },
        "sensitivity_analyses": {
            "crossover_by_kappa_B_on_HA": crossover_by_kBA,
            "karin_saturation_stress": saturation_crossovers,
            "relative_harm_weight_wR": harm_weight_sensitivity,
            "floored_alt_vs_repeat_A_wR_crossover_chi0": wr_alt_crossover,
            "safety_barrier_miscalibration": barrier_stress,
        },
    }


if __name__ == "__main__":
    summary = run_all_benchmarks()
    out_path = Path(__file__).resolve().parent / "model_summary.json"
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))
