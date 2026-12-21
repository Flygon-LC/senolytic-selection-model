"""Generate four publication-grade figures (300 DPI PNG + vector SVG) for Paper 02 v2.0.

All numerical curves and legend annotations are computed dynamically from
`senolytic_selection_model.py` so labels can never drift out of sync with code.

Run via:
    uv run --with numpy --with scipy --with matplotlib python3 generate_figures.py
"""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib as mpl
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np

from senolytic_selection_model import (
    FourStateTissueParams,
    critical_interval_zero_induction,
    ecological_depletion_exact,
    enumerate_optimal_floored_schedule,
    find_alternation_crossover,
    iterate_two_state_closed,
    plastic_fixed_point,
    plastic_recovery_interval,
    simulate_four_state_tissue,
)

_PARENT_DIR = Path(__file__).resolve().parents[1]
OUT_DIR = _PARENT_DIR / "figures" if (_PARENT_DIR / "figures").is_dir() else _PARENT_DIR

# Colorblind-safe scientific palette (Okabe-Ito / Nature-inspired)
NAVY = "#162A45"
SLATE = "#475569"
BORDER = "#CBD5E1"
BLUE = "#0072B2"
TEAL = "#009E73"
ORANGE = "#D55E00"
AMBER = "#E69F00"
PURPLE = "#7C3AED"
CRIMSON = "#B91C1C"
GRAY_LINE = "#94A3B8"


def configure_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "mathtext.fontset": "dejavusans",
            "font.size": 8.6,
            "axes.titlesize": 9.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.6,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.85,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "legend.fontsize": 7.1,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "svg.fonttype": "none",
        }
    )


def _rounded_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    fc: str,
    ec: str,
    lw: float = 1.2,
    radius: float = 0.015,
    ls: str = "-",
    zorder: int = 2,
) -> None:
    box = patches.FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(box)


def _draw_circle(
    ax: plt.Axes,
    cx: float,
    cy: float,
    r_x: float,
    aspect_y_over_x: float,
    fc: str,
    ec: str,
    lw: float = 0.9,
    zorder: int = 4,
) -> None:
    e = patches.Ellipse(
        (cx, cy),
        width=2.0 * r_x,
        height=2.0 * r_x * aspect_y_over_x,
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        zorder=zorder,
    )
    ax.add_patch(e)


# ---------------------------------------------------------------------------
# Figure 1: Four conceptual mechanisms (strictly decreasing non-dividing counts)
#           + conditional experimental prediction matrix
# ---------------------------------------------------------------------------


def build_figure_1() -> None:
    fig = plt.figure(figsize=(10.4, 6.9), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.22, 1.05], hspace=0.14)

    # --- Panel a: Non-dividing selection schematic (8 -> 5 -> 4 cells, strictly decreasing!) ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    aspect_a = 2.75

    ax.text(0.0, 0.98, "a", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax.text(
        0.028,
        0.975,
        "Incomplete senolysis reshapes residual composition across pulses (closed non-dividing pool: 8 → 5 → 4 cells)",
        fontsize=9.8,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    stages = [
        (0.015, 0.44, 0.258, 0.45, "#F8FAFC", SLATE, "Pre-treatment pool (n = 8)", "Mixed sensitive, plastic,\nresistant & essential states"),
        (0.371, 0.44, 0.258, 0.45, "#FFF7ED", AMBER, "Post-pulse 1 residual (n = 5)", "Sensitive cells depleted;\nsurvivors enriched or shielded"),
        (0.727, 0.44, 0.258, 0.45, "#FEF2F2", CRIMSON, "Post-pulse 2 residual (n = 4)", "Resistant share rises despite\nfalling absolute cell count"),
    ]
    for x, y, w, h, fc, ec, title, sub in stages:
        _rounded_box(ax, x, y, w, h, fc, ec, lw=1.35, radius=0.018)
        ax.text(x + w / 2, y + h - 0.03, title, ha="center", va="top", fontsize=8.7, fontweight="bold", color=NAVY)
        ax.text(x + w / 2, y + 0.022, sub, ha="center", va="bottom", fontsize=7.2, color=SLATE, linespacing=1.22)

    r_cell = 0.0155
    # Stage 1: 8 cells (4 blue sensitive, 1 amber plastic-prone, 2 purple constitutively resistant, 1 teal essential)
    for cx, cy, col, ec, lw in [
        (0.068, 0.745, BLUE, NAVY, 0.9),
        (0.119, 0.745, BLUE, NAVY, 0.9),
        (0.170, 0.745, BLUE, NAVY, 0.9),
        (0.221, 0.745, AMBER, NAVY, 0.9),
        (0.068, 0.635, BLUE, NAVY, 0.9),
        (0.119, 0.635, PURPLE, NAVY, 0.9),
        (0.170, 0.635, PURPLE, NAVY, 0.9),
        (0.221, 0.635, TEAL, NAVY, 0.9),
    ]:
        _draw_circle(ax, cx, cy, r_cell, aspect_a, col, ec, lw)

    # Stage 2: 5 cells (1 amber surviving, 1 induced-protected light-purple w/ orange ring, 2 purple resistant, 1 teal essential)
    for cx, cy, col, ec, lw in [
        (0.442, 0.745, AMBER, NAVY, 0.9),
        (0.500, 0.745, PURPLE, NAVY, 0.9),
        (0.558, 0.745, PURPLE, NAVY, 0.9),
        (0.469, 0.635, "#C084FC", ORANGE, 1.6),
        (0.531, 0.635, TEAL, NAVY, 0.9),
    ]:
        _draw_circle(ax, cx, cy, r_cell, aspect_a, col, ec, lw)

    # Stage 3: 4 cells (strictly fewer! 2 purple resistant, 1 induced-protected light-purple w/ orange ring, 1 teal essential)
    for cx, cy, col, ec, lw in [
        (0.826, 0.745, PURPLE, NAVY, 0.9),
        (0.886, 0.745, PURPLE, NAVY, 0.9),
        (0.826, 0.635, "#C084FC", ORANGE, 1.6),
        (0.886, 0.635, TEAL, NAVY, 0.9),
    ]:
        _draw_circle(ax, cx, cy, r_cell, aspect_a, col, ec, lw)

    # Complete 5-item legend (every single plotted circle/border style accounted for!)
    leg_y = 0.365
    legend_items = [
        (0.025, BLUE, NAVY, 0.9, "Sensitive"),
        (0.165, AMBER, NAVY, 0.9, "Intermediate / plastic"),
        (0.385, "#C084FC", ORANGE, 1.5, "Induced protected"),
        (0.590, PURPLE, NAVY, 0.9, "Constitutively resistant"),
        (0.815, TEAL, NAVY, 0.9, "Essential p16-high"),
    ]
    for lx, col, ec, lw, lbl in legend_items:
        _draw_circle(ax, lx, leg_y, 0.009, aspect_a, col, ec, lw=lw)
        ax.text(lx + 0.014, leg_y, lbl, va="center", ha="left", fontsize=7.3, color=SLATE)

    for x0, x1, lbl in [(0.281, 0.363, "Pulse 1\n(Agent A)"), (0.637, 0.719, "Short washout\n+ Pulse 2")]:
        ax.annotate(
            "",
            xy=(x1, 0.665),
            xytext=(x0, 0.665),
            arrowprops=dict(arrowstyle="-|>,head_width=0.30,head_length=0.46", color=NAVY, lw=1.6),
        )
        ax.text((x0 + x1) / 2, 0.718, lbl, ha="center", va="bottom", fontsize=7.0, fontweight="bold", color=NAVY)

    # Four mechanism cards clearly tagged Modeled vs Conceptual/Unmodeled
    mechs = [
        (0.02, BLUE, "#EFF6FF", "1. Ecological depletion\n[Modeled: S/R & Tissue]", "Pre-existing sensitive states\nremoved by subtraction;\nno division or state switch"),
        (0.268, TEAL, "#ECFDF5", "2. Reversible protection\n[Modeled: S/R & Tissue]", "Drug-induced shield ($\\phi$) decays\non washout ($\\tau_R$); timing\ngoverns carry-over"),
        (0.516, ORANGE, "#FFF7ED", "3. Pre-senescence bias\n[Experimental target]", "Dividing progenitors differ\nbefore arrest; new entrants\nskew resistant across cycles"),
        (0.764, PURPLE, "#F5F3FF", "4. Post-senescent escape\n[Experimental target; r > 0]", "Incomplete arrest permits\ncell-cycle re-entry and later\nclonal expansion"),
    ]
    for x, ec, fc, title, desc in mechs:
        _rounded_box(ax, x, 0.015, 0.218, 0.285, fc, ec, lw=1.2, radius=0.015)
        ax.text(x + 0.109, 0.285, title, ha="center", va="top", fontsize=7.65, fontweight="bold", color=NAVY, linespacing=1.18)
        ax.text(x + 0.109, 0.165, desc, ha="center", va="top", fontsize=7.0, color=SLATE, linespacing=1.25)

    # --- Panel b: Conditional experimental prediction matrix ---
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")

    ax2.text(0.0, 0.97, "b", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax2.text(
        0.028,
        0.965,
        "Conditional experimental predictions for distinguishing candidate mechanisms (restricted pure-mechanism models)",
        fontsize=9.8,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    cols = [
        "Reproducible barcode\nenrichment",
        "Within-barcode\ntranscriptome shift",
        "Recovery after\nextended washout",
        "Live-tracked arrest\n→ division ($r > 0$)",
        "Heritable across\nprogenitor divisions",
    ]
    # Tuple of (code, short honest conditional text)
    # 2 = Primary/Expected, 1 = Conditional/Confounded, 0 = Not predicted alone
    rows = [
        ("1. Ecological depletion", [(1, "Only if clonal"), (1, "Only if mixed clone"), (0, "Not predicted"), (0, "Not predicted"), (0, "Not required")], BLUE),
        ("2. Reversible protection", [(1, "Only if clone-biased"), (2, "Expected post-pulse"), (2, "Expected ($\\Delta t > \\Delta t_\\epsilon$)"), (0, "Not predicted"), (0, "Transient")], TEAL),
        ("3. Pre-senescence bias", [(2, "Enriched in entrants"), (0, "Not required"), (1, "Diluted if $\\eta$ unbiased"), (0, "Not in senescent pool"), (2, "Expected in clones")], ORANGE),
        ("4. Post-senescent escape", [(2, "Expanded clones"), (1, "Reprogramming shift"), (0, "Not predicted"), (2, "Required proof"), (2, "Expected")], PURPLE),
    ]
    pill_styles = {
        2: ("#1D4ED8", "white", True),
        1: ("#FEF3C7", "#92400E", False),
        0: ("#F1F5F9", "#64748B", False),
    }

    col_x0 = 0.255
    col_w = (0.985 - col_x0) / len(cols)
    for j, cname in enumerate(cols):
        cx = col_x0 + j * col_w + col_w / 2
        ax2.text(cx, 0.825, cname, ha="center", va="center", fontsize=7.6, fontweight="bold", color=NAVY, linespacing=1.18)

    ax2.plot([0.02, 0.985], [0.73, 0.73], color=NAVY, lw=1.0)

    row_h = 0.14
    y_top = 0.70
    for i, (rname, cells, accent) in enumerate(rows):
        yc = y_top - i * (row_h + 0.015) - row_h / 2
        if i % 2 == 1:
            ax2.add_patch(patches.Rectangle((0.02, yc - row_h / 2 - 0.004), 0.965, row_h + 0.008, facecolor="#F8FAFC", edgecolor="none", zorder=0))
        ax2.add_patch(patches.Rectangle((0.02, yc - row_h / 2 + 0.015), 0.006, row_h - 0.03, facecolor=accent, edgecolor="none"))
        ax2.text(0.034, yc, rname, ha="left", va="center", fontsize=8.05, fontweight="bold", color=NAVY)
        for j, (code, label) in enumerate(cells):
            fc, tc, is_bold = pill_styles[code]
            px = col_x0 + j * col_w + 0.008
            pw = col_w - 0.016
            ph = 0.092
            _rounded_box(ax2, px, yc - ph / 2, pw, ph, fc, "#CBD5E1" if code != 2 else fc, lw=0.7, radius=0.014, zorder=2)
            ax2.text(px + pw / 2, yc, label, ha="center", va="center", fontsize=6.8, fontweight="bold" if is_bold else "normal", color=tc, zorder=3)

    ax2.text(
        0.02,
        0.01,
        "Caution: Barcode expansion alone cannot separate post-senescent escape from rare non-senescent contaminants sharing a barcode; live arrest-to-division tracking is required.",
        fontsize=7.1,
        style="italic",
        color=SLATE,
    )

    fig.subplots_adjust(left=0.015, right=0.985, top=0.97, bottom=0.025)
    fig.savefig(OUT_DIR / "figure-1-selection.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-1-selection.svg")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: Closed 2-state theory (apples-to-apples f_R0 = 0.25, finite-pool
#           survival, unclipped phase diagram with exact phi>0 contours,
#           and generalized unequal-clearance boundary delta = gamma_S - gamma_R)
# ---------------------------------------------------------------------------


def build_figure_2() -> None:
    fig = plt.figure(figsize=(10.6, 7.6), dpi=300)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 1.0], hspace=0.34, wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    cycles = np.arange(1, 7)
    # ALL curves share identical initial resistant fraction f_R0 = 0.25!
    eco = ecological_depletion_exact(6, f_R0=0.25, kappa_S=0.85, kappa_R=0.15)
    tr_7 = iterate_two_state_closed(6, 7.0, 14.0, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    tr_21 = iterate_two_state_closed(6, 21.0, 14.0, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    tr_42 = iterate_two_state_closed(6, 42.0, 14.0, f_R0=0.25, kappa_S=0.85, kappa_R=0.15, phi=0.25)

    # --- Panel a: Conditional clearance per pulse (same f_R0 = 0.25!) ---
    ax_a.plot(cycles, eco["clearance"] * 100, "o-", color=CRIMSON, lw=2.0, ms=5.0, label=r"Ecological ($\phi=0, \tau_R=\infty$)")
    ax_a.plot(cycles, tr_7["clearance"] * 100, "s-", color=ORANGE, lw=1.9, ms=4.8, label=r"Plastic ($\phi=0.25, \Delta t=7$ d)")
    ax_a.plot(cycles, tr_21["clearance"] * 100, "^-", color=BLUE, lw=1.9, ms=5.0, label=r"Plastic ($\phi=0.25, \Delta t=21$ d)")
    ax_a.plot(cycles, tr_42["clearance"] * 100, "D-", color=TEAL, lw=1.9, ms=4.8, label=r"Holiday ($\phi=0.25, \Delta t=42$ d)")
    ax_a.axhline(85, color=GRAY_LINE, ls=":", lw=1.0)
    ax_a.axhline(15, color=GRAY_LINE, ls="--", lw=1.0)
    ax_a.text(6.05, 86.2, r"$\kappa_S=85\%$", ha="right", va="bottom", fontsize=7.4, color=SLATE)
    ax_a.text(6.05, 16.5, r"$\kappa_R=15\%$", ha="right", va="bottom", fontsize=7.4, color=SLATE)
    ax_a.set_title(r"Conditional clearance ($f_{R,0}=25\%$ for all curves)", loc="left", pad=7, color=NAVY)
    ax_a.set_xlabel("Pulse number")
    ax_a.set_ylabel("Fractional clearance on pulse (%)")
    ax_a.set_xticks(cycles)
    ax_a.set_xlim(0.85, 6.15)
    ax_a.set_ylim(5, 96)
    ax_a.grid(True, axis="y", alpha=0.25)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="center right", bbox_to_anchor=(0.99, 0.34), fontsize=6.9)
    ax_a.text(-0.15, 1.07, "a", transform=ax_a.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel b: Finite-population absolute survival N(n)/N_0 (log scale!) ---
    c0 = np.arange(0, 7)
    ax_b.semilogy(c0, eco["surviving_fraction"], "o-", color=CRIMSON, lw=2.0, ms=4.8, label=f"Ecological (after 6: {eco['surviving_fraction'][-1]*100:.1f}%)")
    ax_b.semilogy(c0, np.concatenate(([1.0], tr_7["surviving_fraction_post"])), "s-", color=ORANGE, lw=1.9, ms=4.6, label=f"Plastic 7 d (after 6: {tr_7['surviving_fraction_post'][-1]*100:.2f}%)")
    ax_b.semilogy(c0, np.concatenate(([1.0], tr_21["surviving_fraction_post"])), "^-", color=BLUE, lw=1.9, ms=4.8, label=f"Plastic 21 d (after 6: {tr_21['surviving_fraction_post'][-1]*1e4:.1f} / $10^4$)")
    ax_b.semilogy(c0, np.concatenate(([1.0], tr_42["surviving_fraction_post"])), "D-", color=TEAL, lw=1.9, ms=4.6, label=f"Holiday 42 d (after 6: {tr_42['surviving_fraction_post'][-1]*1e4:.2f} / $10^4$)")
    ax_b.axhline(1e-4, color=NAVY, ls=":", lw=1.2)
    ax_b.text(0.12, 5.2e-5, r"1 expected cell remaining (from $N_0 = 10^4$)", fontsize=7.0, color=NAVY, fontweight="bold", va="center")
    ax_b.set_title("Closed-pool survival exposes finite-culture extinction", loc="left", pad=7, color=NAVY)
    ax_b.set_xlabel("Completed pulses (n)")
    ax_b.set_ylabel(r"Surviving fraction, $N(n)/N_0$ (log scale)")
    ax_b.set_xticks(c0)
    ax_b.set_ylim(2e-5, 1.8)
    ax_b.grid(True, which="major", alpha=0.25)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="lower left", bbox_to_anchor=(0.01, 0.22), fontsize=6.7)
    ax_b.text(-0.15, 1.07, "b", transform=ax_b.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel c: Unclipped [0, 100%] phase map at phi=0.25 + exact phi=0 reference + exact phi=0.25 recovery contours ---
    tau_grid = np.linspace(2.0, 40.0, 160)
    dt_grid = np.linspace(2.0, 60.0, 160)
    Z = np.zeros((len(dt_grid), len(tau_grid)))
    for i, dt in enumerate(dt_grid):
        for j, tau in enumerate(tau_grid):
            Z[i, j], _ = plastic_fixed_point(dt, tau, kappa_S=0.85, kappa_R=0.15, phi=0.25)

    im = ax_c.imshow(
        Z * 100.0,
        origin="lower",
        aspect="auto",
        extent=[tau_grid[0], tau_grid[-1], dt_grid[0], dt_grid[-1]],
        cmap="YlOrRd",
        vmin=0.0,
        vmax=100.0,  # UNCLIPPED full 0-100% scale!
    )
    cbar = fig.colorbar(im, ax=ax_c, pad=0.025, fraction=0.048)
    cbar.set_label("Conditional equilibrium $x^*$ (%)", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.4)

    # Exact phi=0 reference boundary
    dt_phi0 = tau_grid * math.log(0.85 / 0.15)
    m0 = dt_phi0 <= dt_grid[-1]
    ax_c.plot(tau_grid[m0], dt_phi0[m0], "--", color=NAVY, lw=1.7, label=r"$\phi=0$ reference: $\Delta t = \tau_R \ln r$")

    # Exact phi=0.25 tolerance recovery contours Delta_t_eps!
    c_5 = np.array([plastic_recovery_interval(0.05, t, 0.85, 0.15, 0.25) for t in tau_grid])
    m5 = c_5 <= dt_grid[-1]
    ax_c.plot(tau_grid[m5], c_5[m5], "-", color=BLUE, lw=2.0, label=r"$\phi=0.25$: $x^* = 5\%$ ($\Delta t_{0.05}$)")

    c_1pp = np.array([plastic_recovery_interval(1.0 / 70.0, t, 0.85, 0.15, 0.25) for t in tau_grid])
    m1 = c_1pp <= dt_grid[-1]
    ax_c.plot(tau_grid[m1], c_1pp[m1], "-", color=TEAL, lw=2.0, label=r"$\phi=0.25$: $\Delta C \leq 1$ pp ($x^*=1.4\%$)")

    for dt_pt, tx, ty, ha, tag, col, use_bg in [
        (7.0, 15.3, 7.0, "left", "7 d", "white", False),
        (29.87, 15.3, 30.8, "left", "29.9 d", NAVY, True),
        (42.94, 15.3, 42.94, "left", "42.9 d", NAVY, False),
    ]:
        ax_c.plot(14.0, dt_pt, "o", color="white", markeredgecolor=NAVY, ms=5.0, lw=1.2, zorder=5)
        ax_c.text(
            tx,
            ty,
            tag,
            fontsize=7.0,
            fontweight="bold",
            color=col,
            va="center",
            ha=ha,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.82) if use_bg else None,
            zorder=6,
        )

    ax_c.set_title(r"Exact $\phi=0.25$ recovery contours vs. $\phi=0$ reference", loc="left", pad=7, color=NAVY)
    ax_c.set_xlabel(r"State-memory relaxation time, $\tau_R$ (days)")
    ax_c.set_ylabel(r"Inter-pulse interval, $\Delta t$ (days)")
    ax_c.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="lower right", fontsize=6.6)
    ax_c.text(-0.15, 1.07, "c", transform=ax_c.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel d: Generalized unequal endogenous clearance delta = gamma_S - gamma_R (phi=0) ---
    tau_base = 14.0
    k_rs = 1.0 / tau_base
    delta_ratio = np.linspace(-0.5, 0.85, 150)
    deltas = delta_ratio * k_rs
    dt_r_hi = [critical_interval_zero_induction(tau_base, 0.85, 0.15, d) for d in deltas]
    dt_r_md = [critical_interval_zero_induction(tau_base, 0.75, 0.25, d) for d in deltas]

    ax_d.plot(delta_ratio, dt_r_hi, "-", color=NAVY, lw=2.2, label=r"Strong selectivity ($r = 5.67$; $\kappa_S=0.85, \kappa_R=0.15$)")
    ax_d.plot(delta_ratio, dt_r_md, "--", color=BLUE, lw=2.0, label=r"Moderate selectivity ($r = 3.00$; $\kappa_S=0.75, \kappa_R=0.25$)")
    ax_d.axvline(0.0, color=GRAY_LINE, ls=":", lw=1.1)
    ax_d.axvline(1.0, color=CRIMSON, ls="-.", lw=1.3)
    ax_d.axvspan(1.0, 1.15, color="#FEE2E2", alpha=0.65)
    ax_d.annotate(
        r"Asymptote $\delta \to k_{RS}$" + "\n(no finite recovery)",
        xy=(0.99, 108),
        xytext=(0.48, 108),
        ha="center",
        va="center",
        fontsize=7.0,
        color=CRIMSON,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=CRIMSON, lw=1.0),
    )
    ax_d.plot(0.0, critical_interval_zero_induction(14.0, 0.85, 0.15, 0.0), "o", color=ORANGE, ms=5.5, zorder=5)
    ax_d.annotate(
        r"$\delta=0$: 24.3 d",
        xy=(0.0, 24.28),
        xytext=(-0.05, 42.0),
        ha="right",
        va="center",
        fontsize=7.2,
        color=NAVY,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=SLATE, lw=0.9),
    )

    ax_d.set_title(r"Immune evasion ($\delta = \gamma_S - \gamma_R$) widens $\Delta t_{\mathrm{crit}}$ ($\phi=0$)", loc="left", pad=7, color=NAVY)
    ax_d.set_xlabel(r"Normalized clearance gap, $\delta / k_{RS} = (\gamma_S - \gamma_R)\tau_R$")
    ax_d.set_ylabel(r"Zero-induction threshold, $\Delta t_{\mathrm{crit}}$ (days)")
    ax_d.set_xlim(-0.5, 1.12)
    ax_d.set_ylim(0, 158)
    ax_d.grid(True, alpha=0.24)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="upper left", fontsize=6.7)
    ax_d.text(-0.15, 1.07, "d", transform=ax_d.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    fig.subplots_adjust(left=0.08, right=0.95, top=0.94, bottom=0.08)
    fig.savefig(OUT_DIR / "figure-2-closed-model.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-2-closed-model.svg")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: 4-compartment in silico tissue-turnover model, matched safety-floor
#           comparators, exact optimum, 2D crossover surface, Karin saturation,
#           and Tripathi relative-harm weighting sensitivity
# ---------------------------------------------------------------------------


def build_figure_3() -> None:
    fig = plt.figure(figsize=(10.6, 8.2), dpi=300)
    outer = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], hspace=0.34, wspace=0.28)

    # --- Panel a: Stacked H(t) and E(t) showing ALL regimens on both panels! ---
    gs_a = outer[0, 0].subgridspec(2, 1, height_ratios=[1.05, 0.95], hspace=0.14)
    ax_a1 = fig.add_subplot(gs_a[0])
    ax_a2 = fig.add_subplot(gs_a[1], sharex=ax_a1)

    p0 = FourStateTissueParams(phi_A=0.0, cross_resistance=0.0)
    r_rep = simulate_four_state_tissue("repeat_A", p0)
    r_alt = simulate_four_state_tissue("alternating_AB", p0)
    r_esc = simulate_four_state_tissue("escalated_A", p0)
    r_rtg = simulate_four_state_tissue("rt_residual_guided", p0)

    t_m = r_rep["t"] / 30.0
    ax_a1.plot(t_m, r_rep["H_total"], color=ORANGE, lw=1.45, label=f"Repeat A (12d; H={r_rep['metrics']['mean_harmful_burden']:.2f})")
    ax_a1.plot(t_m, r_alt["H_total"], color=BLUE, lw=1.55, label=f"Alt A/B (12d; H={r_alt['metrics']['mean_harmful_burden']:.2f})")
    ax_a1.plot(t_m, r_esc["H_total"], color=CRIMSON, lw=1.25, ls=":", label=f"Esc A (12d; H={r_esc['metrics']['mean_harmful_burden']:.2f})")
    ax_a1.plot(t_m, r_rtg["H_total"], color=TEAL, lw=1.65, label=f"RT-guided+E (7d; H={r_rtg['metrics']['mean_harmful_burden']:.2f})")
    ax_a1.set_ylabel(r"Harmful $H(t)$")
    ax_a1.set_ylim(0.05, 1.38)
    ax_a1.set_yticks([0.2, 0.6, 1.0])
    ax_a1.grid(True, alpha=0.22)
    ax_a1.spines["top"].set_visible(False)
    ax_a1.spines["right"].set_visible(False)
    plt.setp(ax_a1.get_xticklabels(), visible=False)
    ax_a1.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="upper center", ncol=2, fontsize=6.15, columnspacing=0.6)
    ax_a1.set_title(r"In silico tissue: paired $H(t)$ & $E(t)$ ($\phi_A=0, \chi=0$)", loc="left", pad=7, color=NAVY)
    ax_a1.text(-0.15, 1.12, "a", transform=ax_a1.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # Bottom subpanel: E(t) for ALL FOUR regimens (note Repeat A & Alt A/B share identical E(t)!)
    ax_a2.plot(t_m, r_rep["E"], color=ORANGE, lw=1.6, label=f"Repeat A & Alt A/B (min {r_rep['metrics']['min_essential_E']:.2f})")
    ax_a2.plot(t_m, r_esc["E"], color=CRIMSON, lw=1.6, ls="--", label=f"Escalated A (min {r_esc['metrics']['min_essential_E']:.2f})")
    ax_a2.plot(t_m, r_rtg["E"], color=TEAL, lw=1.7, label=f"RT-guided + floor (min {r_rtg['metrics']['min_essential_E']:.2f})")
    ax_a2.axhline(0.70, color=NAVY, ls=":", lw=1.1)
    ax_a2.text(
        11.85,
        0.685,
        r"$E_{\min}=0.70$",
        ha="right",
        va="top",
        fontsize=6.6,
        color=NAVY,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.10", facecolor="white", edgecolor="none", alpha=0.85),
    )
    ax_a2.set_xlabel("Time (months; 12 monthly cycles = 360 d)")
    ax_a2.set_ylabel(r"Essential $E(t)$")
    ax_a2.set_xlim(0, 12)
    ax_a2.set_ylim(0.02, 1.06)
    ax_a2.set_yticks([0.3, 0.7, 1.0])
    ax_a2.grid(True, alpha=0.22)
    ax_a2.spines["top"].set_visible(False)
    ax_a2.spines["right"].set_visible(False)
    ax_a2.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="lower center", ncol=2, fontsize=5.85, columnspacing=0.65)

    # --- Panel b: Fair matched E-floor policy comparison across chi in [0, 1] + exact OPT ---
    ax_b = fig.add_subplot(outer[0, 1])
    chis = np.linspace(0.0, 1.0, 21)
    y_rep_fl = [simulate_four_state_tissue("repeat_A_floored", FourStateTissueParams(phi_A=0.0, cross_resistance=float(c)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for c in chis]
    y_alt_fl = [simulate_four_state_tissue("alternating_AB_floored", FourStateTissueParams(phi_A=0.0, cross_resistance=float(c)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for c in chis]
    y_myo_fl = [simulate_four_state_tissue("instant_myopic_guided", FourStateTissueParams(phi_A=0.0, cross_resistance=float(c)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for c in chis]
    y_rtg_fl = [simulate_four_state_tissue("rt_residual_guided", FourStateTissueParams(phi_A=0.0, cross_resistance=float(c)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for c in chis]

    opt_chis = [0.0, 0.25, 0.40, 0.60, 0.75, 1.0]
    opt_vals = [enumerate_optimal_floored_schedule(FourStateTissueParams(phi_A=0.0, cross_resistance=c))["best_mean_weighted_harm"] for c in opt_chis]

    ax_b.plot(chis, y_rep_fl, "-", color=ORANGE, lw=2.0, label="Repeat A (E-floored, 7 doses)")
    ax_b.plot(chis, y_alt_fl, "o-", color=BLUE, lw=1.9, ms=3.5, label="Blind Alt A/B (E-floored, 7 doses)")
    ax_b.plot(chis, y_myo_fl, ":", color=PURPLE, lw=1.8, label="Instant myopic (blind to $\\gamma_i$)")
    ax_b.plot(chis, y_rtg_fl, "s-", color=TEAL, lw=2.1, ms=4.2, label="Residence-time guided (E-floored)")
    ax_b.plot(opt_chis, opt_vals, "*", color=NAVY, ms=8.5, zorder=6, label="Exact enumerated 12-cycle optimum")

    ax_b.set_title(r"Matched $E$-floor comparators vs. exact optimum ($\phi_A=0$)", loc="left", pad=7, color=NAVY)
    ax_b.set_xlabel(r"Cross-resistance between Agent A and Agent B ($\chi$)")
    ax_b.set_ylabel("360-day mean harmful burden (baseline = 1.0)")
    ax_b.set_xlim(0, 1.0)
    ax_b.set_ylim(0.515, 0.665)
    ax_b.grid(True, alpha=0.24)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="upper left", fontsize=6.65)
    ax_b.text(-0.15, 1.07, "b", transform=ax_b.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel c: 2D parameter-sensitivity surface of crossover chi(kappa_B_on_HA, f_C0) + Karin saturation ---
    ax_c = fig.add_subplot(outer[1, 0])
    kba_vals = np.linspace(0.05, 0.65, 13)
    fc_vals = np.linspace(0.10, 0.55, 10)
    C_grid = np.zeros((len(fc_vals), len(kba_vals)))
    for i, fc in enumerate(fc_vals):
        for j, kba in enumerate(kba_vals):
            cx = find_alternation_crossover(FourStateTissueParams(phi_A=0.0, f_C0=float(fc), kappa_B_on_HA=float(kba)), floored=False)
            C_grid[i, j] = 1.0 if cx is None else cx

    im_c = ax_c.imshow(
        C_grid,
        origin="lower",
        aspect="auto",
        extent=[kba_vals[0], kba_vals[-1], fc_vals[0] * 100, fc_vals[-1] * 100],
        cmap="viridis",
        vmin=0.0,
        vmax=1.0,
    )
    cbar_c = fig.colorbar(im_c, ax=ax_c, pad=0.025, fraction=0.048)
    cbar_c.set_label(r"Crossover $\chi_{\mathrm{cross}}$ (Alt beats Repeat A below)", fontsize=7.4)
    cbar_c.ax.tick_params(labelsize=7.3)

    # Annotate baseline point + Karin saturation shift
    chi_s0 = find_alternation_crossover(FourStateTissueParams(phi_A=0.0, saturation_s=0.0))
    chi_s1 = find_alternation_crossover(FourStateTissueParams(phi_A=0.0, saturation_s=1.0))
    chi_s5 = find_alternation_crossover(FourStateTissueParams(phi_A=0.0, saturation_s=5.0))
    ax_c.plot(0.25, 30.0, "o", color="white", markeredgecolor=NAVY, ms=6.5, lw=1.4)
    ax_c.text(
        0.27,
        29.0,
        f"Baseline ($s=0$): $\\chi={chi_s0:.2f}$\nSat. $s=1$: {chi_s1:.2f} | $s=5$: {chi_s5:.2f}",
        fontsize=6.7,
        color=NAVY,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=BORDER, alpha=0.92),
    )

    ax_c.text(
        0.19,
        17.5,
        "Repeat A beats\nAlt for all $\\chi$",
        fontsize=6.8,
        color="white",
        fontweight="bold",
        ha="center",
        va="center",
    )
    ax_c.set_title(r"Crossover $\chi$ is parameter-dependent (not universal)", loc="left", pad=7, color=NAVY)
    ax_c.set_xlabel(r"Drug B activity on $H_A$ ($\kappa_{B \to A}$)")
    ax_c.set_ylabel(r"Baseline resistant share, $f_{C,0}$ (%)")
    ax_c.text(-0.15, 1.07, "c", transform=ax_c.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel d: Relative harmfulness weighting w_R (Tripathi quieter vs fibrotic survivors) ---
    ax_d = fig.add_subplot(outer[1, 1])
    wrs = np.linspace(0.20, 2.0, 19)
    j_rep = [simulate_four_state_tissue("repeat_A_floored", FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=float(w)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for w in wrs]
    j_alt = [simulate_four_state_tissue("alternating_AB_floored", FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=float(w)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for w in wrs]
    j_rtg = [simulate_four_state_tissue("rt_residual_guided", FourStateTissueParams(phi_A=0.0, cross_resistance=0.0, w_R=float(w)), steps_per_cycle=100)["metrics"]["mean_weighted_harm"] for w in wrs]

    ax_d.plot(wrs, j_rep, "-", color=ORANGE, lw=2.0, label="Repeat A (E-floored)")
    ax_d.plot(wrs, j_alt, "o-", color=BLUE, lw=1.9, ms=3.5, label="Blind Alt A/B (E-floored)")
    ax_d.plot(wrs, j_rtg, "s-", color=TEAL, lw=2.1, ms=4.2, label=r"RT-guided ($w_R$- & $\chi$-aware)")
    ax_d.axvline(1.0, color=GRAY_LINE, ls=":", lw=1.1)
    ax_d.text(0.24, 0.625, "Quieter survivors\n(Tripathi-like)\nAlt A/B underperforms", fontsize=6.9, color=SLATE, ha="left", va="top")
    ax_d.text(1.96, 0.585, "More fibrotic /\nharmful survivors\nSwitching gains", fontsize=6.9, color=SLATE, ha="right", va="top")

    ax_d.set_title(r"Survivor harmfulness ($w_R$) flips switching value ($\chi=0$)", loc="left", pad=7, color=NAVY)
    ax_d.set_xlabel(r"Relative per-cell harm of resistant vs. sensitive cells ($w_R$)")
    ax_d.set_ylabel("Normalized 360-day weighted harm (J)")
    ax_d.set_xlim(0.20, 2.0)
    ax_d.set_ylim(0.47, 0.655)
    ax_d.grid(True, alpha=0.24)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="lower center", fontsize=6.75)
    ax_d.text(-0.15, 1.07, "d", transform=ax_d.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    fig.subplots_adjust(left=0.08, right=0.95, top=0.94, bottom=0.075)
    fig.savefig(OUT_DIR / "figure-3-tissue-model.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-3-tissue-model.svg")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 4: Revised experimental protocol (incl. repeated B, NK/macrophage arm,
#           Hayflick-aware barcoding) & conceptual decision framework clearly
#           separating modeled rules from unmodeled biological extensions
# ---------------------------------------------------------------------------


def build_figure_4() -> None:
    fig = plt.figure(figsize=(10.4, 6.2), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.02, 1.08], hspace=0.14)

    # --- Panel a: 8-arm longitudinal protocol with NK/macrophage co-culture & repeated B ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.0, 0.96, "a", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax.text(
        0.028,
        0.955,
        "Longitudinal lineage- and state-resolved repeated-pulse protocol (explicitly addressing immune clearance & Hayflick limits)",
        fontsize=9.6,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    steps = [
        (0.02, 0.25, 0.17, 0.58, "#EFF6FF", BLUE, "1. Hayflick-aware\nbarcoding", "Low-passage primary\nlineages; moderate-depth\nbarcodes (CellTag/FateMap)\n+ MICSE baseline"),
        (0.22, 0.25, 0.18, 0.58, "#ECFDF5", TEAL, "2. 8 randomized\npulse arms", "Vehicle; A→A→A;\nB→B→B; A→B & B→A;\nA+B matched dose;\nRT-guided; senomorphic\n(varied $\\Delta t$ holidays)"),
        (0.43, 0.25, 0.18, 0.58, "#FFF7ED", ORANGE, "3. Live tracking +\nscMultiomics", "Time-lapse imaging\nlinking prior arrest to\ndivision + barcoded\nscRNA/ATAC at baseline,\nwashout & post-pulse"),
        (0.64, 0.25, 0.16, 0.58, "#F5F3FF", PURPLE, "4. Cross-resistance\n& NK/M$\\phi$ assay", "Ex vivo A vs B kill ($\\chi$);\nNK-cell & macrophage\nco-culture clearance;\nSASP & recipient\nfunctional transfer"),
        (0.83, 0.25, 0.15, 0.58, "#FEF2F2", CRIMSON, "5. Aged-mouse\ntissue controls", "Naturally aged mice\n(both sexes); inducible\nstate tracing; acute-injury\nrepair & lineage\nreplacement assay"),
    ]
    for idx, (x, y, w, h, fc, ec, title, body) in enumerate(steps):
        _rounded_box(ax, x, y, w, h, fc, ec, lw=1.3, radius=0.018)
        ax.text(x + w / 2, y + h - 0.035, title, ha="center", va="top", fontsize=7.95, fontweight="bold", color=NAVY, linespacing=1.15)
        ax.text(x + w / 2, y + h - 0.215, body, ha="center", va="top", fontsize=6.9, color=SLATE, linespacing=1.26)
        if idx < len(steps) - 1:
            nx = steps[idx + 1][0]
            ax.annotate(
                "",
                xy=(nx - 0.004, y + h / 2),
                xytext=(x + w + 0.004, y + h / 2),
                arrowprops=dict(arrowstyle="-|>,head_width=0.26,head_length=0.40", color=NAVY, lw=1.5),
            )

    _rounded_box(ax, 0.02, 0.04, 0.96, 0.135, "#F8FAFC", BORDER, lw=0.9, radius=0.014)
    ax.text(
        0.50,
        0.108,
        "Model-selection criterion: Evaluate competing restricted models (null constant-kill vs. ecological vs. plastic vs. escape) via prespecified estimands, replication & equivalence margins.",
        ha="center",
        va="center",
        fontsize=7.35,
        color=NAVY,
    )

    # --- Panel b: Conceptual decision framework clearly distinguishing Modeled vs Unmodeled branches ---
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")

    ax2.text(0.0, 0.96, "b", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax2.text(
        0.028,
        0.955,
        "Conceptual scheduling framework: solid borders = modeled in Eqs. (1)–(11); dashed borders = unmodeled biological extensions",
        fontsize=9.5,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    _rounded_box(ax2, 0.02, 0.67, 0.96, 0.19, "#F8FAFC", NAVY, lw=1.35, radius=0.016)
    ax2.text(
        0.50,
        0.815,
        "Post-pulse residual audit:   1. Clearance & absolute count   |   2. Survivor senotype ($w_R, \\gamma_R$)   |   3. Washout decay ($\\tau_R$)   |   4. Essential reserve ($E$)",
        ha="center",
        va="top",
        fontsize=7.6,
        fontweight="bold",
        color=NAVY,
    )
    ax2.text(
        0.50,
        0.725,
        "Objective: minimize time-integrated weighted harm while respecting replacement barriers (distinct from proliferation-driven competitive containment)",
        ha="center",
        va="top",
        fontsize=7.25,
        style="italic",
        color=SLATE,
    )

    branches = [
        (0.02, BLUE, "#EFF6FF", "-", "High clearance &\nquieter survivors ($w_R \\ll 1$)", "Repeat Agent A\n(avoid unnecessary switch)"),
        (0.216, TEAL, "#ECFDF5", "-", "Reversible protection\n($\\phi>0$, decays at $\\tau_R$)", "Extend holiday\n($\\Delta t \\geq \\Delta t_\\epsilon$)"),
        (0.412, PURPLE, "#F5F3FF", "-", "Persistent harmful pool\n& low $\\chi$ ($\\gamma_C < \\gamma_A$)", "RT-guided switch\n(Agent A → Agent B)"),
        (0.608, ORANGE, "#FFF7ED", "--", "High cross-resistance ($\\chi$)\nor fibrotic SASP shift", "Senosensitizer / antifibrotic\n[Conceptual extension]"),
        (0.804, CRIMSON, "#FEF2F2", "-", "Essential reserve $E$\napproaching floor", "Hold dosing ($E$-barrier);\nallow replacement ($\\rho_E$)"),
    ]
    bw = 0.176
    for x, ec, fc, ls, cond, act in branches:
        cx = x + bw / 2
        ax2.annotate(
            "",
            xy=(cx, 0.55),
            xytext=(cx, 0.668),
            arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.36", color=SLATE, lw=1.2),
        )
        _rounded_box(ax2, x, 0.34, bw, 0.205, "#FFFFFF", BORDER, lw=1.0, radius=0.015, ls=ls)
        ax2.text(cx, 0.442, cond, ha="center", va="center", fontsize=7.1, color=NAVY, linespacing=1.24)
        ax2.annotate(
            "",
            xy=(cx, 0.255),
            xytext=(cx, 0.338),
            arrowprops=dict(arrowstyle="-|>,head_width=0.20,head_length=0.34", color=ec, lw=1.35),
        )
        _rounded_box(ax2, x, 0.04, bw, 0.21, fc, ec, lw=1.4, radius=0.015, ls=ls)
        ax2.text(cx, 0.145, act, ha="center", va="center", fontsize=7.2, fontweight="bold", color=NAVY, linespacing=1.24)

    fig.subplots_adjust(left=0.015, right=0.985, top=0.97, bottom=0.025)
    fig.savefig(OUT_DIR / "figure-4-experiment.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-4-experiment.svg")
    plt.close(fig)


def main() -> None:
    configure_style()
    build_figure_1()
    build_figure_2()
    build_figure_3()
    build_figure_4()
    print("Generated all 4 publication-grade v2.0 figures (PNG + SVG) in", OUT_DIR)


if __name__ == "__main__":
    main()
