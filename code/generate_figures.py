"""Generate publication-grade figures (300 DPI PNG + vector SVG) for Paper 02.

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
    TissueRegimenParams,
    ecological_depletion_exact,
    iterate_plastic_map,
    plastic_fixed_point,
    simulate_tissue_regimen,
)

OUT_DIR = Path(__file__).resolve().parents[1]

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
            "font.size": 8.8,
            "axes.titlesize": 9.8,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.8,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.85,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "legend.fontsize": 7.4,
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
    """Draw a visually round circle on a non-square Axes."""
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
# Figure 1: Four mechanisms + diagnostic signature matrix
# ---------------------------------------------------------------------------


def build_figure_1() -> None:
    fig = plt.figure(figsize=(10.2, 6.5), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.22, 1.0], hspace=0.14)

    # --- Panel a: Population trajectory schematic ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    # Axes visual width/height ratio for Panel a (~10.0 x 3.45 -> ~2.9)
    aspect_a = 2.85

    ax.text(0.0, 0.98, "a", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax.text(
        0.028,
        0.975,
        "Incomplete senolysis reshapes population composition across repeated pulses (even without division)",
        fontsize=10.1,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    stages = [
        (0.02, 0.43, 0.27, 0.46, "#F8FAFC", SLATE, "Pre-treatment pool", "Mixed senotypes & lineages\n(sensitive + persistent)"),
        (0.365, 0.43, 0.27, 0.46, "#FFF7ED", AMBER, "Post-pulse 1 residual", "Shifted by selective killing\nand/or induced protection"),
        (0.71, 0.43, 0.27, 0.46, "#FEF2F2", CRIMSON, "Post-repeat residual", "Enriched resistance, memory,\nimmune evasion, or escape"),
    ]
    for x, y, w, h, fc, ec, title, sub in stages:
        _rounded_box(ax, x, y, w, h, fc, ec, lw=1.4, radius=0.018)
        ax.text(x + w / 2, y + h - 0.032, title, ha="center", va="top", fontsize=9.1, fontweight="bold", color=NAVY)
        ax.text(x + w / 2, y + 0.025, sub, ha="center", va="bottom", fontsize=7.4, color=SLATE, linespacing=1.22)

    # Cells cleanly placed in y = 0.62..0.76 (well above subtitle y = 0.45..0.55)
    r_cell = 0.0155
    # Stage 1 (8 cells in 2 clean rows)
    for cx, cy, col, ec in [
        (0.075, 0.745, BLUE, NAVY),
        (0.128, 0.745, BLUE, NAVY),
        (0.181, 0.745, BLUE, NAVY),
        (0.234, 0.745, AMBER, NAVY),
        (0.075, 0.635, BLUE, NAVY),
        (0.128, 0.635, AMBER, NAVY),
        (0.181, 0.635, PURPLE, NAVY),
        (0.234, 0.635, TEAL, NAVY),
    ]:
        _draw_circle(ax, cx, cy, r_cell, aspect_a, col, ec)

    # Stage 2 (5 cells in 2 centered rows)
    for cx, cy, col, ec in [
        (0.440, 0.745, AMBER, NAVY),
        (0.500, 0.745, PURPLE, NAVY),
        (0.560, 0.745, PURPLE, NAVY),
        (0.468, 0.635, "#C084FC", ORANGE),
        (0.532, 0.635, TEAL, NAVY),
    ]:
        _draw_circle(ax, cx, cy, r_cell, aspect_a, col, ec, lw=1.2 if ec == ORANGE else 0.9)

    # Stage 3 (6 cells in 2 centered rows)
    for cx, cy, col, ec in [
        (0.785, 0.745, PURPLE, NAVY),
        (0.845, 0.745, PURPLE, NAVY),
        (0.905, 0.745, "#5B21B6", CRIMSON),
        (0.785, 0.635, "#5B21B6", CRIMSON),
        (0.845, 0.635, "#5B21B6", CRIMSON),
        (0.905, 0.635, TEAL, NAVY),
    ]:
        _draw_circle(ax, cx, cy, r_cell, aspect_a, col, ec, lw=1.1 if ec == CRIMSON else 0.9)

    # Legend strip cleanly between stage boxes and mechanism cards
    leg_y = 0.36
    legend_items = [
        (0.045, BLUE, NAVY, "Drug-sensitive senotype"),
        (0.285, AMBER, NAVY, "Intermediate / plastic state"),
        (0.545, PURPLE, NAVY, "Resistant / persistent senotype"),
        (0.805, TEAL, NAVY, "Essential p16-high lineage"),
    ]
    for lx, col, ec, lbl in legend_items:
        _draw_circle(ax, lx, leg_y, 0.0095, aspect_a, col, ec, lw=0.8)
        ax.text(lx + 0.016, leg_y, lbl, va="center", ha="left", fontsize=7.5, color=SLATE)

    # Arrows between boxes
    for x0, x1, lbl in [(0.294, 0.361, "Pulse 1\n(Agent A)"), (0.639, 0.706, "Washout +\nPulses 2–n")]:
        ax.annotate(
            "",
            xy=(x1, 0.66),
            xytext=(x0, 0.66),
            arrowprops=dict(arrowstyle="-|>,head_width=0.32,head_length=0.50", color=NAVY, lw=1.7),
        )
        ax.text((x0 + x1) / 2, 0.72, lbl, ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=NAVY)

    # Four mechanism summary cards
    mechs = [
        (0.02, BLUE, "#EFF6FF", "1. Ecological depletion", "Pre-existing sensitive cells\nremoved by subtraction;\nno division or state switch"),
        (0.268, TEAL, "#ECFDF5", "2. State protection", "Reversible stress shield\ninduced within survivors;\ndecays on washout ($\\tau_R$)"),
        (0.516, ORANGE, "#FFF7ED", "3. Pre-senescence bias", "Progenitor clones differ\nbefore arrest; new entrants\nskew resistant across cycles"),
        (0.764, PURPLE, "#F5F3FF", "4. Post-senescent escape", "Incomplete arrest allows\ncell-cycle re-entry and\nlater clonal expansion"),
    ]
    for x, ec, fc, title, desc in mechs:
        _rounded_box(ax, x, 0.02, 0.218, 0.275, fc, ec, lw=1.2, radius=0.015)
        ax.text(x + 0.109, 0.27, title, ha="center", va="top", fontsize=8.3, fontweight="bold", color=NAVY)
        ax.text(x + 0.109, 0.195, desc, ha="center", va="top", fontsize=7.25, color=SLATE, linespacing=1.28)

    # --- Panel b: Diagnostic experimental signature matrix ---
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")

    ax2.text(0.0, 0.97, "b", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax2.text(
        0.028,
        0.965,
        "Diagnostic readouts separating the four mechanisms in a barcoded repeated-pulse study",
        fontsize=10.1,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    cols = [
        "Stable pre-existing\nbarcode enrichment",
        "Within-barcode\nstate shift",
        "Resensitization\nafter drug holiday",
        "Absolute cell-count\nexpansion ($r > 0$)",
        "Heritable across\ncell divisions",
    ]
    rows = [
        ("1. Ecological depletion", [2, 0, 0, 0, 0], BLUE),
        ("2. Drug-induced protection", [0, 2, 2, 0, 0], TEAL),
        ("3. Pre-senescence selection", [2, 0, 1, 0, 2], ORANGE),
        ("4. Post-senescent escape", [2, 1, 0, 2, 2], PURPLE),
    ]
    pill_styles = {
        2: ("#1D4ED8", "white", "Strong / Diagnostic"),
        1: ("#FEF3C7", "#92400E", "Partial / Context"),
        0: ("#F1F5F9", "#64748B", "Absent"),
    }

    col_x0 = 0.265
    col_w = (0.985 - col_x0) / len(cols)

    for j, cname in enumerate(cols):
        cx = col_x0 + j * col_w + col_w / 2
        ax2.text(cx, 0.815, cname, ha="center", va="center", fontsize=7.8, fontweight="bold", color=NAVY, linespacing=1.2)

    ax2.plot([0.02, 0.985], [0.725, 0.725], color=NAVY, lw=1.0)

    row_h = 0.14
    y_top = 0.695
    for i, (rname, vals, accent) in enumerate(rows):
        yc = y_top - i * (row_h + 0.015) - row_h / 2
        if i % 2 == 1:
            ax2.add_patch(
                patches.Rectangle((0.02, yc - row_h / 2 - 0.004), 0.965, row_h + 0.008, facecolor="#F8FAFC", edgecolor="none", zorder=0)
            )
        ax2.add_patch(patches.Rectangle((0.02, yc - row_h / 2 + 0.015), 0.006, row_h - 0.03, facecolor=accent, edgecolor="none"))
        ax2.text(0.036, yc, rname, ha="left", va="center", fontsize=8.3, fontweight="bold", color=NAVY)
        for j, code in enumerate(vals):
            fc, tc, label = pill_styles[code]
            px = col_x0 + j * col_w + 0.012
            pw = col_w - 0.024
            ph = 0.088
            _rounded_box(ax2, px, yc - ph / 2, pw, ph, fc, "#CBD5E1" if code != 2 else fc, lw=0.7, radius=0.015, zorder=2)
            ax2.text(px + pw / 2, yc, label, ha="center", va="center", fontsize=7.2, fontweight="bold" if code == 2 else "normal", color=tc, zorder=3)

    ax2.text(
        0.02,
        0.015,
        "Note: Mixed mechanisms can co-occur; live-cell imaging paired with barcoded single-cell multiomics separates within-cell conversion from selective survival.",
        fontsize=7.3,
        style="italic",
        color=SLATE,
    )

    fig.subplots_adjust(left=0.015, right=0.985, top=0.97, bottom=0.025)
    fig.savefig(OUT_DIR / "figure-1-selection.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-1-selection.svg")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: Quantitative S/R repeated-pulse model + tissue regimen dynamics
# ---------------------------------------------------------------------------


def build_figure_2() -> None:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.0), dpi=300)
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # --- Panel a: Clearance fraction decay across cycles ---
    cycles = np.arange(1, 7)
    eco = ecological_depletion_exact(n_pulses=6, f_R0=0.25, kappa_S=0.85, kappa_R=0.15)
    p_short = iterate_plastic_map(6, delta_t=7.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    p_med = iterate_plastic_map(6, delta_t=21.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)
    p_hol = iterate_plastic_map(6, delta_t=42.0, tau_R=14.0, f_R0=0.05, kappa_S=0.85, kappa_R=0.15, phi=0.25)

    ax_a.plot(cycles, eco["clearance"] * 100, "o-", color=CRIMSON, lw=2.1, ms=5.5, label=r"Ecological depletion (no plasticity, $f_{R,0}=25\%$)")
    ax_a.plot(cycles, p_short["clearance"] * 100, "s-", color=ORANGE, lw=2.0, ms=5.2, label=r"Plastic protection, short ($\Delta t=7$ d $< \tau_R$)")
    ax_a.plot(cycles, p_med["clearance"] * 100, "^-", color=BLUE, lw=2.0, ms=5.5, label=r"Plastic protection, medium ($\Delta t=21$ d)")
    ax_a.plot(cycles, p_hol["clearance"] * 100, "D-", color=TEAL, lw=2.0, ms=5.0, label=r"Plastic protection, holiday ($\Delta t=42$ d $= 3\tau_R$)")
    ax_a.axhline(85, color=GRAY_LINE, ls=":", lw=1.0)
    ax_a.axhline(15, color=GRAY_LINE, ls="--", lw=1.0)
    ax_a.text(6.02, 86.5, r"$\kappa_S = 85\%$", ha="right", va="bottom", fontsize=7.6, color=SLATE)
    ax_a.text(6.02, 16.5, r"$\kappa_R = 15\%$", ha="right", va="bottom", fontsize=7.6, color=SLATE)

    ax_a.set_title("Apparent clearance across pulses (no proliferation)", loc="left", pad=8, color=NAVY)
    ax_a.set_xlabel("Pulse number")
    ax_a.set_ylabel("Fractional clearance on pulse (%)")
    ax_a.set_xticks(cycles)
    ax_a.set_xlim(0.85, 6.15)
    ax_a.set_ylim(5, 96)
    ax_a.grid(True, axis="y", alpha=0.25)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    # Place legend cleanly in the empty band y=22..44 on right half
    ax_a.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="center right", bbox_to_anchor=(0.99, 0.34), fontsize=7.0)
    ax_a.text(-0.14, 1.07, "a", transform=ax_a.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel b: Exact phase diagram of pulse spacing vs memory time tau_R ---
    tau_grid = np.linspace(2.0, 40.0, 160)
    dt_grid = np.linspace(2.0, 60.0, 160)
    Z = np.zeros((len(dt_grid), len(tau_grid)))
    for i, dt in enumerate(dt_grid):
        for j, tau in enumerate(tau_grid):
            Z[i, j], _ = plastic_fixed_point(dt, tau, kappa_S=0.85, kappa_R=0.15, phi=0.25)

    im = ax_b.imshow(
        Z * 100.0,
        origin="lower",
        aspect="auto",
        extent=[tau_grid[0], tau_grid[-1], dt_grid[0], dt_grid[-1]],
        cmap="YlOrRd",
        vmin=0,
        vmax=85,
    )
    cbar = fig.colorbar(im, ax=ax_b, pad=0.025, fraction=0.048)
    cbar.set_label("Steady-state pre-pulse resistant share (%)", fontsize=7.8)
    cbar.ax.tick_params(labelsize=7.5)

    dt_crit_line = tau_grid * math.log(0.85 / 0.15)
    mask = dt_crit_line <= dt_grid[-1]
    ax_b.plot(tau_grid[mask], dt_crit_line[mask], "--", color=NAVY, lw=2.0, label=r"Ratchet boundary: $\Delta t = \tau_R \ln(q_R/q_S)$")
    ax_b.plot(tau_grid, tau_grid, ":", color="#475569", lw=1.7, label=r"Equal-timescale rule: $\Delta t = \tau_R$")

    for dt_pt, tag in [(7.0, "7 d"), (21.0, "21 d"), (42.0, "42 d")]:
        ax_b.plot(14.0, dt_pt, "o", color="white", markeredgecolor=NAVY, ms=5.5, lw=1.2)
        ax_b.text(15.3, dt_pt, tag, fontsize=7.5, fontweight="bold", color=NAVY if dt_pt > 15 else "white", va="center")

    ax_b.text(29.5, 11.0, "Resistance ratchet\n(memory persists)", fontsize=7.8, fontweight="bold", color="white", ha="center")
    ax_b.text(8.5, 36.5, "Resensitization\nzone", fontsize=7.8, fontweight="bold", color=NAVY, ha="center")

    ax_b.set_title(r"State-memory ratchet threshold ($\phi = 0.25$)", loc="left", pad=8, color=NAVY)
    ax_b.set_xlabel(r"State-memory relaxation time, $\tau_R$ (days)")
    ax_b.set_ylabel(r"Inter-pulse interval, $\Delta t$ (days)")
    ax_b.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="upper left", fontsize=6.9)
    ax_b.text(-0.14, 1.07, "b", transform=ax_b.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel c: 1-year in vivo tissue burden H(t) and essential lineage E(t) ---
    p_const = TissueRegimenParams(tau_plastic=math.inf, cross_resistance=0.0)
    r_rep = simulate_tissue_regimen("repeat_A", p_const)
    r_esc = simulate_tissue_regimen("escalated_A", p_const)
    r_alt = simulate_tissue_regimen("alternating_AB", p_const)
    r_gui = simulate_tissue_regimen("residual_guided", p_const)

    ax_c.plot(r_rep["t"] / 30.0, r_rep["H_total"], color=ORANGE, lw=1.6, label=r"Repeat A ($H$, mean 0.47)")
    ax_c.plot(r_alt["t"] / 30.0, r_alt["H_total"], color=BLUE, lw=1.7, label=r"Alternating A/B ($H$, mean 0.40)")
    ax_c.plot(r_gui["t"] / 30.0, r_gui["H_total"], color=TEAL, lw=1.7, label=r"Residual-guided ($H$, 7 doses)")
    ax_c.plot(r_esc["t"] / 30.0, r_esc["E"], "--", color=CRIMSON, lw=1.7, label=r"Escalated A ($E$, min 0.26)")
    ax_c.plot(r_gui["t"] / 30.0, r_gui["E"], "--", color=NAVY, lw=1.5, label=r"Residual-guided ($E$, min 0.70)")
    ax_c.axhline(0.70, color=CRIMSON, ls=":", lw=1.15, alpha=0.85)
    ax_c.text(
        11.85,
        0.682,
        r"Essential floor ($E_{\min}=0.70$)",
        ha="right",
        va="top",
        fontsize=7.2,
        color=CRIMSON,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.88),
    )

    ax_c.set_title("In vivo trade-off: harmful burden vs. essential lineage", loc="left", pad=8, color=NAVY)
    ax_c.set_xlabel("Time (months; 12 monthly cycles)")
    ax_c.set_ylabel("Normalized cell pool (baseline = 1.0)")
    ax_c.set_xlim(0, 12)
    ax_c.set_ylim(0.10, 1.34)
    ax_c.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
    ax_c.grid(True, alpha=0.22)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="upper center", ncol=2, fontsize=6.65, columnspacing=0.9)
    ax_c.text(-0.14, 1.07, "c", transform=ax_c.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    # --- Panel d: Cross-resistance sweep chi in [0, 1] ---
    chis = np.linspace(0.0, 1.0, 21)
    rep_const = [simulate_tissue_regimen("repeat_A", TissueRegimenParams(tau_plastic=math.inf, cross_resistance=float(c)))["metrics"]["mean_harmful_burden"] for c in chis]
    alt_const = [simulate_tissue_regimen("alternating_AB", TissueRegimenParams(tau_plastic=math.inf, cross_resistance=float(c)))["metrics"]["mean_harmful_burden"] for c in chis]
    gui_const = [simulate_tissue_regimen("residual_guided", TissueRegimenParams(tau_plastic=math.inf, cross_resistance=float(c)))["metrics"]["mean_harmful_burden"] for c in chis]
    rep_plast = [simulate_tissue_regimen("repeat_A", TissueRegimenParams(tau_plastic=14.0, cross_resistance=float(c)))["metrics"]["mean_harmful_burden"] for c in chis]
    alt_plast = [simulate_tissue_regimen("alternating_AB", TissueRegimenParams(tau_plastic=14.0, cross_resistance=float(c)))["metrics"]["mean_harmful_burden"] for c in chis]

    ax_d.plot(chis, rep_const, "-", color=ORANGE, lw=2.0, label=r"Repeat A (constitutive, $\tau=\infty$)")
    ax_d.plot(chis, alt_const, "o-", color=BLUE, lw=2.0, ms=4.0, label=r"Alternating A/B (constitutive, $\tau=\infty$)")
    ax_d.plot(chis, gui_const, "s-", color=TEAL, lw=1.8, ms=3.8, label=r"Residual-guided + $E$-floor (7 doses)")
    ax_d.plot(chis, rep_plast, ":", color=ORANGE, lw=1.8, label=r"Repeat A (fast plastic, $\tau=14$ d)")
    ax_d.plot(chis, alt_plast, "--", color=PURPLE, lw=1.7, label=r"Alternating A/B (fast plastic, $\tau=14$ d)")

    diff = np.array(alt_const) - np.array(rep_const)
    idx = np.where(diff >= 0)[0]
    if len(idx) > 0 and idx[0] > 0:
        i0 = idx[0] - 1
        chi_cross = chis[i0] + (0 - diff[i0]) * (chis[i0 + 1] - chis[i0]) / (diff[i0 + 1] - diff[i0])
        ax_d.axvline(chi_cross, color=SLATE, ls="-.", lw=1.1, alpha=0.8)
        ax_d.text(chi_cross + 0.025, 0.34, f"Crossover\n$\\chi \\approx {chi_cross:.2f}$", fontsize=7.5, color=NAVY, fontweight="bold")

    ax_d.set_title("Cross-resistance & plasticity dictate optimal regimen", loc="left", pad=8, color=NAVY)
    ax_d.set_xlabel(r"Cross-resistance between Agent A and Agent B ($\chi$)")
    ax_d.set_ylabel("1-year mean harmful burden (baseline = 1.0)")
    ax_d.set_xlim(0, 1.0)
    ax_d.set_ylim(0.32, 0.77)
    ax_d.set_yticks([0.35, 0.40, 0.45, 0.50, 0.55, 0.60])
    ax_d.grid(True, alpha=0.22)
    ax_d.spines["top"].set_visible(False)
    ax_d.spines["right"].set_visible(False)
    ax_d.legend(frameon=True, facecolor="white", framealpha=0.95, edgecolor=BORDER, loc="upper center", ncol=2, fontsize=6.6, columnspacing=0.85)
    ax_d.text(-0.14, 1.07, "d", transform=ax_d.transAxes, fontsize=12.5, fontweight="bold", color=NAVY)

    fig.tight_layout(pad=1.6, h_pad=2.2, w_pad=2.6)
    fig.savefig(OUT_DIR / "figure-2-model-dynamics.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-2-model-dynamics.svg")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: Decisive experimental protocol & residual-guided decision tree
# ---------------------------------------------------------------------------


def build_figure_3() -> None:
    fig = plt.figure(figsize=(10.2, 5.9), dpi=300)
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.08], hspace=0.14)

    # --- Panel a: Decisive barcoded repeated-pulse experimental design ---
    ax = fig.add_subplot(gs[0])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.0, 0.96, "a", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax.text(
        0.028,
        0.955,
        "Decisive lineage- and state-resolved repeated-pulse experiment (in vitro & in vivo)",
        fontsize=10.1,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    steps = [
        (0.02, 0.25, 0.17, 0.58, "#EFF6FF", BLUE, "1. Pre-induction\nbarcoding", "Stable DNA barcodes\nacross primary lineages\n& senescence triggers;\nmultimarker baseline"),
        (0.22, 0.25, 0.18, 0.58, "#ECFDF5", TEAL, "2. Randomized\npulse arms", "Vehicle; A→A→A;\nA→B & B→A;\nA+B matched dose;\nresidual-guided;\nsenomorphic control"),
        (0.43, 0.25, 0.18, 0.58, "#FFF7ED", ORANGE, "3. Paired serial\nreadouts", "Live-cell imaging +\nbarcoded scMultiomics\nat baseline, acute kill,\nwashout ($\\Delta t$ varied),\nand post-pulse"),
        (0.64, 0.25, 0.16, 0.58, "#F5F3FF", PURPLE, "4. Ex vivo cross-\nresistance & role", "Challenge survivors\nwith A vs B; quantify\nSASP, GPNMB/ligands,\nand recipient-cell\ndysfunction"),
        (0.83, 0.25, 0.15, 0.58, "#FEF2F2", CRIMSON, "5. In vivo\ntissue controls", "Aged mice (both sexes);\nacute-injury repair\ncohort + essential\nlineage replacement\nreadout"),
    ]
    for idx, (x, y, w, h, fc, ec, title, body) in enumerate(steps):
        _rounded_box(ax, x, y, w, h, fc, ec, lw=1.3, radius=0.018)
        ax.text(x + w / 2, y + h - 0.04, title, ha="center", va="top", fontsize=8.2, fontweight="bold", color=NAVY, linespacing=1.15)
        ax.text(x + w / 2, y + h - 0.22, body, ha="center", va="top", fontsize=7.1, color=SLATE, linespacing=1.28)
        if idx < len(steps) - 1:
            nx = steps[idx + 1][0]
            ax.annotate(
                "",
                xy=(nx - 0.004, y + h / 2),
                xytext=(x + w + 0.004, y + h / 2),
                arrowprops=dict(arrowstyle="-|>,head_width=0.28,head_length=0.42", color=NAVY, lw=1.6),
            )

    _rounded_box(ax, 0.02, 0.04, 0.96, 0.13, "#F8FAFC", BORDER, lw=0.9, radius=0.014)
    ax.text(
        0.50,
        0.105,
        "Falsification gate: Identical repeated pulses retaining constant clearance, barcode distribution, and survivor function (controlling for culture age & PK) falsify selection.",
        ha="center",
        va="center",
        fontsize=7.55,
        color=NAVY,
    )

    # --- Panel b: Residual-guided adaptive senolysis decision framework ---
    ax2 = fig.add_subplot(gs[1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")

    ax2.text(0.0, 0.96, "b", fontsize=12.5, fontweight="bold", color=NAVY, va="top")
    ax2.text(
        0.028,
        0.955,
        "Residual-guided adaptive senolysis (without cancer competitive-suppression assumptions)",
        fontsize=10.1,
        fontweight="bold",
        color=NAVY,
        va="top",
    )

    # Full-width observation bar with generous internal margin
    _rounded_box(ax2, 0.02, 0.67, 0.96, 0.19, "#F8FAFC", NAVY, lw=1.4, radius=0.016)
    ax2.text(
        0.50,
        0.815,
        "Post-pulse residual audit:   1. Clearance magnitude   |   2. Survivor senotype & function   |   3. Washout rebound   |   4. Essential-lineage integrity",
        ha="center",
        va="top",
        fontsize=7.85,
        fontweight="bold",
        color=NAVY,
    )
    ax2.text(
        0.50,
        0.728,
        "Objective: minimize time-integrated harmful senotype burden while respecting replacement limits (NOT competitive containment of dividing cells)",
        ha="center",
        va="top",
        fontsize=7.35,
        style="italic",
        color=SLATE,
    )

    branches = [
        (0.02, BLUE, "#EFF6FF", "High clearance &\nsimilar slow rebound", "Repeat Agent A\nat longer interval"),
        (0.216, TEAL, "#ECFDF5", "Plastic protection\n(decays on washout)", "Extend holiday\n($\\Delta t > \\tau_R \\ln(q_R/q_S)$)"),
        (0.412, PURPLE, "#F5F3FF", "Stable resistant pool\n& low cross-resistance", "Switch class (A → B)\nor add senosensitizer"),
        (0.608, ORANGE, "#FFF7ED", "Quieter but fibrotic\nor rapid new entry", "Target ECM / TGF-$\\beta$\nor upstream insult"),
        (0.804, CRIMSON, "#FEF2F2", "Essential lineage\napproaching floor", "Hold / stop senolysis;\nprioritize replacement"),
    ]
    bw = 0.176
    for x, ec, fc, cond, act in branches:
        cx = x + bw / 2
        ax2.annotate(
            "",
            xy=(cx, 0.55),
            xytext=(cx, 0.668),
            arrowprops=dict(arrowstyle="-|>,head_width=0.24,head_length=0.38", color=SLATE, lw=1.2),
        )
        _rounded_box(ax2, x, 0.34, bw, 0.205, "#FFFFFF", BORDER, lw=1.0, radius=0.015)
        ax2.text(cx, 0.442, cond, ha="center", va="center", fontsize=7.4, color=NAVY, linespacing=1.25)
        ax2.annotate(
            "",
            xy=(cx, 0.255),
            xytext=(cx, 0.338),
            arrowprops=dict(arrowstyle="-|>,head_width=0.22,head_length=0.35", color=ec, lw=1.4),
        )
        _rounded_box(ax2, x, 0.04, bw, 0.21, fc, ec, lw=1.4, radius=0.015)
        ax2.text(cx, 0.145, act, ha="center", va="center", fontsize=7.55, fontweight="bold", color=NAVY, linespacing=1.25)

    fig.subplots_adjust(left=0.015, right=0.985, top=0.97, bottom=0.025)
    fig.savefig(OUT_DIR / "figure-3-experiment-and-decision.png", dpi=300)
    fig.savefig(OUT_DIR / "figure-3-experiment-and-decision.svg")
    plt.close(fig)


def main() -> None:
    configure_style()
    build_figure_1()
    build_figure_2()
    build_figure_3()
    print("Regenerated Figure 1, Figure 2, and Figure 3 (PNG + SVG) in", OUT_DIR)


if __name__ == "__main__":
    main()
