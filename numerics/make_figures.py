"""
Generate ALL 5 publication-grade figures (300 DPI) for the Generalized Aging Spring RG study:
  1. numerics/figures/fig1_timescales_regimes.png
  2. numerics/figures/fig2_solution_anatomy.png
  3. numerics/figures/fig3_bessel_collapse.png
  4. numerics/figures/fig4_global_observables.png
  5. numerics/figures/fig5_extreme_p_and_initial_layer.png

Uses exact numerical data from numerics/data/summary.csv, trajectories.npz, and
benchmark_global.csv alongside the analytic formulas from docs/literature.md,
analysis/oscillatory_rg.md, and analysis/transition_matching.md.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expi, gamma as sp_gamma, gammaincc, j0, jn_zeros, lambertw

from benchmark_theory import (
    C_EFF,
    C_KT,
    EULER_GAMMA,
    J01,
    KAPPA_0,
    S1_1,
    compute_pivot_scale,
    eval_J1_perturbation,
    kt_threshold,
    solve_gompertz_full,
)
from run_experiments import compute_scales, eval_omega_array, solve_aging_spring

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
FIG_DIR = BASE_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def set_pub_style() -> None:
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "STIXGeneral"],
        "mathtext.fontset": "stix",
        "font.size": 10.5,
        "axes.titlesize": 11.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 11,
        "legend.fontsize": 8.4,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "axes.linewidth": 0.9,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "grid.alpha": 0.26,
        "grid.linestyle": "--",
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def load_csv(path: Path, int_cols: tuple[str, ...]) -> list[dict]:
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({k: (int(v) if k in int_cols else float(v)) for k, v in r.items()})
    return rows


def s_wkb_exact(t: np.ndarray, eps: float, p: float) -> np.ndarray:
    t = np.asarray(t, dtype=np.float64)
    a = 1.0 / p
    phi_inf = ((2.0 / eps) ** a) * float(sp_gamma(1.0 + a))
    u = np.minimum(0.5 * eps * (t ** p), 700.0)
    return phi_inf * gammaincc(a, u)


# ===========================================================================
# FIGURE 1: Time-Scale Hierarchy & Global Regime Map
# ===========================================================================
def make_fig1(rows: list[dict]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6))
    fig.subplots_adjust(wspace=0.25)

    # --- Panel (a): Time scales vs p at fixed eps = 1e-4 ---
    eps0 = 1e-4
    p_grid = np.geomspace(0.38, 16.0, 320)
    t_deph = eps0 ** (-1.0 / (p_grid + 1.0))
    t_rg1 = eps0 ** (-2.0 / (2.0 * p_grid + 1.0))
    t_age = eps0 ** (-1.0 / p_grid)

    t_star = np.empty_like(p_grid)
    t_kt = np.empty_like(p_grid)
    t_tr_lo = np.empty_like(p_grid)
    t_tr_hi = np.empty_like(p_grid)
    t_wkb1 = np.full_like(p_grid, np.nan)

    for i, pv in enumerate(p_grid):
        sc = compute_scales(float(pv), eps0)
        t_star[i] = sc["t_star"]
        dt_w = 1.0 / max(sc["alpha_star"], 1e-30)
        t_tr_lo[i] = max(sc["t_star"] - 2.0 * dt_w, 1e-30)
        t_tr_hi[i] = sc["t_star"] + 2.0 * dt_w
        t_kt[i] = kt_threshold(float(pv), eps0)
        if pv < 0.992 and math.isfinite(sc["t_init_star"]):
            t_wkb1[i] = sc["t_init_star"]

    ax1.fill_between(p_grid, 1e-13, 1.0, color="#f4e6d8", alpha=0.55, label=r"Initial layer $t \lesssim O(1)$ ($SU(1,1)$)")
    ax1.fill_between(p_grid, 1.0, t_tr_lo, color="#dbe9f6", alpha=0.55, label=r"Adiabatic oscillatory WKB/RG")
    ax1.fill_between(p_grid, t_tr_lo, t_tr_hi, color="#f2a65a", alpha=0.78, label=r"Bessel transition layer $t_* \pm 2\Delta t_*$")
    ax1.fill_between(p_grid, t_tr_hi, 1e16, color="#e8e8ec", alpha=0.65, label=r"Monotonic drift / freeze-out")

    m_lt1 = np.isfinite(t_wkb1) & (t_wkb1 > 1e-13)
    ax1.fill_between(p_grid[m_lt1], 1e-13, t_wkb1[m_lt1], facecolor="none", edgecolor="#b22222", hatch="///", alpha=0.5, linewidth=0.0)
    ax1.plot(p_grid[m_lt1], t_wkb1[m_lt1], color="#b22222", ls=":", lw=1.9, label=r"WKB artifact $t_{\mathrm{WKB},1}$ ($W_0$, $p<1$)")

    ax1.plot(p_grid, np.ones_like(p_grid), color="#8c564b", ls="-.", lw=1.2)
    ax1.plot(p_grid, t_deph, color="#2ca02c", ls="--", lw=1.5, label=r"Naive dephasing $t_{\mathrm{deph}} = \epsilon^{-1/(p+1)}$")
    ax1.plot(p_grid, t_rg1, color="#17becf", ls="-.", lw=1.5, label=r"1st-order early RG $t_{\mathrm{RG},1} = \epsilon^{-2/(2p+1)}$")
    ax1.plot(p_grid, t_age, color="#1f4e79", ls="-", lw=2.1, label=r"Aging scale $t_{\mathrm{age}} = \epsilon^{-1/p}$")
    ax1.plot(p_grid, t_kt, color="#7f3c8d", ls="--", lw=1.4, label=r"Krisner–Troy $t^*_{\mathrm{KT}}$ ($\mathcal{I}=1$)")
    ax1.plot(p_grid, t_star, color="#d62728", ls="-", lw=2.1, label=r"Freeze-out $t_*$ ($\eta_1 = 1$, Lambert $W$)")

    # Exact Gompertz cliff crossover p_cliff where kappa = 1 (p*log10(p) = 4)
    p_cliff = brentq(lambda x: x * math.log10(x) - 4.0, 2.0, 20.0)
    ax1.axvline(0.5, color="#555555", ls=":", lw=1.1, alpha=0.85)
    ax1.axvline(1.0, color="#111111", ls=":", lw=1.1, alpha=0.85)
    ax1.axvline(p_cliff, color="#d95f02", ls=":", lw=1.2, alpha=0.9)
    ax1.text(0.515, 3e-12, r"$p=\frac{1}{2}$", fontsize=8.6, color="#444444", va="bottom", fontweight="bold")
    ax1.text(1.03, 3e-12, r"$p=1$", fontsize=8.6, color="#111111", va="bottom", fontweight="bold")
    ax1.text(p_cliff * 1.04, 3e-12, r"$\kappa=1$" + "\n" + r"($p_{\mathrm{cliff}}$)", fontsize=8.3, color="#d95f02", va="bottom", fontweight="bold")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(0.38, 16.0)
    ax1.set_ylim(1e-12, 1e15)
    ax1.set_xlabel(r"Aging exponent $p$")
    ax1.set_ylabel(r"Time $t$")
    ax1.set_title(r"(a) Time-Scale Hierarchy vs. $p$ ($\epsilon = 10^{-4}$)")
    ax1.grid(True, which="major")
    ax1.legend(loc="upper right", fontsize=7.5, framealpha=0.94, ncol=1, borderpad=0.35, handlelength=2.0)

    # --- Panel (b): Phase Diagram in (p, log10(1/eps)) ---
    p_ph = np.geomspace(0.2, 65.0, 400)
    p_gt1 = p_ph[p_ph > 1.01]
    log10_inv_eps_cliff = p_gt1 * np.log10(p_gt1)

    eps_one_osc = np.array([2.0 * ((sp_gamma(1.0 + 1.0 / pv) / math.pi) ** pv) for pv in p_ph])
    log10_one_osc = -np.log10(eps_one_osc)

    # Constant |delta*| = 0.02 contour (shows BOTH p<1 and p>1 sides of high-fidelity Bessel funnel!)
    log10_delta02 = np.full_like(p_ph, np.nan)
    for i, pv in enumerate(p_ph):
        if abs(pv - 1.0) < 0.03:
            continue
        def f_d(L: float) -> float:
            sc = compute_scales(float(pv), 10.0 ** (-L))
            return abs(sc["delta_star"]) - 0.02
        try:
            if pv > 1.0:
                L_lo = max(0.05, pv * math.log10(max(pv, 1.01)) + 0.1)
            else:
                eps_crit = (2.0 / pv) * (((1.0 - pv) / math.e) ** (1.0 - pv))
                L_lo = -math.log10(0.95 * eps_crit)
            L_hi = 300.0
            if f_d(L_lo) > 0 and f_d(L_hi) < 0:
                log10_delta02[i] = brentq(f_d, L_lo, L_hi, xtol=1e-4)
        except Exception:
            pass

    ax2.fill_between(p_gt1, 0.1, log10_inv_eps_cliff, color="#fde0c5", alpha=0.65, label=r"Sudden-quench cliff ($\kappa = t_c/p < 1$)")
    ax2.fill_between(p_ph, 0.1, 220.0, where=(p_ph <= 1.0), color="#e2f0d9", alpha=0.45, label=r"Fractional-power $SU(1,1)$ anomaly ($0<p<1$)")
    ax2.fill_between(p_gt1, log10_inv_eps_cliff, 220.0, color="#dbe9f6", alpha=0.55, label=r"Universal Bessel transition ($\kappa > 1$)")

    ax2.plot(p_gt1, log10_inv_eps_cliff, color="#d95f02", lw=2.3, label=r"Gompertz crossover $\kappa = 1$ ($\ln\frac{1}{\epsilon} = p\ln p$)")
    ax2.plot(p_ph[log10_one_osc > 0.1], log10_one_osc[log10_one_osc > 0.1], color="#555555", ls="--", lw=1.4, label=r"Single oscillation $\Phi_\infty = \pi$")

    m_d = np.isfinite(log10_delta02)
    ax2.plot(p_ph[m_d & (p_ph > 1)], log10_delta02[m_d & (p_ph > 1)], color="#1f4e79", ls="-.", lw=1.6, label=r"$|\delta_*| = 0.02$ (high-fidelity Bessel)")
    ax2.plot(p_ph[m_d & (p_ph < 1)], log10_delta02[m_d & (p_ph < 1)], color="#1f4e79", ls="-.", lw=1.6)

    ax2.axvline(1.0, color="#111111", ls=":", lw=1.2)
    ax2.axvline(0.5, color="#2e7d32", ls=":", lw=1.2)
    ax2.text(1.06, 155.0, r"$p=1$ (exact Bessel)", fontsize=8.3, color="#111111", va="top")
    ax2.text(0.47, 155.0, r"$p=\frac{1}{2}$ ($\epsilon^2\ln\frac{1}{\epsilon}$)", fontsize=8.0, color="#2e7d32", va="top", ha="right")

    ps_run = [r["p"] for r in rows if r["eps"] < 0.99]
    L_run = [-math.log10(r["eps"]) for r in rows if r["eps"] < 0.99]
    ax2.scatter(ps_run, L_run, s=16, c="#111111", alpha=0.74, zorder=5, edgecolors="white", linewidths=0.35, label="Numerical survey (89 runs)")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.2, 65.0)
    ax2.set_ylim(0.12, 200.0)
    ax2.set_xlabel(r"Aging exponent $p$")
    ax2.set_ylabel(r"Smallness parameter $\log_{10}(1/\epsilon)$")
    ax2.set_title(r"(b) Global Regime Map in the $(p, \epsilon)$ Plane")
    ax2.grid(True, which="major")
    ax2.legend(loc="lower right", fontsize=7.5, framealpha=0.94, borderpad=0.35)

    out_path = FIG_DIR / "fig1_timescales_regimes.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


# ===========================================================================
# FIGURE 2: Canonical Solution Anatomy & Adiabatic Invariant I(t)
# ===========================================================================
def make_fig2() -> None:
    cases = [
        (0.5, 0.20, r"$p = 0.5,\;\epsilon = 0.20$ (sub-linear; initial-layer jump)"),
        (1.0, 0.03, r"$p = 1.0,\;\epsilon = 0.03$ (classic aging spring; exact Bessel)"),
        (2.0, 3e-4, r"$p = 2.0,\;\epsilon = 3\times 10^{-4}$ (Gaussian aging)"),
        (5.0, 1e-9, r"$p = 5.0,\;\epsilon = 10^{-9}$ (super-exponential cliff)"),
    ]

    fig, axes = plt.subplots(4, 2, figsize=(13.6, 11.5), sharex=False)
    fig.subplots_adjust(hspace=0.35, wspace=0.22)

    for row_i, (p, eps, label_str) in enumerate(cases):
        res = solve_aging_spring(p, eps, save_trajectory=True)
        r = res["row"]
        tr = res["traj"]
        t = tr["t"]
        y = tr["y"]
        yb = tr["yb"]
        t_star = r["t_star"]
        t_age = r["t_c"]
        t_kt = kt_threshold(p, eps)
        log_eps = math.log(eps)

        norm_b = math.hypot(yb[0, 0], yb[1, 0])
        xb_unit = yb[0] / norm_b
        vb_unit = yb[1] / norm_b

        tau = t / t_star
        m_plot = tau <= 1.35
        tau_p = tau[m_plot]
        t_p = t[m_plot]
        xc_p = y[0, m_plot]
        xb_p = xb_unit[m_plot]

        w_p = eval_omega_array(t_p, log_eps, p)
        env = np.where(tau_p <= 1.02, w_p ** (-0.5), np.nan)

        axL = axes[row_i, 0]
        axR = axes[row_i, 1]

        axL.plot(tau_p, xc_p, color="#1f77b4", lw=1.25, label=r"Canonical $x_c(t)$ (drifting)")
        axL.plot(tau_p, xb_p, color="#d62728", lw=1.35, alpha=0.92, label=r"Bounded $\tilde{x}_{\mathrm{bdd}}(t)$")
        axL.plot(tau_p, env, color="#444444", ls="--", lw=1.0, alpha=0.8, label=r"WKB envelope $\pm\omega^{-1/2}$")
        axL.plot(tau_p, -env, color="#444444", ls="--", lw=1.0, alpha=0.8)

        axL.axvline(t_age / t_star, color="#1f4e79", ls=":", lw=1.2, alpha=0.85)
        axL.axvline(t_kt / t_star, color="#7f3c8d", ls="--", lw=1.1, alpha=0.85)
        axL.axvline(1.0, color="#d95f02", ls="-", lw=1.2, alpha=0.85)

        ymax = max(np.max(np.abs(xb_p)) * 1.25, np.nanmax(env[tau_p <= 0.92]) * 1.3)
        axL.set_ylim(-ymax, ymax)
        axL.set_xlim(0.0, 1.35)
        axL.set_ylabel(r"$x(t)$")
        axL.set_title(label_str, loc="left", fontsize=10.3)
        axL.grid(True)

        if row_i == 0:
            axL.legend(loc="upper left", fontsize=8.0, framealpha=0.93, ncol=2)
        if row_i == 1:
            axL.text(t_age / t_star + 0.015, -0.88 * ymax, r"$t_{\mathrm{age}}$", color="#1f4e79", fontsize=8.8, fontweight="bold")
            axL.text(t_kt / t_star - 0.018, -0.88 * ymax, r"$t^*_{\mathrm{KT}}$", color="#7f3c8d", fontsize=8.8, ha="right", fontweight="bold")
            axL.text(1.02, -0.88 * ymax, r"$t_*$", color="#d95f02", fontsize=8.8, fontweight="bold")

        w_all = eval_omega_array(t, log_eps, p)
        m_I = (tau <= 1.08) & (w_all > 1e-6)
        tau_I = tau[m_I]
        w_I = w_all[m_I]
        Ic = 0.5 * (w_I * y[0, m_I] ** 2 + (y[1, m_I] ** 2) / w_I)
        Is = 0.5 * (w_I * y[2, m_I] ** 2 + (y[3, m_I] ** 2) / w_I)
        Ib = 0.5 * (w_I * xb_unit[m_I] ** 2 + (vb_unit[m_I] ** 2) / w_I)

        axR.plot(tau_I, Ic, color="#1f77b4", lw=1.2, label=r"$I_c(t)$")
        axR.plot(tau_I, Is, color="#2ca02c", lw=1.2, alpha=0.85, label=r"$I_s(t)$")
        axR.plot(tau_I, Ib, color="#d62728", lw=1.2, ls="-.", alpha=0.9, label=r"$I_{\mathrm{bdd}}(t)$")
        axR.axhline(0.5, color="#333333", ls=":", lw=1.0)
        axR.axvline(t_age / t_star, color="#1f4e79", ls=":", lw=1.2, alpha=0.85)
        axR.axvline(t_kt / t_star, color="#7f3c8d", ls="--", lw=1.1, alpha=0.85)
        axR.axvline(1.0, color="#d95f02", ls="-", lw=1.2, alpha=0.85)

        axR.set_xlim(0.0, 1.08)
        axR.set_ylabel(r"$I(t) = \frac{1}{2}(\omega x^2 + \frac{x'^2}{\omega})$")
        axR.grid(True)

        if row_i == 0:
            dI_th = eps * math.sqrt(math.pi) / 16.0
            axR.axhline(0.5 - dI_th, color="#1f77b4", ls="--", lw=0.9, alpha=0.75)
            axR.axhline(0.5 + dI_th, color="#2ca02c", ls="--", lw=0.9, alpha=0.75)
            axR.set_ylim(0.18, 0.72)
            axR.set_title(r"Adiabatic invariant $I(t)$ (note $O(\epsilon)$ jump at $t \to 0^+$)", loc="left", fontsize=10.3)
            axR.legend(loc="upper left", fontsize=8.0, framealpha=0.93, ncol=3)
            # Clean non-overlapping inset in lower-left whitespace well below I_c plateau
            ax_in = axR.inset_axes([0.09, 0.06, 0.44, 0.32])
            ax_in.set_facecolor("white")
            m_z = t <= 12.0
            w_z = eval_omega_array(t[m_z], log_eps, p)
            Ic_z = 0.5 * (w_z * y[0, m_z] ** 2 + (y[1, m_z] ** 2) / w_z)
            Is_z = 0.5 * (w_z * y[2, m_z] ** 2 + (y[3, m_z] ** 2) / w_z)
            ax_in.plot(t[m_z], Ic_z, color="#1f77b4", lw=1.2)
            ax_in.plot(t[m_z], Is_z, color="#2ca02c", lw=1.2)
            ax_in.axhline(0.5 - dI_th, color="#1f77b4", ls="--", lw=0.9)
            ax_in.axhline(0.5 + dI_th, color="#2ca02c", ls="--", lw=0.9)
            ax_in.axhline(0.5, color="#333333", ls=":", lw=0.8)
            ax_in.set_xlim(0.0, 10.0)
            ax_in.set_ylim(0.458, 0.542)
            ax_in.set_xlabel(r"$t$", fontsize=7.5, labelpad=0.5)
            ax_in.set_title(r"Initial layer $t=O(1)$", fontsize=7.6, pad=1.5)
            ax_in.tick_params(labelsize=6.8)
        else:
            axR.set_ylim(0.32, 0.72)
            axR.set_title(r"Adiabatic invariant $I(t)$ ($I \approx \frac{1}{2}$ until $t \sim t^*_{\mathrm{KT}}$)", loc="left", fontsize=10.3)

    axes[-1, 0].set_xlabel(r"Normalized time $t / t_*$")
    axes[-1, 1].set_xlabel(r"Normalized time $t / t_*$")

    out_path = FIG_DIR / "fig2_solution_anatomy.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


# ===========================================================================
# FIGURE 3: Universal Bessel Collapse & O(delta) Non-Universal Correction
# ===========================================================================
def make_fig3(rows: list[dict]) -> None:
    npz_path = DATA_DIR / "trajectories.npz"
    if not npz_path.exists():
        raise FileNotFoundError(
            "Missing numerics/data/trajectories.npz. Run 'python numerics/run_experiments.py' first to generate survey trajectories."
        )
    trajs = np.load(npz_path)
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.6))
    fig.subplots_adjust(hspace=0.31, wspace=0.25)
    (axA, axB), (axC, axD) = axes

    # --- Panel (a): Universal collapse of x_bdd(t) onto J_0(s_WKB) across p ---
    s_ref = np.linspace(0.02, 10.0, 500)
    axA.plot(s_ref, j0(s_ref), color="#111111", lw=2.6, zorder=10, label=r"Universal $J_0(s)$ ($p = 1$ exact)")

    collapse_cases = [
        (0.25, 0.3, "#d62728", "-",  r"$p=0.25,\;\epsilon=0.3\;(\delta=-0.043)$"),
        (0.5,  0.01, "#ff7f0e", "--", r"$p=0.50,\;\epsilon=10^{-2}\;(\delta=-0.018)$"),
        (0.75, 0.003, "#2ca02c", "-.", r"$p=0.75,\;\epsilon=3\times10^{-3}\;(\delta=-0.009)$"),
        (2.0,  1e-5, "#1f77b4", "--", r"$p=2.0,\;\epsilon=10^{-5}\;(\delta=+0.027)$"),
        (5.0,  1e-15, "#9467bd", ":", r"$p=5.0,\;\epsilon=10^{-15}\;(\delta=+0.047)$"),
        (10.0, 1e-30, "#8c564b", "-.", r"$p=10,\;\epsilon=10^{-30}\;(\delta=+0.064)$"),
    ]
    for pv, epsv, col, ls, lbl in collapse_cases:
        tag = f"p{pv:g}_e{epsv:.1e}".replace(".", "p").replace("-", "m").replace("+", "p")
        t_tr = trajs[f"{tag}__t_tr"]
        yb_tr = trajs[f"{tag}__yb_tr"][0]
        sw = s_wkb_exact(t_tr, epsv, pv)
        m = (sw >= 0.02) & (sw <= 10.0)
        order = np.argsort(sw[m])
        axA.plot(sw[m][order], yb_tr[m][order], color=col, ls=ls, lw=1.45, alpha=0.88, label=lbl)

    # Mark exact landmarks on s axis
    for sv, col, txt, dx, ytxt, ha_v in [
        (math.exp(-KAPPA_0), "#1f4e79", r"$t^*_{\mathrm{eff}}$", 0.07, 0.56, "left"),
        (1.0, "#d95f02", r"$t_*$", 0.07, 0.32, "left"),
        (2.0, "#7f3c8d", r"$t^*_{\mathrm{KT}}$", -0.07, 0.62, "right"),
        (J01, "#d62728", r"$j_{0,1}$", 0.07, -0.44, "left"),
    ]:
        axA.axvline(sv, color=col, ls=":", lw=1.0, alpha=0.8)
        axA.text(sv + dx, ytxt, txt, fontsize=8.3, color=col, fontweight="bold", ha=ha_v)

    axA.axhline(0.0, color="#666666", lw=0.7)
    axA.set_xlim(0.0, 10.0)
    axA.set_ylim(-0.52, 1.08)
    axA.set_xlabel(r"Remaining WKB phase $s_{\mathrm{WKB}}(t) = \int_t^\infty e^{-\frac{1}{2}\epsilon u^p}\,du$")
    axA.set_ylabel(r"Normalized bounded solution $x_{\mathrm{bdd}}(t)$")
    axA.set_title(r"(a) Universal Transition Collapse onto $J_0(s)$ Across $p \in [0.25, 10]$")
    axA.grid(True)
    axA.legend(loc="upper right", fontsize=7.6, framealpha=0.93)

    # --- Panel (b): Rescaled O(delta) residual (x_bdd - J_0(s))/delta -> exact J^(1)(s) ---
    s_j1 = np.linspace(0.05, 5.2, 180)
    J1_exact = eval_J1_perturbation(s_j1)
    axB.plot(s_j1, J1_exact, color="#111111", lw=2.5, zorder=10, label=r"Exact $J^{(1)}(s) = 2\pi[Y_0 I_{JJ} - J_0 I_{JY}]$")

    res_cases = [
        (0.5,  0.01, "#d62728", "--", r"$p=0.50\;(\delta=-0.018)$"),
        (0.75, 0.003, "#2ca02c", "-.", r"$p=0.75\;(\delta=-0.0086)$"),
        (1.5,  0.001, "#1f77b4", "--", r"$p=1.50\;(\delta=+0.020)$"),
        (2.0,  1e-5, "#ff7f0e", ":",  r"$p=2.00\;(\delta=+0.027)$"),
        (5.0,  1e-15, "#9467bd", "-.", r"$p=5.00\;(\delta=+0.047)$"),
    ]
    for pv, epsv, col, ls, lbl in res_cases:
        tag = f"p{pv:g}_e{epsv:.1e}".replace(".", "p").replace("-", "m").replace("+", "p")
        r = next(x for x in rows if abs(x["p"] - pv) < 1e-12 and abs(x["eps"] - epsv) / epsv < 1e-9)
        s_lin = trajs[f"{tag}__s_lin"]
        yb_tr = trajs[f"{tag}__yb_tr"][0]
        m = (s_lin >= 0.05) & (s_lin <= 5.2)
        order = np.argsort(s_lin[m])
        ss = s_lin[m][order]
        resid = (yb_tr[m][order] - j0(ss)) / r["delta_star"]
        axB.plot(ss, resid, color=col, ls=ls, lw=1.55, alpha=0.9, label=lbl)

    axB.axhline(0.0, color="#666666", lw=0.7)
    axB.axvline(J01, color="#d62728", ls=":", lw=1.0, alpha=0.7)
    axB.text(J01 + 0.08, -2.5, r"$s = j_{0,1}$" + "\n" + r"($J^{(1)} = +0.932$)", fontsize=8.0, color="#d62728")
    axB.set_xlim(0.0, 5.2)
    axB.set_ylim(-3.2, 3.2)
    axB.set_xlabel(r"Local Bessel coordinate $s = e^{-\frac{1}{2}\alpha_*(t - t_*)}$")
    axB.set_ylabel(r"Rescaled departure $[x_{\mathrm{bdd}}(s) - J_0(s)] / \delta$")
    axB.set_title(r"(b) Collapse of $O(1/\ln\frac{1}{\epsilon})$ Non-Universal Correction onto $J^{(1)}(s)$")
    axB.grid(True)
    axB.legend(loc="upper left", fontsize=7.8, framealpha=0.94)

    # --- Panel (c): Transition-curve error convergence vs |delta| ---
    conv_cases = [
        (0.25, 0.5), (0.25, 0.3), (0.5, 0.03), (0.5, 0.01),
        (0.75, 0.03), (0.75, 0.003), (1.5, 0.01), (1.5, 0.001),
        (2.0, 0.01), (2.0, 0.001), (2.0, 1e-5), (3.0, 1e-6),
        (5.0, 1e-15), (10.0, 1e-30),
    ]
    ds_neg, e0_neg, e1_neg = [], [], []
    ds_pos, e0_pos, e1_pos = [], [], []
    for pv, epsv in conv_cases:
        tag = f"p{pv:g}_e{epsv:.1e}".replace(".", "p").replace("-", "m").replace("+", "p")
        if f"{tag}__s_lin" not in trajs:
            continue
        r = next(x for x in rows if abs(x["p"] - pv) < 1e-12 and abs(x["eps"] - epsv) / epsv < 1e-9)
        s_lin = trajs[f"{tag}__s_lin"]
        yb = trajs[f"{tag}__yb_tr"][0]
        m = (s_lin >= 0.05) & (s_lin <= 3.5)
        ss, yy = s_lin[m], yb[m]
        d = r["delta_star"]
        j1_c = eval_J1_perturbation(ss)
        err0 = float(np.max(np.abs(yy - j0(ss))))
        err1 = float(np.max(np.abs(yy - (j0(ss) + d * j1_c))))
        if d < 0:
            ds_neg.append(abs(d)); e0_neg.append(err0); e1_neg.append(err1)
        else:
            ds_pos.append(abs(d)); e0_pos.append(err0); e1_pos.append(err1)

    axC.loglog(ds_neg, e0_neg, "o", color="#d62728", ms=6.2, label=r"LO $J_0(s)$ ($p<1$)")
    axC.loglog(ds_pos, e0_pos, "o", color="#1f77b4", ms=6.2, label=r"LO $J_0(s)$ ($p>1$)")
    axC.loglog(ds_neg, e1_neg, "s", color="#d62728", ms=6.0, markerfacecolor="white", markeredgewidth=1.6, label=r"NLO $J_0+\delta J^{(1)}$ ($p<1$)")
    axC.loglog(ds_pos, e1_pos, "s", color="#1f77b4", ms=6.0, markerfacecolor="white", markeredgewidth=1.6, label=r"NLO $J_0+\delta J^{(1)}$ ($p>1$)")

    # Reference slopes
    dg = np.geomspace(6e-3, 1.0e-1, 40)
    axC.loglog(dg, 1.25 * dg, "k--", lw=1.3, alpha=0.8, label=r"Reference $O(|\delta|)$")
    axC.loglog(dg, 7.0 * (dg ** 2), "k:", lw=1.4, alpha=0.85, label=r"Reference $O(\delta^2)$")

    axC.set_xlim(6e-3, 1.0e-1)
    axC.set_ylim(2e-4, 2e-1)
    axC.set_xlabel(r"Non-universality parameter $|\delta| = |p-1|/(2\alpha_* t_*)$")
    axC.set_ylabel(r"Max inner-core error on $s \in [0.05, 3.5]$")
    axC.set_title(r"(c) Transition-Layer Error Scaling ($O(\delta) \to O(\delta^2)$)")
    axC.grid(True, which="major")
    axC.legend(loc="lower right", fontsize=7.6, framealpha=0.94, ncol=2)

    # --- Panel (d): Last bounded zero shift & Sturm-KT gap vs delta ---
    d_pts, s_shift_pts, gap_shift_pts = [], [], []
    gap_p1 = 2.0 * math.log(J01 / 2.0)  # 0.368660
    gap_slope = 2.0 * (S1_1 / J01 - C_KT)  # -0.882910
    for r in rows:
        if r["p"] in (0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0) and abs(r["delta_star"]) < 0.08 and r["N_bdd"] >= 5:
            d = r["delta_star"]
            a = r["alpha_star"]
            tb = r["t_last_bdd"]
            s_num = math.exp(-0.5 * a * (tb - r["t_star"]))
            t_kt = kt_threshold(r["p"], r["eps"])
            d_pts.append(d)
            s_shift_pts.append(s_num - J01)
            gap_shift_pts.append(a * (t_kt - tb) - gap_p1)

    d_line = np.linspace(-0.072, 0.072, 100)
    axD.plot(d_line, S1_1 * d_line, color="#1f77b4", lw=2.0, label=rf"Last zero shift $s_1^{{(1)}}\delta = +{S1_1:.4f}\,\delta$")
    axD.plot(d_pts, s_shift_pts, "o", color="#1f77b4", ms=5.2, alpha=0.88, markeredgecolor="white", markeredgewidth=0.4, label=r"ODE $s(t_{\max}^{(0)}) - j_{0,1}$")

    axD.plot(d_line, gap_slope * d_line, color="#d95f02", lw=2.0, ls="--", label=rf"KT–Sturm gap shift ${gap_slope:.4f}\,\delta$")
    axD.plot(d_pts, gap_shift_pts, "s", color="#d95f02", ms=5.0, alpha=0.88, markeredgecolor="white", markeredgewidth=0.4, label=r"ODE $\alpha_*(t^*_{\mathrm{KT}} - t_{\max}^{(0)}) - 2\ln\frac{j_{0,1}}{2}$")

    axD.axhline(0.0, color="#666666", lw=0.7)
    axD.axvline(0.0, color="#666666", lw=0.7)
    axD.set_xlim(-0.072, 0.072)
    axD.set_ylim(-0.14, 0.14)
    axD.set_xlabel(r"Non-universality parameter $\delta$")
    axD.set_ylabel(r"Shift from exact $p=1$ Bessel benchmark")
    axD.set_title(r"(d) Last Bounded Zero & Krisner–Troy Gap vs. $\delta$")
    axD.grid(True)
    axD.legend(loc="upper left", fontsize=7.8, framealpha=0.94)

    out_path = FIG_DIR / "fig3_bessel_collapse.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


# ===========================================================================
# FIGURE 4: Global Observables & Error Convergence Rates
# ===========================================================================
def make_fig4(bench_rows: list[dict]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.6))
    fig.subplots_adjust(hspace=0.31, wspace=0.25)
    (axA, axB), (axC, axD) = axes

    # --- Panel (a): Drift velocity norm ratio nu_norm / sqrt(alpha*/pi) vs delta ---
    # Exact RG-optimal theoretical curve as a function of delta:
    # We evaluate sqrt(alpha(t*_eff)/alpha(t*)) for p=2 across delta > 0 and p=0.5 across delta < 0!
    d_curve_pos, rg_curve_pos = [], []
    for loge in np.linspace(-12, -0.7, 80):
        ev = 10.0 ** loge
        sc = compute_scales(2.0, ev)
        if sc["delta_star"] <= 0.22:
            _, a_eff, _ = compute_pivot_scale(2.0, ev, C_EFF)
            d_curve_pos.append(sc["delta_star"])
            rg_curve_pos.append(math.sqrt(a_eff / sc["alpha_star"]))
    d_curve_neg, rg_curve_neg = [], []
    for loge in np.linspace(-6, -0.2, 60):
        ev = 10.0 ** loge
        sc = compute_scales(0.5, ev)
        if sc["delta_star"] >= -0.075:
            _, a_eff, _ = compute_pivot_scale(0.5, ev, C_EFF)
            d_curve_neg.append(sc["delta_star"])
            rg_curve_neg.append(math.sqrt(a_eff / sc["alpha_star"]))

    d_rg = np.concatenate((d_curve_neg[::-1], [0.0], d_curve_pos))
    r_rg = np.concatenate((rg_curve_neg[::-1], [1.0], rg_curve_pos))

    d_lin = np.linspace(-0.075, 0.20, 100)
    axA.axhline(1.0, color="#888888", ls=":", lw=1.2, label=r"Leading Bessel $\sqrt{\alpha_*/\pi}$")
    axA.plot(d_lin, 1.0 + 2.0 * KAPPA_0 * d_lin, color="#2ca02c", ls="--", lw=1.7, label=rf"Linear $O(\delta)$: $1 + 2\kappa_0\delta$ ($2\kappa_0={2*KAPPA_0:.3f}$)")
    axA.plot(d_rg, r_rg, color="#111111", lw=2.3, zorder=5, label=r"RG-optimal pivot $\sqrt{\alpha(t^*_{\mathrm{eff}})/\alpha(t_*)}$")

    # Plot adiabatic points (p >= 0.5)
    adiab_pts = [x for x in bench_rows if x["is_adiab"] and x["p"] >= 0.5 and -0.07 <= x["delta"] <= 0.20]
    p_colors = {0.5: "#d62728", 0.75: "#ff7f0e", 1.0: "#111111", 1.5: "#2ca02c", 2.0: "#1f77b4", 3.0: "#9467bd", 5.0: "#8c564b", 10.0: "#e377c2"}
    for pv in [0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
        sub = [x for x in adiab_pts if abs(x["p"] - pv) < 1e-12]
        if not sub:
            continue
        axA.plot([x["delta"] for x in sub], [x["nu_norm"] / x["A_lo"] for x in sub],
                 "o", color=p_colors[pv], ms=5.2, alpha=0.88, markeredgecolor="white", markeredgewidth=0.35, label=rf"$p={pv:g}$")

    # Highlight p=0.25 before (open triangles) & after removing SU(1,1) initial-layer factor (filled triangles)!
    p25 = [x for x in bench_rows if abs(x["p"] - 0.25) < 1e-12]
    axA.plot([x["delta"] for x in p25], [x["nu_norm"] / x["A_lo"] for x in p25],
             "v", color="#b22222", ms=5.5, markerfacecolor="white", markeredgewidth=1.2, label=r"$p=0.25$ raw ($SU(1,1)$ spread)")
    axA.plot([x["delta"] for x in p25], [(x["nu_norm"] / (x["A_full"] / x["A_rg"])) / x["A_lo"] for x in p25],
             "^", color="#b22222", ms=5.5, label=r"$p=0.25$ de-modulated")

    axA.set_xlim(-0.072, 0.19)
    axA.set_ylim(0.84, 1.24)
    axA.set_xlabel(r"Non-universality parameter $\delta$")
    axA.set_ylabel(r"Normalized drift norm $\nu_{\mathrm{norm}} / \sqrt{\alpha_*/\pi}$")
    axA.set_title(r"(a) Universal Drift Norm Collapse & RG-Optimal Pivot $t^*_{\mathrm{eff}}$")
    axA.grid(True)
    axA.legend(loc="lower right", fontsize=6.9, framealpha=0.94, ncol=2)

    # --- Panel (b): Relative error convergence of nu_norm vs |delta| ---
    conv_sub = [x for x in bench_rows if x["is_adiab"] and x["p"] in (0.5, 0.75, 1.5, 2.0, 3.0, 5.0) and 0 < abs(x["delta"]) < 0.12]
    ds_c = np.array([abs(x["delta"]) for x in conv_sub])
    eA0 = np.array([x["err_A_lo"] for x in conv_sub])
    eA1 = np.array([x["err_A_lin"] for x in conv_sub])
    eAf = np.array([x["err_A_full"] for x in conv_sub])

    axB.loglog(ds_c, eA0, "o", color="#888888", ms=5.2, alpha=0.85, label=r"Leading Bessel $\sqrt{\alpha_*/\pi}$")
    axB.loglog(ds_c, eA1, "^", color="#2ca02c", ms=5.5, alpha=0.85, label=r"Linear $O(\delta)$: $\sqrt{\alpha_*/\pi}(1+2\kappa_0\delta)$")
    axB.loglog(ds_c, eAf, "s", color="#d62728", ms=5.6, alpha=0.92, label=r"RG-optimal $t^*_{\mathrm{eff}}$ + $SU(1,1)$ init. layer")

    dg = np.geomspace(6e-3, 1.2e-1, 50)
    axB.loglog(dg, 1.65 * dg, "k--", lw=1.2, alpha=0.75, label=r"$O(|\delta|)$ slope 1")
    axB.loglog(dg, 8.0 * (dg ** 2), "k:", lw=1.3, alpha=0.75, label=r"$O(\delta^2)$ slope 2")
    axB.loglog(dg, 0.8 * (dg ** 2), color="#d62728", ls="-.", lw=1.1, alpha=0.7, label=r"$0.8\,\delta^2$ (RG-optimal gain)")

    axB.set_xlim(5.5e-3, 1.3e-1)
    axB.set_ylim(8e-6, 4e-1)
    axB.set_xlabel(r"Non-universality parameter $|\delta|$")
    axB.set_ylabel(r"Relative error $|\nu_{\mathrm{pred}} - \nu_{\mathrm{norm}}| / \nu_{\mathrm{norm}}$")
    axB.set_title(r"(b) Drift Velocity Norm $\nu_{\mathrm{norm}}$ Error Convergence")
    axB.grid(True, which="major")
    axB.legend(loc="lower right", fontsize=7.6, framealpha=0.94)

    # --- Panel (c): Bounded angle theta_bdd error convergence vs |delta| ---
    et0 = np.array([x["err_th_lo"] for x in conv_sub])
    et1 = np.array([x["err_th_lin"] for x in conv_sub])
    etf = np.array([x["err_th_full"] for x in conv_sub])

    axC.loglog(ds_c, et0, "o", color="#888888", ms=5.2, alpha=0.85, label=r"Leading $\Phi_\infty - \frac{\pi}{4}$")
    axC.loglog(ds_c, et1, "^", color="#2ca02c", ms=5.5, alpha=0.85, label=r"Linear $O(\delta)$: $\Phi_\infty - \frac{\pi}{4} + \pi\delta$")
    axC.loglog(ds_c, etf, "s", color="#1f77b4", ms=5.6, alpha=0.92, label=r"RG-optimal $+\pi\delta_{\mathrm{eff}}$ + $SU(1,1)$ init.")

    axC.loglog(dg, 2.8 * dg, "k--", lw=1.2, alpha=0.75, label=r"$O(|\delta|)$ slope 1")
    axC.loglog(dg, 14.0 * (dg ** 2), "k:", lw=1.3, alpha=0.75, label=r"$O(\delta^2)$ slope 2")

    axC.set_xlim(5.5e-3, 1.3e-1)
    axC.set_ylim(1e-4, 5e-1)
    axC.set_xlabel(r"Non-universality parameter $|\delta|$")
    axC.set_ylabel(r"Angle error $|\theta_{\mathrm{pred}} - \theta_{\mathrm{bdd}}|$ (rad, mod $\pi$)")
    axC.set_title(r"(c) Bounded-Solution Initial Angle $\theta_{\mathrm{bdd}}$ Convergence")
    axC.grid(True, which="major")
    axC.legend(loc="lower right", fontsize=7.6, framealpha=0.94)

    # --- Panel (d): Total Zero Count N_c & N_s across 5 decades ---
    adiab = [x for x in bench_rows if x["is_adiab"]]
    quench = [x for x in bench_rows if x["kappa"] <= 0.3]

    nc_a = np.array([x["N_c"] for x in adiab])
    nc_ap = np.array([x["Nc_pred_full"] for x in adiab])
    ns_a = np.array([x["N_s"] for x in adiab])
    ns_ap = np.array([x["Ns_pred_full"] for x in adiab])

    nc_q = np.array([x["N_c"] for x in quench])
    nc_qp = np.array([x["Nc_pred_quench"] for x in quench])

    n_line = np.geomspace(0.8, 5e4, 100)
    axD.loglog(n_line, n_line, "k-", lw=1.4, alpha=0.75, label=r"Exact identity $N_{\mathrm{num}} = N_{\mathrm{pred}}$")
    axD.loglog(nc_ap, nc_a, "o", color="#1f77b4", ms=5.8, alpha=0.88, label=rf"Adiabatic $N_c$ ({np.sum(nc_a==nc_ap)}/{len(nc_a)} exact)")
    axD.loglog(np.maximum(ns_ap, 0.8), np.maximum(ns_a, 0.8), "^", color="#2ca02c", ms=5.0, alpha=0.85, label=rf"Adiabatic $N_s = N_{{\mathrm{{bdd}}}}$ ({np.sum(ns_a==ns_ap)}/{len(ns_a)} exact)")
    axD.loglog(nc_qp, nc_q, "s", color="#d95f02", ms=6.2, alpha=0.9, label=rf"Sudden quench $N_c$ ({np.sum(nc_q==nc_qp)}/{len(nc_q)} exact)")

    axD.set_xlim(0.7, 5e4)
    axD.set_ylim(0.7, 5e4)
    axD.set_xlabel(r"Analytic zero count prediction $N_{\mathrm{pred}}$ (Eqs. 74 & 89)")
    axD.set_ylabel(r"Numerical ground truth $N_{\mathrm{num}}$")
    axD.set_title(r"(d) Exact Global Zero Count Verification Across 5 Decades")
    axD.grid(True, which="major")
    axD.legend(loc="upper left", fontsize=7.8, framealpha=0.94)

    # Residual inset showing N_num - N_pred == 0 identically!
    axD_in = axD.inset_axes([0.50, 0.12, 0.45, 0.34])
    axD_in.set_facecolor("white")
    idx_all = np.arange(len(adiab))
    axD_in.axhline(0, color="#111111", lw=1.0)
    axD_in.plot(idx_all, nc_a - nc_ap, "o", color="#1f77b4", ms=3.2, label=r"$N_c$")
    axD_in.plot(idx_all, ns_a - ns_ap, "x", color="#2ca02c", ms=3.5, label=r"$N_s$")
    axD_in.set_ylim(-1.2, 1.2)
    axD_in.set_yticks([-1, 0, 1])
    axD_in.set_xlabel("Adiabatic run index (57 runs)", fontsize=7.3, labelpad=1)
    axD_in.set_ylabel(r"$N_{\mathrm{num}} - N_{\mathrm{pred}}$", fontsize=7.3, labelpad=1)
    axD_in.set_title("Integer residual (100% exact)", fontsize=7.5, pad=2)
    axD_in.tick_params(labelsize=6.8)
    axD_in.grid(True, alpha=0.25)

    out_path = FIG_DIR / "fig4_global_observables.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


# ===========================================================================
# FIGURE 5: Extreme-p Phenomena (0 < p < 1 Initial Layer + Large-p Gompertz Cliff)
# ===========================================================================
def make_fig5(rows: list[dict]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.7))
    fig.subplots_adjust(hspace=0.32, wspace=0.25)
    (axA, axB), (axC, axD) = axes

    # --- Panel (a): Rescaled initial-layer jump (I(t) - 1/2)/eps over t in [0, 14] ---
    init_cases = [
        (0.25, 0.05, "#d62728", r"$p = 0.25$"),
        (0.50, 0.01, "#1f77b4", r"$p = 0.50$"),
        (0.75, 0.005, "#2ca02c", r"$p = 0.75$"),
        (1.00, 0.005, "#555555", r"$p = 1.00$"),
    ]
    t_dense = np.linspace(0.0, 14.0, 1200)
    for pv, epsv, col, lbl in init_cases:
        m = 4 if pv in (0.25, 0.75) else (2 if pv == 0.5 else 1)
        mp = m * pv
        def rhs_u(u, y):
            jac = m * (u ** (m - 1))
            k = 1.0 if u <= 0 else math.exp(-epsv * (u ** mp))
            return (jac * y[1], -jac * k * y[0], jac * y[3], -jac * k * y[2])
        def rhs_t(t, y):
            k = 1.0 if t <= 0 else math.exp(-epsv * (t ** pv))
            return (y[1], -k * y[0], y[3], -k * y[2])
        if m > 1:
            s1 = solve_ivp(rhs_u, (0.0, 1.0), [1.0, 0.0, 0.0, 1.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
            s2 = solve_ivp(rhs_t, (1.0, 14.0), s1.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
            y_d = np.empty((4, t_dense.size))
            m1 = t_dense <= 1.0
            y_d[:, m1] = s1.sol(t_dense[m1] ** (1.0 / m))
            y_d[:, ~m1] = s2.sol(t_dense[~m1])
        else:
            s2 = solve_ivp(rhs_t, (0.0, 14.0), [1.0, 0.0, 0.0, 1.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
            y_d = s2.sol(t_dense)

        w_d = np.exp(-0.5 * epsv * (t_dense ** pv))
        Ic = 0.5 * (w_d * y_d[0] ** 2 + (y_d[1] ** 2) / w_d)
        Is = 0.5 * (w_d * y_d[2] ** 2 + (y_d[3] ** 2) / w_d)
        alpha_p = float(sp_gamma(pv + 1.0)) * math.cos(0.5 * math.pi * pv) / (2.0 ** (pv + 2.0))

        axA.plot(t_dense, (Ic - 0.5) / epsv, color=col, lw=1.65, label=lbl)
        axA.plot(t_dense, (Is - 0.5) / epsv, color=col, lw=1.35, ls="--", alpha=0.82)
        if pv < 1.0:
            axA.axhline(-alpha_p, color=col, ls=":", lw=1.0, alpha=0.75)
            axA.axhline(+alpha_p, color=col, ls=":", lw=1.0, alpha=0.75)

    axA.axhline(0.0, color="#222222", lw=0.8)
    axA.text(13.6, 0.215, r"dashed: $x_s \to +\alpha_p$", fontsize=8.1, ha="right", color="#333333")
    axA.text(13.6, -0.228, r"solid: $x_c \to -\alpha_p$", fontsize=8.1, ha="right", color="#333333")
    axA.set_xlim(0.0, 14.0)
    axA.set_ylim(-0.25, 0.27)
    axA.set_xlabel(r"Early time $t$ (initial layer $t = O(1)$)")
    axA.set_ylabel(r"Rescaled jump $(I(t) - \frac{1}{2}) / \epsilon$")
    axA.set_title(r"(a) $0 < p < 1$ Initial-Layer $SU(1,1)$ Adiabatic Jump")
    axA.grid(True)
    axA.legend(loc="upper center", fontsize=8.0, framealpha=0.94, ncol=4, columnspacing=1.0, handlelength=1.8)

    # --- Panel (b): Scaling of |dI_c| vs eps + Clean Inset of p=1/2 log resonance ---
    for pv, col, mk in [(0.25, "#d62728", "o"), (0.5, "#1f77b4", "s"), (0.75, "#2ca02c", "^")]:
        sub = [r for r in rows if abs(r["p"] - pv) < 1e-12 and math.isfinite(r["I_c_jump"])]
        es = np.array([r["eps"] for r in sub])
        dIc = np.array([abs(r["I_c_jump"]) for r in sub])
        alpha_p = float(sp_gamma(pv + 1.0)) * math.cos(0.5 * math.pi * pv) / (2.0 ** (pv + 2.0))
        e_line = np.geomspace(es.min() * 0.7, es.max() * 1.3, 50)
        axB.loglog(e_line, alpha_p * e_line, color=col, lw=1.4, ls="--", alpha=0.8)
        axB.loglog(es, dIc, mk, color=col, ms=6.0, label=rf"$p={pv:g}$ ($\alpha_p={alpha_p:.4f}$)")

    axB.set_xlim(3e-4, 1.8)
    axB.set_ylim(1.2e-5, 0.5)
    axB.set_xlabel(r"Small parameter $\epsilon$")
    axB.set_ylabel(r"Adiabatic jump $|\Delta I_c| = |I_{c,\mathrm{plateau}} - \frac{1}{2}|$")
    axB.set_title(r"(b) $O(\epsilon)$ Jump Scaling & $p=\frac{1}{2}$ Log Resonance")
    axB.grid(True, which="major")
    axB.legend(loc="upper left", fontsize=8.1, framealpha=0.94)

    # Clean non-overlapping inset shifted cleanly into open lower-right whitespace
    axB_in = axB.inset_axes([0.52, 0.12, 0.44, 0.34])
    axB_in.set_facecolor("white")
    eps_res = np.array([0.04, 0.02, 0.01, 0.005, 0.0025])
    T_eval = 0.25
    u_eval = 0.5 * math.sqrt(T_eval)
    y_res = []
    for ev in eps_res:
        t_eval = T_eval / (ev * ev)
        def rhs_half_u(u, y):
            k = math.exp(-ev * u)
            return (2.0 * u * y[1], -2.0 * u * k * y[0], 2.0 * u * y[3], -2.0 * u * k * y[2])
        sol = solve_ivp(rhs_half_u, (0.0, math.sqrt(t_eval)), [1.0, 0.0, 0.0, 1.0], method="DOP853", rtol=1e-13, atol=1e-15)
        yf = sol.y[:, -1]
        w_f = math.exp(-u_eval)
        # Include exact 1st-order WKB amplitude-derivative term w'/(2w) = -eps/(8*sqrt(t))
        # and NLO frequency factor lam = sqrt(1 + Q) to eliminate O(eta_1) phase extraction bias
        wp_2w = -0.125 * ev / math.sqrt(t_eval)
        Q_f = math.exp(2.0 * u_eval) * (-ev / (16.0 * (t_eval ** 1.5)) + (ev * ev) / (64.0 * t_eval))
        lam_f = math.sqrt(1.0 + Q_f)
        Phi_f = (8.0 / (ev ** 2)) * (1.0 - (1.0 + u_eval) * math.exp(-u_eval))
        uc_phi = (yf[1] + wp_2w * yf[0]) / (math.sqrt(w_f) * lam_f)
        us_phi = (yf[3] + wp_2w * yf[2]) / (math.sqrt(w_f) * lam_f)
        zc = (math.sqrt(w_f) * yf[0] - 1j * uc_phi) * np.exp(-1j * Phi_f)
        zs = (math.sqrt(w_f) * yf[2] - 1j * us_phi) * np.exp(-1j * (Phi_f - 0.5 * math.pi))
        dphi_avg = 0.5 * (float(np.angle(zc)) + float(np.angle(zs)))
        phi2_nolog = (ev / (16.0 * math.sqrt(t_eval))) * math.exp(u_eval) - (ev ** 2 / 64.0) * (float(expi(u_eval)) + math.log(2.0) - EULER_GAMMA)
        y_res.append((dphi_avg - phi2_nolog) / (ev ** 2))

    ln_inv_e = np.log(1.0 / eps_res)
    y_res = np.array(y_res)
    slope_fit, _ = np.polyfit(ln_inv_e, y_res, 1)
    print(f"  [fig5 inset p=1/2] y_res = {np.round(y_res, 6).tolist()}, slope = {slope_fit:.6f} (exact -1/64 = {-1/64:.6f})")
    axB_in.plot(ln_inv_e, y_res, "o", color="#7f3c8d", ms=4.5)
    x_ln = np.linspace(ln_inv_e.min() - 0.2, ln_inv_e.max() + 0.2, 50)
    axB_in.plot(x_ln, -(1.0 / 64.0) * x_ln + np.mean(y_res + (1.0 / 64.0) * ln_inv_e), "--", color="#7f3c8d", lw=1.2)
    axB_in.set_xlabel(r"$\ln(1/\epsilon)$", fontsize=7.4, labelpad=0.5)
    axB_in.set_ylabel(r"$\Delta\bar{\phi}/\epsilon^2$", fontsize=7.4, labelpad=1)
    axB_in.set_title(rf"$p=\frac{{1}}{{2}}$ slope ${slope_fit:.5f}$ (exact $-\frac{{1}}{{64}}$)", fontsize=7.3, pad=2)
    axB_in.tick_params(labelsize=6.8)
    axB_in.grid(True, alpha=0.25)

    # --- Panel (c): Large-p (p=50, eps=1e-50, t_c=10) full trajectory on [0, 15] ---
    tc_q = 10.0
    p_q = 50.0
    log_eps_q = -p_q * math.log(tc_q)

    def rhs_q(t, y):
        if t <= 0.0:
            k = 1.0
        else:
            u = log_eps_q + p_q * math.log(t)
            k = 0.0 if u > 6.6 else math.exp(-math.exp(u))
        return (y[1], -k * y[0])

    s_q1 = solve_ivp(rhs_q, (0.0, 9.0), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    s_q2 = solve_ivp(rhs_q, (9.0, 11.2), s_q1.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-15, max_step=0.04, dense_output=True)
    s_q3 = solve_ivp(rhs_q, (11.2, 15.0), s_q2.y[:, -1], method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)

    tq_m = np.linspace(0.0, 15.0, 1000)
    yq_m = np.empty_like(tq_m)
    m1 = tq_m <= 9.0
    m2 = (tq_m > 9.0) & (tq_m <= 11.2)
    m3 = tq_m > 11.2
    yq_m[m1] = s_q1.sol(tq_m[m1])[0]
    yq_m[m2] = s_q2.sol(tq_m[m2])[0]
    yq_m[m3] = s_q3.sol(tq_m[m3])[0]

    kq_m = np.array([math.exp(-((tv / tc_q) ** p_q)) if tv / tc_q < 1.25 else 0.0 for tv in tq_m])
    # Exact instantaneous step quench at t_c = 10 AND gamma_E-shifted effective quench at t_eff = t_c * Gamma(1+1/p)
    t_eff_q = tc_q * float(sp_gamma(1.0 + 1.0 / p_q))
    xq_step = np.where(tq_m <= tc_q, np.cos(tq_m), math.cos(tc_q) - math.sin(tc_q) * (tq_m - tc_q))
    A_q_pred = 1.0 - (math.pi ** 2 / 12.0) * ((tc_q / p_q) ** 2)
    xq_eff = np.where(tq_m <= t_eff_q, np.cos(tq_m), math.cos(t_eff_q) - A_q_pred * math.sin(t_eff_q) * (tq_m - t_eff_q))

    axC.plot(tq_m, yq_m, color="#1f77b4", lw=2.2, label=r"Exact ODE $x_c(t)$ ($p=50, \epsilon=10^{-50}$)")
    axC.plot(tq_m, xq_eff, color="#2ca02c", ls="--", lw=1.7, label=r"Gompertz quench ($t_{\mathrm{eff}} = t_c\Gamma(1+\frac{1}{p})$)")
    axC.plot(tq_m, xq_step, color="#d62728", ls=":", lw=1.5, label=r"Naive step quench at $t_c = 10$")
    axC.axvline(tc_q, color="#333333", ls=":", lw=1.1)

    axC_k = axC.twinx()
    axC_k.fill_between(tq_m, 0.0, kq_m, color="#f2a65a", alpha=0.20)
    axC_k.plot(tq_m, kq_m, color="#d95f02", ls="-.", lw=1.3, label=r"Stiffness $k(t) = e^{-(t/t_c)^{50}}$")
    axC_k.set_ylim(-0.05, 1.15)
    axC_k.set_ylabel(r"Stiffness $k(t)$", color="#d95f02")
    axC_k.tick_params(axis="y", colors="#d95f02")

    axC.set_xlim(0.0, 15.0)
    axC.set_ylim(-1.6, 3.0)
    axC.set_xlabel(r"Time $t$ ($t_c = \epsilon^{-1/50} = 10$, $\kappa = t_c/p = 0.20$)")
    axC.set_ylabel(r"Canonical solution $x_c(t)$")
    axC.set_title(r"(c) Sharp-Quench Cliff Limit ($p = 50, \kappa = 0.20$)")
    axC.grid(True)
    h1, l1 = axC.get_legend_handles_labels()
    h2, l2 = axC_k.get_legend_handles_labels()
    axC.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.6, framealpha=0.94)

    # --- Panel (d): Universal Gompertz Cliff Collapse Curve nu_norm(kappa) ---
    kappa_grid = np.geomspace(0.018, 120.0, 55)
    nu_gomp = np.array([solve_gompertz_full(float(kv))[0] for kv in kappa_grid])

    axD.plot(kappa_grid, nu_gomp, color="#111111", lw=2.3, zorder=3, label=r"Universal Gompertz ODE $x'' + \kappa^2 e^{-e^\xi} x = 0$")

    styles = [
        (5.0, "#7f3c8d", "D", 4.8),
        (10.0, "#2ca02c", "^", 5.5),
        (20.0, "#ff7f0e", "s", 5.5),
        (50.0, "#d62728", "o", 5.8),
    ]
    for pv, col, mk, ms in styles:
        sub = [r for r in rows if abs(r["p"] - pv) < 1e-12]
        ks = np.array([r["t_c"] / pv for r in sub])
        nus = np.array([r["nu_norm"] for r in sub])
        axD.plot(ks, nus, mk, color=col, ms=ms, alpha=0.88, markeredgecolor="white", markeredgewidth=0.4, zorder=4, label=rf"$p = {pv:g}$ (ODE survey)")

    k_lo = np.geomspace(0.018, 0.45, 40)
    axD.plot(k_lo, 1.0 - (math.pi ** 2 / 12.0) * (k_lo ** 2), color="#d62728", ls=":", lw=1.8, label=r"Sudden quench $1 - \frac{\pi^2}{12}\kappa^2$")

    k_hi = np.geomspace(2.0, 120.0, 60)
    # Exact RG-optimal Bessel limit for Gompertz ODE (transition_matching.md Eq. 85):
    # u_eff = 2 * W_0(exp(kappa_0) * kappa), A_G = sqrt(u_eff / (pi * kappa))
    u_eff_k = 2.0 * np.real(lambertw(math.exp(KAPPA_0) * k_hi))
    nu_rg_gomp = np.sqrt(u_eff_k / (math.pi * k_hi))
    axD.plot(k_hi, nu_rg_gomp, color="#1f77b4", ls="--", lw=1.8, label=r"RG-optimal Bessel $\sqrt{2 W_0(e^{\kappa_0}\kappa)/(\pi\kappa)}$")

    axD.axvline(1.0, color="#666666", ls=":", lw=1.1)
    axD.annotate(
        r"Crossover $\kappa = 1$" + "\n" + r"($\mathcal{A}_G = 0.7648$)",
        xy=(1.0, 0.7648),
        xytext=(3.2, 0.87),
        fontsize=8.3,
        color="#333333",
        arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92),
    )

    axD.set_xscale("log")
    axD.set_xlim(0.018, 120.0)
    axD.set_ylim(0.08, 1.06)
    axD.set_xlabel(r"Cliff parameter $\kappa = t_c / p = \epsilon^{-1/p} / p$")
    axD.set_ylabel(r"Asymptotic drift norm $\nu_{\mathrm{norm}} = \sqrt{\nu_c^2 + \nu_s^2}$")
    axD.set_title(r"(d) Universal Large-$p$ Gompertz Crossover Collapse")
    axD.grid(True, which="major")
    axD.legend(loc="lower left", fontsize=7.6, framealpha=0.94)

    out_path = FIG_DIR / "fig5_extreme_p_and_initial_layer.png"
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved {out_path}")


def main() -> None:
    set_pub_style()
    rows = load_csv(DATA_DIR / "summary.csv", ("N_c", "N_s", "N_bdd"))
    bench_rows = load_csv(
        DATA_DIR / "benchmark_global.csv",
        ("N_c", "Nc_pred_full", "Nc_pred_quench", "N_s", "Ns_pred_full", "Ns_pred_quench", "is_adiab"),
    )
    make_fig1(rows)
    make_fig2()
    make_fig3(rows)
    make_fig4(bench_rows)
    make_fig5(rows)


if __name__ == "__main__":
    main()
