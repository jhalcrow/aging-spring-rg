"""
Phase 2 Comprehensive Analytic-vs-Numerical Benchmark Suite:
Benchmarks EVERY analytic formula from docs/literature.md, analysis/oscillatory_rg.md,
and analysis/transition_matching.md against high-precision DOP853 numerical ground truth
(numerics/data/summary.csv, trajectories.npz, and targeted high-precision sweeps),
computing exact empirical error scaling slopes for every asymptotic regime.

Outputs:
- numerics/data/benchmark_global.csv (row-by-row global observable errors across all 89 runs)
- numerics/data/benchmark_summary.txt (structured quantitative benchmark report)
"""

from __future__ import annotations

import csv
import io
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import expi, gamma as sp_gamma, gammaincc, j0, j1, jn_zeros, lambertw, y0

from run_experiments import compute_scales, solve_aging_spring

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"

EULER_GAMMA = float(np.euler_gamma)
KAPPA_0 = 1.0 + EULER_GAMMA - math.log(2.0)  # 0.884068484342...
C_EFF = math.exp(1.0 + EULER_GAMMA)          # 2 * exp(kappa_0) = 4.84145679...
J01 = float(jn_zeros(0, 1)[0])               # 2.404825557695773...
S1_1 = 1.796073128754                        # Exact O(delta) last-zero shift in s_lin
C_KT = 2.0 * (math.log(2.0) ** 2) - 4.0 * math.log(2.0) + 3.0  # 1.18831731...


def load_summary() -> list[dict]:
    rows = []
    with open(DATA_DIR / "summary.csv", "r", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({k: (int(v) if k in ("N_c", "N_s", "N_bdd") else float(v)) for k, v in r.items()})
    return rows


def wrap_mod_pi(angle_diff: float) -> float:
    return (angle_diff + 0.5 * math.pi) % math.pi - 0.5 * math.pi


def compute_pivot_scale(p: float, eps: float, c_param: float) -> tuple[float, float, float]:
    """
    Solve alpha(t_c) / (c_param * omega(t_c)) = 1  <=>  eta(t_c) = c_param / 2.
    Returns (t_pivot, alpha_pivot, delta_pivot).
    c_param = 2.0 -> canonical t* (eta=1, s_loc=1).
    c_param = C_EFF = exp(1 + gamma_E) -> RG-optimal t*_eff (s_loc = exp(-kappa_0)).
    """
    log_eps = math.log(eps)

    def f(lt: float) -> float:
        u = log_eps + p * lt
        if u > 6.5:
            return 1e6 + u
        return math.log(p / c_param) + log_eps + (p - 1.0) * lt + 0.5 * math.exp(u)

    if abs(p - 1.0) < 1e-12:
        t_piv = (2.0 / eps) * math.log(c_param / eps)
        alpha_piv = eps
        delta_piv = 0.0
        return t_piv, alpha_piv, delta_piv

    if p > 1.0:
        log_tc = -log_eps / p
        lo = log_tc - 10.0 / p
        while f(lo) > 0.0:
            lo -= max(10.0 / p, 5.0)
        hi = log_tc + 5.0 / p
        while f(hi) < 0.0:
            hi += max(2.0 / p, 1.0)
        lt = brentq(f, lo, hi, xtol=1e-14, rtol=1e-14)
    else:
        z_min = (1.0 - p) / p
        lt_min = (math.log(2.0 * z_min) - log_eps) / p
        if f(lt_min) >= 0.0:
            lt = lt_min
        else:
            hi = lt_min + 2.0 / p
            while f(hi) < 0.0:
                hi += 2.0 / p
            lt = brentq(f, lt_min, hi, xtol=1e-14, rtol=1e-14)

    t_piv = math.exp(lt)
    alpha_piv = p * math.exp(log_eps + (p - 1.0) * lt)
    delta_piv = (p - 1.0) / (2.0 * alpha_piv * t_piv)
    return t_piv, alpha_piv, delta_piv


def kt_threshold(p: float, eps: float) -> float:
    log_eps = math.log(eps)

    def log_I(u: float) -> float:
        a1, a2 = 1.0 / p, 2.0 / p
        g1 = sp_gamma(a1) * gammaincc(a1, u)
        g2 = sp_gamma(a2) * gammaincc(a2, u)
        diff = g2 - (u ** a1) * g1
        if diff <= 0.0:
            return -u + a2 * (math.log(u) - log_eps) - 2.0 * math.log(p * u)
        return math.log(diff) - math.log(p) - a2 * log_eps

    lo, hi = 1e-6, 1.0
    while log_I(hi) > 0.0:
        hi *= 2.0
    while log_I(lo) < 0.0:
        lo *= 0.1
    u_kt = brentq(log_I, lo, hi, xtol=1e-13, rtol=1e-13)
    return math.exp((math.log(u_kt) - log_eps) / p)


def eval_J1_perturbation(s_grid: np.ndarray) -> np.ndarray:
    """
    Exact O(delta) inner Bessel transition curve correction (transition_matching.md Eq. 29a):
        J^(1)(s) = 2*pi * [ Y_0(s) * I_JJ(s) - J_0(s) * I_JY(s) ],
    where I_JJ(s) = int_0^s u (ln u)^2 J_0(u)^2 du, I_JY(s) = int_0^s u (ln u)^2 J_0(u) Y_0(u) du.
    Computed via piecewise Gauss-Kronrod quadrature to ~1e-12 accuracy.
    """
    s_sorted_idx = np.argsort(s_grid)
    s_s = s_grid[s_sorted_idx]
    I_jj = np.zeros_like(s_s)
    I_jy = np.zeros_like(s_s)
    prev = 0.0
    acc_jj = 0.0
    acc_jy = 0.0
    for i, sv in enumerate(s_s):
        if sv > prev:
            djj, _ = quad(lambda u: u * (math.log(u) ** 2) * (j0(u) ** 2), prev, sv, epsabs=1e-12, epsrel=1e-11, limit=100)
            djy, _ = quad(lambda u: u * (math.log(u) ** 2) * j0(u) * y0(u), prev, sv, epsabs=1e-12, epsrel=1e-11, limit=100)
            acc_jj += djj
            acc_jy += djy
            prev = float(sv)
        I_jj[i] = acc_jj
        I_jy[i] = acc_jy

    J1_s = 2.0 * math.pi * (y0(s_s) * I_jj - j0(s_s) * I_jy)
    out = np.empty_like(s_grid)
    out[s_sorted_idx] = J1_s
    return out


def phi2_ren_exact(t: float, eps: float, p: float) -> float:
    """Renormalized NLO WKB/RG phase Phi_2^ren(t) from oscillatory_rg.md Eqs. (53), (54), (56), (60)."""
    u = 0.5 * eps * (t ** p)
    if abs(p - 1.0) < 1e-12:
        return 0.125 * eps + 0.0625 * eps * (math.exp(u) - 1.0)
    if abs(p - 0.5) < 1e-12:
        return (eps / (16.0 * math.sqrt(t))) * math.exp(u) - (eps * eps / 64.0) * (float(expi(u)) - math.log(0.5 * eps) - EULER_GAMMA)
    if p > 0.5:
        term1 = 0.125 * eps * p * (t ** (p - 1.0)) * math.exp(u)
        # Integral int_0^t s^(2p-2) exp(0.5*eps*s^p) ds via substitution v = 0.5*eps*s^p -> s = (2v/eps)^(1/p)
        # ds = (1/p)*(2/eps)^(1/p) v^(1/p - 1) dv
        # Factor: -p * 2^(-3 - 1/p) * eps^(1/p) * int_0^u v^(1 - 1/p) e^v dv
        pref = -p * (2.0 ** (-3.0 - 1.0 / p)) * (eps ** (1.0 / p))
        integ, _ = quad(lambda v: (v ** (1.0 - 1.0 / p)) * math.exp(v), 0.0, u, epsabs=1e-13, epsrel=1e-12)
        return term1 + pref * integ
    raise ValueError("Use Hadamard series for p < 0.5")


def phi_leading(t: float, eps: float, p: float) -> float:
    a = 1.0 / p
    phi_inf = ((2.0 / eps) ** a) * float(sp_gamma(1.0 + a))
    return phi_inf * (1.0 - float(gammaincc(a, 0.5 * eps * (t ** p))))


def fit_slope(x: np.ndarray, y: np.ndarray) -> float:
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    if np.sum(m) < 2:
        return float("nan")
    return float(np.polyfit(np.log(x[m]), np.log(y[m]), 1)[0])


def solve_gompertz_full(kappa: float) -> tuple[float, float]:
    """Return (A_G(kappa), phi_G(kappa)) for x''(tau) + kappa^2 exp(-exp(tau)) x = 0."""
    tau_L = -30.0
    tau_R = 4.4

    def rhs(tau, y):
        e = math.exp(tau)
        k = 0.0 if e > 700.0 else math.exp(-e)
        return (y[1], -(kappa * kappa) * k * y[0])

    sol = solve_ivp(rhs, (tau_R, tau_L), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
    xL, vL = float(sol.y[0, -1]), float(sol.y[1, -1])
    # x_bdd(tau) ~ A_G * cos(kappa * tau - phi_G) as tau -> -inf
    # => x_bdd' / kappa ~ -A_G * sin(kappa * tau - phi_G)
    # => x_bdd - i*(x_bdd'/kappa) ~ A_G * exp(i*(kappa*tau - phi_G))
    z = (xL - 1j * (vL / kappa)) * np.exp(-1j * kappa * tau_L)
    A_G = float(abs(z))
    phi_G = float(-np.angle(z))
    return A_G, phi_G


def main() -> None:
    buf = io.StringIO()

    def log(msg: str = "") -> None:
        print(msg)
        buf.write(msg + "\n")

    rows = load_summary()
    npz_path = DATA_DIR / "trajectories.npz"
    if not npz_path.exists():
        raise FileNotFoundError(
            "Missing numerics/data/trajectories.npz. Run 'python numerics/run_experiments.py' first to generate survey trajectories."
        )
    trajs = np.load(npz_path)

    # =========================================================================
    # BENCHMARK 1: Oscillatory Phase (Early-time RG vs LO/NLO Slow-Time WKB RG)
    # =========================================================================
    log("=" * 82)
    log("B1. OSCILLATORY REGIME: EARLY-TIME RG vs LO & NLO SLOW-TIME WKB/CGO RG")
    log("=" * 82)
    for p_osc, eps_list in [
        (0.5,  [0.04, 0.02, 0.01, 0.005]),
        (0.75, [0.02, 0.01, 0.005, 0.002]),
        (1.0,  [0.03, 0.01, 0.003, 0.001]),
        (2.0,  [0.01, 0.003, 0.001, 0.0003]),
    ]:
        T_eval = 0.5  # evaluate over 1 full cycle around aging scale T = eps * t^p = 0.5
        errs_lo, errs_nlo_raw, errs_nlo_matched = [], [], []
        kappa_p = float(sp_gamma(p_osc + 1.0)) / (2.0 ** (p_osc + 2.0))
        alpha_p = kappa_p * math.cos(0.5 * math.pi * p_osc)
        beta_p = kappa_p * math.sin(0.5 * math.pi * p_osc)

        for ev in eps_list:
            t_ev = (T_eval / ev) ** (1.0 / p_osc)
            w_ev = math.exp(-0.5 * T_eval)
            cyc = 2.0 * math.pi / w_ev
            t_samples = np.linspace(t_ev, t_ev + cyc, 25)
            # Integrate x_c accurately from 0 to t_ev + cyc
            m = 2 if p_osc == 0.5 else (4 if p_osc == 0.75 else 1)
            mp = m * p_osc
            if m > 1:
                def ru(u, y):
                    j = m * (u ** (m - 1))
                    return (j * y[1], -j * math.exp(-ev * (u ** mp)) * y[0])
                def rt(t, y):
                    return (y[1], -math.exp(-ev * (t ** p_osc)) * y[0])
                s1 = solve_ivp(ru, (0.0, 1.0), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
                s2 = solve_ivp(rt, (1.0, float(t_samples[-1])), s1.y[:, -1], method="DOP853",
                               rtol=1e-13, atol=1e-15, t_eval=t_samples)
                x_num = s2.y[0]
            else:
                def rt(t, y):
                    return (y[1], -math.exp(-ev * (t ** p_osc)) * y[0])
                s2 = solve_ivp(rt, (0.0, float(t_samples[-1])), [1.0, 0.0], method="DOP853",
                               rtol=1e-13, atol=1e-15, t_eval=t_samples)
                x_num = s2.y[0]

            amp_ref = float(np.max(np.abs(x_num)))
            x_lo = np.empty_like(t_samples)
            x_nlo_raw = np.empty_like(t_samples)
            x_nlo_mat = np.empty_like(t_samples)
            A_eff = 1.0 - ev * alpha_p
            dphi_eff = ev * beta_p
            for k_i, tv in enumerate(t_samples):
                u_v = 0.5 * ev * (tv ** p_osc)
                w_v = math.exp(-u_v)
                Phi_v = phi_leading(float(tv), ev, p_osc)
                Phi2_v = phi2_ren_exact(float(tv), ev, p_osc)
                Q_v = math.exp(2.0 * u_v) * (0.25 * ev * p_osc * (p_osc - 1.0) * (tv ** (p_osc - 2.0))
                                             + 0.0625 * (ev * p_osc) ** 2 * (tv ** (2.0 * p_osc - 2.0)))
                x_lo[k_i] = (w_v ** (-0.5)) * math.cos(Phi_v)
                x_nlo_raw[k_i] = (w_v ** (-0.5)) * ((1.0 + Q_v) ** (-0.25)) * math.cos(Phi_v + Phi2_v)
                x_nlo_mat[k_i] = A_eff * (w_v ** (-0.5)) * ((1.0 + Q_v) ** (-0.25)) * math.cos(Phi_v + Phi2_v + dphi_eff)

            errs_lo.append(float(np.max(np.abs(x_num - x_lo))) / amp_ref)
            errs_nlo_raw.append(float(np.max(np.abs(x_num - x_nlo_raw))) / amp_ref)
            errs_nlo_matched.append(float(np.max(np.abs(x_num - x_nlo_mat))) / amp_ref)

        es = np.array(eps_list)
        mus = es ** (1.0 / p_osc)
        sl_lo_e = fit_slope(es, np.array(errs_lo))
        sl_raw_e = fit_slope(es, np.array(errs_nlo_raw))
        sl_mat_e = fit_slope(es, np.array(errs_nlo_matched))
        sl_mat_mu = fit_slope(mus, np.array(errs_nlo_matched))
        log(
            f"p={p_osc:<4g} (T=0.5): LO err@min_eps={errs_lo[-1]:.2e} (eps-slope={sl_lo_e:.2f}) | "
            f"NLO_unmatched={errs_nlo_raw[-1]:.2e} (slope={sl_raw_e:.2f}) | "
            f"NLO+SU(1,1)={errs_nlo_matched[-1]:.2e} (eps-slope={sl_mat_e:.2f}, mu-slope={sl_mat_mu:.2f})"
        )

    # =========================================================================
    # BENCHMARK 2: Universal Bessel Transition Curve J_0(s) + delta * J^(1)(s)
    # =========================================================================
    log("\n" + "=" * 82)
    log("B2. UNIVERSAL BESSEL TRANSITION LAYER: J_0(s) vs J_0(s) + delta*J^(1)(s)")
    log("=" * 82)
    b2_records = []
    for (p_t, eps_t) in [
        (0.25, 0.5), (0.25, 0.3),
        (0.5, 0.03), (0.5, 0.01),
        (0.75, 0.03), (0.75, 0.003),
        (1.0, 0.01), (1.0, 0.001),
        (1.5, 0.01), (1.5, 0.001),
        (2.0, 0.01), (2.0, 0.001), (2.0, 1e-5),
        (3.0, 0.001), (3.0, 1e-6),
        (5.0, 1e-6), (5.0, 1e-15),
        (10.0, 1e-20), (10.0, 1e-30),
    ]:
        tag = f"p{p_t:g}_e{eps_t:.1e}".replace(".", "p").replace("-", "m").replace("+", "p")
        if f"{tag}__s_lin" not in trajs:
            continue
        r = next(x for x in rows if abs(x["p"] - p_t) < 1e-12 and abs(x["eps"] - eps_t) / eps_t < 1e-9)
        s_lin = trajs[f"{tag}__s_lin"]
        yb = trajs[f"{tag}__yb_tr"][0]
        m_s = (s_lin >= 0.05) & (s_lin <= 3.5)
        ss = s_lin[m_s]
        yy = yb[m_s]
        d = r["delta_star"]
        j0_vals = j0(ss)
        j1_corr = eval_J1_perturbation(ss)
        err0 = float(np.max(np.abs(yy - j0_vals)))
        err1 = float(np.max(np.abs(yy - (j0_vals + d * j1_corr))))
        b2_records.append((p_t, eps_t, d, err0, err1))
        log(
            f"p={p_t:<4g} eps={eps_t:<8.1e} delta={d:+.5f} | "
            f"max|x_b - J0|={err0:.3e} | max|x_b - (J0+d*J1)|={err1:.3e} | gain={err0/max(err1,1e-15):5.1f}x"
        )

    # Fit error scaling in |delta| for p != 1 and |delta| < 0.08
    ds_b2 = np.array([abs(x[2]) for x in b2_records if abs(x[2]) > 1e-6 and abs(x[2]) < 0.08])
    e0_b2 = np.array([x[3] for x in b2_records if abs(x[2]) > 1e-6 and abs(x[2]) < 0.08])
    e1_b2 = np.array([x[4] for x in b2_records if abs(x[2]) > 1e-6 and abs(x[2]) < 0.08])
    log(f"Empirical |delta| slopes (|delta|<0.08): LO J_0 slope = {fit_slope(ds_b2, e0_b2):.3f} (theory 1.0), "
        f"NLO J_0+d*J^(1) slope = {fit_slope(ds_b2, e1_b2):.3f} (theory 2.0)")

    # =========================================================================
    # BENCHMARK 3: Last Bounded Zero & Sharp Sturm vs Krisner-Troy Gap
    # =========================================================================
    log("\n" + "=" * 82)
    log("B3. LAST BOUNDED ZERO t_max^(0) & SHARP STURM vs KRISNER-TROY GAP")
    log("=" * 82)
    b3_d, b3_es0, b3_es1, b3_eg0, b3_eg1 = [], [], [], [], []
    gap_p1 = 2.0 * math.log(J01 / 2.0)  # 0.368660...
    gap_slope = 2.0 * (S1_1 / J01 - C_KT)  # -0.882910...
    for r in rows:
        if r["p"] in (0.5, 0.75, 1.5, 2.0, 3.0, 5.0, 10.0) and abs(r["delta_star"]) < 0.08 and r["N_bdd"] >= 5:
            d = r["delta_star"]
            a = r["alpha_star"]
            t_b = r["t_last_bdd"]
            s_num = math.exp(-0.5 * a * (t_b - r["t_star"]))
            t_kt = kt_threshold(r["p"], r["eps"])
            gap_num = a * (t_kt - t_b)
            es0 = abs(s_num - J01)
            es1 = abs(s_num - (J01 + S1_1 * d))
            eg0 = abs(gap_num - gap_p1)
            eg1 = abs(gap_num - (gap_p1 + gap_slope * d))
            b3_d.append(abs(d))
            b3_es0.append(es0)
            b3_es1.append(es1)
            b3_eg0.append(eg0)
            b3_eg1.append(eg1)
            log(
                f"p={r['p']:<4g} eps={r['eps']:<8.1e} delta={d:+.5f} | "
                f"|s_last-j01|={es0:.2e} -> O(d)={es1:.2e} | "
                f"KT-Sturm gap={gap_num:.5f} (LO err={eg0:.2e}, O(d) err={eg1:.2e})"
            )
    b3_d = np.array(b3_d)
    log(f"Empirical |delta| slopes: s(t_last) LO={fit_slope(b3_d, np.array(b3_es0)):.3f}, O(d)={fit_slope(b3_d, np.array(b3_es1)):.3f} | "
        f"KT-Sturm gap LO={fit_slope(b3_d, np.array(b3_eg0)):.3f}, O(d)={fit_slope(b3_d, np.array(b3_eg1)):.3f}")

    # =========================================================================
    # BENCHMARK 4: Global Observables Across ALL 89 Runs (nu, theta_bdd, N)
    # =========================================================================
    log("\n" + "=" * 82)
    log("B4. GLOBAL OBSERVABLES ACROSS ALL 89 RUNS (nu_norm, theta_bdd, N_c, N_s)")
    log("=" * 82)

    bench_rows = []
    n_adiabatic = 0
    n_c_exact_rg = 0
    n_s_exact_rg = 0
    n_c_exact_full = 0
    n_s_exact_full = 0

    for r in rows:
        p, eps = r["p"], r["eps"]
        d = r["delta_star"]
        a = r["alpha_star"]
        phi_inf = r["phi_inf"]
        t_c = r["t_c"]
        kappa = t_c / p

        # RG-optimal pivot t*_eff
        t_eff, a_eff, d_eff = compute_pivot_scale(p, eps, C_EFF)

        # Predictions for nu_norm
        A_lo = math.sqrt(a / math.pi)
        A_lin = A_lo * (1.0 + 2.0 * KAPPA_0 * d)
        A_rg = math.sqrt(a_eff / math.pi)

        # Outer phase & initial-layer SU(1,1) shift
        phi_out_lo = phi_inf - 0.25 * math.pi
        phi_out_lin = phi_out_lo + math.pi * d
        phi_out_rg = phi_out_lo + math.pi * d_eff

        # Initial-layer SU(1,1) shift (applied when eps is small enough, exact for 0 < p <= 1; at p=1 add +eps/16!)
        kappa_p = float(sp_gamma(p + 1.0)) / (2.0 ** (p + 2.0))
        if p < 1.0:
            # Include exact p=1/2 log resonance -1/64 * eps^2 * ln(1/eps) in phase too!
            res_shift = -(eps * eps / 64.0) * math.log(1.0 / eps) if abs(p - 0.5) < 1e-12 else 0.0
            phi_outer_eff = phi_out_rg + res_shift
            dth_init = -eps * kappa_p * math.sin(2.0 * phi_outer_eff - 0.5 * math.pi * p)
            amp_init = 1.0 + eps * kappa_p * math.cos(2.0 * phi_outer_eff - 0.5 * math.pi * p)
            theta_full = phi_outer_eff + dth_init
            A_full = A_rg * amp_init
        elif abs(p - 1.0) < 1e-12:
            # Exact Hankel O(eps) shifts at p = 1 (literature.md Eq. 35 & oscillatory_rg.md Eq. 28)
            theta_full = phi_out_lo + eps / 16.0 + (eps / 8.0) * math.sin(4.0 / eps)
            A_full = A_lo * (1.0 - (eps / 8.0) * math.cos(4.0 / eps))
        else:
            theta_full = phi_out_rg
            A_full = A_rg

        # Sudden-quench predictions (valid for kappa << 1)
        t_eff_quench = t_c * float(sp_gamma(1.0 + 1.0 / p))
        A_quench = 1.0 - (math.pi ** 2 / 12.0) * (kappa ** 2)
        theta_quench = t_eff_quench

        # Relative errors in nu_norm
        nu_n = r["nu_norm"]
        err_A_lo = abs(A_lo - nu_n) / nu_n
        err_A_lin = abs(A_lin - nu_n) / nu_n
        err_A_rg = abs(A_rg - nu_n) / nu_n
        err_A_full = abs(A_full - nu_n) / nu_n
        err_A_quench = abs(A_quench - nu_n) / nu_n

        # Angular errors (mod pi) in theta_bdd
        th_n = r["theta_bdd_bwd"]
        err_th_lo = abs(wrap_mod_pi(phi_out_lo - th_n))
        err_th_lin = abs(wrap_mod_pi(phi_out_lin - th_n))
        err_th_rg = abs(wrap_mod_pi(phi_out_rg - th_n))
        err_th_full = abs(wrap_mod_pi(theta_full - th_n))
        err_th_quench = abs(wrap_mod_pi(theta_quench - th_n))

        # Signed drift velocity vector relative error ||nu_pred - nu_num|| / nu_norm
        nu_c_pred = -A_full * math.sin(theta_full)
        nu_s_pred = A_full * math.cos(theta_full)
        # Note overall sign modulo pi: check both signs of (nu_c_pred, nu_s_pred) vs (-sin, cos)
        # Exact sign from unwrapped theta_full: x_bdd(0) = nu_s = A * cos(theta_full), x_bdd'(0) = -nu_c = A * sin(theta_full)
        # Wait: exact parity! N_bdd even <=> nu_s > 0! Let's check signed vector directly!
        nu_vec_err = math.hypot(nu_c_pred - r["nu_c"], nu_s_pred - r["nu_s"]) / nu_n

        # Zero counts from Eq. (74): N_c = ceil(Theta_unwrap / pi), N_s = ceil((Theta_unwrap - pi/2) / pi)
        Nc_pred_rg = int(math.ceil(phi_out_rg / math.pi))
        Ns_pred_rg = int(math.ceil((phi_out_rg - 0.5 * math.pi) / math.pi))
        Nc_pred_full = int(math.ceil(theta_full / math.pi))
        Ns_pred_full = int(math.ceil((theta_full - 0.5 * math.pi) / math.pi))
        Nc_pred_quench = int(math.ceil(theta_quench / math.pi))
        Ns_pred_quench = int(math.ceil((theta_quench - 0.5 * math.pi) / math.pi))

        # Track adiabatic regime (kappa >= 2.0 or p <= 1.0)
        is_adiab = (p <= 1.0) or (kappa >= 2.0)
        if is_adiab:
            n_adiabatic += 1
            if Nc_pred_rg == r["N_c"]:
                n_c_exact_rg += 1
            if Ns_pred_rg == r["N_s"]:
                n_s_exact_rg += 1
            if Nc_pred_full == r["N_c"]:
                n_c_exact_full += 1
            if Ns_pred_full == r["N_s"]:
                n_s_exact_full += 1

        bench_rows.append({
            "p": p, "eps": eps, "kappa": kappa, "delta": d, "delta_eff": d_eff,
            "nu_norm": nu_n, "A_lo": A_lo, "A_lin": A_lin, "A_rg": A_rg, "A_full": A_full, "A_quench": A_quench,
            "err_A_lo": err_A_lo, "err_A_lin": err_A_lin, "err_A_rg": err_A_rg, "err_A_full": err_A_full, "err_A_quench": err_A_quench,
            "err_th_lo": err_th_lo, "err_th_lin": err_th_lin, "err_th_rg": err_th_rg, "err_th_full": err_th_full, "err_th_quench": err_th_quench,
            "nu_vec_err": nu_vec_err,
            "N_c": r["N_c"], "Nc_pred_full": Nc_pred_full, "Nc_pred_quench": Nc_pred_quench,
            "N_s": r["N_s"], "Ns_pred_full": Ns_pred_full, "Ns_pred_quench": Ns_pred_quench,
            "is_adiab": int(is_adiab),
        })

    # Save benchmark_global.csv
    bcsv = DATA_DIR / "benchmark_global.csv"
    with open(bcsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(bench_rows[0].keys()))
        w.writeheader()
        w.writerows(bench_rows)

    log(f"Adiabatic regime runs (p<=1 or kappa>=2): {n_adiabatic}/89")
    log(f"  Exact integer N_c match: RG={n_c_exact_rg}/{n_adiabatic}, Full(RG+init)={n_c_exact_full}/{n_adiabatic}")
    log(f"  Exact integer N_s=N_bdd match: RG={n_s_exact_rg}/{n_adiabatic}, Full(RG+init)={n_s_exact_full}/{n_adiabatic}")

    # Check sudden-quench regime (kappa <= 0.3)
    quench_sub = [x for x in bench_rows if x["kappa"] <= 0.3]
    nc_q_ok = sum(1 for x in quench_sub if x["Nc_pred_quench"] == x["N_c"])
    ns_q_ok = sum(1 for x in quench_sub if x["Ns_pred_quench"] == x["N_s"])
    log(f"Sudden-quench regime runs (kappa<=0.3): {len(quench_sub)}/89 | "
        f"Exact N_c match={nc_q_ok}/{len(quench_sub)}, N_s match={ns_q_ok}/{len(quench_sub)}")

    # Print per-p convergence slopes in |delta|
    log("\nPer-p empirical |delta| convergence slopes (adiabatic subset, |delta| < 0.10):")
    for pv in [0.5, 0.75, 1.5, 2.0, 3.0, 5.0]:
        sub = [x for x in bench_rows if abs(x["p"] - pv) < 1e-12 and 0 < abs(x["delta"]) < 0.10 and x["is_adiab"]]
        if len(sub) < 2:
            continue
        ds = np.array([abs(x["delta"]) for x in sub])
        sA0 = fit_slope(ds, np.array([x["err_A_lo"] for x in sub]))
        sA1 = fit_slope(ds, np.array([x["err_A_lin"] for x in sub]))
        sAf = fit_slope(ds, np.array([x["err_A_full"] for x in sub]))
        st0 = fit_slope(ds, np.array([x["err_th_lo"] for x in sub]))
        st1 = fit_slope(ds, np.array([x["err_th_lin"] for x in sub]))
        stf = fit_slope(ds, np.array([x["err_th_full"] for x in sub]))
        best = min(sub, key=lambda x: abs(x["delta"]))
        log(
            f"  p={pv:<4g} (n={len(sub)}, min|d|={abs(best['delta']):.4f}): "
            f"nu_norm slopes [LO={sA0:.2f}, O(d)={sA1:.2f}, RG+init={sAf:.2f}] (best err={best['err_A_full']:.2e}) | "
            f"theta slopes [LO={st0:.2f}, O(d)={st1:.2f}, RG+init={stf:.2f}] (best err={best['err_th_full']:.2e})"
        )

    # Check p = 0.25 with vs without initial-layer SU(1,1) modulation!
    log("\np = 0.25 showcase (mu=eps^4 << 1, eps ~ O(0.3..1) => SU(1,1) initial-layer dominates nu_norm!):")
    for x in [r for r in bench_rows if abs(r["p"] - 0.25) < 1e-12]:
        log(
            f"  eps={x['eps']:<4g} delta={x['delta']:+.4f} | "
            f"err_A: RG_only={x['err_A_rg']:.3e} -> RG+SU(1,1)={x['err_A_full']:.3e} | "
            f"err_th: RG_only={x['err_th_rg']:.3e} -> RG+SU(1,1)={x['err_th_full']:.3e} | "
            f"Nc={x['N_c']}/{x['Nc_pred_full']}"
        )

    # =========================================================================
    # BENCHMARK 5: Large-p Universal Gompertz Sudden-Quench Asymptotic Slopes
    # =========================================================================
    log("\n" + "=" * 82)
    log("B5. UNIVERSAL GOMPERTZ CLIFF ODE: SUDDEN-QUENCH ASYMPTOTIC SCALING")
    log("=" * 82)
    kappas_q = np.array([0.2, 0.1, 0.05, 0.025, 0.0125])
    e_A0, e_A2, e_ph0, e_ph1 = [], [], [], []
    for kv in kappas_q:
        AG, phG = solve_gompertz_full(float(kv))
        e_A0.append(abs(AG - 1.0))
        e_A2.append(abs(AG - (1.0 - (math.pi ** 2 / 12.0) * kv * kv)))
        e_ph0.append(abs(phG))
        e_ph1.append(abs(phG - (-EULER_GAMMA * kv)))
        log(
            f"  kappa={kv:<7.4f} | 1-A_G={1-AG:.6e} (vs pi^2/12*k^2 err={e_A2[-1]:.2e}) | "
            f"phi_G={phG:+.6e} (vs -gamma_E*k err={e_ph1[-1]:.2e})"
        )
    log(
        f"Empirical kappa slopes: |1-A_G|={fit_slope(kappas_q, np.array(e_A0)):.3f} (theory 2.0), "
        f"|A_G-(1-pi^2/12 k^2)|={fit_slope(kappas_q, np.array(e_A2)):.3f} (theory 4.0) | "
        f"|phi_G|={fit_slope(kappas_q, np.array(e_ph0)):.3f} (theory 1.0), "
        f"|phi_G+gamma_E k|={fit_slope(kappas_q, np.array(e_ph1)):.3f} (theory 3.0)"
    )

    AG_half, phG_half = solve_gompertz_full(1.0)
    log(f"Exact Gompertz crossover at kappa=1 (Q=1/2): A_G = {AG_half:.6f}, phi_G = {phG_half:+.6f}")

    # Write benchmark summary report
    summary_txt = DATA_DIR / "benchmark_summary.txt"
    summary_txt.write_text(buf.getvalue(), encoding="utf-8")
    print(f"\nSaved: {bcsv}\nSaved: {summary_txt}")


if __name__ == "__main__":
    main()
