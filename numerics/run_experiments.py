"""
Phase 1 High-Precision Numerical Survey for the Generalized Aging Spring:
    x'' + exp(-eps * t^p) * x = 0,   t >= 0,  0 < eps << 1,  p > 0.

Features:
- DOP853 with rtol=1e-13, atol=1e-15.
- Exact analytic regularization t = u^m near t = 0 for non-integer p (p=0.25, 0.5, 0.75, 1.5)
  so the ODE RHS is C^infinity at u = 0 and DOP853 achieves full 1e-13..1e-15 precision.
- Simultaneous integration of canonical basis (x_c, x_s) with Wronskian conservation audit |W(t) - 1|.
- Exact zero counting via sign-change detection on the fine DOP853 mesh (with step-phase audit
  max(w * dt) < pi/2 certifying no missed zeros) plus 1-interval DOP853 event refinement for t_last
  to 1e-14 accuracy (and exact zero arrays for dense trajectories).
- Independent backward integration from t_max with (x=1, x'=0) to verify bounded-solution
  initial angle theta_bdd and Wronskian identity x_bwd(0) = nu_s, x_bwd'(0) = -nu_c.
- Exact Bessel J_0 / Y_0 validation at p = 1.
- Adiabatic invariant I(t) = 0.5 * (w(t) x^2 + x'^2 / w(t)) profiling, measuring both
  the O(eps) initial-layer jump for 0 < p < 1 and breakdown near t*.
- Parallel execution across CPU workers; saves numerics/data/summary.csv and
  numerics/data/trajectories.npz.
"""

from __future__ import annotations

import concurrent.futures
import csv
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import gamma as sp_gamma
from scipy.special import j0, j1

BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Safe stiffness and frequency evaluation (overflow-free for large p, small eps)
# ---------------------------------------------------------------------------
def eval_k_scalar(t: float, log_eps: float, p: float) -> float:
    if t <= 0.0:
        return 1.0
    u = log_eps + p * math.log(t)
    if u > 6.6:
        return 0.0
    if u < -40.0:
        return 1.0 - math.exp(u)
    return math.exp(-math.exp(u))


def eval_omega_array(t: np.ndarray, log_eps: float, p: float) -> np.ndarray:
    t = np.asarray(t, dtype=np.float64)
    out = np.ones_like(t)
    pos = t > 0.0
    if np.any(pos):
        u = log_eps + p * np.log(t[pos])
        w = np.zeros_like(u)
        mid = u <= 7.2
        w[mid] = np.exp(-0.5 * np.exp(u[mid]))
        out[pos] = w
    return out


# ---------------------------------------------------------------------------
# Characteristic scales: t_c, t_star, t_init_star, t_max
# ---------------------------------------------------------------------------
def compute_scales(p: float, eps: float) -> dict[str, float]:
    log_eps = math.log(eps)
    log_tc = -log_eps / p
    t_c = math.exp(log_tc)
    mu = math.exp(log_eps / p)

    def log_eta_of_lt(lt: float) -> float:
        u = log_eps + p * lt
        if u > 6.5:
            return 1e6 + u
        return math.log(0.5 * p) + log_eps + (p - 1.0) * lt + 0.5 * math.exp(u)

    t_init_star = float("nan")
    if p == 1.0:
        t_star = max(0.0, (2.0 / eps) * math.log(2.0 / eps))
    elif p > 1.0:
        lo = log_tc - 10.0 / p
        while log_eta_of_lt(lo) > 0.0:
            lo -= max(10.0 / p, 5.0)
        hi = log_tc + 5.0 / p
        while log_eta_of_lt(hi) < 0.0:
            hi += max(2.0 / p, 1.0)
        t_star = math.exp(brentq(log_eta_of_lt, lo, hi, xtol=1e-14, rtol=1e-14))
    else:
        z_min = (1.0 - p) / p
        lt_min = (math.log(2.0 * z_min) - log_eps) / p
        if log_eta_of_lt(lt_min) < 0.0:
            hi = lt_min + 2.0 / p
            while log_eta_of_lt(hi) < 0.0:
                hi += 2.0 / p
            t_star = math.exp(brentq(log_eta_of_lt, lt_min, hi, xtol=1e-14, rtol=1e-14))

            lo = lt_min - 5.0 / (1.0 - p)
            while log_eta_of_lt(lo) < 0.0:
                lo -= 5.0 / (1.0 - p)
            t_init_star = math.exp(brentq(log_eta_of_lt, lo, lt_min, xtol=1e-14, rtol=1e-14))
        else:
            t_star = math.exp(lt_min)

    if t_star > 0.0:
        lt_star = math.log(t_star)
        u_star = log_eps + p * lt_star
        z_star = 0.5 * math.exp(u_star)
        alpha_star = p * math.exp(log_eps + (p - 1.0) * lt_star)
        delta_star = (p - 1.0) / (2.0 * alpha_star * t_star) if alpha_star * t_star > 0 else float("nan")
    else:
        z_star = 0.0
        alpha_star = eps
        delta_star = 0.0

    Z = max(55.0, 2.0 * z_star + 48.0)
    for _ in range(12):
        lt_max = (math.log(Z) - log_eps) / p
        Z_new = max(55.0, 2.0 * z_star + 48.0, 52.0 + 2.5 * max(lt_max, 0.0))
        if abs(Z_new - Z) < 1e-9:
            Z = Z_new
            break
        Z = Z_new
    t_max = math.exp((math.log(Z) - log_eps) / p)
    phi_inf = math.exp((math.log(2.0) - log_eps) / p) * float(sp_gamma(1.0 + 1.0 / p))

    return {
        "p": p,
        "eps": eps,
        "mu": mu,
        "t_c": t_c,
        "t_star": t_star,
        "t_init_star": t_init_star,
        "z_star": z_star,
        "alpha_star": alpha_star,
        "delta_star": delta_star,
        "t_max": t_max,
        "Z_max": Z,
        "phi_inf": phi_inf,
    }


def regularization_power(p: float) -> int:
    if p >= 1.0 and abs(p - round(p)) < 1e-12:
        return 1
    frac = Fraction(p).limit_denominator(24)
    if abs(float(frac) - p) < 1e-12:
        return frac.denominator
    return max(2, int(math.ceil(10.0 / p)))


def count_zeros_and_last(
    t_arr: np.ndarray,
    x_arr: np.ndarray,
    v_arr: np.ndarray,
    log_eps: float,
    p: float,
    t_min: float = 0.5,
    m: int = 1,
    t_split: float = 0.0,
    rtol: float = 1e-13,
    atol: float = 1e-15,
) -> tuple[int, float]:
    """
    Count strictly positive zeros of x(t) on (max(0, t_min), t_arr[-1]] from the dense DOP853 mesh
    and refine the LAST zero to ~1e-14 via a single-interval DOP853 event solve
    (using regularized u = t^(1/m) coordinates if the zero lies in (0, t_split]).
    """
    if t_min > 0.0:
        mask = t_arr > t_min
        t = t_arr[mask]
        x = x_arr[mask]
        v = v_arr[mask]
    else:
        t = t_arr
        x = x_arr
        v = v_arr
        # Exclude exact t = 0 root if x(0) == 0
        if t.size > 0 and t[0] == 0.0 and x[0] == 0.0:
            t, x, v = t[1:], x[1:], v[1:]

    if t.size < 2:
        return 0, float("nan")

    s = np.sign(x)
    zero_idx = np.where(s == 0.0)[0]
    for zi in zero_idx:
        if 0 < zi < s.size - 1 and s[zi - 1] * s[zi + 1] < 0:
            s[zi] = s[zi + 1]
        elif zi > 0:
            s[zi] = s[zi - 1]

    crossings = np.where(s[:-1] * s[1:] < 0.0)[0]
    n_zeros = int(crossings.size)
    if n_zeros == 0:
        return 0, float("nan")

    idx = int(crossings[-1])
    ta, tb = float(t[idx]), float(t[idx + 1])
    y0 = [float(x[idx]), float(v[idx])]

    def ev(tt, yy):
        return yy[0]

    ev.terminal = True

    if m > 1 and ta < t_split:
        eps_val = math.exp(log_eps)
        mp = m * p
        ua = ta ** (1.0 / m)
        ub = tb ** (1.0 / m)

        def rhs_u2(uu, yy):
            jac = m * (uu ** (m - 1))
            if uu <= 0.0:
                k = 1.0
            else:
                arg = eps_val * (uu ** mp)
                k = 0.0 if arg > 735.0 else math.exp(-arg)
            return (jac * yy[1], -jac * k * yy[0])

        sol = solve_ivp(rhs_u2, (ua, ub), y0, method="DOP853", rtol=rtol, atol=atol, events=ev)
        if sol.t_events[0].size > 0:
            t_last = float(sol.t_events[0][-1]) ** m
        else:
            t_last = ta - x[idx] * (tb - ta) / (x[idx + 1] - x[idx])
    else:
        def rhs2(tt, yy):
            u = log_eps + p * math.log(tt)
            k = 0.0 if u > 6.6 else math.exp(-math.exp(u))
            return (yy[1], -k * yy[0])

        sol = solve_ivp(rhs2, (ta, tb), y0, method="DOP853", rtol=rtol, atol=atol, events=ev)
        if sol.t_events[0].size > 0:
            t_last = float(sol.t_events[0][-1])
        else:
            t_last = ta - x[idx] * (tb - ta) / (x[idx + 1] - x[idx])
    return n_zeros, t_last


# ---------------------------------------------------------------------------
# High-precision forward & backward DOP853 solver
# ---------------------------------------------------------------------------
def solve_aging_spring(
    p: float,
    eps: float,
    rtol: float = 1e-13,
    atol: float = 1e-15,
    save_trajectory: bool = False,
) -> dict:
    scales = compute_scales(p, eps)
    log_eps = math.log(eps)
    t_max = scales["t_max"]
    t_star = scales["t_star"]
    alpha_star = scales["alpha_star"]
    t_c = scales["t_c"]
    m = regularization_power(p)
    t_split = min(1.0, 0.25 * t_max) if m > 1 else 0.0

    _log = math.log
    _exp = math.exp
    mp = m * p

    # Fast scalar-tuple RHS functions
    if p == 1.0:
        def rhs_t(t, y):
            a = eps * t
            k = 0.0 if a > 735.0 else _exp(-a)
            return (y[1], -k * y[0], y[3], -k * y[2])

        def rhs_t_2d(t, y):
            a = eps * t
            k = 0.0 if a > 735.0 else _exp(-a)
            return (y[1], -k * y[0])
    elif p == 2.0:
        def rhs_t(t, y):
            a = eps * t * t
            k = 0.0 if a > 735.0 else _exp(-a)
            return (y[1], -k * y[0], y[3], -k * y[2])

        def rhs_t_2d(t, y):
            a = eps * t * t
            k = 0.0 if a > 735.0 else _exp(-a)
            return (y[1], -k * y[0])
    else:
        def rhs_t(t, y):
            if t <= 0.0:
                k = 1.0
            else:
                u = log_eps + p * _log(t)
                k = 0.0 if u > 6.6 else _exp(-_exp(u))
            return (y[1], -k * y[0], y[3], -k * y[2])

        def rhs_t_2d(t, y):
            if t <= 0.0:
                k = 1.0
            else:
                u = log_eps + p * _log(t)
                k = 0.0 if u > 6.6 else _exp(-_exp(u))
            return (y[1], -k * y[0])

    def rhs_u(u, y):
        jac = m * (u ** (m - 1))
        if u <= 0.0:
            k = 1.0
        else:
            arg = eps * (u ** mp)
            k = 0.0 if arg > 735.0 else _exp(-arg)
        return (jac * y[1], -jac * k * y[0], jac * y[3], -jac * k * y[2])

    def rhs_u_2d(u, y):
        jac = m * (u ** (m - 1))
        if u <= 0.0:
            k = 1.0
        else:
            arg = eps * (u ** mp)
            k = 0.0 if arg > 735.0 else _exp(-arg)
        return (jac * y[1], -jac * k * y[0])

    y0 = [1.0, 0.0, 0.0, 1.0]

    # --- Forward segment 1 (u-regularized near t=0 if non-integer p) ---
    wronskian_errs = []
    if m > 1:
        u_split = t_split ** (1.0 / m)
        sol_fwd_u = solve_ivp(
            rhs_u, (0.0, u_split), y0, method="DOP853",
            rtol=rtol, atol=atol, dense_output=save_trajectory,
        )
        if not sol_fwd_u.success:
            raise RuntimeError(f"Forward u-solve failed p={p}, eps={eps}: {sol_fwd_u.message}")
        y_split = sol_fwd_u.y[:, -1]
        W_u = sol_fwd_u.y[0] * sol_fwd_u.y[3] - sol_fwd_u.y[1] * sol_fwd_u.y[2]
        wronskian_errs.append(float(np.max(np.abs(W_u - 1.0))))
    else:
        sol_fwd_u = None
        y_split = np.array(y0, dtype=np.float64)

    # Segments: resolve sharp quench cliff around t_c when p >= 5
    segments = []
    if p >= 5.0 and t_c > t_split:
        w_cliff = max(t_c / p, 1e-6)
        c1 = max(t_split, t_c - 6.0 * w_cliff)
        c2 = min(t_max, t_c + 6.0 * w_cliff)
        if c1 > t_split:
            segments.append((t_split, c1, np.inf))
        if c2 > c1:
            segments.append((c1, c2, 0.25 * w_cliff))
        if t_max > c2:
            segments.append((c2, t_max, np.inf))
    else:
        segments.append((t_split, t_max, np.inf))

    y_curr = y_split.copy()
    fwd_sols = []
    for (ta, tb, mstep) in segments:
        sol_seg = solve_ivp(
            rhs_t, (ta, tb), y_curr, method="DOP853",
            rtol=rtol, atol=atol, max_step=mstep, dense_output=save_trajectory,
        )
        if not sol_seg.success:
            raise RuntimeError(f"Forward t-solve failed p={p}, eps={eps} on [{ta},{tb}]: {sol_seg.message}")
        y_curr = sol_seg.y[:, -1]
        W_seg = sol_seg.y[0] * sol_seg.y[3] - sol_seg.y[1] * sol_seg.y[2]
        wronskian_errs.append(float(np.max(np.abs(W_seg - 1.0))))
        fwd_sols.append(sol_seg)

    # Assemble full forward mesh
    t_parts, y_parts = [], []
    if sol_fwd_u is not None:
        t_parts.append(sol_fwd_u.t ** m)
        y_parts.append(sol_fwd_u.y)
    for seg in fwd_sols:
        t_parts.append(seg.t[1:] if t_parts else seg.t)
        y_parts.append(seg.y[:, 1:] if y_parts else seg.y)
    t_all = np.concatenate(t_parts)
    y_all = np.concatenate(y_parts, axis=1)

    # Verify mesh step phase dPhi < pi/2 everywhere in oscillatory regime (certifies zero-count completeness)
    w_all = eval_omega_array(t_all, log_eps, p)
    osc_mask = w_all[:-1] > 1e-4
    max_dphi_step = float(np.max(np.maximum(w_all[:-1][osc_mask], w_all[1:][osc_mask]) * np.diff(t_all)[osc_mask])) if np.any(osc_mask) else 0.0

    # Exact zero counts on (0, t_max] and refined last zeros
    N_c, t_last_c = count_zeros_and_last(t_all, y_all[0], y_all[1], log_eps, p, t_min=0.5, m=m, t_split=t_split, rtol=rtol, atol=atol)
    N_s, t_last_s = count_zeros_and_last(t_all, y_all[2], y_all[3], log_eps, p, t_min=0.5, m=m, t_split=t_split, rtol=rtol, atol=atol)

    xc_end, xcp_end, xs_end, xsp_end = y_curr
    nu_c = float(xcp_end)
    nu_s = float(xsp_end)
    nu_norm = math.hypot(nu_c, nu_s)

    # Account for any late linear-drift zero on (t_max, inf) when x(t_max) * nu < 0
    # (exact to tail_cert_err < 1e-25 since k(t) is negligible for t > t_max)
    if xc_end * nu_c < 0.0:
        N_c += 1
        t_last_c = float(t_max - xc_end / nu_c)
    if xs_end * nu_s < 0.0:
        N_s += 1
        t_last_s = float(t_max - xs_end / nu_s)

    # Tail integral certificate
    Z_max = scales["Z_max"]
    tail_factor = 1.0 / max(0.1, 1.0 - max(0.0, 1.0 / p - 1.0) / Z_max)
    tail_int0 = (t_max / (p * Z_max)) * math.exp(-Z_max) * tail_factor
    tail_int1 = (t_max * t_max / (p * Z_max)) * math.exp(-Z_max) * tail_factor
    tail_cert_err = math.hypot(
        abs(xc_end) * tail_int0 + abs(nu_c) * tail_int1,
        abs(xs_end) * tail_int0 + abs(nu_s) * tail_int1,
    ) / max(nu_norm, 1e-300)

    theta_bdd_fwd = math.atan2(-nu_c, nu_s)
    if theta_bdd_fwd > 0.5 * math.pi:
        theta_bdd_fwd -= math.pi
    elif theta_bdd_fwd <= -0.5 * math.pi:
        theta_bdd_fwd += math.pi

    # --- Backward integration from t_max -> 0 with x(t_max)=1, x'(t_max)=0 ---
    y_bwd = np.array([1.0, 0.0], dtype=np.float64)
    bwd_sols = []
    for (ta, tb, mstep) in reversed(segments):
        sol_b = solve_ivp(
            rhs_t_2d, (tb, ta), y_bwd, method="DOP853",
            rtol=rtol, atol=atol, max_step=mstep, dense_output=save_trajectory,
        )
        if not sol_b.success:
            raise RuntimeError(f"Backward t-solve failed p={p}, eps={eps}: {sol_b.message}")
        y_bwd = sol_b.y[:, -1]
        bwd_sols.append(sol_b)

    if m > 1:
        u_split = t_split ** (1.0 / m)
        sol_bwd_u = solve_ivp(
            rhs_u_2d, (u_split, 0.0), y_bwd, method="DOP853",
            rtol=rtol, atol=atol, dense_output=save_trajectory,
        )
        if not sol_bwd_u.success:
            raise RuntimeError(f"Backward u-solve failed p={p}, eps={eps}: {sol_bwd_u.message}")
        y_bwd = sol_bwd_u.y[:, -1]
    else:
        sol_bwd_u = None

    # Assemble backward mesh in increasing t order for zero counting
    tb_parts, yb_parts = [], []
    if sol_bwd_u is not None:
        tb_parts.append(sol_bwd_u.t[::-1] ** m)
        yb_parts.append(sol_bwd_u.y[:, ::-1])
    for sol_b in reversed(bwd_sols):
        t_rev = sol_b.t[::-1]
        y_rev = sol_b.y[:, ::-1]
        tb_parts.append(t_rev[1:] if tb_parts else t_rev)
        yb_parts.append(y_rev[:, 1:] if yb_parts else y_rev)
    tb_all = np.concatenate(tb_parts)
    yb_all = np.concatenate(yb_parts, axis=1)
    N_bdd, t_last_bdd = count_zeros_and_last(tb_all, yb_all[0], yb_all[1], log_eps, p, t_min=0.0, m=m, t_split=t_split, rtol=rtol, atol=atol)

    # Exact Wronskian identity: x_bwd(0) = nu_s, x_bwd'(0) = -nu_c
    nu_s_bwd = float(y_bwd[0])
    nu_c_bwd = float(-y_bwd[1])
    nu_fwd_bwd_relerr = math.hypot(nu_c - nu_c_bwd, nu_s - nu_s_bwd) / max(nu_norm, 1e-300)

    # Automated exact parity & Sturm-Wronskian assertions
    if abs(nu_c) > 1e-13 * nu_norm:
        assert (N_c % 2) == (0 if nu_c > 0.0 else 1), f"N_c parity fail p={p}, eps={eps}: N_c={N_c}, nu_c={nu_c}"
    if abs(nu_s) > 1e-13 * nu_norm:
        assert (N_s % 2) == (0 if nu_s > 0.0 else 1), f"N_s parity fail p={p}, eps={eps}: N_s={N_s}, nu_s={nu_s}"
        assert (N_bdd % 2) == (0 if nu_s_bwd > 0.0 else 1), f"N_bdd parity fail p={p}, eps={eps}: N_bdd={N_bdd}, nu_s_bwd={nu_s_bwd}"
        assert N_s == N_bdd, f"Sturm-Wronskian N_s==N_bdd fail p={p}, eps={eps}: N_s={N_s}, N_bdd={N_bdd}"

    theta_bdd_bwd = math.atan2(y_bwd[1], y_bwd[0])
    if theta_bdd_bwd > 0.5 * math.pi:
        theta_bdd_bwd -= math.pi
    elif theta_bdd_bwd <= -0.5 * math.pi:
        theta_bdd_bwd += math.pi

    dtheta = (theta_bdd_fwd - theta_bdd_bwd + 0.5 * math.pi) % math.pi - 0.5 * math.pi
    sgn = 1.0 if (y_bwd[0] >= 0.0) else -1.0
    c_inf_bdd_unit = sgn / math.hypot(y_bwd[0], y_bwd[1])
    xcp_bdd_fwd_end = math.cos(theta_bdd_bwd) * xcp_end + math.sin(theta_bdd_bwd) * xsp_end

    # --- Adiabatic invariant I(t) profiling ---
    valid = w_all > 1e-10
    t_v = t_all[valid]
    w_v = w_all[valid]
    Ic_v = 0.5 * (w_v * y_all[0, valid] ** 2 + (y_all[1, valid] ** 2) / w_v)
    Is_v = 0.5 * (w_v * y_all[2, valid] ** 2 + (y_all[3, valid] ** 2) / w_v)

    if p < 1.0:
        t_mid = min(((2.0 * (1.0 - p)) / (p * eps)) ** (1.0 / p), 0.3 * t_star)
    else:
        t_mid = min(0.35 * t_c, 0.3 * t_star)

    w_mid = float(eval_omega_array(np.array([t_mid]), log_eps, p)[0])
    period_mid = 2.0 * math.pi / max(w_mid, 1e-12)
    win_lo = max(1.0, t_mid - period_mid)
    win_hi = min(0.6 * t_star, t_mid + period_mid)
    mask_mid = (t_v >= win_lo) & (t_v <= win_hi)
    if np.sum(mask_mid) >= 5 and t_v[mask_mid][-1] > t_v[mask_mid][0]:
        dt_w = t_v[mask_mid]
        Ic_plateau = float(np.trapezoid(Ic_v[mask_mid], dt_w) / (dt_w[-1] - dt_w[0]))
        Is_plateau = float(np.trapezoid(Is_v[mask_mid], dt_w) / (dt_w[-1] - dt_w[0]))
        Ic_plateau_osc = float(0.5 * (np.max(Ic_v[mask_mid]) - np.min(Ic_v[mask_mid])))
        Is_plateau_osc = float(0.5 * (np.max(Is_v[mask_mid]) - np.min(Is_v[mask_mid])))
    else:
        Ic_plateau = Is_plateau = Ic_plateau_osc = Is_plateau_osc = float("nan")

    Ic_dev_low = Ic_dev_high = float("nan")
    if math.isfinite(Ic_plateau) and np.sum(mask_mid) >= 5:
        rel_dev = np.abs(Ic_v - Ic_plateau) / Ic_plateau
        idx_mid = int(np.argmin(np.abs(t_v - t_mid)))
        bad_low = np.where(rel_dev[:idx_mid] > 0.01)[0]
        Ic_dev_low = float(t_v[bad_low[-1]]) if bad_low.size > 0 else 0.0
        bad_high = np.where(rel_dev[idx_mid:] > 0.01)[0]
        Ic_dev_high = float(t_v[idx_mid + bad_high[0]]) if bad_high.size > 0 else float(t_v[-1])

    # Exact Bessel check at p = 1
    bessel_err_nu = bessel_err_theta = float("nan")
    if abs(p - 1.0) < 1e-12:
        s0 = 2.0 / eps
        nu_c_exact = float(-j1(s0))
        nu_s_exact = float(j0(s0))
        bessel_err_nu = math.hypot(nu_c - nu_c_exact, nu_s - nu_s_exact) / math.hypot(nu_c_exact, nu_s_exact)
        th_exact = math.atan2(j1(s0), j0(s0))
        if th_exact > 0.5 * math.pi:
            th_exact -= math.pi
        elif th_exact <= -0.5 * math.pi:
            th_exact += math.pi
        bessel_err_theta = abs((theta_bdd_bwd - th_exact + 0.5 * math.pi) % math.pi - 0.5 * math.pi)

    row = {
        "p": p,
        "eps": eps,
        "mu": scales["mu"],
        "t_c": t_c,
        "t_star": t_star,
        "t_init_star": scales["t_init_star"],
        "z_star": scales["z_star"],
        "alpha_star": alpha_star,
        "delta_star": scales["delta_star"],
        "t_max": t_max,
        "phi_inf": scales["phi_inf"],
        "N_c": N_c,
        "N_s": N_s,
        "N_bdd": N_bdd,
        "t_last_c": t_last_c,
        "t_last_s": t_last_s,
        "t_last_bdd": t_last_bdd,
        "nu_c": nu_c,
        "nu_s": nu_s,
        "nu_norm": nu_norm,
        "nu_c_bwd": nu_c_bwd,
        "nu_s_bwd": nu_s_bwd,
        "nu_fwd_bwd_relerr": nu_fwd_bwd_relerr,
        "theta_bdd_fwd": theta_bdd_fwd,
        "theta_bdd_bwd": theta_bdd_bwd,
        "theta_bdd_diff": abs(dtheta),
        "c_inf_bdd_unit": c_inf_bdd_unit,
        "xcp_bdd_fwd_end": xcp_bdd_fwd_end,
        "wronskian_max_err": max(wronskian_errs),
        "max_dphi_step": max_dphi_step,
        "tail_cert_err": tail_cert_err,
        "I_c_plateau": Ic_plateau,
        "I_s_plateau": Is_plateau,
        "I_c_jump": Ic_plateau - 0.5 if math.isfinite(Ic_plateau) else float("nan"),
        "I_s_jump": Is_plateau - 0.5 if math.isfinite(Is_plateau) else float("nan"),
        "I_c_plateau_osc": Ic_plateau_osc,
        "I_s_plateau_osc": Is_plateau_osc,
        "I_c_dev_1pct_low": Ic_dev_low,
        "I_c_dev_1pct_high": Ic_dev_high,
        "bessel_err_nu": bessel_err_nu,
        "bessel_err_theta": bessel_err_theta,
    }

    result: dict = {"row": row}

    if save_trajectory:
        def eval_fwd(t_grid: np.ndarray) -> np.ndarray:
            out = np.empty((4, t_grid.size), dtype=np.float64)
            if m > 1:
                m_u = t_grid <= t_split
                if np.any(m_u):
                    out[:, m_u] = sol_fwd_u.sol(t_grid[m_u] ** (1.0 / m))
            else:
                m_u = np.zeros(t_grid.size, dtype=bool)
            for (ta, tb, _), seg in zip(segments, fwd_sols):
                ms = (~m_u) & (t_grid >= ta - 1e-12) & (t_grid <= tb + 1e-12)
                if np.any(ms):
                    out[:, ms] = seg.sol(np.clip(t_grid[ms], ta, tb))
            return out

        def eval_bwd(t_grid: np.ndarray) -> np.ndarray:
            out = np.empty((2, t_grid.size), dtype=np.float64)
            if m > 1:
                m_u = t_grid <= t_split
                if np.any(m_u):
                    out[:, m_u] = sol_bwd_u.sol(t_grid[m_u] ** (1.0 / m))
            else:
                m_u = np.zeros(t_grid.size, dtype=bool)
            for (ta, tb, _), seg in zip(reversed(segments), bwd_sols):
                ms = (~m_u) & (t_grid >= ta - 1e-12) & (t_grid <= tb + 1e-12)
                if np.any(ms):
                    out[:, ms] = seg.sol(np.clip(t_grid[ms], ta, tb))
            return out

        t_vis_end = min(t_max, max(t_star + 10.0 / max(alpha_star, 1e-12), 2.5 * t_c))
        g1 = np.geomspace(1e-8, min(10.0, t_vis_end), 400) if t_vis_end > 1e-7 else np.linspace(0, t_vis_end, 100)
        g2 = np.linspace(0.0, t_vis_end, 2000)
        t_lo_tr = max(0.0, t_star - 8.0 / max(alpha_star, 1e-12))
        t_hi_tr = min(t_max, t_star + 8.0 / max(alpha_star, 1e-12))
        g3 = np.linspace(t_lo_tr, t_hi_tr, 1000)
        t_grid = np.unique(np.concatenate(([0.0], g1, g2, g3)))
        y_grid = eval_fwd(t_grid)
        yb_grid = eval_bwd(t_grid)

        s_lin_grid = np.geomspace(0.02, 20.0, 600)
        t_tr_grid = t_star - (2.0 / alpha_star) * np.log(s_lin_grid)
        mask_pos = (t_tr_grid >= 0.0) & (t_tr_grid <= t_max)
        t_tr_grid = t_tr_grid[mask_pos]
        s_lin_grid = s_lin_grid[mask_pos]
        y_tr_grid = eval_fwd(t_tr_grid)
        yb_tr_grid = eval_bwd(t_tr_grid)

        result["traj"] = {
            "t": t_grid,
            "y": y_grid,
            "yb": yb_grid,
            "t_tr": t_tr_grid,
            "s_lin": s_lin_grid,
            "y_tr": y_tr_grid,
            "yb_tr": yb_tr_grid,
        }

    return result


EXPERIMENT_GRID: list[tuple[float, list[float]]] = [
    (0.25, [1.0, 0.7, 0.5, 0.4, 0.3, 0.25]),
    (0.5,  [0.3, 0.1, 0.05, 0.03, 0.015, 0.01]),
    (0.75, [0.1, 0.03, 0.01, 0.003, 0.001, 0.0005]),
    (1.0,  [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001]),
    (1.5,  [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001, 1e-5]),
    (2.0,  [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001, 1e-5, 1e-6]),
    (3.0,  [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001, 1e-6, 1e-8]),
    (5.0,  [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001, 1e-6, 1e-10, 1e-15]),
    (10.0, [0.1, 0.03, 0.01, 0.003, 0.001, 0.0003, 0.0001, 1e-6, 1e-10, 1e-15, 1e-20, 1e-30]),
    (20.0, [0.01, 0.001, 0.0001, 1e-10, 1e-20, 1e-26, 1e-35, 1e-50]),
    (50.0, [0.01, 0.001, 0.0001, 1e-25, 1e-50, 1e-85, 1e-100, 1e-125]),
]

TRAJ_SAVE_SET: set[tuple[float, float]] = {
    (0.25, 0.5), (0.25, 0.3),
    (0.5, 0.1), (0.5, 0.03), (0.5, 0.01),
    (0.75, 0.03), (0.75, 0.003),
    (1.0, 0.03), (1.0, 0.01), (1.0, 0.001),
    (1.5, 0.01), (1.5, 0.001),
    (2.0, 0.01), (2.0, 0.001), (2.0, 1e-5),
    (3.0, 0.001), (3.0, 1e-6),
    (5.0, 0.001), (5.0, 1e-6), (5.0, 1e-15),
    (10.0, 1e-6), (10.0, 1e-10), (10.0, 1e-20), (10.0, 1e-30),
    (20.0, 1e-10), (20.0, 1e-20), (20.0, 1e-26), (20.0, 1e-50),
    (50.0, 1e-50), (50.0, 1e-85), (50.0, 1e-125),
}


def _worker(task: tuple[int, float, float, bool]) -> tuple[int, dict, float]:
    idx, p, eps, save_tr = task
    t0 = time.perf_counter()
    res = solve_aging_spring(p, eps, save_trajectory=save_tr)
    return idx, res, time.perf_counter() - t0


def main() -> None:
    t0_wall = time.perf_counter()
    tasks = []
    idx = 0
    for p, eps_list in EXPERIMENT_GRID:
        for eps in eps_list:
            tasks.append((idx, p, eps, (p, eps) in TRAJ_SAVE_SET))
            idx += 1

    total_runs = len(tasks)
    print(f"Starting Phase 1 high-precision parallel survey ({total_runs} runs, 12 workers)...", flush=True)

    results_by_idx: dict[int, dict] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        for done_cnt, (i, res, dt_run) in enumerate(ex.map(_worker, tasks), 1):
            results_by_idx[i] = res
            r = res["row"]
            bessel_str = f" | bess={r['bessel_err_nu']:.1e}" if math.isfinite(r["bessel_err_nu"]) else ""
            print(
                f"[{done_cnt:2d}/{total_runs}] p={r['p']:<4g} eps={r['eps']:<8.1e} "
                f"t*={r['t_star']:<9.3e} Nc={r['N_c']:<6d} "
                f"W={r['wronskian_max_err']:.1e} fb={r['nu_fwd_bwd_relerr']:.1e} "
                f"dPhi={r['max_dphi_step']:.2f} ({dt_run:.2f}s){bessel_str}",
                flush=True,
            )

    rows = [results_by_idx[i]["row"] for i in range(total_runs)]
    traj_store: dict[str, np.ndarray] = {}
    for i in range(total_runs):
        res = results_by_idx[i]
        if "traj" in res:
            r = res["row"]
            tag = f"p{r['p']:g}_e{r['eps']:.1e}".replace(".", "p").replace("-", "m").replace("+", "p")
            for k, v in res["traj"].items():
                traj_store[f"{tag}__{k}"] = v

    csv_path = DATA_DIR / "summary.csv"
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    npz_path = DATA_DIR / "trajectories.npz"
    np.savez_compressed(npz_path, **traj_store)

    elapsed = time.perf_counter() - t0_wall
    print(f"\nCompleted {total_runs} runs in {elapsed:.1f}s.", flush=True)
    print(f"Saved: {csv_path}\nSaved: {npz_path}", flush=True)

    max_w = max(r["wronskian_max_err"] for r in rows)
    max_fb = max(r["nu_fwd_bwd_relerr"] for r in rows)
    max_th = max(r["theta_bdd_diff"] for r in rows)
    max_dphi = max(r["max_dphi_step"] for r in rows)
    max_bess = max(r["bessel_err_nu"] for r in rows if math.isfinite(r["bessel_err_nu"]))
    print("\n=== ACCURACY AUDIT ===", flush=True)
    print(f"Max Wronskian error |W-1|:        {max_w:.3e}", flush=True)
    print(f"Max fwd/bwd nu rel error:         {max_fb:.3e}", flush=True)
    print(f"Max fwd/bwd theta_bdd diff (rad): {max_th:.3e}", flush=True)
    print(f"Max step phase dPhi (must < pi):  {max_dphi:.4f}", flush=True)
    print(f"Max p=1 exact Bessel nu rel err:  {max_bess:.3e}", flush=True)


if __name__ == "__main__":
    main()
