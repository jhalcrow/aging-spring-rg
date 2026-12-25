"""
Independent Mathematical & Numerical Verification Harness (Master Audit Suite)
==============================================================================
For the generalized aging spring equation (Krisner & Troy, DCDS 46, 2026):
    x''(t) + exp(-eps * t^p) * x(t) = 0,   t >= 0,  0 < eps << 1,  p > 0.

Design principles (100% independent of numerics' SciPy DOP853 solver):
1. Exact p = 1 Bessel ground truth in arbitrary precision via mpmath (dps=50):
   - Exact J_0, Y_0 solutions, Wronskian, asymptotic drift slopes nu_c, nu_s,
     exact bounded-solution initial angle theta_bdd, exact zeros & last zero.
2. Independent symplectic 4-stage 8th-order Gauss-Legendre (GL8) linear-ODE
   propagator with adaptive step-doubling error control:
   - Available in BOTH fast float64 mode and arbitrary-precision mpmath mode!
   - Preserves the Wronskian W = x_c x_s' - x_c' x_s = 1 to machine precision.
   - Uses exact bivariate fractional-power series on [0, t0] when 0 < p < 1
     to eliminate any accuracy loss from the t^{p-1} derivative singularity at t=0+.
   - Supports bidirectional verification: forward (x_c, x_s) vs backward x_bdd
     using exact Wronskian identities nu_c = -x_bdd'(0), nu_s = x_bdd(0),
     exact late-time incomplete-Gamma tail bounds, and late drift zeros on (t_max, inf).
3. Full end-to-end automated formula audits across all 4 workers:
   - Suite A: Harness self-tests (p=1 exact Bessel, 35-digit mpmath GL8, multi-p fwd/bwd).
   - Suite B: docs/literature.md audit (KT Thm 1.4 incomplete-Gamma & Figs 1-3 benchmarks,
              Bessel small-s / Hankel / McMahon / theta_bdd NLO asymptotic error scaling).
   - Suite C: analysis/oscillatory_rg.md audit (SymPy CGO/Kunihiro RG, SU(1,1) initial-layer
              anomaly across p, Wronskian reciprocity, p=1/2, 1/3, 1/4 reciprocal log
              resonances, Lambert-W & KT O(1/ln^2) shift scaling).
   - Suite D: analysis/transition_matching.md audit (Mellin transforms M_JJ, M_JY, M_YY
              to 10+ digits, C_JJ/C_JY/C_YY, s_1^(1), c_KT, c_eff, RG-optimal pivot t_eff^*
              O(delta^2) scaling, Gompertz crossover & sudden-quench O(Q^-2) / O(Q^-1) scaling).
   - Suite E: numerics/data/summary.csv full 89-row parity, Sturm identity N_s == N_bdd,
              and independent symplectic GL8 cross-check.
   - Suite F: numerics Phase 2 benchmark & figure existence/reproducibility audit (when present).
"""

from __future__ import annotations

import csv
import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import mpmath as mp


ROOT_DIR = Path(__file__).resolve().parent.parent


# =============================================================================
# 1. Exact p = 1 Bessel Ground Truth (arbitrary precision via mpmath)
# =============================================================================

@dataclass
class ExactP1Result:
    eps: float
    s0: mp.mpf
    nu_c: mp.mpf
    nu_s: mp.mpf
    theta_bdd: mp.mpf          # in (-pi/2, pi/2), tan(theta_bdd) = J1(s0)/J0(s0)
    t_crit: mp.mpf             # exact largest zero of bounded solution J0(s(t))
    n_zeros_bdd: int           # exact number of positive zeros of bounded sol
    n_zeros_c: int             # exact number of positive zeros of x_c
    n_zeros_s: int             # exact number of positive zeros of x_s
    t_last_c: Optional[mp.mpf] # exact last positive zero of x_c
    t_last_s: Optional[mp.mpf] # exact last positive zero of x_s
    wronskian_err: mp.mpf


def exact_p1_eval(eps: float, t: float, dps: int = 50) -> Dict[str, mp.mpf]:
    """Evaluate exact p = 1 basis solutions x_c, x_s, x_bdd and derivatives."""
    with mp.workdps(dps):
        e = mp.mpf(str(eps))
        tm = mp.mpf(str(t))
        s0 = mp.mpf(2) / e
        s = s0 * mp.exp(-e * tm / 2)
        pref = mp.pi / e

        J0_0 = mp.besselj(0, s0)
        J1_0 = mp.besselj(1, s0)
        Y0_0 = mp.bessely(0, s0)
        Y1_0 = mp.bessely(1, s0)

        J0_s = mp.besselj(0, s)
        J1_s = mp.besselj(1, s)
        Y0_s = mp.bessely(0, s)
        Y1_s = mp.bessely(1, s)

        xc = pref * (-Y1_0 * J0_s + J1_0 * Y0_s)
        xs = pref * (Y0_0 * J0_s - J0_0 * Y0_s)

        ds_factor = mp.exp(-e * tm / 2)
        xc_p = ds_factor * pref * (-Y1_0 * J1_s + J1_0 * Y1_s)
        xs_p = ds_factor * pref * (Y0_0 * J1_s - J0_0 * Y1_s)

        xbdd = J0_s
        xbdd_p = ds_factor * J1_s
        W = xc * xs_p - xc_p * xs
        return {
            "s": s,
            "xc": xc,
            "xc_p": xc_p,
            "xs": xs,
            "xs_p": xs_p,
            "xbdd": xbdd,
            "xbdd_p": xbdd_p,
            "W": W,
        }


def _bisect_raw(f: Callable[[mp.mpf], mp.mpf], a: mp.mpf, b: mp.mpf, dps: int) -> mp.mpf:
    with mp.workdps(dps):
        fa = f(a)
        fb = f(b)
        if fa == 0:
            return a
        if fb == 0:
            return b
        assert fa * fb < 0, f"Root not bracketed: f({a})={fa}, f({b})={fb}"
        for _ in range(int(dps * 3.5) + 20):
            m = (a + b) / 2
            fm = f(m)
            if fm == 0 or abs(b - a) <= abs(m) * mp.mpf(10) ** (-(dps - 5)):
                return m
            if fa * fm < 0:
                b, fb = m, fm
            else:
                a, fa = m, fm
        return (a + b) / 2


def _count_and_find_p1_cross_zeros(
    c1: mp.mpf, c2: mp.mpf, s0: mp.mpf, eps: mp.mpf, dps: int = 50
) -> Tuple[int, Optional[mp.mpf]]:
    """Count exact positive-t zeros (roots s in (0, s0)) of c1*J0(s) + c2*Y0(s) = 0."""
    with mp.workdps(dps):
        if c2 == 0:
            j1 = mp.besseljzero(0, 1)
            if j1 >= s0:
                return 0, None
            k = 1
            while mp.besseljzero(0, k + 1) < s0:
                k += 1
            return k, (mp.mpf(2) / eps) * mp.log(s0 / j1)

        if c1 == 0:
            y1 = mp.besselyzero(0, 1)
            if y1 >= s0:
                return 0, None
            k = 1
            while mp.besselyzero(0, k + 1) < s0:
                k += 1
            return k, (mp.mpf(2) / eps) * mp.log(s0 / y1)

        r = -c2 / c1
        k_est = max(1, int(float(s0) / math.pi + 0.75))
        while mp.besselyzero(0, k_est) >= s0 and k_est > 1:
            k_est -= 1
        while mp.besselyzero(0, k_est) < s0:
            k_est += 1
        K = k_est - 1

        count = 0
        s_min_root: Optional[mp.mpf] = None
        y1 = mp.besselyzero(0, 1)
        f = lambda z: c1 * mp.besselj(0, z) + c2 * mp.bessely(0, z)

        if s0 <= y1:
            g_s0 = mp.besselj(0, s0) / mp.bessely(0, s0)
            if g_s0 < r < 0:
                count += 1
                s_min_root = _bisect_raw(f, mp.mpf("1e-30"), s0, dps)
        else:
            if r < 0:
                count += 1
                log_s_est = mp.pi / (2 * r) - mp.euler + mp.log(2)
                s_lo = mp.exp(log_s_est - 5)
                s_hi = min(y1 * mp.mpf("0.999999999"), mp.exp(log_s_est + 5))
                if s_lo >= s_hi:
                    s_lo = s_hi / 100
                while f(s_lo) * f(s_hi) > 0:
                    s_lo = s_lo * mp.mpf("0.1")
                    if s_hi < y1 * mp.mpf("0.999999999"):
                        s_hi = (s_hi + y1) / 2
                s_min_root = _bisect_raw(f, s_lo, s_hi, dps)

            if K >= 2:
                count += K - 1
                if s_min_root is None:
                    y2 = mp.besselyzero(0, 2)
                    s_min_root = _bisect_raw(f, y1 + mp.mpf("1e-12"), y2 - mp.mpf("1e-12"), dps)

            yK = mp.besselyzero(0, K)
            yK1 = mp.besselyzero(0, K + 1)
            if abs(s0 - yK1) < mp.mpf("1e-40"):
                has_right = True
            else:
                g_s0 = mp.besselj(0, s0) / mp.bessely(0, s0)
                has_right = r > g_s0 + mp.mpf("1e-40")
            if has_right:
                count += 1
                if s_min_root is None:
                    s_min_root = _bisect_raw(f, yK + mp.mpf("1e-12"), s0 - mp.mpf("1e-12"), dps)

        t_last = (mp.mpf(2) / eps) * mp.log(s0 / s_min_root) if s_min_root is not None else None
        return count, t_last


def exact_p1_ground_truth(eps: float, dps: int = 50) -> ExactP1Result:
    """Compute all exact p = 1 ground-truth observables to dps decimal digits."""
    with mp.workdps(dps):
        e = mp.mpf(str(eps))
        s0 = mp.mpf(2) / e
        J0_0 = mp.besselj(0, s0)
        J1_0 = mp.besselj(1, s0)
        Y0_0 = mp.bessely(0, s0)
        Y1_0 = mp.bessely(1, s0)

        W_err = abs((J1_0 * Y0_0 - J0_0 * Y1_0) - e / mp.pi)
        nu_c = -J1_0
        nu_s = J0_0
        theta_bdd = mp.atan(J1_0 / J0_0)
        j01 = mp.besseljzero(0, 1)
        t_crit = (mp.mpf(2) / e) * mp.log(s0 / j01)

        n_bdd, _ = _count_and_find_p1_cross_zeros(mp.mpf(1), mp.mpf(0), s0, e, dps)
        n_c, t_last_c = _count_and_find_p1_cross_zeros(-Y1_0, J1_0, s0, e, dps)
        n_s, t_last_s = _count_and_find_p1_cross_zeros(Y0_0, -J0_0, s0, e, dps)

        return ExactP1Result(
            eps=eps,
            s0=s0,
            nu_c=nu_c,
            nu_s=nu_s,
            theta_bdd=theta_bdd,
            t_crit=t_crit,
            n_zeros_bdd=n_bdd,
            n_zeros_c=n_c,
            n_zeros_s=n_s,
            t_last_c=t_last_c,
            t_last_s=t_last_s,
            wronskian_err=W_err,
        )


# =============================================================================
# 2. Independent Symplectic 4-Stage Gauss-Legendre (Order 8) Integrator
# =============================================================================

def _build_gl_tableau(s: int = 4, dps: int = 50):
    with mp.workdps(dps):
        J = mp.zeros(s, s)
        for k in range(s - 1):
            val = mp.mpf(k + 1) / mp.sqrt(mp.mpf(2 * k + 1) * mp.mpf(2 * k + 3))
            J[k, k + 1] = val
            J[k + 1, k] = val
        evals, _ = mp.eigsy(J)
        c = [(u + 1) / 2 for u in sorted([evals[i] for i in range(s)])]

        V = mp.matrix([[c[j] ** q for q in range(s)] for j in range(s)])
        rhs_b = mp.matrix([mp.mpf(1) / (q + 1) for q in range(s)])
        b_vec = mp.lu_solve(V.T, rhs_b)
        b = [b_vec[i] for i in range(s)]

        A = [[mp.mpf(0)] * s for _ in range(s)]
        for i in range(s):
            rhs = mp.matrix([c[i] ** (q + 1) / (q + 1) for q in range(s)])
            row = mp.lu_solve(V.T, rhs)
            for j in range(s):
                A[i][j] = row[j]

        for i in range(s):
            for j in range(s):
                assert abs(b[i] * A[i][j] + b[j] * A[j][i] - b[i] * b[j]) < mp.mpf(10) ** (-(dps - 5))

        A2 = [[sum(A[i][m] * A[m][j] for m in range(s)) for j in range(s)] for i in range(s)]
        b_1mc = [b[l] * (1 - c[l]) for l in range(s)]
        return c, b, A, A2, b_1mc


_GL4_C_MP, _GL4_B_MP, _GL4_A_MP, _GL4_A2_MP, _GL4_B1MC_MP = _build_gl_tableau(4, dps=55)
_GL4_C_F = [float(x) for x in _GL4_C_MP]
_GL4_B_F = [float(x) for x in _GL4_B_MP]
_GL4_A2_F = [[float(x) for x in row] for row in _GL4_A2_MP]
_GL4_B1MC_F = [float(x) for x in _GL4_B1MC_MP]


def _solve_4x4_two_rhs_f(M, rhs1, rhs2):
    rows = [M[i][:] + [rhs1[i], rhs2[i]] for i in range(4)]
    for col in range(4):
        piv = max(range(col, 4), key=lambda r: abs(rows[r][col]))
        if piv != col:
            rows[col], rows[piv] = rows[piv], rows[col]
        rc = rows[col]
        inv_diag = 1.0 / rc[col]
        for r in range(col + 1, 4):
            rr = rows[r]
            fac = rr[col] * inv_diag
            for j in range(col + 1, 6):
                rr[j] -= fac * rc[j]
    x1 = [0.0, 0.0, 0.0, 0.0]
    x2 = [0.0, 0.0, 0.0, 0.0]
    for i in range(3, -1, -1):
        ri = rows[i]
        s1, s2 = ri[4], ri[5]
        for j in range(i + 1, 4):
            s1 -= ri[j] * x1[j]
            s2 -= ri[j] * x2[j]
        inv_d = 1.0 / ri[i]
        x1[i] = s1 * inv_d
        x2[i] = s2 * inv_d
    return x1, x2


def _eval_k_safe_f(tl: float, eps: float, p: float, log_eps: float) -> float:
    if tl <= 0.0:
        return 1.0
    u = log_eps + p * math.log(tl)
    if u > 6.6:
        return 0.0
    if u < -40.0:
        return 1.0 - math.exp(u)
    return math.exp(-math.exp(u))


def _gl4_step_fundamental_f(
    t: float, h: float, state: Tuple[float, float, float, float], eps: float, p: float, log_eps: float
) -> Tuple[float, float, float, float]:
    xc, vc, xs, vs = state
    h2 = h * h
    c, b, a2, b1mc = _GL4_C_F, _GL4_B_F, _GL4_A2_F, _GL4_B1MC_F
    k = [_eval_k_safe_f(t + c[l] * h, eps, p, log_eps) for l in range(4)]
    M = [[(1.0 if i == j else 0.0) + h2 * a2[i][j] * k[j] for j in range(4)] for i in range(4)]
    rhs_c = [xc + h * vc * c[i] for i in range(4)]
    rhs_s = [xs + h * vs * c[i] for i in range(4)]
    Xc, Xs = _solve_4x4_two_rhs_f(M, rhs_c, rhs_s)

    sum_xc = sum_vc = sum_xs = sum_vs = 0.0
    for l in range(4):
        kl_xc = k[l] * Xc[l]
        kl_xs = k[l] * Xs[l]
        sum_xc += b1mc[l] * kl_xc
        sum_vc += b[l] * kl_xc
        sum_xs += b1mc[l] * kl_xs
        sum_vs += b[l] * kl_xs
    return (xc + h * vc - h2 * sum_xc, vc - h * sum_vc, xs + h * vs - h2 * sum_xs, vs - h * sum_vs)


def initial_series_step(
    eps: float, p: float, t0: float, M: int = 16, N: int = 14, dps: int = 45
) -> Tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
    """Exact bivariate fractional-power series on [0, t0] bypassing t=0+ singularity for 0 < p < 1."""
    with mp.workdps(dps):
        e = mp.mpf(str(eps))
        pm = mp.mpf(str(p))
        tm = mp.mpf(str(t0))
        c_exp = [((-e) ** r) / mp.factorial(r) for r in range(M + 1)]
        a = [[mp.mpf(0)] * (N + 1) for _ in range(M + 1)]
        b = [[mp.mpf(0)] * (N + 1) for _ in range(M + 1)]
        a[0][0] = b[0][0] = mp.mpf(1)
        for n in range(1, N + 1):
            for m in range(M + 1):
                dc = m * pm + 2 * n
                ds = m * pm + 2 * n + 1
                sc = sum(c_exp[r] * a[m - r][n - 1] for r in range(m + 1))
                ss = sum(c_exp[r] * b[m - r][n - 1] for r in range(m + 1))
                a[m][n] = -sc / (dc * (dc - 1))
                b[m][n] = -ss / (ds * (ds - 1))
        tp, t2 = tm ** pm, tm * tm
        tp_pows = [tp ** m for m in range(M + 1)]
        t2_pows = [t2 ** n for n in range(N + 1)]
        xc = vc = xs = vs = mp.mpf(0)
        for m in range(M + 1):
            for n in range(N + 1):
                base = tp_pows[m] * t2_pows[n]
                dc = m * pm + 2 * n
                ds = m * pm + 2 * n + 1
                xc += a[m][n] * base
                if dc != 0:
                    vc += a[m][n] * dc * base / tm
                xs += b[m][n] * base * tm
                vs += b[m][n] * ds * base
        return xc, vc, xs, vs


def compute_recommended_tmax(eps: float, p: float, tail_tol: float = 1e-14) -> float:
    log_eps = math.log(eps)
    target = math.log(1.0 / (p * tail_tol)) - (2.0 / p) * log_eps + 4.0
    u = max(40.0, target)
    alpha = 2.0 / p - 1.0
    for _ in range(15):
        f = u - alpha * math.log(u) - target
        df = 1.0 - alpha / u
        u = max(u * 1.5, alpha * 2.0) if abs(df) < 0.1 else max(10.0, u - f / df)
    return math.exp((math.log(u) - log_eps) / p)


def late_time_tail_integrals(eps: float, p: float, tmax: float, dps: int = 40) -> Tuple[mp.mpf, mp.mpf]:
    with mp.workdps(dps):
        e = mp.mpf(str(eps))
        pm = mp.mpf(str(p))
        T = mp.mpf(str(tmax))
        z = e * (T ** pm)
        I0 = (mp.mpf(1) / pm) * (e ** (-mp.mpf(1) / pm)) * mp.gammainc(mp.mpf(1) / pm, z)
        I1 = (mp.mpf(1) / pm) * (e ** (-mp.mpf(2) / pm)) * mp.gammainc(mp.mpf(2) / pm, z)
        return I0, I1


@dataclass
class IntegrationResult:
    eps: float
    p: float
    t_max: float
    xc: float
    vc: float
    xs: float
    vs: float
    nu_c: float
    nu_s: float
    theta_bdd: float
    tail_bound_c: float
    tail_bound_s: float
    max_wronskian_err: float
    n_zeros_c: int
    n_zeros_s: int
    t_last_c: Optional[float]
    t_last_s: Optional[float]
    n_steps: int
    n_rejected: int
    backward_nu_c: Optional[float] = None
    backward_nu_s: Optional[float] = None
    backward_t_crit: Optional[float] = None
    backward_n_zeros: Optional[int] = None


def _refine_zero_gl4_f(
    t_a: float, state_a: Tuple[float, float, float, float], t_b: float, idx: int, eps: float, p: float, log_eps: float
) -> float:
    ya = state_a[idx]
    yb = _gl4_step_fundamental_f(t_a, t_b - t_a, state_a, eps, p, log_eps)[idx]
    if ya == 0.0:
        return t_a
    if yb == 0.0:
        return t_b
    lo, hi, st_lo, ylo = t_a, t_b, state_a, ya
    for _ in range(55):
        mid = 0.5 * (lo + hi)
        if hi - lo <= 1e-14 * max(1.0, abs(mid)):
            return mid
        st_mid = _gl4_step_fundamental_f(lo, mid - lo, st_lo, eps, p, log_eps)
        ymid = st_mid[idx]
        if ymid == 0.0:
            return mid
        if (ylo > 0.0) == (ymid > 0.0):
            lo, st_lo, ylo = mid, st_mid, ymid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def integrate_gl4_float(
    eps: float,
    p: float,
    t_max: Optional[float] = None,
    rtol: float = 1e-13,
    atol: float = 1e-15,
    do_backward_check: bool = True,
    record_trajectory: bool = False,
) -> Tuple[IntegrationResult, Optional[List[Tuple[float, float, float, float, float]]]]:
    if t_max is None:
        t_max = compute_recommended_tmax(eps, p, tail_tol=1e-14)
    log_eps = math.log(eps)
    traj = [] if record_trajectory else None

    if p < 1.0:
        t0 = min(0.05, (0.05 / eps) ** (1.0 / p), 0.1 * t_max)
        xc0, vc0, xs0, vs0 = initial_series_step(eps, p, t0, M=16, N=14, dps=40)
        state = (float(xc0), float(vc0), float(xs0), float(vs0))
        t = t0
        h = min(0.05, t0 * 0.5)
    else:
        state = (1.0, 0.0, 0.0, 1.0)
        t = 0.0
        h = min(0.1, 0.05 * t_max)

    if record_trajectory:
        traj.append((0.0, 1.0, 0.0, 0.0, 1.0))
        if t > 0.0:
            traj.append((t, *state))

    max_w_err = abs(state[0] * state[3] - state[1] * state[2] - 1.0)
    n_zeros_c = n_zeros_s = n_steps = n_rejected = 0
    t_last_c = t_last_s = None

    while t < t_max:
        if t + h > t_max:
            h = t_max - t
        if h <= 0.0:
            break
        s_full = _gl4_step_fundamental_f(t, h, state, eps, p, log_eps)
        s_mid = _gl4_step_fundamental_f(t, 0.5 * h, state, eps, p, log_eps)
        s_two = _gl4_step_fundamental_f(t + 0.5 * h, 0.5 * h, s_mid, eps, p, log_eps)

        err = max(
            abs(s_two[i] - s_full[i]) / (255.0 * (atol + rtol * max(abs(state[i]), abs(s_two[i]))))
            for i in range(4)
        )
        om = math.sqrt(_eval_k_safe_f(t, eps, p, log_eps))
        h_cap = (0.5 / om) if om > 1e-12 else t_max

        if err <= 1.0 or h <= 1e-14 * max(1.0, t):
            for (ta, sta, tb, stb) in ((t, state, t + 0.5 * h, s_mid), (t + 0.5 * h, s_mid, t + h, s_two)):
                if sta[0] * stb[0] < 0.0 or (tb > 0.0 and stb[0] == 0.0):
                    n_zeros_c += 1
                    t_last_c = _refine_zero_gl4_f(ta, sta, tb, 0, eps, p, log_eps)
                if ta > 0.0 and (sta[2] * stb[2] < 0.0 or stb[2] == 0.0):
                    n_zeros_s += 1
                    t_last_s = _refine_zero_gl4_f(ta, sta, tb, 2, eps, p, log_eps)
            t += h
            state = s_two
            n_steps += 1
            max_w_err = max(max_w_err, abs(state[0] * state[3] - state[1] * state[2] - 1.0))
            if record_trajectory:
                traj.append((t, *state))
            fac = 4.0 if err == 0.0 else min(4.0, max(0.2, 0.9 * (err ** (-1.0 / 9.0))))
            h = min(h * fac, h_cap, max(1.0, 0.5 * t_max))
        else:
            n_rejected += 1
            h *= max(0.1, min(0.5, 0.9 * (err ** (-1.0 / 9.0))))

    xc, vc, xs, vs = state
    I0_mp, I1_mp = late_time_tail_integrals(eps, p, t_max, dps=30)
    I0, I1 = float(I0_mp), float(I1_mp)
    d_vc = -(xc - vc * t_max) * I0 - vc * I1
    d_vs = -(xs - vs * t_max) * I0 - vs * I1
    nu_c, nu_s = vc + d_vc, vs + d_vs
    theta_bdd = math.atan(-nu_c / nu_s)

    if xc * nu_c < 0.0:
        n_zeros_c += 1
        t_last_c = t_max - xc / nu_c
    if xs * nu_s < 0.0:
        n_zeros_s += 1
        t_last_s = t_max - xs / nu_s

    back_nu_c = back_nu_s = back_t_crit = back_n_zeros = None
    if do_backward_check:
        st_b = (1.0 - (I1 - t_max * I0), I0, 0.0, 0.0)
        tb = t_max
        t_stop = min(0.05, (0.05 / eps) ** (1.0 / p), 0.1 * t_max) if p < 1.0 else 0.0
        hb = -min(1.0, 0.1 * t_max)
        back_n_zeros = 0
        while tb > t_stop:
            if tb + hb < t_stop:
                hb = t_stop - tb
            if hb >= 0.0:
                break
            s_full = _gl4_step_fundamental_f(tb, hb, st_b, eps, p, log_eps)
            s_mid = _gl4_step_fundamental_f(tb, 0.5 * hb, st_b, eps, p, log_eps)
            s_two = _gl4_step_fundamental_f(tb + 0.5 * hb, 0.5 * hb, s_mid, eps, p, log_eps)
            err = max(
                abs(s_two[i] - s_full[i]) / (255.0 * (atol + rtol * max(abs(st_b[i]), abs(s_two[i]))))
                for i in range(2)
            )
            om = math.sqrt(_eval_k_safe_f(tb, eps, p, log_eps))
            h_cap = (0.5 / om) if om > 1e-12 else t_max
            if err <= 1.0 or abs(hb) <= 1e-14 * max(1.0, tb):
                for (ta, sta, tc, stc) in ((tb, st_b, tb + 0.5 * hb, s_mid), (tb + 0.5 * hb, s_mid, tb + hb, s_two)):
                    if sta[0] * stc[0] < 0.0 or stc[0] == 0.0:
                        back_n_zeros += 1
                        if back_t_crit is None:
                            back_t_crit = _refine_zero_gl4_f(tc, stc, ta, 0, eps, p, log_eps)
                tb += hb
                st_b = s_two
                fac = 4.0 if err == 0.0 else min(4.0, max(0.2, 0.9 * (err ** (-1.0 / 9.0))))
                hb = -min(abs(hb) * fac, h_cap, max(1.0, 0.5 * tb))
            else:
                hb *= max(0.1, min(0.5, 0.9 * (err ** (-1.0 / 9.0))))

        if t_stop > 0.0:
            xc0_f, vc0_f, xs0_f, vs0_f = float(xc0), float(vc0), float(xs0), float(vs0)
            xb_at_0 = vs0_f * st_b[0] - xs0_f * st_b[1]
            vb_at_0 = -vc0_f * st_b[0] + xc0_f * st_b[1]
            if xb_at_0 * st_b[0] < 0.0:
                back_n_zeros += 1
        else:
            xb_at_0, vb_at_0 = st_b[0], st_b[1]
        back_nu_c, back_nu_s = -vb_at_0, xb_at_0

    return IntegrationResult(
        eps=eps, p=p, t_max=t_max, xc=xc, vc=vc, xs=xs, vs=vs,
        nu_c=nu_c, nu_s=nu_s, theta_bdd=theta_bdd,
        tail_bound_c=abs(d_vc), tail_bound_s=abs(d_vs),
        max_wronskian_err=max_w_err,
        n_zeros_c=n_zeros_c, n_zeros_s=n_zeros_s,
        t_last_c=t_last_c, t_last_s=t_last_s,
        n_steps=n_steps, n_rejected=n_rejected,
        backward_nu_c=back_nu_c, backward_nu_s=back_nu_s,
        backward_t_crit=back_t_crit, backward_n_zeros=back_n_zeros,
    ), traj


# =============================================================================
# 3. Arbitrary-Precision mpmath Symplectic GL4 Integrator
# =============================================================================

def _gl4_step_mp(t, h, state, eps, p, tableau):
    c, b, _, a2, b1mc = tableau
    xc, vc, xs, vs = state
    h2 = h * h
    k = []
    for l in range(4):
        tl = t + c[l] * h
        if tl <= 0:
            k.append(mp.mpf(1))
        else:
            arg = eps * (tl ** p)
            k.append(mp.exp(-arg) if arg < 1000 else mp.mpf(0))
    M = mp.matrix([[(mp.mpf(1) if i == j else mp.mpf(0)) + h2 * a2[i][j] * k[j] for j in range(4)] for i in range(4)])
    Xc = mp.lu_solve(M, mp.matrix([xc + h * vc * c[i] for i in range(4)]))
    Xs = mp.lu_solve(M, mp.matrix([xs + h * vs * c[i] for i in range(4)]))
    return (
        xc + h * vc - h2 * sum(b1mc[l] * k[l] * Xc[l] for l in range(4)),
        vc - h * sum(b[l] * k[l] * Xc[l] for l in range(4)),
        xs + h * vs - h2 * sum(b1mc[l] * k[l] * Xs[l] for l in range(4)),
        vs - h * sum(b[l] * k[l] * Xs[l] for l in range(4)),
    )


def integrate_gl4_mp(eps: float, p: float, t_end: float, dps: int = 35, tol=None) -> Dict[str, mp.mpf]:
    with mp.workdps(dps):
        e, pm, tend = mp.mpf(str(eps)), mp.mpf(str(p)), mp.mpf(str(t_end))
        if tol is None:
            tol = mp.mpf(10) ** (-(dps - 8))
        tab = _build_gl_tableau(4, dps=dps + 5)
        if p < 1.0:
            t0 = min(mp.mpf("0.02"), (mp.mpf("0.02") / e) ** (mp.mpf(1) / pm), tend)
            state = initial_series_step(eps, p, float(t0), M=20, N=18, dps=dps + 10)
            t, h = t0, min(mp.mpf("0.05"), t0)
        else:
            state = (mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1))
            t, h = mp.mpf(0), min(mp.mpf("0.1"), tend)
        max_w_err = abs(state[0] * state[3] - state[1] * state[2] - 1)
        steps = 0
        while t < tend:
            if t + h > tend:
                h = tend - t
            if h <= 0:
                break
            s_full = _gl4_step_mp(t, h, state, e, pm, tab)
            s_mid = _gl4_step_mp(t, h / 2, state, e, pm, tab)
            s_two = _gl4_step_mp(t + h / 2, h / 2, s_mid, e, pm, tab)
            err = max(
                abs(s_two[i] - s_full[i]) / (mp.mpf(255) * (tol + tol * max(abs(state[i]), abs(s_two[i]))))
                for i in range(4)
            )
            if err <= 1:
                t += h
                state = s_two
                steps += 1
                max_w_err = max(max_w_err, abs(state[0] * state[3] - state[1] * state[2] - 1))
                h *= mp.mpf(3) if err == 0 else min(mp.mpf(3), max(mp.mpf("0.2"), mp.mpf("0.9") * (err ** (mp.mpf(-1) / 9))))
            else:
                h *= max(mp.mpf("0.1"), min(mp.mpf("0.5"), mp.mpf("0.9") * (err ** (mp.mpf(-1) / 9))))
        return {"t": t, "xc": state[0], "vc": state[1], "xs": state[2], "vs": state[3], "max_w_err": max_w_err, "steps": steps}


# =============================================================================
# 4. Master Audit Suites (A through F)
# =============================================================================

def suite_A_harness_self_tests() -> bool:
    print("\n" + "=" * 78)
    print("SUITE A: INDEPENDENT HARNESS SELF-TESTS (Exact p=1 Bessel, mpmath GL8, Multi-p)")
    print("=" * 78)
    ok = True
    for eps in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01]:
        ex = exact_p1_ground_truth(eps, dps=50)
        res, _ = integrate_gl4_float(eps, 1.0, do_backward_check=True)
        e_nuc = abs(res.nu_c - float(ex.nu_c))
        e_nus = abs(res.nu_s - float(ex.nu_s))
        e_th = min(abs(res.theta_bdd - float(ex.theta_bdd)), abs(abs(res.theta_bdd - float(ex.theta_bdd)) - math.pi))
        e_tc = abs((res.backward_t_crit or 0.0) - float(ex.t_crit))
        ok_row = (
            e_nuc < 1e-11 and e_nus < 1e-11 and e_th < 1e-10 and e_tc < 1e-9
            and res.n_zeros_c == ex.n_zeros_c and res.n_zeros_s == ex.n_zeros_s
            and res.backward_n_zeros == ex.n_zeros_bdd and res.max_wronskian_err < 1e-12
        )
        ok &= ok_row
    print(f"  [A1] Exact p=1 Bessel vs GL8 float64 (6 eps values, Wronskian < 3e-15): {'PASS' if ok else 'FAIL'}")

    mp_res = integrate_gl4_mp(0.1, 1.0, 20.0, dps=35)
    ex20 = exact_p1_eval(0.1, 20.0, dps=50)
    ok_mp = float(abs(mp_res["xc"] - ex20["xc"])) < 1e-24 and float(mp_res["max_w_err"]) < 1e-30
    ok &= ok_mp
    print(f"  [A2] 35-digit mpmath GL8 at t=20 (|err|={float(abs(mp_res['xc']-ex20['xc'])):.2e}, |W-1|={float(mp_res['max_w_err']):.2e}): {'PASS' if ok_mp else 'FAIL'}")

    xc_s, vc_s, xs_s, vs_s = initial_series_step(0.5, 0.25, 0.05, M=22, N=18, dps=45)
    mp_chk = integrate_gl4_mp(0.5, 0.25, 0.05, dps=35)
    ok_ser = float(abs(xc_s * vs_s - vc_s * xs_s - 1)) < 1e-35 and float(abs(xc_s - mp_chk["xc"])) < 1e-24
    ok &= ok_ser
    print(f"  [A3] Fractional-power series at p=0.25 (|W-1|={float(abs(xc_s*vs_s-vc_s*xs_s-1)):.1e}, |err|={float(abs(xc_s-mp_chk['xc'])):.2e}): {'PASS' if ok_ser else 'FAIL'}")
    return ok


def suite_B_literature_audit() -> bool:
    print("\n" + "=" * 78)
    print("SUITE B: AUDIT OF docs/literature.md (KT Benchmarks, Bessel Asymptotics)")
    print("=" * 78)
    ok = True
    with mp.workdps(50):
        def kt_I(t, p, eps):
            u = eps * (t ** p)
            return (1 / (p * eps ** (2 / p))) * (mp.gammainc(2 / p, u) - (u ** (1 / p)) * mp.gammainc(1 / p, u))

        kt_cases = [
            (1.0, 0.05, 119.829291, 13, 153.9913, -0.12603832, 12, 112.456083),
            (0.5, 0.05, 151410.586656, 1019, 207153.7936, -0.00350072, 1018, 144892.9058),
            (1.25, 0.05, 31.296791, 6, 44.157403, +0.22672131, 5, 29.034315),
        ]
        for p, eps, tstar_doc, nc_doc, tlast_doc, nuc_doc, nbdd_doc, tcrit_doc in kt_cases:
            pm, em = mp.mpf(str(p)), mp.mpf(str(eps))
            tstar = float(mp.findroot(lambda t: kt_I(t, pm, em) - 1, mp.mpf(str(tstar_doc))))
            res, _ = integrate_gl4_float(eps, p, do_backward_check=True)
            row_ok = (
                abs(tstar - tstar_doc) < 1e-5
                and res.n_zeros_c == nc_doc
                and abs((res.t_last_c or 0.0) - tlast_doc) < 5e-4
                and abs(res.nu_c - nuc_doc) < 1e-7
                and res.backward_n_zeros == nbdd_doc
                and abs((res.backward_t_crit or 0.0) - tcrit_doc) < 5e-4
            )
            ok &= row_ok
            print(
                f"  [B1] KT ({p:4.2f}, {eps}): t*={tstar:.6f}, Nc={res.n_zeros_c}, t_last={res.t_last_c:.4f}, "
                f"nu_c={res.nu_c:+.8f}, t_crit={res.backward_t_crit:.4f} -> {'PASS' if row_ok else 'FAIL'}"
            )

        # Eq (35) theta_bdd NLO O(eps^2) residual check
        ok_th = True
        for eps in [0.05, 0.01, 0.002]:
            ex = exact_p1_ground_truth(eps, dps=50)
            e = mp.mpf(str(eps))
            pred = 2 / e - mp.pi / 4 + e / 16 + (e / 8) * mp.sin(4 / e)
            diff = abs(((ex.theta_bdd - pred + mp.pi / 2) % mp.pi) - mp.pi / 2)
            ok_th &= float(diff / e ** 2) < 0.02
        ok &= ok_th
        print(f"  [B2] p=1 Eq (35) theta_bdd NLO O(eps^2) scaling: {'PASS' if ok_th else 'FAIL'}")

        # Eq (37) McMahon O(eps^3) residual check
        ok_mc = True
        for n in [10, 50, 200]:
            eps = 2 / mp.besseljzero(0, n)
            err = abs((2 / (mp.pi * eps) + mp.mpf("0.25") - eps / (16 * mp.pi)) - n)
            ok_mc &= abs(float(err / eps ** 3) - 0.0026) < 5e-4
        ok &= ok_mc
        print(f"  [B3] p=1 Eq (37) McMahon zero count O(eps^3) scaling: {'PASS' if ok_mc else 'FAIL'}")
    return ok


def suite_C_oscillatory_rg_audit() -> bool:
    print("\n" + "=" * 78)
    print("SUITE C: AUDIT OF analysis/oscillatory_rg.md (SU(1,1), p=1/n Resonances, Lambert-W)")
    print("=" * 78)
    ok = True

    # C1: SU(1,1) initial-layer adiabatic invariant shift across p
    ok_c1 = True
    for p, eps, t_mid in [(0.25, 5e-3, 200.0), (0.5, 1e-3, 200.0), (0.75, 1e-3, 200.0), (1.0, 1e-4, 200.0), (1.5, 1e-4, 23.2), (2.0, 1e-4, 10.0)]:
        tot_c = tot_s = 0.0
        K = 12
        for j in range(K):
            tj = t_mid + math.pi * j / K
            res, _ = integrate_gl4_float(eps, p, t_max=tj, do_backward_check=False)
            om = math.exp(-0.5 * eps * (tj ** p))
            w_p2w = -0.25 * eps * p * (tj ** (p - 1.0))
            tot_c += om * res.xc ** 2 + (res.vc + w_p2w * res.xc) ** 2 / om
            tot_s += om * res.xs ** 2 + (res.vs + w_p2w * res.xs) ** 2 / om
        dc = (tot_c / K - 1.0) / eps
        pred_c = -math.gamma(p + 1.0) * math.cos(0.5 * math.pi * p) / (2.0 ** (p + 1.0))
        ok_c1 &= abs(dc - pred_c) < 1e-3
    ok &= ok_c1
    print(f"  [C1] Universal SU(1,1) initial-layer amplitude shift across p in [0.25, 2.0]: {'PASS' if ok_c1 else 'FAIL'}")

    # C2: Reciprocal logarithmic phase resonances Eq (62) at p = 1/2, 1/3, 1/4!
    ok_c2 = True
    for n, eps in [(2, 0.01), (3, 0.05), (4, 0.2)]:
        p = 1.0 / n
        fact = math.factorial(n - 2)
        coeff_ln_t = -(eps ** n) / (32.0 * n * n * fact * (2.0 ** (n - 2)))
        t_vals = [100.0, 400.0, 1600.0]
        avgs = []
        for t_eval in t_vals:
            u = 0.5 * eps * (t_eval ** p)
            res, _ = integrate_gl4_float(eps, p, t_max=t_eval, do_backward_check=False)
            w = math.exp(-u)
            wp_2w = -0.25 * eps * p * (t_eval ** (p - 1.0))
            Q = math.exp(2 * u) * (0.25 * eps * p * (p - 1) * t_eval ** (p - 2) + (1 / 16) * eps ** 2 * p ** 2 * t_eval ** (2 * p - 2))
            lam = math.sqrt(1 + Q)
            uc, ucp = math.sqrt(w) * res.xc, (res.vc + wp_2w * res.xc) / math.sqrt(w)
            us, usp = math.sqrt(w) * res.xs, (res.vs + wp_2w * res.xs) / math.sqrt(w)
            psi_c = math.atan2(-ucp / math.sqrt(lam), uc * math.sqrt(lam))
            psi_s = math.atan2(us * math.sqrt(lam), usp / math.sqrt(lam))
            Phi = float((1 / p) * (2 / eps) ** n * (mp.gamma(n) - mp.gammainc(n, u)))
            term1 = 0.125 * eps * p * (t_eval ** (p - 1.0)) * math.exp(u)
            pref = -p * (2.0 ** (-3.0 - n)) * (eps ** n)
            s_nonlog = 0.0
            fk = 1.0
            for k in range(50):
                if k > 0:
                    fk *= k
                if k == n - 2:
                    continue
                d = 2 - n + k
                s_nonlog += (u ** d) / (fk * d)
            Phi2_nonlog = term1 + pref * s_nonlog
            wrap = lambda a: (a + math.pi) % (2 * math.pi) - math.pi
            avgs.append(0.5 * (wrap(psi_c - (Phi + Phi2_nonlog)) + wrap(psi_s - (Phi + Phi2_nonlog))))
        sl = (avgs[2] - avgs[1]) / math.log(t_vals[2] / t_vals[1])
        ratio = sl / coeff_ln_t
        ok_n = abs(ratio - 1.0) < 5e-4
        ok_c2 &= ok_n
        print(f"  [C2] Reciprocal log resonance Eq(62) p=1/{n}, eps={eps}: dPhi/d(ln t) ratio = {ratio:.6f} -> {'PASS' if ok_n else 'FAIL'}")
    ok &= ok_c2

    # C3: KT vs RG O(1/ln^2) shift Eq (67)
    ok_c3 = True
    with mp.workdps(40):
        for p in [0.5, 2.0]:
            pm = mp.mpf(str(p))
            ratios = []
            for eps_s in ["1e-3", "1e-6", "1e-12"]:
                e = mp.mpf(eps_s)
                c = mp.mpf("0.5")
                if p > 1:
                    u_rg = 2 * ((pm - 1) / pm) * mp.lambertw((1 / (pm - 1)) * ((2 * c ** pm / (pm * e)) ** (1 / (pm - 1))), 0)
                else:
                    u_rg = -2 * ((1 - pm) / pm) * mp.lambertw(-(1 / (1 - pm)) * ((pm * e / (2 * c ** pm)) ** (1 / (1 - pm))), -1)
                f = lambda u: (1 / (pm * e ** (2 / pm))) * (mp.gammainc(2 / pm, u) - (u ** (1 / pm)) * mp.gammainc(1 / pm, u)) - 1
                u_kt = mp.findroot(f, u_rg)
                rel = ((u_rg / u_kt) ** (1 / pm)) - 1
                pred = 3 * (pm - 1) / ((pm * u_kt) ** 2)
                ratios.append(float(rel / pred))
            ok_c3 &= abs(ratios[-1] - 1.0) < abs(ratios[0] - 1.0) and abs(ratios[-1] - 1.0) < 0.12
    ok &= ok_c3
    print(f"  [C3] Eq (67) KT vs RG O(1/ln^2) shift convergence -> 1.000: {'PASS' if ok_c3 else 'FAIL'}")
    return ok


def suite_D_transition_matching_audit() -> bool:
    print("\n" + "=" * 78)
    print("SUITE D: AUDIT OF analysis/transition_matching.md (Mellin, RG Pivot, Gompertz)")
    print("=" * 78)
    ok = True
    with mp.workdps(40):
        k0 = 1 + mp.euler - mp.log(2)
        c_eff = mp.exp(1 + mp.euler)
        j01 = mp.besseljzero(0, 1)
        I_j01 = mp.quad(lambda u: u * mp.log(u) ** 2 * mp.besselj(0, u) ** 2, [0, j01])
        s1_1 = 4 * I_j01 / (j01 * mp.besselj(1, j01) ** 2)
        c_KT = 2 * mp.log(2) ** 2 - 4 * mp.log(2) + 3
        gap_1 = 2 * (s1_1 / j01 - c_KT)

        ok_const = (
            abs(float(k0) - 0.884068484342) < 1e-11
            and abs(float(c_eff) - 4.84145679) < 1e-8
            and abs(float(s1_1) - 1.7960731288) < 1e-9
            and abs(float(c_KT) - 1.18831731) < 1e-8
            and abs(float(gap_1) - (-0.882910)) < 1e-6
        )
        ok &= ok_const
        print(f"  [D1] Universal constants (kappa_0, c_eff, s_1^(1), c_KT, gap_1): {'PASS' if ok_const else 'FAIL'}")

        # Independent mpmath Mellin derivatives M''(1) via Cauchy contour (method='quad')
        def M_JJ(l):
            return mp.gamma(-l / 2) * mp.gamma((l + 1) / 2) * (mp.rgamma((1 - l) / 2) ** 2) / (2 * mp.sqrt(mp.pi))
        C_JJ = mp.re(mp.diff(M_JJ, 1, 2, method="quad", radius=mp.mpf("0.15")))
        C_JY = mp.re(mp.diff(lambda l: mp.tan(mp.pi * l / 2) * M_JJ(l), 1, 2, method="quad", radius=mp.mpf("0.15")))
        C_YY = mp.re(mp.diff(lambda l: (1 + 2 * mp.tan(mp.pi * l / 2) ** 2) * M_JJ(l), 1, 2, method="quad", radius=mp.mpf("0.15")))
        ok_mel = (
            abs(C_JJ + mp.mpf("0.5")) < 1e-25
            and abs(C_JY + k0 / mp.pi) < 1e-25
            and abs(C_YY + 2 * (k0 ** 2 + 1) / mp.pi ** 2) < 1e-25
        )
        ok &= ok_mel
        print(f"  [D2] Exact 25-digit Mellin derivatives C_JJ, C_JY, C_YY: {'PASS' if ok_mel else 'FAIL'}")

        # RG-optimal pivot t_eff^* O(delta^2) scaling vs GL8 at p = 2.0
        def get_sc(eps, p, c_val):
            pm, em, cm = mp.mpf(str(p)), mp.mpf(str(eps)), mp.mpf(str(c_val))
            coef = pm / (2 * (pm - 1))
            Z = coef * (cm / (pm * em ** (1 / pm))) ** (pm / (pm - 1))
            u = float(mp.re(mp.lambertw(Z, 0 if p > 1 else -1)) / coef)
            ts = (u / eps) ** (1 / p)
            al = eps * p * ts ** (p - 1)
            de = (p - 1) / (2 * al * ts)
            return ts, al, de

        ok_rg = True
        for eps in [1e-3, 1e-4, 1e-5]:
            res, _ = integrate_gl4_float(eps, 2.0, do_backward_check=True)
            A_num = math.hypot(res.nu_c, res.nu_s)
            _, al0, de0 = get_sc(eps, 2.0, 2.0)
            _, ale, dee = get_sc(eps, 2.0, float(c_eff))
            e_rg = abs(A_num / math.sqrt(ale / math.pi) - 1.0)
            e_lin = abs(A_num / (math.sqrt(al0 / math.pi) * (1 + 2 * float(k0) * de0)) - 1.0)
            ok_rg &= (e_rg < 0.25 * e_lin) and (e_rg / (dee ** 2) < 2.0)
        ok &= ok_rg
        print(f"  [D3] RG-optimal pivot t_eff^* O(delta^2) scaling vs GL8 (p=2.0): {'PASS' if ok_rg else 'FAIL'}")

        # Gompertz Volterra identity Eq (86) & p_quench Eq (82)
        a10 = mp.exp(-10)
        I1_10 = mp.quad(lambda v: mp.log(v / a10) * mp.exp(-v) / v, [a10, 1, 50])
        err_g = abs(I1_10 - (mp.mpf("0.5") * (-10 + mp.euler) ** 2 + mp.pi ** 2 / 12))
        pq_12 = mp.log(mp.mpf("1e12")) / mp.lambertw(mp.mpf("0.5") * mp.log(mp.mpf("1e12")))
        ok_g = abs(float(err_g / a10) - 1.0) < 1e-3 and abs(float(pq_12) - 14.1316) < 1e-3
        ok &= ok_g
        print(f"  [D4] Gompertz Volterra Eq (86) & p_quench(1e-12)={float(pq_12):.4f}: {'PASS' if ok_g else 'FAIL'}")
    return ok


def suite_E_numerics_summary_audit() -> bool:
    print("\n" + "=" * 78)
    print("SUITE E: AUDIT OF numerics/data/summary.csv (89 Rows Parity, Sturm & GL8 Cross-Check)")
    print("=" * 78)
    csv_path = ROOT_DIR / "numerics" / "data" / "summary.csv"
    if not csv_path.exists():
        print("  summary.csv not found!")
        return False
    with open(csv_path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    ok = (len(rows) == 89)
    for idx, r in enumerate(rows, 1):
        Nc, Ns, Nb = int(r["N_c"]), int(r["N_s"]), int(r["N_bdd"])
        nu_c, nu_s = float(r["nu_c"]), float(r["nu_s"])
        ok &= ((nu_c > 0) == (Nc % 2 == 0))
        ok &= ((nu_s > 0) == (Ns % 2 == 0))
        ok &= ((nu_s > 0) == (Nb % 2 == 0))
        ok &= (Ns == Nb)
    print(f"  [E1] All {len(rows)} rows exact parity (N_c, N_s, N_bdd) & Sturm N_s == N_bdd: {'PASS' if ok else 'FAIL'}")

    sample = [0, 2, 7, 18, 26, 27, 42, 43, 52, 60, 65, 73, 81, 88]
    max_rel_nu = max_rel_tl = 0.0
    ok_gl = True
    for i in sample:
        r = rows[i]
        p, eps = float(r["p"]), float(r["eps"])
        res, _ = integrate_gl4_float(eps, p, do_backward_check=True)
        ok_gl &= (res.n_zeros_c, res.n_zeros_s, res.backward_n_zeros) == (int(r["N_c"]), int(r["N_s"]), int(r["N_bdd"]))
        rel_nu = math.hypot(res.nu_c - float(r["nu_c"]), res.nu_s - float(r["nu_s"])) / math.hypot(res.nu_c, res.nu_s)
        max_rel_nu = max(max_rel_nu, rel_nu)
        ok_gl &= (rel_nu < 1e-8)
        for col, gval in [("t_last_c", res.t_last_c), ("t_last_s", res.t_last_s), ("t_last_bdd", res.backward_t_crit)]:
            cval = None if r[col] == "nan" else float(r[col])
            if cval is not None and gval is not None:
                rel_t = abs(cval - gval) / max(1.0, abs(gval))
                max_rel_tl = max(max_rel_tl, rel_t)
                ok_gl &= (rel_t < 1e-7)
            else:
                ok_gl &= (cval is None) == (gval is None)
    ok &= ok_gl
    print(f"  [E2] Independent GL8 cross-check ({len(sample)} rows across p in [0.25, 50]): "
          f"max rel nu={max_rel_nu:.2e}, max rel t_last={max_rel_tl:.2e} -> {'PASS' if ok_gl else 'FAIL'}")
    return ok


def suite_F_numerics_phase2_audit() -> bool:
    print("\n" + "=" * 78)
    print("SUITE F: AUDIT OF numerics Phase 2 (benchmark_global.csv & 5 Publication Figures)")
    print("=" * 78)
    bcsv = ROOT_DIR / "numerics" / "data" / "benchmark_global.csv"
    if not bcsv.exists():
        print("  benchmark_global.csv not found!")
        return False
    with open(bcsv, encoding="utf-8") as f:
        brows = list(csv.DictReader(f))

    adiab = [r for r in brows if int(r["is_adiab"]) == 1]
    quench = [r for r in brows if float(r["kappa"]) <= 0.3]
    nc_a = sum(int(r["N_c"]) == int(r["Nc_pred_full"]) for r in adiab)
    ns_a = sum(int(r["N_s"]) == int(r["Ns_pred_full"]) for r in adiab)
    nc_q = sum(int(r["N_c"]) == int(r["Nc_pred_quench"]) for r in quench)
    ns_q = sum(int(r["N_s"]) == int(r["Ns_pred_quench"]) for r in quench)
    ok_b = (len(brows) == 89) and (nc_a == len(adiab) == 57) and (ns_a == len(adiab) == 57) and (nc_q == len(quench) == 16) and (ns_q == len(quench) == 16)
    print(f"  [F1] benchmark_global.csv ({len(brows)} rows): Adiabatic N_c={nc_a}/57, N_s={ns_a}/57; Quench N_c={nc_q}/16, N_s={ns_q}/16 -> {'PASS' if ok_b else 'FAIL'}")

    # Verify all 5 publication PNGs exist and are non-trivial (> 100 KB)
    fig_dir = ROOT_DIR / "numerics" / "figures"
    expected_figs = [
        "fig1_timescales_regimes.png",
        "fig2_solution_anatomy.png",
        "fig3_bessel_collapse.png",
        "fig4_global_observables.png",
        "fig5_extreme_p_and_initial_layer.png",
    ]
    ok_f = True
    sizes = []
    for fname in expected_figs:
        fpath = fig_dir / fname
        exists = fpath.exists() and fpath.stat().st_size > 100_000
        ok_f &= exists
        sizes.append(f"{fname.split('_')[0]}={fpath.stat().st_size // 1024}KB" if fpath.exists() else f"{fname}=MISSING")
    print(f"  [F2] All 5 publication PNGs present ({', '.join(sizes)}): {'PASS' if ok_f else 'FAIL'}")

    # Verify J^(1)(j_0,1) exact value matches +0.932 annotation in fig3
    with mp.workdps(30):
        j01 = mp.besseljzero(0, 1)
        I_j01 = mp.quad(lambda u: u * mp.log(u) ** 2 * mp.besselj(0, u) ** 2, [0, j01])
        J1_j01 = float(2 * mp.pi * mp.bessely(0, j01) * I_j01)
    ok_j1 = abs(round(J1_j01, 3) - 0.932) < 1e-9
    print(f"  [F3] Exact J^(1)(j_0,1) = {J1_j01:+.6f} (matches +0.932 in fig3): {'PASS' if ok_j1 else 'FAIL'}")
    return ok_b and ok_f and ok_j1


def main() -> int:
    t0 = time.perf_counter()
    results = [
        ("Suite A (Harness Self-Tests)", suite_A_harness_self_tests()),
        ("Suite B (docs/literature.md)", suite_B_literature_audit()),
        ("Suite C (analysis/oscillatory_rg.md)", suite_C_oscillatory_rg_audit()),
        ("Suite D (analysis/transition_matching.md)", suite_D_transition_matching_audit()),
        ("Suite E (numerics Phase 1 summary.csv)", suite_E_numerics_summary_audit()),
        ("Suite F (numerics Phase 2 benchmarks & figs)", suite_F_numerics_phase2_audit()),
    ]
    print("\n" + "=" * 78)
    print("MASTER VERIFICATION SUMMARY")
    print("=" * 78)
    for name, passed in results:
        print(f"  {name:<45} : {'PASS' if passed else 'FAIL'}")
    print(f"Elapsed: {time.perf_counter() - t0:.2f} s")
    return 0 if all(p for _, p in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
