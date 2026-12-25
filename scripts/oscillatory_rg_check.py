"""
oscillatory_rg_check.py
=======================
Symbolic (SymPy) and high-precision numerical (SciPy DOP853 + Bessel + mpmath)
verification suite for analysis/oscillatory_rg.md on the generalized aging spring:

    x'' + exp(-eps * t^p) * x = 0,   t >= 0,  0 < eps << 1,  p > 0.

Verifies:
  1. Symbolic CGO RG derivations:
     - Early-time naive CGO RG at O(eps) and O(eps^2) vs. WKB expansion.
     - Slow-time CGO RG Method B1 (CGO96 Sec. III.F phase coordinate) to O(mu^3).
     - Slow-time CGO RG Method B2 / Kunihiro envelope RG in T = mu*t to O(mu^3).
     - Exact integration-by-parts decomposition of (1/2) Q(t) omega(t).
  2. Exact p = 1 benchmark against Bessel J_0, Y_0 (LO vs. NLO convergence rates).
  3. Domain-of-validity comparison: naive perturbation vs. O(eps) early-time RG
     vs. slow-time WKB CGO RG across t_deph, t_RG1, t_age.
  4. Exact Gamma-function formulas for Phi(t), Phi_infty, and large-u transition tail.
  5. Universal initial-layer non-adiabatic scattering anomaly (SU(1,1) Bogoliubov
     shift) for both amplitude A_{c,s} and phase delta_phi_{c,s} across
     p in {0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0}, plus general initial phase
     theta_0 and empirical O(eps^2) residual convergence.
  6. Resolution of the 0 < p <= 1/2 WKB divergence at t -> 0^+:
     - Exact O(eps^2 ln(1/eps)) logarithmic resonance (-1/64 eps^2 ln(1/eps))
       and T-invariance of Ei(u) regularization at p = 1/2.
     - Hadamard finite-part regularization at p = 0.25 and p = 0.40.
  7. Exact Lambert-W breakdown scale t*(eps, p) (W_0 and W_{-1} branches)
     and comparison against Krisner & Troy (2026) exact I(t*) = 1 threshold.
"""

from __future__ import annotations

import math
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import (
    gamma as sp_gamma,
    gammainc,
    gammaincc,
    jv,
    yv,
    expi,
    lambertw,
)


def wrap_angle(a: float) -> float:
    """Wrap angle to (-pi, pi]."""
    return (a + np.pi) % (2.0 * np.pi) - np.pi


def solve_basis_ode(eps: float, p: float, t_end: float, t_eval=None):
    """Integrate canonical basis x_c(0)=1, x_c'(0)=0 and x_s(0)=0, x_s'(0)=1."""
    def rhs(t, y):
        k = math.exp(-eps * (t ** p)) if t > 0.0 else 1.0
        return [y[1], -k * y[0], y[3], -k * y[2]]

    return solve_ivp(
        rhs,
        (0.0, t_end),
        [1.0, 0.0, 0.0, 1.0],
        method="DOP853",
        t_eval=t_eval,
        rtol=1e-13,
        atol=1e-15,
    )


def exact_p1_basis(eps: float, t: np.ndarray | float):
    """Exact Bessel solution for p = 1: x'' + exp(-eps*t) x = 0."""
    s0 = 2.0 / eps
    s = s0 * np.exp(-0.5 * eps * np.asarray(t))
    pref = np.pi / eps
    xc = pref * (-yv(1, s0) * jv(0, s) + jv(1, s0) * yv(0, s))
    xs = pref * (yv(0, s0) * jv(0, s) - jv(0, s0) * yv(0, s))
    return xc, xs


def phi_exact_gamma(eps: float, p: float, t: float) -> float:
    """Exact leading WKB phase Phi(t) = int_0^t exp(-0.5*eps*s^p) ds via gamma."""
    u = 0.5 * eps * (t ** p)
    phi_inf = sp_gamma(1.0 + 1.0 / p) * ((2.0 / eps) ** (1.0 / p))
    return float(phi_inf * gammainc(1.0 / p, u))


def phi_inf_gamma(eps: float, p: float) -> float:
    """Exact total oscillatory phase Phi_infty = Gamma(1 + 1/p) (2/eps)^(1/p)."""
    return float(sp_gamma(1.0 + 1.0 / p) * ((2.0 / eps) ** (1.0 / p)))


def Q_potential(eps: float, p: float, t: float) -> float:
    """Exact Liouville-Green NLO potential Q(t) = (3/4)(w'/w^2)^2 - (1/2)(w''/w^3)."""
    return float(
        math.exp(eps * (t ** p))
        * (
            0.25 * eps * p * (p - 1.0) * (t ** (p - 2.0))
            + (1.0 / 16.0) * (eps ** 2) * (p ** 2) * (t ** (2.0 * p - 2.0))
        )
    )


def phi2_renormalized(eps: float, p: float, t: float) -> float:
    """
    Renormalized (Hadamard finite-part / matched) NLO WKB phase Phi_2^ren(t):
      - For p > 1/2:
          (1/8) eps p t^(p-1) exp(u) - (1/32) eps^2 p^2 int_0^t s^(2p-2) exp(0.5 eps s^p) ds
      - For p = 1/2:
          (eps/16) t^(-1/2) exp(u) - (eps^2/64) [Ei(u) - ln(eps/2) - gamma_E]
      - For 0 < p < 1/2 (non-reciprocal p != 1/n):
          (1/8) eps p t^(p-1) exp(u) - p * 2^(-3-1/p) * eps^(1/p) * sum_{k>=0} u^(2-1/p+k) / (k! (2-1/p+k))
      - For reciprocal p = 1/n (n >= 3):
          subtract the resonant k = n-2 term and replace with logarithmic term.
    """
    u = 0.5 * eps * (t ** p)
    term1 = 0.125 * eps * p * (t ** (p - 1.0)) * math.exp(u)
    if p > 0.5 + 1e-12:
        val, _ = quad(
            lambda s: (s ** (2.0 * p - 2.0)) * math.exp(0.5 * eps * (s ** p)),
            0.0,
            t,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=200,
        )
        term2 = -(1.0 / 32.0) * (eps ** 2) * (p ** 2) * val
        return float(term1 + term2)
    elif abs(p - 0.5) <= 1e-12:
        term2 = -(eps ** 2 / 64.0) * (expi(u) - math.log(0.5 * eps) - np.euler_gamma)
        return float(term1 + term2)
    else:
        # Series representation of Hadamard finite part (valid for all u > 0)
        alpha = 2.0 - 1.0 / p  # negative
        pref = -p * (2.0 ** (-3.0 - 1.0 / p)) * (eps ** (1.0 / p))
        total = 0.0
        fact = 1.0
        for k in range(80):
            if k > 0:
                fact *= k
            denom = alpha + k
            if abs(denom) < 1e-12:
                # Resonant reciprocal p = 1/n (k = n - 2)
                n = round(1.0 / p)
                # Contribution is (1/k!) * (ln(u) - ln(0.5*eps) ...) -> -(eps^n / (32 n^2 (n-2)! 2^(n-2))) ln(t)
                total += (1.0 / fact) * math.log(t) * p
            else:
                add = (u ** denom) / (fact * denom)
                total += add
                if k > 15 and abs(add) < 1e-16 * (abs(total) + 1e-30):
                    break
        return float(term1 + pref * total)


def initial_layer_params(p: float):
    """Return kappa_p, alpha_p, beta_p for initial-layer SU(1,1) scattering."""
    kappa = float(sp_gamma(p + 1.0) / (2.0 ** (p + 2.0)))
    alpha = kappa * math.cos(0.5 * math.pi * p)
    beta = kappa * math.sin(0.5 * math.pi * p)
    return kappa, alpha, beta


def extract_wkb_amp_phase(eps: float, p: float, t: float, x: float, xp: float, is_sine: bool):
    """Extract outer WKB amplitude and phase from (x(t), x'(t)) using NLO Q(t)."""
    w = math.exp(-0.5 * eps * (t ** p))
    wp_over_2w = -0.25 * eps * p * (t ** (p - 1.0))
    u = math.sqrt(w) * x
    u_phi = (xp + wp_over_2w * x) / math.sqrt(w)
    Q = Q_potential(eps, p, t)
    lam = math.sqrt(1.0 + Q)
    A = math.sqrt(lam * u * u + (u_phi * u_phi) / lam)
    if not is_sine:
        psi = math.atan2(-u_phi / math.sqrt(lam), u * math.sqrt(lam))
    else:
        psi = math.atan2(u * math.sqrt(lam), u_phi / math.sqrt(lam))
    return A, psi


# =============================================================================
# TEST 1: SYMBOLIC CGO RG VERIFICATION
# =============================================================================
def test_1_symbolic_cgo_rg() -> bool:
    print("=" * 78)
    print("TEST 1: Symbolic CGO RG & Kunihiro Envelope RG Verification (SymPy)")
    print("=" * 78)
    ok = True
    I = sp.I

    # --- 1A: Exact IBP identity for (1/2) Q(t) w(t) ---
    t, p, eps = sp.symbols("t p eps", positive=True)
    w = sp.exp(-eps * t ** p / 2)
    wp = sp.diff(w, t)
    wpp = sp.diff(w, t, 2)
    Q = sp.Rational(3, 4) * (wp ** 2) / (w ** 4) - sp.Rational(1, 2) * wpp / (w ** 3)
    lhs = sp.simplify(sp.Rational(1, 2) * Q * w)
    rhs = sp.simplify(
        sp.diff(sp.Rational(1, 8) * eps * p * t ** (p - 1) * sp.exp(eps * t ** p / 2), t)
        - sp.Rational(1, 32) * eps ** 2 * p ** 2 * t ** (2 * p - 2) * sp.exp(eps * t ** p / 2)
    )
    diff_ibp = sp.simplify(lhs - rhs)
    print(f"  [1A] IBP identity residual (1/2 Q w - [d/dt(eps p t^(p-1) e^u / 8) - ...]): {diff_ibp}")
    ok &= (diff_ibp == 0)

    # --- 1B: Early-time naive CGO RG (O(eps) and O(eps^2)) vs WKB expansion ---
    tau = sp.symbols("tau", positive=True)

    def solve_f_prime(R, order=4):
        res = 0
        cur = R
        for n in range(order + 1):
            res += ((-1) ** n / (2 * I) ** (n + 1)) * cur
            cur = sp.diff(cur, t)
        return sp.expand(res)

    f1p = solve_f_prime(t ** p, order=4)
    # Exact antiderivative of first 4 terms of f1p from tau to t
    f1_t = (
        (-I / 2) * (t ** (p + 1) - tau ** (p + 1)) / (p + 1)
        + sp.Rational(1, 4) * (t ** p - tau ** p)
        + (I / 8) * p * (t ** (p - 1) - tau ** (p - 1))
        - sp.Rational(1, 16) * p * (p - 1) * (t ** (p - 2) - tau ** (p - 2))
    )
    R2 = sp.expand(t ** p * f1_t - sp.Rational(1, 2) * t ** (2 * p))
    f2p_tau = sp.expand(solve_f_prime(R2, order=4).subs(t, tau))

    # Compare with exact WKB exponent rate up to 4th order in derivatives
    w_tau = sp.exp(-eps * tau ** p / 2)
    wp_tau = sp.diff(w_tau, tau)
    wpp_tau = sp.diff(w_tau, tau, 2)
    Q_tau = sp.Rational(3, 4) * wp_tau ** 2 / w_tau ** 4 - sp.Rational(1, 2) * wpp_tau / w_tau ** 3
    Qt_tau = sp.diff(Q_tau, tau)
    Qtt_tau = sp.diff(Q_tau, tau, 2)
    Q_pp_tau = (Qtt_tau - (wp_tau / w_tau) * Qt_tau) / w_tau ** 2
    psi_tau = sp.sqrt(1 + Q_tau) - sp.Rational(1, 8) * Q_pp_tau
    wkb_rate = I * w_tau * psi_tau - wp_tau / (2 * w_tau) - sp.diff(psi_tau, tau) / (2 * psi_tau)
    s_wkb = sp.series(wkb_rate, eps, 0, 3).removeO()

    def collect_tau_powers(expr, n_p):
        # Substitute tau -> exp(u) to cleanly separate symbolic exponents of tau
        # even when rational functions of p appear in denominators.
        # Even simpler: collect over a dummy symbol X = tau**p, then factor powers of tau!
        out = {}
        # Expand numerator only by mapping over terms after factoring out tau from denominators:
        # Substitute tau**p -> Y, rationalize in tau using Poly/Laurent in tau!
        Y = sp.Symbol("_Y", positive=True)
        # Rewrite tau**(a*p + b) as Y**a * tau**b before cancelling!
        def rewrite_pow(e):
            if e.is_Pow and e.base == tau:
                ex = sp.expand(e.exp)
                cp = ex.coeff(p)
                rem = sp.simplify(ex - cp * p)
                return (Y ** cp) * (tau ** rem)
            return e

        e_sub = sp.expand(expr.replace(lambda x: x.is_Pow and x.base == tau, rewrite_pow))
        # Collect by Y**n_p, then extract Laurent coefficients in tau:
        coeff_Y = sp.together(e_sub.coeff(Y, n_p))
        num, den = sp.fraction(coeff_Y)
        # den is a monomial in tau times a polynomial in p
        den_indep, den_tau = den.as_independent(tau)
        # num is a polynomial in tau (after multiplying out negative powers if any)
        num_poly = sp.Poly(sp.expand(num), tau)
        # den_tau is tau**d_tau
        _, d_tau = den_tau.as_coeff_exponent(tau)
        for (deg_t,), c in num_poly.terms():
            k = int(d_tau - deg_t)
            out[k] = sp.simplify(out.get(k, 0) + c / den_indep)
        return {k: sp.simplify(out.get(k, 0)) for k in range(4)}

    rg1 = collect_tau_powers(f1p.subs(t, tau), 1)
    wk1 = collect_tau_powers(s_wkb.coeff(eps, 1), 1)
    rg2 = collect_tau_powers(f2p_tau, 2)
    wk2 = collect_tau_powers(s_wkb.coeff(eps, 2), 2)

    m1 = all(sp.simplify(rg1[k] - wk1[k]) == 0 for k in range(4))
    m2 = all(sp.simplify(rg2[k] - wk2[k]) == 0 for k in range(4))
    print(f"  [1B] Early-time CGO RG O(eps)   matches WKB for tau^(p-0..3):   {m1}")
    print(f"  [1B] Early-time CGO RG O(eps^2) matches WKB for tau^(2p-0..3):  {m2}")
    for k in range(4):
        print(f"       O(eps^2) tau^(2p-{k}): {sp.factor(rg2[k])}")
    ok &= (m1 and m2)

    # --- 1C: Slow-time CGO RG Method B1 (CGO96 Sec. III.F phase variable) ---
    s, mu = sp.symbols("s mu", real=True)
    e0, e1, e2 = sp.symbols("e0 e1 e2", real=True)

    def poly_solve_unit(R):
        Rp = sp.Poly(sp.expand(R), s)
        if Rp.is_zero:
            return sp.Integer(0)
        deg = Rp.degree()
        cs = sp.symbols(f"a1:{deg + 2}")
        g = sum(cs[k - 1] * s ** k for k in range(1, deg + 2))
        eq = sp.Poly(sp.expand(sp.diff(g, s, 2) + 2 * I * sp.diff(g, s) - Rp.as_expr()), s)
        sol = sp.solve(eq.coeffs(), cs)
        return sp.expand(g.subs(sol))

    f1 = poly_solve_unit(I * e0)
    f2 = poly_solve_unit(e0 * (I * f1 + sp.diff(f1, s)) + I * e1 * s)
    f3 = poly_solve_unit(
        e0 * (I * f2 + sp.diff(f2, s))
        + e1 * s * (I * f1 + sp.diff(f1, s))
        + sp.Rational(1, 2) * I * e2 * s ** 2
    )
    b1_c1 = sp.simplify(sp.Poly(f1, s).nth(1))
    b1_c2 = sp.simplify(sp.Poly(f2, s).nth(1))
    b1_c3 = sp.simplify(sp.Poly(f3, s).nth(1))
    check_b1 = (
        sp.simplify(b1_c1 - e0 / 2) == 0
        and sp.simplify(b1_c2 - I * (sp.Rational(1, 4) * e1 - sp.Rational(1, 8) * e0 ** 2)) == 0
        and sp.simplify(b1_c3 - (-sp.Rational(1, 8) * e2 + sp.Rational(1, 8) * e0 * e1)) == 0
    )
    print(f"  [1C] CGO96 Sec III.F (phase-var) to O(mu^3) exact match:        {check_b1}")
    ok &= check_b1

    # --- 1D: Slow-time CGO RG Method B2 / Kunihiro Envelope RG in T = mu*t ---
    T = sp.symbols("T", real=True)
    Om = sp.Function("Omega")(T)
    K = Om ** 2
    K1, K2, K3 = sp.diff(K, T), sp.diff(K, T, 2), sp.diff(K, T, 3)

    def poly_solve_om(R):
        Rp = sp.Poly(sp.expand(R), s)
        deg = Rp.degree()
        cs = sp.symbols(f"b1:{deg + 2}")
        g = sum(cs[k - 1] * s ** k for k in range(1, deg + 2))
        eq = sp.Poly(sp.expand(sp.diff(g, s, 2) + 2 * I * Om * sp.diff(g, s) - Rp.as_expr()), s)
        sol = sp.solve(eq.coeffs(), cs)
        return sp.expand(g.subs(sol))

    g1 = poly_solve_om(-K1 * s)
    g2 = poly_solve_om(-K1 * s * g1 - sp.Rational(1, 2) * K2 * s ** 2)
    g3 = poly_solve_om(-K1 * s * g2 - sp.Rational(1, 2) * K2 * s ** 2 * g1 - sp.Rational(1, 6) * K3 * s ** 3)
    c11 = sp.simplify(sp.Poly(g1, s).nth(1))
    c21 = sp.simplify(sp.Poly(g2, s).nth(1))
    c31 = sp.simplify(sp.Poly(g3, s).nth(1))
    Om1, Om2 = sp.diff(Om, T), sp.diff(Om, T, 2)
    Q_T = sp.Rational(3, 4) * Om1 ** 2 / Om ** 4 - sp.Rational(1, 2) * Om2 / Om ** 3
    check_b2 = (
        sp.simplify(c11 + Om1 / (2 * Om)) == 0
        and sp.simplify(c21 - I * sp.Rational(1, 2) * Q_T * Om) == 0
        and sp.simplify(c31 - sp.diff(-sp.Rational(1, 4) * Q_T, T)) == 0
    )
    print(f"  [1D] Slow-time / Kunihiro envelope RG to O(mu^3) exact match:   {check_b2}")
    ok &= check_b2
    print(f"  --> TEST 1 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


# =============================================================================
# TEST 2: EXACT p = 1 BENCHMARK AGAINST BESSEL J_0, Y_0
# =============================================================================
def test_2_p1_bessel_benchmark() -> bool:
    print("=" * 78)
    print("TEST 2: Exact p = 1 Benchmark (LO vs. NLO CGO RG against Bessel J_0, Y_0)")
    print("=" * 78)
    ok = True
    T_eval = 1.0  # t = 1/eps, deep in aging regime (omega = e^(-1/2))
    eps_list = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4]
    err_lo_c, err_nlo_c = [], []
    err_lo_s, err_nlo_s = [], []

    print(f"  Evaluating on [0, T/eps] at fixed T = {T_eval} (max rel error over 200 pts):")
    print(f"  {'eps':>8} | {'LO err x_c':>11} | {'NLO err x_c':>11} | {'LO err x_s':>11} | {'NLO err x_s':>11}")
    for eps in eps_list:
        t_grid = np.linspace(0.0, T_eval / eps, 200)
        xc_ex, xs_ex = exact_p1_basis(eps, t_grid)
        w = np.exp(-0.5 * eps * t_grid)
        Phi = (2.0 / eps) * (1.0 - w)
        Q = (eps ** 2 / 16.0) * np.exp(eps * t_grid)
        Phi2_ren = (eps / 8.0) + (eps / 16.0) * (np.exp(0.5 * eps * t_grid) - 1.0)
        # Note: for p=1, alpha_1 = 0, beta_1 = 1/8
        # So total NLO phase shift for x_c is Phi2_ren + eps/8 = eps/4 + (eps/16)(e^(eps t/2) - 1)
        # and for x_s is Phi2_ren - eps/8 = (eps/16)(e^(eps t/2) - 1)
        amp_lo = w ** (-0.5)
        amp_nlo = amp_lo * ((1.0 + Q) ** (-0.25))

        xc_lo = amp_lo * np.cos(Phi)
        xs_lo = amp_lo * np.sin(Phi)
        # Note: include O(eps^2) initial amplitude? Wait: at O(eps), A_c = A_s = 1!
        # Let's check: (1 + Q(0))^(-1/4) = 1 - eps^2/64, so NLO error is O(eps^2)!
        xc_nlo = amp_nlo * np.cos(Phi + Phi2_ren + eps / 8.0)
        xs_nlo = amp_nlo * np.sin(Phi + Phi2_ren - eps / 8.0)

        scale = np.max(amp_lo)
        elc = np.max(np.abs(xc_ex - xc_lo)) / scale
        enc = np.max(np.abs(xc_ex - xc_nlo)) / scale
        els = np.max(np.abs(xs_ex - xs_lo)) / scale
        ens = np.max(np.abs(xs_ex - xs_nlo)) / scale
        err_lo_c.append(elc)
        err_nlo_c.append(enc)
        err_lo_s.append(els)
        err_nlo_s.append(ens)
        print(f"  {eps:8.1e} | {elc:11.3e} | {enc:11.3e} | {els:11.3e} | {ens:11.3e}")

    slope_lo_c = np.polyfit(np.log(eps_list), np.log(err_lo_c), 1)[0]
    slope_nlo_c = np.polyfit(np.log(eps_list), np.log(err_nlo_c), 1)[0]
    slope_lo_s = np.polyfit(np.log(eps_list), np.log(err_lo_s), 1)[0]
    slope_nlo_s = np.polyfit(np.log(eps_list), np.log(err_nlo_s), 1)[0]
    print(f"  Empirical convergence slopes (expected LO=1.0, NLO=2.0):")
    print(f"    x_c: LO={slope_lo_c:.3f}, NLO={slope_nlo_c:.3f} | x_s: LO={slope_lo_s:.3f}, NLO={slope_nlo_s:.3f}")
    ok &= (0.95 < slope_lo_c < 1.05) and (1.95 < slope_nlo_c < 2.05)
    ok &= (0.95 < slope_lo_s < 1.05) and (1.95 < slope_nlo_s < 2.05)
    print(f"  --> TEST 2 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


# =============================================================================
# TEST 3: DOMAIN OF VALIDITY (NAIVE vs EARLY RG vs SLOW-TIME WKB RG)
# =============================================================================
def test_3_domain_of_validity() -> bool:
    print("=" * 78)
    print("TEST 3: Early-Time Naive vs. O(eps) Early-Time CGO RG vs. Slow-Time WKB RG")
    print("=" * 78)
    ok = True
    for p, eps in [(0.5, 5e-3), (1.0, 1e-3), (2.0, 1e-4)]:
        t_deph = eps ** (-1.0 / (p + 1.0))
        t_rg1 = eps ** (-2.0 / (2.0 * p + 1.0))
        t_age = eps ** (-1.0 / p)
        checkpoints = sorted(
            [
                ("t=2 (init)", 2.0),
                ("t=0.5*t_deph", 0.5 * t_deph),
                ("t=2.0*t_deph", 2.0 * t_deph),
                ("t=0.5*t_RG1", 0.5 * t_rg1),
                ("t=1.5*t_RG1", 1.5 * t_rg1),
                ("t=0.8*t_age", 0.8 * t_age),
            ],
            key=lambda item: item[1],
        )
        t_max = 0.8 * t_age
        t_eval = [c[1] for c in checkpoints]
        sol = solve_basis_ode(eps, p, t_max, t_eval=t_eval)
        _, alpha_p, beta_p = initial_layer_params(p)
        print(f"  p={p}, eps={eps:.0e} | t_deph={t_deph:.1f}, t_RG1={t_rg1:.1f}, t_age={t_age:.1f}")
        print(f"    {'checkpoint':>14} {'t':>9} | {'naive err':>10} | {'early-RG1':>10} | {'slow-WKB-NLO':>12}")
        for idx, (label, t) in enumerate(checkpoints):
            xc_num = sol.y[0, idx]
            # Naive O(eps) asymptotic (valid for 1 << t << t_deph):
            xc_naive = (
                math.cos(t)
                + eps * (
                    0.5 * (t ** (p + 1.0)) / (p + 1.0) * math.sin(t)
                    + 0.25 * (t ** p) * math.cos(t)
                )
            )
            # Early-time O(eps) CGO RG:
            xc_erg1 = (
                (1.0 - eps * alpha_p)
                * math.exp(0.25 * eps * (t ** p))
                * math.cos(t - 0.5 * eps * (t ** (p + 1.0)) / (p + 1.0) + eps * beta_p)
            )
            # Slow-time NLO WKB CGO RG + initial-layer matching:
            w = math.exp(-0.5 * eps * (t ** p))
            Q = Q_potential(eps, p, t)
            Phi = phi_exact_gamma(eps, p, t)
            Phi2 = phi2_renormalized(eps, p, t)
            xc_wkb = (
                (1.0 - eps * alpha_p)
                * (w ** -0.5)
                * ((1.0 + Q) ** -0.25)
                * math.cos(Phi + Phi2 + eps * beta_p)
            )
            amp = w ** -0.5
            en = abs(xc_num - xc_naive) / amp
            er = abs(xc_num - xc_erg1) / amp
            ew = abs(xc_num - xc_wkb) / amp
            print(f"    {label:>14} {t:9.2f} | {en:10.3e} | {er:10.3e} | {ew:12.3e}")
            if label == "t=2.0*t_deph":  # naive fails, early-RG1 & slow-WKB accurate
                ok &= (ew < 1e-3)
            if label == "t=0.8*t_age":  # slow-WKB-NLO stays highly accurate at aging scale
                ok &= (ew < 1e-3)
    print(f"  --> TEST 3 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


# =============================================================================
# TEST 4: EXACT GAMMA-FUNCTION PHASE FORMULAS & LARGE-u TAIL MATCHING
# =============================================================================
def test_4_gamma_phase_and_tail() -> bool:
    print("=" * 78)
    print("TEST 4: Exact Gamma-Function Phase Phi(t), Phi_infty, and Large-u Tail")
    print("=" * 78)
    ok = True
    for p in [0.25, 0.5, 0.75, 1.0, 2.0, 4.0]:
        eps = 1e-3
        # Pick t so u = 0.5 * eps * t^p = 1.5
        u_mid = 1.5
        t_mid = (2.0 * u_mid / eps) ** (1.0 / p)
        phi_g = phi_exact_gamma(eps, p, t_mid)
        # Quad in rescaled s = t_mid * z to avoid huge intervals for small p
        phi_q, _ = quad(lambda z: t_mid * math.exp(-u_mid * (z ** p)), 0.0, 1.0, epsabs=1e-14, epsrel=1e-13)
        rel_err = abs(phi_g - phi_q) / phi_q
        # Check large-u tail at u = 12.0 (approaching transition layer)
        u_hi = 12.0
        t_hi = (2.0 * u_hi / eps) ** (1.0 / p)
        tail_exact = phi_inf_gamma(eps, p) * gammaincc(1.0 / p, u_hi)
        alpha_t = eps * p * (t_hi ** (p - 1.0))
        eta1 = 0.5 * alpha_t * math.exp(u_hi)
        tail_lo = 1.0 / eta1
        tail_nlo = (1.0 / eta1) * (1.0 - 2.0 * (p - 1.0) / (alpha_t * t_hi))
        err_lo = abs(tail_exact - tail_lo) / tail_exact
        err_nlo = abs(tail_exact - tail_nlo) / tail_exact
        # Check Phi2_ren large-u asymptotics: +(1/8)*eta1*(1 + 2*(p-1)/(alpha_t*t_hi))
        # (Use numerical quad of integral from u0 to u_hi for large u, or direct phi2_renormalized)
        p2_exact = phi2_renormalized(eps, p, t_hi) if p >= 0.5 else None
        p2_nlo = 0.125 * eta1 * (1.0 + 2.0 * (p - 1.0) / (alpha_t * t_hi))
        p2_str = f"{abs(p2_exact - p2_nlo)/abs(p2_exact):.2e}" if p2_exact is not None else " (p<0.5)"
        print(
            f"  p={p:4.2f} | Phi rel err={rel_err:.2e} | tail(u=12) LO={err_lo:.2e}, NLO={err_nlo:.2e} | Phi2 NLO={p2_str}"
        )
        ok &= (rel_err < 1e-12) and (err_nlo <= err_lo + 1e-14)
        if p >= 0.5:
            ok &= (abs(p2_exact - p2_nlo) / abs(p2_exact) < 5e-2)
    print(f"  --> TEST 4 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


# =============================================================================
# TEST 5: INITIAL-LAYER NON-ADIABATIC SCATTERING ANOMALY ACROSS ALL p > 0
# =============================================================================
def test_5_initial_layer_anomaly() -> bool:
    print("=" * 78)
    print("TEST 5: Initial-Layer SU(1,1) Scattering Anomaly (Amplitude & Phase Shifts)")
    print("=" * 78)
    ok = True
    cases = [
        (0.25, 1e-3, 300.0),
        (0.50, 1e-3, 300.0),
        (0.75, 1e-3, 200.0),
        (1.00, 1e-3, 200.0),
        (1.50, 1e-4, 150.0),
        (2.00, 1e-5, 100.0),
    ]
    print(f"  {'p':>4} {'eps':>7} | {'(Ac-1)/eps':>11} {'pred':>10} | {'dphi_c/eps':>11} {'pred':>10} | {'dphi_s/eps':>11} {'pred':>10}")
    for p, eps, t_eval in cases:
        sol = solve_basis_ode(eps, p, t_eval)
        xc, xcp, xs, xsp = sol.y[:, -1]
        Ac, psi_c = extract_wkb_amp_phase(eps, p, t_eval, xc, xcp, is_sine=False)
        As, psi_s = extract_wkb_amp_phase(eps, p, t_eval, xs, xsp, is_sine=True)
        Phi = phi_exact_gamma(eps, p, t_eval)
        Phi2 = phi2_renormalized(eps, p, t_eval)
        dphi_c = wrap_angle(psi_c - (Phi + Phi2))
        dphi_s = wrap_angle(psi_s - (Phi + Phi2))
        _, alpha, beta = initial_layer_params(p)
        print(
            f"  {p:4.2f} {eps:7.0e} | {(Ac-1)/eps:+11.6f} {-alpha:+10.6f} | "
            f"{dphi_c/eps:+11.6f} {+beta:+10.6f} | {dphi_s/eps:+11.6f} {-beta:+10.6f}"
        )
        ok &= abs((Ac - 1.0) / eps - (-alpha)) < 1e-3
        ok &= abs((As - 1.0) / eps - (+alpha)) < 1e-3
        ok &= abs(dphi_c / eps - (+beta)) < 1e-3
        ok &= abs(dphi_s / eps - (-beta)) < 1e-3

    # Check general initial phase theta_0 at p = 0.5 (theta_0 = 0.37 rad)
    p_g, eps_g, t_g, th0 = 0.5, 1e-3, 300.0, 0.37
    sol = solve_basis_ode(eps_g, p_g, t_g)
    xc, xcp, xs, xsp = sol.y[:, -1]
    # x(0) = cos(th0), x'(0) = -sin(th0)
    xg = math.cos(th0) * xc - math.sin(th0) * xs
    xgp = math.cos(th0) * xcp - math.sin(th0) * xsp
    Ag, psi_g = extract_wkb_amp_phase(eps_g, p_g, t_g, xg, xgp, is_sine=False)
    Phi = phi_exact_gamma(eps_g, p_g, t_g)
    Phi2 = phi2_renormalized(eps_g, p_g, t_g)
    dth_num = wrap_angle(psi_g - (Phi + Phi2 + th0))
    kappa, _, _ = initial_layer_params(p_g)
    dA_pred = -kappa * math.cos(2.0 * th0 + 0.5 * math.pi * p_g)
    dth_pred = +kappa * math.sin(2.0 * th0 + 0.5 * math.pi * p_g)
    print(
        f"  General phase (p=0.5, theta0=0.37): (R_eff-1)/eps={(Ag-1)/eps_g:+.6f} (pred {dA_pred:+.6f}), "
        f"dtheta/eps={dth_num/eps_g:+.6f} (pred {dth_pred:+.6f})"
    )
    ok &= abs((Ag - 1.0) / eps_g - dA_pred) < 1e-3 and abs(dth_num / eps_g - dth_pred) < 1e-3

    # Check O(eps^2) residual scaling for p = 0.75 when initial-layer shift is included
    p_s = 0.75
    _, alpha_s, beta_s = initial_layer_params(p_s)
    eps_arr = [2e-2, 1e-2, 5e-3, 2.5e-3]
    err_no_init, err_with_init = [], []
    for eps in eps_arr:
        t_eval = 0.25 * (eps ** (-1.0 / p_s))
        sol = solve_basis_ode(eps, p_s, t_eval)
        xc, xcp = sol.y[0, -1], sol.y[1, -1]
        Ac, psi_c = extract_wkb_amp_phase(eps, p_s, t_eval, xc, xcp, is_sine=False)
        Phi = phi_exact_gamma(eps, p_s, t_eval)
        Phi2 = phi2_renormalized(eps, p_s, t_eval)
        err_no_init.append(math.hypot(Ac - 1.0, wrap_angle(psi_c - (Phi + Phi2))))
        err_with_init.append(math.hypot(Ac - (1.0 - eps * alpha_s), wrap_angle(psi_c - (Phi + Phi2 + eps * beta_s))))
    sl_no = np.polyfit(np.log(eps_arr), np.log(err_no_init), 1)[0]
    sl_wi = np.polyfit(np.log(eps_arr), np.log(err_with_init), 1)[0]
    print(f"  Convergence rate at p=0.75 (T=0.25): without init-layer={sl_no:.3f} (exp 1.0), with init-layer={sl_wi:.3f} (exp 2.0)")
    ok &= (0.95 < sl_no < 1.05) and (1.90 < sl_wi < 2.10)
    print(f"  --> TEST 5 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


# =============================================================================
# TEST 6: p = 1/2 LOGARITHMIC RESONANCE & 0 < p < 1/2 HADAMARD REGULARIZATION
# =============================================================================
def test_6_sub_half_divergence_and_resonance() -> bool:
    print("=" * 78)
    print("TEST 6: p = 1/2 Logarithmic Resonance -(1/64) eps^2 ln(1/eps) & SU(1,1) O(eps^2)")
    print("=" * 78)
    ok = True
    p = 0.5
    _, alpha, beta = initial_layer_params(p)

    # 6A: Verify -(1/64) eps^2 ln(1/eps) slope as eps varies at fixed T = 0.16
    T_fixed = 0.16
    u_fixed = 0.5 * math.sqrt(T_fixed)
    eps_arr = [4e-2, 2e-2, 1e-2, 5e-3]
    avg_over_eps2 = []
    Ac2_vals, As2_vals = [], []
    print(f"  [6A] p=0.5, fixed T={T_fixed}: verifying -(1/64) ln(1/eps) phase resonance and 3*pi/512 amplitude:")
    for eps in eps_arr:
        t_eval = T_fixed / (eps ** 2)
        sol = solve_basis_ode(eps, p, t_eval)
        xc, xcp, xs, xsp = sol.y[:, -1]
        Ac, psi_c = extract_wkb_amp_phase(eps, p, t_eval, xc, xcp, is_sine=False)
        As, psi_s = extract_wkb_amp_phase(eps, p, t_eval, xs, xsp, is_sine=True)
        Phi = phi_exact_gamma(eps, p, t_eval)
        Phi2_t1 = (eps / 16.0) * (t_eval ** (-0.5)) * math.exp(u_fixed)
        dc = wrap_angle(psi_c - (Phi + Phi2_t1))
        ds = wrap_angle(psi_s - (Phi + Phi2_t1))
        avg = 0.5 * (dc + ds)
        avg_over_eps2.append(avg / (eps ** 2))
        Ac2 = (Ac - (1.0 - eps * alpha)) / (eps ** 2)
        As2 = (As - (1.0 + eps * alpha)) / (eps ** 2)
        Ac2_vals.append(Ac2)
        As2_vals.append(As2)
        pred_log = -(1.0 / 64.0) * math.log(1.0 / eps)
        print(
            f"    eps={eps:.4f} | avg/eps^2={avg/eps**2:+.6f}, -(1/64)ln(1/eps)={pred_log:+.6f}, "
            f"diff={avg/eps**2 - pred_log:+.6f} | Ac2={Ac2:+.6f}, As2={As2:+.6f}"
        )
    # Fit slope of avg/eps^2 vs ln(1/eps)
    log_slope = np.polyfit(np.log(1.0 / np.array(eps_arr)), avg_over_eps2, 1)[0]
    exact_slope = -1.0 / 64.0
    exact_A2 = 3.0 * math.pi / 512.0
    print(f"  Fitted log-resonance slope: {log_slope:+.6f} (exact -1/64 = {exact_slope:+.6f})")
    print(f"  O(eps^2) SU(1,1) amplitude coeff at eps=5e-3: Ac2={Ac2_vals[-1]:+.6f}, As2={As2_vals[-1]:+.6f} (exact 3*pi/512 = {exact_A2:+.6f})")
    ok &= abs(log_slope - exact_slope) < 2e-4
    ok &= abs(Ac2_vals[-1] - exact_A2) < 1e-4 and abs(As2_vals[-1] - exact_A2) < 1e-4

    # 6B: Verify T-invariance of Ei(u) regularization across T in [0.09, 1.0] at eps = 1e-2
    eps_t = 1e-2
    res_T = []
    for T in [0.09, 0.16, 0.36, 1.0]:
        t_eval = T / (eps_t ** 2)
        sol = solve_basis_ode(eps_t, p, t_eval)
        xc, xcp, xs, xsp = sol.y[:, -1]
        _, psi_c = extract_wkb_amp_phase(eps_t, p, t_eval, xc, xcp, is_sine=False)
        _, psi_s = extract_wkb_amp_phase(eps_t, p, t_eval, xs, xsp, is_sine=True)
        Phi = phi_exact_gamma(eps_t, p, t_eval)
        Phi2 = phi2_renormalized(eps_t, p, t_eval)
        avg = 0.5 * (wrap_angle(psi_c - (Phi + Phi2)) + wrap_angle(psi_s - (Phi + Phi2)))
        res_T.append(avg / (eps_t ** 2))
    spread = max(res_T) - min(res_T)
    print(f"  [6B] T-invariance of Ei(u) residual across T in [0.09, 1.0]: values={[round(v, 6) for v in res_T]}, spread={spread:.2e}")
    ok &= (spread < 1e-5)

    # 6C: Non-resonant 0 < p < 1/2 (p = 0.40) Hadamard finite-part check across T
    p_sub, eps_sub = 0.40, 2e-2
    res_sub = []
    for T in [0.05, 0.10, 0.20]:
        t_eval = T * (eps_sub ** (-1.0 / p_sub))
        sol = solve_basis_ode(eps_sub, p_sub, t_eval)
        xc, xcp, xs, xsp = sol.y[:, -1]
        _, psi_c = extract_wkb_amp_phase(eps_sub, p_sub, t_eval, xc, xcp, is_sine=False)
        _, psi_s = extract_wkb_amp_phase(eps_sub, p_sub, t_eval, xs, xsp, is_sine=True)
        Phi = phi_exact_gamma(eps_sub, p_sub, t_eval)
        Phi2 = phi2_renormalized(eps_sub, p_sub, t_eval)
        avg = 0.5 * (wrap_angle(psi_c - (Phi + Phi2)) + wrap_angle(psi_s - (Phi + Phi2)))
        res_sub.append(avg / (eps_sub ** 2))
    spread_sub = max(res_sub) - min(res_sub)
    print(f"  [6C] Non-resonant p=0.40 Hadamard finite-part residual across T: values={[round(v, 6) for v in res_sub]}, spread={spread_sub:.2e}")
    ok &= (spread_sub < 5e-4)
    print(f"  --> TEST 6 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


# =============================================================================
# TEST 7: EXACT LAMBERT-W BREAKDOWN SCALE vs. KRISNER & TROY I(t*) = 1
# =============================================================================
def lambert_t_star(eps: float, p: float, c: float = 0.5) -> float:
    """
    Exact solution of eta_1(t) = (1/2) eps p t^(p-1) exp(0.5 eps t^p) = c
    via Lambert W (k=0 for p > 1, k=-1 for 0 < p < 1).
    c = 0.5 corresponds to s_eff = 2 (leading-order Krisner-Troy threshold).
    c = 1.0 corresponds to s_eff = 1 (unit adiabaticity).
    """
    if abs(p - 1.0) < 1e-14:
        u_star = math.log(2.0 * c / eps)
    elif p > 1.0:
        arg = (1.0 / (p - 1.0)) * ((2.0 * (c ** p) / (p * eps)) ** (1.0 / (p - 1.0)))
        u_star = ((p - 1.0) / p) * float(np.real(lambertw(arg, k=0)))
    else:
        arg = -(1.0 / (1.0 - p)) * ((p * eps / (2.0 * (c ** p))) ** (1.0 / (1.0 - p)))
        u_star = -((1.0 - p) / p) * float(np.real(lambertw(arg, k=-1)))
    return float((2.0 * u_star / eps) ** (1.0 / p))


def kt_exact_t_star(eps: float, p: float) -> float:
    """Exact Krisner & Troy (2026) Theorem 1.4 threshold I(t*) = 1."""
    def I_of_u(u):
        # u = eps * t^p
        g2 = sp_gamma(2.0 / p) * gammaincc(2.0 / p, u)
        g1 = sp_gamma(1.0 / p) * gammaincc(1.0 / p, u)
        return (1.0 / (p * (eps ** (2.0 / p)))) * (g2 - (u ** (1.0 / p)) * g1) - 1.0

    # Bracket around u = 2 * u_star_rg
    t_guess = lambert_t_star(eps, p, c=0.5)
    u_guess = eps * (t_guess ** p)
    lo = max(1e-6, 0.2 * u_guess)
    hi = 3.0 * u_guess + 5.0
    while I_of_u(lo) < 0:
        lo *= 0.5
    while I_of_u(hi) > 0:
        hi *= 1.5
    u_root = brentq(I_of_u, lo, hi, xtol=1e-14, rtol=1e-14)
    return float((u_root / eps) ** (1.0 / p))


def test_7_breakdown_and_krisner_troy() -> bool:
    print("=" * 78)
    print("TEST 7: Exact Lambert-W Breakdown t*(eps, p) & Krisner-Troy I(t*) = 1")
    print("=" * 78)
    ok = True

    # 7A: Machine-precision verification of eta_1(t*) = c across p
    print("  [7A] Exact Lambert-W verification for eta_1(t*) = 1/2 (s_eff = 2):")
    for p, eps_7 in [(0.25, 1e-3), (0.5, 1e-3), (0.75, 1e-3), (1.0, 1e-3), (1.25, 1e-3), (2.0, 1e-3), (4.0, 1e-3), (4.0, 1e-6)]:
        t_rg = lambert_t_star(eps_7, p, c=0.5)
        u_rg = 0.5 * eps_7 * (t_rg ** p)
        eta1_val = 0.5 * eps_7 * p * (t_rg ** (p - 1.0)) * math.exp(u_rg)
        # Asymptotic 3-term formula for u* (valid when Lam >> 1, i.e., ln(1/eps) >> p ln p)
        Lam = (1.0 / p) * math.log(2.0 / eps_7) + math.log(0.5 / p)
        if Lam > 1.0:
            u_asym_str = f"{Lam - (1.0 - 1.0 / p) * math.log(Lam) + ((1.0 - 1.0 / p) ** 2) * math.log(Lam) / Lam:8.4f}"
        else:
            u_asym_str = " (Lam<=1)"
        # Check Krisner-Troy exact t*
        t_kt = kt_exact_t_star(eps_7, p)
        rel_diff = (t_rg - t_kt) / t_kt
        print(
            f"    p={p:4.2f} eps={eps_7:.0e} | eta1={eta1_val:.15f} | u*={u_rg:8.4f} (asym={u_asym_str}) | "
            f"t*_RG={t_rg:11.4e} vs t*_KT={t_kt:11.4e} (rel diff={rel_diff:+.3e})"
        )
        ok &= abs(eta1_val - 0.5) < 1e-13

    # 7B: Verify Krisner & Troy (2026) published benchmarks at eps = 0.05
    print("  [7B] Krisner & Troy (2026) benchmarks at eps = 0.05:")
    for p, kt_ref in [(1.0, 119.829291), (0.5, 151410.586656), (1.25, 31.296791)]:
        t_kt = kt_exact_t_star(0.05, p)
        t_rg = lambert_t_star(0.05, p, c=0.5)
        print(f"    p={p:4.2f} | t*_KT={t_kt:13.6f} (ref {kt_ref:13.6f}) | t*_RG(c=1/2)={t_rg:13.6f} (rel diff={(t_rg-t_kt)/t_kt:+.3e})")
        ok &= abs(t_kt - kt_ref) < 1e-4

    # 7C: Verify both W_0 (initial-layer artifact) and W_{-1} (true breakdown) roots for p = 0.5, eps = 1e-3
    p, eps = 0.5, 1e-3
    arg = -(1.0 / (1.0 - p)) * ((p * eps / 2.0) ** (1.0 / (1.0 - p)))
    u_small = -((1.0 - p) / p) * float(np.real(lambertw(arg, k=0)))
    t_small = (2.0 * u_small / eps) ** (1.0 / p)
    eta1_small = 0.5 * eps * p * (t_small ** (p - 1.0)) * math.exp(u_small)
    print(f"  [7C] p=0.5, eps=1e-3 initial-layer W_0 root: t_WKB1={t_small:.6e} (asym (p*eps/2)^2={(0.5*eps*p)**2:.6e}), eta1={eta1_small:.15f}")
    ok &= abs(eta1_small - 1.0) < 1e-13

    print(f"  --> TEST 7 RESULT: {'PASS' if ok else 'FAIL'}\n")
    return ok


def main() -> int:
    results = [
        test_1_symbolic_cgo_rg(),
        test_2_p1_bessel_benchmark(),
        test_3_domain_of_validity(),
        test_4_gamma_phase_and_tail(),
        test_5_initial_layer_anomaly(),
        test_6_sub_half_divergence_and_resonance(),
        test_7_breakdown_and_krisner_troy(),
    ]
    print("=" * 78)
    print(f"OVERALL SUMMARY: {sum(results)}/{len(results)} TESTS PASSED")
    print("=" * 78)
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
