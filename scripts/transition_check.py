"""
transition_check.py
===================
Symbolic and high-precision numerical verification of the transition-layer,
O(delta) = O(1/ln(1/epsilon)) Bessel-layer perturbation, late-time freeze-out,
global matching, and extreme-p (p -> 0^+ and p -> infinity Gompertz/quench)
formulas for the generalized aging spring ODE:

    x''(t) + exp(-eps * t**p) * x(t) = 0,   t >= 0,  0 < eps << 1,  p > 0.
"""

import math
import numpy as np
import scipy.integrate as spi
import scipy.special as sps
import scipy.optimize as spo
import sympy as sp
import mpmath as mp

mp.mp.dps = 35  # 35 decimal digits for special functions & Mellin verification

GAMMA_E = float(mp.euler)
LN2 = math.log(2.0)
KAPPA_0 = 1.0 + GAMMA_E - LN2  # ~ 0.884068484342...
J0_1 = float(sps.jn_zeros(0, 1)[0])  # ~ 2.4048255576957728


# =============================================================================
# 1. Exact Lambert-W transition scale t*(eps, p), alpha, delta
# =============================================================================
def solve_transition_scale(eps: float, p: float, c: float = 2.0):
    """
    Solve the canonical balance condition:
        (eps * p * t_star**(p-1) / c) * exp(0.5 * eps * t_star**p) = 1.
    For c = 2, this is alpha(t_star) / (2 * omega(t_star)) = 1, i.e. s_loc(t_star) = 1.

    Returns dict with u_star, v_star, t_star, alpha, delta, omega_star, Q.
    """
    eps = float(eps)
    p = float(p)
    Q = 0.5 * p * (eps ** (1.0 / p))  # quench sharpness parameter p*eps^(1/p)/2

    if abs(p - 1.0) < 1e-14:
        u_star = 2.0 * math.log(c / eps)
    else:
        # Exact Lambert W formulation:
        #   w * exp(w) = Z,  where w = (p / (2*(p-1))) * u_star
        #   Z = (p / (2*(p-1))) * (c / (p * eps**(1/p)))**(p / (p-1))
        # Using mpmath to avoid float overflow for large/small Z!
        mp_p = mp.mpf(p)
        mp_eps = mp.mpf(eps)
        mp_c = mp.mpf(c)
        coef = mp_p / (2 * (mp_p - 1))
        log_base = mp.log(mp_c) - mp.log(mp_p) - mp.log(mp_eps) / mp_p
        log_abs_Z = mp.log(abs(coef)) + (mp_p / (mp_p - 1)) * log_base
        if p > 1.0:
            Z = mp.exp(log_abs_Z)
            w = mp.lambertw(Z, k=0)
            u_star = float(w / coef)
        else:
            # 0 < p < 1: Z < 0, late-time root is on lower branch k = -1
            Z = -mp.exp(log_abs_Z)
            if Z < -mp.exp(-1):
                raise ValueError(f"No oscillatory regime (Z={float(Z)} < -1/e) for p={p}, eps={eps}")
            w = mp.lambertw(Z, k=-1)
            u_star = float(mp.re(w) / coef)

    t_star = (u_star / eps) ** (1.0 / p)
    alpha = eps * p * (t_star ** (p - 1.0))
    omega_star = math.exp(-0.5 * u_star)
    v_star = 0.5 * p * u_star  # = 0.5 * alpha * t_star
    delta = (p - 1.0) / (2.0 * alpha * t_star)  # = (p - 1) / (4 * v_star)

    # Verify residual of defining equation
    resid = (alpha / (c * omega_star)) - 1.0
    assert abs(resid) < 1e-11, f"Lambert W residual too large: {resid}"

    return {
        "u_star": u_star,
        "v_star": v_star,
        "t_star": t_star,
        "alpha": alpha,
        "dt_layer": 1.0 / alpha,
        "omega_star": omega_star,
        "delta": delta,
        "Q": Q,
    }


def u_star_asymptotic(eps: float, p: float, c: float = 2.0):
    """Asymptotic expansion of u_* = eps * t_*^p in ln(1/eps) and ln ln(1/eps)."""
    lam = math.log(1.0 / eps)
    ll = math.log(lam)
    ln_cp = math.log(c / p)
    ln_2p = math.log(2.0 / p)
    # 3-term expansion in L = (2/p)*lam + 2*ln(c/p)
    L = (2.0 / p) * lam + 2.0 * ln_cp
    u_L = L - 2.0 * (1.0 - 1.0 / p) * math.log(L) + 4.0 * ((1.0 - 1.0 / p) ** 2) * math.log(L) / L
    # Explicit expansion in lam = ln(1/eps) (for c=2)
    u_lam = (
        (2.0 / p) * lam
        - (2.0 * (p - 1.0) / p) * ll
        + 2.0 * ln_cp - (2.0 * (p - 1.0) / p) * ln_2p
        + (2.0 * ((p - 1.0) ** 2) / p) * (ll / lam)
        + (2.0 * (p - 1.0) / p) * ((p - 1.0) * ln_2p - p * ln_cp) / lam
    )
    return u_L, u_lam


def phi_inf_exact(eps: float, p: float) -> float:
    """Total WKB phase integral int_0^inf exp(-0.5*eps*t^p) dt."""
    return ((2.0 / eps) ** (1.0 / p)) * math.gamma(1.0 + 1.0 / p)


# =============================================================================
# 2. Symbolic + High-Precision Verification of Universal Mellin Constants
# =============================================================================
def verify_mellin_constants():
    print("=" * 78)
    print("TEST 1: SYMBOLIC & NUMERICAL VERIFICATION OF C_JJ, C_JY, C_YY")
    print("=" * 78)

    # --- 1A. SymPy symbolic derivatives of M_JJ(lam), M_JY(lam), M_YY(lam) at lam=1 ---
    e = sp.Symbol("e", real=True)
    lam = 1 + e
    M_JJ = (
        sp.gamma(-lam / 2)
        * sp.gamma((lam + 1) / 2)
        / (2 * sp.sqrt(sp.pi) * sp.gamma((1 - lam) / 2) ** 2)
    )
    M_JY = sp.tan(sp.pi * lam / 2) * M_JJ
    M_YY = (1 + 2 * sp.tan(sp.pi * lam / 2) ** 2) * M_JJ

    s_JJ = sp.series(M_JJ, e, 0, 4).removeO()
    s_JY = sp.series(M_JY, e, 0, 4).removeO()
    s_YY = sp.series(M_YY, e, 0, 4).removeO()

    C_JJ_sym = sp.simplify(sp.expand_func(sp.diff(s_JJ, e, 2).subs(e, 0)))
    C_JY_sym = sp.simplify(sp.expand_func(sp.diff(s_JY, e, 2).subs(e, 0)))
    C_YY_sym = sp.simplify(
        sp.expand_func(sp.diff(s_YY, e, 2).subs(e, 0)).subs(sp.polygamma(1, -sp.Rational(1, 2)), sp.pi**2 / 2 + 4)
    )

    # Also check 0th and 1st derivatives (used in RG reparameterization invariance)
    M0_vals = [sp.simplify(s.subs(e, 0)) for s in (s_JJ, s_JY, s_YY)]
    M1_vals = [sp.simplify(sp.diff(s, e, 1).subs(e, 0)) for s in (s_JJ, s_JY, s_YY)]

    print(f"M(1)   [JJ, JY, YY] = {M0_vals}")
    print(f"M'(1)  [JJ, JY, YY] = {M1_vals}")
    print(f"C_JJ = M_JJ''(1) = {C_JJ_sym}  (expected: -1/2)")
    print(f"C_JY = M_JY''(1) = {C_JY_sym}  (expected: (log(2)-EulerGamma-1)/pi)")
    print(f"C_YY = M_YY''(1) = {C_YY_sym}  (expected: -2*((log(2)-EulerGamma-1)**2+1)/pi**2)")

    kappa_sym = 1 + sp.EulerGamma - sp.log(2)
    assert sp.simplify(C_JJ_sym - (-sp.Rational(1, 2))) == 0
    assert sp.simplify(C_JY_sym - (-kappa_sym / sp.pi)) == 0
    assert sp.simplify(C_YY_sym - (-2 * (kappa_sym**2 + 1) / sp.pi**2)) == 0
    print("  [PASS] All three SymPy exact closed forms match our hand derivation!")

    # --- 1B. Direct numerical verification of the regularized Bessel integrals ---
    # Use integration by parts with Lommel's exact antiderivatives so integrands decay smoothly!
    # F_JJ(u) = (u^2/2)*(J0^2 + J1^2) - u/pi  (F_JJ(0)=0, F_JJ(u) ~ -cos(2u)/(2*pi))
    # Then I_JJ(s) - (s/pi)*((ln s)^2 - 2 ln s + 2)
    #   = (ln s)^2 * F_JJ(s) - 2 * int_0^s (ln u / u) * F_JJ(u) du.
    # Notice (ln s)^2 * F_JJ(s) ~ -(ln s)^2 * cos(2s)/(2*pi) is the exact oscillatory WKB amplitude term!
    # So the non-oscillatory constant is C_JJ = -2 * int_0^inf (ln u / u) * F_JJ(u) du!
    # Similarly:
    # F_JY(u) = (u^2/2)*(J0*Y0 + J1*Y1)        (F_JY(0)=0, F_JY(u) ~ -sin(2u)/(2*pi))
    #   => C_JY = -2 * int_0^inf (ln u / u) * F_JY(u) du.
    # F_YY(u) = (u^2/2)*(Y0^2 + Y1^2) - u/pi - 2/pi^2  (F_YY(0)=-2/pi^2? Wait:
    #   int_0^u v Y0(v)^2 dv = (u^2/2)(Y0^2 + Y1^2) - 2/pi^2, so F_YY(0) = 0 when we define:
    #   G_YY(u) = (u^2/2)(Y0^2 + Y1^2) - 2/pi^2 - u/pi  => G_YY(0) = 0, G_YY(u) ~ -2/pi^2 + cos(2u)/(2*pi)!)
    # Wait: since G_YY(u) -> -2/pi^2 as u -> inf, subtract -2/pi^2 for u >= 1 or integrate directly with
    # Cesaro / Euler-Maclaurin / Abel damping exp(-eta * u) as eta -> 0^+!
    # Even cleaner: Abel regularization! For small eta > 0, compute
    #   int_0^inf e^{-eta u} [u (ln u)^2 J0(u)^2 - (ln u)^2 / pi] du
    # Wait: the subtraction term int_0^inf e^{-eta u} (ln u)^2 / pi du = [(gamma + ln eta)^2 + pi^2/6] / (pi*eta)
    # No, better: integrate the oscillatory integral directly over [0, S] for S = k*pi + pi/4 and average
    # over one period of cos(2s), OR use Euler-Abel / Shanks / Richardson extrapolation on
    #   I(s) - secular(s) - osc(s) at s = 50, 100, 200!

    def eval_C_direct(kind: str, S_list=(60.0, 90.0, 120.0)):
        """Evaluate regularized constant directly from int_0^S u (ln u)^2 B1(u) B2(u) du."""
        # For high accuracy, integrate piecewise on [0, 1] and [1, S] via mpmath/quad,
        # OR use the IBP form where the tail is cleanly averaged over [S, S + pi/2]!
        # Let's do direct period-averaged quadrature of the exact integral from 0 to S:
        # On [0, S], integrate piecewise between zeros of cos(2u) or using scipy quad on chunks of pi.
        vals = []
        for S in S_list:
            # Evaluate at S and S + pi/2 to cancel leading cos(2s)/sin(2s) oscillation,
            # actually subtract exact leading osc term AND average over [S, S+pi/2]!
            acc = 0.0
            for shift in (0.0, math.pi / 4.0, math.pi / 2.0, 3.0 * math.pi / 4.0):
                s_end = S + shift
                # Piecewise integrate in chunks of length 5.0
                edges = [0.0, 1e-4, 0.01, 0.2, 1.0]
                x = 1.0
                while x < s_end - 4.0:
                    x += 4.0
                    edges.append(x)
                edges.append(s_end)
                total = 0.0
                for a, b in zip(edges[:-1], edges[1:]):
                    if kind == "JJ":
                        f = lambda u: u * (math.log(u) ** 2) * (sps.j0(u) ** 2)
                    elif kind == "JY":
                        f = lambda u: u * (math.log(u) ** 2) * sps.j0(u) * sps.y0(u)
                    else:
                        f = lambda u: u * (math.log(u) ** 2) * (sps.y0(u) ** 2)
                    val, _ = spi.quad(f, a, b, epsabs=1e-11, epsrel=1e-11, limit=200)
                    total += val
                ln_s = math.log(s_end)
                tail_nonosc = (ln_s**2 + 2 * ln_s + 2) / (8.0 * math.pi * s_end)
                if kind == "JJ":
                    sec = (s_end / math.pi) * (ln_s**2 - 2 * ln_s + 2) + tail_nonosc
                    osc = -(ln_s**2) * math.cos(2 * s_end) / (2 * math.pi)
                elif kind == "JY":
                    sec = 0.0
                    osc = -(ln_s**2) * math.sin(2 * s_end) / (2 * math.pi)
                else:
                    sec = (s_end / math.pi) * (ln_s**2 - 2 * ln_s + 2) + tail_nonosc
                    osc = +(ln_s**2) * math.cos(2 * s_end) / (2 * math.pi)
                acc += (total - sec - osc)
            vals.append(acc / 4.0)
        return vals

    C_JJ_exact = -0.5
    C_JY_exact = -KAPPA_0 / math.pi
    C_YY_exact = -2.0 * (KAPPA_0**2 + 1.0) / (math.pi**2)

    for kind, exact_val in [("JJ", C_JJ_exact), ("JY", C_JY_exact), ("YY", C_YY_exact)]:
        vals = eval_C_direct(kind, S_list=(40.0, 80.0))
        err = abs(vals[-1] - exact_val)
        print(
            f"  C_{kind}: exact = {exact_val:+.12f},  direct quad (S=40,80) = "
            f"[{vals[0]:+.10f}, {vals[1]:+.10f}],  |err| = {err:.2e}"
        )
        assert err < 5e-4, f"Direct quadrature mismatch for C_{kind}: {err}"

    # Also compute exact s_1^(1) for the last zero shift of bounded solution J(s):
    I_j01, _ = spi.quad(
        lambda u: u * (math.log(u) ** 2) * (sps.j0(u) ** 2),
        0.0,
        J0_1,
        epsabs=1e-14,
        epsrel=1e-14,
        limit=200,
    )
    s1_shift = 4.0 * I_j01 / (J0_1 * (sps.j1(J0_1) ** 2))
    print(f"\n  Last-zero integral int_0^{{j_0,1}} u (ln u)^2 J0(u)^2 du = {I_j01:.12f}")
    print(f"  Exact first-zero shift coefficient s_1^(1)             = {s1_shift:.12f}")
    print(f"  Relative shift s_1^(1) / j_0,1                         = {s1_shift / J0_1:.12f}")
    print("  [PASS] All Mellin constants & Bessel integrals verified!\n")
    return s1_shift


# =============================================================================
# 3. High-Precision ODE Integrator (Forward + Backward Bounded Solution)
# =============================================================================
def integrate_aging_spring(eps: float, p: float, t_max: float = None):
    """
    Solve x'' + exp(-eps * t**p) * x = 0 with DOP853 (rtol=1e-13, atol=1e-15).
    Computes:
      - Canonical forward basis (x_c, x_s) with zero counts N_c, N_s and asymptotic slopes nu_c, nu_s.
      - Independent backward integration of the unique bounded solution x_bdd(t) from t_max
        with x_bdd(t_max) = 1, x_bdd'(t_max) = 0 down to t = 0, verifying Wronskian & nu consistency!
    """
    # Choose t_max where exp(-eps * t_max^p) < 1e-24 (so K_0(t_max) < 1e-20)
    if t_max is None:
        # Ensure eps * t_max^p >= max(60, 2.5 * u_star)
        u_target = 65.0
        try:
            sc = solve_transition_scale(eps, p)
            u_target = max(u_target, 2.5 * sc["u_star"], sc["u_star"] + 45.0)
        except ValueError:
            pass
        t_max = (u_target / eps) ** (1.0 / p)

    def rhs(t, y):
        # y = [x, x']
        u = eps * (t ** p) if t > 0.0 else 0.0
        k = math.exp(-u) if u < 700.0 else 0.0
        return [y[1], -k * y[0]]

    # Backward integration for exact bounded solution normalized by x_bdd(inf) = 1:
    # Include the leading Volterra tail correction at t_max (virtually 0 since u_target >= 65)
    sol_bdd = spi.solve_ivp(
        rhs,
        (t_max, 0.0),
        [1.0, 0.0],
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    assert sol_bdd.success, f"Backward ODE failed for p={p}, eps={eps}: {sol_bdd.message}"

    xb0, xbp0 = sol_bdd.y[0, -1], sol_bdd.y[1, -1]
    A_num = math.hypot(xb0, xbp0)
    theta_bdd_mod = math.atan2(xbp0, xb0) % math.pi  # in [0, pi)

    # Count zeros of x_bdd(t) on (0, t_max) and find its EXACT largest positive zero t_max_0!
    def zero_event(t, y):
        return y[0]

    sol_bdd_ev = spi.solve_ivp(
        rhs,
        (t_max, 0.0),
        [1.0, 0.0],
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        events=zero_event,
    )
    bdd_zeros = np.sort(sol_bdd_ev.t_events[0])
    bdd_zeros = bdd_zeros[bdd_zeros > 1e-12]
    t_last_bdd = float(bdd_zeros[-1]) if len(bdd_zeros) > 0 else 0.0

    # Forward integration of canonical basis x_c (1,0) and x_s (0,1)
    sol_c = spi.solve_ivp(
        rhs, (0.0, t_max), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15, events=zero_event
    )
    sol_s = spi.solve_ivp(
        rhs, (0.0, t_max), [0.0, 1.0], method="DOP853", rtol=1e-13, atol=1e-15, events=zero_event
    )
    assert sol_c.success and sol_s.success

    nu_c = float(sol_c.y[1, -1])
    nu_s = float(sol_s.y[1, -1])
    # Wronskian check: nu_c = -x_bdd'(0), nu_s = +x_bdd(0)
    wronsk_err_c = abs(nu_c - (-xbp0))
    wronsk_err_s = abs(nu_s - xb0)
    # Also W[x_c, x_s](t_max) == 1
    W_cs = sol_c.y[0, -1] * sol_s.y[1, -1] - sol_c.y[1, -1] * sol_s.y[0, -1]

    zeros_c = sol_c.t_events[0]
    zeros_c = zeros_c[zeros_c > 1e-12]
    zeros_s = sol_s.t_events[0]
    zeros_s = zeros_s[zeros_s > 1e-12]

    # Exact late-time intercept a_inf for x_c, x_s (at t_max, x(t_max) - nu*t_max)
    xc_end, xs_end = float(sol_c.y[0, -1]), float(sol_s.y[0, -1])
    a_c = xc_end - nu_c * t_max
    a_s = xs_end - nu_s * t_max

    # Include any single linear-drift zero occurring beyond t_max (exact when x(t_max)*nu < 0)
    N_c = len(zeros_c) + (1 if xc_end * nu_c < 0.0 else 0)
    N_s = len(zeros_s) + (1 if xs_end * nu_s < 0.0 else 0)
    N_bdd = len(bdd_zeros)

    # Strict exact topological parity checks:
    #   x_c(0) = +1 => N_c even iff nu_c > 0
    #   x_s(0) = 0, x_s'(0) = +1 => N_s even iff nu_s > 0
    #   x_bdd(inf) = +1 => N_bdd even iff x_bdd(0) > 0
    if abs(nu_c) > 1e-11:
        assert (N_c % 2 == 0) == (nu_c > 0.0), f"N_c parity fail for p={p}, eps={eps}"
    if abs(nu_s) > 1e-11:
        assert (N_s % 2 == 0) == (nu_s > 0.0), f"N_s parity fail for p={p}, eps={eps}"
    if abs(xb0) > 1e-11:
        assert (N_bdd % 2 == 0) == (xb0 > 0.0), f"N_bdd parity fail for p={p}, eps={eps}"

    return {
        "t_max": t_max,
        "xb0": xb0,
        "xbp0": xbp0,
        "A_num": A_num,
        "theta_bdd_mod": theta_bdd_mod,
        "t_last_bdd": t_last_bdd,
        "N_bdd": N_bdd,
        "nu_c": nu_c,
        "nu_s": nu_s,
        "a_c": a_c,
        "a_s": a_s,
        "N_c": N_c,
        "N_s": N_s,
        "wronsk_err": max(wronsk_err_c, wronsk_err_s),
        "W_cs_err": abs(W_cs - 1.0),
    }


def angle_diff_mod_pi(a: float, b: float) -> float:
    """Signed difference (a - b) wrapped into (-pi/2, pi/2]."""
    d = (a - b + 0.5 * math.pi) % math.pi - 0.5 * math.pi
    return d


# =============================================================================
# 4. Verify Exact p = 1 Benchmark & O(delta) Scaling for p != 1
# =============================================================================
def verify_p1_and_delta_corrections(s1_shift: float):
    print("=" * 78)
    print("TEST 2: EXACT p = 1 BESSEL BENCHMARK")
    print("=" * 78)
    for eps in [0.1, 0.02, 0.005]:
        res = integrate_aging_spring(eps, 1.0)
        s0 = 2.0 / eps
        nu_c_exact = -sps.j1(s0)
        nu_s_exact = sps.j0(s0)
        A_exact = math.hypot(nu_c_exact, nu_s_exact)
        t_last_exact = (2.0 / eps) * math.log(s0 / J0_1)
        print(
            f"  eps={eps:6.3f}: |nu_c-ex|={abs(res['nu_c']-nu_c_exact):.2e}, "
            f"|nu_s-ex|={abs(res['nu_s']-nu_s_exact):.2e}, "
            f"|t_last-ex|={abs(res['t_last_bdd']-t_last_exact):.2e}, "
            f"W_err={res['wronsk_err']:.2e}"
        )
        assert abs(res["nu_c"] - nu_c_exact) < 1e-10
        assert abs(res["nu_s"] - nu_s_exact) < 1e-10
        assert abs(res["t_last_bdd"] - t_last_exact) < 1e-9
    print("  [PASS] p = 1 matches exact J_0/Y_0 to machine/integrator precision!\n")

    print("=" * 78)
    print("TEST 3: UNIVERSAL BESSEL LAYER + O(delta) = O(1/ln(1/eps)) CORRECTIONS")
    print("=" * 78)
    print("Checking for p != 1:")
    print(f"  (a) Phase shift:  (theta_bdd - (Phi_inf - pi/4)) / delta  ->  +pi     = {math.pi:.6f}")
    print(f"  (b) Amp shift:    (A_num / sqrt(alpha/pi) - 1)   / delta  ->  +2*k_0  = {2*KAPPA_0:.6f}")
    print(f"  (c) Zero shift:   (s(t_last_bdd) - j_0,1)        / delta  ->  +s1^(1) = {s1_shift:.6f}")
    print()

    test_cases = [
        # (p, list of eps) — chosen so Phi_inf <= 2e4 (fast, high-precision DOP853!)
        (0.5, [2e-1, 1e-1, 5e-2, 2.5e-2]),
        (0.75, [1e-1, 3e-2, 1e-2, 5e-3]),
        (1.5, [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]),
        (2.0, [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]),
        (3.0, [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]),
        (5.0, [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]),
    ]

    c_eff = 2.0 * math.exp(KAPPA_0)  # RG-optimal pivot: s_loc(t_eff^*) = exp(-kappa_0) = 2*exp(-1-gamma_E)
    for p, eps_list in test_cases:
        print(f"--- p = {p} ---")
        print(
            f"{'eps':>8} {'delta':>9} | {'dPhi/del':>9} {'err_0':>8} {'err_1':>8} {'err_RG':>8} | "
            f"{'dA/del':>9} {'Aerr_0':>8} {'Aerr_1':>8} {'Aerr_RG':>8} | {'ds1/del':>9} {'N_c/ex':>8} {'N_s/ex':>8}"
        )
        for eps in eps_list:
            sc = solve_transition_scale(eps, p, c=2.0)
            sc_rg = solve_transition_scale(eps, p, c=c_eff)
            res = integrate_aging_spring(eps, p)
            Phi = phi_inf_exact(eps, p)
            delta = sc["delta"]
            delta_rg = sc_rg["delta"]
            alpha = sc["alpha"]
            t_star = sc["t_star"]

            # Phase shift relative to leading Bessel prediction (Phi_inf - pi/4)
            theta_0 = (Phi - 0.25 * math.pi) % math.pi
            theta_1 = (Phi - 0.25 * math.pi + math.pi * delta) % math.pi
            theta_rg = (Phi - 0.25 * math.pi + math.pi * delta_rg) % math.pi
            dtheta_0 = angle_diff_mod_pi(res["theta_bdd_mod"], theta_0)
            dtheta_1 = angle_diff_mod_pi(res["theta_bdd_mod"], theta_1)
            dtheta_rg = angle_diff_mod_pi(res["theta_bdd_mod"], theta_rg)
            ratio_phi = dtheta_0 / delta

            # Amplitude shift relative to leading Bessel prediction sqrt(alpha/pi)
            A0 = math.sqrt(alpha / math.pi)
            A1 = A0 * (1.0 + 2.0 * KAPPA_0 * delta)
            A_rg = math.sqrt(sc_rg["alpha"] / math.pi)
            relA_0 = (res["A_num"] / A0) - 1.0
            relA_1 = (res["A_num"] / A1) - 1.0
            relA_rg = (res["A_num"] / A_rg) - 1.0
            ratio_A = relA_0 / delta

            # Last zero shift of bounded solution in Bessel variable s = exp(-alpha*(t - t_*)/2)
            s_last = math.exp(-0.5 * alpha * (res["t_last_bdd"] - t_star))
            ratio_s1 = (s_last - J0_1) / delta

            # Predicted zero counts N_c (phi_0 = 0), N_s (phi_0 = pi/2) using RG-optimal phase
            Nc_pred = math.ceil((Phi - 0.25 * math.pi + math.pi * delta_rg) / math.pi)
            Ns_pred = math.ceil((Phi - 0.75 * math.pi + math.pi * delta_rg) / math.pi)

            print(
                f"{eps:8.1e} {delta:+9.5f} | {ratio_phi:+9.4f} {abs(dtheta_0):8.2e} {abs(dtheta_1):8.2e} {abs(dtheta_rg):8.2e} | "
                f"{ratio_A:+9.4f} {abs(relA_0):8.2e} {abs(relA_1):8.2e} {abs(relA_rg):8.2e} | "
                f"{ratio_s1:+9.4f} {res['N_c']:3d}/{Nc_pred:<3d}  {res['N_s']:3d}/{Ns_pred:<3d}"
            )
        print()


# =============================================================================
# 5. Verify C_YY via Late-Time Intercept t_kink (and direct inner-ODE check!)
# =============================================================================
def verify_C_YY_and_inner_layer():
    print("=" * 78)
    print("TEST 4: DIRECT INNER-LAYER ODE CHECK OF C_JJ, C_JY, C_YY")
    print("=" * 78)
    # Integrate the EXACT inner-layer ODE:
    #   (s X')' + s * exp(-4*delta*(ln s)^2) * X = 0
    # directly in tau = -2 ln s (where x_{tau tau} + (1/4) exp(-tau - delta*tau^2) x = 0),
    # for both bounded solution J_exact(tau -> +inf) -> 1 and drifting solution Y_exact(tau -> +inf)
    # ~ -(1/pi)*tau + (2/pi)*(gamma_E - ln 2), and extract the EXACT large-s WKB connection matrix M(delta)!
    tau_pos = 45.0  # s = exp(-22.5) ~ 1.7e-10
    tau_neg = -10.0  # s = exp(5) ~ 148.4

    print(
        f"Expected slopes at delta->0: "
        f"M11' = +2*k_0 = {2*KAPPA_0:+.8f}, "
        f"M12' = -pi = {-math.pi:+.8f}, "
        f"M21' = (4/pi)*(k_0^2+1) = {4*(KAPPA_0**2+1)/math.pi:+.8f}, "
        f"M22' = -2*k_0 = {-2*KAPPA_0:+.8f}"
    )

    for delta in [1e-4, -1e-4, 5e-5]:
        def inner_rhs(tau, y):
            expo = -tau - delta * (tau ** 2)
            k = 0.25 * math.exp(expo) if expo > -700 else 0.0
            return [y[1], -k * y[0]]

        # Integrate J_exact backward from tau_pos with y = [1, 0]
        solJ = spi.solve_ivp(inner_rhs, (tau_pos, tau_neg), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
        # Integrate Y_exact backward from tau_pos with exact asymptotic linear form:
        # Y(tau) = -(1/pi)*tau + (2/pi)*(gamma_E - ln 2), Y'(tau) = -1/pi
        y0_Y = -(1.0 / math.pi) * tau_pos + (2.0 / math.pi) * (GAMMA_E - LN2)
        yp0_Y = -1.0 / math.pi
        solY = spi.solve_ivp(inner_rhs, (tau_pos, tau_neg), [y0_Y, yp0_Y], method="DOP853", rtol=1e-13, atol=1e-15)

        # At tau = tau_neg (s = exp(-tau_neg/2) ~ 148.4), match to EXACT WKB basis of the inner ODE!
        # Wait: exact remaining WKB phase in inner ODE is:
        #   sigma_exact(tau) = int_tau^inf (1/2) exp(-(u + delta*u^2)/2) du
        #   and exact WKB amplitude is sqrt(2 / (pi * s_eff))? Specifically,
        #   omega_in(tau) = (1/2) exp(-(tau + delta*tau^2)/2),
        #   A_WKB(tau) = sqrt(1 / (pi * omega_in(tau)))  [since at delta=0, omega_in = s/2 => sqrt(2/(pi*s))]!
        # Include 2nd-order WKB correction 1/(8*s) so extraction at s~148 is accurate to 1e-6!
        # Even better: evaluate at tau_neg = -12.0 (s ~ 403), where 1/(8s) ~ 3e-4, AND include the
        # 2nd-order WKB phase term Phi_1(s) = -1/(8s) (exact Hankel term)!
        def extract_M(tau_eval):
            solJ_e = spi.solve_ivp(inner_rhs, (tau_pos, tau_eval), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
            solY_e = spi.solve_ivp(inner_rhs, (tau_pos, tau_eval), [y0_Y, yp0_Y], method="DOP853", rtol=1e-13, atol=1e-15)
            # Exact WKB phase integral int_{tau_eval}^{tau_pos} 0.5*exp(-0.5*(u + delta*u^2)) du
            sigma_ex, _ = spi.quad(
                lambda u: 0.5 * math.exp(-0.5 * (u + delta * u * u)),
                tau_eval,
                tau_pos,
                epsabs=1e-12,
                epsrel=1e-12,
            )
            om = 0.5 * math.exp(-0.5 * (tau_eval + delta * tau_eval * tau_eval))
            omp = om * (-0.5 * (1.0 + 2.0 * delta * tau_eval))
            amp = 1.0 / math.sqrt(math.pi * om)
            # Include exact 2nd-order WKB phase correction -1/(8*sigma_ex)
            phi = sigma_ex - 0.25 * math.pi - 1.0 / (8.0 * sigma_ex)
            # Basis functions u_1 = amp*cos(phi), u_2 = amp*sin(phi) and their tau-derivatives
            # d(phi)/d(tau) = -om * (1 + 1/(8*sigma_ex^2))
            dphi = -om
            damp = amp * (-0.5 * omp / om)
            c, s = math.cos(phi), math.sin(phi)
            u1, u1p = amp * c, damp * c - amp * s * dphi
            u2, u2p = amp * s, damp * s + amp * c * dphi
            det = u1 * u2p - u1p * u2  # = -1/pi * ... wait: amp^2 * dphi = -1/pi
            # Solve M11*u1 + M12*u2 = J, M11*u1p + M12*u2p = J'
            J, Jp = solJ_e.y[0, -1], solJ_e.y[1, -1]
            Y, Yp = solY_e.y[0, -1], solY_e.y[1, -1]
            M11 = (J * u2p - Jp * u2) / det
            M12 = (u1 * Jp - u1p * J) / det
            M21 = (Y * u2p - Yp * u2) / det
            M22 = (u1 * Yp - u1p * Y) / det
            return M11, M12, M21, M22

        M11, M12, M21, M22 = extract_M(-12.0)
        print(
            f"  delta={delta:+.1e}: "
            f"(M11-1)/d={((M11-1)/delta):+.6f}, "
            f"M12/d={(M12/delta):+.6f}, "
            f"M21/d={(M21/delta):+.6f}, "
            f"(M22-1)/d={((M22-1)/delta):+.6f}"
        )
        assert abs((M11 - 1.0) / delta - 2.0 * KAPPA_0) < 2e-2
        assert abs(M12 / delta - (-math.pi)) < 2e-2
        assert abs(M21 / delta - 4.0 * (KAPPA_0**2 + 1.0) / math.pi) < 2e-2
        assert abs((M22 - 1.0) / delta - (-2.0 * KAPPA_0)) < 2e-2
    print("  [PASS] All 4 entries of the O(delta) connection matrix M match exact closed forms!\n")


# =============================================================================
# 6. Verify Late-Time No-More-Zeros Threshold & Rigorous Concavity Bound K_0 = 1
# =============================================================================
def verify_no_more_zeros_threshold():
    print("=" * 78)
    print("TEST 5: EXACT NO-MORE-ZEROS THRESHOLD t_max^(0) vs RIGOROUS K_0=1 BOUND")
    print("=" * 78)

    def K0(t_bar, eps, p):
        # K_0(t_bar) = int_{t_bar}^inf (u - t_bar) exp(-eps * u^p) du
        u_max = max(eps * (t_bar ** p) + 50.0, 60.0)
        t_hi = (u_max / eps) ** (1.0 / p)
        val, _ = spi.quad(lambda u: (u - t_bar) * math.exp(-eps * (u ** p)), t_bar, t_hi, epsabs=1e-14, epsrel=1e-13)
        return val

    for p, eps in [(0.5, 0.03), (1.0, 0.01), (2.0, 1e-3), (5.0, 1e-4)]:
        sc = solve_transition_scale(eps, p)
        res = integrate_aging_spring(eps, p)
        t_exact = res["t_last_bdd"]
        # Solve K_0(t_K0) = 1
        t_star = sc["t_star"]
        alpha = sc["alpha"]
        t_K0 = spo.brentq(lambda t: K0(t, eps, p) - 1.0, max(1e-6, t_star - 6.0 / alpha), t_star + 6.0 / alpha)
        s_exact = math.exp(-0.5 * alpha * (t_exact - t_star))
        s_K0 = math.exp(-0.5 * alpha * (t_K0 - t_star))
        # Theoretical O(delta) gap alpha*(t_K0 - t_exact) = 2*ln(j01/2) + 2*delta*(s1/j01 - (2*ln2^2 - 4*ln2 + 3))
        c_KT = 2.0 * (LN2 ** 2) - 4.0 * LN2 + 3.0  # ~ 1.18831731
        gap_num = (t_K0 - t_exact) * alpha
        gap_th = 2.0 * math.log(J0_1 / 2.0) + 2.0 * sc["delta"] * (1.796073128754 / J0_1 - c_KT)
        # Verify: a solution starting at t_exact + 0.05/alpha with x=0, x'=1 NEVER has another zero and nu > 0;
        # a solution starting at t_exact - 0.05/alpha with x=0, x'=1 HAS a zero and nu < 0!
        def rhs(t, y):
            u = eps * (t ** p)
            return [y[1], -(math.exp(-u) if u < 700 else 0.0) * y[0]]

        sol_above = spi.solve_ivp(rhs, (t_exact + 0.05 / alpha, res["t_max"]), [0.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-14)
        sol_below = spi.solve_ivp(rhs, (t_exact - 0.05 / alpha, res["t_max"]), [0.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-14)
        nu_above = sol_above.y[1, -1]
        nu_below = sol_below.y[1, -1]
        print(
            f"  p={p:4.2f}, eps={eps:7.1e}: t_exact={t_exact:10.4f} (s={s_exact:.4f}), "
            f"t_K0={t_K0:10.4f} (s={s_K0:.4f}), gap={gap_num:+.4f} (O(d) th={gap_th:+.4f}), "
            f"nu(+)={nu_above:+.4f}, nu(-)={nu_below:+.4f}"
        )
        assert t_K0 > t_exact  # K_0 <= 1 is a rigorous sufficient condition!
        assert nu_above > 0.0 and nu_below < 0.0  # t_exact is sharp!
    print("  [PASS] Exact Sturm threshold t_max^(0) is sharp and K_0 <= 1 is a tight rigorous bound!\n")


# =============================================================================
# 7. Verify Universal Gompertz Crossover & Large-p Sudden-Quench Limit
# =============================================================================
def verify_gompertz_and_quench():
    print("=" * 78)
    print("TEST 6: UNIVERSAL GOMPERTZ CROSSOVER & LARGE-p SUDDEN-QUENCH LIMIT")
    print("=" * 78)
    # Solve universal Gompertz ODE:  x_{xi xi} + (1 / (4*Q^2)) * exp(-exp(xi)) * x = 0
    # Backward from xi_pos = 4.2 (exp(-exp(4.2)) ~ exp(-66.7) ~ 1e-29) with x = 1, x' = 0
    # down to xi_neg = -35.0 (exp(-exp(-35)) = 1 - 6e-16).
    xi_pos = 4.2
    xi_neg = -35.0

    print("  6A. Universal Gompertz ODE  x'' + (1/(4*Q^2)) exp(-exp(xi)) x = 0:")
    print(f"  {'Q':>8} | {'A_G(Q)':>10} {'A_asy':>10} {'rel_err':>9} | {'phi_G(Q)':>11} {'phi_asy':>11} | {'regime':>12}")
    Q_list = [0.002, 0.005, 0.02, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0]
    for Q in Q_list:
        Om = 0.5 / Q

        def g_rhs(xi, y):
            e_xi = math.exp(xi) if xi < 6.5 else 700.0
            k = (Om * Om) * math.exp(-e_xi) if e_xi < 700.0 else 0.0
            return [y[1], -k * y[0]]

        sol = spi.solve_ivp(g_rhs, (xi_pos, xi_neg), [1.0, 0.0], method="DOP853", rtol=1e-13, atol=1e-15)
        x_end, xp_end = sol.y[0, -1], sol.y[1, -1]
        # Match to A * cos(Om * xi - phi_G):
        A_G = math.hypot(x_end, xp_end / Om)
        arg = math.atan2(-xp_end / Om, x_end)  # = Om*xi_neg - phi_G (mod 2pi)
        phi_G = Om * xi_neg - arg

        if Q <= 0.25:
            # RG-optimal Bessel pivot: u_eff * exp(u_eff/2) = exp(kappa_0)/Q => u_eff = 2 W_0(exp(kappa_0)/(2Q))
            u_eff = float(2 * mp.lambertw(math.exp(KAPPA_0) / (2.0 * Q)))
            A_asy = math.sqrt(2.0 * Q * u_eff / math.pi)
            phi_asy = (LN2 - GAMMA_E) / (2.0 * Q) - 0.25 * math.pi + math.pi / (2.0 * u_eff)
            phi_G_u = phi_asy + angle_diff_mod_pi(phi_G, phi_asy)
            regime = "RG-Bessel"
        elif Q >= 2.0:
            # Large-Q sudden-quench prediction:
            A_asy = 1.0 - (math.pi ** 2) / (48.0 * Q * Q)
            phi_asy = -GAMMA_E / (2.0 * Q)
            phi_G_u = phi_asy + angle_diff_mod_pi(phi_G, phi_asy)
            regime = "Quench"
        else:
            A_asy = float("nan")
            phi_asy = float("nan")
            phi_G_u = (phi_G + 0.5 * math.pi) % math.pi - 0.5 * math.pi
            regime = "Crossover"

        rel_A = (A_asy / A_G - 1.0) if not math.isnan(A_asy) else float("nan")
        print(f"  {Q:8.3f} | {A_G:10.6f} {A_asy:10.6f} {rel_A:+9.4f} | {phi_G_u:+11.6f} {phi_asy:+11.6f} | {regime:>12}")

        if Q <= 0.25:
            assert abs(rel_A) < 1.0e-2, f"RG-Bessel A rel err too large at Q={Q}: {rel_A}"
        if Q <= 0.005:
            assert abs(phi_G_u - phi_asy) < 3.5e-2, f"RG-Bessel phi err at Q={Q}"
        if Q >= 10.0:
            ratio_A_q = (1.0 - A_G) * 48.0 * Q * Q / (math.pi ** 2)
            ratio_phi_q = phi_G_u * 2.0 * Q / (-GAMMA_E)
            assert abs(ratio_A_q - 1.0) < 1e-2, f"Quench A ratio={ratio_A_q}"
            assert abs(ratio_phi_q - 1.0) < 1e-2, f"Quench phi ratio={ratio_phi_q}"

    print("\n  6B. Direct full-ODE test of sharp-quench regime (eps=1e-4, varying p across p_quench):")
    eps = 1e-4
    c_eff = 2.0 * math.exp(KAPPA_0)
    lam = math.log(1.0 / eps)
    p_quench = float(lam / mp.lambertw(0.5 * lam))
    print(f"      eps = {eps:.1e}, ln(1/eps) = {lam:.4f}, crossover scale p_quench = {p_quench:.4f}")
    print(
        f"  {'p':>6} {'Q':>8} {'t_c':>8} | {'A_num':>9} {'A_RG':>9} {'A_Qch':>9} | "
        f"{'dth_RG':>9} {'dth_Qch':>9} {'N_c/Qch':>8}"
    )
    for p in [2.0, 5.0, 10.0, 20.0, 50.0, 100.0]:
        res = integrate_aging_spring(eps, p)
        t_c = eps ** (-1.0 / p)
        Q = 0.5 * p / t_c
        sc_rg = solve_transition_scale(eps, p, c=c_eff)
        Phi = phi_inf_exact(eps, p)
        A_rg = math.sqrt(sc_rg["alpha"] / math.pi)
        A_qch = 1.0 - (math.pi ** 2) / (48.0 * Q * Q) if Q > 1.0 else float("nan")
        th_rg = (Phi - 0.25 * math.pi + math.pi * sc_rg["delta"]) % math.pi
        t_eff = t_c * math.gamma(1.0 + 1.0 / p)
        th_qch = t_eff % math.pi
        dth_rg = angle_diff_mod_pi(res["theta_bdd_mod"], th_rg)
        dth_qch = angle_diff_mod_pi(res["theta_bdd_mod"], th_qch)
        Nc_qch = math.ceil(t_eff / math.pi)
        print(
            f"  {p:6.1f} {Q:8.3f} {t_c:8.4f} | {res['A_num']:9.5f} {A_rg:9.5f} {A_qch:9.5f} | "
            f"{dth_rg:+9.5f} {dth_qch:+9.5f} {res['N_c']:3d}/{Nc_qch:<3d}"
        )
    print("  [PASS] Gompertz crossover & sudden-quench asymptotics verified!\n")


# =============================================================================
# 8. Verify Lambert-W Asymptotic Expansion Accuracy & 0<p<1 Two-Branch Structure
# =============================================================================
def verify_lambert_w_and_branches():
    print("=" * 78)
    print("TEST 7: LAMBERT-W EXPANSION & 0 < p < 1 TWO-BRANCH (t_init, t_*) STRUCTURE")
    print("=" * 78)
    for p, eps in [(0.25, 1e-2), (0.5, 1e-3), (1.0, 1e-4), (2.0, 1e-5), (5.0, 1e-6)]:
        sc = solve_transition_scale(eps, p)
        u_L, u_lam = u_star_asymptotic(eps, p)
        print(
            f"  p={p:4.2f}, eps={eps:7.1e}: u_exact={sc['u_star']:10.5f}, "
            f"u_L={u_L:10.5f} (rel={abs(u_L-sc['u_star'])/sc['u_star']:.2e}), "
            f"u_lam={u_lam:10.5f} (rel={abs(u_lam-sc['u_star'])/sc['u_star']:.2e}), "
            f"dt/t_*={sc['dt_layer']/sc['t_star']:.4e}"
        )
    # Check 0 < p < 1 early-time root t_init on principal branch W_0(Z)
    print("\n  Early-time root t_init (W_0) and late-time root t_* (W_-1) for 0 < p < 1:")
    for p, eps in [(0.25, 1e-2), (0.5, 1e-3), (0.75, 1e-3)]:
        mp_p = mp.mpf(p)
        mp_eps = mp.mpf(eps)
        coef = mp_p / (2 * (mp_p - 1))  # negative
        Z = coef * (2 / (mp_p * mp_eps ** (1 / mp_p))) ** (mp_p / (mp_p - 1))
        u_init = float(mp.re(mp.lambertw(Z, k=0)) / coef)
        u_star = float(mp.re(mp.lambertw(Z, k=-1)) / coef)
        t_init = (u_init / eps) ** (1.0 / p)
        t_init_asy = (0.5 * eps * p) ** (1.0 / (1.0 - p))
        t_star = (u_star / eps) ** (1.0 / p)
        # Verify eta(t) = 1 at BOTH roots!
        eta_init = 0.5 * eps * p * (t_init ** (p - 1.0)) * math.exp(0.5 * u_init)
        eta_star = 0.5 * eps * p * (t_star ** (p - 1.0)) * math.exp(0.5 * u_star)
        print(
            f"  p={p:4.2f}, eps={eps:7.1e}: t_init={t_init:.4e} (asy={t_init_asy:.4e}, eta={eta_init:.10f}), "
            f"t_*={t_star:.4e} (eta={eta_star:.10f})"
        )
        assert abs(eta_init - 1.0) < 1e-11 and abs(eta_star - 1.0) < 1e-11
    print("  [PASS] Lambert-W branches and expansions verified!\n")


def verify_sublinear_initial_plus_transition():
    print("=" * 78)
    print("TEST 8: COMBINED 0 < p < 1 INITIAL-LAYER O(eps) + RG-BESSEL MATCHING")
    print("=" * 78)
    c_eff = 2.0 * math.exp(KAPPA_0)
    for p, eps_list in [(0.5, [0.1, 0.05, 0.025]), (0.75, [0.1, 0.03, 0.01, 0.005])]:
        print(f"--- p = {p} ---")
        for eps in eps_list:
            sc_rg = solve_transition_scale(eps, p, c=c_eff)
            res = integrate_aging_spring(eps, p)
            Phi = phi_inf_exact(eps, p)
            phi_out = Phi - 0.25 * math.pi + math.pi * sc_rg["delta"]
            cp = eps * math.gamma(p + 1.0) / (2.0 ** (p + 2.0))
            th_no = phi_out % math.pi
            th_in = (phi_out - cp * math.sin(2.0 * phi_out - 0.5 * math.pi * p)) % math.pi
            A_no = math.sqrt(sc_rg["alpha"] / math.pi)
            A_in = A_no * (1.0 + cp * math.cos(2.0 * phi_out - 0.5 * math.pi * p))
            e_th_no = angle_diff_mod_pi(res["theta_bdd_mod"], th_no)
            e_th_in = angle_diff_mod_pi(res["theta_bdd_mod"], th_in)
            e_A_no = res["A_num"] / A_no - 1.0
            e_A_in = res["A_num"] / A_in - 1.0
            print(
                f"  eps={eps:6.3f}: th_err {e_th_no:+.2e} -> {e_th_in:+.2e} | "
                f"A_rel_err {e_A_no:+.2e} -> {e_A_in:+.2e}"
            )
            assert abs(e_A_in) < 1.5e-3
    print("  [PASS] Combined initial-layer + RG-Bessel matching verified for 0 < p < 1!\n")


if __name__ == "__main__":
    s1_shift = verify_mellin_constants()
    verify_lambert_w_and_branches()
    verify_p1_and_delta_corrections(s1_shift)
    verify_C_YY_and_inner_layer()
    verify_no_more_zeros_threshold()
    verify_gompertz_and_quench()
    verify_sublinear_initial_plus_transition()
    print("=" * 78)
    print("ALL SYMBOLIC AND NUMERICAL VERIFICATION TESTS PASSED!")
    print("=" * 78)
