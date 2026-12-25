/**
 * Renormalization Group Analysis of the Generalized Aging Spring
 * Interactive Time-Scale & RG Observable Explorer + UI Enhancements
 *
 * Pure client-side JavaScript (zero dependencies beyond KaTeX auto-render).
 * Exports pure mathematical routines when loaded in Node.js for automated
 * verification against Python/SciPy/mpmath reference values.
 */
(function (root) {
  'use strict';

  // =========================================================================
  // 1. Verified Mathematical Constants (matching REPORT.md & verify_all.py)
  // =========================================================================
  const EULER_GAMMA = 0.5772156649015329;
  const KAPPA_0 = 1.0 + EULER_GAMMA - Math.LN2;          // 0.8840684843420737
  const C_EFF = Math.exp(1.0 + EULER_GAMMA);             // 4.8414567939610665
  const J01 = 2.4048255576957728;                        // First positive root of J_0
  const S1_1 = 1.796073128754;                           // Exact O(delta) last-zero shift
  const C_KT = 2.0 * Math.LN2 * Math.LN2 - 4.0 * Math.LN2 + 3.0; // 1.1883173093622116
  const INV_E = Math.exp(-1.0);
  const GOMPERTZ_A1 = 0.764760;
  const GOMPERTZ_PHI1 = -0.227112;

  // Lanczos approximation (g = 7, n = 9) — < 1e-14 relative error for Re(z) > 0
  const LANCZOS_P = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7
  ];

  /** Natural logarithm of Gamma(z) for z > 0. */
  function lnGamma(z) {
    if (z <= 0) return NaN;
    if (z < 0.5) {
      return Math.log(Math.PI / Math.sin(Math.PI * z)) - lnGamma(1.0 - z);
    }
    const zm = z - 1.0;
    let x = LANCZOS_P[0];
    for (let i = 1; i < LANCZOS_P.length; i++) {
      x += LANCZOS_P[i] / (zm + i);
    }
    const t = zm + 7.5;
    return 0.5 * Math.log(2.0 * Math.PI) + (zm + 0.5) * Math.log(t) - t + Math.log(x);
  }

  /** Gamma(z) for z > 0. */
  function gamma(z) {
    return Math.exp(lnGamma(z));
  }

  /**
   * Principal branch Lambert W_0(z) for z >= -1/e.
   * Uses asymptotic / branch-point initial guess + Halley iteration to ~1e-15.
   */
  function lambertW0(z) {
    if (!Number.isFinite(z) || z < -INV_E - 1e-15) return NaN;
    if (z === 0) return 0.0;
    if (z <= -INV_E) return -1.0;

    let w;
    if (z < -0.3) {
      const p = Math.sqrt(Math.max(0, 2.0 * (Math.E * z + 1.0)));
      w = -1.0 + p - (p * p) / 3.0 + (11.0 * p * p * p) / 72.0;
    } else if (z < 1.0) {
      w = z * (1.0 - z + 1.5 * z * z);
    } else {
      const l1 = Math.log(z);
      const l2 = Math.log(l1);
      w = l1 - l2 + l2 / l1;
    }

    for (let i = 0; i < 40; i++) {
      const ew = Math.exp(w);
      const wew = w * ew;
      const f = wew - z;
      const denom = ew * (w + 1.0) - ((w + 2.0) * f) / (2.0 * w + 2.0);
      const dw = f / denom;
      w -= dw;
      if (Math.abs(dw) <= 1e-15 * Math.abs(w)) break;
    }
    return w;
  }

  /**
   * Lower real branch Lambert W_{-1}(z) for -1/e <= z < 0.
   * Uses log-space Newton iteration for small |z| and Halley near -1/e (~1e-15).
   */
  function lambertWm1(z) {
    if (!Number.isFinite(z) || z >= 0 || z < -INV_E - 1e-15) return NaN;
    if (z <= -INV_E) return -1.0;

    if (z > -0.3) {
      // Solve w + ln(-w) = ln(-z) directly — immune to underflow down to z = -1e-300
      const l1 = Math.log(-z);
      const l2 = Math.log(-l1);
      let w = l1 - l2 + l2 / l1;
      for (let i = 0; i < 30; i++) {
        const f = w + Math.log(-w) - l1;
        const df = 1.0 + 1.0 / w;
        const dw = f / df;
        w -= dw;
        if (Math.abs(dw) <= 1e-15 * Math.abs(w)) break;
      }
      return w;
    }

    const p = Math.sqrt(Math.max(0, 2.0 * (Math.E * z + 1.0)));
    let w = -1.0 - p - (p * p) / 3.0 - (11.0 * p * p * p) / 72.0;
    for (let i = 0; i < 40; i++) {
      const ew = Math.exp(w);
      const wew = w * ew;
      const f = wew - z;
      const denom = ew * (w + 1.0) - ((w + 2.0) * f) / (2.0 * w + 2.0);
      const dw = f / denom;
      w -= dw;
      if (w >= -1.0) w = -1.0 - 1e-12;
      if (Math.abs(dw) <= 1e-15 * Math.abs(w)) break;
    }
    return w;
  }

  /**
   * Rescaled upper incomplete gamma H(a, x) = x^(1 - a) * exp(x) * Gamma(a, x).
   * Overflow-free for arbitrarily large x (e.g. x > 700).
   */
  function upperGammaScaled(a, x) {
    if (x <= 0) return Infinity;
    if (x >= a + 1.0) {
      // Modified Lentz algorithm for Legendre continued fraction:
      // Gamma(a, x) = x^a * e^-x / (x + 1 - a - 1*(1-a)/(x + 3 - a - ...))
      const TINY = 1e-300;
      let b = x + 1.0 - a;
      let c = 1.0 / TINY;
      let d = 1.0 / b;
      let h = d;
      for (let i = 1; i <= 250; i++) {
        const an = -i * (i - a);
        b += 2.0;
        d = an * d + b;
        if (Math.abs(d) < TINY) d = TINY;
        c = b + an / c;
        if (Math.abs(c) < TINY) c = TINY;
        d = 1.0 / d;
        const del = d * c;
        h *= del;
        if (Math.abs(del - 1.0) < 1e-15) break;
      }
      return x * h;
    }
    // Lower incomplete gamma series: P(a, x) = e^-x x^a / Gamma(a) * sum x^k / (a)_k+1
    let ap = a;
    let term = 1.0 / a;
    let sum = term;
    for (let n = 1; n <= 250; n++) {
      ap += 1.0;
      term *= x / ap;
      sum += term;
      if (Math.abs(term) < Math.abs(sum) * 1e-15) break;
    }
    const lnGamA = lnGamma(a);
    const P = sum * Math.exp(-x + a * Math.log(x) - lnGamA);
    const Q = Math.max(0.0, 1.0 - P);
    return Q * Math.exp(lnGamA + x + (1.0 - a) * Math.log(x));
  }

  /**
   * Exact Krisner-Troy integral threshold t*_KT solving I(t*_KT) = 1 (Eqs. 2-3):
   *   I(u) = (1 / (p * eps^(2/p))) * [Gamma(2/p, u) - u^(1/p) * Gamma(1/p, u)] = 1.
   * Uses the exact small-u Taylor series / quadratic shortcut for tiny u = eps t^p
   * (eliminating subtraction loss at large p) and solves in ln(u) space to ~1e-13.
   */
  function ktThreshold(p, eps) {
    const lnEps = Math.log(eps);
    const a = 1.0 / p;
    const a2 = 2.0 * a;

    // Check I(0) = Gamma(2/p) / (p * eps^(2/p))
    const lnI0 = lnGamma(a2) - Math.log(p) - a2 * lnEps;
    if (lnI0 <= 0.0) return 0.0;

    const I0 = lnI0 < 600.0 ? Math.exp(lnI0) : Infinity;
    const tEff = lnI0 < 600.0 ? Math.exp(lnGamma(1.0 + a) - a * lnEps) : Infinity;

    // Exact machine-precision quadratic shortcut when u = eps * t^p < 1e-16
    if (Number.isFinite(I0) && Number.isFinite(tEff)) {
      const disc = tEff * tEff - 2.0 * (I0 - 1.0);
      if (disc >= 0.0) {
        const tQuad = (2.0 * (I0 - 1.0)) / (tEff + Math.sqrt(disc));
        if (tQuad > 0.0) {
          const lnUQuad = lnEps + p * Math.log(tQuad);
          if (lnUQuad < -37.0) {
            return tQuad;
          }
        }
      }
    }

    function logIOfLnU(lnU) {
      // For tiny u <= 1e-4, exact finite-integral series:
      //   I(t) = I(0) - t * t_eff + t^2 * sum_{k>=0} (-u)^k / (k! * (k*p + 1) * (k*p + 2))
      if (lnU <= -9.210340371976182 && Number.isFinite(I0)) {
        const u = Math.exp(lnU);
        const t = Math.exp((lnU - lnEps) / p);
        let term = 1.0;
        let sum = 0.5;
        for (let k = 1; k <= 30; k++) {
          term *= -u / k;
          const add = term / ((k * p + 1.0) * (k * p + 2.0));
          sum += add;
          if (Math.abs(add) <= 1e-16 * Math.abs(sum)) break;
        }
        const val = I0 - t * tEff + t * t * sum;
        if (val > 0.0) return Math.log(val);
      }

      const u = Math.exp(lnU);
      const H1 = upperGammaScaled(a, u);
      const H2 = upperGammaScaled(a2, u);
      let diff = H2 - H1;
      if (diff <= 1e-14 * H2) {
        // Large-u asymptotic fallback: H(2a,u) - H(a,u) ~ (a/u) * [1 + (3a - 3)/u]
        diff = (a / u) * (1.0 + (3.0 * a - 3.0) / u);
      }
      return -u + (a2 - 1.0) * lnU + Math.log(diff) - Math.log(p) - a2 * lnEps;
    }

    // Bracket root of monotonically decreasing logIOfLnU(lnU) = 0 in ln(u) space
    let lo = -25.0;
    let hi = Math.log(Math.max(1.0, a2));
    while (logIOfLnU(hi) > 0.0 && hi < 16.0) {
      lo = hi;
      hi += Math.LN2;
    }
    while (logIOfLnU(lo) < 0.0 && lo > -1000.0) {
      hi = lo;
      lo -= 8.0;
    }

    // Secant + bisection hybrid in ln(u) space
    let fLo = logIOfLnU(lo);
    let fHi = logIOfLnU(hi);
    for (let iter = 0; iter < 120; iter++) {
      let mid = 0.5 * (lo + hi);
      if (fLo !== fHi && iter % 2 === 1) {
        const sec = lo + (hi - lo) * (fLo / (fLo - fHi));
        if (sec > lo + 0.05 * (hi - lo) && sec < hi - 0.05 * (hi - lo)) {
          mid = sec;
        }
      }
      const fMid = logIOfLnU(mid);
      if (Math.abs(fMid) < 1e-13 || Math.abs(hi - lo) <= 1e-13 * (1.0 + Math.abs(mid))) {
        return Math.exp((mid - lnEps) / p);
      }
      if (fMid > 0.0) {
        lo = mid;
        fLo = fMid;
      } else {
        hi = mid;
        fHi = fMid;
      }
    }
    return Math.exp((0.5 * (lo + hi) - lnEps) / p);
  }

  /**
   * Solve alpha(t_c) / (c * omega(t_c)) = 1  <=>  v + (p - 1) ln(v) = R_c
   * where v = (p/2) * eps * t_c^p = (1/2) * alpha(t_c) * t_c (Eq. 21).
   * Uses Lambert W_0 (p > 1) and W_{-1} (0 < p < 1) with overflow-free
   * log-space Newton polishing near p = 1.
   */
  function computePivotScale(p, eps, cParam) {
    const lnEps = Math.log(eps);
    const Rc = Math.log(cParam / (p * eps)) + (p - 1.0) * Math.log(0.5 * cParam);

    // Exact p = 1 closed form
    if (Math.abs(p - 1.0) < 1e-12) {
      const v = Math.log(cParam / eps);
      if (v <= 0) return { valid: false, t: 0, alpha: eps, delta: 0, v: 0, u: 0 };
      const u = 2.0 * v;
      const t = u / eps;
      return { valid: true, t, alpha: eps, delta: 0.0, v, u };
    }

    let v;
    if (p > 1.0) {
      const lnZ = Rc / (p - 1.0) - Math.log(p - 1.0);
      if (lnZ < 600 && lnZ > -600) {
        v = (p - 1.0) * lambertW0(Math.exp(lnZ));
      } else if (lnZ >= 600) {
        // Large positive lnZ: w + ln(w) = lnZ => w ~ lnZ - ln(lnZ)
        const w0 = lnZ - Math.log(lnZ);
        v = (p - 1.0) * w0;
      } else {
        v = (p - 1.0) * Math.exp(lnZ);
      }
      // Polish v + (p - 1) ln(v) = Rc in log-v for full 15-digit accuracy
      let lv = Math.log(Math.max(v, 1e-300));
      for (let i = 0; i < 30; i++) {
        const ev = Math.exp(lv);
        const f = ev + (p - 1.0) * lv - Rc;
        const df = ev + (p - 1.0);
        const dlv = f / df;
        lv -= dlv;
        if (Math.abs(dlv) < 1e-15) break;
      }
      v = Math.exp(lv);
    } else {
      // 0 < p < 1: f(v) = v - (1 - p) ln(v) has minimum at v_min = 1 - p
      const q = 1.0 - p;
      const fMin = q * (1.0 - Math.log(q));
      if (Rc < fMin - 1e-14) {
        return { valid: false, t: NaN, alpha: NaN, delta: NaN, v: NaN, u: NaN };
      }
      if (Rc <= fMin + 1e-14) {
        v = q;
      } else {
        const lnAbsZ = -Rc / q - Math.log(q);
        if (lnAbsZ > -600 && lnAbsZ < 0) {
          v = -q * lambertWm1(-Math.exp(lnAbsZ));
        } else {
          // Very small |Z| (near p -> 1^- or tiny eps): v ~ Rc + q ln(Rc)
          v = Math.max(q * 1.5, Rc + q * Math.log(Math.max(Rc, 1.5)));
        }
        // Polish upper branch v >= q
        for (let i = 0; i < 40; i++) {
          const f = v - q * Math.log(v) - Rc;
          const df = 1.0 - q / v;
          const dv = f / df;
          v -= dv;
          if (v <= q) v = q + 1e-12;
          if (Math.abs(dv) <= 1e-15 * v) break;
        }
      }
    }

    const u = (2.0 / p) * v;
    const lnT = (Math.log(u) - lnEps) / p;
    const t = Math.exp(lnT);
    const alpha = p * Math.exp(lnEps + (p - 1.0) * lnT);
    const delta = (p - 1.0) / (4.0 * v);
    return { valid: true, t, alpha, delta, v, u };
  }

  /**
   * Apparent early WKB breakdown artifact t_{WKB,1} for 0 < p < 1 (W_0 branch
   * of Eq. 21 with c = 2, scaling as (0.5 * eps * p)^(1/(1 - p))).
   */
  function computeEarlyWkb1(p, eps) {
    if (p >= 1.0) return null;
    const q = 1.0 - p;
    const lnEps = Math.log(eps);
    const Rc = Math.log(2.0 / (p * eps));
    const fMin = q * (1.0 - Math.log(q));
    if (Rc < fMin) return null;

    const lnAbsZ = -Rc / q - Math.log(q);
    let lnV;
    if (lnAbsZ > -600) {
      const v0 = -q * lambertW0(-Math.exp(lnAbsZ));
      lnV = Math.log(v0);
    } else {
      // Exact fixed-point iteration in log-space: ln(v) = (v - Rc) / q
      lnV = -Rc / q;
      for (let i = 0; i < 12; i++) {
        const vEst = lnV > -700 ? Math.exp(lnV) : 0.0;
        lnV = (vEst - Rc) / q;
      }
    }
    // Refine ln(v) if exp(lnV) is representable
    if (lnV > -700) {
      for (let i = 0; i < 20; i++) {
        const ev = Math.exp(lnV);
        const f = ev - q * lnV - Rc;
        const df = ev - q;
        const dl = f / df;
        lnV -= dl;
        if (Math.abs(dl) < 1e-15) break;
      }
    }
    const lnU = Math.log(2.0 / p) + lnV;
    const lnT = (lnU - lnEps) / p;
    return { log10T: lnT / Math.LN10, t: lnT > -700 ? Math.exp(lnT) : 0.0 };
  }

  /**
   * Complete global time-scale & RG observable evaluator for (p, eps).
   */
  function computeObservables(p, eps) {
    const lnEps = Math.log(eps);
    const lnInvEps = -lnEps;

    const tAge = Math.exp(lnInvEps / p);
    const tDeph = Math.exp(lnInvEps / (p + 1.0));
    const tRG1 = Math.exp((2.0 * lnInvEps) / (2.0 * p + 1.0));
    const kappa = tAge / p;
    const quenchQ = 0.5 / kappa;
    const pQuench = lnInvEps > 0 ? lnInvEps / lambertW0(0.5 * lnInvEps) : NaN;

    const lnGamma1p = lnGamma(1.0 + 1.0 / p);
    const phiInf = Math.exp(lnGamma1p + (Math.LN2 + lnInvEps) / p);
    const tEffQuench = Math.exp(lnGamma1p + lnInvEps / p);

    const epsCrit = p < 1.0 ? (2.0 / p) * Math.pow((1.0 - p) / Math.E, 1.0 - p) : null;
    const isNonAdiabatic = p < 1.0 && eps >= epsCrit;

    const pivotStar = isNonAdiabatic ? { valid: false } : computePivotScale(p, eps, 2.0);
    const pivotEff = isNonAdiabatic ? { valid: false } : computePivotScale(p, eps, C_EFF);
    const wkb1 = p < 1.0 && !isNonAdiabatic ? computeEarlyWkb1(p, eps) : null;

    const tKT = ktThreshold(p, eps);
    const tStar = pivotStar.valid ? pivotStar.t : null;
    const alphaStar = pivotStar.valid ? pivotStar.alpha : null;
    const delta = pivotStar.valid ? pivotStar.delta : null;
    const deltaT = alphaStar ? 1.0 / alphaStar : null;

    const tEffRG = pivotEff.valid ? pivotEff.t : null;
    const alphaEff = pivotEff.valid ? pivotEff.alpha : null;
    const deltaEff = pivotEff.valid ? pivotEff.delta : null;

    // Initial-layer SU(1,1) jump: eps * kappa_p * cos(pi*p/2), kappa_p = Gamma(p+1)/2^(p+2)
    const lnEpsKappaP = lnEps + lnGamma(p + 1.0) - (p + 2.0) * Math.LN2;
    const su11Valid = kappa > 0.5 && lnEpsKappaP < -0.2;
    const epsKappaP = su11Valid ? Math.exp(lnEpsKappaP) : NaN;
    const nearestIntP = Math.round(p);
    const isOddIntP = Math.abs(p - nearestIntP) < 1e-12 && nearestIntP % 2 === 1;
    const cosHalfPiP = isOddIntP ? 0.0 : Math.cos(0.5 * Math.PI * p);
    const su11Jump = su11Valid ? epsKappaP * cosHalfPiP : null;

    // Regime classification (matches REPORT.md & Fig. 1 / benchmark_global.csv)
    let regimeId = 'bessel';
    let regimeLabel = 'Adiabatic Bessel';
    let regimeSummary = '';

    if (isNonAdiabatic) {
      regimeId = 'nonadiabatic';
      regimeLabel = 'Non-Adiabatic (ε ≥ ε_crit)';
      regimeSummary =
        'Adiabaticity parameter η(t) never drops below 1 (no WKB oscillatory plateau exists); stiffness decays before a full cycle completes.';
    } else if (p > 1.0 && kappa <= 0.35) {
      regimeId = 'quench';
      regimeLabel = 'Sudden-Quench Cliff';
      regimeSummary =
        'Cliff width κ = t_age / p ≪ 1: stiffness shuts off abruptly around t_eff = t_age Γ(1 + 1/p) with zero Maslov shift and quadratic finite-width suppression A_G ≈ 1 − (π²/12)κ².';
    } else if (p > 1.0 && kappa < 2.0) {
      regimeId = 'gompertz';
      regimeLabel = 'Gompertz Crossover';
      regimeSummary =
        'Transition layer width Δt_cliff = κ is O(1) oscillation periods (p ≈ p_quench): universal 1-parameter Gompertz ODE x_ξξ + κ² exp(−e^ξ) x = 0 bridges Bessel freeze-out (κ ≫ 1) to sudden quench (κ ≪ 1).';
    } else if (
      p < 1.0 &&
      su11Valid &&
      deltaEff !== null &&
      Math.abs(su11Jump) > 2e-3 &&
      Math.abs(su11Jump) > 5.0 * deltaEff * deltaEff
    ) {
      regimeId = 'su11';
      regimeLabel = 'Initial SU(1,1) Dominated';
      regimeSummary =
        'Stretched-exponential regime (0 < p < 1) where the O(ε) = O(μ^p) initial-layer SU(1,1) reflection strictly dominates the O(δ_eff²) Bessel transition residual, locking an O(ε) shift onto the adiabatic invariant plateau and late-time drift norm.';
    } else {
      regimeId = 'bessel';
      regimeLabel = Math.abs(p - 1.0) < 1e-9 ? 'Adiabatic Bessel (Exact p = 1)' : 'Adiabatic Bessel';
      regimeSummary =
        Math.abs(p - 1.0) < 1e-9
          ? 'Classic Cheng–Wu p = 1 benchmark: δ = 0 identically, reducing Eq. (1) globally to order-zero Bessel functions J_0, Y_0.'
          : 'Universal order-zero Bessel transition layer centered at t* with O(δ) Mellin connection matrix M(δ) and RG-optimal pivot t*_eff resumming O(δ) amplitude shifts.';
    }

    // Sharp Sturm threshold t_max^(0)
    let tMax0 = null;
    let tMax0Mode = 'bessel';
    if (!isNonAdiabatic) {
      if (regimeId === 'quench') {
        tMax0Mode = 'quench';
        tMax0 = tEffQuench > 0.5 * Math.PI ? tEffQuench - 0.5 * Math.PI : null;
      } else if (tStar !== null && alphaStar !== null) {
        const cand =
          tStar -
          (2.0 / alphaStar) * Math.log(J01) -
          ((2.0 * delta) / alphaStar) * (S1_1 / J01);
        if (cand > 0 && cand < tKT) {
          tMax0 = cand;
          tMax0Mode = 'bessel';
        } else {
          // Deep Gompertz crossover fallback where linear O(delta) overshoots
          tMax0Mode = 'quench';
          tMax0 = tEffQuench > 0.5 * Math.PI ? tEffQuench - 0.5 * Math.PI : null;
        }
      }
    }

    // Drift norm & zero count estimates
    const A_RG = alphaEff ? Math.sqrt(alphaEff / Math.PI) : null;
    const A_quench = 1.0 - ((Math.PI * Math.PI) / 12.0) * kappa * kappa;
    const useQuench = regimeId === 'quench';
    const driftNorm = isNonAdiabatic ? null : useQuench ? A_quench : A_RG;

    const N_cont = useQuench ? tEffQuench / Math.PI : phiInf / Math.PI;
    let N_c = null;
    let N_s = null;
    if (!isNonAdiabatic) {
      if (useQuench) {
        N_c = Math.max(0, Math.ceil(tEffQuench / Math.PI));
        N_s = Math.max(0, Math.ceil((tEffQuench - 0.5 * Math.PI) / Math.PI));
      } else if (deltaEff !== null) {
        const thetaUnwrap = phiInf - 0.25 * Math.PI + Math.PI * deltaEff;
        N_c = Math.max(0, Math.ceil(thetaUnwrap / Math.PI));
        N_s = Math.max(0, Math.ceil((thetaUnwrap - 0.5 * Math.PI) / Math.PI));
      }
    }

    // Reciprocal log-resonance indicator (p ≈ 1/n for n = 2, 3, 4)
    let resonanceNote = null;
    if (p < 0.99) {
      const invP = 1.0 / p;
      const nNear = Math.round(invP);
      if (nNear >= 2 && nNear <= 4 && Math.abs(p - 1.0 / nNear) < 0.008) {
        let fact = 1;
        for (let k = 2; k <= nNear - 2; k++) fact *= k;
        const coeff = 1.0 / (32.0 * nNear * fact * Math.pow(2.0, nNear - 2));
        const shift = -coeff * Math.pow(eps, nNear) * lnInvEps;
        resonanceNote = { n: nNear, coeff, shift };
      }
    }

    return {
      p,
      eps,
      mu: Math.exp(lnEps / p),
      lnInvEps,
      regimeId,
      regimeLabel,
      regimeSummary,
      isNonAdiabatic,
      useQuench,
      tAge,
      tDeph,
      tRG1,
      tMax0,
      tMax0Mode,
      tKT,
      tStar,
      tEffRG,
      tEffQuench,
      deltaT,
      alphaStar,
      alphaEff,
      delta,
      deltaEff,
      kappa,
      quenchQ,
      pQuench,
      phiInf,
      N_cont,
      N_c,
      N_s,
      A_RG,
      A_quench,
      driftNorm,
      su11Valid,
      su11Jump,
      epsCrit,
      wkb1,
      resonanceNote,
      gompertzA1: GOMPERTZ_A1,
      gompertzPhi1: GOMPERTZ_PHI1
    };
  }

  // Export math core for Node.js verification tests
  if (typeof module !== 'undefined' && module.exports) {
    module.exports = {
      EULER_GAMMA,
      KAPPA_0,
      C_EFF,
      J01,
      S1_1,
      C_KT,
      lnGamma,
      gamma,
      lambertW0,
      lambertWm1,
      upperGammaScaled,
      ktThreshold,
      computePivotScale,
      computeEarlyWkb1,
      computeObservables
    };
  }

  // =========================================================================
  // 2. Browser UI Initialization
  // =========================================================================
  if (typeof window === 'undefined' || typeof document === 'undefined') {
    return;
  }

  /** Scientific / readable number formatting */
  function fmtNum(val, sigDigits) {
    const digits = sigDigits || 4;
    if (val === null || val === undefined || !Number.isFinite(val)) return '—';
    if (val === 0) return '0';
    const abs = Math.abs(val);
    if (abs >= 1e5 || abs < 1e-3) {
      const exp = Math.floor(Math.log10(abs));
      const mant = val / Math.pow(10, exp);
      const mantStr = mant.toFixed(Math.max(1, digits - 1));
      return `${mantStr} × 10^${exp}`;
    }
    if (abs >= 100) return val.toFixed(1);
    if (abs >= 10) return val.toFixed(2);
    return Number(val.toPrecision(digits)).toString();
  }

  function fmtSigned(val, sigDigits) {
    if (val === null || val === undefined || !Number.isFinite(val)) return '—';
    if (Math.abs(val) < 1e-14) return '0 (exact)';
    return (val > 0 ? '+' : '') + fmtNum(val, sigDigits || 4);
  }

  function fmtInt(val) {
    if (val === null || val === undefined || !Number.isFinite(val)) return '—';
    if (val >= 1e9) return fmtNum(val, 4);
    return Math.round(val).toLocaleString('en-US');
  }

  function fmtLog10Power(log10Val) {
    if (!Number.isFinite(log10Val)) return '—';
    const exp = Math.floor(log10Val);
    const mant = Math.pow(10, log10Val - exp);
    if (exp >= -3 && exp <= 4) {
      return fmtNum(Math.pow(10, log10Val), 3);
    }
    return `${mant.toFixed(2)} × 10^${exp}`;
  }

  // -------------------------------------------------------------------------
  // 2A. Theme Toggle (Modern Web Guidance `dark-mode-toggle` protocol)
  // -------------------------------------------------------------------------
  function initThemeToggle() {
    const meta = document.querySelector('meta[name="color-scheme"]');
    const btn = document.getElementById('theme-toggle');
    if (!meta || !btn) return;

    const mql = window.matchMedia('(prefers-color-scheme: dark)');

    function getStored() {
      try {
        const v = localStorage.getItem('color-scheme');
        return v === 'light' || v === 'dark' ? v : null;
      } catch (_) {
        return null;
      }
    }

    function applyScheme(stored) {
      meta.content = stored || 'light dark';
    }

    btn.addEventListener('click', () => {
      const systemScheme = mql.matches ? 'dark' : 'light';
      const currentRendered = getStored() || systemScheme;
      const target = currentRendered === 'dark' ? 'light' : 'dark';

      try {
        if (target !== systemScheme) {
          localStorage.setItem('color-scheme', target);
          applyScheme(target);
        } else {
          localStorage.removeItem('color-scheme');
          applyScheme(null);
        }
      } catch (_) {
        applyScheme(target);
      }
    });

    window.addEventListener('storage', (e) => {
      if (e.key === 'color-scheme') {
        applyScheme(getStored());
      }
    });
  }

  // -------------------------------------------------------------------------
  // 2B. Scrollspy Navigation + Mobile TOC Auto-Close
  // -------------------------------------------------------------------------
  function initNavigation() {
    const tocLinks = Array.from(document.querySelectorAll('.toc-nav a[href^="#"]'));
    if (tocLinks.length > 0) {
      const supportsScrollTargetGroup =
        typeof CSS !== 'undefined' &&
        typeof CSS.supports === 'function' &&
        CSS.supports('scroll-target-group: auto');

      if (supportsScrollTargetGroup) {
        const syncAriaCurrent = () => {
          const current = document.querySelector('.toc-nav a:target-current');
          tocLinks.forEach((link) => {
            if (link === current) {
              link.setAttribute('aria-current', 'true');
            } else {
              link.removeAttribute('aria-current');
            }
          });
        };
        syncAriaCurrent();
        document.addEventListener('scrollend', syncAriaCurrent, { passive: true });
      } else {
        // IntersectionObserver fallback
        const sections = tocLinks
          .map((a) => document.getElementById(a.getAttribute('href').slice(1)))
          .filter(Boolean);

        const setActive = (id) => {
          tocLinks.forEach((link) => {
            const active = link.getAttribute('href') === `#${id}`;
            link.classList.toggle('target-current', active);
            if (active) {
              link.setAttribute('aria-current', 'true');
            } else {
              link.removeAttribute('aria-current');
            }
          });
        };

        if (sections.length > 0 && 'IntersectionObserver' in window) {
          const observer = new IntersectionObserver(
            (entries) => {
              const visible = entries
                .filter((e) => e.isIntersecting)
                .sort((a, b) => a.boundingClientRect.top - b.boundingClientRect.top);
              if (visible.length > 0) {
                setActive(visible[0].target.id);
              }
            },
            { rootMargin: '-12% 0px -70% 0px', threshold: 0 }
          );
          sections.forEach((sec) => observer.observe(sec));
          setActive(sections[0].id);
        }
      }
    }

    // Close collapsible mobile TOC after selecting an anchor link
    const mobileToc = document.querySelector('.mobile-toc');
    if (mobileToc) {
      mobileToc.querySelectorAll('a[href^="#"]').forEach((link) => {
        link.addEventListener('click', () => {
          mobileToc.open = false;
        });
      });
    }
  }

  // -------------------------------------------------------------------------
  // 2C. Native <dialog> Figure Lightbox (with closedby fallback)
  // -------------------------------------------------------------------------
  function initLightbox() {
    const dialog = document.getElementById('figure-lightbox');
    if (!dialog) return;

    const lbTitle = document.getElementById('lightbox-title');
    const lbImg = document.getElementById('lightbox-img');
    const lbCaption = document.getElementById('lightbox-caption');

    document.querySelectorAll('.figure-zoom-btn').forEach((btn) => {
      btn.addEventListener('click', () => {
        const fig = btn.closest('figure');
        const img = btn.querySelector('img');
        const cap = fig ? fig.querySelector('figcaption') : null;
        if (!img) return;

        lbTitle.textContent = btn.dataset.figTitle || img.alt || 'Figure';
        lbImg.src = img.currentSrc || img.src;
        lbImg.alt = img.alt;
        lbImg.width = img.naturalWidth || img.width;
        lbImg.height = img.naturalHeight || img.height;
        if (cap) {
          lbCaption.replaceChildren(...Array.from(cap.childNodes, (n) => n.cloneNode(true)));
        } else {
          lbCaption.replaceChildren();
        }
        dialog.showModal();
      });
    });

    dialog.addEventListener('close', () => {
      dialog.returnValue = '';
    });

    // Mandatory fallback when <dialog closedby="any"> is unsupported (e.g., Safari)
    if (!('closedBy' in HTMLDialogElement.prototype)) {
      const outside = (e) => {
        const r = dialog.getBoundingClientRect();
        return e.clientX < r.left || e.clientX > r.right || e.clientY < r.top || e.clientY > r.bottom;
      };
      let pressedOutside = false;
      dialog.addEventListener('pointerdown', (e) => {
        pressedOutside = outside(e);
      });
      dialog.addEventListener('pointerup', (e) => {
        if (pressedOutside && outside(e)) dialog.close();
      });
    }
  }

  // -------------------------------------------------------------------------
  // 2D. Interactive Time-Scale & RG Observable Explorer
  // -------------------------------------------------------------------------
  const PRESETS = [
    { id: 'classic', label: 'Classic p = 1', p: 1.0, logInvEps: 4.0 },
    { id: 'stretched-half', label: 'Stretched p = 0.5 (log resonance)', p: 0.5, logInvEps: 2.0 },
    { id: 'stretched-quarter', label: 'Stretched p = 0.25 (SU(1,1))', p: 0.25, logInvEps: 1.0 },
    { id: 'accel-2', label: 'Accelerated p = 2', p: 2.0, logInvEps: 4.0 },
    { id: 'gompertz', label: 'Gompertz Crossover (κ = 1)', p: 10.0, logInvEps: 10.0 },
    { id: 'quench', label: 'Sudden Quench p = 50', p: 50.0, logInvEps: 4.0 }
  ];

  const P_MIN = 0.25;
  const P_MAX = 50.0;
  const LN_P_RATIO = Math.log(P_MAX / P_MIN);

  function sliderToP(pos) {
    return P_MIN * Math.exp((pos / 1000.0) * LN_P_RATIO);
  }

  function pToSlider(p) {
    return Math.round((1000.0 * Math.log(p / P_MIN)) / LN_P_RATIO);
  }

  function syncSliderCSS(el) {
    el.style.setProperty('--attr-min', el.min || '0');
    el.style.setProperty('--attr-max', el.max || '100');
    el.style.setProperty('--control-value', el.value);
  }

  /** Render live SVG log10(t) time-scale timeline with anti-collision staggered labels */
  function renderTimelineSVG(svg, res) {
    const W = 820;
    const H = 162;
    const PAD_L = 44;
    const PAD_R = 44;
    const AXIS_Y = 86;

    const markers = [];
    if (res.wkb1 && Number.isFinite(res.wkb1.log10T)) {
      markers.push({
        key: 'wkb1',
        label: 't_WKB,1',
        log10T: res.wkb1.log10T,
        color: 'var(--violet)',
        shape: 'diamond'
      });
    }
    markers.push({
      key: 'init',
      label: 't_init=1',
      log10T: 0.0,
      color: 'var(--ink-subtle)',
      shape: 'tick'
    });
    if (res.tDeph > 0 && Number.isFinite(res.tDeph)) {
      markers.push({
        key: 'deph',
        label: 't_deph',
        log10T: Math.log10(res.tDeph),
        color: 'var(--teal)',
        shape: 'circle'
      });
    }
    if (res.tAge > 0 && Number.isFinite(res.tAge)) {
      markers.push({
        key: 'age',
        label: 't_age',
        log10T: Math.log10(res.tAge),
        color: 'var(--amber)',
        shape: 'circle'
      });
    }
    if (res.tMax0 !== null && res.tMax0 > 0) {
      markers.push({
        key: 'tmax0',
        label: 't_max^(0)',
        log10T: Math.log10(res.tMax0),
        color: 'var(--crimson)',
        shape: 'triangle'
      });
    }
    if (res.tKT > 0 && Number.isFinite(res.tKT)) {
      markers.push({
        key: 'tkt',
        label: 't*_KT',
        log10T: Math.log10(res.tKT),
        color: 'var(--accent)',
        shape: 'circle'
      });
    }
    if (!res.useQuench && res.tStar !== null && res.tStar > 0) {
      markers.push({
        key: 'tstar',
        label: 't*',
        log10T: Math.log10(res.tStar),
        color: 'var(--accent)',
        shape: 'square'
      });
    }
    if (!res.useQuench && res.tEffRG !== null && res.tEffRG > 0) {
      markers.push({
        key: 'teff',
        label: 't*_eff',
        log10T: Math.log10(res.tEffRG),
        color: 'var(--teal)',
        shape: 'star'
      });
    } else if (res.useQuench && res.tEffQuench > 0) {
      markers.push({
        key: 'teffq',
        label: 't_eff',
        log10T: Math.log10(res.tEffQuench),
        color: 'var(--crimson)',
        shape: 'star'
      });
    }

    const xsRaw = markers.map((m) => m.log10T);
    let lo = Math.min.apply(null, xsRaw);
    let hi = Math.max.apply(null, xsRaw);
    if (hi - lo < 1.2) {
      const mid = 0.5 * (lo + hi);
      lo = mid - 0.8;
      hi = mid + 0.8;
    }
    const pad = 0.1 * (hi - lo);
    const minL = Math.floor(lo - pad);
    const maxL = Math.ceil(hi + pad);
    const span = Math.max(1, maxL - minL);

    const toX = (logVal) => PAD_L + ((logVal - minL) / span) * (W - PAD_L - PAD_R);

    // Choose readable decade ticks
    let step = 1;
    if (span > 40) step = 10;
    else if (span > 20) step = 5;
    else if (span > 10) step = 2;

    const svgNS = 'http://www.w3.org/2000/svg';
    const el = (tag, attrs, text) => {
      const node = document.createElementNS(svgNS, tag);
      if (attrs) {
        Object.keys(attrs).forEach((k) => node.setAttribute(k, String(attrs[k])));
      }
      if (text !== undefined) node.textContent = text;
      return node;
    };

    while (svg.firstChild) svg.removeChild(svg.firstChild);

    const summaryText = `Logarithmic time-scale bar from 10^${minL} to 10^${maxL} for p = ${res.p.toFixed(
      2
    )}, epsilon = ${res.eps.toExponential(2)}: ` +
      markers.map((m) => `${m.label} ≈ ${fmtLog10Power(m.log10T)}`).join(', ');
    svg.setAttribute('aria-label', summaryText);
    svg.appendChild(el('title', null, summaryText));

    // Shaded transition-layer / quench-cliff band
    if (!res.useQuench && res.tMax0 && res.tEffRG && res.tEffRG > res.tMax0) {
      const x1 = toX(Math.log10(res.tMax0));
      const x2 = toX(Math.log10(res.tEffRG));
      svg.appendChild(
        el('rect', {
          x: Math.min(x1, x2) - 2,
          y: AXIS_Y - 12,
          width: Math.max(6, Math.abs(x2 - x1) + 4),
          height: 24,
          class: 'timeline-band'
        })
      );
    } else if (res.useQuench && res.tEffQuench > 0) {
      const xC = toX(Math.log10(res.tEffQuench));
      svg.appendChild(
        el('rect', {
          x: xC - 7,
          y: AXIS_Y - 12,
          width: 14,
          height: 24,
          class: 'timeline-band quench'
        })
      );
    }

    // Main horizontal axis
    svg.appendChild(
      el('line', { x1: PAD_L, y1: AXIS_Y, x2: W - PAD_R, y2: AXIS_Y, class: 'timeline-axis-line' })
    );

    // Decade ticks
    const firstTick = Math.ceil(minL / step) * step;
    for (let d = firstTick; d <= maxL; d += step) {
      const x = toX(d);
      svg.appendChild(el('line', { x1: x, y1: AXIS_Y - 5, x2: x, y2: AXIS_Y + 5, class: 'timeline-tick' }));
      const tickStr = d === 0 ? '1' : `10^${d}`;
      svg.appendChild(el('text', { x, y: AXIS_Y + 20, class: 'timeline-tick-label' }, tickStr));
    }

    // Sort markers left-to-right and assign non-overlapping label lanes
    markers.sort((a, b) => a.log10T - b.log10T);
    // 4 lanes: 2 above axis, 2 below axis
    const lanes = [
      { y: 24, stemEnd: 32, lastX: -999 },
      { y: 50, stemEnd: 58, lastX: -999 },
      { y: 129, stemEnd: 117, lastX: -999 },
      { y: 152, stemEnd: 140, lastX: -999 }
    ];
    const MIN_GAP = 66;

    markers.forEach((m, idx) => {
      const x = toX(m.log10T);
      // Pick preferred lane alternating top/bottom, checking collision
      const order = idx % 2 === 0 ? [1, 0, 2, 3] : [2, 3, 1, 0];
      let chosen = lanes[order[0]];
      for (let k = 0; k < order.length; k++) {
        const cand = lanes[order[k]];
        if (x - cand.lastX >= MIN_GAP) {
          chosen = cand;
          break;
        }
      }
      // If all lanes crowded, pick the one with largest horizontal clearance
      if (x - chosen.lastX < MIN_GAP) {
        chosen = lanes.reduce((best, cur) => (x - cur.lastX > x - best.lastX ? cur : best), lanes[0]);
      }
      const labelX = Math.max(PAD_L + 10, Math.min(W - PAD_R - 10, Math.max(x, chosen.lastX + 52)));
      chosen.lastX = labelX;

      // Leader line
      svg.appendChild(
        el('polyline', {
          points: `${x},${AXIS_Y} ${x},${chosen.stemEnd} ${labelX},${chosen.stemEnd}`,
          fill: 'none',
          stroke: m.color,
          'stroke-width': '1.2',
          'stroke-dasharray': m.key === 'init' ? '2,2' : 'none',
          opacity: '0.78'
        })
      );

      // Marker glyph on axis
      if (m.shape === 'diamond') {
        svg.appendChild(
          el('polygon', {
            points: `${x},${AXIS_Y - 6} ${x + 6},${AXIS_Y} ${x},${AXIS_Y + 6} ${x - 6},${AXIS_Y}`,
            fill: m.color
          })
        );
      } else if (m.shape === 'square') {
        svg.appendChild(
          el('rect', { x: x - 4.5, y: AXIS_Y - 4.5, width: 9, height: 9, fill: m.color, rx: 1.5 })
        );
      } else if (m.shape === 'triangle') {
        svg.appendChild(
          el('polygon', {
            points: `${x},${AXIS_Y - 6.5} ${x + 6},${AXIS_Y + 5} ${x - 6},${AXIS_Y + 5}`,
            fill: m.color
          })
        );
      } else if (m.shape === 'star') {
        svg.appendChild(
          el('circle', { cx: x, cy: AXIS_Y, r: 5.5, fill: m.color, stroke: 'var(--card)', 'stroke-width': 1.5 })
        );
      } else if (m.shape === 'tick') {
        svg.appendChild(
          el('line', { x1: x, y1: AXIS_Y - 8, x2: x, y2: AXIS_Y + 8, stroke: m.color, 'stroke-width': 2.2 })
        );
      } else {
        svg.appendChild(el('circle', { cx: x, cy: AXIS_Y, r: 4.5, fill: m.color }));
      }

      // Marker text label
      svg.appendChild(
        el(
          'text',
          {
            x: labelX,
            y: chosen.y,
            class: 'timeline-label',
            fill: m.color
          },
          m.label
        )
      );
    });
  }

  function initExplorer() {
    const pSlider = document.getElementById('slider-p');
    const epsSlider = document.getElementById('slider-log-eps');
    if (!pSlider || !epsSlider) return;

    const pOut = document.getElementById('output-p');
    const epsOut = document.getElementById('output-eps');
    const pMeta = document.getElementById('meta-p');
    const epsMeta = document.getElementById('meta-eps');
    const badge = document.getElementById('regime-badge');
    const regimeNote = document.getElementById('explorer-regime-note');
    const timelineSvg = document.getElementById('timeline-svg');
    const timelineRange = document.getElementById('timeline-range-label');
    const presetButtons = Array.from(document.querySelectorAll('.preset-btn'));

    // Metric value nodes
    const nodes = {
      tAge: document.getElementById('val-t-age'),
      tDeph: document.getElementById('val-t-deph'),
      tMax0: document.getElementById('val-t-max0'),
      tMax0Note: document.getElementById('note-t-max0'),
      tKT: document.getElementById('val-t-kt'),
      tStar: document.getElementById('val-t-star'),
      tEff: document.getElementById('val-t-eff'),
      tEffLabel: document.getElementById('label-t-eff'),
      tEffNote: document.getElementById('note-t-eff'),
      deltaT: document.getElementById('val-delta-t'),
      deltaTNote: document.getElementById('note-delta-t'),
      wkb1Tile: document.getElementById('tile-wkb1'),
      wkb1: document.getElementById('val-wkb1'),
      epsCritTile: document.getElementById('tile-eps-crit'),
      epsCrit: document.getElementById('val-eps-crit'),
      delta: document.getElementById('val-delta'),
      deltaNote: document.getElementById('note-delta'),
      kappa: document.getElementById('val-kappa'),
      kappaNote: document.getElementById('note-kappa'),
      phiInf: document.getElementById('val-phi-inf'),
      nEst: document.getElementById('val-n-est'),
      nNote: document.getElementById('note-n-est'),
      aRg: document.getElementById('val-a-rg'),
      aRgLabel: document.getElementById('label-a-rg'),
      aRgNote: document.getElementById('note-a-rg'),
      su11: document.getElementById('val-su11'),
      su11Note: document.getElementById('note-su11')
    };

    let activePresetId = 'classic';
    let currentP = 1.0;

    function updatePresetStates() {
      presetButtons.forEach((btn) => {
        btn.setAttribute('aria-pressed', btn.dataset.preset === activePresetId ? 'true' : 'false');
      });
    }

    function render(pVal, logInvEps) {
      const eps = Math.pow(10, -logInvEps);
      const res = computeObservables(pVal, eps);

      // Outputs & ARIA valuetext
      const pFmt = pVal < 1 ? pVal.toFixed(2) : pVal < 10 ? pVal.toFixed(2).replace(/\.00$/, '') : pVal.toFixed(1).replace(/\.0$/, '');
      pOut.textContent = `p = ${pFmt}`;
      pMeta.textContent = `μ = ε^(1/p) = ${fmtNum(res.mu, 3)}`;
      pSlider.setAttribute('aria-valuetext', `p equals ${pFmt}`);

      const epsFmt = `10^(-${logInvEps.toFixed(2).replace(/\.00$/, '')})`;
      epsOut.textContent = `ε = ${epsFmt}`;
      epsMeta.textContent = `ln(1/ε) = ${res.lnInvEps.toFixed(2)}`;
      epsSlider.setAttribute('aria-valuetext', `log10(1/epsilon) equals ${logInvEps.toFixed(2)}, epsilon equals ${eps.toExponential(2)}`);

      syncSliderCSS(pSlider);
      syncSliderCSS(epsSlider);

      // Regime badge & physical summary
      badge.dataset.regime = res.regimeId;
      badge.textContent = res.regimeLabel;

      let extraNote = res.regimeSummary;
      if (res.resonanceNote) {
        extraNote += ` Reciprocal resonance p ≈ 1/${res.resonanceNote.n}: anomalous logarithmic phase shift ΔΦ_res ≈ ${fmtNum(
          res.resonanceNote.shift,
          3
        )}.`;
      }
      if (res.regimeId === 'gompertz' && Math.abs(res.kappa - 1.0) < 0.08) {
        extraNote += ` Near exact κ = 1 crossover: Gompertz benchmark A_G(1) = ${GOMPERTZ_A1.toFixed(6)}, φ_G(1) = ${GOMPERTZ_PHI1.toFixed(6)}.`;
      }
      regimeNote.textContent = extraNote;

      // Time-scale tiles
      nodes.tAge.textContent = fmtNum(res.tAge, 4);
      nodes.tDeph.textContent = fmtNum(res.tDeph, 4);

      if (res.tMax0 !== null) {
        nodes.tMax0.textContent = fmtNum(res.tMax0, 4);
        nodes.tMax0Note.textContent =
          res.tMax0Mode === 'quench'
            ? 'Quench limit: t_eff − π/2'
            : `Sharp Sturm (< t*_KT by ${fmtNum(res.tKT - res.tMax0, 3)})`;
      } else {
        nodes.tMax0.textContent = 'None (N_bdd = 0)';
        nodes.tMax0Note.textContent = res.isNonAdiabatic ? 'Non-adiabatic' : 't_eff < π/2: 0 bounded zeros';
      }

      nodes.tKT.textContent = res.tKT === 0 ? '0 (I(0) ≤ 1)' : fmtNum(res.tKT, 4);
      nodes.tStar.textContent = res.tStar !== null ? fmtNum(res.tStar, 4) : '—';

      if (res.useQuench) {
        nodes.tEffLabel.textContent = 't_eff (quench switch-off)';
        nodes.tEff.textContent = fmtNum(res.tEffQuench, 4);
        nodes.tEffNote.textContent = 't_age · Γ(1 + 1/p)';
      } else {
        nodes.tEffLabel.textContent = 't*_eff (RG-optimal pivot)';
        nodes.tEff.textContent = res.tEffRG !== null ? fmtNum(res.tEffRG, 4) : '—';
        nodes.tEffNote.textContent = 's_loc = 2e^(-(1+γ_E)) ≈ 0.4131';
      }

      nodes.deltaT.textContent = res.deltaT !== null ? fmtNum(res.deltaT, 4) : '—';
      nodes.deltaTNote.textContent =
        res.deltaT !== null && res.tStar
          ? `Δt / t* = ${fmtNum(res.deltaT / res.tStar, 3)}`
          : '1 / α(t*)';

      // Stretched-exponential conditional metrics (0 < p < 1)
      if (pVal < 1.0) {
        nodes.wkb1Tile.classList.remove('muted');
        nodes.epsCritTile.classList.remove('muted');
        nodes.wkb1.textContent = res.wkb1 ? fmtLog10Power(res.wkb1.log10T) : '—';
        nodes.epsCrit.textContent = fmtNum(res.epsCrit, 4);
      } else {
        nodes.wkb1Tile.classList.add('muted');
        nodes.epsCritTile.classList.add('muted');
        nodes.wkb1.textContent = 'N/A (p ≥ 1)';
        nodes.epsCrit.textContent = '∞ (all ε > 0)';
      }

      // Dimensionless & Global RG Observable tiles
      nodes.delta.textContent = fmtSigned(res.delta, 4);
      nodes.deltaNote.textContent =
        res.delta === null
          ? 'No adiabatic pivot'
          : Math.abs(res.delta) < 0.02
            ? 'Universal Bessel core (|δ| < 0.02)'
            : res.useQuench
              ? 'Large δ: cliff replaces Bessel'
              : `O(δ) shift: +πδ = ${fmtSigned(Math.PI * res.delta, 3)} rad`;

      nodes.kappa.textContent = fmtNum(res.kappa, 4);
      nodes.kappaNote.textContent = `p_quench(ε) = ${fmtNum(res.pQuench, 4)}`;

      nodes.phiInf.textContent = fmtNum(res.phiInf, 4);

      nodes.nEst.textContent = fmtNum(res.N_cont, 4);
      nodes.nNote.textContent =
        res.N_c !== null
          ? `Predicted N_c = ${fmtInt(res.N_c)}, N_s = N_bdd = ${fmtInt(res.N_s)}`
          : 'No oscillatory zeros';

      if (res.useQuench) {
        nodes.aRgLabel.textContent = 'Drift norm A_quench';
        nodes.aRg.textContent = fmtNum(res.A_quench, 5);
        nodes.aRgNote.textContent = '1 − (π²/12)κ² (free-release cliff)';
      } else {
        nodes.aRgLabel.textContent = 'Drift norm A_RG';
        nodes.aRg.textContent = res.A_RG !== null ? fmtNum(res.A_RG, 5) : '—';
        nodes.aRgNote.textContent = '√(α(t*_eff) / π) (RG-optimal)';
      }

      if (res.su11Valid) {
        nodes.su11.textContent = fmtSigned(res.su11Jump, 4);
        const isOddIntP = Math.abs(pVal - Math.round(pVal)) < 1e-9 && Math.round(pVal) % 2 === 1;
        nodes.su11Note.textContent =
          isOddIntP
            ? `Vanishes at O(ε) (odd integer p = ${Math.round(pVal)})`
            : pVal < 1.0
              ? 'Dominates O(μ) WKB (O(μ^p) jump)'
              : 'Subleading O(ε) to O(μ) WKB';
      } else {
        nodes.su11.textContent = 'Non-perturbative';
        nodes.su11Note.textContent = 'Cliff occurs at t_age = O(1) (κ ≲ 0.5)';
      }

      // Live SVG timeline
      timelineRange.textContent = `p = ${pFmt}, ε = ${eps.toExponential(2)} · log₁₀(t) axis`;
      renderTimelineSVG(timelineSvg, res);
    }

    function applyPreset(preset) {
      activePresetId = preset.id;
      currentP = preset.p;
      pSlider.value = String(pToSlider(preset.p));
      epsSlider.value = String(preset.logInvEps);
      updatePresetStates();
      render(currentP, preset.logInvEps);
    }

    presetButtons.forEach((btn) => {
      btn.addEventListener('click', () => {
        const preset = PRESETS.find((pr) => pr.id === btn.dataset.preset);
        if (preset) applyPreset(preset);
      });
    });

    pSlider.addEventListener('input', () => {
      activePresetId = '';
      currentP = sliderToP(Number(pSlider.value));
      // Snap cleanly near p = 1.0 so readers can hit the classic benchmark easily
      if (Math.abs(currentP - 1.0) < 0.015) currentP = 1.0;
      updatePresetStates();
      render(currentP, Number(epsSlider.value));
    });

    epsSlider.addEventListener('input', () => {
      activePresetId = '';
      updatePresetStates();
      render(currentP, Number(epsSlider.value));
    });

    // Initial render on Classic p = 1
    applyPreset(PRESETS[0]);
  }

  // -------------------------------------------------------------------------
  // 2E. Boot
  // -------------------------------------------------------------------------
  document.addEventListener('DOMContentLoaded', () => {
    initThemeToggle();
    initNavigation();
    initLightbox();
    initExplorer();
  });
})(typeof globalThis !== 'undefined' ? globalThis : this);
