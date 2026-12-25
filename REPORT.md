# Renormalization Group Analysis of the Generalized Aging Spring

**Authors:** Jonathan Halcrow & Gemini Neon  
**Interactive Web Paper:** [https://jhalcrow.github.io/aging-spring-rg/](https://jhalcrow.github.io/aging-spring-rg/)  
**Repository:** [https://github.com/jhalcrow/aging-spring-rg](https://github.com/jhalcrow/aging-spring-rg)

> **AI-Assisted Research & Verification Note:** This monograph was coauthored by Jonathan Halcrow and Gemini Neon; the analytical derivations, numerical sweeps, publication figures, and independent symplectic Gauss–Legendre (`GL8`) / 50-digit `mpmath` verification audit presented here were developed with an AI-assisted multi-agent workflow directed by Jonathan Halcrow. All derivations, datasets, figure scripts, and verification suites (`6/6` passing) are openly archived and reproducible in the repository.

**A Complete Asymptotic, Transition-Layer, and Global-Matching Study of**

$$x''(t) + e^{-\epsilon t^p} x(t) = 0, \qquad t \ge 0, \quad 0 < \epsilon \ll 1, \quad p > 0 \tag{1}$$

*Prompted by Steven Strogatz's question on analyzing the generalized aging spring of Edward V. Krisner and William C. Troy (**Discrete Contin. Dyn. Syst.** **46**, 2026, pp. 331–347, [`doi:10.3934/dcds.2025102`](https://doi.org/10.3934/dcds.2025102)) using the perturbative renormalization group (RG) of Chen, Goldenfeld, and Oono (1994, 1996).*

---

## Executive Summary

An aging spring obeys Hooke's law with monotonically decaying stiffness $k(t) = e^{-\epsilon t^p}$ and instantaneous frequency $\omega(t) = \sqrt{k(t)} = e^{-\frac{1}{2}\epsilon t^p}$, modeling constant-rate degradation at $p = 1$ (Cheng & Wu 1970; equivalent to the 1D exponential quantum potential), accelerated fatigue degradation for $p > 1$, and decelerated stretched-exponential degradation for $0 < p < 1$. In 2026, Krisner & Troy extended Cheng & Wu's classic $p = 1$ Bessel-function analysis to all $p > 0$ using qualitative comparison functionals and topological shooting, proving strictly growing oscillation amplitudes and quarter-periods (Theorem 1.3), a finite non-oscillation threshold $t^*_{\mathrm{KT}}(\epsilon, p)$ (Theorem 1.4), and the existence of a bounded solution (Theorem 1.5).

Applying **Chen–Goldenfeld–Oono (CGO) renormalization group theory**—reinforced by Kunihiro's geometrical envelope method, Weber–Schafheitlin Mellin analytic continuation, Sturm–Wronskian theory, and Volterra contraction—yields a complete, **quantitatively predictive global theory** of Eq. (1) from $t = 0$ to $t = \infty$ across the entire $(p, \epsilon)$ plane. All analytical results are verified symbolically and numerically against an 89-run high-precision `DOP853` survey (`rtol=1e-13, atol=1e-15`) and an independent 8th-order symplectic Gauss–Legendre (`GL8`) + 50-digit `mpmath` audit (`6/6` master verification suites PASS).

### Six Headline Discoveries

1. **Exact $SU(1,1)$ Initial-Layer Scattering Anomaly for All $p > 0$ (Section 2.2):**
   For $0 < p < 1$, $k'(t) = -\epsilon p t^{p-1} e^{-\epsilon t^p} \to -\infty$ as $t \to 0^+$. Although the ODE solution remains $C^2$ and $O(\epsilon)$-close to $\cos(t - \varphi_0)$ on $t = O(1)$, WKB breaks down over the first oscillation period and injects a non-adiabatic reflected wave governed by an exact $SU(1,1)$ Bogoliubov matrix with reflection parameter $\kappa_p = \Gamma(p+1)/2^{p+2}$. In the slow-time WKB parameter $\mu = \epsilon^{1/p}$, this shift is $O(\epsilon) = O(\mu^p)$: for **$0 < p < 1$**, it is a **fractional power of $\mu$ strictly larger than the $O(\mu)$ outer NLO WKB correction**, permanently shifting the adiabatic invariant plateau $I(t) = \frac{1}{2}(\omega x^2 + x'^2/\omega)$ by $\Delta I_{c,s} = \mp \epsilon \kappa_p \cos(\frac{\pi p}{2})$ and imprinting an $O(\epsilon)\cos(2\theta_{\mathrm{bdd}} - \frac{\pi p}{2})$ oscillation directly onto late-time drift velocities.
2. **Resolution of the $0 < p \le \frac{1}{2}$ WKB Divergence & Infinite Sequence of Reciprocal Logarithmic Phase Resonances at $p = 1/n$ (Section 2.4):**
   The second-order WKB/RG phase integrand diverges at $t = 0^+$ for all $0 < p < 1$, and its $(\omega')^2$ part also diverges for $0 < p \le \frac{1}{2}$. An exact integration-by-parts decomposition matched to the $t = O(1)$ inner layer regularizes every $p > 0$—producing an **exact anomalous logarithmic phase shift $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$ at $p = \frac{1}{2}$** via $\mathrm{Ei}(\frac{1}{2}\epsilon\sqrt{t})$, and an infinite hierarchy of higher-order resonances $\Delta\Phi_{\mathrm{res}}^{(1/n)} = -\frac{1}{32 n (n-2)! 2^{n-2}}\epsilon^n\ln(1/\epsilon)$ at every reciprocal exponent $p = 1/n$ ($n = 2, 3, 4, \dots$), verified to 5 significant digits by independent symplectic `GL8` integration for $n = 2, 3, 4$.
3. **Universal Order-Zero Bessel Transition Layer & Exact $O(\delta)$ Mellin Connection Matrix (Section 3):**
   Around the freeze-out scale $t_*(\epsilon, p)$ (given in exact closed form via Lambert $W_0$ for $p > 1$ and $W_{-1}$ for $0 < p < 1$), stretching time by the local decay width $\Delta t = \alpha^{-1} = (\epsilon p t_*^{p-1})^{-1} \sim \frac{t_*}{2\ln(1/\epsilon)}$ collapses Eq. (1) **universally** for all fixed $p > 0$ onto the classic $p = 1$ Bessel equation $s^2 X_{ss} + s X_s + s^2 X = 0$, perturbed by $\delta = \frac{p-1}{2\alpha t_*} \sim \frac{p-1}{4\ln(1/\epsilon)}$. Evaluating the three $O(\delta)$ Bessel-logarithmic integrals via Weber–Schafheitlin Mellin analytic continuation yields the exact unimodular connection matrix $M(\delta)$ in closed form ($C_{JJ} = -\frac{1}{2}$, $C_{JY} = -\kappa_0/\pi$, $C_{YY} = -2(\kappa_0^2+1)/\pi^2$ with $\kappa_0 = 1 + \gamma_E - \ln 2 \approx 0.884068484342$), predicting a universal $O(\delta)$ phase shift $+\pi\delta$ and amplitude factor $1 + 2\kappa_0\delta$.
4. **RG Reparameterization Invariance & the RG-Optimal Freeze-Out Pivot $t^*_{\mathrm{eff}}$ (Section 3.4):**
   Demanding invariance of physical observables under arbitrary shifts of the inner expansion center $t_*$ identifies a unique **RG-optimal freeze-out pivot** $t^*_{\mathrm{eff}}(\epsilon, p)$ where $s_{\mathrm{loc}}(t^*_{\mathrm{eff}}) = 2 e^{-(1+\gamma_E)} \approx 0.41309880$ and the $O(\delta)$ amplitude counterterm vanishes identically ($\tilde{C}_{JY} = 0$). Resumming $\mathcal{A}_{\mathrm{RG}} = \sqrt{\alpha(t^*_{\mathrm{eff}})/\pi}$ reduces amplitude errors by **10×–400×** over linear $O(\delta)$ perturbation—achieving `< 0.4%` error even at $p = 5, \delta = 0.41$.
5. **Exact Sharp Sturm Threshold vs. Krisner & Troy's $t^*_{\mathrm{KT}}$ and Exact Integer Zero Counting (Section 4):**
   Evaluating Krisner & Troy's integral threshold $\mathcal{I}(t^*_{\mathrm{KT}}) = 1$ in incomplete Gamma functions bridges it directly to WKB breakdown ($\eta(t^*_{\mathrm{KT}}) = \frac{1}{2} + O(\delta)$), while the global Wronskian identity $\nu = x_{\mathrm{bdd}}(\bar{t}) x'(\bar{t})$ proves that the **necessary and sufficient** no-more-zeros threshold is the largest zero $t_{\max}^{(0)}$ of the unique bounded solution, strictly preceding $t^*_{\mathrm{KT}}$ by a universal gap $\alpha(t^*_{\mathrm{KT}} - t_{\max}^{(0)}) = 2\ln(j_{0,1}/2) - 0.882910\,\delta + O(\delta^2) \approx 0.368660 - 0.882910\,\delta$. Prüfer angle tracking gives a closed-form integer zero count $N(\epsilon, p; \varphi_0) = \lceil(\Theta_{\mathrm{bdd}}^{\mathrm{unwrap}} - \varphi_0)/\pi\rceil$ (exact on **57/57** adiabatic runs up to $N = 31{,}291$ and **16/16** sudden-quench runs!) together with the exact topological identity $N_s(\epsilon, p) \equiv N_{\mathrm{bdd}}(\epsilon, p)$.
6. **Extreme-$p$ Universality & the Exact 1-Parameter Gompertz Sharp-Quench Cliff Crossover (Section 5):**
   As $p \to 0^+$, $\delta \sim -\frac{1}{4\ln(2/(p\epsilon))} \to 0^-$ so the Bessel transition becomes *more* exact even at fixed $\epsilon$, while total oscillations explode super-exponentially as $\Phi_\infty/\pi \sim \sqrt{\frac{2}{\pi p}}(\frac{2}{pe\epsilon})^{1/p}$. Conversely, for large $p$, the adiabatic Bessel regime breaks down not at $p \sim \ln(1/\epsilon)$ but earlier, at $p_{\mathrm{quench}}(\epsilon) = \frac{\ln(1/\epsilon)}{W_0(\frac{1}{2}\ln(1/\epsilon))} \sim \frac{\ln(1/\epsilon)}{\ln\ln(1/\epsilon)}$ ($\kappa \equiv \epsilon^{-1/p}/p = O(1)$), where Eq. (1) collapses onto the exact 1-parameter **Gompertz double-exponential oscillator** $x_{\xi\xi} + \kappa^2 e^{-e^\xi} x = 0$. This bridges the RG-Bessel regime ($\kappa \gg 1$, Maslov shift $-\frac{\pi}{4}$) through the universal crossover ($\kappa = 1$: $\mathcal{A}_G = 0.764760, \phi_G = -0.227112$) into the sudden-quench cliff ($\kappa \ll 1$: $\mathcal{A}_G = 1 - \frac{\pi^2}{12}\kappa^2 + O(\kappa^4)$, $\phi_G = -\gamma_E\kappa + O(\kappa^3)$, effective switch-off $t_{\mathrm{eff}} = \epsilon^{-1/p}\Gamma(1+1/p)$, zero Maslov shift).

---

### Master Time-Scale and Regime Taxonomy

Throughout this report, we adopt canonical initial data $x(0) = x_0$, $x'(0) = v_0$, with amplitude $R_0 = \sqrt{x_0^2 + v_0^2}$ and initial angle $\varphi_0 \in (-\frac{\pi}{2}, \frac{\pi}{2}]$ defined by $\tan\varphi_0 = v_0/x_0$ (so the unperturbed oscillator is $x_0(t) = R_0\cos(t - \varphi_0)$, with canonical cosine/sine basis $x_c$: $(1,0), \varphi_0 = 0$ and $x_s$: $(0,1), \varphi_0 = \frac{\pi}{2}$). We denote $u(t) \equiv \epsilon t^p$, local stiffness decay rate $\alpha(t) \equiv -k'(t)/k(t) = \epsilon p t^{p-1}$, adiabaticity parameter $\eta(t) \equiv -\omega'(t)/\omega(t)^2 = \frac{\alpha(t)}{2\omega(t)} = \frac{1}{s_{\mathrm{loc}}(t)}$, and WKB small parameter $\mu \equiv \epsilon^{1/p}$.

| # | Time Scale / Regime | Formula / Asymptotic Scaling | Physical & RG Mechanism | Valid Analytic Description |
| :-: | :--- | :--- | :--- | :--- |
| 0 | *Apparent WKB singularities* ($0 < p < 1$ only) | $t_{\mathrm{WKB},1} = (\frac{1}{2}\epsilon p)^{\frac{1}{1-p}} \ll t_{\mathrm{WKB},2} = (\frac{1}{4}\epsilon p(1-p))^{\frac{1}{2-p}} \ll 1$ | $\eta = 1$ ($W_0$ branch) & $\lvert Q \rvert = 1$ artifacts of differentiating $t^p$ inside 1 period | ODE solution is $C^2$ regular ($x = x_0 + O(\epsilon)$); WKB series unordered |
| 1 | **Fast oscillation & initial boundary layer** | $t_{\mathrm{init}} = O(1)$ (period $t_{\mathrm{osc}}(0) = 2\pi$) | Non-adiabatic $SU(1,1)$ scattering at $t=0^+$ accumulates $v_p = -\epsilon\kappa_p e^{i\pi p/2}$ | Exact $O(\epsilon)$ contour integral (Sec. 2.2) |
| 2 | **Naive dephasing scale** | $t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}}$ | Naive $O(\epsilon)$ secular phase $\frac{\epsilon t^{p+1}}{2(p+1)} = O(1)$ | Naive perturbation fails; $O(\epsilon)$ early CGO RG valid |
| 3 | **$N$-th order early-RG breakdown** | $t_{\mathrm{RG},N} \sim \epsilon^{-\frac{N+1}{(N+1)p+1}}$ ($t_{\mathrm{RG},1} \sim \epsilon^{-\frac{2}{2p+1}}$) | First neglected $O(\epsilon^{N+1})$ phase secularity reaches $O(1)$ | Finite-order RG around $k=1$ fails; switch to slow-time WKB RG |
| 4 | **Aging (stiffness-decay) scale** | $t_{\mathrm{age}} = \epsilon^{-1/p} = \mu^{-1}$ ($T = \mu t = O(1)$) | $k(t)$ drops by $e^{-1}$, amplitude grows $e^{u/4}$, $O(\epsilon^{-1/p})$ cycles elapsed | Slow-time NLO WKB CGO RG / Kunihiro envelope RG (Sec. 2.3–2.4) |
| 5 | **Transition-approach tail** | $t_{\mathrm{age}} \ll t \ll t_*$ ($1 \ll u \ll \ln(1/\epsilon)$) | $s_{\mathrm{loc}} = 1/\eta \gg 1$; $\Phi_\infty - \Phi \sim s_{\mathrm{loc}}$, $\Phi_2^{\mathrm{ren}} \sim \frac{1}{8 s_{\mathrm{loc}}}$ | Universal Bessel Hankel overlap & overlap CGO RG (Sec. 3.2–3.3) |
| 6 | **Freeze-out transition layer** | $t_* \sim (\frac{2}{p\epsilon}\ln\frac{1}{\epsilon})^{1/p}$, width $\Delta t = \alpha^{-1} \sim \frac{t_*}{2\ln(1/\epsilon)}$ | $\eta = O(1)$; landmarks $t_{\max}^{(0)} < t^*_{\mathrm{KT}} < t_* < t^*_{\mathrm{eff}}$ span $O(\Delta t)$ | Universal Bessel $J_0, Y_0$ + $O(\delta)$ Mellin matrix & $t^*_{\mathrm{eff}}$ (Sec. 3) |
| 7 | **Late-time monotonic freeze-out** | $t \gg t_*$ ($s_{\mathrm{loc}} \ll 1$, $\mathcal{I}(t) \ll 1$) | Stiffness exponentially negligible; free-particle inertia dominates | Osculating free-particle CGO RG & Volterra contraction (Sec. 4.1) |
| 8 | *Large-$p$ Gompertz cliff crossover* | $\kappa = \frac{\epsilon^{-1/p}}{p} = O(1) \iff p \sim p_{\mathrm{quench}} \sim \frac{\ln(1/\epsilon)}{\ln\ln(1/\epsilon)}$ | Cliff width $\Delta t_{\mathrm{cliff}} = t_c/p$ shrinks to $O(1)$ oscillation period | Universal Gompertz ODE $x_{\xi\xi} + \kappa^2 e^{-e^\xi} x = 0 \to$ sudden quench (Sec. 5.2) |

![Time-scale hierarchy and global (p, eps) regime map](numerics/figures/fig1_timescales_regimes.png)
*Figure 1 (`numerics/figures/fig1_timescales_regimes.png`): Left—complete time-scale hierarchy vs. $p$ at $\epsilon = 10^{-4}$, displaying the $0 < p < 1$ initial WKB artifact $t_{\mathrm{WKB},1}$, dephasing/early-RG ladder ($t_{\mathrm{deph}}, t_{\mathrm{RG},1}$), aging scale $t_{\mathrm{age}}$, Krisner–Troy threshold $t^*_{\mathrm{KT}}$, canonical Bessel center $t_*$, and large-$p$ sudden-quench cliff convergence ($\kappa = 1$). Right—global $(p, \log_{10}(1/\epsilon))$ regime map highlighting the fractional-power $SU(1,1)$ anomaly ($0 < p < 1$, with the $p = \frac{1}{2}$ log-resonance line and $p = 1$ exact Bessel line), the universal Bessel regime ($\kappa > 1$) and high-fidelity contour $|\delta_*| = 0.02$, the Gompertz crossover $\kappa = 1$ ($\ln(1/\epsilon) = p\ln p$), the sudden-quench cliff ($\kappa < 1$), the single-oscillation boundary $\Phi_\infty = \pi$, and all 89 numerical survey points.*

---

## 1. Literature Context, Krisner & Troy (2026), and the Exact $p = 1$ Benchmark

### 1.1 Historical Lineage and Perturbative RG Foundations

The classic $p = 1$ aging spring $x'' + e^{-\epsilon t} x = 0$ was introduced by **Cheng & Wu (1970)** (*Stud. Appl. Math.* **49**, 183–185), who noted its equivalence to the 1D exponential quantum potential, reduced it to order-zero Bessel functions $J_0, Y_0$, and established the surprising qualitative dichotomy: every solution has only finitely many positive zeros and becomes strictly monotonic, drifting linearly to $\pm\infty$ except along a unique 1D subspace of bounded solutions tending to a finite nonzero limit. The problem subsequently became a canonical benchmark for WKB theory, adiabatic invariants, and multiple-scale asymptotics in **Bender & Orszag (1978/1999)** (Chs. 10–11, including the linear time-dependent spring $y'' + (1 - \epsilon t)y = 0$ on p. 567), **Jordan & Smith (2007)**, and **Steven Strogatz's 2020 Cornell WKB Lecture 18**, from which Krisner & Troy (2026) directly quote his observation that oscillations abruptly cease and *"the spring becomes so weak that the mass thinks it's free and goes off linearly, drifting by inertia."*

From the perspective of classical linear ODE oscillation theory (**Hille 1948**, **Coddington & Levinson 1955**, **Hartman 1964/2002**), any equation $x'' + k(t) x = 0$ satisfying $\int_0^\infty t\,k(t)\,dt < \infty$ is non-oscillatory and asymptotically linear ($x(t) \sim \nu t + a_\infty$) with a 1D bounded subspace ($\nu = 0$, $a_\infty \neq 0$). Since $\int_0^\infty t e^{-\epsilon t^p}\,dt = \frac{1}{p}\epsilon^{-2/p}\Gamma(2/p) < \infty$ for every $\epsilon, p > 0$, finiteness of zeros and asymptotic linearity hold qualitatively for all $p > 0$.

To turn qualitative theorems into global quantitative asymptotics without *ad hoc* multiple-scale guessing, **Chen, Goldenfeld & Oono (1994, 1996)** (*Phys. Rev. Lett.* **73**, 1311; *Phys. Rev. E* **54**, 376, `hep-th/9506161`) introduced the perturbative **renormalization group (RG) method for singular perturbations**, later given a geometric **envelope** foundation by **Kunihiro (1995)** (*Prog. Theor. Phys.* **94**, 503, `hep-th/9505166`), rigorous normal-form error bounds by **DeVille, Harkin, Holzer, Josić & Kaper (2008)** (*Physica D* **237**, 1029), and a graduate-curriculum synthesis by **Kirkinis (2012)** (*SIAM Review* **54**, 374). Three CGO protocols directly govern our aging spring:
1. **Regular secular RG** (CGO96 Sec. II.C): renormalizing polynomial secularities around $k = 1$ automatically discovers multiple early time scales without assuming them *a priori*.
2. **Liouville–Green phase-coordinate WKB RG** (CGO96 Sec. III.F): transforming *only* the independent variable $d\Phi = \omega(t)\,dt$ leaves $x$ untouched and derives the adiabatic invariant $\omega^{-1/2}$ and higher-order WKB corrections purely from RG flow.
3. **Canonical-model turning-point RG** (CGO96 Sec. III.G): where adiabaticity fails ($\eta = O(1)$), perturbative RG around a canonical local model (Airy for a simple zero; here **order-zero Bessel $J_0, Y_0$** for exponential freeze-out!) yields uniform connection formulas without arbitrary matching ambiguities.

### 1.2 Audit of Krisner & Troy (2026)

All 17 pages of **Krisner & Troy (2026)** (*DCDS* **46**, 331–347, `doi:10.3934/dcds.2025102`) are publicly available as Bronze Open Access from AIMS Press and were audited line-by-line in [`docs/literature.md`](docs/literature.md). Their three main theorems establish:
- **Theorem 1.3 (Oscillatory Phase Structure):** For any three consecutive non-degenerate zeros $0 < t_1 < t_2 < t_3$ with intervening extrema $T_1 \in (t_1, t_2)$, $T_2 \in (t_2, t_3)$, the quarter-period ("interspike") intervals strictly increase ($0 < T_1 - t_1 < t_2 - T_1 < T_2 - t_2 < t_3 - T_2$) and peak amplitudes strictly increase ($0 < |x(T_1)| < |x(T_2)|$), proved via reflection comparison functionals $p(t), q(t), \Phi(t)$ that rely solely on strict monotonicity of $k(t)$.
- **Theorem 1.4 (Non-Oscillatory Threshold $t^*_{\mathrm{KT}}$):** Defining $t^*_{\mathrm{KT}}(\epsilon, p) \ge 0$ by

  $$\mathcal{I}(t^*_{\mathrm{KT}}) \equiv \int_{t^*_{\mathrm{KT}}}^{\infty} e^{-\epsilon \eta^p} (\eta - t^*_{\mathrm{KT}})\,d\eta = 1, \tag{2}$$

  any solution vanishing at $\bar{t} > t^*_{\mathrm{KT}}$ satisfies $|x'(t)| > 0$ for all $t > \bar{t}$ and drifts linearly with $|x'(t)| \to \bar{v} \ge (1 - \mathcal{I}(\bar{t}))|x'(\bar{t})| > 0$.
- **Theorem 1.5 (Existence of Bounded Solutions):** For small $\epsilon > 0$ and any $p > 0$, topological shooting on the open non-oscillatory set $S = (t_{\max}^{(0)}, \infty)$ combined with the decreasing energy functional $Q_{\mathrm{KT}} = \frac{1}{2}\dot{x}^2 + \frac{1}{2}e^{-\epsilon t^p} x^2$ proves existence of a nontrivial bounded solution $x_\star(t)$ with $x_\star'(t) \to 0$ and $x_\star(t) \to -\ell_\star \neq 0$.

**Exact Incomplete-Gamma Form of Eq. (2):** Substituting $u = \epsilon \eta^p$ ($u^* = \epsilon (t^*_{\mathrm{KT}})^p$) evaluates Krisner & Troy's integral in exact closed form:

$$\mathcal{I}(t^*_{\mathrm{KT}}) = \frac{1}{p\,\epsilon^{2/p}}\left[\Gamma\!\left(\frac{2}{p}, u^*\right) - (u^*)^{1/p}\,\Gamma\!\left(\frac{1}{p}, u^*\right)\right] = \frac{e^{-u^*}}{\alpha^2}\left[1 + \frac{3(1-p)}{\alpha\, t^*_{\mathrm{KT}}} + O\!\left((\alpha t^*_{\mathrm{KT}})^{-2}\right)\right] = 1, \tag{3}$$

which immediately reveals that Krisner & Troy's threshold $\mathcal{I}(t^*_{\mathrm{KT}}) = 1$ is asymptotically identical to the WKB/RG breakdown contour $\eta(t^*_{\mathrm{KT}}) = \frac{1}{2}$ ($s_{\mathrm{loc}} = 2$, exact at $p = 1$ where $t^*_{\mathrm{KT}} = \frac{2}{\epsilon}\ln\frac{1}{\epsilon}$)!

**Benchmark Audit & Minor Errata in Krisner & Troy (2026):** Independent verification against high-precision ODE integration (`docs/literature.md` Sec. 2.4; `verification/audit.md` Suite B) identified several typographical/numerical errata in KT (2026) to guard against in comparisons:
- **Eq. (7), p. 334:** Prints $y'' + \frac{2}{s}y' + y = 0$ instead of $\frac{1}{s}y'$.
- **Eqs. (10) & (12), pp. 335–336:** Eq. (12) flips the sign of $Y_0'(s) \sim +2/(\pi s)$ and $Y_0(s) \to -\infty$, inverting the overall sign of Eq. (10) (the two sign flips cancel in $\nu_c$).
- **Fig. 1 ($(1, 0.05)$):** Exact $x_c$ has **13** zeros ($\bar{t} = 153.9913$, $\nu_c = -0.12603832$; Fig. 1 caption prints 12, p. 339 prints 13) and exact $x_{\mathrm{bdd}}$ has **12** zeros ($t_{\max}^{(0)} = 112.456083$; caption prints 11).
- **Fig. 2 ($(0.5, 0.05)$):** Exact $t^*_{\mathrm{KT}} = 151410.586656$ matches KT to 10 digits, while exact $x_c$ has $N_c = 1019$, $\bar{t} = 207153.7936$, $\nu_c = -0.00350072$ (matching KT Eq. (25)'s $-0.0035$, whereas Fig. 2 caption's $-0.00315051$ reflects finite-$t$ truncation / solver drift), and exact $t_{\max}^{(0)} = 144892.9058$.
- **Fig. 3 ($(1.25, 0.05)$):** Exact $t^*_{\mathrm{KT}} = 31.296791$ (Fig. 3 prints typo `32.2968`); exact $x_c$ has $N_c = 6$ (even!) zeros ($\bar{t} = 44.157403$), forcing $\nu_c = +0.22672131 > 0$ (Fig. 3 upper panel actually plots the negatively rescaled trajectory $-1.71406\,x_c(t)$, giving $-0.388614 t$); exact $t_{\max}^{(0)} = 29.034315$.

### 1.3 Exact $p = 1$ Bessel Benchmark Reference

For $p = 1$, the substitution $s(t) = \frac{2}{\epsilon} e^{-\epsilon t/2}$ ($s_0 \equiv s(0) = \frac{2}{\epsilon}$, $s(\infty) = 0^+$, $s'(t) = -\frac{\epsilon}{2}s$) converts $x'' + e^{-\epsilon t} x = 0$ exactly into $s^2 y'' + s y' + s^2 y = 0$ with $W_s(J_0, Y_0) = \frac{2}{\pi s}$ and $W_t(J_0(s(t)), Y_0(s(t))) = -\frac{\epsilon}{\pi}$. Every subsequent general-$p$ formula must collapse cleanly to these exact identities at $p = 1$:

- **Exact IVP solution** (correcting the sign in KT Eq. (10)):

  $$x(t) = \frac{\pi}{\epsilon}\Big[\big(-Y_1(s_0) x_0 + Y_0(s_0) v_0\big) J_0(s(t)) + \big(J_1(s_0) x_0 - J_0(s_0) v_0\big) Y_0(s(t))\Big], \qquad s_0 = \frac{2}{\epsilon}. \tag{4}$$

- **Exact asymptotic drift velocity & canonical slopes:**

  $$\nu(\epsilon; x_0, v_0) = -x_0 J_1(s_0) + v_0 J_0(s_0), \qquad \nu_c = -J_1\!\left(\frac{2}{\epsilon}\right), \qquad \nu_s = +J_0\!\left(\frac{2}{\epsilon}\right), \tag{5}$$

  with RMS amplitude $\nu_{\mathrm{norm}} = \sqrt{J_0(s_0)^2 + J_1(s_0)^2} = \sqrt{\frac{\epsilon}{\pi}}\big[1 - \frac{\epsilon}{8}\cos\frac{4}{\epsilon} + O(\epsilon^2)\big]$.
- **Exact 1D bounded subspace ($\nu = 0$) and NLO critical initial angle:**

  $$\tan\theta_{\mathrm{bdd}}(\epsilon) = \frac{J_1(2/\epsilon)}{J_0(2/\epsilon)} \implies \theta_{\mathrm{bdd}}(\epsilon) \equiv \frac{2}{\epsilon} - \frac{\pi}{4} + \frac{\epsilon}{16} + \frac{\epsilon}{8}\sin\!\left(\frac{4}{\epsilon}\right) + O(\epsilon^2) \pmod{\pi}, \tag{6}$$

  with finite equilibrium limit $|L| = R_0 / \sqrt{J_0(s_0)^2 + J_1(s_0)^2} = \sqrt{\frac{\pi}{\epsilon}}\, R_0(1 + O(\epsilon))$.
- **Exact zero count and last zeros** ($j_{0,1} = 2.404825557696\ldots$, $y_{0,1} = 0.893576966279\ldots$):

  $$N_{\mathrm{bdd}}(\epsilon) = N_s(\epsilon) = \left\lfloor \frac{2}{\pi\epsilon} + \frac{1}{4} - \frac{\epsilon}{16\pi} + O(\epsilon^3)\right\rfloor, \qquad N_c(\epsilon) \in \{N_{\mathrm{bdd}}, N_{\mathrm{bdd}}+1\}, \tag{7}$$

  $$t_{\max}^{(0)}(1, \epsilon) = \frac{2}{\epsilon}\ln\!\left(\frac{2}{\epsilon\, j_{0,1}}\right) = t^*_{\mathrm{KT}}(1, \epsilon) - \frac{2\ln(j_{0,1}/2)}{\epsilon} \approx \frac{2}{\epsilon}\ln\frac{1}{\epsilon} - \frac{0.36866037}{\epsilon} < t^*_{\mathrm{KT}}(1, \epsilon) = \frac{2}{\epsilon}\ln\frac{1}{\epsilon}. \tag{8}$$

---

## 2. Chen–Goldenfeld–Oono Renormalization Group Across the Oscillatory Phase

### 2.1 Early-Time Secular RG and the Finite-Order Validity Ladder

Expanding Eq. (1) around the unit-frequency oscillator $x'' + x = (1 - e^{-\epsilon t^p}) x = (\epsilon t^p - \frac{1}{2}\epsilon^2 t^{2p} + \cdots) x$ and applying multiplicative CGO renormalization to the forward wave $x_+(t) = A(\tau) e^{it}[1 + \epsilon f_1(t;\tau) + \epsilon^2 f_2(t;\tau) + \cdots]$ (`analysis/oscillatory_rg.md` Sec. 1.2) yields the exact $O(\epsilon^2)$ early-time RG beta function via $\partial x_+/\partial \tau|_{\tau=t} = 0$:

$$\frac{1}{A}\frac{dA}{d\tau} = \epsilon\!\left[-\frac{i}{2}\tau^p + \frac{1}{4}p\tau^{p-1} + \frac{i}{8}p(p-1)\tau^{p-2} - \cdots\right] + \epsilon^2\!\left[+\frac{i}{8}\tau^{2p} + 0\cdot\tau^{2p-1} + \frac{i}{32}p(3p-2)\tau^{2p-2} - \cdots\right] + O(\epsilon^3). \tag{9}$$

The $O(\epsilon^2)\tau^{2p-1}$ amplitude rate cancels identically ($-\frac{3p}{16} + \frac{3p}{16} = 0$), preserving the exact adiabatic amplitude rate $+\frac{1}{4}\epsilon p\tau^{p-1}$, while $O(\epsilon)$ integration yields $x_{\mathrm{RG},1}(t) = R_{\mathrm{eff}} e^{+\frac{1}{4}\epsilon t^p}\cos(t - \frac{1}{2}\epsilon\frac{t^{p+1}}{p+1} - \varphi_{\mathrm{eff}})$—automatically discovering both the dephasing scale $t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}}$ and the aging scale $t_{\mathrm{age}} = \epsilon^{-1/p}$.

Comparing neglected phase secularities defines a strict **finite-order validity ladder**:

$$t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}} \;<\; t_{\mathrm{RG},1} \sim \epsilon^{-\frac{2}{2p+1}} \;<\; \cdots \;<\; t_{\mathrm{RG},N} \sim \epsilon^{-\frac{N+1}{(N+1)p+1}} \;\uparrow\; t_{\mathrm{age}} = \epsilon^{-\frac{1}{p}}. \tag{10}$$

Because $\frac{N+1}{(N+1)p+1} < \frac{1}{p}$ for every finite $N$, **no finite-order expansion around $k = 1$ can cross the aging scale $t_{\mathrm{age}}$**; full resummation of $e^{-\epsilon t^p}$ requires slow-time WKB CGO RG.

### 2.2 The Universal $SU(1,1)$ Initial-Layer Scattering Anomaly ($t = O(1)$)

For $0 < p < 1$, $k'(t) \sim -\epsilon p t^{p-1} \to -\infty$ as $t \to 0^+$, causing the adiabaticity parameters to blow up at apparent scales $t_{\mathrm{WKB},1} = (\frac{1}{2}\epsilon p)^{\frac{1}{1-p}} \ll t_{\mathrm{WKB},2} = (\frac{1}{4}\epsilon p(1-p))^{\frac{1}{2-p}} \ll 1$. Yet the true ODE solution is completely regular ($x \in C^2([0,\infty))$, $x = x_0 + O(\epsilon)$) on $t = O(1)$; instead, the WKB derivative series is unordered throughout the **entire first oscillation period** $t_{\mathrm{init}} = O(1)$, where non-adiabatic scattering occurs.

Solving $x_1'' + x_1 = t^p x_0(t)$ exactly via variation of parameters with $x_1(0) = x_1'(0) = 0$ reduces the reflected wave to the Fresnel/Gamma integral $I_p(t) = \int_0^t s^p e^{2is}\,ds$. Rotating the contour of the Abel-regularized infinite integral onto the positive imaginary axis ($s = iv/2$) yields the exact overlap expansion for $1 \ll t \ll t_{\mathrm{age}}$ valid for **every $p > 0$**:

$$x_{1,+}(t) \sim e^{it}\!\left[-\frac{i}{2}\frac{t^{p+1}}{p+1} + \frac{1}{4}t^p + \frac{i}{8}p t^{p-1} - \frac{1}{16}p(p-1)t^{p-2} - \cdots\right] - \kappa_p e^{i\frac{\pi p}{2}}\, e^{-it}, \qquad \kappa_p \equiv \frac{\Gamma(p+1)}{2^{p+2}}. \tag{11}$$

Every term in the $e^{it}$ bracket matches the exact small-$\epsilon$ expansion of outer NLO WKB, while the counter-propagating term $-\kappa_p e^{i\pi p/2} e^{-it}$ defines an exact **$SU(1,1)$ Bogoliubov scattering matrix** mapping initial wave amplitudes $(c_+, c_-)$ at $t = 0$ to outer WKB plateau amplitudes $(C_+, C_-)$ ($|u_p|^2 - |v_p|^2 = 1$, $v_p = -\epsilon\kappa_p e^{i\pi p/2} + O(\epsilon^2)$). In amplitude–angle form ($x_0(t) = R_0\cos(t - \varphi_0)$):

$$\begin{aligned}
R_{\mathrm{out}} &= R_0\!\left[1 - \epsilon\,\kappa_p\cos\!\left(2\varphi_0 - \frac{\pi p}{2}\right) + O(\epsilon^2)\right], \\
\varphi_{\mathrm{out}} &= \varphi_0 + \epsilon\,\kappa_p\sin\!\left(2\varphi_0 - \frac{\pi p}{2}\right) + O(\epsilon^2), \\
I_{\mathrm{plateau}} &\equiv \frac{1}{2} R_{\mathrm{out}}^2 = I(0)\!\left[1 - 2\epsilon\,\kappa_p\cos\!\left(2\varphi_0 - \frac{\pi p}{2}\right) + O(\epsilon^2)\right].
\end{aligned} \tag{12}$$

Denoting $\alpha_p \equiv \kappa_p\cos(\frac{\pi p}{2})$ and $\beta_p \equiv \kappa_p\sin(\frac{\pi p}{2})$:
- **For $0 < p < 1$ (Anomalous Fractional-Power Dominance):** Since $\mu = \epsilon^{1/p} \ll \epsilon = \mu^p$, the initial-layer shift $O(\mu^p)$ is **strictly larger than the $O(\mu)$ outer NLO WKB correction**! Over $t = O(1)$, the canonical adiabatic invariant drops for $x_c$ ($\Delta I_c = -\epsilon\alpha_p < 0$) and rises for $x_s$ ($\Delta I_s = +\epsilon\alpha_p > 0$), then locks onto those shifted plateaus across the entire giant oscillatory span $1 \ll t \ll t_*$. At $p = \frac{1}{2}$, $\alpha_{1/2} = \beta_{1/2} = \frac{\sqrt{\pi}}{16} \approx 0.110778$, and $SU(1,1)$ unitarity ($|u_p| = \sqrt{1 + |v_p|^2}$) even predicts the exact $O(\epsilon^2)$ amplitude shift $A_{c,2} = A_{s,2} = \frac{1}{2}\alpha_{1/2}^2 + \beta_{1/2}^2 = \frac{3\pi}{512} \approx 0.018408$ (verified by GL8 to `0.018414`).
- **For $p = 1$:** $\alpha_1 = 0, \beta_1 = \frac{1}{8}$, so $\Delta I_{c,s} = O(\epsilon^2)$ vanishes at leading order, while $\pm\frac{\epsilon}{8}$ reproduces the exact $O(\epsilon)$ Hankel phases of $J_0, Y_0, J_1, Y_1$.
- **For $p > 1$:** $\epsilon = \mu^p \ll \mu$ is subleading to outer NLO WKB, though for $1 < p < 2$ ($\mu^2 \ll \epsilon \ll \mu$) the reversed-sign amplitude jump $\alpha_p < 0$ still exceeds the $O(\mu^2)$ WKB amplitude correction $-\frac{1}{4}Q(t)$, and at $p = 2$ ($\alpha_2 = -\frac{1}{8}$) it combines with $-\frac{1}{4}Q(0) = -\frac{\epsilon}{8}$ to yield $A_{c,s} = 1 \pm \frac{\epsilon}{8}$.
- **Wronskian Reciprocity onto Late-Time Observables:** Running Eq. (12) backward across $t = O(1)$ on the normalized bounded solution $x_{\mathrm{bdd}}$ ($x_{\mathrm{bdd}}(\infty) = 1$, whose outer plateau amplitude $R_{\mathrm{out}}^{\mathrm{bdd}}$ is fixed purely by the late-time Bessel transition layer) gives exact $O(\epsilon)$ modulations of $\nu_{\mathrm{norm}} = \sqrt{\nu_c^2 + \nu_s^2}$ and $\theta_{\mathrm{bdd}}$:

  $$\nu_{\mathrm{norm}} = R_{\mathrm{out}}^{\mathrm{bdd}}\!\left[1 + \epsilon\,\kappa_p\cos\!\left(2\theta_{\mathrm{bdd}} - \frac{\pi p}{2}\right) + O(\epsilon^2)\right], \qquad \theta_{\mathrm{bdd}} = \theta_{\mathrm{bdd}}^{\mathrm{out}} - \epsilon\,\kappa_p\sin\!\left(2\theta_{\mathrm{bdd}}^{\mathrm{out}} - \frac{\pi p}{2}\right) + O(\epsilon^2). \tag{13}$$

  At $p = 1$, Eq. (13) reproduces Eq. (5)–(6)'s exact $-\frac{\epsilon}{8}\cos(4/\epsilon)$ and $+\frac{\epsilon}{8}\sin(4/\epsilon)$ Hankel terms; at $p = 0.25$ (where $\mu = \epsilon^4 \ll 1$ while $\epsilon \sim 0.3$–$1$), Eq. (13) cuts the drift-norm error by **up to 256×** (`4.31e-2` $\to$ `1.68e-4` at $\epsilon = 0.3$)!

### 2.3 Slow-Time WKB CGO RG and Kunihiro Envelope RG to $O(\mu^3)$

Rescaling to the slow aging time $T = \mu t$ ($\mu = \epsilon^{1/p}$) puts Eq. (1) in canonical Schrödinger form $\mu^2 x_{TT} + \Omega(T)^2 x = 0$ with $\Omega(T) = e^{-\frac{1}{2}T^p}$. Both **CGO (1996, Sec. III.F) phase-coordinate RG**—transforming *only* the independent variable $d\Phi = \omega(t)\,dt$ so Eq. (1) becomes exact $x_{\Phi\Phi} + x = \eta(\Phi) x_\Phi$—and **Kunihiro's (1995) slow-time envelope RG** ($\partial x_+(T; T_0)/\partial T_0|_{T_0=T} = 0$ directly on $\mu^2 x_{TT} + \Omega^2 x = 0$) yield the **identical $O(\mu^3)$ RG flow equation** (`analysis/oscillatory_rg.md` Secs. 2.2–2.3, verified symbolically with zero residual):

$$\frac{1}{A}\frac{dA}{d\Phi} = \underbrace{\frac{1}{2}\eta}_{\text{LO amp } O(\mu)} + \underbrace{i\!\left(\frac{1}{4}\frac{d\eta}{d\Phi} - \frac{1}{8}\eta^2\right)}_{\text{NLO phase } O(\mu^2)} + \underbrace{\left(-\frac{1}{8}\frac{d^2\eta}{d\Phi^2} + \frac{1}{8}\eta\frac{d\eta}{d\Phi}\right)}_{\text{NLO amp } O(\mu^3)} + O(\mu^4). \tag{14}$$

Introducing the exact **Liouville–Green NLO potential**

$$Q(t) \equiv \frac{1}{2}\frac{d\eta}{d\Phi} - \frac{1}{4}\eta^2 = \frac{3(\omega')^2}{4\omega^4} - \frac{\omega''}{2\omega^3} = e^{\epsilon t^p}\!\left[\frac{1}{4}\epsilon p(p-1)\,t^{p-2} + \frac{1}{16}\epsilon^2 p^2\,t^{2p-2}\right], \tag{15}$$

every term of Eq. (14) integrates in closed form ($\frac{1}{2}\eta\,d\Phi = d\ln(\omega^{-1/2})$, NLO phase $= \frac{1}{2}Q\omega\,dt$, NLO amplitude $= -\frac{1}{4}dQ = d\ln[(1+Q)^{-1/4}] + O(Q^2)$), giving the **matched NLO slow-time CGO RG solution** uniformly on $1 \ll t \ll t_*$:

$$x(t) = R_{\mathrm{out}}\, e^{+\frac{1}{4}\epsilon t^p}\bigl(1 + Q(t)\bigr)^{-1/4}\cos\!\Bigl(\Phi(t) + \Phi_2^{\mathrm{ren}}(t) - \varphi_{\mathrm{out}}\Bigr). \tag{16}$$

The leading phase $\Phi(t)$ and total oscillatory phase $\Phi_\infty$ evaluate exactly via incomplete/complete Gamma functions:

$$\Phi(t) = \int_0^t e^{-\frac{1}{2}\epsilon s^p}\,ds = \frac{1}{p}\left(\frac{2}{\epsilon}\right)^{1/p}\gamma\!\left(\frac{1}{p},\, \frac{1}{2}\epsilon t^p\right) = \Phi_\infty - \frac{1}{p}\left(\frac{2}{\epsilon}\right)^{1/p}\Gamma\!\left(\frac{1}{p},\, \frac{1}{2}\epsilon t^p\right), \qquad \Phi_\infty = \Gamma\!\left(1 + \frac{1}{p}\right)\left(\frac{2}{\epsilon}\right)^{1/p}. \tag{17}$$

In the transition-approach tail $1 \ll \frac{1}{2}\epsilon t^p \ll \ln(1/\epsilon)$, expanding $\Gamma(\frac{1}{p}, \frac{1}{2}\epsilon t^p)$ yields $\Phi_\infty - \Phi(t) = s_{\mathrm{loc}}(t)[1 - \frac{2(p-1)}{\alpha t} + O((\alpha t)^{-2})]$ and $\Phi_2^{\mathrm{ren}}(t) = +\frac{1}{8 s_{\mathrm{loc}}(t)}[1 + \frac{2(p-1)}{\alpha t} + O((\alpha t)^{-2})]$, universally reproducing the Hankel phase $s - \frac{1}{8s}$ of $J_0(s), Y_0(s)$ for every $p > 0$!

### 2.4 Resolution of the $0 < p \le \frac{1}{2}$ Divergence & Reciprocal Logarithmic Phase Resonances ($p = 1/n$)

The NLO phase integrand $\Phi_2'(t) = \frac{1}{2}Q(t)\omega(t)$ diverges at $t = 0^+$ for all $0 < p < 1$, and its $(\omega')^2$ piece diverges as well for $0 < p \le \frac{1}{2}$. An exact integration-by-parts identity separates the divergence cleanly:

$$\Phi_2'(t) = \frac{1}{2}Q(t)\omega(t) = \frac{d}{dt}\!\left(\frac{1}{8}\epsilon p\,t^{p-1} e^{\frac{1}{2}\epsilon t^p}\right) - \frac{1}{32}\epsilon^2 p^2\, t^{2p-2} e^{\frac{1}{2}\epsilon t^p}. \tag{18}$$

Matching the outer antiderivative to the $t = O(1)$ inner perturbation series Eq. (11) resolves every regime of $p > 0$:
- **$p > 1$:** Both pieces converge at $0^+$, giving $\Phi_2^{\mathrm{ren}}(t) = \frac{1}{2}\int_0^t Q\omega\,ds$.
- **$p = 1$:** $\Phi_2^{\mathrm{ren}}(t) = \frac{\epsilon}{8} + \frac{\epsilon}{16}(e^{\frac{1}{2}\epsilon t} - 1)$, matching exact Bessel $J_0, Y_0$ globally to $O(\epsilon^2)$.
- **$\frac{1}{2} < p < 1$:** Dropping the singular lower boundary term $\frac{1}{8}\epsilon p s^{p-1}|_{0^+}$ leaves a convergent $(\omega')^2$ integral defining the Hadamard finite-part phase $\Phi_2^{\mathrm{ren}}(t) = \frac{1}{8}\epsilon p t^{p-1} e^{\frac{1}{2}\epsilon t^p} - \frac{1}{32}\epsilon^2 p^2\int_0^t s^{2p-2} e^{\frac{1}{2}\epsilon s^p}\,ds$, which matches Eq. (11) with zero additional constant.
- **Critical exponent $p = \frac{1}{2}$:** The second term $-\frac{\epsilon^2}{128} t^{-1} e^{\frac{1}{2}\epsilon\sqrt{t}}$ integrates to the exponential integral $-\frac{\epsilon^2}{64}\mathrm{Ei}(\frac{1}{2}\epsilon\sqrt{t})$. Because the $t = O(1)$ inner expansion contains $-\frac{\epsilon^2}{128}\ln t$ with *no* $\ln\epsilon$ dependence, inner–outer matching fixes $C_{\mathrm{match}}(\epsilon) = +\frac{\epsilon^2}{64}(\ln\frac{\epsilon}{2} + \gamma_E)$ and produces an **exact anomalous logarithmic phase shift**:

  $$\Phi_2^{\mathrm{ren}}(t)\Big|_{p=1/2} = \frac{\epsilon}{16} t^{-1/2} e^{\frac{1}{2}\epsilon\sqrt{t}} - \frac{\epsilon^2}{64}\ln\!\left(\frac{1}{\epsilon}\right) - \frac{\epsilon^2}{64}\!\left[\mathrm{Ei}\!\left(\frac{\sqrt{T}}{2}\right) + \ln 2 - \gamma_E\right] \qquad (T = \epsilon^2 t). \tag{19}$$

- **Infinite Reciprocal Resonance Sequence $p = 1/n$ ($n = 2, 3, 4, \dots$):** Expanding $e^{\frac{1}{2}\epsilon s^p} = \sum_{k=0}^\infty \frac{(\epsilon/2)^k}{k!} s^{kp}$ in Eq. (18) gives a convergent Hadamard finite-part series for all non-reciprocal $p \notin \{\frac{1}{2}, \frac{1}{3}, \dots\}$. Whenever $p = 1/n$, the $k = n - 2$ term hits $s^{-1}$ and generates a logarithmic phase resonance:

  $$\Delta\Phi_{\mathrm{res}}^{(p=1/n)} = -\frac{1}{32\, n\,(n-2)!\, 2^{n-2}}\,\epsilon^n \ln\!\left(\frac{1}{\epsilon}\right) \qquad \left(-\frac{\epsilon^2}{64}\ln\frac{1}{\epsilon},\; -\frac{\epsilon^3}{192}\ln\frac{1}{\epsilon},\; -\frac{\epsilon^4}{1024}\ln\frac{1}{\epsilon},\; \dots\right). \tag{20}$$

  Independent symplectic `GL8` integration (`verification/audit.md` Suite C2) confirms Eq. (20) to 5 significant digits for $n = 2, 3, 4$ (ratios `1.00006`, `1.00018`, `1.00004`).

### 2.5 Exact Two-Branch Lambert-$W$ Breakdown & Adiabatic Existence Bound

All oscillatory breakdown indicators ($\eta = O(1)$, $Q \sim \frac{1}{4}\eta^2 = O(1)$, $\Phi_2^{\mathrm{ren}} \sim \frac{1}{8}\eta = O(1)$, $\Phi_\infty - \Phi \sim \eta^{-1} = O(1)$, and Krisner–Troy's $\mathcal{I} \sim \frac{1}{4}\eta^{-2} = 1$) coincide on the single contour family $\alpha(t_c)/(c\,\omega(t_c)) = 1$ ($\eta(t_c) = c/2$, $s_{\mathrm{loc}}(t_c) = 2/c$). Writing $u_c = \epsilon t_c^p$ yields $u_c^{1-1/p} e^{u_c/2} = \frac{c}{p\epsilon^{1/p}}$, whose exact solution uses **Lambert $W$**:

$$u_c(\epsilon, p) = \begin{cases}
\displaystyle \frac{2(p-1)}{p}\, W_0(Z_c), & p > 1, \\[8pt]
\displaystyle 2\ln\!\left(\frac{c}{\epsilon}\right), & p = 1, \\[8pt]
\displaystyle \frac{2(p-1)}{p}\, W_{-1}(Z_c), & 0 < p < 1,
\end{cases} \qquad Z_c \equiv \frac{p}{2(p-1)}\left(\frac{c}{p\,\epsilon^{1/p}}\right)^{\frac{p}{p-1}}, \qquad t_c = \left(\frac{u_c}{\epsilon}\right)^{1/p}. \tag{21}$$

For $0 < p < 1$, $\eta(t)$ is U-shaped with global minimum $\eta_{\min} = \frac{p\epsilon^{1/p}}{2}\bigl(\frac{pe}{2(1-p)}\bigr)^{\frac{1-p}{p}}$ at $u_{\min} = \frac{2(1-p)}{p}$, yielding the **exact adiabatic existence bound** ($Z_2 > -e^{-1}$):

$$\eta_{\min}(\epsilon, p) < 1 \quad \Longleftrightarrow \quad \epsilon < \epsilon_{\mathrm{crit}}(p) \equiv \frac{2}{p}\left(\frac{1-p}{e}\right)^{1-p}, \tag{22}$$

while the principal branch $W_0(Z_2)$ gives the ultra-early apparent singularity $t_{\mathrm{WKB},1} \sim (\frac{1}{2}\epsilon p)^{\frac{1}{1-p}} \ll 1$ and the lower branch $W_{-1}(Z_2)$ gives the true late-time freeze-out time $t_*$!

Introducing the universal log-scale variable $v_* \equiv \frac{p}{2} u_* = \frac{1}{2}\alpha(t_*) t_*$, the canonical ($c = 2$, $\eta(t_*) = 1$) balance equation collapses to $v_* + (p-1)\ln v_* = \ln\frac{2}{p\epsilon}$ for **all $p > 0$**, yielding the unified asymptotic freeze-out time and transition-layer width $\Delta t = \alpha(t_*)^{-1}$:

$$t_*(\epsilon, p) = \left(\frac{2}{p\,\epsilon}\ln\frac{1}{\epsilon}\right)^{1/p}\!\left[1 - \frac{p-1}{p}\frac{\ln\ln(1/\epsilon)}{\ln(1/\epsilon)} + \frac{\ln(2/p)}{p\ln(1/\epsilon)} + O\!\left(\frac{(\ln\ln(1/\epsilon))^2}{(\ln(1/\epsilon))^2}\right)\right], \qquad \frac{\Delta t}{t_*} = \frac{1}{2 v_*} \sim \frac{1}{2\ln(1/\epsilon)}. \tag{23}$$

![Canonical solution anatomy and adiabatic invariant across p = 0.5, 1, 2, 5](numerics/figures/fig2_solution_anatomy.png)
*Figure 2 (`numerics/figures/fig2_solution_anatomy.png`): Canonical drifting $x_c(t)$ vs. rescaled bounded $\tilde{x}_{\mathrm{bdd}}(t)$ trajectories with $\pm\omega(t)^{-1/2}$ WKB envelopes (left column) and adiabatic invariant $I(t)$ (right column) for $p \in \{0.5, 1, 2, 5\}$. Note the $t = O(1)$ inset at $p = 0.5$ resolving the permanent $O(\epsilon)$ $SU(1,1)$ initial-layer jump before the flat adiabatic plateau, followed by freeze-out across the transition landmarks $t_{\max}^{(0)} < t^*_{\mathrm{KT}} < t_*$.*

---

## 3. Universal Bessel Transition Layer, Exact $O(\delta)$ Mellin Connection Matrix & RG-Optimal Pivot

### 3.1 Reduction to the Universal Order-Zero Bessel Equation

Center the stretched inner transition coordinate $\tau \equiv \alpha(t - t_*)$ at $t_*$ (where $\alpha \equiv \alpha(t_*) = 2\omega(t_*)$ so $e^{-u_*} = \alpha^2/4$). Expanding $\epsilon(t_* + \tau/\alpha)^p$ gives

$$\epsilon\left(t_* + \frac{\tau}{\alpha}\right)^p = u_* + \tau + \delta\,\tau^2 + \delta_3\,\tau^3 + \cdots, \qquad \delta \equiv \frac{p-1}{2\alpha t_*} = \frac{p-1}{4 v_*} \sim \frac{p-1}{4\ln(1/\epsilon)}, \tag{24}$$

with cubic term $\delta_3 = \frac{(p-1)(p-2)}{6 p^2 u_*^2} = O(\delta^2)$ (identically zero at $p = 1$ and $p = 2$). Passing to the universal Bessel coordinate $s \equiv e^{-\tau/2} = e^{-\frac{1}{2}\alpha(t - t_*)}$ ($\tau = -2\ln s$) transforms Eq. (1) **exactly** into

$$s^2 X_{ss} + s X_s + s^2 \exp\!\left(-4\delta(\ln s)^2 + 8\delta_3(\ln s)^3 - \cdots\right) X = 0. \tag{25}$$

For every fixed $p > 0$ as $\epsilon \to 0^+$, $\delta \to 0$ (with $\delta > 0$ for $p > 1$, $\delta = 0$ identically at $p = 1$, and $\delta < 0$ for $0 < p < 1$), so the leading-order inner freeze-out dynamics is **universally governed by the classic $p = 1$ order-zero Bessel equation** $s^2 X_{ss} + s X_s + s^2 X = 0$!

### 3.2 Exact $O(\delta)$ Perturbation & Overlap CGO RG Resummation

Expanding Eq. (25) to $O(\delta)$ in self-adjoint form $(s X_s)_s + s X = 4\delta s(\ln s)^2 X + O(\delta^2)$ and applying variation of parameters anchored at $s = 0^+$ ($t \to \infty$) defines two canonical perturbed inner basis solutions—the unique bounded solution $\mathcal{J}(s) = J_0(s) + \delta J^{(1)}(s) + O(\delta^2)$ ($\mathcal{J}(0^+) = 1$) and canonical drifting solution $\mathcal{Y}(s) = Y_0(s) + \delta Y^{(1)}(s) + O(\delta^2)$:

$$J^{(1)}(s) = 2\pi\bigl[Y_0(s)\,I_{JJ}(s) - J_0(s)\,I_{JY}(s)\bigr], \qquad Y^{(1)}(s) = 2\pi\bigl[Y_0(s)\,I_{JY}(s) - J_0(s)\,I_{YY}(s)\bigr], \tag{26}$$

where $I_{ab}(s) \equiv \int_0^s u(\ln u)^2 B_a(u) B_b(u)\,du$ ($B_J = J_0, B_Y = Y_0$).

In the oscillatory overlap domain $1 \ll s \ll e^{1/\sqrt{|\delta|}}$, Hankel asymptotics split each $I_{ab}(s)$ into a secular phase integral $\frac{s}{\pi}[(\ln s)^2 - 2\ln s + 2]$ (for $JJ, YY$), an oscillatory $\frac{(\ln s)^2}{2\pi}\cos(2s)/\sin(2s)$ term, and a universal regularized constant $C_{ab}$. Promoting amplitude and phase to sliding-scale functions $\mathcal{R}(\mu_s), \Theta(\mu_s)$ and imposing CGO RG invariance $\partial X/\partial\mu_s|_{\mu_s=s} = 0$ yields the overlap RG equations:

$$\frac{d\Theta}{ds} = -2\delta(\ln s)^2 \implies \sigma(s) = s - 2\delta s\bigl[(\ln s)^2 - 2\ln s + 2\bigr], \qquad \frac{1}{\mathcal{R}}\frac{d\mathcal{R}}{ds} = \frac{2\delta\ln s}{s} \implies A_{\mathrm{WKB}}(s) = \sqrt{\frac{2}{\pi s}}\, e^{+\delta(\ln s)^2}, \tag{27}$$

which resum all secular logarithmic growth back into the exact remaining global WKB phase $\int_t^\infty \omega(u)\,du = \sigma(s) + O(\delta^2)$ and outer WKB amplitude, leaving a finite, non-secular **$O(\delta)$ connection matrix $M(\delta)$**:

$$\begin{pmatrix} \mathcal{J}(s) \\ \mathcal{Y}(s) \end{pmatrix} = M(\delta)\begin{pmatrix} A_{\mathrm{WKB}}(s)\cos(\sigma(s) - \frac{\pi}{4}) \\ A_{\mathrm{WKB}}(s)\sin(\sigma(s) - \frac{\pi}{4}) \end{pmatrix} + O(\delta^2), \qquad M(\delta) = \begin{pmatrix} 1 - 2\pi C_{JY}\,\delta & 2\pi C_{JJ}\,\delta \\ -2\pi C_{YY}\,\delta & 1 + 2\pi C_{JY}\,\delta \end{pmatrix}. \tag{28}$$

### 3.3 Exact Evaluation of $C_{JJ}, C_{JY}, C_{YY}$ via Weber–Schafheitlin Mellin Transforms

Because $u(\ln u)^2 = \partial_\lambda^2 u^\lambda|_{\lambda=1}$, each constant satisfies $C_{ab} = M_{ab}''(1)$, where $M_{ab}(\lambda) = \int_0^\infty u^\lambda B_a(u) B_b(u)\,du$ ($-1 < \mathrm{Re}\,\lambda < 0$) is meromorphically continued past $\lambda = 1$ using the Weber–Schafheitlin integral (`analysis/transition_matching.md` Sec. 2.4):

$$M_{JJ}(\lambda) = \frac{\Gamma(-\frac{\lambda}{2})\Gamma(\frac{\lambda+1}{2})}{2\sqrt{\pi}\,\Gamma(\frac{1-\lambda}{2})^2}, \qquad M_{JY}(\lambda) = \tan\!\left(\frac{\pi\lambda}{2}\right) M_{JJ}(\lambda), \qquad M_{YY}(\lambda) = \left[1 + 2\tan^2\!\left(\frac{\pi\lambda}{2}\right)\right] M_{JJ}(\lambda). \tag{29}$$

Expanding around $\lambda = 1 + \varepsilon$ yields the three **exact universal constants** (verified to 25 digits by Cauchy contour integration and to $10^{-10}$ by direct `mpmath.quadosc` quadrature):

$$C_{JJ} = -\frac{1}{2}, \qquad C_{JY} = -\frac{\kappa_0}{\pi}, \qquad C_{YY} = -\frac{2(\kappa_0^2 + 1)}{\pi^2}, \qquad \kappa_0 \equiv 1 + \gamma_E - \ln 2 \approx 0.884068484342. \tag{30}$$

Substituting Eq. (30) into Eq. (28) yields the **exact unimodular $O(\delta)$ transition-layer connection matrix**:

$$M(\delta) = \begin{pmatrix} 1 + 2\kappa_0\,\delta & -\pi\,\delta \\ \dfrac{4}{\pi}(\kappa_0^2 + 1)\,\delta & 1 - 2\kappa_0\,\delta \end{pmatrix} + O(\delta^2), \qquad \det M(\delta) = 1 + O(\delta^2). \tag{31}$$

In particular, the unique bounded solution connects to the oscillatory zone as $\mathcal{J}(s) = (1 + 2\kappa_0\delta) A_{\mathrm{WKB}}(s)\cos(\sigma(s) - \frac{\pi}{4} + \pi\delta) + O(\delta^2)$, revealing a universal **$O(\delta)$ phase shift $+\pi\delta$** and **$O(\delta)$ amplitude factor $1 + 2\kappa_0\delta \approx 1 + 1.768137\,\delta$**.

### 3.4 RG Reparameterization Invariance, Optimal Pivot $t^*_{\mathrm{eff}}$, and Last-Zero Shift

Shifting the expansion pivot $t_* \to t_* + \xi_0/\alpha$ shifts $\sqrt{\tilde\alpha} = \sqrt{\alpha}(1 + \xi_0\delta + O(\delta^2))$ and transforms the Mellin constants according to $\tilde{C}_{JJ} = -\frac{1}{2}$ (invariant!), $\tilde{C}_{JY} = -\tilde{\kappa}_0/\pi$, and $\tilde{C}_{YY} = -2(\tilde{\kappa}_0^2 + 1)/\pi^2$ with $\tilde{\kappa}_0 = \kappa_0 - \xi_0/2$. Physical observables such as $\sqrt{\tilde\alpha}(1 + 2\tilde{\kappa}_0\delta) = \sqrt{\alpha}(1 + 2\kappa_0\delta + O(\delta^2))$ and the phase shift $+\pi\delta$ are therefore **identically invariant to $O(\delta)$**.

Choosing $\xi_0 = 2\kappa_0$ eliminates $\tilde{C}_{JY} = 0$ identically (analogous to BLM/minimal-subtraction optimal scale setting in field-theoretic RG), defining the **unique RG-optimal freeze-out pivot $t^*_{\mathrm{eff}}(\epsilon, p)$** via Eq. (21) with

$$c_{\mathrm{eff}} \equiv 2 e^{\kappa_0} = e^{1 + \gamma_E} \approx 4.84145679, \qquad s_{\mathrm{loc}}(t^*_{\mathrm{eff}}) = \frac{2}{e^{1 + \gamma_E}} \approx 0.41309880, \qquad \mathcal{A}_{\mathrm{RG}}(\epsilon, p) \equiv \sqrt{\frac{\alpha(t^*_{\mathrm{eff}})}{\pi}}. \tag{32}$$

Because $\alpha(t^*_{\mathrm{eff}})$ nonlinearly resums an infinite tower of $(\kappa_0\delta)^n$ shifts, $\mathcal{A}_{\mathrm{RG}}$ cuts the $O(\delta^2)$ amplitude residual by **8×–400×** across all $p$ (e.g., at $p = 5, \epsilon = 10^{-3}, \delta = 0.411$, linear $O(\delta)$ has `26.3%` error while $\mathcal{A}_{\mathrm{RG}}$ achieves **`0.060%`**!).

Evaluating the smallest positive root $s_1 = j_{0,1} + \delta s_1^{(1)} + O(\delta^2)$ of $\mathcal{J}(s) = 0$ via $J_1(j_{0,1}) Y_0(j_{0,1}) = \frac{2}{\pi j_{0,1}}$ gives the exact $O(\delta)$ shift of the **last bounded zero $t_{\max}^{(0)}$**:

$$s_1^{(1)} = \frac{4}{j_{0,1}\, J_1(j_{0,1})^2}\int_0^{j_{0,1}} u(\ln u)^2 J_0(u)^2\,du = +1.7960731288\ldots, \tag{33}$$

$$t_{\max}^{(0)} = t_* - \frac{2}{\alpha}\ln j_{0,1} - \frac{2\delta}{\alpha}\frac{s_1^{(1)}}{j_{0,1}} + O\!\left(\frac{\delta^2}{\alpha}\right), \qquad s_{\mathrm{WKB}}\!\left(t_{\max}^{(0)}\right) = j_{0,1} - 3.08578\,\delta + O(\delta^2). \tag{34}$$

![Universal Bessel transition collapse and O(delta) residual](numerics/figures/fig3_bessel_collapse.png)
*Figure 3 (`numerics/figures/fig3_bessel_collapse.png`): (a) Universal collapse of bounded solutions $x_{\mathrm{bdd}}(t)$ across $p \in [0.25, 10]$ onto $J_0(s_{\mathrm{WKB}})$. (b) Collapse of the rescaled non-universal residual $[x_{\mathrm{bdd}} - J_0(s)]/\delta$ onto the exact $O(\delta)$ curve $J^{(1)}(s)$ across both signs of $\delta$ (with exact value $J^{(1)}(j_{0,1}) = +0.932$). (c) Inner-core error scaling dropping from $O(|\delta|^{0.87})$ to $O(|\delta|^{2.10})$. (d) Exact $+1.7961\,\delta$ last-zero shift and $-0.8829\,\delta$ Sturm–KT gap shift.*

---

## 4. Late-Time Free-Particle RG, Sharp Sturm Threshold, and Global Matching

### 4.1 Late-Time CGO RG & Volterra Contraction Theory ($t \gg t_*$)

Perturbing around the free particle $x'' = 0$ ($x_0 = a_0 + b_0 t$) at pivot $\tau \gg t_*$ and imposing CGO RG invariance $\partial x/\partial \tau|_t = 0$ on the $O(t)$ secular term yields the exact osculating-parameter RG flow $b'(\tau) = -k(\tau)[a(\tau) + \tau b(\tau)]$, $a'(\tau) = +\tau k(\tau)[a(\tau) + \tau b(\tau)]$. Because $\int^\infty \tau k(\tau)\,d\tau < \infty$, $(b(\tau), a(\tau)) \to (\nu, a_\infty)$ for every solution.

On $C_b([t_0, \infty))$, the bounded-solution Volterra operator $(T_0 f)(t) = -\int_t^\infty (u - t) k(u) f(u)\,du$ has operator norm $\|T_0\|_\infty \le \mathcal{I}(t_0)$—precisely Krisner & Troy's integral kernel Eq. (2)! Since $\mathcal{I}(t_*) \approx \frac{1}{4} < 1$, Banach's fixed-point theorem proves that for every $c \in \mathbb{R}$, $x_{\mathrm{bdd}} = c + T_0 x_{\mathrm{bdd}}$ has a **unique** solution (so no nontrivial solution decays to $0$, and bounded solutions form an exact **1-dimensional subspace**), with super-exponential approach $x_{\mathrm{bdd}}(t) = c[1 - \frac{e^{-\epsilon t^p}}{\alpha(t)^2}(1 - \frac{3(p-1)}{\alpha t}) + O(s_{\mathrm{loc}}^4)]$. Evaluating the constant Wronskian $W[x_{\mathrm{bdd}}, x]$ (normalized by $x_{\mathrm{bdd}}(\infty) = 1$) at $t = 0$, at any zero $\bar{t}$ of $x$, and at $t = \infty$ yields two **exact global identities for all $\epsilon, p > 0$**:

$$\nu(\epsilon, p; x_0, v_0) = x_{\mathrm{bdd}}(0)\, v_0 - x_{\mathrm{bdd}}'(0)\, x_0 \qquad (\nu_c = -x_{\mathrm{bdd}}'(0),\; \nu_s = x_{\mathrm{bdd}}(0)), \tag{35a}$$

$$\nu = x_{\mathrm{bdd}}(\bar{t})\, x'(\bar{t}) \qquad \text{whenever } x(\bar{t}) = 0. \tag{35b}$$

### 4.2 Sharp Necessary-and-Sufficient Sturm Threshold vs. Krisner & Troy's $t^*_{\mathrm{KT}}$

Equation (35b) sharpens Krisner & Troy's Theorem 1.4 to absolute theoretical optimality:
- If $\bar{t} > t_{\max}^{(0)}$ (the largest positive zero of $x_{\mathrm{bdd}}$), then $x_{\mathrm{bdd}}(t) > 0$ on $[\bar{t}, \infty)$; by Sturm separation, $x$ cannot vanish again, and $x'(t)$ stays strictly bounded away from zero toward $\nu = x_{\mathrm{bdd}}(\bar{t}) x'(\bar{t}) \neq 0$.
- Conversely, if $\bar{t} < t_{\max}^{(0)}$ (even infinitesimally below!), $x_{\mathrm{bdd}}(\bar{t}) < 0$ reverses the sign of $\nu$ relative to $x'(\bar{t})$, **forcing** $x'$ to reverse sign and $x$ to cross zero again.

Expanding $\mathcal{I}(t) = 1$ around $s = 2$ gives $s(t^*_{\mathrm{KT}}) = 2[1 + c_{\mathrm{KT}}\delta + O(\delta^2)]$ with $c_{\mathrm{KT}} = 2(\ln 2)^2 - 4\ln 2 + 3 \approx 1.18831731$. Comparing with Eq. (33)–(34) establishes the **universal landmark ordering** $t_{\max}^{(0)} < t^*_{\mathrm{KT}} < t_* < t^*_{\mathrm{eff}}$ and the exact dimensionless gap:

$$\alpha\left(t^*_{\mathrm{KT}} - t_{\max}^{(0)}\right) = 2\ln\!\left(\frac{j_{0,1}}{2}\right) + 2\left(\frac{s_1^{(1)}}{j_{0,1}} - c_{\mathrm{KT}}\right)\delta + O(\delta^2) = 0.368660 - 0.882910\,\delta + O(\delta^2). \tag{36}$$

Thus Krisner & Troy's elementary integral criterion lies within just **$0.37$ transition-layer widths** of the exact Sturm limit across all $p > 0$.

### 4.3 Complete Global Closed-Form Observables (Adiabatic Bessel Regime)

Inverting $M(\delta)$ in Eq. (31) matches the outer NLO oscillatory solution Eq. (16) directly onto $c_J\mathcal{J}(s) + c_Y\mathcal{Y}(s)$ and thence to $t \to \infty$, yielding four closed-form global predictions (each reducing identically to Section 1.3 at $p = 1$):

1. **Asymptotic drift velocity $\nu(\epsilon, p; x_0, v_0) = -\frac{\alpha}{\pi} c_Y$:**

   $$\nu = -\sqrt{\frac{\alpha(t^*_{\mathrm{eff}})}{\pi}}\, R_{\mathrm{out}}\sin\!\left(\Phi_\infty - \varphi_{\mathrm{out}} - \frac{\pi}{4} + \pi\,\delta_{\mathrm{eff}}\right) + O(\delta_{\mathrm{eff}}^2), \tag{37}$$

   with $(R_{\mathrm{out}}, \varphi_{\mathrm{out}})$ from Eq. (12) (equal to $(R_0, \varphi_0) + O(\epsilon^{1/p})$ for $p > 1$, and carrying the exact $O(\epsilon)$ $SU(1,1)$ initial-layer shift for $0 < p < 1$).
2. **Bounded-solution initial angle $\theta_{\mathrm{bdd}}(\epsilon, p) = \arctan(v_0/x_0)$ and equilibrium level ($R_0 = 1$):**

   $$\theta_{\mathrm{bdd}}(\epsilon, p) \equiv \phi_{\mathrm{out}} - \epsilon\,\kappa_p\sin\!\left(2\phi_{\mathrm{out}} - \frac{\pi p}{2}\right) + O(\delta_{\mathrm{eff}}^2, \epsilon^2) \pmod{\pi}, \qquad \phi_{\mathrm{out}} \equiv \Phi_\infty - \frac{\pi}{4} + \pi\,\delta_{\mathrm{eff}}, \tag{38}$$

   $$|c_{\mathrm{bdd}}| = \sqrt{\frac{\pi}{\alpha(t^*_{\mathrm{eff}})}}\left[1 - \epsilon\,\kappa_p\cos\!\left(2\phi_{\mathrm{out}} - \frac{\pi p}{2}\right) + O(\delta_{\mathrm{eff}}^2, \epsilon^2)\right]. \tag{39}$$

3. **Exact universal integer zero count $N(\epsilon, p; \varphi_0)$:**
   Tracking the strictly increasing Prüfer angle $\tilde\Theta(t) = \arctan(-x'/x)$ from $\tilde\Theta(0) = -\varphi_0$ to $\tilde\Theta(\infty) = m\pi^-$ yields an exact topological counting formula valid across **all** regimes (adiabatic Bessel *and* sudden quench!):

   $$N(\epsilon, p; \varphi_0) = \left\lceil \frac{\Theta_{\mathrm{bdd}}^{\mathrm{unwrap}}(\epsilon, p) - \varphi_0}{\pi} \right\rceil \qquad \left(\varphi_0 \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right]\right), \tag{40}$$

   where $\Theta_{\mathrm{bdd}}^{\mathrm{unwrap}} = \Phi_\infty - \frac{\pi}{4} + \pi\delta_{\mathrm{eff}} + O(\delta^2)$ in the Bessel regime. In particular,

   $$N_c = \left\lceil \frac{\Theta_{\mathrm{bdd}}^{\mathrm{unwrap}}}{\pi} \right\rceil, \qquad N_s(\epsilon, p) \equiv N_{\mathrm{bdd}}(\epsilon, p) = \left\lceil \frac{\Theta_{\mathrm{bdd}}^{\mathrm{unwrap}} - \frac{\pi}{2}}{\pi} \right\rceil \qquad \bigl(N_c - N_s \in \{0, 1\}\bigr), \tag{41}$$

   where $N_s \equiv N_{\mathrm{bdd}}$ is an **exact topological identity** for all $\epsilon, p > 0$ (by Sturm separation on $(0, \infty)$ combined with $\nu_s = x_{\mathrm{bdd}}(0)$).

![Global observable benchmarks: drift norm, bounded angle, and zero count](numerics/figures/fig4_global_observables.png)
*Figure 4 (`numerics/figures/fig4_global_observables.png`): Global matching verification across all 89 survey runs: (a) universal collapse of $\nu_{\mathrm{norm}}$ onto the RG-optimal prediction $\sqrt{\alpha(t^*_{\mathrm{eff}})/\pi}$ (including the dramatic $p = 0.25$ $SU(1,1)$ de-modulation), (b–c) $O(\delta) \to O(\delta^2)$ error convergence of $\nu_{\mathrm{norm}}$ and $\theta_{\mathrm{bdd}}$, and (d) exact integer zero counts across five decades ($N = 1$ to $31{,}291$) with zero integer residual on 57/57 adiabatic runs.*

---

## 5. Extreme-$p$ Regimes and the Universal Gompertz Sharp-Quench Crossover

### 5.1 Ultra-Slow Stretched Exponential ($p \to 0^+$)

As $p \to 0^+$ at fixed small $\epsilon$:
- The adiabatic existence bound $\epsilon_{\mathrm{crit}}(p) \sim \frac{2}{pe} \to \infty$ is automatically satisfied, while macroscopic scales diverge super-exponentially in $1/p$: $\Phi_\infty \sim \sqrt{\frac{2\pi}{p}}(\frac{2}{pe\epsilon})^{1/p}$ and $t_* \gg \Delta t \gg t_{\mathrm{phase}} = (\frac{2}{p\epsilon})^{1/p} \gg t_{\mathrm{age}} = \epsilon^{-1/p}$.
- Remarkably, the Bessel non-universality parameter **vanishes even at fixed $\epsilon$**:

  $$\delta = -\frac{1-p}{4 v_*} \sim -\frac{1}{4\ln(2/(p\epsilon))} \longrightarrow 0^- \qquad (p \to 0^+). \tag{42}$$

  Thus the universal Bessel transition layer becomes **progressively more exact** in the stretched-exponential limit, while at modest $\epsilon$ (such as $p = 0.25, \epsilon \sim 0.3$) the $O(\epsilon)$ $SU(1,1)$ initial-layer modulation Eq. (13) dominates the $O(\delta^2)$ transition residual.

### 5.2 Sharp-Quench Cliff ($p \to \infty$) and the Universal 1-Parameter Gompertz ODE

As $p$ grows, $k(t) = e^{-(t/t_c)^p}$ ($t_c \equiv \epsilon^{-1/p}$) sharpens into a cliff of width $\Delta t_{\mathrm{cliff}} = t_c / p$ centered at $t_c$. Define the dimensionless cliff width $\kappa$ and quench sharpness $\mathcal{Q}$:

$$\kappa(\epsilon, p) \equiv \frac{t_c}{p} = \frac{\epsilon^{-1/p}}{p}, \qquad \mathcal{Q}(\epsilon, p) \equiv \frac{1}{2\kappa} = \frac{p\,\epsilon^{1/p}}{2}. \tag{43}$$

The adiabatic Bessel regime ($u_* \gg 1 \iff \delta \ll 1 \iff \kappa \gg 1$) breaks down when $\mathcal{Q} = 1$, defining the **exact Bessel-to-quench crossover exponent**:

$$p_{\mathrm{quench}}(\epsilon) = \frac{\ln(1/\epsilon)}{W_0\!\left(\frac{1}{2}\ln(1/\epsilon)\right)} \sim \frac{\ln(1/\epsilon)}{\ln\ln(1/\epsilon)} \qquad \bigl(p_{\mathrm{quench}}(10^{-4}) = 7.195,\;\; p_{\mathrm{quench}}(10^{-12}) = 14.132\bigr), \tag{44}$$

which is strictly smaller than $\ln(1/\epsilon)$ by a $\ln\ln(1/\epsilon)$ factor!

Setting $t = t_c + \kappa\xi$ and letting $p \to \infty$ with $\kappa = O(1)$ fixed replaces $(1 + \xi/p)^p \to e^\xi$, collapsing Eq. (1) **universally** onto the 1-parameter **Gompertz double-exponential oscillator**:

$$\frac{d^2 x}{d\xi^2} + \kappa^2 \exp\!\left(-e^\xi\right) x = 0, \qquad -\infty < \xi < +\infty. \tag{45}$$

Its unique normalized bounded solution ($x_{\mathrm{G,bdd}}(+\infty) = 1$) behaves as $x_{\mathrm{G,bdd}}(\xi) \sim \mathcal{A}_{\mathrm{G}}(\kappa)\cos(\kappa\xi - \phi_{\mathrm{G}}(\kappa))$ as $\xi \to -\infty$, determining $\theta_{\mathrm{bdd}} \equiv t_c + \phi_{\mathrm{G}}(\kappa) \pmod{\pi}$ and $\nu = -\mathcal{A}_{\mathrm{G}}(\kappa) R_0\sin(\theta_{\mathrm{bdd}} - \varphi_0)$ across the entire crossover:
1. **Adiabatic Bessel limit ($\kappa \gg 1$, $1 \ll p \ll p_{\mathrm{quench}}$):** With $u_{\mathrm{eff}} = 2 W_0(e^{\kappa_0}\kappa)$,

   $$\mathcal{A}_{\mathrm{G}}(\kappa) = \sqrt{\frac{u_{\mathrm{eff}}}{\pi\kappa}}\bigl(1 + O(u_{\mathrm{eff}}^{-2})\bigr), \qquad \phi_{\mathrm{G}}(\kappa) = (\ln 2 - \gamma_E)\kappa - \frac{\pi}{4} + \frac{\pi}{2 u_{\mathrm{eff}}} + O(u_{\mathrm{eff}}^{-2}), \tag{46}$$

   continuously recovering Eq. (37)–(38) and its $-\frac{\pi}{4}$ Maslov phase shift!
2. **Exact crossover point ($\kappa = 1$, $\mathcal{Q} = \frac{1}{2}$, i.e., $\ln(1/\epsilon) = p\ln p$):** $\mathcal{A}_{\mathrm{G}}(1) = 0.764760$, $\phi_{\mathrm{G}}(1) = -0.227112$.
3. **Sudden-quench cliff limit ($\kappa \ll 1$, $p \gg p_{\mathrm{quench}}$):** Iterating the Volterra equation for Eq. (45) in $\kappa^2 \ll 1$ via the exact asymptotic identity $\int_\xi^\infty (y - \xi) e^{-e^y}\,dy = \frac{1}{2}(\xi + \gamma_E)^2 + \frac{\pi^2}{12} + O(e^\xi)$ ($\xi \to -\infty$) yields:

   $$\mathcal{A}_{\mathrm{G}}(\kappa) = 1 - \frac{\pi^2}{12}\,\kappa^2 + O(\kappa^4), \qquad \phi_{\mathrm{G}}(\kappa) = -\gamma_E\,\kappa + O(\kappa^3). \tag{47}$$

   Hence for $p \gg p_{\mathrm{quench}}$, the $-\frac{\pi}{4}$ Maslov shift **disappears**, the effective switch-off time shifts earlier to $t_{\mathrm{eff}} = \int_0^\infty e^{-\epsilon t^p}\,dt = t_c\,\Gamma(1 + 1/p) = t_c(1 - \frac{\gamma_E}{p} + O(p^{-2}))$, and the observables become pure free-release kinematics with exact quadratic finite-width suppression:

   $$\theta_{\mathrm{bdd}} \equiv t_{\mathrm{eff}} + O(\kappa^3) \pmod{\pi}, \qquad \nu = -\left(1 - \frac{\pi^2 t_c^2}{12 p^2} + O(\kappa^4)\right) R_0\sin(t_{\mathrm{eff}} - \varphi_0), \qquad N = \left\lceil \frac{t_{\mathrm{eff}} - \varphi_0}{\pi}\right\rceil. \tag{48}$$

![Extreme-p regimes: 0<p<1 initial-layer anomaly, p=1/2 log resonance, and large-p Gompertz cliff](numerics/figures/fig5_extreme_p_and_initial_layer.png)
*Figure 5 (`numerics/figures/fig5_extreme_p_and_initial_layer.png`): (a–b) $0 < p < 1$ $SU(1,1)$ initial-layer jump $(I - \frac{1}{2})/\epsilon \to \mp\alpha_p$, $O(\epsilon)$ scaling, and inset confirming the $p = \frac{1}{2}$ anomalous logarithmic phase resonance (fitted slope `-0.01569` vs. exact `-1/64 = -0.015625`, `0.44%` agreement). (c) $p = 50$ sharp-quench cliff demonstrating the $-\gamma_E/p$ shift from naive $t_c$ to $t_{\mathrm{eff}} = t_c\Gamma(1+1/p)$. (d) Universal Gompertz collapse $\nu_{\mathrm{norm}}(\kappa)$ across $p \in \{5, 10, 20, 50\}$ smoothly joining $1 - \frac{\pi^2}{12}\kappa^2$ ($\kappa \ll 1$) to the RG-Bessel asymptote ($\kappa \gg 1$).*

---

## 6. Numerical Benchmarks & Independent Verification Audit

Every analytic formula and numerical claim in this study underwent two-tier validation:
1. **High-Precision Survey & Theory Benchmarking (`numerics/`):** 89 trajectories across $p \in \{0.25, 0.5, 0.75, 1, 1.5, 2, 3, 5, 10, 20, 50\}$ and $\epsilon$ down to $10^{-125}$ integrated with SciPy `DOP853` (`rtol=1e-13, atol=1e-15`, analytic $t = u^m$ regularization at $t = 0^+$ for non-integer $p$, independent forward + backward integration, max $|W - 1| = 7.96\times 10^{-11}$, exact parity and $N_s \equiv N_{\mathrm{bdd}}$ on 89/89 rows).
2. **Independent Symplectic & Arbitrary-Precision Audit (`verification/verify_all.py`, `verification/audit.md`):** Completely independent 4-stage 8th-order symplectic Gauss–Legendre (`GL8`) propagator in float64 & 35-digit `mpmath` (max $|W - 1| = 4.05\times 10^{-14}$ across $t_{\max} = 4.6\times 10^8$), exact bivariate fractional-power series at $t = 0^+$ for $0 < p < 1$ (agreeing with 35-digit `mpmath` `GL8` to $6.3\times 10^{-27}$), and 50-digit `mpmath` Bessel ground truth. All 6 master audit suites pass in `12.05 s` (exit code `0`); all 7 defects identified during iterative peer review (2 in KT Fig. 2/3 quoting, 2 in Phase 1 zero-counting, 1 minor prose-numeral typo set, and 2 minor figure-script issues) were patched and re-verified clean.

### Master Quantitative Verification Table

| Benchmark Block | Theoretical Prediction / Rate | Verified Numerical Result | Source / Suite |
| :--- | :--- | :--- | :--- |
| **Exact $p = 1$ Bessel** ($\epsilon \in [10^{-4}, 0.1]$) | $\nu_c = -J_1(2/\epsilon)$, $\nu_s = J_0(2/\epsilon)$, NLO $\theta_{\mathrm{bdd}}$ $O(\epsilon^2)$ | GL8 $\lvert \Delta\nu \rvert \le 6.1\times 10^{-13}$; $\lvert \Delta\theta_{\mathrm{NLO}} \rvert/\epsilon^2 \le 0.0153$; `DOP853` rel. err $\le 1.4\times 10^{-10}$ | Suites A1, B3 |
| **B1: Oscillatory WKB/RG + $SU(1,1)$** ($T = 0.5$) | LO $O(\epsilon)$ $\to$ NLO+$SU(1,1)$ $O(\epsilon^2)$ | $p=0.5$: slope `1.01` (`7.85e-4`) $\to$ `2.01` (`5.54e-7`, 1,400×); $p=0.75$: `1.05` $\to$ `2.00` (`1.95e-7`, 1,550×); $p=1$: `1.01` $\to$ `2.00` (`4.69e-8`, 5,700×) | `benchmark_summary.txt` B1 |
| **Reciprocal Log Resonances ($p = 1/n$)** | $\frac{d\bar\Phi}{d\ln t} = -\frac{\epsilon^n}{32 n^2 (n-2)! 2^{n-2}}$ (Eq. 20) | Independent GL8 num/exact ratios: **$p=\frac{1}{2}$: `1.000061`**; **$p=\frac{1}{3}$: `1.000181`**; **$p=\frac{1}{4}$: `1.000037`** | Suite C2 |
| **Mellin Constants ($C_{JJ}, C_{JY}, C_{YY}$)** | $-\frac{1}{2}$, $-\frac{\kappa_0}{\pi}$, $-\frac{2(\kappa_0^2+1)}{\pi^2}$ (Eq. 30) | 25-digit Cauchy contour $< 10^{-25}$; `mpmath.quadosc` $M_{ab}(-0.35)$ $< 1.1\times 10^{-9}$; direct ODE $M(\delta)$ match to 4 digits | Suite D1–D2, `transition_check.py` |
| **B2: Bessel Inner Curve** ($s \in [0.05, 3.5]$) | LO $J_0(s)$ $O(\lvert \delta \rvert)$ $\to$ $J_0 + \delta J^{(1)}$ $O(\delta^2)$ | Empirical $\lvert \delta \rvert$ slope: **`0.871` $\to$ `2.101`** (31.3× gain at $p=0.75,\epsilon=3\times 10^{-3}$; 14.1× at $p=0.5,\epsilon=10^{-2}$) | `benchmark_summary.txt` B2 |
| **B3: Last Zero & KT–Sturm Gap** | $s_1^{(1)} = +1.796073$; gap $0.368660 - 0.882910\,\delta$ | Empirical $\lvert \delta \rvert$ slopes: $s(t_{\max}^{(0)})$ **`0.924` $\to$ `2.031`**; KT–Sturm gap **`0.793` $\to$ `2.192`** | `benchmark_summary.txt` B3 |
| **B4: RG-Optimal Pivot $t^*_{\mathrm{eff}}$ + $SU(1,1)$** | $\nu_{\mathrm{norm}}, \theta_{\mathrm{bdd}}$ $O(\delta_{\mathrm{eff}}^2)$; exact integer $N$ | Drift rel. err `1.41e-5` ($p=0.5$), `4.21e-5` ($p=0.75$), `1.68e-4` ($p=0.25$, 256× $SU(1,1)$ gain), `2.07e-4` ($p=1.5$), `4.79e-4` ($p=2$); **`57/57`** adiabatic + **`16/16`** quench exact integer $N_c, N_s = N_{\mathrm{bdd}}$ | `benchmark_summary.txt` B4, Suite F1 |
| **B5: Universal Gompertz Sudden Quench** | $1-\mathcal{A}_G \sim \frac{\pi^2}{12}\kappa^2 + O(\kappa^4)$; $\phi_G \sim -\gamma_E\kappa + O(\kappa^3)$ | Empirical $\kappa$ slopes: `1.962` (`2`), residual `3.957` (`4`); `0.973` (`1`), residual `2.963` (`3`); Volterra $I_1$ ratio `1.0000` | `benchmark_summary.txt` B5, Suite D4 |

---

## 7. Connection to and Quantitative Advances Beyond Krisner & Troy (2026)

Our renormalization-group analysis directly resolves the open questions raised by Krisner & Troy (2026, p. 340) and elevates all three of their qualitative theorems to sharp, uniform asymptotics:

1. **Quantitative Resolution of Krisner & Troy's Oscillation-Duration Conjecture:**
   Krisner & Troy asked for a rigorous explanation of why solutions oscillate vastly longer for $0 < p < 1$ than for $p > 1$ (e.g., $\bar{t} \approx 2.07\times 10^5$ at $p = 0.5$ vs. $\bar{t} \approx 44.2$ at $p = 1.25$ for $\epsilon = 0.05$). Our exact Gamma-function phase $\Phi_\infty = \Gamma(1+1/p)(2/\epsilon)^{1/p}$ and Lambert-$W$ freeze-out time $t_* \sim (\frac{2}{p\epsilon}\ln\frac{1}{\epsilon})^{1/p}$ show immediately that both the zero count $N \approx \Phi_\infty/\pi$ and freeze-out time $t_*$ are strictly decreasing in $p$ whenever $\epsilon \ll 1$, exploding super-exponentially as $p \to 0^+$ and collapsing to $t_{\mathrm{eff}} = \epsilon^{-1/p}\Gamma(1+1/p)$ as $p \to \infty$ (while also pinpointing the non-asymptotic threshold where $p$-ordering can reverse if $\epsilon$ is $O(1)$!).
2. **From Qualitative Existence to Exact Global Formulas:**
   - *Theorem 1.3 (Oscillatory Phase):* Beyond strict monotonicity of amplitudes and quarter-periods, CGO RG gives the exact envelope $R_{\mathrm{out}} e^{+\frac{1}{4}\epsilon t^p}(1+Q)^{-1/4}$, exact cumulative phase $\Phi(t) + \Phi_2^{\mathrm{ren}}(t)$, the anomalous $O(\mu^p)$ $SU(1,1)$ initial-layer jump for $0 < p < 1$, and the $p = 1/n$ logarithmic phase resonances.
   - *Theorem 1.4 (Freeze-Out Threshold):* Beyond the sufficient condition $\mathcal{I}(t^*_{\mathrm{KT}}) = 1$, we evaluate $\mathcal{I}$ in incomplete Gamma functions, connect it to WKB breakdown $\eta = \frac{1}{2}$, prove that the largest bounded zero $t_{\max}^{(0)}$ is the exact necessary-and-sufficient Sturm threshold, and compute the exact gap $\alpha(t^*_{\mathrm{KT}} - t_{\max}^{(0)}) = 0.368660 - 0.882910\,\delta + O(\delta^2)$.
   - *Theorem 1.5 (Bounded Solution):* Beyond existence by topological shooting, Volterra contraction proves 1D uniqueness and non-existence of decaying solutions, while the Mellin-RG connection matrix $M(\delta)$ and optimal pivot $t^*_{\mathrm{eff}}$ yield explicit closed-form predictions for the critical initial angle $\theta_{\mathrm{bdd}}$, equilibrium level $|c_{\mathrm{bdd}}|$, drift velocity $\nu$, and exact integer zero count $N$.
3. **Outlook on Krisner & Troy's Generalizations ($Q_1, Q_2$):**
   - For general monotonically decaying stiffness $k(t) = e^{-\psi(t)}$ with $\psi''/\psi'^2 \to 0$ as $t \to \infty$ ($Q_1$), the exact same universal Bessel transition layer and $O(\delta)$ Mellin connection matrix $M(\delta)$ apply verbatim with $\alpha = \psi'(t_*)$ and $\delta = \frac{\psi''(t_*)}{2\psi'(t_*)^2}$! Whenever $k(t)$ decays only algebraically ($k(t) \sim c t^{-\gamma}$, $\gamma > 2$), $\delta = -\frac{1}{2\gamma}$ remains $O(1)$ and the inner canonical model shifts from $J_0, Y_0$ to Bessel functions of order $\nu = \frac{1}{\gamma - 2}$ (with $x(t) = \sqrt{t}\,Z_\nu(\frac{2\sqrt{c}}{\gamma-2} t^{-(\gamma-2)/2})$, smoothly recovering order $0$ as $\gamma \to \infty$).
   - For weakly coupled aging-oscillator systems ($Q_2$), the CGO RG phase-coordinate and Volterra-contraction frameworks generalize directly to matrix-valued adiabatic invariants and $Sp(2d, \mathbb{R})$ scattering matrices across the freeze-out layer.

---

## 8. Key References & Workspace Artifact Index

### References
1. **E. V. Krisner & W. C. Troy** (2026), *New insights into the behavior of the classic aging spring problem*, Discrete Contin. Dyn. Syst. **46**, 331–347 (`doi:10.3934/dcds.2025102`).
2. **H. Cheng & T. T. Wu** (1970), *An aging spring*, Stud. Appl. Math. **49**(2), 183–185 (`doi:10.1002/sapm1970492183`).
3. **L.-Y. Chen, N. Goldenfeld & Y. Oono** (1994), *Renormalization group theory for global asymptotic analysis*, Phys. Rev. Lett. **73**(10), 1311–1315 (`arXiv:cond-mat/9407024`).
4. **L.-Y. Chen, N. Goldenfeld & Y. Oono** (1996), *Renormalization group and singular perturbations: Multiple scales, boundary layers, and reductive perturbation theory*, Phys. Rev. E **54**(1), 376–394 (`arXiv:hep-th/9506161`).
5. **T. Kunihiro** (1995), *A geometrical formulation of the renormalization group method for global analysis*, Prog. Theor. Phys. **94**(4), 503–514 (`arXiv:hep-th/9505166`).
6. **R. E. L. DeVille, A. Harkin, M. Holzer, K. Josić & T. J. Kaper** (2008), *Analysis of a renormalization group method and normal form theory for perturbed ordinary differential equations*, Physica D **237**(8), 1029–1052.
7. **E. Kirkinis** (2012), *The renormalization group: A perturbation method for the graduate curriculum*, SIAM Rev. **54**(2), 374–388.
8. **C. M. Bender & S. A. Orszag** (1978/1999), *Advanced Mathematical Methods for Scientists and Engineers*, McGraw-Hill / Springer; **D. W. Jordan & P. Smith** (2007), *Nonlinear Ordinary Differential Equations*, 4th ed., Oxford Univ. Press; **S. Strogatz** (2020), *Lecture 18: Introduction to WKB Theory* (Cornell MAE 5790 / MATH 4200); **E. Hille** (1948), *Trans. Amer. Math. Soc.* **64**, 234–252; **P. Hartman** (2002), *Ordinary Differential Equations*, 2nd ed., SIAM.

### Repository Artifact Index

- **Interactive Web Paper:** [`index.html`](index.html), [`assets/`](assets/) (live at [https://jhalcrow.github.io/aging-spring-rg/](https://jhalcrow.github.io/aging-spring-rg/))
- **Literature & $p = 1$ Ground Truth:** [`docs/literature.md`](docs/literature.md)
- **Oscillatory Phase & Initial-Layer RG:** [`analysis/oscillatory_rg.md`](analysis/oscillatory_rg.md), [`scripts/oscillatory_rg_check.py`](scripts/oscillatory_rg_check.py)
- **Transition Layer, Mellin Matrix & Global Matching:** [`analysis/transition_matching.md`](analysis/transition_matching.md), [`scripts/transition_check.py`](scripts/transition_check.py)
- **High-Precision Numerical Survey, Benchmarks & Figures:** [`numerics/run_experiments.py`](numerics/run_experiments.py), [`numerics/benchmark_theory.py`](numerics/benchmark_theory.py), [`numerics/make_figures.py`](numerics/make_figures.py), [`numerics/data/summary.csv`](numerics/data/summary.csv), [`numerics/data/benchmark_global.csv`](numerics/data/benchmark_global.csv), [`numerics/data/benchmark_summary.txt`](numerics/data/benchmark_summary.txt), and Figures 1–5 in `numerics/figures/`
- **Independent Verification Audit:** [`verification/audit.md`](verification/audit.md), [`verification/verify_all.py`](verification/verify_all.py)
