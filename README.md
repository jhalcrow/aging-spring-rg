# Renormalization Group Analysis of the Generalized Aging Spring

[![Live Interactive Web Paper](https://img.shields.io/badge/Web%20Paper-Live%20Interactive-1f6feb?style=for-the-badge)](https://jhalcrow.github.io/aging-spring-rg/)
[![Full Monograph](https://img.shields.io/badge/Monograph-REPORT.md-2da44e?style=for-the-badge)](REPORT.md)
[![Krisner & Troy 2026](https://img.shields.io/badge/DOI-10.3934%2Fdcds.2025102-8250df?style=for-the-badge)](https://doi.org/10.3934/dcds.2025102)
[![License: MIT](https://img.shields.io/badge/License-MIT-f59e0b?style=for-the-badge)](LICENSE)

**Authors:** Jonathan Halcrow & Gemini Neon  
**Interactive Web Paper:** [https://jhalcrow.github.io/aging-spring-rg/](https://jhalcrow.github.io/aging-spring-rg/)  
**Full Monograph:** [`REPORT.md`](REPORT.md)

> **AI-Assisted Research & Verification Note:** This study was coauthored by Jonathan Halcrow and Gemini Neon; the analytical derivations, numerical sweeps, publication figures, and independent symplectic Gauss–Legendre (`GL8`) / 50-digit `mpmath` verification audit were produced using an AI-assisted multi-agent workflow directed by Jonathan Halcrow. Every closed-form equation, asymptotic order, dataset, figure, and verification script (`6/6` independent audit suites passing) is open and directly reproducible from this repository.

---

## The Problem

Prompted by **Steven Strogatz**, this study applies **Chen–Goldenfeld–Oono (CGO) renormalization group (RG) theory** to the generalized aging spring model recently analyzed by Edward V. Krisner and William C. Troy (*Discrete Contin. Dyn. Syst.* **46**, 2026, pp. 331–347, [`doi:10.3934/dcds.2025102`](https://doi.org/10.3934/dcds.2025102)):

$$x''(t) + e^{-\epsilon t^p} x(t) = 0, \qquad t \ge 0, \quad 0 < \epsilon \ll 1, \quad p > 0.$$

Here $k(t) = e^{-\epsilon t^p}$ is the monotonically weakening spring stiffness ($\omega(t) = e^{-\frac{1}{2}\epsilon t^p}$), generalizing the classic Bessel-solvable $p = 1$ aging spring of Cheng & Wu (1970) to accelerated degradation ($p > 1$) and decelerated stretched-exponential degradation ($0 < p < 1$). While Krisner & Troy established qualitative oscillatory structure (Theorem 1.3), a finite non-oscillation threshold $t^*_{\mathrm{KT}}(\epsilon, p)$ (Theorem 1.4), and bounded-solution existence via topological shooting (Theorem 1.5), CGO renormalization group theory yields a **complete, quantitatively predictive global theory** from $t = 0$ to $t = \infty$ across the entire $(p, \epsilon)$ plane.

---

## Six Headline Discoveries

1. **Exact $SU(1,1)$ Initial-Layer Scattering Anomaly (All $p > 0$):**
   For $0 < p < 1$, $k'(t) \sim -\epsilon p t^{p-1} \to -\infty$ as $t \to 0^+$. Although $x(t)$ remains $C^2$, WKB breaks down over the first oscillation period $t = O(1)$ and generates an exact $SU(1,1)$ Bogoliubov reflection with $\kappa_p = \Gamma(p+1)/2^{p+2}$. In the WKB parameter $\mu = \epsilon^{1/p}$, this shift is $O(\epsilon) = O(\mu^p)$—**strictly larger than the $O(\mu)$ outer NLO WKB correction** when $0 < p < 1$—permanently shifting the adiabatic invariant plateau by $\Delta I_{c,s} = \mp \epsilon\kappa_p\cos(\frac{\pi p}{2})$ and imprinting an $O(\epsilon)\cos(2\theta_{\mathrm{bdd}} - \frac{\pi p}{2})$ modulation onto late-time drift velocities (up to `256×` error reduction at $p = 0.25$).
2. **Resolution of the $0 < p \le \frac{1}{2}$ WKB Divergence & Infinite Logarithmic Phase Resonances at $p = 1/n$:**
   Matched Hadamard regularization of the NLO WKB/RG phase resolves the $t \to 0^+$ divergence for every $0 < p < 1$, revealing an **exact anomalous logarithmic phase shift $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$ at $p = \frac{1}{2}$** via $\mathrm{Ei}(\frac{1}{2}\epsilon\sqrt{t})$ and an infinite sequence of resonances $\Delta\Phi_{\mathrm{res}}^{(1/n)} = -\frac{1}{32 n(n-2)!2^{n-2}}\epsilon^n\ln(1/\epsilon)$ at every reciprocal exponent $p = 1/n$ ($n = 2, 3, 4, \dots$), independently confirmed by symplectic `GL8` integration to 5 significant digits for $n = 2, 3, 4$.
3. **Universal Order-Zero Bessel Transition Layer & Exact $O(\delta)$ Mellin Connection Matrix:**
   Around the Lambert-$W$ freeze-out scale $t_*(\epsilon, p)$, rescaling by $\Delta t = \alpha^{-1} = (\epsilon p t_*^{p-1})^{-1} \sim \frac{t_*}{2\ln(1/\epsilon)}$ collapses Eq. (1) **universally** for all fixed $p > 0$ onto the classic $p = 1$ Bessel equation $s^2 X_{ss} + s X_s + s^2 X = 0$, perturbed by $\delta = \frac{p-1}{2\alpha t_*} \sim \frac{p-1}{4\ln(1/\epsilon)}$. Weber–Schafheitlin Mellin analytic continuation evaluates the three $O(\delta)$ connection integrals in closed form ($C_{JJ} = -\frac{1}{2}$, $C_{JY} = -\kappa_0/\pi$, $C_{YY} = -2(\kappa_0^2+1)/\pi^2$ with $\kappa_0 = 1 + \gamma_E - \ln 2 \approx 0.884068484342$), predicting a universal phase shift $+\pi\delta$ and amplitude factor $1 + 2\kappa_0\delta$.
4. **RG Reparameterization Invariance & the RG-Optimal Freeze-Out Pivot $t^*_{\mathrm{eff}}$:**
   Demanding invariance under shifts of the inner expansion center identifies a unique **RG-optimal freeze-out pivot** $t^*_{\mathrm{eff}}$ ($s_{\mathrm{loc}}(t^*_{\mathrm{eff}}) = 2 e^{-(1+\gamma_E)} \approx 0.41309880$) where the $O(\delta)$ amplitude counterterm vanishes identically ($\tilde{C}_{JY} = 0$). Resumming $\mathcal{A}_{\mathrm{RG}} = \sqrt{\alpha(t^*_{\mathrm{eff}})/\pi}$ cuts amplitude errors by **10×–400×** (achieving `< 0.4%` error even at $p = 5, \delta = 0.41$).
5. **Sharp Necessary-and-Sufficient Sturm Threshold vs. Krisner & Troy's $t^*_{\mathrm{KT}}$ & Exact Integer Zero Count:**
   Evaluating Krisner & Troy's integral threshold $\mathcal{I}(t^*_{\mathrm{KT}}) = 1$ in incomplete Gamma functions shows it coincides with WKB breakdown ($\eta = \frac{1}{2} + O(\delta)$), while the global Wronskian identity $\nu = x_{\mathrm{bdd}}(\bar{t}) x'(\bar{t})$ proves that the largest bounded zero $t_{\max}^{(0)}$ is the **exact sharp threshold**, lying universally at $\alpha(t^*_{\mathrm{KT}} - t_{\max}^{(0)}) = 2\ln(j_{0,1}/2) - 0.882910\,\delta + O(\delta^2) \approx 0.368660 - 0.882910\,\delta$. Prüfer angle tracking yields the exact closed-form integer zero count $N = \lceil(\Theta_{\mathrm{bdd}}^{\mathrm{unwrap}} - \varphi_0)/\pi\rceil$ (**57/57** adiabatic runs up to $N = 31{,}291$ and **16/16** sudden-quench runs exact!) plus the exact topological identity $N_s(\epsilon, p) \equiv N_{\mathrm{bdd}}(\epsilon, p)$.
6. **Extreme-$p$ Limits & the Universal 1-Parameter Gompertz Sharp-Quench Crossover:**
   As $p \to 0^+$, $\delta \sim -\frac{1}{4\ln(2/(p\epsilon))} \to 0^-$ so the Bessel layer becomes *progressively more exact* while zero counts explode as $\Phi_\infty/\pi \sim \sqrt{\frac{2}{\pi p}}(\frac{2}{pe\epsilon})^{1/p}$. For large $p$, the adiabatic Bessel regime collapses at $p_{\mathrm{quench}}(\epsilon) = \frac{\ln(1/\epsilon)}{W_0(\frac{1}{2}\ln(1/\epsilon))} \sim \frac{\ln(1/\epsilon)}{\ln\ln(1/\epsilon)}$ ($\kappa \equiv \epsilon^{-1/p}/p = O(1)$) onto the exact 1-parameter **Gompertz double-exponential oscillator** $x_{\xi\xi} + \kappa^2 e^{-e^\xi} x = 0$, bridging the Bessel regime ($\kappa \gg 1$, Maslov shift $-\frac{\pi}{4}$) through the crossover ($\kappa = 1$: $\mathcal{A}_G = 0.764760$, $\phi_G = -0.227112$) into the sudden-quench cliff ($\kappa \ll 1$: $\mathcal{A}_G = 1 - \frac{\pi^2}{12}\kappa^2 + O(\kappa^4)$, $\phi_G = -\gamma_E\kappa + O(\kappa^3)$, $t_{\mathrm{eff}} = \epsilon^{-1/p}\Gamma(1+1/p)$, zero Maslov shift).

---

## Master Time-Scale Taxonomy

| # | Time Scale / Regime | Formula / Scaling | Physical & RG Mechanism | Valid Analytic Description |
| :-: | :--- | :--- | :--- | :--- |
| 0 | *Apparent WKB singularities* ($0 < p < 1$) | $t_{\mathrm{WKB},1} = (\frac{1}{2}\epsilon p)^{\frac{1}{1-p}} \ll t_{\mathrm{WKB},2} = (\frac{1}{4}\epsilon p(1-p))^{\frac{1}{2-p}} \ll 1$ | $\eta = 1$ ($W_0$ branch) & $\lvert Q \rvert = 1$ artifacts of differentiating $t^p$ inside 1 period | ODE solution is $C^2$ regular ($x = x_0 + O(\epsilon)$) |
| 1 | **Fast oscillation & initial layer** | $t_{\mathrm{init}} = O(1)$ ($t_{\mathrm{osc}}(0) = 2\pi$) | Non-adiabatic $SU(1,1)$ scattering at $t = 0^+$ ($\kappa_p = \Gamma(p+1)/2^{p+2}$) | Exact $O(\epsilon)$ contour integral |
| 2 | **Naive dephasing scale** | $t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}}$ | Naive $O(\epsilon)$ secular phase $\frac{\epsilon t^{p+1}}{2(p+1)} = O(1)$ | Naive perturbation fails; $O(\epsilon)$ early CGO RG valid |
| 3 | **$N$-th order early-RG breakdown** | $t_{\mathrm{RG},N} \sim \epsilon^{-\frac{N+1}{(N+1)p+1}}$ ($t_{\mathrm{RG},1} \sim \epsilon^{-\frac{2}{2p+1}}$) | First neglected $O(\epsilon^{N+1})$ phase secularity reaches $O(1)$ | Finite-order RG around $k = 1$ fails; switch to slow-time WKB RG |
| 4 | **Aging (stiffness-decay) scale** | $t_{\mathrm{age}} = \epsilon^{-1/p} = \mu^{-1}$ ($T = \mu t = O(1)$) | $k(t)$ drops by $e^{-1}$, amplitude grows $e^{u/4}$, $O(\epsilon^{-1/p})$ cycles elapsed | Slow-time NLO WKB CGO RG / Kunihiro envelope RG |
| 5 | **Transition-approach tail** | $t_{\mathrm{age}} \ll t \ll t_*$ ($1 \ll u \ll \ln(1/\epsilon)$) | $s_{\mathrm{loc}} = 1/\eta \gg 1$; $\Phi_\infty - \Phi \sim s_{\mathrm{loc}}$, $\Phi_2^{\mathrm{ren}} \sim \frac{1}{8 s_{\mathrm{loc}}}$ | Universal Bessel Hankel overlap & overlap CGO RG |
| 6 | **Freeze-out transition layer** | $t_* \sim (\frac{2}{p\epsilon}\ln\frac{1}{\epsilon})^{1/p}$, width $\Delta t = \alpha^{-1} \sim \frac{t_*}{2\ln(1/\epsilon)}$ | $\eta = O(1)$; landmarks $t_{\max}^{(0)} < t^*_{\mathrm{KT}} < t_* < t^*_{\mathrm{eff}}$ span $O(\Delta t)$ | Universal Bessel $J_0, Y_0$ + $O(\delta)$ Mellin matrix & $t^*_{\mathrm{eff}}$ |
| 7 | **Late-time monotonic freeze-out** | $t \gg t_*$ ($s_{\mathrm{loc}} \ll 1$, $\mathcal{I}(t) \ll 1$) | Stiffness exponentially negligible; free-particle inertia dominates | Osculating free-particle CGO RG & Volterra contraction |
| 8 | *Large-$p$ Gompertz cliff crossover* | $\kappa = \frac{\epsilon^{-1/p}}{p} = O(1) \iff p \sim p_{\mathrm{quench}} \sim \frac{\ln(1/\epsilon)}{\ln\ln(1/\epsilon)}$ | Cliff width $\Delta t_{\mathrm{cliff}} = t_c/p$ shrinks to $O(1)$ period | Universal Gompertz ODE $x_{\xi\xi} + \kappa^2 e^{-e^\xi} x = 0 \to$ sudden quench |

---

## Visual Highlights

### Global Time-Scale Hierarchy & $(p, \epsilon)$ Regime Map

![Time-scale hierarchy and global (p, eps) regime map](numerics/figures/fig1_timescales_regimes.png)

### Universal Bessel Transition Collapse & Exact $O(\delta)$ Residual

![Universal Bessel transition collapse and O(delta) residual](numerics/figures/fig3_bessel_collapse.png)

*(All five 300-DPI publication figures are available in [`numerics/figures/`](numerics/figures/) and embedded with interactive zoom in the [Live Web Paper](https://jhalcrow.github.io/aging-spring-rg/).)*

---

## Quick-Start Reproduction

Clone the repository, install the five standard scientific Python dependencies, and run the independent verification suite or regenerate every numerical dataset and figure from scratch:

```bash
git clone https://github.com/jhalcrow/aging-spring-rg.git
cd aging-spring-rg
pip install -r requirements.txt

# 1. Run the independent 6-suite mathematical & numerical audit (~12 s, 6/6 PASS)
python verification/verify_all.py

# 2. Verify analytic oscillatory-phase and transition-layer scripts (7/7 and 8/8 PASS)
python scripts/oscillatory_rg_check.py
python scripts/transition_check.py

# 3. Re-run the full 89-case DOP853 survey, theory benchmarks, and all 5 figures
python numerics/run_experiments.py
python numerics/benchmark_theory.py
python numerics/make_figures.py
```

---

## Repository Layout

```text
aging-spring-rg/
├── index.html                          # Interactive publication web paper (GitHub Pages)
├── assets/                             # Web paper stylesheet & live JS time-scale explorer
├── REPORT.md                           # Unified, self-contained research monograph
├── docs/
│   └── literature.md                   # Krisner & Troy (2026) audit, CGO/Kunihiro protocols, p=1 Bessel benchmark
├── analysis/
│   ├── oscillatory_rg.md               # Early/slow-time CGO RG, SU(1,1) initial layer, p=1/n log resonances
│   └── transition_matching.md          # Universal Bessel layer, O(delta) Mellin matrix, t_eff*, Gompertz cliff
├── scripts/
│   ├── oscillatory_rg_check.py         # Symbolic & numerical verification of oscillatory-phase derivations (7/7 PASS)
│   └── transition_check.py             # Symbolic & numerical verification of transition & global matching (8/8 PASS)
├── numerics/
│   ├── run_experiments.py              # 89-run DOP853 forward/backward survey (rtol=1e-13, atol=1e-15)
│   ├── benchmark_theory.py             # Phase 2 global theory-vs-numerics benchmark suite
│   ├── make_figures.py                 # Generates all five 300-DPI publication figures
│   ├── data/                           # summary.csv, benchmark_global.csv, benchmark_summary.txt
│   └── figures/                        # fig1_timescales_regimes.png .. fig5_extreme_p_and_initial_layer.png
├── verification/
│   ├── verify_all.py                   # Independent symplectic GL8 + 50-digit mpmath master audit (6/6 PASS)
│   └── audit.md                        # Complete formula-by-formula verification report & bug-resolution log
├── requirements.txt
└── LICENSE                             # MIT License
```

---

## Citation & License

If you build upon this analysis or code, please cite the original problem paper by Krisner & Troy (2026) alongside this repository:

```bibtex
@article{krisner2026aging,
  author  = {Krisner, Edward V. and Troy, William C.},
  title   = {New insights into the behavior of the classic aging spring problem},
  journal = {Discrete and Continuous Dynamical Systems},
  volume  = {46},
  pages   = {331--347},
  year    = {2026},
  doi     = {10.3934/dcds.2025102}
}

@misc{halcrow2026agingspringrg,
  author = {Halcrow, Jonathan and Gemini Neon},
  title  = {Renormalization Group Analysis of the Generalized Aging Spring},
  year   = {2026},
  url    = {https://github.com/jhalcrow/aging-spring-rg}
}
```

Released under the [MIT License](LICENSE) (Copyright © 2026 Jonathan Halcrow).
