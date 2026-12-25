# Oscillatory Phase & Chen–Goldenfeld–Oono Renormalization Group Analysis of the Generalized Aging Spring

**Target Equation:**

$$x'' + e^{-\epsilon t^p} x = 0, \qquad t \ge 0, \quad 0 < \epsilon \ll 1, \quad p > 0, \tag{1}$$

with instantaneous stiffness $k(t) = e^{-\epsilon t^p}$, instantaneous frequency $\omega(t) = \sqrt{k(t)} = e^{-\frac{1}{2}\epsilon t^p}$ ($\omega(0) = 1$), and canonical fundamental solutions

$$x_c(0) = 1,\; x_c'(0) = 0; \qquad x_s(0) = 0,\; x_s'(0) = 1 \qquad \bigl(W(x_c, x_s) \equiv 1\bigr),$$

or general initial data $x(0) = \alpha = R_0\cos\theta_0$, $x'(0) = \beta = -R_0\sin\theta_0$ (corresponding to unperturbed motion $x_0(t) = R_0\cos(t + \theta_0)$ and initial phase angle $\theta_{\mathrm{init}} \equiv \arctan(\beta/\alpha) = -\theta_0$).

This document gives a self-contained, symbolically and numerically verified Chen–Goldenfeld–Oono (CGO) renormalization group (RG) analysis of the entire oscillatory phase $0 \le t \ll t^*(\epsilon, p)$ of the Krisner & Troy (2026) generalized aging spring ([literature.md](../docs/literature.md)), connecting directly to exact $p = 1$ Bessel ($J_0, Y_0$) ground truth, Krisner & Troy's Theorem 1.4 freeze-out threshold $\mathcal{I}(t^*) = 1$, and the transition-layer matching regime $t \sim t^*$. Every formula below is verified symbolically (SymPy) and numerically (SciPy `DOP853` at `rtol=1e-13, atol=1e-15` + exact Bessel) in [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py).

---

## Executive Summary of Principal Analytic Results

1. **Early-Time CGO RG & Exact Validity Hierarchy (Section 1):**
   Naive perturbation around $k = 1$ fails at the dephasing scale $t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}}$. First-order early-time CGO RG resums both leading phase drift $-\frac{1}{2}\epsilon\frac{t^{p+1}}{p+1}$ and amplitude growth $e^{+\frac{1}{4}\epsilon t^p}$, extending validity past $t_{\mathrm{deph}}$ up to $t_{\mathrm{RG},1} \sim \epsilon^{-\frac{2}{2p+1}}$. At $N$-th order, early-time RG fails at $t_{\mathrm{RG},N} \sim \epsilon^{-\frac{N+1}{(N+1)p+1}} < t_{\mathrm{age}} \equiv \epsilon^{-1/p}$; crossing the aging scale $t_{\mathrm{age}}$ requires full non-perturbative resummation of $e^{-\epsilon t^p}$ via slow-time WKB CGO RG.
2. **Exact $SU(1,1)$ Initial-Layer Scattering Anomaly for All $p > 0$ (Section 1.3):**
   Near $t \to 0^+$ when $0 < p < 1$, $k'(t) = -\epsilon p t^{p-1} e^{-\epsilon t^p} \to -\infty$. Although the true ODE solution is regular ($x = x_0 + O(\epsilon)$) on $t = O(1)$, the WKB derivative series fails for $t \lesssim O(1)$ (generating apparent WKB breakdown artifacts at $t_{\mathrm{WKB},1} = (\frac{1}{2}\epsilon p)^{\frac{1}{1-p}} \ll t_{\mathrm{WKB},2} = (\frac{1}{4}\epsilon p(1-p))^{\frac{1}{2-p}} \ll 1$). Exact matching of the $t = O(1)$ initial layer to outer WKB across $1 \ll t \ll \epsilon^{-1/p}$ yields an exact $SU(1,1)$ Bogoliubov scattering shift valid for **all** $p > 0$:

   $$R_{\mathrm{eff}} = R_0\!\left[1 - \epsilon\,\kappa_p\cos\!\left(2\theta_0 + \frac{\pi p}{2}\right) + O(\epsilon^2)\right], \qquad \theta_{\mathrm{eff}} = \theta_0 + \epsilon\,\kappa_p\sin\!\left(2\theta_0 + \frac{\pi p}{2}\right) + O(\epsilon^2), \qquad \kappa_p \equiv \frac{\Gamma(p+1)}{2^{p+2}}.$$

   In the outer WKB small parameter $\mu \equiv \epsilon^{1/p}$, this shift is $O(\epsilon) = O(\mu^p)$: for **$0 < p < 1$**, it is a **fractional power of $\mu$ strictly larger than the $O(\mu)$ second-order outer WKB correction**, producing a permanent $O(\epsilon)$ jump in the adiabatic invariant plateau $I_{\mathrm{plateau}} = I(0)[1 - 2\epsilon\kappa_p\cos(2\theta_0 + \frac{\pi p}{2})]$ and imprinting an $O(\epsilon)\cos(-2\theta_{\mathrm{bdd}} + \frac{\pi p}{2})$ modulation onto the late-time drift norm $\nu_{\mathrm{norm}}$!
3. **Slow-Time WKB CGO RG to $O(\mu^3)$, Gamma-Function Phases & Resolution of the $0 < p \le \frac{1}{2}$ Divergence (Section 2):**
   Both CGO (1996, Sec. III.F) phase-coordinate RG on $x_{\Phi\Phi} + x = \eta_1(\Phi) x_\Phi$ and slow-time / Kunihiro envelope RG on $\mu^2 x_{TT} + \Omega(T)^2 x = 0$ carried to $O(\mu^3)$ recover the exact leading adiabatic invariant $\omega^{-1/2} = e^{\frac{1}{4}\epsilon t^p}$, exact NLO phase $\Phi_2(t) = \frac{1}{2}\int Q\omega\,dt$, and exact NLO amplitude $(1 + Q(t))^{-1/4}$. The leading phase is exact in incomplete/complete Gamma functions:

   $$\Phi(t) = \frac{1}{p}\left(\frac{2}{\epsilon}\right)^{1/p}\gamma\!\left(\frac{1}{p},\, \frac{1}{2}\epsilon t^p\right), \qquad \Phi_\infty = \Gamma\!\left(1 + \frac{1}{p}\right)\left(\frac{2}{\epsilon}\right)^{1/p}.$$

   An exact integration-by-parts identity $\frac{1}{2}Q\omega = \frac{d}{dt}\!\left(\frac{1}{8}\epsilon p t^{p-1} e^{\frac{1}{2}\epsilon t^p}\right) - \frac{1}{32}\epsilon^2 p^2 t^{2p-2} e^{\frac{1}{2}\epsilon t^p}$ reveals a sharp sub-regime transition at $p = 1$ and $p = \frac{1}{2}$:
   - For $\frac{1}{2} < p < 1$, $\omega''$ diverges at $0^+$ while $(\omega')^2$ converges, yielding a finite matched Hadamard phase $\Phi_2^{\mathrm{ren}}(t)$.
   - At the critical exponent **$p = \frac{1}{2}$**, the $(\omega')^2$ integral diverges logarithmically at $0^+$; inner–outer matching regularizes it via $\mathrm{Ei}(\frac{1}{2}\epsilon\sqrt{t})$ and produces an **exact anomalous logarithmic phase resonance $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$** (verified numerically to 5 significant digits).
   - For $0 < p < \frac{1}{2}$, Hadamard finite-part regularization yields a convergent series for non-reciprocal $p$, punctuated by an infinite sequence of higher-order logarithmic resonances $-\frac{1}{32 n (n-2)! 2^{n-2}}\epsilon^n\ln(1/\epsilon)$ at every reciprocal exponent $p = 1/n$ ($n = 2, 3, 4, \dots$).
4. **Universal Breakdown Criterion & Time-Scale Taxonomy (Section 3):**
   All oscillatory RG/WKB breakdown criteria ($\eta_1 \equiv |\omega'/\omega^2| \sim 1$, $Q \sim 1$, $\Phi_2^{\mathrm{ren}} \sim 1$, remaining phase $\Phi_\infty - \Phi \sim 1$, and Krisner & Troy's Theorem 1.4 threshold $\mathcal{I}(t^*) = 1 \iff \eta_1(t^*) = \frac{1}{2}$) coincide at a single freeze-out scale $t^*(\epsilon, p)$ given in exact closed form by Lambert $W$ ($W_0$ for $p > 1$, $W_{-1}$ for $0 < p < 1$, while $W_0$ for $0 < p < 1$ captures the initial-layer artifact $t_{\mathrm{WKB},1}$ and yields the adiabatic existence criterion $\epsilon < \frac{2}{p}(\frac{1-p}{e})^{1-p}$). For large $p$, the adiabatic oscillatory regime collapses into a sudden Gompertz cliff at $\kappa \equiv \epsilon^{-1/p}/p = O(1) \iff p\ln p \sim \ln(1/\epsilon)$.

---

## 1. Early-Time CGO Renormalization Group & the Initial Layer

### 1.1 Naive Perturbation Around $k = 1$ and Exact $O(\epsilon)$ Scattering Integral

Rewrite Eq. (1) as a perturbation of the unit-frequency harmonic oscillator:

$$x'' + x = \bigl(1 - e^{-\epsilon t^p}\bigr) x = \left(\epsilon t^p - \frac{1}{2}\epsilon^2 t^{2p} + \frac{1}{6}\epsilon^3 t^{3p} - \cdots\right) x. \tag{2}$$

Expanding naively as $x(t) = x_0(t) + \epsilon x_1(t) + \epsilon^2 x_2(t) + \cdots$ gives at $O(1)$:

$$x_0'' + x_0 = 0 \implies x_0(t) = c_+ e^{it} + c_- e^{-it} = R_0\cos(t + \theta_0), \qquad c_\pm = \frac{1}{2} R_0 e^{\pm i\theta_0} = \frac{1}{2}(\alpha \mp i\beta). \tag{3}$$

At $O(\epsilon)$, $x_1'' + x_1 = t^p x_0(t)$. By variation of parameters with exact initial data $x_1(0) = x_1'(0) = 0$:

$$x_1(t) = \int_0^t \sin(t - s)\, s^p \bigl(c_+ e^{is} + c_- e^{-is}\bigr)\, ds = c_+ x_{1,+}(t) + c_- \overline{x_{1,+}(t)}, \tag{4}$$

where the positive-frequency component is

$$x_{1,+}(t) = \frac{e^{it}}{2i}\int_0^t s^p\, ds - \frac{e^{-it}}{2i}\int_0^t s^p e^{2is}\, ds = -\frac{i}{2}\frac{t^{p+1}}{p+1} e^{it} + \frac{i}{2} e^{-it}\, I_p(t), \qquad I_p(t) \equiv \int_0^t s^p e^{2is}\, ds. \tag{5}$$

**Exact structure of $I_p(t)$ for all $p > 0$:** Integrating by parts once (valid down to $s = 0$ for **all** $p > 0$ since $s^p|_{s=0} = 0$ and $s^{p-1}$ is locally integrable at $0^+$!) yields

$$I_p(t) = \frac{t^p e^{2it}}{2i} - \frac{p}{2i}\int_0^t s^{p-1} e^{2is}\, ds, \tag{6}$$

and hence

$$x_{1,+}(t) = e^{it}\!\left(-\frac{i}{2}\frac{t^{p+1}}{p+1} + \frac{1}{4} t^p\right) - \frac{p}{4} e^{-it}\int_0^t s^{p-1} e^{2is}\, ds. \tag{7}$$

To obtain the asymptotic behavior of $x_{1,+}(t)$ entering the overlap domain $1 \ll t \ll \epsilon^{-1/p}$, rotate the contour of the Abel-regularized infinite integral onto the positive imaginary axis $s = i u / 2$ ($u \in [0, \infty)$):

$$I_p(\infty) \equiv \lim_{\delta \to 0^+}\int_0^\infty s^p e^{(2i - \delta)s}\, ds = \left(\frac{i}{2}\right)^{p+1}\int_0^\infty u^p e^{-u}\, du = \frac{\Gamma(p+1)}{2^{p+1}} e^{i\frac{\pi}{2}(p+1)}, \tag{8}$$

(equivalently, $\int_0^\infty s^{p-1} e^{2is}\, ds = \frac{\Gamma(p)}{2^p} e^{i\frac{\pi}{2} p}$ converges conditionally for $0 < p < 1$ and holds by analytic continuation / Abel regularization for all $p > 0$). Splitting $I_p(t) = I_p(\infty) - \int_t^\infty s^p e^{2is}\, ds$ and integrating the tail by parts repeatedly gives the exact large-$t$ asymptotic expansion:

$$I_p(t) \sim \frac{\Gamma(p+1)}{2^{p+1}} e^{i\frac{\pi}{2}(p+1)} + e^{2it}\sum_{n=0}^{\infty} \frac{(-1)^n (p)_n}{(2i)^{n+1}} t^{p-n} \qquad (t \to \infty), \tag{9}$$

where $(p)_n \equiv p(p-1)\cdots(p-n+1)$ is the falling factorial. Substituting Eq. (9) into Eq. (5) produces a remarkable decomposition of $x_{1,+}(t)$ for $t \gg 1$:

$$x_{1,+}(t) \sim e^{it}\!\left[-\frac{i}{2}\frac{t^{p+1}}{p+1} + \frac{1}{4} t^p + \frac{i}{8} p\, t^{p-1} - \frac{1}{16} p(p-1)\, t^{p-2} - \frac{i}{32} p(p-1)(p-2)\, t^{p-3} + \cdots\right] - \kappa_p e^{i\frac{\pi}{2} p}\, e^{-it}, \tag{10}$$

where

$$\kappa_p \equiv \frac{\Gamma(p+1)}{2^{p+2}}, \qquad \alpha_p \equiv \kappa_p\cos\!\left(\frac{\pi p}{2}\right), \qquad \beta_p \equiv \kappa_p\sin\!\left(\frac{\pi p}{2}\right). \tag{11}$$

Every term in the $e^{it}$ bracket of Eq. (10) is a secular/adiabatic forward-wave term:
- $-\frac{i}{2}\frac{t^{p+1}}{p+1}$: $O(\epsilon)$ expansion of the leading WKB phase $\Phi(t) = \int_0^t e^{-\frac{1}{2}\epsilon s^p}\,ds$;
- $+\frac{1}{4} t^p$: $O(\epsilon)$ expansion of the leading WKB amplitude $\omega(t)^{-1/2} = e^{+\frac{1}{4}\epsilon t^p}$;
- $+\frac{i}{8} p t^{p-1}$: $O(\epsilon)$ expansion of the NLO WKB phase $\Phi_2(t) = \frac{1}{2}\int Q\omega\,ds$;
- $-\frac{1}{16} p(p-1) t^{p-2}$: $O(\epsilon)$ expansion of the NLO WKB amplitude $(1+Q)^{-1/4}$;
- $-\frac{i}{32} p(p-1)(p-2) t^{p-3}$: $O(\epsilon)$ expansion of the 3rd-order WKB phase $-\frac{1}{8} Q_\Phi$.

Meanwhile, the final term $-\kappa_p e^{i\frac{\pi}{2} p} e^{-it}$ is a **counter-propagating reflected wave** generated by non-adiabatic scattering off the initial boundary $t = 0^+$.

---

### 1.2 Multiplicative CGO Renormalization Group at $O(\epsilon)$ and $O(\epsilon^2)$

Following Chen, Goldenfeld & Oono (1994; 1996, Sec. II.C), we renormalize the secular terms of the naive expansion without assuming multiple time scales *a priori*. Represent the forward-wave slow envelope as $x_+(t) = A_0 e^{it}\bigl[1 + \epsilon f_1(t; t_0) + \epsilon^2 f_2(t; t_0) + \cdots\bigr]$ anchored at an arbitrary reference time $t_0 > 0$. Substituting into Eq. (2) yields the hierarchy

$$f_1'' + 2i f_1' = t^p, \qquad f_2'' + 2i f_2' = t^p f_1(t; t_0) - \frac{1}{2} t^{2p}. \tag{12}$$

Inverting $2i + D$ asymptotically ($D = d/dt$, valid for $t \gg 1$) via $f_k' = \sum_{n=0}^\infty \frac{(-1)^n}{(2i)^{n+1}} D^n \mathrm{RHS}_k$ and integrating from $t_0$ to $t$ gives at $O(\epsilon)$:

$$f_1'(t) = -\frac{i}{2} t^p + \frac{1}{4} p\, t^{p-1} + \frac{i}{8} p(p-1)\, t^{p-2} - \frac{1}{16} p(p-1)(p-2)\, t^{p-3} - \frac{i}{32} p(p-1)(p-2)(p-3)\, t^{p-4} + \cdots, \tag{13}$$

$$f_1(t; t_0) = -\frac{i}{2}\frac{t^{p+1} - t_0^{p+1}}{p+1} + \frac{1}{4}(t^p - t_0^p) + \frac{i}{8} p(t^{p-1} - t_0^{p-1}) - \frac{1}{16} p(p-1)(t^{p-2} - t_0^{p-2}) + \cdots. \tag{14}$$

**CGO Renormalization Step:** Split every secular interval as $t^q - t_0^q = (t^q - \tau^q) + (\tau^q - t_0^q)$ at an arbitrary sliding renormalization scale $\tau$, and absorb all $(\tau, t_0)$-dependent divergences into a multiplicative renormalization constant $A_0 = Z(\tau, t_0) A(\tau)$, where $Z = 1 + \epsilon Z_1(\tau, t_0) + \epsilon^2 Z_2(\tau, t_0) + \cdots$ cancels $f_1(\tau; t_0)$ and the secular $(\tau, t_0)$ parts of $f_2$. The renormalized expansion takes the form

$$x_+(t) = A(\tau) e^{it}\Bigl[1 + \epsilon f_1(t; \tau) + \epsilon^2 f_2(t; \tau) + O(\epsilon^3)\Bigr], \qquad f_1(\tau; \tau) = f_2(\tau; \tau) = 0. \tag{15}$$

Imposing RG invariance $\left.\frac{\partial x_+}{\partial \tau}\right|_{\tau = t} = 0$ and noting that $\left.\frac{\partial}{\partial \tau}\int_\tau^t f_k'(s; \tau)\,ds\right|_{\tau=t} = -f_k'(t; t)$ immediately yields the **early-time CGO RG flow equation** (verified symbolically to four consecutive derivative orders at both $O(\epsilon)$ and $O(\epsilon^2)$ in Test 1B of [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py)):

$$\begin{aligned}
\frac{1}{A}\frac{dA}{d\tau} &= \epsilon\!\left[-\frac{i}{2}\tau^p + \frac{1}{4} p\tau^{p-1} + \frac{i}{8} p(p-1)\tau^{p-2} - \frac{1}{16} p(p-1)(p-2)\tau^{p-3} + \cdots\right] \\
&\quad + \epsilon^2\!\left[+\frac{i}{8}\tau^{2p} + 0\cdot\tau^{2p-1} + \frac{i}{32} p(3p-2)\tau^{2p-2} - \frac{1}{32} p(p-1)(5p-4)\tau^{2p-3} + \cdots\right] + O(\epsilon^3).
\end{aligned} \tag{16}$$

Notice two non-trivial consistency checks built into Eq. (16):
- The $O(\epsilon^2)$ $\tau^{2p+1}$ term (arising from $t^p f_1$ in $R_2$) is strictly the exponentiation $\frac{1}{2!}(-\frac{i}{2}\frac{t^{p+1}-\tau^{p+1}}{p+1})^2$ of the $O(\epsilon)$ phase and cancels identically from the beta function.
- The $O(\epsilon^2)$ $\tau^{2p-1}$ amplitude rate vanishes identically (exact cancellation $-\frac{3p}{16} + \frac{3p}{16} = 0$), matching $\frac{d}{dt}\ln(\omega^{-1/2}) = +\frac{1}{4}\epsilon p t^{p-1}$ which is exact to all orders in $\epsilon$!
- Every term in Eq. (16) reproduces the exact $\epsilon$-expansion of the NLO WKB complex rate $i\omega(1 + \frac{1}{2}Q) - \frac{\omega'}{2\omega} - \frac{Q'}{4(1+Q)}$!

Setting $\tau = t$ and integrating Eq. (16) at $O(\epsilon)$ yields the leading early-time CGO RG solution:

$$x_{\mathrm{RG},1}(t) = R_{\mathrm{eff}}\exp\!\left(\frac{1}{4}\epsilon t^p\right)\cos\!\left(t - \frac{1}{2}\epsilon\frac{t^{p+1}}{p+1} + \theta_{\mathrm{eff}}\right), \tag{17}$$

which automatically discovers the phase-slowing scale $t_{\mathrm{deph}} = \epsilon^{-\frac{1}{p+1}}$ and the amplitude-growth scale $t_{\mathrm{age}} = \epsilon^{-1/p}$ (generalizing CGO 1996 Sec. II.C's $p = 1$ scales $\epsilon^{-1/2}$ and $\epsilon^{-1}$).

---

### 1.3 Anatomy of the Initial Regime $t \to 0^+$ ($0 < p < 1$, $p = 1$, $p > 1$) & the Exact $SU(1,1)$ Initial-Layer Anomaly

For $0 < p < 1$, the stiffness derivative

$$k'(t) = -\epsilon p t^{p-1} e^{-\epsilon t^p} \sim -\epsilon p t^{p-1} \longrightarrow -\infty \qquad (t \to 0^+) \tag{18}$$

diverges at $t = 0^+$, and the second derivative $k''(t) \sim -\epsilon p(p-1) t^{p-2}$ is non-integrable at $t = 0^+$. Does this weak derivative singularity create a true boundary layer in the solution $x(t)$, or an anomalous shift relative to WKB?

**Answer (Sharp Dichotomy Between ODE Regularity and WKB Breakdown):**
1. **Regularity of the true solution:** Because $k(t) = 1 - \epsilon t^p + O(\epsilon^2 t^{2p})$ is continuous and bounded ($|k(t) - 1| = O(\epsilon)$ uniformly on $t \in [0, O(1)]$), the ODE solution $x(t)$ has **no singular boundary layer** of $O(1)$ amplitude change near $t = 0^+$. Rather, $x(t) \in C^2([0, \infty))$ with a weak Hölder regularity $x''(t) = -x(0) + \epsilon x(0) t^p + \cdots$ at $t = 0^+$, and $x(t) = x_0(t) + O(\epsilon)$ throughout $t = O(1)$.
2. **Breakdown of WKB near $t = 0^+$ ($0 < p < 1$):** By contrast, the adiabatic/WKB expansion treats $\omega(t)$ as smooth on the $O(1)$ oscillation scale. For $0 < p < 1$, its dimensionless parameters diverge as $t \to 0^+$:

   $$\eta_1(t) \equiv \left|\frac{\omega'(t)}{\omega(t)^2}\right| \sim \frac{1}{2}\epsilon p t^{p-1} = O(1) \quad \text{at} \quad t_{\mathrm{WKB},1} = \left(\frac{1}{2}\epsilon p\right)^{\frac{1}{1-p}} \ll 1, \tag{19}$$

   $$|Q(t)| \sim \frac{1}{4}\epsilon p(1-p) t^{p-2} = O(1) \quad \text{at} \quad t_{\mathrm{WKB},2} = \left(\frac{1}{4}\epsilon p(1-p)\right)^{\frac{1}{2-p}} \ll 1, \tag{20}$$

   with $0 < t_{\mathrm{WKB},1} \ll t_{\mathrm{WKB},2} \ll 1$. Crucially, however, even in the intermediate zone $t_{\mathrm{WKB},2} \ll t \ll 1$ where $|Q(t)| \ll 1$, the ratio of successive WKB orders in Eq. (10) is $\left|\frac{(p-n) t^{p-n-1}}{2 t^{p-n}}\right| \sim \frac{|p-n|}{2t} \gg 1$! Thus the WKB derivative expansion becomes **asymptotically ordered only for $t \gg 1$**. The true inner/initial layer where WKB fails and non-adiabatic scattering occurs therefore has width

   $$t_{\mathrm{init}} = O(1) \qquad (\text{one oscillation period}), \tag{21}$$

   not $t_{\mathrm{WKB},1}$ or $t_{\mathrm{WKB},2}$ (which are artifacts of differentiating $t^p$ inside the $O(1)$ period).
3. **Exact $SU(1,1)$ Bogoliubov Initial-Layer Scattering Matrix (All $p > 0$):**
   Matching the exact inner solution (Eq. (10)) to the outer WKB wave basis

   $$x_{\mathrm{outer}}(t) = \omega(t)^{-1/2}\bigl(1 + Q(t)\bigr)^{-1/4}\Bigl[C_+ e^{i(\Phi(t) + \Phi_2^{\mathrm{ren}}(t))} + C_- e^{-i(\Phi(t) + \Phi_2^{\mathrm{ren}}(t))}\Bigr] \qquad (C_- = \overline{C_+}) \tag{22}$$

   in the overlap domain $1 \ll t \ll t_{\mathrm{age}} = \epsilon^{-1/p}$ maps the initial wave amplitudes $(c_+, c_-)$ at $t = 0$ to the outer WKB amplitudes $(C_+, C_-)$ via a linear Bogoliubov transformation:

   $$\begin{pmatrix} C_+ \\ C_- \end{pmatrix} = \begin{pmatrix} u_p(\epsilon) & \overline{v_p(\epsilon)} \\ v_p(\epsilon) & \overline{u_p(\epsilon)} \end{pmatrix}\begin{pmatrix} c_+ \\ c_- \end{pmatrix}, \qquad |u_p(\epsilon)|^2 - |v_p(\epsilon)|^2 = 1 \quad \bigl(S \in SU(1,1)\bigr), \tag{23}$$

   where Wronskian conservation enforces $|u_p|^2 - |v_p|^2 = 1$ identically, and Eq. (10) determines $u_p, v_p$ explicitly for **all** $p > 0$:

   $$u_p(\epsilon) = 1 + O(\epsilon^2 \text{ or } \epsilon^2\ln\epsilon), \qquad v_p(\epsilon) = -\epsilon\,\kappa_p e^{i\frac{\pi}{2} p} + O(\epsilon^2), \qquad \kappa_p = \frac{\Gamma(p+1)}{2^{p+2}}. \tag{24}$$

   Substituting $c_\pm = \frac{1}{2} R_0 e^{\pm i\theta_0}$ into Eq. (23) gives $C_+ = \frac{1}{2} R_0 e^{i\theta_0}\bigl[1 - \epsilon\kappa_p e^{-i(2\theta_0 + \frac{\pi p}{2})} + O(\epsilon^2)\bigr] \equiv \frac{1}{2} R_{\mathrm{eff}} e^{i\theta_{\mathrm{eff}}}$, yielding the **universal initial-layer matching formulas for arbitrary initial data**:

   $$\boxed{\begin{aligned}
   R_{\mathrm{eff}} &= R_0\!\left[1 - \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\cos\!\left(2\theta_0 + \frac{\pi p}{2}\right) + O(\epsilon^2)\right], \\
   \theta_{\mathrm{eff}} &= \theta_0 + \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\sin\!\left(2\theta_0 + \frac{\pi p}{2}\right) + O(\epsilon^2), \\
   I_{\mathrm{plateau}} &\equiv \frac{1}{2} R_{\mathrm{eff}}^2 = I(0)\!\left[1 - \epsilon\,\frac{\Gamma(p+1)}{2^{p+1}}\cos\!\left(2\theta_0 + \frac{\pi p}{2}\right) + O(\epsilon^2)\right].
   \end{aligned}} \tag{25}$$

   For the canonical basis solutions $x_c$ ($\theta_0 = 0$) and $x_s$ ($\theta_0 = -\pi/2$), using $|u_p| = \sqrt{1 + |v_p|^2} = 1 + \frac{1}{2}\epsilon^2\kappa_p^2 + O(\epsilon^4)$ even predicts the **$O(\epsilon^2)$ $SU(1,1)$ unitarity amplitude shift** (whenever $\mathrm{Re}\,v_{p,2} = 0$, e.g. at $p = 1/2$):

   $$\begin{aligned}
   A_c &= 1 - \epsilon\alpha_p + \epsilon^2\!\left(\tfrac{1}{2}\alpha_p^2 + \beta_p^2\right) + \cdots, & \delta\phi_c &= +\epsilon\beta_p + O(\epsilon^2), \\
   A_s &= 1 + \epsilon\alpha_p + \epsilon^2\!\left(\tfrac{1}{2}\alpha_p^2 + \beta_p^2\right) + \cdots, & \delta\phi_s &= -\epsilon\beta_p + O(\epsilon^2),
   \end{aligned} \tag{26}$$

   where $\alpha_p = \frac{\Gamma(p+1)}{2^{p+2}}\cos(\frac{\pi p}{2})$ and $\beta_p = \frac{\Gamma(p+1)}{2^{p+2}}\sin(\frac{\pi p}{2})$. At $p = 1/2$, $\alpha_{1/2} = \beta_{1/2} = \frac{\sqrt{\pi}}{16} \approx 0.110778$, and $\frac{1}{2}\alpha_{1/2}^2 + \beta_{1/2}^2 = \frac{3\pi}{512} \approx 0.018408$, matching `DOP853` to 5 digits (Test 6A)!

4. **Comparison of the Three Regimes $0 < p < 1$, $p = 1$, and $p > 1$ (Hierarchy in $\mu = \epsilon^{1/p}$):**
   Since the outer slow-time WKB small parameter is $\mu \equiv \epsilon^{1/p}$ (Section 2), the initial-layer anomaly scales as

   $$\epsilon = \mu^p. \tag{27}$$

   This creates three sharply distinct asymptotic hierarchies:
   - **$0 < p < 1$ (Anomalous Fractional-Power Dominance):** $\mu = \epsilon^{1/p} \ll \epsilon = \mu^p \ll 1$. The initial-layer amplitude and phase shifts are a **fractional power of the WKB parameter $\mu$ strictly larger than the entire $O(\mu)$ outer second-order WKB phase correction**! Moreover, since $\cos(\frac{\pi p}{2}) > 0$ on $(0, 1)$, over $t = O(1)$ the adiabatic invariant $I_c(t)$ drops from $\frac{1}{2}$ to $\frac{1}{2} - \epsilon\alpha_p$ while $I_s(t)$ rises from $\frac{1}{2}$ to $\frac{1}{2} + \epsilon\alpha_p$, remaining flat at those shifted plateaus across the entire giant oscillatory span $1 \ll t \ll t^*$.
   - **$p = 1$ (Classic Aging Spring — Degenerate Resonance $\epsilon = \mu$):** Here $\alpha_1 = 0$, $\beta_1 = \frac{1}{8}$. There is **no** $O(\epsilon)$ shift in the adiabatic invariant of $x_c$ or $x_s$ ($A_c = A_s = 1 + O(\epsilon^2)$), while the $O(\epsilon)$ phase shift $\pm\frac{\epsilon}{8}$ combines with the constant $t^{p-1}|_{p=1} = 1$ term $+\frac{\epsilon}{8}$ in $\Phi_2^{\mathrm{ren}}(t)$ to give total $O(\epsilon)$ constant phase shift $+\frac{\epsilon}{4}$ for $x_c$ and $0$ for $x_s$ — matching the exact Hankel expansions of $J_0, Y_0, J_1, Y_1$ identically!
   - **$p > 1$ (Subleading Boundary Scattering $\epsilon = \mu^p \ll \mu$):** Here the outer NLO WKB phase $O(\mu)$ dominates the $O(\epsilon)$ initial-layer shift. However, for $1 < p < 2$, $\mu^2 \ll \epsilon \ll \mu$, so the $O(\epsilon)$ initial-layer amplitude shift $\mp\epsilon\alpha_p$ (now with $\alpha_p < 0$, reversing the sign of $\Delta I_{c,s}$!) still exceeds the $O(\mu^2)$ NLO WKB amplitude correction $-\frac{1}{4}Q(t)$; at $p = 2$, $\epsilon = \mu^2$ sits at the exact same order as $-\frac{1}{4}Q(0) = -\frac{\epsilon}{8}$ (yielding $A_c = 1 + \frac{\epsilon}{8}, A_s = 1 - \frac{\epsilon}{8}$); and for $p > 2$, $k(t)$ is $C^{\lfloor p \rfloor}$ at $t = 0^+$ (with non-zero $p$-th derivative for integer $p$), producing an $O(\mu^p)$ reflection shift subleading to lower-order WKB terms $O(\mu^n)$ ($n < p$), analogous to Kulsrud's finite-smoothness adiabatic invariant theorem.

5. **Direct Imprint on Late-Time Observables (Wronskian Reciprocity):**
   For the bounded solution $x_{\mathrm{bdd}}(t)$ (normalized by $x_{\mathrm{bdd}}(\infty) = 1$, which fixes its outer oscillatory plateau amplitude $R_{\mathrm{eff}}^{\mathrm{bdd}}$ purely by the late-time Bessel transition layer), running Eq. (25) backward across $t = O(1)$ relates the late-time drift norm $\nu_{\mathrm{norm}} \equiv \sqrt{\nu_c^2 + \nu_s^2} = \sqrt{x_{\mathrm{bdd}}(0)^2 + x_{\mathrm{bdd}}'(0)^2} = R_0^{\mathrm{bdd}}$ and bounded initial angle $\theta_{\mathrm{bdd}} = -\theta_0^{\mathrm{bdd}}$ to their outer-plateau values:

   $$\nu_{\mathrm{norm}} = R_{\mathrm{eff}}^{\mathrm{bdd}}\!\left[1 + \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\cos\!\left(-2\theta_{\mathrm{bdd}} + \frac{\pi p}{2}\right) + O(\epsilon^2)\right], \tag{28a}$$

   $$\theta_{\mathrm{bdd}} = \theta_{\mathrm{bdd}}^{\mathrm{outer}} + \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\sin\!\left(-2\theta_{\mathrm{bdd}}^{\mathrm{outer}} + \frac{\pi p}{2}\right) + O(\epsilon^2). \tag{28b}$$

   *Exact $p = 1$ check:* With $\kappa_1 = \frac{1}{8}$ and $\theta_{\mathrm{bdd}}^{\mathrm{outer}} = \frac{2}{\epsilon} - \frac{\pi}{4} + \frac{\epsilon}{16}$, Eqs. (28a–b) give $\nu_{\mathrm{norm}} = \sqrt{\frac{\epsilon}{\pi}}\bigl[1 - \frac{\epsilon}{8}\cos(\frac{4}{\epsilon}) + O(\epsilon^2)\bigr]$ and $\theta_{\mathrm{bdd}} = \frac{2}{\epsilon} - \frac{\pi}{4} + \frac{\epsilon}{16} + \frac{\epsilon}{8}\sin(\frac{4}{\epsilon}) + O(\epsilon^2)$, reproducing exact Bessel asymptotics ([literature.md](../docs/literature.md) Eqs. (35)–(36)) to every sign and factor, and explaining the exact $O(\epsilon)\cos(2\theta_{\mathrm{bdd}})$ modulation observed numerically at $p = 0.25$!

---

### 1.4 Exact Domain of Validity of Early-Time Naive RG vs. Full Aging-Scale Resummation

Comparing the sizes of the neglected terms in naive perturbation, $O(\epsilon)$ early-time CGO RG, and $N$-th order early-time CGO RG gives a strict, non-overlapping scale hierarchy:

| Approximation | First Neglected Phase / Amplitude Term | Breakdown Condition | Breakdown Time Scale |
| :--- | :--- | :--- | :--- |
| **Naive $O(\epsilon)$ perturbation** | Phase secularity $\frac{\epsilon t^{p+1}}{2(p+1)}$ | $\epsilon t^{p+1} \sim 1$ | $t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}}$ |
| **$O(\epsilon)$ early-time CGO RG** | $O(\epsilon^2)$ RG phase $\frac{\epsilon^2 t^{2p+1}}{8(2p+1)}$ | $\epsilon^2 t^{2p+1} \sim 1$ | $t_{\mathrm{RG},1} \sim \epsilon^{-\frac{2}{2p+1}}$ |
| **$O(\epsilon^N)$ early-time CGO RG** | $O(\epsilon^{N+1})$ RG phase $\sim \epsilon^{N+1} t^{(N+1)p + 1}$ | $\epsilon^{N+1} t^{(N+1)p + 1} \sim 1$ | $t_{\mathrm{RG},N} \sim \epsilon^{-\frac{N+1}{(N+1)p+1}}$ |
| **Limit $N \to \infty$ (aging scale)** | All $(\epsilon t^p)^n = O(1)$ simultaneously | $\epsilon t^p \sim 1$ | $t_{\mathrm{age}} \equiv \epsilon^{-\frac{1}{p}}$ |

Since $\frac{1}{p+1} < \frac{2}{2p+1} < \cdots < \frac{N+1}{(N+1)p+1} \uparrow \frac{1}{p}$ strictly for every $p > 0$, **no finite-order early-time perturbation around $k = 1$ can reach $t_{\mathrm{age}} = \epsilon^{-1/p}$**: at $t \sim t_{\mathrm{age}}$, the stiffness $e^{-\epsilon t^p}$ drops by an $O(1)$ factor and must be resummed non-perturbatively via slow-time WKB CGO RG. Test 3 of [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py) confirms this hierarchy quantitatively across $p = 0.5, 1.0, 2.0$ (e.g., at $p = 0.5, \epsilon = 5\times 10^{-3}$, naive perturbation fails at $2 t_{\mathrm{deph}} = 68.4$ with error $2.2\times 10^{-1}$ while early-RG1 holds at $7.3\times 10^{-3}$; early-RG1 then fails by $1.5 t_{\mathrm{RG},1} = 300$ with error $9.5\times 10^{-2}$, whereas slow-time NLO WKB RG stays at $5.4\times 10^{-7}$ all the way to $0.8 t_{\mathrm{age}} = 32{,}000$).

---

## 2. Slow-Time / WKB CGO Renormalization Group ($0 \le t \ll t^*$)

### 2.1 Rescaling to the Aging Time

Introduce the slow **aging time** $T$ and WKB small parameter $\mu$:

$$T \equiv \epsilon^{1/p} t = \mu t, \qquad \mu \equiv \epsilon^{1/p} \ll 1. \tag{29}$$

Equation (1) becomes the canonical WKB singular-perturbation problem

$$\mu^2 \frac{d^2 x}{dT^2} + \Omega(T)^2 x = 0, \qquad \Omega(T) \equiv e^{-\frac{1}{2} T^p} = \omega(t). \tag{30}$$

We now derive the complete leading-order (LO) and next-to-leading-order (NLO) oscillatory asymptotics to $O(\mu^3)$ via **two complementary RG formulations** and establish their exact equivalence.

---

### 2.2 Method B1: Direct CGO (1996, Sec. III.F) Phase-Coordinate RG to $O(\mu^3)$

Following Chen, Goldenfeld & Oono (1996, Sec. III.F; [literature.md](../docs/literature.md) Sec. 4.2), transform **only the independent variable** to the fast cumulative phase (leaving $x$ untouched — no *a priori* Liouville amplitude scaling!):

$$\Phi(t) \equiv \frac{1}{\mu}\int_0^T \Omega(S)\, dS = \int_0^t \omega(s)\, ds = \int_0^t e^{-\frac{1}{2}\epsilon s^p}\, ds. \tag{31}$$

Since $\frac{d}{dt} = \omega\frac{d}{d\Phi}$ and $\frac{d^2}{dt^2} = \omega^2\frac{d^2}{d\Phi^2} + \omega'\frac{d}{d\Phi}$, Eq. (1) transforms **exactly** into

$$\frac{d^2 x}{d\Phi^2} + x = \eta_1(\Phi)\,\frac{dx}{d\Phi}, \qquad \eta_1(\Phi) \equiv -\frac{\omega'(t)}{\omega(t)^2} = -\frac{\mu\Omega'(T)}{\Omega(T)^2} = \frac{1}{2}\epsilon p\, t^{p-1} e^{+\frac{1}{2}\epsilon t^p}. \tag{32}$$

For $T = O(1)$ (away from $T = 0^+$ when $0 < p < 1$, and away from $t^*$), $\eta_1 = O(\mu)$ is small and varies slowly on the slow phase scale $T_\Phi \equiv \mu\Phi$:

$$\eta_1(\Phi) = \mu\,\tilde\eta(T_\Phi) = \mu\tilde\eta_0 + \mu^2\tilde\eta_1 \sigma + \frac{1}{2}\mu^3\tilde\eta_2 \sigma^2 + O(\mu^4), \qquad \sigma \equiv \Phi - \Phi_0, \tag{33}$$

where $\tilde\eta_k \equiv \frac{d^k\tilde\eta}{dT_\Phi^k}\big|_{\Phi_0}$. Expand the forward mode locally around an arbitrary phase $\Phi_0$ as

$$x_+(\Phi; \Phi_0) = A(\Phi_0)\, e^{i\Phi}\Bigl[1 + \mu f_1(\sigma) + \mu^2 f_2(\sigma) + \mu^3 f_3(\sigma) + O(\mu^4)\Bigr], \qquad f_k(0) = 0. \tag{34}$$

Substituting into Eq. (32) produces a polynomial ODE hierarchy $f_k''(\sigma) + 2i f_k'(\sigma) = \mathrm{RHS}_k(\sigma)$:
- **Order $\mu^1$:** $f_1'' + 2i f_1' = i\tilde\eta_0 \implies f_1(\sigma) = \frac{1}{2}\tilde\eta_0\,\sigma$.
- **Order $\mu^2$:** $f_2'' + 2i f_2' = \tilde\eta_0(i f_1 + f_1') + i\tilde\eta_1\sigma = \frac{1}{2}\tilde\eta_0^2 + i\bigl(\frac{1}{2}\tilde\eta_0^2 + \tilde\eta_1\bigr)\sigma$:

  $$f_2(\sigma) = \left(\frac{1}{8}\tilde\eta_0^2 + \frac{1}{4}\tilde\eta_1\right)\sigma^2 + i\left(\frac{1}{4}\tilde\eta_1 - \frac{1}{8}\tilde\eta_0^2\right)\sigma. \tag{35}$$

- **Order $\mu^3$:** $f_3'' + 2i f_3' = \tilde\eta_0(i f_2 + f_2') + \tilde\eta_1\sigma(i f_1 + f_1') + \frac{1}{2}i\tilde\eta_2\sigma^2$. Solving explicitly (verified symbolically in Test 1C of [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py)) gives the linear-in-$\sigma$ secular coefficient:

  $$c_{3,1} = -\frac{1}{8}\tilde\eta_2 + \frac{1}{8}\tilde\eta_0\tilde\eta_1. \tag{36}$$

Applying the CGO RG invariance condition $\left.\frac{\partial x_+}{\partial \Phi_0}\right|_{\Phi_0 = \Phi} = 0$ (using $\partial\sigma/\partial\Phi_0 = -1$ so only the linear coefficients $c_{k,1}$ survive at $\sigma = 0$) yields the **$O(\mu^3)$ phase-coordinate RG beta-function**:

$$\frac{1}{A}\frac{dA}{d\Phi} = \underbrace{\frac{1}{2}\eta_1}_{\text{LO amp } O(\mu)} + \underbrace{i\!\left(\frac{1}{4}\frac{d\eta_1}{d\Phi} - \frac{1}{8}\eta_1^2\right)}_{\text{NLO phase } O(\mu^2)} + \underbrace{\left(-\frac{1}{8}\frac{d^2\eta_1}{d\Phi^2} + \frac{1}{8}\eta_1\frac{d\eta_1}{d\Phi}\right)}_{\text{NLO amp } O(\mu^3)} + O(\mu^4). \tag{37}$$

Now introduce the exact **Liouville–Green NLO potential**:

$$Q(t) \equiv \frac{1}{2}\frac{d\eta_1}{d\Phi} - \frac{1}{4}\eta_1^2 = \frac{3(\omega')^2}{4\omega^4} - \frac{\omega''}{2\omega^3} = e^{\epsilon t^p}\!\left[\frac{1}{4}\epsilon p(p-1)\, t^{p-2} + \frac{1}{16}\epsilon^2 p^2\, t^{2p-2}\right]. \tag{38}$$

Observe that every term of Eq. (37) is an exact derivative or closed integral in terms of $\omega$ and $Q$:
- $\frac{1}{2}\eta_1\,d\Phi = -\frac{1}{2}\frac{d\omega}{\omega} = d\ln(\omega^{-1/2})$;
- $i(\frac{1}{4}\eta_{1,\Phi} - \frac{1}{8}\eta_1^2)\,d\Phi = +\frac{i}{2} Q(t)\omega(t)\,dt$;
- $(-\frac{1}{8}\eta_{1,\Phi\Phi} + \frac{1}{8}\eta_1\eta_{1,\Phi})\,d\Phi = -\frac{1}{4} Q_\Phi\,d\Phi = d\ln\bigl((1 + Q)^{-1/4}\bigr) + O(Q^2)$!

Integrating Eq. (37) therefore recovers **both** leading-order and next-to-leading-order WKB amplitude and phase purely from CGO RG without ever transforming the dependent variable $x$:

$$A(\Phi) = A_*\, \omega(t)^{-1/2}\bigl(1 + Q(t)\bigr)^{-1/4}\exp\!\left(+\frac{i}{2}\int^t Q(s)\omega(s)\,ds\right)\bigl(1 + O(\mu^3)\bigr). \tag{39}$$

---

### 2.3 Method B2: Slow-Time Local Expansion & Comparison with Kunihiro's Envelope RG

Working directly on Eq. (30) ($\mu^2 x_{TT} + \Omega(T)^2 x = 0$) without even introducing $\Phi$ *a priori* provides a direct test of **Kunihiro's (1995) geometrical envelope RG**. Around an arbitrary slow time $T_0 > 0$, define the fast stretched coordinate $\sigma = (T - T_0)/\mu = t - t_0$ and expand $K(T_0 + \mu\sigma) \equiv \Omega(T_0 + \mu\sigma)^2 = K_0 + \mu K_0' \sigma + \frac{1}{2}\mu^2 K_0''\sigma^2 + \frac{1}{6}\mu^3 K_0'''\sigma^3 + \cdots$. Setting

$$x_+(T; T_0) = \mathcal{A}(T_0)\, e^{i\Omega(T_0)\frac{T - T_0}{\mu}}\Bigl[1 + \mu g_1(\sigma) + \mu^2 g_2(\sigma) + \mu^3 g_3(\sigma) + O(\mu^4)\Bigr], \qquad g_k(0) = 0, \tag{40}$$

gives the polynomial hierarchy $g_k'' + 2i\Omega_0 g_k' = \mathrm{RHS}_k(\sigma)$:
- **Order $\mu^1$:** $g_1'' + 2i\Omega_0 g_1' = -2\Omega_0\Omega_0'\sigma \implies g_1(\sigma) = \frac{i}{2}\Omega_0'\sigma^2 - \frac{\Omega_0'}{2\Omega_0}\sigma$.
- **Order $\mu^2$:** $g_2'' + 2i\Omega_0 g_2' = -i\Omega_0(\Omega_0')^2\sigma^3 - \Omega_0\Omega_0''\sigma^2$ (the $(\Omega_0')^2\sigma^2$ terms cancel identically!), yielding

  $$c_{2,1} = i\left(\frac{3(\Omega_0')^2}{8\Omega_0^3} - \frac{\Omega_0''}{4\Omega_0^2}\right) = +\frac{i}{2} Q_T(T_0)\,\Omega(T_0), \qquad Q_T(T) \equiv \frac{3(\Omega')^2}{4\Omega^4} - \frac{\Omega''}{2\Omega^3} = \mu^{-2} Q(t). \tag{41}$$

- **Order $\mu^3$:** Symbolic solution (Test 1D of [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py)) gives exact identity

  $$c_{3,1} = -\frac{-\Omega_0^2\Omega_0''' + 6\Omega_0\Omega_0'\Omega_0'' - 6(\Omega_0')^3}{8\Omega_0^5} \equiv \frac{d}{dT_0}\!\left(-\frac{1}{4} Q_T(T_0)\right). \tag{42}$$

Imposing **Kunihiro's envelope tangency condition** $\left.\frac{\partial x_+(T; T_0)}{\partial T_0}\right|_{T_0 = T} = 0$ (treating $\{x_+(T; T_0)\}_{T_0 > 0}$ as a one-parameter family of local solutions tangent to the global envelope at $T_0 = T$) yields

$$\frac{1}{\mathcal{A}}\frac{d\mathcal{A}}{dT} = \frac{i}{\mu}\Omega(T) - \frac{\Omega'(T)}{2\Omega(T)} + \frac{i}{2}\mu\, Q_T(T)\Omega(T) - \frac{1}{4}\mu^2 Q_T'(T) + O(\mu^3), \tag{43}$$

which is **term-by-term identical** to Eq. (37) upon multiplying by $dT/dt = \mu$!

**Methodological Comparison (CGO vs. Kunihiro) & Role of Particular Solutions:**
- Both protocols produce identical RG beta functions at every order $\mu^0, \mu^1, \mu^2$, and Kunihiro's envelope perspective avoids explicit multiplicative $Z$-factor bookkeeping.
- *Crucial subtlety:* If one solves the local perturbative ODE with zero initial velocity $g_k(0) = g_k'(0) = 0$ (adding a counter-propagating homogeneous wave $e^{-i\Omega_0\sigma}$), then $g_k = O(\sigma^2)$ and $\partial_{T_0} x|_{T_0=T} = 0$ becomes trivial unless one imposes second-order envelope contact ($\partial_{T_0} x = \partial_{T_0} x' = 0$) or projects onto the forward-wave secular polynomials $g_k(\sigma)$ with $g_k(0) = 0$, $g_k'(0) = c_{k,1} \neq 0$. Physically, choosing the secular polynomial $g_k(\sigma)$ projects onto the adiabatic positive-frequency mode and suppresses the reflected wave $e^{-i\Omega_0\sigma}$ — which is exponentially small ($O(e^{-c/\mu})$ Stokes phenomenon) in the smooth interior $T > 0$, **except** at $T_0 \to 0^+$ where the Taylor expansion of $K(T_0 + \mu\sigma)$ fails for $0 < p < 1$ and the initial-data boundary injects the exact $O(\epsilon)$ reflected wave (Section 1.3)!

---

### 2.4 Exact Gamma-Function Representations of $\Phi(t)$, $\Phi_\infty$, and Transition-Approach Asymptotics

Substituting $u \equiv \frac{1}{2}\epsilon s^p$ ($ds = \frac{1}{p}(2/\epsilon)^{1/p} u^{\frac{1}{p}-1} du$) evaluates the leading oscillatory phase $\Phi(t)$ in exact closed form for all $t \ge 0$ and $p > 0$:

$$\Phi(t) = \int_0^t e^{-\frac{1}{2}\epsilon s^p}\, ds = \frac{1}{p}\left(\frac{2}{\epsilon}\right)^{1/p} \gamma\!\left(\frac{1}{p},\, \frac{1}{2}\epsilon t^p\right) = \Phi_\infty\, P\!\left(\frac{1}{p},\, \frac{1}{2}\epsilon t^p\right) = \Phi_\infty - \frac{1}{p}\left(\frac{2}{\epsilon}\right)^{1/p}\Gamma\!\left(\frac{1}{p},\, \frac{1}{2}\epsilon t^p\right), \tag{44}$$

where $\gamma(a, z) = \int_0^z v^{a-1} e^{-v}\,dv$, $\Gamma(a, z) = \int_z^\infty v^{a-1} e^{-v}\,dv$, $P(a, z) = \gamma(a, z)/\Gamma(a)$, and the **total accumulated oscillatory phase** is

$$\boxed{\Phi_\infty = \int_0^\infty e^{-\frac{1}{2}\epsilon s^p}\, ds = \frac{1}{p}\Gamma\!\left(\frac{1}{p}\right)\left(\frac{2}{\epsilon}\right)^{1/p} = \Gamma\!\left(1 + \frac{1}{p}\right)\left(\frac{2}{\epsilon}\right)^{1/p}.} \tag{45}$$

**Closed-form specializations & extreme-$p$ limits:**
- **$p = 1$:** $\Phi_\infty = \frac{2}{\epsilon} = s_0$, $\Phi(t) = \frac{2}{\epsilon}(1 - e^{-\frac{1}{2}\epsilon t}) = s_0 - s(t)$.
- **$p = 2$:** $\Phi_\infty = \sqrt{\frac{\pi}{2\epsilon}}$, $\Phi(t) = \sqrt{\frac{\pi}{2\epsilon}}\,\mathrm{erf}\!\left(\sqrt{\frac{\epsilon}{2}}\,t\right)$.
- **$p = \frac{1}{2}$:** $\Phi_\infty = \frac{8}{\epsilon^2}$, $\Phi(t) = \frac{8}{\epsilon^2}\!\left[1 - \bigl(1 + \frac{1}{2}\epsilon\sqrt{t}\bigr) e^{-\frac{1}{2}\epsilon\sqrt{t}}\right]$.
- **$p = \frac{1}{4}$:** $\Phi_\infty = \frac{384}{\epsilon^4}$.
- **Ultra-slow stretched exponential ($p \to 0^+$):** By Stirling's formula, $\Phi_\infty \sim \sqrt{\frac{2\pi}{p}}\left(\frac{2}{e p \epsilon}\right)^{1/p}$, growing super-exponentially in $1/p$ (explaining Krisner & Troy's open question on why $0 < p < 1$ sustains vastly more oscillations than $p > 1$).
- **Sharp-quench cliff ($p \to \infty$):** Using $\Gamma(1 + 1/p) = 1 - \frac{\gamma_E}{p} + O(p^{-2})$ and $2^{1/p} = 1 + \frac{\ln 2}{p} + O(p^{-2})$, $\Phi_\infty = \epsilon^{-1/p}\bigl[1 + \frac{\ln 2 - \gamma_E}{p} + O(p^{-2})\bigr] \to t_c \equiv \epsilon^{-1/p}$ (a constant-frequency oscillator $\omega = 1$ shut off instantaneously at $t_c$).

**Large-$u$ Transition-Approach Asymptotics (Matching to the Freeze-Out Layer):**
Define the local exponential decay rate of stiffness $\alpha(t) \equiv \epsilon p t^{p-1} = \frac{2 p u}{t}$ (where $u \equiv \frac{1}{2}\epsilon t^p$) and effective Bessel variable $s_{\mathrm{eff}}(t) \equiv \frac{2\omega(t)}{\alpha(t)} = \frac{1}{\eta_1(t)}$. For $1 \ll u \ll \ln(1/\epsilon)$ (approaching the transition layer $t \to t^*$ from the oscillatory side), applying $\Gamma(a, u) \sim u^{a-1} e^{-u}\bigl[1 + \frac{a-1}{u} + O(u^{-2})\bigr]$ with $a = \frac{1}{p}$ and $\frac{a-1}{u} = -\frac{2(p-1)}{\alpha t}$ gives:

$$\Phi_\infty - \Phi(t) = \frac{1}{\eta_1(t)}\!\left[1 - \frac{2(p-1)}{\alpha(t)\, t} + O\!\left((\alpha t)^{-2}\right)\right] = s_{\mathrm{eff}}(t)\!\left[1 - \frac{2(p-1)}{\alpha(t)\, t} + O\!\left((\alpha t)^{-2}\right)\right], \tag{46}$$

$$Q(t) = \frac{1}{4}\eta_1(t)^2\!\left[1 + \frac{4(p-1)}{\alpha(t)\, t}\right] = \frac{1}{4 s_{\mathrm{eff}}(t)^2}\!\left[1 + \frac{4(p-1)}{\alpha(t)\, t}\right], \tag{47}$$

and (using Section 2.5 below, integrating by parts at large $u$)

$$\Phi_2^{\mathrm{ren}}(t) = +\frac{1}{8}\eta_1(t)\!\left[1 + \frac{2(p-1)}{\alpha(t)\, t} + O\!\left((\alpha t)^{-2}\right)\right] = +\frac{1}{8 s_{\mathrm{eff}}(t)}\!\left[1 + \frac{2(p-1)}{\alpha(t)\, t} + O\!\left((\alpha t)^{-2}\right)\right]. \tag{48}$$

Thus as $t \to t^*$ from below, the oscillatory phase universally approaches

$$\Phi(t) + \Phi_2^{\mathrm{ren}}(t) \sim \Phi_\infty - \left(s_{\mathrm{eff}}(t) - \frac{1}{8 s_{\mathrm{eff}}(t)}\right) + O\!\left(\frac{p-1}{\alpha t}\right), \tag{49}$$

reproducing the **exact universal Hankel asymptotic phase** $s - \frac{1}{8s}$ of $J_0(s)$ and $Y_0(s)$ for **every** $p > 0$, together with its exact $O\!\left(\frac{p-1}{\alpha t}\right) = O\!\left(\frac{p-1}{\ln(1/\epsilon)}\right)$ non-universal correction!

---

### 2.5 Resolution of the $t \to 0^+$ Divergence of $\Phi_2(t)$ for $0 < p < 1$ and Exact Logarithmic Resonances at $p = 1/n$

Inspecting the NLO WKB/RG phase integrand

$$\Phi_2'(t) = \frac{1}{2} Q(t)\omega(t) = \frac{3(\omega')^2}{8\omega^3} - \frac{\omega''}{4\omega^2} = e^{\frac{1}{2}\epsilon t^p}\!\left[\frac{1}{8}\epsilon p(p-1)\, t^{p-2} + \frac{1}{32}\epsilon^2 p^2\, t^{2p-2}\right] \tag{50}$$

immediately reveals a severe divergence at $t = 0^+$ whenever $0 < p < 1$: the first term $\propto t^{p-2}$ is non-integrable at $0^+$ for **all** $0 < p < 1$, and the second term $\propto t^{2p-2}$ is also non-integrable for **$0 < p \le \frac{1}{2}$**!

**Exact Integration-by-Parts Identity:** For *any* smooth $\omega(t)$ on $(0, \infty)$,

$$\frac{1}{2} Q(t)\omega(t) = \frac{d}{dt}\!\left(-\frac{\omega'(t)}{4\omega(t)^2}\right) - \frac{(\omega'(t))^2}{8\omega(t)^3} = \frac{d}{dt}\!\left(\frac{1}{8}\epsilon p\, t^{p-1} e^{\frac{1}{2}\epsilon t^p}\right) - \frac{1}{32}\epsilon^2 p^2\, t^{2p-2} e^{\frac{1}{2}\epsilon t^p}. \tag{51}$$

(Verified with zero symbolic residual in Test 1A of [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py).) Changing variable to $v = \frac{1}{2}\epsilon s^p$ in the second term gives

$$-\frac{1}{32}\epsilon^2 p^2\, s^{2p-2} e^{\frac{1}{2}\epsilon s^p}\, ds = -p\, 2^{-3 - \frac{1}{p}} \epsilon^{\frac{1}{p}}\, v^{1 - \frac{1}{p}} e^v\, dv. \tag{52}$$

Notice the exponent $1 - \frac{1}{p}$ is $> -1$ iff $p > \frac{1}{2}$! Integrating Eq. (51) and matching the outer antiderivative to the $t = O(1)$ inner perturbation series (Eq. (10)) across $1 \ll t \ll \epsilon^{-1/p}$ resolves **every** regime of $p > 0$:

#### Case A: $p > 1$ (Fully Convergent at $0^+$)
Both terms of Eq. (51) vanish/converge at $t = 0^+$, so $\Phi_2(t) = \frac{1}{2}\int_0^t Q(s)\omega(s)\,ds$ exists directly:

$$\Phi_2^{\mathrm{ren}}(t) = \Phi_2(t) = \frac{1}{8}\epsilon p\, t^{p-1} e^{\frac{1}{2}\epsilon t^p} - \frac{1}{32}\epsilon^2 p^2\int_0^t s^{2p-2} e^{\frac{1}{2}\epsilon s^p}\, ds = \frac{1}{8}\epsilon p\, t^{p-1} e^{u} - p\,2^{-3-\frac{1}{p}}\epsilon^{\frac{1}{p}} \frac{u^{2-1/p}}{2-1/p}\,{}_1F_1\!\left(2 - \frac{1}{p};\, 3 - \frac{1}{p};\, u\right), \tag{53}$$

where $u = \frac{1}{2}\epsilon t^p$. In the overlap $1 \ll t \ll \epsilon^{-1/p}$, $\Phi_2^{\mathrm{ren}}(t) \sim \frac{1}{8}\epsilon p t^{p-1} + O(\epsilon^2 t^{2p-1})$, matching the $+\frac{i}{8}\epsilon p t^{p-1}$ term of Eq. (10) identically!

#### Case B: $p = 1$ (Classic Aging Spring — Exact Bessel Match)
At $p = 1$, $\frac{1}{8}\epsilon p t^{p-1}|_{t=0} = \frac{\epsilon}{8} \neq 0$, so Eq. (53) evaluates to

$$\Phi_2^{\mathrm{ren}}(t) = \frac{\epsilon}{8} e^{\frac{1}{2}\epsilon t} - \frac{\epsilon}{16}\!\left(e^{\frac{1}{2}\epsilon t} - 1\right) = \frac{\epsilon}{8} + \frac{\epsilon}{16}\!\left(e^{\frac{1}{2}\epsilon t} - 1\right) = \frac{\epsilon}{8} + \frac{1}{2}\int_0^t Q(s)\omega(s)\, ds. \tag{54}$$

Combined with the initial-layer phase shifts $\delta\phi_c = +\frac{\epsilon}{8}$ and $\delta\phi_s = -\frac{\epsilon}{8}$ from Eq. (26), the total NLO phases are

$$\Phi_2^{\mathrm{ren}}(t) + \delta\phi_c = \frac{\epsilon}{4} + \frac{\epsilon}{16}\!\left(e^{\frac{1}{2}\epsilon t} - 1\right), \qquad \Phi_2^{\mathrm{ren}}(t) + \delta\phi_s = \frac{\epsilon}{16}\!\left(e^{\frac{1}{2}\epsilon t} - 1\right), \tag{55}$$

matching exact Bessel $x_c, x_s$ to $O(\epsilon^2)$ globally on $0 \le t \ll t^*$ (Test 2: empirical error slope $1.997$ for $x_c$, $1.995$ for $x_s$!).

#### Case C: $\frac{1}{2} < p < 1$ (Divergent $\omega''$, Convergent $(\omega')^2$)
Although $\int_0^t \frac{1}{2} Q\omega\,ds$ diverges algebraically at $s = 0^+$, the integration-by-parts decomposition (51) isolates the entire divergence into the boundary term $\frac{1}{8}\epsilon p s^{p-1}|_{s\to 0^+}$, while the remaining integral $\int_0^t s^{2p-2} e^{\frac{1}{2}\epsilon s^p}\,ds$ **still converges at $s = 0^+$**! Dropping the lower-endpoint divergence defines the Hadamard finite-part renormalized phase

$$\Phi_2^{\mathrm{ren}}(t) = \frac{1}{8}\epsilon p\, t^{p-1} e^{\frac{1}{2}\epsilon t^p} - \frac{1}{32}\epsilon^2 p^2\int_0^t s^{2p-2} e^{\frac{1}{2}\epsilon s^p}\, ds \qquad \left(\frac{1}{2} < p < 1\right). \tag{56}$$

In the overlap $1 \ll t \ll \epsilon^{-1/p}$, $\Phi_2^{\mathrm{ren}}(t) = \frac{1}{8}\epsilon p t^{p-1} + O(\epsilon^2 t^{2p-1}) \to 0$ and matches the $+\frac{i}{8}\epsilon p t^{p-1}$ term of the inner expansion (10) with **zero** extra constant — leaving the $O(\epsilon) = O(\mu^p)$ initial-layer shifts $A_{c,s} = 1 \mp \epsilon\alpha_p$, $\delta\phi_{c,s} = \pm\epsilon\beta_p$ as the exact matching constants! (Verified in Test 5 at $p = 0.75$: including initial-layer matching improves the convergence rate from $O(\epsilon^{1.001})$ to $O(\epsilon^{2.001})$!)

#### Case D: $0 < p \le \frac{1}{2}$ (Double Divergence at $0^+$ & Exact Logarithmic Resonances at $p = 1/n$)

1. **Critical Threshold $p = \frac{1}{2}$ (Logarithmic Resonance $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$):**
   At $p = \frac{1}{2}$, Eq. (51) becomes

   $$\Phi_2'(t) = \frac{d}{dt}\!\left(\frac{\epsilon}{16} t^{-1/2} e^{\frac{1}{2}\epsilon t^{1/2}}\right) - \frac{\epsilon^2}{128}\frac{e^{\frac{1}{2}\epsilon t^{1/2}}}{t}. \tag{57}$$

   Integrating the second term via $u = \frac{1}{2}\epsilon t^{1/2}$ ($\frac{dt}{t} = 2\frac{du}{u}$) yields the exponential integral $\mathrm{Ei}(u) = \gamma_E + \ln u + \sum_{k=1}^\infty \frac{u^k}{k\cdot k!}$:

   $$\Phi_2^{\mathrm{outer}}(t) = \frac{\epsilon}{16} t^{-1/2} e^u - \frac{\epsilon^2}{64}\,\mathrm{Ei}(u) + C_{\mathrm{match}}(\epsilon). \tag{58}$$

   Expanding Eq. (58) in the overlap $1 \ll t \ll \epsilon^{-2}$ ($u \ll 1$) gives

   $$\Phi_2^{\mathrm{outer}}(t) \sim \frac{\epsilon}{16} t^{-1/2} - \frac{\epsilon^2}{128}\ln t - \frac{\epsilon^2}{64}\!\left(\ln\frac{\epsilon}{2} + \gamma_E\right) + C_{\mathrm{match}}(\epsilon) + O(\epsilon^3 t^{1/2}). \tag{59}$$

   Meanwhile, the inner $O(\epsilon^2)$ perturbation expansion at $t = O(1)$ (which is independent of $\ln\epsilon$) contains the matching $-\frac{\epsilon^2}{128}\ln t$ plus an $\epsilon$-independent $O(\epsilon^2)$ constant $c_{2,\pm}\epsilon^2$, with **no** $\epsilon^2\ln\epsilon$ term. Matching Eq. (59) to the inner expansion therefore fixes $C_{\mathrm{match}}(\epsilon) = +\frac{\epsilon^2}{64}\bigl(\ln\frac{\epsilon}{2} + \gamma_E\bigr) + c_{2,\pm}\epsilon^2$, yielding the renormalized NLO phase at $p = \frac{1}{2}$:

   $$\boxed{\Phi_2^{\mathrm{ren}}(t) = \frac{\epsilon}{16} t^{-1/2} e^{\frac{1}{2}\epsilon\sqrt{t}} - \frac{\epsilon^2}{64}\!\left[\mathrm{Ei}\!\left(\frac{1}{2}\epsilon\sqrt{t}\right) - \ln\!\left(\frac{\epsilon}{2}\right) - \gamma_E\right] = \frac{\epsilon}{16} t^{-1/2} e^u - \frac{\epsilon^2}{64}\ln\!\left(\frac{1}{\epsilon}\right) - \frac{\epsilon^2}{64}\!\left[\mathrm{Ei}\!\left(\frac{\sqrt{T}}{2}\right) + \ln 2 - \gamma_E\right].} \tag{60}$$

   At fixed aging time $T = \epsilon^2 t = O(1)$, the $O(\epsilon^2)$ inner expansion and the $O(\epsilon^{1/p}) = O(\epsilon^2)$ outer NLO WKB phase **collide**, producing an exact **anomalous $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$ phase shift** (identical for both $x_c$ and $x_s$)! Numerically (Test 6A–B), the fitted logarithmic slope is $-0.01570$ vs. exact $-\frac{1}{64} = -0.015625$, and after subtracting Eq. (60) the residual $\frac{1}{2}(\delta\phi_c + \delta\phi_s)/\epsilon^2 = -0.008437$ is constant across a 10-fold sweep in $T \in [0.09, 1.0]$ to spread $4.5\times 10^{-7}$! (By contrast, since $\Phi_2'$ is purely imaginary in Eq. (37), there is **no** $\epsilon^2\ln(1/\epsilon)$ resonance in the amplitude $A_{c,s}$, which instead matches the pure $SU(1,1)$ unitarity prediction $+\frac{3\pi}{512}\epsilon^2$!)

2. **Sub-Half Regime $0 < p < \frac{1}{2}$ and the Reciprocal Resonance Sequence $p = 1/n$:**
   Expanding $e^v = \sum_{k=0}^\infty \frac{v^k}{k!}$ in Eq. (52) and integrating term-by-term defines the analytic continuation (Hadamard finite-part) antiderivative for all non-reciprocal $p \notin \{\frac{1}{2}, \frac{1}{3}, \frac{1}{4}, \dots\}$:

   $$\Phi_2^{\mathrm{ren}}(t) = \frac{1}{8}\epsilon p\, t^{p-1} e^{u} - p\, 2^{-3 - \frac{1}{p}}\epsilon^{\frac{1}{p}} \sum_{k=0}^{\infty} \frac{u^{2 - \frac{1}{p} + k}}{k!\,\bigl(2 - \frac{1}{p} + k\bigr)}, \qquad u = \frac{1}{2}\epsilon t^p. \tag{61}$$

   The finitely many terms with $2 - \frac{1}{p} + k < 0$ scale as $O(\epsilon^{k+2} t^{(k+2)p - 1}) \to 0$ in the overlap $1 \ll t \ll \epsilon^{-1/p}$ and match term-by-term to the inner $O(\epsilon^{k+2})$ expansion (verified at non-resonant $p = 0.40$ in Test 6C: residual constant across $T \in [0.05, 0.20]$ to spread $4.2\times 10^{-8}$!). Note that for $0 < p < \frac{1}{2}$, inner-layer constants $O(\epsilon^2), \dots, O(\epsilon^{\lfloor 1/p \rfloor})$ precede the outer NLO WKB scale $O(\epsilon^{1/p})$.

   At every **reciprocal exponent $p = \frac{1}{n}$ ($n = 2, 3, 4, \dots$)**, the $k = n - 2$ term hits a simple pole $2 - n + k = 0$: the $s^{-1}$ term in $-\frac{1}{32}\epsilon^2 p^2 s^{2p-2} e^{\frac{1}{2}\epsilon s^p}$ is $-\frac{\epsilon^n}{32 n^2 (n-2)! 2^{n-2}} s^{-1}$, whose integral $\ln t = n\ln(1/\epsilon) + \ln T$ produces an exact **$O(\epsilon^n\ln(1/\epsilon))$ logarithmic phase resonance**:

   $$\Delta\Phi_{\mathrm{res}}^{(p = 1/n)} = -\frac{1}{32\, n\,(n-2)!\, 2^{n-2}}\,\epsilon^n \ln\!\left(\frac{1}{\epsilon}\right) \qquad (n = 2, 3, 4, \dots), \tag{62}$$

   giving $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$ at $p = \frac{1}{2}$, $-\frac{1}{192}\epsilon^3\ln(1/\epsilon)$ at $p = \frac{1}{3}$, and $-\frac{1}{1024}\epsilon^4\ln(1/\epsilon)$ at $p = \frac{1}{4}$!

---

### 2.6 Master Outer Oscillatory Asymptotic Solution (Summary for Transition-Layer Matching)

Throughout $1 \ll t \ll t^*(\epsilon, p)$ (uniformly across $t_{\mathrm{age}} = \epsilon^{-1/p}$ and into the transition-layer matching zone $1 \ll \frac{1}{2}\epsilon t^p \ll \ln(1/\epsilon)$), the matched NLO slow-time CGO RG solution for general initial data $x(0) = R_0\cos\theta_0$, $x'(0) = -R_0\sin\theta_0$ is

$$\boxed{x(t) = R_{\mathrm{eff}}\, e^{+\frac{1}{4}\epsilon t^p}\bigl(1 + Q(t)\bigr)^{-1/4}\cos\!\Bigl(\Phi(t) + \Phi_2^{\mathrm{ren}}(t) + \theta_{\mathrm{eff}}\Bigr),} \tag{63}$$

with $R_{\mathrm{eff}}, \theta_{\mathrm{eff}}$ from Eq. (25), $Q(t)$ from Eq. (38), $\Phi(t)$ from Eq. (44), and $\Phi_2^{\mathrm{ren}}(t)$ from Eqs. (53), (54), (56), (60), or (61). Its global accuracy on $t = O(t_{\mathrm{age}})$ is $O(\epsilon^2, \mu^2)$ for $p \ge 1$ ($O(\epsilon^2)$ for $\frac{1}{2} < p < 1$; $O(\epsilon^2)$ after including Eq. (60)'s $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$ resonance at $p = \frac{1}{2}$).

---

## 3. Oscillatory Breakdown Criterion & Complete Time-Scale Taxonomy

### 3.1 Equivalence of All Oscillatory Breakdown Criteria & Exact Link to Krisner & Troy (2026)

From Eqs. (46)–(48), throughout the transition approach $u = \frac{1}{2}\epsilon t^p \gg 1$ all dimensionless breakdown indicators are algebraic functions of the **single adiabaticity parameter** $\eta_1(t) = \frac{1}{2}\epsilon p t^{p-1} e^{\frac{1}{2}\epsilon t^p} = \frac{1}{s_{\mathrm{eff}}(t)}$:

$$\eta_1(t) = \left|\frac{\omega'}{\omega^2}\right|, \qquad Q(t) \sim \frac{1}{4}\eta_1(t)^2, \qquad \Phi_2^{\mathrm{ren}}(t) \sim \frac{1}{8}\eta_1(t), \qquad \Phi_\infty - \Phi(t) \sim \frac{1}{\eta_1(t)}. \tag{64}$$

Hence **every** breakdown condition — (i) 1st-order RG beta-function breakdown $\eta_1 = O(1)$, (ii) 2nd-order WKB potential breakdown $Q = O(1)$, (iii) NLO phase breakdown $\Phi_2^{\mathrm{ren}} = O(1)$, and (iv) remaining oscillatory phase $\Phi_\infty - \Phi = O(1)$ (order-one radians left before freeze-out) — occurs at the **exact same scale** $t^*(\epsilon, p)$!

Moreover, comparing with Krisner & Troy's (2026) Theorem 1.4 freeze-out threshold $\mathcal{I}(t^*_{\mathrm{KT}}) = \int_{t^*_{\mathrm{KT}}}^\infty e^{-\epsilon \eta^p}(\eta - t^*_{\mathrm{KT}})\,d\eta = 1$ ([literature.md](../docs/literature.md) Eq. (10)):

$$\mathcal{I}(t) = \frac{e^{-\epsilon t^p}}{\alpha(t)^2}\!\left[1 + \frac{3(1-p)}{\alpha(t)\, t} + O\!\left((\alpha t)^{-2}\right)\right] = \frac{1}{4\,\eta_1(t)^2}\!\left[1 + \frac{3(1-p)}{\alpha(t)\, t} + O\!\left((\alpha t)^{-2}\right)\right]. \tag{65}$$

Thus $\mathcal{I}(t^*_{\mathrm{KT}}) = 1$ coincides at leading order with the exact adiabaticity contour

$$\eta_1(t^*_{\mathrm{RG}}) = \frac{1}{2} \quad \Longleftrightarrow \quad s_{\mathrm{eff}}(t^*_{\mathrm{RG}}) = 2 \quad \Longleftrightarrow \quad \omega(t^*_{\mathrm{RG}}) = \alpha(t^*_{\mathrm{RG}}), \tag{66}$$

with a remarkably small **$O(1/\ln^2(1/\epsilon))$ relative shift** between $t^*_{\mathrm{RG}}(c = \frac{1}{2})$ and $t^*_{\mathrm{KT}}$:

$$t^*_{\mathrm{KT}} - t^*_{\mathrm{RG}}\!\left(\tfrac{1}{2}\right) \approx \frac{3(1-p)}{\alpha(t^*)^2\, t^*} \implies \frac{t^*_{\mathrm{RG}}(\frac{1}{2}) - t^*_{\mathrm{KT}}}{t^*_{\mathrm{KT}}} \approx \frac{3(p-1)}{(\alpha t^*)^2} \sim \frac{3(p-1)}{4\ln^2(1/\epsilon)} \qquad (\text{exact } 0 \text{ at } p = 1!). \tag{67}$$

---

### 3.2 Exact Lambert-$W$ Breakdown Formula & Adiabatic Existence Threshold

Consider the general adiabaticity contour $\eta_1(t_c) = c > 0$ (where $c = \frac{1}{2}$ matches Krisner & Troy's $t^*$ [$s_{\mathrm{eff}} = 2$]; $c = 1$ is unit adiabaticity [$s_{\mathrm{eff}} = 1$]; and $c = 1/j_{0,1} \approx 0.4158$ approximates the bounded last zero $t_*$). Writing $u_c \equiv \frac{1}{2}\epsilon t_c^p > 0$ converts $\eta_1(t_c) = c$ into

$$u_c^{1 - \frac{1}{p}} e^{u_c} = \frac{c}{p}\left(\frac{2}{\epsilon}\right)^{1/p}, \qquad t_c = \left(\frac{2 u_c}{\epsilon}\right)^{1/p}. \tag{68}$$

Its **exact closed-form solution** splits into three branches:

$$u_c(\epsilon, p) = \begin{cases}
\displaystyle \frac{p - 1}{p}\, W_0\!\left(\frac{1}{p - 1}\left(\frac{2 c^p}{p\epsilon}\right)^{\frac{1}{p - 1}}\right), & p > 1, \\[10pt]
\displaystyle \ln\!\left(\frac{2c}{\epsilon}\right), & p = 1, \\[10pt]
\displaystyle -\frac{1 - p}{p}\, W_{-1}\!\left(-\frac{1}{1 - p}\left(\frac{p\epsilon}{2 c^p}\right)^{\frac{1}{1 - p}}\right), & 0 < p < 1.
\end{cases} \tag{69}$$

**Dual-Branch Structure & Existence Criterion for $0 < p < 1$:**
For $0 < p < 1$, $\eta_1(t)$ is U-shaped on $(0, \infty)$: it diverges as $t^{p-1} \to +\infty$ at $t \to 0^+$, attains a unique global minimum $\eta_{1,\min} = \bigl[\frac{p\epsilon}{2}(\frac{e}{1-p})^{1-p}\bigr]^{1/p}$ at $u_{\min} = \frac{1-p}{p}$, and diverges exponentially as $t \to \infty$. Consequently, the negative Lambert-$W$ argument $z = -\frac{1}{1-p}\bigl(\frac{p\epsilon}{2 c^p}\bigr)^{\frac{1}{1-p}}$ yields:
1. **Existence condition for an adiabatic oscillatory plateau ($\eta_{1,\min} < c \iff z > -e^{-1}$):**

   $$\epsilon < \frac{2 c^p}{p}\left(\frac{1 - p}{e}\right)^{1 - p} \qquad \Bigl(\text{for } c = 1:\; \epsilon < \frac{2}{p}\left(\frac{1-p}{e}\right)^{1-p}\Bigr). \tag{70}$$

2. **Principal branch $W_0(z) \in (-1, 0)$:** Gives the small root $t_{\mathrm{WKB},1} \sim \bigl(\frac{p\epsilon}{2c}\bigr)^{\frac{1}{1-p}} \ll 1$ (the apparent initial-layer WKB breakdown artifact of Eq. (19), verified to 15 digits in Test 7C!).
3. **Lower branch $W_{-1}(z) < -1$:** Gives the true late-time freeze-out breakdown scale $t_c \gg t_{\mathrm{age}}$!

---

### 3.3 Unified Asymptotic Expansion & Large-$p$ Quench Crossover

Taking logarithms of Eq. (68) gives $u_c + (1 - \frac{1}{p})\ln u_c = \Lambda_c$, where

$$\Lambda_c \equiv \frac{1}{p}\ln\!\left(\frac{2}{\epsilon}\right) + \ln\!\left(\frac{c}{p}\right) = \frac{1}{p}\ln\!\left(\frac{2 c^p}{p^p\epsilon}\right). \tag{71}$$

Whenever $\Lambda_c \gg 1$, fixed-point iteration yields the **unified asymptotic expansion for all $p > 0$**:

$$u_c = \Lambda_c - \left(1 - \frac{1}{p}\right)\ln\Lambda_c + \left(1 - \frac{1}{p}\right)^2\frac{\ln\Lambda_c}{\Lambda_c} + O\!\left(\frac{(\ln\Lambda_c)^2}{\Lambda_c^2}\right), \tag{72}$$

$$t_c(\epsilon, p) = \left(\frac{2}{p\epsilon}\right)^{1/p}\!\left[\ln\!\left(\frac{2 c^p}{p^p\epsilon}\right) - (p - 1)\ln\Lambda_c + \frac{(p-1)^2}{p}\frac{\ln\Lambda_c}{\Lambda_c} + \cdots\right]^{1/p}. \tag{73}$$

Notice how the $\ln\ln$ shift changes sign cleanly at $p = 1$: negative for $p > 1$, identically zero at $p = 1$, and positive for $0 < p < 1$. The local transition-layer width is $\Delta t_* \equiv \alpha(t^*)^{-1} = \frac{t^*}{2 p u_*}$, so its relative thickness is

$$\frac{\Delta t_*}{t^*} = \frac{1}{2 p u_*} \sim \frac{1}{2\ln(1/\epsilon)} \ll 1. \tag{74}$$

**Large-$p$ Breakdown of the Adiabatic Oscillatory Regime (Gompertz-Cliff Crossover):**
Inspection of Eq. (71) shows that $\Lambda_c \gg 1$ breaks down not merely when $\mu = \epsilon^{1/p} = O(1)$ ($p \sim \ln(1/\epsilon)$), but **earlier**, when $\frac{1}{p}\ln(2/\epsilon) \sim \ln p$, i.e.,

$$p\ln p \sim \ln\!\left(\frac{1}{\epsilon}\right) \quad \Longleftrightarrow \quad \kappa \equiv \frac{t_{\mathrm{age}}}{p} = \frac{\epsilon^{-1/p}}{p} = O(1). \tag{75}$$

Physically, $\kappa = \frac{t_c}{p}$ is the width of the stiffness cliff $e^{-(t/t_c)^p} \approx \exp(-e^{(t - t_c)/\kappa})$ relative to the initial oscillation period $O(1)$!
- When $\kappa \gg 1$ ($\ln(1/\epsilon) \gg p\ln p$): $u_* \gg 1$, the adiabatic oscillatory WKB plateau is wide, and the transition layer reduces universally to the Bessel $J_0/Y_0$ layer with small non-universal parameter $\delta_* \equiv \frac{p-1}{2\alpha_* t_*} = \frac{p-1}{4 p u_*} \sim \frac{p-1}{4\ln(1/\epsilon)} \ll 1$.
- When $\kappa = O(1)$ ($\ln(1/\epsilon) \sim p\ln p$): $u_* = O(1)$, the Bessel-layer perturbation parameter fails to be small, and the dynamics enters the universal Gompertz cliff $x''(\tilde\tau) + \kappa^2 e^{-e^{\tilde\tau}} x = 0$.
- When $\kappa \ll 1$ ($\ln(1/\epsilon) \ll p\ln p$, including $p \gg \ln(1/\epsilon)$): stiffness drops from $1$ to $0$ faster than one oscillation period, collapsing the entire aging + transition regime into an instantaneous **sudden quench** at $t_c = \epsilon^{-1/p}$!

---

### 3.4 Complete Master Time-Scale Taxonomy (From $t = 0$ to Oscillatory Freeze-Out $t^*$)

| # | Time Scale / Regime | Formula / Scaling | Physical & RG Mechanism | Valid Analytic Description |
| :-: | :--- | :--- | :--- | :--- |
| 0 | *Apparent WKB singularities* ($0 < p < 1$ only) | $t_{\mathrm{WKB},1} = (\frac{1}{2}\epsilon p)^{\frac{1}{1-p}} \ll t_{\mathrm{WKB},2} = (\frac{1}{4}\epsilon p(1-p))^{\frac{1}{2-p}} \ll 1$ | $\eta_1 = 1$ ($W_0$ branch) and $\lvert Q \rvert = 1$ artifacts of differentiating $t^p$ inside 1 period | ODE solution is regular $x = x_0 + O(\epsilon)$; WKB derivative series unordered |
| 1 | **Fast oscillation & initial boundary layer** | $t_{\mathrm{init}} = O(1)$ ($t_{\mathrm{osc}}(0) = 2\pi$) | Non-adiabatic $SU(1,1)$ scattering off $t=0^+$ accumulates $v_p = -\epsilon\kappa_p e^{i\pi p/2}$ | Exact $O(\epsilon)$ integral (Eqs. (5)–(7)) |
| 2 | **Inner–outer overlap domain** | $1 \ll t \ll t_{\mathrm{deph}}$ (unrenorm.) / $1 \ll t \ll t_{\mathrm{age}}$ (RG) | WKB derivative series asymptotically ordered; fixes $R_{\mathrm{eff}}, \theta_{\mathrm{eff}}$ and Hadamard finite part | Matched Eq. (10) $\leftrightarrow$ Eq. (63) |
| 3 | **Naive dephasing scale** | $t_{\mathrm{deph}} \sim \epsilon^{-\frac{1}{p+1}}$ | Naive $O(\epsilon)$ phase secularity $\frac{\epsilon t^{p+1}}{2(p+1)} = O(1)$ | Naive perturbation fails; $O(\epsilon)$ early-time CGO RG valid |
| 4 | **$N$-th order early-RG breakdown** | $t_{\mathrm{RG},N} \sim \epsilon^{-\frac{N+1}{(N+1)p+1}}$ ($t_{\mathrm{RG},1} \sim \epsilon^{-\frac{2}{2p+1}}$) | Neglected $O(\epsilon^{N+1})$ phase term reaches $O(1)$ | Finite-order RG around $k=1$ fails; switch to slow-time WKB RG |
| 5 | **Aging (stiffness-decay) scale** | $t_{\mathrm{age}} = \epsilon^{-1/p} = \mu^{-1}$ ($T = O(1)$) | $k(t)$ drops by $O(1)$, amplitude grows by $O(1)$, $O(\epsilon^{-1/p})$ oscillations completed | Slow-time NLO WKB CGO RG (Eq. (63)); accuracy $O(\mu^2, \epsilon^2)$ |
| 6 | **Transition-approach tail** | $1 \ll \frac{1}{2}\epsilon t^p \ll \ln(1/\epsilon)$ ($t_{\mathrm{age}} \ll t \ll t^*$) | $s_{\mathrm{eff}} = 1/\eta_1 \gg 1$; $\Phi_\infty - \Phi \sim s_{\mathrm{eff}}$, $\Phi_2^{\mathrm{ren}} \sim \frac{1}{8 s_{\mathrm{eff}}}$ | Universal Bessel Hankel matching (Eqs. (46)–(49)) |
| 7 | **Oscillatory RG breakdown / freeze-out** | $t^*(\epsilon, p) \sim \bigl(\frac{2}{p\epsilon}\ln\frac{2 c^p}{p^p\epsilon}\bigr)^{1/p}$ (Eq. (69)) | $\eta_1 = O(1)$, $Q = O(1)$, $\Phi_\infty - \Phi = O(1)$, $\mathcal{I}(t^*) = 1$ | Oscillatory RG breaks down; matches into Bessel transition layer of width $\Delta t_* = \alpha_*^{-1} \sim \frac{t^*}{2\ln(1/\epsilon)}$ |
| 8 | *Large-$p$ cliff crossover* | $\kappa = \epsilon^{-1/p}/p = O(1) \iff p\ln p \sim \ln(1/\epsilon)$ | $\Lambda_c = O(1)$, $\Delta t_* \lesssim t_{\mathrm{osc}}$ | Adiabatic WKB/Bessel regime collapses into Gompertz / sudden quench |

---

## 4. Symbolic & High-Precision Numerical Verification Summary

All derivations above are independently audited by [oscillatory_rg_check.py](../scripts/oscillatory_rg_check.py) (7/7 tests PASS):

| Test | What Was Audited | Key Quantitative Result | Status |
| :--- | :--- | :--- | :---: |
| **Test 1** | SymPy proofs: IBP identity (51), early-time CGO RG $O(\epsilon), O(\epsilon^2)$ (16), CGO96 Sec. III.F phase RG (37), slow-time / Kunihiro envelope RG (43) to $O(\mu^3)$ | Zero symbolic residual across all four derivations (exact match of $c_{1,1}, c_{2,1}, c_{3,1}$ and all $\tau^{2p-k}$ terms) | **PASS** |
| **Test 2** | Exact $p = 1$ Bessel benchmark ($J_0, Y_0$) on $[0, 1/\epsilon]$ for $\epsilon \in [3\times 10^{-4}, 10^{-1}]$ | Empirical convergence slopes: $x_c$ LO $= 0.996$, NLO $= 1.997$; $x_s$ LO $= 0.967$, NLO $= 1.995$ (NLO err $4.2\times 10^{-9}$ at $\epsilon = 3\times 10^{-4}$) | **PASS** |
| **Test 3** | Domain-of-validity hierarchy ($t_{\mathrm{deph}}, t_{\mathrm{RG},1}, t_{\mathrm{age}}$) at $p = 0.5, 1.0, 2.0$ | Naive fails at $t_{\mathrm{deph}}$, early-RG1 fails at $t_{\mathrm{RG},1}$, slow-time NLO WKB stays $< 10^{-6}$ through $0.8 t_{\mathrm{age}}$ | **PASS** |
| **Test 4** | Exact Gamma-function $\Phi(t), \Phi_\infty$ and large-$u$ ($u=12$) tail formulas (46), (48) for $p \in \{0.25, 0.5, 0.75, 1, 2, 4\}$ | $\Phi(t)$ vs. quadrature rel. err $\le 1.1\times 10^{-15}$; NLO tail strictly beats LO across all $p$ | **PASS** |
| **Test 5** | Initial-layer $SU(1,1)$ anomaly (25)–(26) across $p \in \{0.25, 0.5, 0.75, 1, 1.5, 2\}$, general $\theta_0 = 0.37$, and $p = 0.75$ convergence rate | All $(A_c-1)/\epsilon, \delta\phi_{c,s}/\epsilon$ match $\mp\alpha_p, \pm\beta_p$ to 4–6 digits; $p = 0.75$ error slope improves from $1.001$ to $2.001$ | **PASS** |
| **Test 6** | $p = \frac{1}{2}$ resonance $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$, $\mathrm{Ei}(u)$ $T$-invariance, $SU(1,1)$ $O(\epsilon^2)$ amplitude $\frac{3\pi}{512}$, and $p = 0.40$ Hadamard series | Fitted log slope $-0.01570$ (exact $-1/64 = -0.015625$); $A_{c,2} = 0.018437$ vs. $\frac{3\pi}{512} = 0.018408$; $T$-spread $4.5\times 10^{-7}$ ($p=0.5$) and $4.2\times 10^{-8}$ ($p=0.4$) | **PASS** |
| **Test 7** | Exact Lambert-$W$ breakdown $t^*(\epsilon, p)$ (69) ($W_0$ & $W_{-1}$) vs. Krisner–Troy $\mathcal{I}(t^*_{\mathrm{KT}}) = 1$ across $p \in [0.25, 4]$ | $\eta_1(t^*_{\mathrm{RG}}) = 0.5$ to $3\times 10^{-15}$; $W_0$ root $t_{\mathrm{WKB},1} = 6.250002\times 10^{-8}$ ($\eta_1 = 1$ to $10^{-15}$); rel. diff vs. $t^*_{\mathrm{KT}}$ at $\epsilon = 10^{-3}$: $-5.45\times 10^{-3}$ ($p=0.25$), $-4.75\times 10^{-3}$ ($p=0.5$), $-2.96\times 10^{-3}$ ($p=0.75$), $-1.3\times 10^{-15}$ ($p=1$), $+4.35\times 10^{-3}$ ($p=1.25$), $+2.89\times 10^{-2}$ ($p=2$), matching Eq. (67) in sign and magnitude | **PASS** |

### Representative Numerical Comparison: Exact Lambert-$W$ $t^*_{\mathrm{RG}}(c=\frac{1}{2})$ vs. Krisner–Troy $t^*_{\mathrm{KT}}$

| $p$ | $\epsilon$ | $u_*$ (exact Eq. (69)) | $u_*$ (3-term Eq. (72)) | $t^*_{\mathrm{RG}}(c=\frac{1}{2})$ | $t^*_{\mathrm{KT}}$ ($\mathcal{I}=1$) | Rel. diff $(t^*_{\mathrm{RG}}-t^*_{\mathrm{KT}})/t^*_{\mathrm{KT}}$ | Eq. (67) pred. $\frac{3(p-1)}{(2 p u_*)^2}$ |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `0.25` | `1e-3` | `42.3335` | `42.4028` | `5.1387e+19` | `5.1669e+19` | `-5.452e-3` | `-5.02e-3` |
| `0.50` | `1e-3` | `18.0976` | `18.1022` | `1.3101e+09` | `1.3163e+09` | `-4.752e-3` | `-4.58e-3` |
| `0.75` | `1e-3` | `10.5133` | `10.5134` | `5.8035e+05` | `5.8207e+05` | `-2.957e-3` | `-3.02e-3` |
| `1.00` | `1e-3` | `6.9078` | `6.9078` | `1.3816e+04` | `1.3816e+04` | `-1.317e-15` | `0` |
| `1.25` | `1e-3` | `4.8487` | `4.8488` | `1.5464e+03` | `1.5397e+03` | `+4.345e-3` | `+5.10e-3` |
| `2.00` | `1e-3` | `2.0542` | `2.0648` | `6.4097e+01` | `6.2295e+01` | `+2.893e-2` | `+4.44e-2` |
| `4.00` | `1e-6` | `1.3325` | `1.3789` | `4.0404e+01` | `3.8875e+01` | `+3.932e-2` | `+7.92e-2` |
| `0.50` | `5e-2` | `9.6441` | `9.6471` | `1.4881e+05` | `1.5141e+05` | `-1.715e-2` | `-1.61e-2` |
| `1.25` | `5e-2` | `1.9058` | `1.9067` | `3.2042e+01` | `3.1297e+01` | `+2.380e-2` | `+3.30e-2` |
