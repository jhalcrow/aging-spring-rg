# Transition Layer, Late-Time Renormalization Group, and Global Matching for the Generalized Aging Spring

**Governing Equation:**
$$x''(t) + k(t)\, x(t) = 0, \qquad k(t) = e^{-\epsilon t^p}, \qquad \omega(t) = \sqrt{k(t)} = e^{-\frac{1}{2}\epsilon t^p}, \qquad t \ge 0,\quad 0 < \epsilon \ll 1,\quad p > 0, \tag{1}$$
with initial data $x(0) = x_0$, $x'(0) = v_0$, amplitude $R = \sqrt{x_0^2 + v_0^2}$, and initial phase angle $\varphi_0 \in (-\frac{\pi}{2}, \frac{\pi}{2}]$ (normalizing the overall sign so that $x_0 > 0$, or $x_0 = 0, v_0 > 0$, hence $\cos\varphi_0 = x_0/R$, $\sin\varphi_0 = v_0/R$, $\tan\varphi_0 = v_0/x_0$).

This analysis complements the literature synthesis (`docs/literature.md`, covering Krisner & Troy 2026, Chen–Goldenfeld–Oono 1994/1996, Kunihiro 1995, and the exact $p=1$ Bessel benchmark) and the oscillatory-phase RG derivation (`analysis/oscillatory_rg.md`). Here we establish the complete analytical theory of:
1. the exact oscillatory-to-monotonic freeze-out time $t_*(\epsilon, p)$ and transition-layer width $\Delta t = \alpha^{-1}$,
2. the **universal order-zero Bessel transition layer** and its exact first-order $O(\delta) = O(1/\ln(1/\epsilon))$ perturbative/CGO-RG connection matrix (evaluated in closed form via Mellin transforms of Bessel products) plus an **RG-optimal pivot** $t_{\rm eff}^*$ that eliminates the $O(\delta)$ amplitude shift identically,
3. the late-time free-particle CGO RG / Volterra contraction theory proving the unique 1D bounded subspace and sharpening Krisner & Troy's Theorem 1.4 no-more-zeros threshold $t^*_{\rm KT}$ to the exact Sturm threshold $t_{\rm max}^{(0)}$,
4. global matched asymptotics from $t=0$ to $t=\infty$ for drift velocity $\nu$, bounded initial angle $\theta_{\rm bdd}$, and total zero count $N$, and
5. the distinguished extreme-$p$ limits ($p \to 0^+$ stretched exponential and $p \to \infty$ sharp-quench cliff), bridged by an exact 1-parameter **universal Gompertz double-exponential oscillator** at the crossover scale $p_{\rm quench}(\epsilon) \sim \ln(1/\epsilon)/\ln\ln(1/\epsilon)$.

All analytical derivations below have been verified symbolically (SymPy/mpmath) and numerically (DOP853, `rtol=1e-13`, `atol=1e-15`) in `scripts/transition_check.py`.

---

## 1. Exact Oscillatory-to-Monotonic Transition Scale $t_*(\epsilon, p)$ and Time-Scale Hierarchy

### 1.1 Local Decay Rate, Adiabaticity Parameter, and Canonical Freeze-Out Landmarks

Define the local exponential decay rate of the stiffness $k(t) = e^{-\epsilon t^p}$ and the local dimensionless Bessel coordinate:
$$\alpha(t) := -\frac{k'(t)}{k(t)} = \epsilon p t^{p-1} = \frac{p u(t)}{t}, \qquad u(t) := \epsilon t^p, \qquad s_{\rm loc}(t) := \frac{2\omega(t)}{\alpha(t)} = \frac{2}{\epsilon p t^{p-1}} e^{-\frac{1}{2}\epsilon t^p}. \tag{2}$$
In the oscillatory WKB / CGO RG framework (`docs/literature.md`, Sec. 4.2), transforming to the WKB phase $\Phi(t) = \int_0^t \omega(u)\,du$ converts (1) into $x_{\Phi\Phi} + x = \eta(\Phi)\, x_\Phi$, where the adiabaticity parameter is identically the reciprocal of $s_{\rm loc}(t)$:
$$\eta(t) := -\frac{\omega'(t)}{\omega(t)^2} = \frac{\alpha(t)}{2\omega(t)} = \frac{1}{s_{\rm loc}(t)} = \frac{1}{2}\epsilon p t^{p-1} e^{+\frac{1}{2}\epsilon t^p}. \tag{3}$$
Furthermore, Laplace's method / integration by parts shows that for $u(t) = \epsilon t^p \gg 1$, $s_{\rm loc}(t)$ is the leading-order remaining WKB phase:
$$s_{\rm WKB}(t) := \int_t^\infty e^{-\frac{1}{2}\epsilon u^p}\,du = \frac{2\omega(t)}{\alpha(t)}\left[1 - \frac{2(p-1)}{\alpha(t)\,t} + O\!\left((\alpha t)^{-2}\right)\right] = s_{\rm loc}(t)\left[1 - 4\delta(t) + O(\delta^2)\right]. \tag{4}$$

Oscillatory WKB/RG breaks down when $\eta(t) = O(1)$, i.e., across a family of transition-layer landmarks parameterized by $c > 0$:
$$\frac{\alpha(t_c)}{c\,\omega(t_c)} = 1 \quad \Longleftrightarrow \quad s_{\rm loc}(t_c) = \frac{2}{c} \quad \Longleftrightarrow \quad \eta(t_c) = \frac{c}{2}. \tag{5}$$
Four specific values of $c$ play distinguished roles in this study:

| Landmark | Defining Condition | Equivalent $c$ / $s_{\rm loc}$ | Role |
| :--- | :--- | :--- | :--- |
| **Canonical Bessel center $t_*$** | $\eta(t_*) = 1$ ($\alpha = 2\omega$) | $c = 2$, $\;s_{\rm loc} = 1$ | Canonical center of inner Bessel layer ($s = e^{-\tau/2} = 1$ at $t = t_*$) |
| **Krisner–Troy threshold $t^*_{\rm KT}$** | $\mathcal{I}(t^*_{\rm KT}) = \int_{t^*_{\rm KT}}^\infty (\eta - t^*_{\rm KT}) e^{-\epsilon \eta^p}\,d\eta = 1$ | $c \approx 1$, $\;s_{\rm loc} = 2 + O(\delta)$ | Rigorous sufficient no-more-zeros threshold (KT Thm. 1.4) |
| **Sharp Sturm threshold $t_{\rm max}^{(0)}$** | Largest zero of bounded solution $x_{\rm bdd}(t)$ | $c \approx \frac{2}{j_{0,1}}$, $\;s_{\rm loc} = j_{0,1} + O(\delta)$ | Exact necessary & sufficient no-more-zeros threshold ($j_{0,1} \approx 2.4048$) |
| **RG-optimal pivot $t_{\rm eff}^*$** | $\tilde{C}_{JY}(t_{\rm eff}^*) = 0$ (Sec. 2.5) | $c_{\rm eff} = 2 e^{\kappa_0} = e^{1+\gamma_E} \approx 4.8415$, $\;s_{\rm loc} \approx 0.4131$ | Unique RG pivot where $O(\delta)$ amplitude shift vanishes identically |

### 1.2 Exact Lambert-$W$ Solution and the Two-Branch Structure for $0 < p < 1$

Writing $u_c := \epsilon t_c^p$ (so $t_c = (u_c/\epsilon)^{1/p}$ and $\alpha(t_c) = p\,\epsilon^{1/p}\,u_c^{1-1/p}$), the balance equation (5) becomes:
$$u_c^{1 - \frac{1}{p}}\, e^{u_c / 2} = \frac{c}{p\,\epsilon^{1/p}}. \tag{6}$$
For $p \neq 1$, raising (6) to the power $\frac{p}{p-1}$ and multiplying by $\frac{p}{2(p-1)}$ reduces it **exactly** to the Lambert-$W$ equation $w e^w = Z$:
$$w_c\, e^{w_c} = Z_c, \qquad w_c := \frac{p}{2(p-1)}\, u_c, \qquad Z_c := \frac{p}{2(p-1)}\left(\frac{c}{p\,\epsilon^{1/p}}\right)^{\frac{p}{p-1}}. \tag{7}$$
This reveals a striking **three-case branch geometry** across $p > 0$:

1. **Accelerated aging ($p > 1$):** Here $\frac{p}{2(p-1)} > 0$ and $Z_c > 0$ (with $Z_c \to +\infty$ as $\epsilon \to 0^+$). The unique positive root lies on the **principal branch** $W_0$:
   $$u_c = \frac{2(p-1)}{p}\, W_0(Z_c), \qquad t_c = \left(\frac{u_c}{\epsilon}\right)^{1/p} \qquad (p > 1). \tag{8}$$
2. **Classic aging ($p = 1$):** Direct solution (and exact smooth limit of both $p \to 1^+$ and $p \to 1^-$):
   $$u_c = 2\ln\!\left(\frac{c}{\epsilon}\right), \qquad t_c = \frac{2}{\epsilon}\ln\!\left(\frac{c}{\epsilon}\right) \qquad (p = 1). \tag{9}$$
3. **Decelerated / stretched-exponential aging ($0 < p < 1$):** Here $\frac{p}{2(p-1)} = -\frac{p}{2(1-p)} < 0$, so $Z_c < 0$ (with $Z_c \to 0^-$ as $\epsilon \to 0^+$). Because $\eta(t) = \frac{1}{2}\epsilon p t^{p-1} e^{\frac{1}{2}\epsilon t^p}$ diverges **both** as $t \to 0^+$ (due to the weak derivative singularity $k'(t) \sim -\epsilon p t^{p-1}$) and as $t \to \infty$, it attains a unique positive minimum at $u_{\min} = \frac{2(1-p)}{p}$, with minimum value:
   $$\eta_{\min}(\epsilon, p) = \frac{p\,\epsilon^{1/p}}{2}\left(\frac{p e}{2(1-p)}\right)^{\frac{1-p}{p}}. \tag{10}$$
   An oscillatory adiabatic regime ($\eta < 1$) exists if and only if $Z_2 > -e^{-1}$, equivalently:
   $$\eta_{\min}(\epsilon, p) < 1 \quad \Longleftrightarrow \quad \epsilon < \epsilon_{\rm crit}(p) := \left(\frac{2}{p}\right)^p \left(\frac{2(1-p)}{p e}\right)^{1-p} = \frac{2}{p}\left(\frac{1-p}{e}\right)^{1-p}, \tag{11}$$
   matching the exact adiabatic existence bound of `analysis/oscillatory_rg.md` (at $c = 1$). Whenever $\epsilon < \epsilon_{\rm crit}(p)$, the equation $\eta(t) = c/2$ has **two real positive roots** corresponding to the **two real branches** of Lambert $W$ on $(-e^{-1}, 0)$:
   - **Late-time freeze-out scale $t_c$ (lower branch $W_{-1}$):**
     $$u_c = -\frac{2(1-p)}{p}\, W_{-1}(Z_c) = \frac{2(p-1)}{p}\, W_{-1}(Z_c) \gg 1, \qquad t_c = \left(\frac{u_c}{\epsilon}\right)^{1/p}. \tag{12}$$
   - **Ultra-early derivative-singularity scale $t_{\rm init}$ (principal branch $W_0$):**
     $$u_{\rm init} = -\frac{2(1-p)}{p}\, W_0(Z_c) \implies t_{\rm init} = \left(\frac{\epsilon p}{c}\right)^{\frac{1}{1-p}}\left[1 + O\!\left(\epsilon^{\frac{1}{1-p}}\right)\right] \ll 1. \tag{13}$$
     Although $\eta(t) > 1$ on $(0, t_{\rm init})$, the stiffness itself stays $k(t) = 1 - O(\epsilon^{\frac{1}{1-p}})$ over this tiny interval; the true early-time boundary layer for $0 < p < 1$ actually spans $t = O(1)$ (one oscillation period, producing an $O(\epsilon)$ adiabatic-invariant jump; Sec. 4.2).

### 1.3 Compact Unified Form and Asymptotic Expansions in $\ln(1/\epsilon)$ and $\ln\ln(1/\epsilon)$

Introducing the **universal log-scale variable**
$$v_* := \frac{p}{2}\, u_* = \frac{p}{2}\epsilon t_*^p = \frac{1}{2}\alpha t_*, \tag{14}$$
the canonical ($c = 2$) balance equation (6) collapses to a single remarkably clean transcendental equation valid for **all $p > 0$**:
$$v_* + (p - 1)\ln v_* = \ln\!\left(\frac{2}{p\,\epsilon}\right). \tag{15}$$
Setting $\Lambda := \ln(1/\epsilon)$ and $L := \frac{2}{p}\Lambda + 2\ln\frac{c}{p}$, equation (6) reads $u_c + 2(1 - \frac{1}{p})\ln u_c = L$. Iterating for $L \gg 1$ (fixed $p > 0$, $\epsilon \to 0^+$) yields a **single unified expansion** across both branches ($W_0$ for $p>1$, $W_{-1}$ for $0<p<1$, and exact for $p=1$):
$$u_c = L - 2\left(1 - \frac{1}{p}\right)\ln L + 4\left(1 - \frac{1}{p}\right)^2 \frac{\ln L}{L} + O\!\left(\frac{(\ln L)^2}{L^2}\right). \tag{16}$$
Expanding $\ln L = \ln\Lambda + \ln\frac{2}{p} + \frac{p\ln(c/p)}{\Lambda} + O(\Lambda^{-2})$, the canonical ($c=2$, $s_{\rm loc} = 1$) exponent $u_* = \epsilon t_*^p$ simplifies via $2 - \frac{2(p-1)}{p} = \frac{2}{p}$ to:
$$u_* = \epsilon t_*^p = \frac{2}{p}\ln\frac{1}{\epsilon} - \frac{2(p-1)}{p}\ln\ln\frac{1}{\epsilon} + \frac{2}{p}\ln\frac{2}{p} + \frac{2(p-1)}{p}\,\frac{(p-1)\ln\ln(1/\epsilon) - \ln(2/p)}{\ln(1/\epsilon)} + O\!\left(\frac{(\ln\ln(1/\epsilon))^2}{(\ln(1/\epsilon))^2}\right). \tag{17}$$
Taking the $p$-th root gives the exact asymptotic freeze-out time:
$$t_*(\epsilon, p) = \left(\frac{2}{p\,\epsilon}\ln\frac{1}{\epsilon}\right)^{1/p}\left[1 - \frac{p-1}{p}\,\frac{\ln\ln(1/\epsilon)}{\ln(1/\epsilon)} + \frac{\ln(2/p)}{p\,\ln(1/\epsilon)} + O\!\left(\frac{(\ln\ln(1/\epsilon))^2}{(\ln(1/\epsilon))^2}\right)\right]. \tag{18}$$
*(Check: at $p = 1$, all $\ln\ln(1/\epsilon)$ terms vanish and (17)–(18) reduce identically to $u_* = 2\ln(2/\epsilon)$ and $t_* = \frac{2}{\epsilon}\ln\frac{2}{\epsilon}$.)*

### 1.4 Transition-Layer Width $\Delta t$ and Complete Time-Scale Taxonomy

At $t = t_*$, the local exponential decay rate is $\alpha := \alpha(t_*) = \epsilon p t_*^{p-1} = \frac{p u_*}{t_*} = \frac{2 v_*}{t_*}$, so the **transition-layer width** (the time over which $k(t)$ drops by $e^{-1}$ and $s_{\rm loc}(t)$ sweeps across $O(1)$) is:
$$\Delta t := \frac{1}{\alpha} = \frac{t_*}{p u_*} = \frac{t_*}{2 v_*} = \frac{1}{p\,\epsilon^{1/p}\, u_*^{1 - 1/p}} \sim \frac{1}{p\,\epsilon^{1/p}}\left(\frac{2}{p}\ln\frac{1}{\epsilon}\right)^{\frac{1}{p} - 1}. \tag{19}$$
Crucially, the **relative thickness of the transition layer** is asymptotically **independent of $p$** at leading order for fixed $p > 0$:
$$\frac{\Delta t}{t_*} = \frac{1}{\alpha t_*} = \frac{1}{p u_*} = \frac{1}{2 v_*} \sim \frac{1}{2\ln(1/\epsilon)} \ll 1. \tag{20}$$

Across all $p > 0$ (in the adiabatic regime $\mathcal{Q} = \frac{1}{2}p\epsilon^{1/p} \ll 1$), up to six distinct time scales organize the dynamics:

| Scale | Formula | $0 < p < 1$ Ordering | $p = 1$ Ordering | $p > 1$ (adiabatic) Ordering |
| :--- | :--- | :--- | :--- | :--- |
| $t_{\rm init}$ | $(\frac{1}{2}\epsilon p)^{\frac{1}{1-p}}$ (only $p<1$) | $\ll 1$ | N/A | N/A |
| $t_{\rm osc}$ | $2\pi$ (initial period) | $O(1)$ | $O(1)$ | $O(1)$ |
| $t_{\rm age}$ | $\epsilon^{-1/p}$ ($k = e^{-1}$) | $\epsilon^{-1/p}$ | $\epsilon^{-1}$ | $\epsilon^{-1/p}$ |
| $t_{\rm phase}$ | $(2/(p\epsilon))^{1/p}$ (bulk of $\Phi_\infty$) | $(2/p)^{1/p} t_{\rm age} \gg t_{\rm age}$ | $2 t_{\rm age}$ | $\sim t_{\rm age}$ |
| $\Delta t$ | $t_*/(2 v_*)$ (transition width) | $t_{\rm phase} \ll \Delta t \ll t_*$ | $\Delta t = t_{\rm age} \ll t_*$ | $1 \ll \Delta t \ll t_{\rm age} \ll t_*$ |
| $t_*$ | $(u_*/\epsilon)^{1/p}$ (freeze-out) | $v_*^{1/p} t_{\rm phase} \gg \Delta t$ | $\frac{2}{\epsilon}\ln\frac{2}{\epsilon}$ | $(\frac{2}{p}\ln\frac{1}{\epsilon})^{1/p} t_{\rm age}$ |

Notice how for $0 < p < 1$, the transition layer is **vastly wider** than the aging scale ($\Delta t \gg t_{\rm phase} \gg t_{\rm age} \gg 1$), yet **still asymptotically thin** compared to the freeze-out time ($\Delta t / t_* = (2 v_*)^{-1} \ll 1$)!

---

## 2. Universal Bessel Transition Layer & Exact $O(\delta) = O(1/\ln(1/\epsilon))$ Perturbative / CGO RG Theory

### 2.1 Reduction to the Universal Order-Zero Bessel Equation

Introduce the stretched inner transition coordinate $\tau := \alpha(t - t_*)$ centered at $t_*$ (where $\alpha = 2\omega_*$, so $e^{-u_*} = \alpha^2 / 4$). Expanding the exponent $\epsilon t^p$ around $t_*$ in powers of $\frac{\tau}{\alpha t_*} = \frac{\tau}{p u_*}$:
$$\epsilon\left(t_* + \frac{\tau}{\alpha}\right)^p = u_*\left(1 + \frac{\tau}{p u_*}\right)^p = u_* + \tau + \delta\,\tau^2 + \delta_3\,\tau^3 + \cdots, \tag{21}$$
where the **exact non-universality parameter** measuring departure from $p = 1$ pure exponential decay is:
$$\delta := \frac{p - 1}{2\alpha t_*} = \frac{p - 1}{2 p u_*} = \frac{p - 1}{4 v_*} \sim \frac{p - 1}{4\ln(1/\epsilon)} \qquad (\text{fixed } p > 0,\; \epsilon \to 0^+), \tag{22}$$
and the cubic coefficient is $\delta_3 := \frac{(p-1)(p-2)}{6 p^2 u_*^2} = O\!\left(\frac{1}{(\ln(1/\epsilon))^2}\right)$ (note that $\delta_3 = 0$ identically at both $p = 1$ and $p = 2$).

> **Factor-of-4 Precision Note:** Because $\alpha t_* = p u_* \sim p \cdot \frac{2}{p}\ln(1/\epsilon) = 2\ln(1/\epsilon)$, we have $\delta = \frac{p-1}{2\alpha t_*} \sim \frac{p-1}{4\ln(1/\epsilon)}$ (with factor $4$ in the denominator, not $2$). Note also that $\delta = 0$ identically at $p=1$, $\delta > 0$ for $p > 1$ (convex $t^p \implies$ stiffness decays faster than pure exponential on both sides of $t_*$), and $\delta < 0$ for $0 < p < 1$ (concave $t^p \implies$ stiffness stays larger than pure exponential on both sides of $t_*$).

Substituting (21) into (1) cancels $\alpha^2$ cleanly:
$$\frac{d^2 x}{d\tau^2} + \frac{1}{4}\, e^{-\tau}\, \exp\!\left(-\delta\,\tau^2 - \delta_3\,\tau^3 - \cdots\right) x = 0. \tag{23}$$
Now pass to the **universal Bessel coordinate**
$$s := e^{-\tau/2} = \exp\!\left(-\frac{1}{2}\alpha(t - t_*)\right), \qquad \tau = -2\ln s, \qquad \tau^2 = 4(\ln s)^2. \tag{24}$$
Since $\frac{d^2}{d\tau^2} = \frac{1}{4}(s^2 \frac{d^2}{ds^2} + s\frac{d}{ds})$, equation (23) transforms **exactly** into:
$$s^2 X_{ss} + s X_s + s^2 \exp\!\left(-4\delta(\ln s)^2 + 8\delta_3(\ln s)^3 - \cdots\right) X = 0. \tag{25}$$
In the limit $\delta \to 0$ (which holds for **every fixed $p > 0$** as $\epsilon \to 0^+$, and uniformly whenever $p \ll p_{\rm quench}(\epsilon)$), the leading-order inner transition equation is **universally the $p = 1$ order-zero Bessel equation**:
$$s^2 X_{ss} + s X_s + s^2 X = 0 \implies X_0(s) = c_J J_0(s) + c_Y Y_0(s). \tag{26}$$

### 2.2 Exact $O(\delta)$ Perturbation via Variation of Parameters

Expanding (25) to first order in $\delta$ in Sturm–Liouville self-adjoint form gives:
$$\mathcal{L}[X] := \frac{d}{ds}\!\left(s\frac{dX}{ds}\right) + s X = 4\delta\, s(\ln s)^2 X + O(\delta^2). \tag{27}$$
Writing $X(s) = X_0(s) + \delta X_1(s) + O(\delta^2)$ with $\mathcal{L}[X_0] = 0$, the exact Wronskian identity $s\,W[J_0, Y_0](s) = s(J_0 Y_0' - J_0' Y_0) = \frac{2}{\pi}$ gives the variation-of-parameters formula anchored at $s = 0^+$ ($t \to \infty$):
$$X_1(s) = 2\pi\left[Y_0(s)\int_0^s u(\ln u)^2 J_0(u) X_0(u)\,du - J_0(s)\int_0^s u(\ln u)^2 Y_0(u) X_0(u)\,du\right]. \tag{28}$$
Both integrands are $O(u(\ln u)^3)$ as $u \to 0^+$, hence strictly integrable at $s = 0^+$ with $X_1(s) = O(s^2 (\ln s)^4) \to 0$. Thus we obtain two canonical perturbed basis solutions anchored by their **exact** late-time ($s \to 0^+$) behavior:
1. **Unique bounded transition solution** $\mathcal{J}(s) = J_0(s) + \delta J^{(1)}(s) + O(\delta^2)$ ($\mathcal{J}(0^+) = 1$, zero asymptotic slope):
   $$J^{(1)}(s) = 2\pi\left[Y_0(s)\, I_{JJ}(s) - J_0(s)\, I_{JY}(s)\right], \tag{29a}$$
2. **Canonical drifting transition solution** $\mathcal{Y}(s) = Y_0(s) + \delta Y^{(1)}(s) + O(\delta^2)$ ($\mathcal{Y}(s) = -\frac{\alpha}{\pi}(t - t_*) + \frac{2}{\pi}(\gamma_E - \ln 2) + o(1)$ as $t \to \infty$):
   $$Y^{(1)}(s) = 2\pi\left[Y_0(s)\, I_{JY}(s) - J_0(s)\, I_{YY}(s)\right], \tag{29b}$$
where the three fundamental Bessel-logarithmic integrals are:
$$I_{JJ}(s) := \int_0^s u(\ln u)^2 J_0(u)^2\,du, \qquad I_{JY}(s) := \int_0^s u(\ln u)^2 J_0(u) Y_0(u)\,du, \qquad I_{YY}(s) := \int_0^s u(\ln u)^2 Y_0(u)^2\,du. \tag{30}$$

### 2.3 Large-$s$ Asymptotics and CGO RG Resummation in the Matching Region

For large $u$, Hankel's expansions $J_0(u) = \sqrt{\frac{2}{\pi u}}(\cos\theta + \frac{1}{8u}\sin\theta + \cdots)$ and $Y_0(u) = \sqrt{\frac{2}{\pi u}}(\sin\theta - \frac{1}{8u}\cos\theta + \cdots)$ ($\theta = u - \frac{\pi}{4}$) yield:

$$\begin{aligned}
u J_0(u)^2 &= \frac{1}{\pi}\left[1 + \sin(2u) - \frac{\cos(2u)}{4u} - \frac{1}{8u^2} + O(u^{-2}\text{ osc})\right], \\
u J_0(u) Y_0(u) &= \frac{1}{\pi}\left[-\cos(2u) - \frac{\sin(2u)}{4u} + O(u^{-2}\text{ osc})\right], \\
u Y_0(u)^2 &= \frac{1}{\pi}\left[1 - \sin(2u) + \frac{\cos(2u)}{4u} - \frac{1}{8u^2} + O(u^{-2}\text{ osc})\right].
\end{aligned} \tag{31}$$

Integrating term-by-term from $0$ to $s \gg 1$ splits each integral cleanly into a **secular growing piece**, an **oscillatory boundary piece** (giving the WKB amplitude!), and a **finite universal constant** $C_{ab}$:

$$\begin{aligned}
I_{JJ}(s) &= \frac{s}{\pi}\left[(\ln s)^2 - 2\ln s + 2\right] - \frac{(\ln s)^2}{2\pi}\cos(2s) + C_{JJ} + O\!\left(\frac{(\ln s)^2}{s}\right), \\
I_{JY}(s) &= -\frac{(\ln s)^2}{2\pi}\sin(2s) + C_{JY} + O\!\left(\frac{(\ln s)^2}{s}\right), \\
I_{YY}(s) &= \frac{s}{\pi}\left[(\ln s)^2 - 2\ln s + 2\right] + \frac{(\ln s)^2}{2\pi}\cos(2s) + C_{YY} + O\!\left(\frac{(\ln s)^2}{s}\right).
\end{aligned} \tag{32}$$

Substituting (32) into (29a)–(29b) produces three distinct structural pieces:
1. **Secular phase shift:** The non-oscillatory terms $2\delta s[(\ln s)^2 - 2\ln s + 2] Y_0(s)$ in $\mathcal{J}$ and $-2\delta s[(\ln s)^2 - 2\ln s + 2] J_0(s)$ in $\mathcal{Y}$ match the first-order expansion of $\cos(\sigma(s) - \frac{\pi}{4})$ and $\sin(\sigma(s) - \frac{\pi}{4})$, where
   $$\sigma(s) := \int_0^s \left[1 - 2\delta(\ln v)^2\right] dv = s - 2\delta\, s\left[(\ln s)^2 - 2\ln s + 2\right]. \tag{33}$$
   Crucially, because $dt = -\frac{2}{\alpha}\frac{ds}{s}$ and $\omega(t) = \frac{\alpha}{2} s e^{-2\delta(\ln s)^2 + O(\delta^2)}$, the **exact remaining global WKB phase** satisfies:
   $$\int_t^\infty \omega(u)\,du = \int_0^s e^{-2\delta(\ln v)^2 + O(\delta^2)}\,dv = \sigma(s) + O(\delta^2) \tag{34}$$
   with **zero** constant offset at $O(\delta)$!
2. **Secular amplitude growth from oscillatory cancellations:** Using the trigonometric identities $\cos(s-\frac{\pi}{4})\sin(2s) - \sin(s-\frac{\pi}{4})\cos(2s) = +\cos(s-\frac{\pi}{4})$ and $-\sin(s-\frac{\pi}{4})\sin(2s) - \cos(s-\frac{\pi}{4})\cos(2s) = +\sin(s-\frac{\pi}{4})$, the oscillatory $(\ln s)^2$ terms in (32) combine into $+\delta(\ln s)^2 J_0(s)$ and $+\delta(\ln s)^2 Y_0(s)$ — reproducing the exact WKB amplitude factor $e^{+\delta(\ln s)^2} = 1 + \delta(\ln s)^2 + O(\delta^2)$!
3. **CGO Renormalization Group resummation:** In the matching region $1 \ll s \ll e^{1/\sqrt{|\delta|}}$, the bare perturbation grows secularly as $\delta s(\ln s)^2$ and $\delta(\ln s)^2$. Writing the overlap solution in amplitude–phase form $X(s) = \mathcal{R}(\mu_s)\sqrt{\frac{2}{\pi s}}\cos(s - \frac{\pi}{4} + \Theta(\mu_s))$ around an arbitrary sliding renormalization scale $\mu_s$ ($1 \ll \mu_s \lesssim s$) and enforcing the CGO RG invariance condition $\left.\partial X / \partial \mu_s\right|_{\mu_s = s} = 0$ yields the exact overlap RG beta equations:
   $$\frac{d\Theta}{ds} = -2\delta\,(\ln s)^2 \implies \Theta(s) = \Theta_0 - 2\delta\, s\left[(\ln s)^2 - 2\ln s + 2\right], \tag{35a}$$

   $$\frac{1}{\mathcal{R}}\frac{d\mathcal{R}}{ds} = \frac{2\delta\ln s}{s} \implies \mathcal{R}(s) = \mathcal{R}_0\,\exp\!\left(+\delta(\ln s)^2\right). \tag{35b}$$
   CGO RG thus resums all secular logarithmic divergences back into the exact outer WKB amplitude $A_{\rm WKB}(s) = \sqrt{\frac{2}{\pi s}} e^{+\delta(\ln s)^2}$ and phase $\sigma(s)$, while the finite regularized constants $(C_{JJ}, C_{JY}, C_{YY})$ determine the exact **non-secular $O(\delta)$ connection matrix** $M(\delta)$ between the inner basis $\{\mathcal{J}, \mathcal{Y}\}$ and the outer WKB basis:
   $$\begin{pmatrix} \mathcal{J}(s) \\ \mathcal{Y}(s) \end{pmatrix} = M(\delta) \begin{pmatrix} A_{\rm WKB}(s)\cos(\sigma(s) - \frac{\pi}{4}) \\ A_{\rm WKB}(s)\sin(\sigma(s) - \frac{\pi}{4}) \end{pmatrix} + O(\delta^2), \qquad M(\delta) = \begin{pmatrix} 1 - 2\pi C_{JY}\,\delta & 2\pi C_{JJ}\,\delta \\ -2\pi C_{YY}\,\delta & 1 + 2\pi C_{JY}\,\delta \end{pmatrix}. \tag{36}$$

### 2.4 Exact Closed-Form Evaluation of $C_{JJ}, C_{JY}, C_{YY}$ via Mellin Analytic Continuation

Because $u(\ln u)^2 = \left.\frac{\partial^2}{\partial\lambda^2}\right|_{\lambda=1} u^\lambda$, consider the Mellin transforms converging absolutely in the strip $-1 < \operatorname{Re}(\lambda) < 0$:
$$M_{ab}(\lambda) := \int_0^\infty u^\lambda B_a(u) B_b(u)\,du, \qquad B_J = J_0,\; B_Y = Y_0. \tag{37}$$
Splitting $\int_0^\infty = \int_0^1 + \int_1^\infty$ and subtracting the non-oscillatory large-$u$ term $\frac{1}{\pi} u^{\lambda-1}$ (for $JJ, YY$) shows that $M_{ab}(\lambda)$ continues meromorphically to $\operatorname{Re}(\lambda) < 2$ (since the next non-oscillatory term in (31) is $-\frac{1}{8\pi} u^{\lambda-3}$), and satisfies:
$$\int_0^s u^\lambda B_a(u) B_b(u)\,du - \delta_{ab}\frac{s^\lambda}{\pi\lambda} = M_{ab}(\lambda) + \text{osc}(s) + O(s^{\lambda-2}). \tag{38}$$
Since $\left.\frac{d^2}{d\lambda^2}\left(\frac{s^\lambda}{\pi\lambda}\right)\right|_{\lambda=1} = \frac{s}{\pi}[(\ln s)^2 - 2\ln s + 2]$ matches our exact subtraction in (32), differentiating (38) twice at $\lambda = 1$ gives the **exact identity**:
$$C_{JJ} = M_{JJ}''(1), \qquad C_{JY} = M_{JY}''(1), \qquad C_{YY} = M_{YY}''(1). \tag{39}$$

We evaluate all three Mellin transforms in closed form from the Weber–Schafheitlin integral (DLMF 10.22.57):
$$F(\lambda; \mu, \nu) := \int_0^\infty u^\lambda J_\mu(u) J_\nu(u)\,du = \frac{2^\lambda\,\Gamma(-\lambda)\,\Gamma\!\left(\frac{\mu+\nu+\lambda+1}{2}\right)}{\Gamma\!\left(\frac{\nu-\mu-\lambda+1}{2}\right)\Gamma\!\left(\frac{\mu-\nu-\lambda+1}{2}\right)\Gamma\!\left(\frac{\mu+\nu-\lambda+1}{2}\right)}. \tag{40}$$
1. **$M_{JJ}(\lambda)$:** Setting $\mu = \nu = 0$ and applying Legendre duplication $\Gamma(-\lambda) = \frac{2^{-\lambda-1}}{\sqrt{\pi}}\Gamma(-\frac{\lambda}{2})\Gamma(\frac{1-\lambda}{2})$:
   $$M_{JJ}(\lambda) = \frac{1}{2\sqrt{\pi}}\,\frac{\Gamma\!\left(-\frac{\lambda}{2}\right)\Gamma\!\left(\frac{\lambda+1}{2}\right)}{\Gamma\!\left(\frac{1-\lambda}{2}\right)^2}. \tag{41}$$
2. **$M_{JY}(\lambda)$:** Using $Y_0 = \lim_{\nu\to 0}\frac{\cos(\nu\pi)J_\nu - J_{-\nu}}{\sin(\nu\pi)} \implies M_{JY} = \frac{2}{\pi}\partial_\nu F(\lambda; 0, \nu)\big|_{\nu=0}$ and the digamma reflection formula $\psi(\frac{1+\lambda}{2}) - \psi(\frac{1-\lambda}{2}) = \pi\tan(\frac{\pi\lambda}{2})$:
   $$M_{JY}(\lambda) = \tan\!\left(\frac{\pi\lambda}{2}\right) M_{JJ}(\lambda). \tag{42}$$
3. **$M_{YY}(\lambda)$:** Similarly $M_{YY} = \frac{4}{\pi^2}\partial_\mu\partial_\nu F(\lambda; \mu, \nu)\big|_{0,0}$. Writing $F = M_{JJ} e^{H(\mu,\nu)}$, we find $H_\mu(0,0) = H_\nu(0,0) = \frac{\pi}{2}\tan(\frac{\pi\lambda}{2})$ and $H_{\mu\nu}(0,0) = \frac{1}{4}[\psi_1(\frac{1+\lambda}{2}) + \psi_1(\frac{1-\lambda}{2})] = \frac{\pi^2}{4}\sec^2(\frac{\pi\lambda}{2})$ (by trigamma reflection), yielding:
   $$M_{YY}(\lambda) = \left[\sec^2\!\left(\frac{\pi\lambda}{2}\right) + \tan^2\!\left(\frac{\pi\lambda}{2}\right)\right] M_{JJ}(\lambda) = \left[1 + 2\tan^2\!\left(\frac{\pi\lambda}{2}\right)\right] M_{JJ}(\lambda). \tag{43}$$

Now expand around $\lambda = 1 + \varepsilon$! Because $\Gamma(-\frac{\varepsilon}{2}) = -\frac{2}{\varepsilon}\Gamma(1-\frac{\varepsilon}{2})$ appears **squared** in the denominator of (41), $M_{JJ}(1+\varepsilon)$ vanishes to second order! Using $\Gamma(-\frac{1}{2}) = -2\sqrt{\pi}$, $\psi(-\frac{1}{2}) = 2 - \gamma_E - 2\ln 2$, $\psi(1) = -\gamma_E$, $\psi_1(-\frac{1}{2}) = \frac{\pi^2}{2} + 4$, and $\psi_1(1) = \frac{\pi^2}{6}$:
$$M_{JJ}(1 + \varepsilon) = -\frac{\varepsilon^2}{4}\left[1 - \kappa_0\,\varepsilon + \frac{1}{2}\left(\kappa_0^2 + 1 + \frac{\pi^2}{12}\right)\varepsilon^2 + O(\varepsilon^3)\right], \qquad \kappa_0 := 1 + \gamma_E - \ln 2 \approx 0.884068484342. \tag{44}$$
Multiplying by $\tan(\frac{\pi(1+\varepsilon)}{2}) = -\frac{2}{\pi\varepsilon} + \frac{\pi\varepsilon}{6} + O(\varepsilon^3)$ and $1 + 2\tan^2(\frac{\pi(1+\varepsilon)}{2}) = \frac{8}{\pi^2\varepsilon^2} - \frac{1}{3} + O(\varepsilon^2)$ (note the exact cancellation of $\frac{\pi^2}{12}$ in $M_{YY}$!):
$$M_{JY}(1 + \varepsilon) = \frac{\varepsilon}{2\pi} - \frac{\kappa_0}{2\pi}\varepsilon^2 + O(\varepsilon^3), \qquad M_{YY}(1 + \varepsilon) = -\frac{2}{\pi^2} + \frac{2\kappa_0}{\pi^2}\varepsilon - \frac{\kappa_0^2 + 1}{\pi^2}\varepsilon^2 + O(\varepsilon^3). \tag{45}$$
Reading off $M_{ab}''(1) = 2[\varepsilon^2]$ gives the **three exact universal connection constants**:
$$\boxed{C_{JJ} = -\frac{1}{2}, \qquad C_{JY} = -\frac{\kappa_0}{\pi} = \frac{\ln 2 - \gamma_E - 1}{\pi}, \qquad C_{YY} = -\frac{2(\kappa_0^2 + 1)}{\pi^2}, \qquad \kappa_0 = 1 + \gamma_E - \ln 2.} \tag{46}$$
Notice that $M_{JJ}(1) = 0$, $M_{JY}(1) = 0$, and $M_{YY}(1) = -\frac{2}{\pi^2}$ independently match the exact Lommel antiderivatives $\int_0^s u J_0^2\,du = \frac{s^2}{2}(J_0^2+J_1^2) \sim \frac{s}{\pi}$, $\int_0^s u J_0 Y_0\,du \sim 0$, and $\int_0^s u Y_0^2\,du = \frac{s^2}{2}(Y_0^2+Y_1^2) - \frac{2}{\pi^2} \sim \frac{s}{\pi} - \frac{2}{\pi^2}$.

Substituting (46) into (36) yields the **exact $O(\delta)$ universal transition-layer connection matrix**:
$$\boxed{M(\delta) = \begin{pmatrix} 1 + 2\kappa_0\,\delta & -\pi\,\delta \\ \dfrac{4}{\pi}(\kappa_0^2 + 1)\,\delta & 1 - 2\kappa_0\,\delta \end{pmatrix} + O(\delta^2), \qquad \det M(\delta) = 1 + O(\delta^2).} \tag{47}$$
In particular, for the unique bounded solution $\mathcal{J}(s)$:
$$\mathcal{J}(s) = \left(1 + 2\kappa_0\,\delta\right) A_{\rm WKB}(s)\cos\!\left(\sigma(s) - \frac{\pi}{4} + \pi\,\delta\right) + O(\delta^2). \tag{48}$$
Thus, non-exponential curvature $p \neq 1$ produces an exact $O(\delta)$ **phase shift $+\pi\delta$** and an exact $O(\delta)$ **amplitude factor $1 + 2\kappa_0\delta$** ($\approx 1 + 1.768137\,\delta$)!

### 2.5 Exact RG Reparameterization Invariance and the RG-Optimal Pivot $t_{\rm eff}^*$

A stringent consistency check on (47) is **RG reparameterization invariance**: physical observables ($\nu$, $\theta_{\rm bdd}$, $c_{\rm bdd}$, $t_{\rm kink}$) cannot depend on our arbitrary choice of expansion point $t_*$ inside the transition layer!

Shift the expansion pivot $t_* \to \tilde{t}_* = t_* + \frac{\xi_0}{\alpha}$ by an arbitrary $O(1)$ dimensionless shift $\xi_0$. Then:
- $\tilde{\alpha} = \alpha(\tilde{t}_*) = \alpha(1 + 2\delta\,\xi_0 + O(\delta^2)) \implies \sqrt{\tilde{\alpha}} = \sqrt{\alpha}(1 + \delta\,\xi_0 + O(\delta^2))$.
- In the shifted Bessel variable $\tilde{s} = e^{-\xi_0/2} e^{-\tilde{\tau}/2}$, $\tilde{\tau}^2 = 4(\ln\tilde{s} + \frac{\xi_0}{2})^2 = 4(\ln\tilde{s})^2 + 4\xi_0\ln\tilde{s} + \xi_0^2$, so each $C_{ab}$ shifts by $\Delta C_{ab} = \xi_0 M_{ab}'(1) + \frac{\xi_0^2}{4} M_{ab}(1)$. Using (44)–(45):
  $$\tilde{C}_{JJ} = C_{JJ} = -\frac{1}{2} \;\;(\text{invariant!}), \qquad \tilde{C}_{JY} = -\frac{\tilde{\kappa}_0}{\pi}, \qquad \tilde{C}_{YY} = -\frac{2(\tilde{\kappa}_0^2 + 1)}{\pi^2}, \qquad \tilde{\kappa}_0 := \kappa_0 - \frac{\xi_0}{2}. \tag{49}$$
- Consequently, the phase shift $+\pi\delta$ is manifestly invariant, and the drift amplitude prefactor $\sqrt{\tilde{\alpha}}(1 + 2\tilde{\kappa}_0\delta) = \sqrt{\alpha}(1 + \xi_0\delta)(1 + 2\kappa_0\delta - \xi_0\delta) = \sqrt{\alpha}(1 + 2\kappa_0\delta + O(\delta^2))$ is **identically invariant to $O(\delta)$**! (A direct calculation including $\tilde{u}_* = u_* + \xi_0 + \delta\xi_0^2$ likewise confirms exact $O(\delta)$ invariance of the late-time kink intercept $t_{\rm kink}$.)

**Optimal RG Scale Selection (Minimal Subtraction / BLM Scheme):** Setting $\xi_0 = 2\kappa_0$ yields $\tilde{\kappa}_0 = 0$, defining a **unique canonical RG-optimal freeze-out scale $t_{\rm eff}^*(\epsilon, p)$** via (5) with:
$$c_{\rm eff} := 2 e^{\kappa_0} = e^{1 + \gamma_E} \approx 4.84145679, \qquad s_{\rm loc}(t_{\rm eff}^*) = e^{-\kappa_0} = \frac{2}{e^{1 + \gamma_E}} \approx 0.41309880. \tag{50}$$
At $t_{\rm eff}^*$, the $O(\delta)$ amplitude counterterm vanishes identically ($\tilde{C}_{JY} = 0$), so:
$$\boxed{\mathcal{A}_{\rm RG}(\epsilon, p) := \sqrt{\frac{\alpha(t_{\rm eff}^*)}{\pi}} = \sqrt{\frac{\alpha(t_*)}{\pi}}\left(1 + 2\kappa_0\,\delta + O(\delta^2)\right), \qquad \delta_{\rm eff} := \frac{p - 1}{2\alpha(t_{\rm eff}^*)\, t_{\rm eff}^*}.} \tag{51}$$
As demonstrated numerically in Section 5, because $\alpha(t_{\rm eff}^*)$ nonlinearly resums an infinite geometric tower of $(\kappa_0\delta)^n$ corrections (the exact same phenomenon as optimal scale setting in field-theoretic RG), $\mathcal{A}_{\rm RG}$ reduces the amplitude error by **10×–400×** over naive linear $O(\delta)$ perturbation—remaining accurate to **$< 0.4\%$ even at $p = 5, \delta = 0.41$** and **$< 1\%$ all the way to the Gompertz crossover $\mathcal{Q} = 0.25$**!

### 2.6 Exact $O(\delta)$ Shift of the Last Zero of the Bounded Solution

For the bounded solution $\mathcal{J}(s) = J_0(s) + \delta J^{(1)}(s) + O(\delta^2)$, the largest positive zero in time $t_{\rm max}^{(0)}$ corresponds to the smallest positive root $s_1 = j_{0,1} + \delta s_1^{(1)} + O(\delta^2)$ of $\mathcal{J}(s) = 0$. Expanding $0 = J_0'(j_{0,1})\delta s_1^{(1)} + \delta J^{(1)}(j_{0,1})$ and using $J_0'(j_{0,1}) = -J_1(j_{0,1})$, $J_0(j_{0,1}) = 0$, and the Wronskian $J_1(j_{0,1}) Y_0(j_{0,1}) = \frac{2}{\pi j_{0,1}}$ gives:
$$s_1^{(1)} = \frac{2\pi Y_0(j_{0,1})}{J_1(j_{0,1})}\int_0^{j_{0,1}} u(\ln u)^2 J_0(u)^2\,du = \frac{4}{j_{0,1}\,J_1(j_{0,1})^2}\int_0^{j_{0,1}} u(\ln u)^2 J_0(u)^2\,du = +1.7960731288\ldots > 0. \tag{52}$$
*(Exact integral value: $\int_0^{j_{0,1}} u(\ln u)^2 J_0(u)^2\,du = 0.291024218900\ldots$, and $s_1^{(1)}/j_{0,1} = 0.7468621260\ldots$.)*

Because $s = e^{-\frac{1}{2}\alpha(t - t_*)}$, a larger $s_1$ shifts the last bounded zero **earlier** for $p > 1$ ($\delta > 0$) and **later** for $0 < p < 1$ ($\delta < 0$) relative to $t_*$:
$$t_{\rm max}^{(0)}(\epsilon, p) = t_*(\epsilon, p) - \frac{2}{\alpha}\ln j_{0,1} - \frac{2\delta}{\alpha}\,\frac{s_1^{(1)}}{j_{0,1}} + O\!\left(\frac{\delta^2}{\alpha}\right). \tag{53}$$
In terms of the remaining WKB phase $s_{\rm WKB}(t) = \sigma(s) = s - 2\delta s[(\ln s)^2 - 2\ln s + 2] + O(\delta^2)$, evaluating at $s_1 = j_{0,1} + \delta s_1^{(1)}$ yields:
$$s_{\rm WKB}\!\left(t_{\rm max}^{(0)}\right) = j_{0,1} + \left[s_1^{(1)} - 2 j_{0,1}\left((\ln j_{0,1})^2 - 2\ln j_{0,1} + 2\right)\right]\delta + O(\delta^2) = j_{0,1} - 3.08578\,\delta + O(\delta^2), \tag{54}$$
explaining the empirical negative slope $\approx -2.7\text{ to }-3.1\,\delta$ observed in `numerics/data/summary.csv`.

---

## 3. Late-Time CGO RG, Free-Particle Freeze-Out ($t \gg t_*$), and Exact No-More-Zeros Threshold

### 3.1 CGO RG Around the Free Particle $x'' = 0$

For $t \gg t_*$, $k(t) = e^{-\epsilon t^p}$ is exponentially small, so (1) is a weak perturbation of the free particle $x'' = 0$, whose general solution is $x_0(t) = a_0 + b_0 t$. Performing naive perturbation around an arbitrary renormalization pivot $\tau \gg t_*$:
$$\begin{aligned}
x(t) &= a_0 + b_0 t - \int_\tau^t (t - u)\, k(u)\,[a_0 + b_0 u]\,du + O(k^2) \\
&= a_0 + b_0 t - t\int_\tau^t k(u)[a_0 + b_0 u]\,du + \int_\tau^t u\, k(u)[a_0 + b_0 u]\,du + O(k^2).
\end{aligned} \tag{55}$$
The $O(t)$ term is secular in the free-particle basis $\{1, t\}$. Promoting $(a_0, b_0) \to (a(\tau), b(\tau))$ (the instantaneous osculating intercept $a(\tau) = x(\tau) - \tau x'(\tau)$ and velocity $b(\tau) = x'(\tau)$) and imposing the CGO RG invariance condition $\partial x / \partial\tau \big|_{t} = 0$ yields the exact osculating-parameter RG flow:
$$\frac{db}{d\tau} = -k(\tau)\left[a(\tau) + \tau\, b(\tau)\right], \qquad \frac{da}{d\tau} = +\tau\, k(\tau)\left[a(\tau) + \tau\, b(\tau)\right]. \tag{56}$$
Because $k(\tau) = e^{-\epsilon \tau^p}$ decays faster than any power of $\tau$, both $\int^\infty k(\tau)\,d\tau$ and $\int^\infty \tau\,k(\tau)\,d\tau$ converge for all $p > 0$, immediately guaranteeing that $b(\tau) \to \nu \in \mathbb{R}$ and $a(\tau) \to a_\infty \in \mathbb{R}$ as $\tau \to \infty$ (recovering Hartman's asymptotic linearity theorem).

### 3.2 Volterra Contraction Mapping: Unique 1D Bounded Subspace and Generic Drift

Define the late-time stiffness moments (exact via upper incomplete Gamma functions):
$$M_m(t) := \int_t^\infty u^m e^{-\epsilon u^p}\,du = \frac{1}{p\,\epsilon^{(m+1)/p}}\,\Gamma\!\left(\frac{m+1}{p},\, \epsilon t^p\right) = \frac{t^m e^{-\epsilon t^p}}{\alpha(t)}\left[1 - \frac{p - 1 - m}{\alpha(t)\,t} + O((\alpha t)^{-2})\right], \tag{57}$$
and the exact **Krisner–Troy / Volterra contraction kernel**:
$$K_0(t) \equiv \mathcal{I}(t) := \int_t^\infty (u - t)\, e^{-\epsilon u^p}\,du = M_1(t) - t M_0(t) = \frac{e^{-\epsilon t^p}}{\alpha(t)^2}\left[1 - \frac{3(p-1)}{\alpha(t)\,t} + O((\alpha t)^{-2})\right] \sim \frac{1}{4}\, s_{\rm loc}(t)^2. \tag{58}$$

1. **(a) Exact 1D subspace of bounded solutions ($\nu = 0$, $x(t) \to c \neq 0$):**
   Every bounded solution of (1) satisfies $\int^\infty k(u)|x(u)|\,du < \infty$, forcing $\lim_{t\to\infty} x'(t) = 0$ and a finite limit $c := \lim_{t\to\infty} x(t)$, hence the exact Volterra integral equation:
   $$x_{\rm bdd}(t) = c + (T_0 x_{\rm bdd})(t), \qquad (T_0 f)(t) := -\int_t^\infty (u - t)\, k(u)\, f(u)\,du. \tag{59}$$
   On the Banach space $C_b([t_0, \infty))$ with sup norm, $\|T_0\|_\infty \le K_0(t_0)$. At $t_0 = t_*$ ($s_{\rm loc} = 1$), $K_0(t_*) \approx \frac{1}{4} < 1$, so $T_0$ is a **strict contraction** for all $t_0 \ge t_*$ (indeed for all $t_0 > t^*_{\rm KT}$ where $K_0(t_0) < 1$)! By Banach's fixed-point theorem:
   - For each $c \in \mathbb{R}$, (59) has a **unique** solution given by the uniformly convergent Neumann series $x_{\rm bdd}(t) = c\sum_{n=0}^\infty T_0^n[1](t)$.
   - Setting $c = 0$ gives $x_{\rm bdd} \equiv 0$, proving **no nontrivial solution decays to zero as $t \to \infty$**.
   - Thus the bounded solutions form an exact **1-dimensional subspace**, with late-time super-exponential approach to equilibrium:
     $$x_{\rm bdd}(t) = c\left[1 - \frac{e^{-\epsilon t^p}}{\alpha(t)^2}\left(1 - \frac{3(p-1)}{\alpha(t)\,t} + O((\alpha t)^{-2})\right) + O\!\left(s_{\rm loc}(t)^4\right)\right], \qquad x_{\rm bdd}'(t) = c\,\frac{e^{-\epsilon t^p}}{\alpha(t)}\left[1 + O\!\left(\frac{1}{\alpha t}\right)\right]. \tag{60}$$
     At $p = 1$, $\frac{e^{-\epsilon t}}{\epsilon^2} = \frac{s^2}{4}$, matching $J_0(s) = 1 - \frac{s^2}{4} + \frac{s^4}{64} - \cdots$ term by term!

2. **(b) Generic linearly drifting solutions ($\nu \neq 0$, $|x(t)| \to \infty$):**
   Every solution linearly independent of $x_{\rm bdd}$ satisfies $x(t) = \nu t + a_\infty - \int_t^\infty (u-t) k(u) x(u)\,du$ with $\nu = \lim_{t\to\infty} x'(t) \neq 0$ and finite intercept $a_\infty = \lim_{t\to\infty}(x(t) - \nu t)$:
   $$x'(t) = \nu + \frac{\nu t + a_\infty}{\alpha(t)} e^{-\epsilon t^p}\left[1 + O\!\left(\frac{1}{\alpha t}\right)\right], \qquad x(t) = \nu t + a_\infty - \frac{\nu t + a_\infty}{\alpha(t)^2} e^{-\epsilon t^p}\left[1 + O\!\left(\frac{1}{\alpha t}\right)\right]. \tag{61}$$
   **Exact Global Wronskian Theorem:** Normalize the unique bounded solution by $\lim_{t\to\infty} x_{\rm bdd}(t) = 1$. Evaluating the constant Wronskian $W[x_{\rm bdd}, x](t) = x_{\rm bdd}(t) x'(t) - x_{\rm bdd}'(t) x(t)$ at $t = 0$ and $t \to \infty$ (where $x_{\rm bdd}'(t) x(t) = O(t e^{-\epsilon t^p}/\alpha) \to 0$) yields the **exact identity** for all $\epsilon > 0, p > 0$:
   $$\boxed{\nu(\epsilon, p; x_0, v_0) = W[x_{\rm bdd}, x] = x_{\rm bdd}(0)\, v_0 - x_{\rm bdd}'(0)\, x_0.} \tag{62}$$
   In particular, for the canonical basis solutions $x_c(0)=1, x_c'(0)=0$ and $x_s(0)=0, x_s'(0)=1$: $\nu_c = -x_{\rm bdd}'(0)$ and $\nu_s = +x_{\rm bdd}(0)$ identically!

### 3.3 Exact Sharp No-More-Zeros Threshold vs. Krisner & Troy's Theorem 1.4

Suppose a nontrivial solution $x(t)$ has a zero at $t = \bar{t}$ with $x'(\bar{t}) > 0$ (without loss of generality $x'(\bar{t}) = 1$).

- **Elementary Rigorous Sufficient Condition (recovering Krisner & Troy Thm. 1.4):**
  On any maximal interval $(\bar{t}, t_1)$ where $x(t) > 0$, we have $x''(t) = -k(t) x(t) < 0$, so $x$ is strictly concave and lies strictly below its tangent line: $0 < x(t) < t - \bar{t}$. Integrating $x''$ from $\bar{t}$ to $t_1$ gives:
  $$x'(t_1) = 1 - \int_{\bar{t}}^{t_1} k(u) x(u)\,du > 1 - \int_{\bar{t}}^\infty (u - \bar{t}) k(u)\,du = 1 - K_0(\bar{t}). \tag{63}$$
  Hence whenever $K_0(\bar{t}) = \mathcal{I}(\bar{t}) \le 1$ — i.e., **$\bar{t} \ge t^*_{\rm KT}(\epsilon, p)$** — we have $x'(t) > 1 - \mathcal{I}(\bar{t}) \ge 0$ for all $t > \bar{t}$, so $x(t)$ is strictly increasing, drifts linearly with $\nu \ge (1 - \mathcal{I}(\bar{t}))|x'(\bar{t})|$, and has **no further zeros**!

- **Exact Necessary-and-Sufficient Sharp Threshold (Sturm Separation Theorem):**
  Let $t_{\rm max}^{(0)}(\epsilon, p)$ be the **largest positive zero of the unique bounded solution $x_{\rm bdd}(t)$** (normalized by $x_{\rm bdd}(\infty) = 1$). Evaluating the Wronskian $W[x_{\rm bdd}, x]$ at $t = \bar{t}$ and $t \to \infty$ gives the **exact slope identity**:
  $$\boxed{\nu = \lim_{t\to\infty} x'(t) = x_{\rm bdd}(\bar{t})\, x'(\bar{t}) \qquad \text{(exact for all } \epsilon > 0, p > 0\text{!)}.} \tag{64}$$
  *Proof of sharpness:*
  - If $\bar{t} > t_{\rm max}^{(0)}$, then $x_{\rm bdd}(t) > 0$ for all $t \ge \bar{t}$. By Sturm separation, $x(t)$ cannot vanish again on $(\bar{t}, \infty)$ (otherwise $x_{\rm bdd}$ would vanish between the two zeros). Hence $x(t) > 0$, $x''(t) < 0$, and $x'(t)$ decreases strictly toward its positive limit $\nu = x_{\rm bdd}(\bar{t}) x'(\bar{t}) > 0$, so $x'(t) > x_{\rm bdd}(\bar{t}) x'(\bar{t}) > 0$ for **all** $t > \bar{t}$!
  - Conversely, if $\bar{t} < t_{\rm max}^{(0)}$ (even infinitesimally below $t_{\rm max}^{(0)}$!), $x_{\rm bdd}(\bar{t})$ turns negative, so $\nu = x_{\rm bdd}(\bar{t}) x'(\bar{t}) < 0$: the velocity $x'(t)$ **must** reverse sign and $x(t)$ **must** have another zero in $(\bar{t}, \infty)$!
  - Corollary: Every nontrivial solution has **at most one zero** in $[t_{\rm max}^{(0)}, \infty)$ (a late zero $\bar{t} \gg t_*$ occurs precisely when initial data is tuned close to $\theta_{\rm bdd}$ so $c_J$ and $c_Y$ share the same sign, creating an isolated linear-drift crossing at $t_{\rm kink} \approx -a_\infty/\nu$).

- **Exact $O(\delta/\alpha)$ Gap Between $t^*_{\rm KT}$ and $t_{\rm max}^{(0)}$:**
  Expanding $K_0(t) = \frac{1}{4}\int_\tau^\infty (v - \tau) e^{-v - \delta v^2}\,dv = \frac{s^2}{4}[1 - \delta(\tau^2 + 4\tau + 6) + O(\delta^2)]$ and solving $K_0 = 1$ around $s = 2$ ($\tau = -2\ln 2$) gives:
  $$s(t^*_{\rm KT}) = 2\left[1 + c_{\rm KT}\,\delta + O(\delta^2)\right], \qquad c_{\rm KT} := 2(\ln 2)^2 - 4\ln 2 + 3 \approx 1.18831731. \tag{65}$$
  Comparing (65) with (52)–(53) yields the exact universal ordering $t_{\rm max}^{(0)} < t^*_{\rm KT} < t_*$, with gap:
  $$\alpha\left(t^*_{\rm KT} - t_{\rm max}^{(0)}\right) = 2\ln\!\left(\frac{j_{0,1}}{2}\right) + 2\left(\frac{s_1^{(1)}}{j_{0,1}} - c_{\rm KT}\right)\delta + O(\delta^2) = 0.368660 - 0.882910\,\delta + O(\delta^2). \tag{66}$$
  Thus Krisner & Troy's integral threshold $t^*_{\rm KT}$ lies within **$0.37$ transition-layer widths** of the absolute theoretical Sturm limit $t_{\rm max}^{(0)}$ for all $p > 0$!

---

## 4. Global Matching ($t = 0 \to \infty$) and Distinguished Extreme-$p$ Regimes

### 4.1 Complete Global Matching in the Adiabatic Bessel Regime ($\mathcal{Q} \ll 1$)

In the outer oscillatory regime ($t_{\rm init} \ll t \ll t_*$), the leading WKB/CGO-RG solution (`analysis/oscillatory_rg.md`) is:
$$x_{\rm WKB}(t) = R_{\rm out}\,\omega(t)^{-1/2}\cos\!\left(\Phi(t) - \varphi_{\rm out}\right), \qquad \Phi(t) = \int_0^t e^{-\frac{1}{2}\epsilon u^p}\,du, \tag{67}$$
with exact total oscillatory phase:
$$\Phi_\infty(\epsilon, p) := \int_0^\infty e^{-\frac{1}{2}\epsilon u^p}\,du = \left(\frac{2}{\epsilon}\right)^{1/p}\Gamma\!\left(1 + \frac{1}{p}\right). \tag{68}$$
In the overlap region ($1 \ll s \ll e^{1/\sqrt{|\delta|}}$), we have $\Phi(t) = \Phi_\infty - \sigma(s) + O(\delta^2)$ by (34) and $\omega(t)^{-1/2} = \sqrt{\frac{\pi}{\alpha}}\, A_{\rm WKB}(s)(1 + O(\delta^2))$. Moreover, as established in `analysis/oscillatory_rg.md` (Eqs. (60)–(63) & (69)), the outer second-order WKB/RG phase correction satisfies $\Phi_2^{\rm ren}(t) = +\frac{1}{8 s_{\rm loc}(t)}[1 + 4\delta + \cdots]$ in the overlap region (matching the Bessel Hankel expansion $\cos(s - \frac{\pi}{4} - \frac{1}{8s})$ identically!), while its lower-endpoint / global contribution is algebraically small in $\epsilon$ ($O(\epsilon^{1/p})$ for $p > 1$, $O(\epsilon)$ for $0 < p < 1$, plus $O(\epsilon^n \ln(1/\epsilon))$ resonances at reciprocal $p = 1/n$, e.g., $-\frac{1}{64}\epsilon^2\ln(1/\epsilon)$ at $p = 1/2$). In contrast, the transition-layer curvature shift is **logarithmically small**, $O(\delta) = O(1/\ln(1/\epsilon))$, and is therefore strictly dominant for all fixed $p \neq 1$ as $\epsilon \to 0^+$!

Defining $\Psi := \Phi_\infty - \varphi_{\rm out} - \frac{\pi}{4}$ and inverting $M(\delta)$ from (47) matches $x_{\rm WKB}(t)$ directly onto $x_{\rm inner}(s) = c_J\mathcal{J}(s) + c_Y\mathcal{Y}(s)$:
$$c_J = R_{\rm out}\sqrt{\frac{\pi}{\alpha}}\left[(1 - 2\kappa_0\delta)\cos\Psi - \frac{4}{\pi}(\kappa_0^2 + 1)\delta\sin\Psi + O(\delta^2)\right], \tag{69a}$$

$$c_Y = R_{\rm out}\sqrt{\frac{\pi}{\alpha}}\left(1 + 2\kappa_0\delta\right)\sin\!\left(\Psi + \pi\delta\right) + O(\delta^2). \tag{69b}$$

From (69a)–(69b), $\mathcal{J}(0^+) = 1$, and $\mathcal{Y}(s(t)) = -\frac{\alpha}{\pi}(t - t_*) + \frac{2}{\pi}(\gamma_E - \ln 2) + o(1)$, we obtain the **complete global closed-form observables**:

1. **(i) Asymptotic drift velocity $\nu(\epsilon, p; x_0, v_0) = \lim_{t\to\infty} x'(t) = -\frac{\alpha}{\pi} c_Y$:**
   $$\boxed{\begin{aligned}
   \nu &= -\sqrt{\frac{\alpha}{\pi}}\, R_{\rm out}\left(1 + 2\kappa_0\,\delta\right)\sin\!\left(\Phi_\infty - \varphi_{\rm out} - \frac{\pi}{4} + \pi\,\delta\right) + O(\delta^2) \\
   &= -\sqrt{\frac{\alpha(t_{\rm eff}^*)}{\pi}}\, R_{\rm out}\sin\!\left(\Phi_\infty - \varphi_{\rm out} - \frac{\pi}{4} + \pi\,\delta_{\rm eff}\right) + O(\delta_{\rm eff}^2),
   \end{aligned}} \tag{70}$$
   with $t_{\rm eff}^*$ defined by (50), and for $p > 1$, $(R_{\rm out}, \varphi_{\rm out}) = (R, \varphi_0) + O(\epsilon^{1/p})$. For $p = 1$, $\alpha = \epsilon, \delta = 0, \Phi_\infty = 2/\epsilon$, reducing identically to $\nu = \sqrt{\frac{\epsilon}{\pi}}[-x_0\sin(\frac{2}{\epsilon}-\frac{\pi}{4}) + v_0\cos(\frac{2}{\epsilon}-\frac{\pi}{4})]$.

2. **(ii) Critical bounded-solution initial angle $\theta_{\rm bdd}(\epsilon, p) = \arctan(v_0/x_0)$ ($\nu = 0$) and equilibrium amplitude $c_{\rm bdd}$:**
   $$\boxed{\theta_{\rm bdd}(\epsilon, p) \equiv \Phi_\infty(\epsilon, p) - \frac{\pi}{4} + \pi\,\delta + \Delta\theta_{\rm init}(\epsilon, p) + O(\delta^2) \pmod{\pi},} \tag{71}$$
   (or RG-improved with $\delta_{\rm eff}$), where $\Delta\theta_{\rm init}$ is the $O(\epsilon)$ initial-layer shift (vanishing to $O(\epsilon^{1/p})$ for $p > 1$, equal to $+\frac{\epsilon}{16} + \frac{\epsilon}{8}\sin\frac{4}{\epsilon}$ at $p=1$, and derived explicitly in Sec. 4.2 for $0 < p < 1$). On the bounded subspace (normalized to $R = 1$), the finite equilibrium limit is:
   $$|c_{\rm bdd}| = \sqrt{\frac{\pi}{\alpha}}\left(1 - 2\kappa_0\,\delta + O(\delta^2)\right) = \sqrt{\frac{\pi}{\alpha(t_{\rm eff}^*)}}\left(1 + O(\delta_{\rm eff}^2)\right). \tag{72}$$

3. **(iii) Total number of strictly positive zeros $N(\epsilon, p; \varphi_0)$:**
   Introduce the strictly increasing Prüfer angle $\tilde{\Theta}(t)$ defined by $\tan\tilde{\Theta}(t) = -x'(t)/x(t)$, satisfying $\tilde{\Theta}'(t) = k(t)\cos^2\tilde{\Theta} + \sin^2\tilde{\Theta} > 0$, $\tilde{\Theta}(0) = -\varphi_0 \in [-\frac{\pi}{2}, \frac{\pi}{2})$, and $\tilde{\Theta}(\infty) = m\pi^-$ (since $-x'/x \to 0^-$ for both drifting and bounded solutions). Tracking the jump by $+1$ whenever $\Psi + \pi\delta$ crosses $m\pi$ from below (where $c_J$ and $\nu = -\frac{\alpha}{\pi} c_Y$ acquire opposite signs, generating one extra late linear-drift zero at $t_{\rm kink} = t_* + \frac{2}{\alpha}(\gamma_E - \ln 2) + \frac{\pi}{\alpha}\frac{c_J}{c_Y}$) yields the **exact universal integer zero-count formula** (valid across **all** regimes, including sharp quench!):
   $$\boxed{N(\epsilon, p; \varphi_0) = \left\lceil \frac{\Theta_{\rm bdd}^{\rm unwrap}(\epsilon, p) - \varphi_0}{\pi} \right\rceil, \qquad \varphi_0 \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right],} \tag{73}$$
   where $\Theta_{\rm bdd}^{\rm unwrap}(\epsilon, p) = \Phi_\infty(\epsilon, p) - \frac{\pi}{4} + \pi\delta_{\rm eff} + O(\delta^2)$ in the Bessel regime (and $t_c(1 - \gamma_E/p) + O(p^{-2})$ in the sudden-quench regime). In particular, for the canonical basis solutions:
   $$N_c(\epsilon, p) = \left\lceil \frac{\Phi_\infty - \frac{\pi}{4} + \pi\delta_{\rm eff}}{\pi} \right\rceil, \qquad N_s(\epsilon, p) = N_{\rm bdd}(\epsilon, p) = \left\lceil \frac{\Phi_\infty - \frac{3\pi}{4} + \pi\delta_{\rm eff}}{\pi} \right\rceil, \tag{74}$$
   where $N_s(\epsilon, p) \equiv N_{\rm bdd}(\epsilon, p)$ is an **exact topological identity** for all $\epsilon > 0, p > 0$ (by Sturm separation on $(0, \infty)$ combined with $\nu_s = x_{\rm bdd}(0)$), and $N_c - N_s \in \{0, 1\}$. (Off-by-one discrepancies in (73)–(74) can occur only inside an $O(\delta^2)$ window around the step discontinuities $\Theta_{\rm bdd}^{\rm unwrap} - \varphi_0 \in \pi\mathbb{Z}$.)

### 4.2 Extreme-$p$ Regime I: Ultra-Slow Stretched Exponential ($p \to 0^+$) and Initial-Layer Matching ($0 < p < 1$)

In the $0 < p < 1$ stretched-exponential regime, two dramatic phenomena emerge:

1. **Initial-layer $O(\epsilon)$ matching jump at $t = O(1)$:**
   Because $k'(t) = -\epsilon p t^{p-1} e^{-\epsilon t^p}$ diverges at $t \to 0^+$, naive perturbation $x_1'' + x_1 = t^p \cos(t - \varphi_0)$ on $0 \le t \ll \epsilon^{-1/p}$ generates Fresnel/Gamma oscillatory integrals with finite $t \to \infty$ limits (evaluated by rotating the contour $u = iv/2$):
   $$\int_0^\infty u^p e^{2iu}\,du = \frac{\Gamma(p+1)}{2^{p+1}}\,e^{i\frac{\pi}{2}(p+1)} = \frac{\Gamma(p+1)}{2^{p+1}}\left(-\sin\frac{\pi p}{2} + i\cos\frac{\pi p}{2}\right). \tag{75}$$
   Matching $x_0 + \epsilon x_1$ to the outer WKB solution (67) across $1 \ll t \ll \epsilon^{-1/p}$ shows that the initial layer $t = O(1)$ imprints an exact $O(\epsilon)$ shift between $(R, \varphi_0)$ at $t=0$ and the outer adiabatic plateau parameters $(R_{\rm out}, \varphi_{\rm out})$:
   $$\frac{R_{\rm out}}{R} = 1 - \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\cos\!\left(2\varphi_0 - \frac{\pi p}{2}\right) + O(\epsilon^2), \qquad \varphi_{\rm out} - \varphi_0 = +\epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\sin\!\left(2\varphi_0 - \frac{\pi p}{2}\right) + O(\epsilon^2). \tag{76}$$
   Consequently, the adiabatic invariant $I(t) = \frac{1}{2}(\omega x^2 + x'^2/\omega)$ jumps from $\frac{1}{2}$ at $t=0$ to $I_{\rm plateau} = \frac{1}{2} - \epsilon\frac{\Gamma(p+1)}{2^{p+2}}\cos(2\varphi_0 - \frac{\pi p}{2})$ (giving $\Delta I_{c, s} = \mp \epsilon\frac{\Gamma(p+1)\cos(\pi p/2)}{2^{p+2}}$, matching `numerics/data/summary.csv` to 5 digits!). Combining (76) with the RG-Bessel matching (70)–(71) yields:
   $$\theta_{\rm bdd} \equiv \phi_{\rm out} - \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\sin\!\left(2\phi_{\rm out} - \frac{\pi p}{2}\right), \qquad \mathcal{A} = \sqrt{\frac{\alpha(t_{\rm eff}^*)}{\pi}}\left[1 + \epsilon\,\frac{\Gamma(p+1)}{2^{p+2}}\cos\!\left(2\phi_{\rm out} - \frac{\pi p}{2}\right)\right], \tag{77}$$
   where $\phi_{\rm out} = \Phi_\infty - \frac{\pi}{4} + \pi\delta_{\rm eff}$. Notice that (76)–(77) agree identically with the exact $SU(1,1)$ initial-layer scattering matrix of `analysis/oscillatory_rg.md` (with $\kappa_p = \Gamma(p+1)/2^{p+2}$ and $\theta_0 = -\varphi_0$) and with the empirical $O(\epsilon)$ plateau jump in `numerics/data/summary.csv`. Note a crucial asymptotic hierarchy for very small $p$ (e.g., $p = 0.25$ with modest $\epsilon \sim 0.1$): while $\mu = \epsilon^{1/p} \ll 1$, $\epsilon$ itself can exceed $|\delta|$, making the $O(\epsilon)$ initial-layer modulation (77) directly visible in late-time drift amplitudes!

2. **Explosion of scales & improved Bessel universality as $p \to 0^+$:**
   For $p \to 0^+$ (at fixed small $\epsilon$), the existence condition (11) is automatically satisfied ($\epsilon_{\rm crit}(p) \sim \frac{2}{pe} \to \infty$), while all macroscopic scales diverge super-exponentially in $1/p$:
   - Total phase and zero count (by Stirling's formula):
     $$\Phi_\infty(\epsilon, p) = \left(\frac{2}{\epsilon}\right)^{1/p}\Gamma\!\left(1 + \frac{1}{p}\right) \sim \sqrt{\frac{2\pi}{p}}\left(\frac{2}{p e\,\epsilon}\right)^{1/p}, \qquad N \sim \frac{\Phi_\infty}{\pi}. \tag{78}$$
   - From the exact $v_*$-equation (15), $v_* - (1-p)\ln v_* = \ln\frac{2}{p\epsilon} \implies v_* \sim \ln\frac{2}{p\epsilon} + \ln\ln\frac{2}{p\epsilon} \to \infty$, so:
     $$t_* = \left(\frac{2 v_*}{p\epsilon}\right)^{1/p} \gg \Delta t = \frac{t_*}{2 v_*} \gg t_{\rm phase} = \left(\frac{2}{p\epsilon}\right)^{1/p} \gg t_{\rm age} = \epsilon^{-1/p}. \tag{79}$$
   - Remarkably, the Bessel non-universality parameter **vanishes as $p \to 0^+$ even at fixed $\epsilon$**:
     $$\delta = -\frac{1 - p}{4 v_*} \sim -\frac{1}{4\ln(2/(p\epsilon))} \to 0^- \qquad (p \to 0^+). \tag{80}$$
     Thus the universal Bessel transition layer becomes **progressively more exact** in the stretched-exponential limit $p \to 0^+$!

### 4.3 Extreme-$p$ Regime II: Sharp-Quench Cliff Limit ($p \to \infty$) and the Universal Gompertz Crossover

As $p$ increases at small $\epsilon$, the stiffness $k(t) = e^{-(t/t_c)^p}$ ($t_c := \epsilon^{-1/p}$) steepens into a sharp cliff of width $\Delta t_{\rm cliff} := t_c / p$ centered at $t_c$, approaching the instantaneous Heaviside switch-off $H(t_c - t)$ as $p \to \infty$.

**Exact Bessel-to-Quench Crossover Scale:**
Define the dimensionless **quench sharpness parameter** $\mathcal{Q}$ (and its inverse, the cliff width in units of $1/\omega(0) = 1$, denoted $\kappa := \Delta t_{\rm cliff} = \frac{1}{2\mathcal{Q}}$):
$$\mathcal{Q}(\epsilon, p) := \frac{p\,\epsilon^{1/p}}{2} = \frac{p}{2 t_c} = \frac{1}{2\kappa} = \frac{p}{2}\exp\!\left(-\frac{\ln(1/\epsilon)}{p}\right). \tag{81}$$
In the large-$p$ balance equation (6), $u_*^{1 - 1/p} e^{u_*/2} = \mathcal{Q}^{-1}$, so the condition $u_* \gg 1$ (equivalently $\delta \approx \frac{1}{2 u_*} \ll 1$, equivalently $\Delta t_{\rm cliff} \gg 1$) breaks down precisely when $\mathcal{Q} = O(1)$! Solving $\mathcal{Q} = 1$ gives the **exact crossover exponent** via Lambert $W_0$:
$$\boxed{p_{\rm quench}(\epsilon) = \frac{\ln(1/\epsilon)}{W_0\!\left(\frac{1}{2}\ln(1/\epsilon)\right)} \sim \frac{\ln(1/\epsilon)}{\ln\ln(1/\epsilon)} \qquad (\epsilon \to 0^+).} \tag{82}$$
*(Notice that $p_{\rm quench}(\epsilon)$ is strictly smaller than $\ln(1/\epsilon)$ by a $\ln\ln(1/\epsilon)$ factor! For $\epsilon = 10^{-4}$, $\ln(1/\epsilon) = 9.210$ while $p_{\rm quench} = 7.195$; for $\epsilon = 10^{-12}$, $\ln(1/\epsilon) = 27.63$ while $p_{\rm quench} = 14.132$.)*

**Exact Universal Gompertz Double-Exponential Crossover ODE:**
Set $t = t_c + \frac{t_c}{p}\xi = t_c + \frac{\xi}{2\mathcal{Q}} = t_c + \kappa\xi$ and take $p \to \infty$ with $\mathcal{Q} = O(1)$ fixed. Since $(1 + \xi/p)^p \to e^\xi$, the aging-spring ODE (1) collapses **universally** onto the 1-parameter **Gompertz double-exponential oscillator**:
$$\boxed{\frac{d^2 x}{d\xi^2} + \frac{1}{4\mathcal{Q}^2}\exp\!\left(-e^\xi\right) x = 0 \qquad \Longleftrightarrow \qquad \frac{d^2 x}{d\xi^2} + \kappa^2\exp\!\left(-e^\xi\right) x = 0, \qquad -\infty < \xi < +\infty.} \tag{83}$$
Let $x_{\rm G, bdd}(\xi; \mathcal{Q})$ be the unique bounded solution of (83) normalized by $x_{\rm G, bdd}(+\infty) = 1$. As $\xi \to -\infty$, $e^{-e^\xi} \to 1$, so it approaches a pure harmonic wave defining the two universal Gompertz connection functions $\mathcal{A}_{\rm G}(\mathcal{Q})$ and $\phi_{\rm G}(\mathcal{Q})$:
$$x_{\rm G, bdd}(\xi; \mathcal{Q}) \sim \mathcal{A}_{\rm G}(\mathcal{Q})\cos\!\left(\frac{\xi}{2\mathcal{Q}} - \phi_{\rm G}(\mathcal{Q})\right) \qquad (\xi \to -\infty), \tag{84}$$
which determine the global bounded angle $\theta_{\rm bdd} \equiv t_c + \phi_{\rm G}(\mathcal{Q}) \pmod{\pi}$ and drift velocity $\nu = -\mathcal{A}_{\rm G}(\mathcal{Q})\, R \sin(\theta_{\rm bdd} - \varphi_0)$ across the entire crossover! Both asymptotic limits of (83) are exact:

1. **Adiabatic Bessel limit ($\mathcal{Q} \to 0^+$, $\kappa \gg 1$, i.e., $1 \ll p \ll p_{\rm quench}$):**
   Using $\int_\xi^\infty e^{-\frac{1}{2}e^y}\,dy = E_1(\frac{1}{2}e^\xi) = -\xi + \ln 2 - \gamma_E + O(e^\xi)$ and our RG-optimal Bessel pivot $u_{\rm eff} = 2 W_0\!\left(\frac{e^{\kappa_0}}{2\mathcal{Q}}\right)$:
   $$\mathcal{A}_{\rm G}(\mathcal{Q}) = \sqrt{\frac{2\mathcal{Q}\,u_{\rm eff}}{\pi}}\left(1 + O(u_{\rm eff}^{-2})\right), \qquad \phi_{\rm G}(\mathcal{Q}) = \frac{\ln 2 - \gamma_E}{2\mathcal{Q}} - \frac{\pi}{4} + \frac{\pi}{2 u_{\rm eff}} + O(u_{\rm eff}^{-2}). \tag{85}$$
   Notice that $t_c + \frac{\ln 2 - \gamma_E}{2\mathcal{Q}} = t_c(1 + \frac{\ln 2 - \gamma_E}{p}) = \Phi_\infty(\epsilon, p) + O(t_c/p^2)$, recovering the full Bessel-layer matching with its $-\frac{\pi}{4}$ Maslov phase shift!

2. **Sudden-quench cliff limit ($\mathcal{Q} \to \infty$, $\kappa \ll 1$, i.e., $p \gg p_{\rm quench}$):**
   Let $\eta := \frac{1}{4\mathcal{Q}^2} = \kappa^2 \ll 1$. Iterating the exact Volterra equation $x_{\rm G, bdd}(\xi) = 1 - \eta\int_\xi^\infty (y - \xi) e^{-e^y}\,dy + O(\eta^2)$ and evaluating $I_1(\xi) = \int_{e^\xi}^\infty \ln(v/e^\xi)\frac{e^{-v}}{v}\,dv$ as $\xi \to -\infty$ via the Laurent expansion $\Gamma(s) = \frac{1}{s} - \gamma_E + \frac{1}{2}(\gamma_E^2 + \frac{\pi^2}{6})s + O(s^2)$ yields the exact identity:
   $$I_1(\xi) = \frac{1}{2}\left(\xi + \gamma_E\right)^2 + \frac{\pi^2}{12} + O(e^\xi) \qquad (\xi \to -\infty). \tag{86}$$
   Hence $x_{\rm G, bdd}(\xi) = 1 - \frac{\pi^2}{12}\eta - \frac{\eta}{2}(\xi + \gamma_E)^2 + O(\eta^2) = (1 - \frac{\pi^2}{12}\eta)\cos(\sqrt{\eta}(\xi + \gamma_E)) + O(\eta^2)$, giving the **exact sudden-quench asymptotics**:
   $$\boxed{\mathcal{A}_{\rm G}(\mathcal{Q}) = 1 - \frac{\pi^2}{48\,\mathcal{Q}^2} + O(\mathcal{Q}^{-4}) = 1 - \frac{\pi^2}{12}\,\kappa^2 + O(\kappa^4), \qquad \phi_{\rm G}(\mathcal{Q}) = -\frac{\gamma_E}{2\mathcal{Q}} + O(\mathcal{Q}^{-3}) = -\gamma_E\,\kappa + O(\kappa^3).} \tag{87}$$
   Thus, for $p \gg p_{\rm quench}(\epsilon)$:
   - The effective instantaneous switch-off time is shifted earlier by $-\gamma_E \Delta t_{\rm cliff}$:
     $$t_{\rm eff} = \int_0^\infty e^{-\epsilon t^p}\,dt = t_c\,\Gamma\!\left(1 + \frac{1}{p}\right) = t_c\left(1 - \frac{\gamma_E}{p} + O(p^{-2})\right), \tag{88}$$
   - The bounded initial angle has **no $-\frac{\pi}{4}$ Maslov phase shift**: $\theta_{\rm bdd} \equiv t_{\rm eff} + O(t_c^3/p^3) \pmod{\pi}$,
   - The drift velocity approaches pure free-release kinematics with exact quadratic finite-width suppression:
     $$\nu = -\left(1 - \frac{\pi^2 t_c^2}{12 p^2} + O(\kappa^4)\right) R\sin\!\left(t_{\rm eff} - \varphi_0\right), \qquad N = \left\lceil \frac{t_{\rm eff} - \varphi_0}{\pi} \right\rceil. \tag{89}$$
   - At the exact crossover $\mathcal{Q} = \frac{1}{2}$ ($\kappa = 1$, i.e., $\ln(1/\epsilon) = p\ln p$), direct integration of (83) gives the universal crossover constants $\mathcal{A}_{\rm G}(\frac{1}{2}) = 0.764760$ and $\phi_{\rm G}(\frac{1}{2}) = -0.227112$ (matching the $p=10, 20, 50$ numerical collapse $0.756 \to 0.761 \to 0.763$ in `numerics/data/summary.csv`).

---

## 5. Symbolic and High-Precision Numerical Verification (`scripts/transition_check.py`)

Every analytical formula above is verified by an automated 8-part test suite in `scripts/transition_check.py` (all tests pass with exit code `0`, Wronskian errors $\le 10^{-13}$, and automated topological parity checks on $N_c, N_s, N_{\rm bdd}$):

1. **Test 1 — Mellin Constants $C_{JJ}, C_{JY}, C_{YY}$ & Last-Zero Shift $s_1^{(1)}$:**
   SymPy symbolic differentiation of (41)–(43) matches (46) identically; direct quadrature of (30) up to $S = 80$ (subtracting the exact secular, oscillatory, and $-\frac{(\ln S)^2 + 2\ln S + 2}{8\pi S}$ tail terms) matches all three constants to $< 9 \times 10^{-6}$:
   - $C_{JJ} = -0.500000000000$ (quad: $-0.50000680$),
   - $C_{JY} = -0.281407738629$ (quad: $-0.28139931$),
   - $C_{YY} = -0.361022998006$ (quad: $-0.36101808$),
   - $s_1^{(1)} = +1.796073128754$.
2. **Test 2 — Exact $p = 1$ Bessel Benchmark:** Matches exact $-J_1(2/\epsilon), J_0(2/\epsilon)$ and $t_{\rm max}^{(0)} = \frac{2}{\epsilon}\ln\frac{2}{\epsilon j_{0,1}}$ to $\le 10^{-13}$ (velocity) and $\le 1.4 \times 10^{-11}$ (last zero).
3. **Test 3 — $O(\delta)$ Scaling & RG-Optimal Scale $t_{\rm eff}^*$ Across $p \in \{0.5, 0.75, 1.5, 2, 3, 5\}$:**
   - Leading Bessel vs. Linear $O(\delta)$ vs. RG-optimal $t_{\rm eff}^*$ (selected representative rows):

   | $p$ | $\epsilon$ | $\delta$ | $\lvert\Delta\theta\rvert_0$ | $\lvert\Delta\theta\rvert_1$ | $\lvert\Delta\theta\rvert_{\rm RG}$ | $\lvert\Delta \mathcal{A}/\mathcal{A}\rvert_0$ | $\lvert\Delta \mathcal{A}/\mathcal{A}\rvert_1$ | $\lvert\Delta \mathcal{A}/\mathcal{A}\rvert_{\rm RG}$ | $N_c$ (num/pred) | $N_s$ (num/pred) |
   | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
   | `0.5` | `2.5e-2` | `-0.0209` | `6.64e-2` | `5.95e-4` | `5.50e-3` | `3.43e-2` | `2.82e-3` | `3.82e-3` (`3.2e-5` w/ init) | `4075/4075` | `4074/4074` |
   | `0.75` | `5.0e-3` | `-0.0093` | `2.78e-2` | `1.25e-3` | `1.43e-3` | `1.66e-2` | `2.63e-4` | `6.09e-4` (`6.3e-5` w/ init) | `1117/1117` | `1117/1117` |
   | `1.5` | `1.0e-4` | `+0.0148` | `4.03e-2` | `6.22e-3` | `1.83e-4` | `2.31e-2` | `2.99e-3` | `2.73e-4` | `212/212` | `211/211` |
   | `2.0` | `1.0e-6` | `+0.0220` | `5.82e-2` | `1.08e-2` | `2.13e-3` | `3.36e-2` | `5.03e-3` | `4.79e-4` | `399/399` | `399/399` |
   | `3.0` | `1.0e-6` | `+0.0555` | `1.28e-1` | `4.62e-2` | `1.18e-2` | `7.43e-2` | `2.17e-2` | `1.52e-3` | `36/36` | `36/36` |
   | `5.0` | `1.0e-3` | `+0.4109` | `4.16e-1` | `8.75e-1` | `2.91e-1` | `2.72e-1` | `2.63e-1` | **`6.04e-4`** | `2/2` | `1/1` |

4. **Test 4 — Direct Inner-Layer ODE Matrix $M(\delta)$:** Direct integration of $x_{\tau\tau} + \frac{1}{4} e^{-\tau - \delta\tau^2} x = 0$ at $\delta = \pm 10^{-4}$ yields $(M_{11}-1)/\delta = +1.770$ (exact $+1.7681$), $M_{12}/\delta = -3.139$ (exact $-3.1416$), $M_{21}/\delta = +2.266$ (exact $+2.2684$), $(M_{22}-1)/\delta = -1.771$ (exact $-1.7681$). Second-order extraction around $\delta = \pm 2\times 10^{-3}$ additionally confirms $O(\delta^2)$ residuals with coefficients $a_2 \approx -14.1$ and $b_2 \approx -34.9$, explaining why optimal RG pivoting to $t_{\rm eff}^*$ is so dramatic for finite $\delta$.
5. **Test 5 — Sharp Sturm Threshold $t_{\rm max}^{(0)}$ vs. Krisner–Troy $t^*_{\rm KT}$:** Confirmed $t_{\rm max}^{(0)} < t^*_{\rm KT}$ with sign reversal of $\nu$ across $t_{\rm max}^{(0)} \pm 0.05/\alpha$ and exact agreement with (66) (e.g., at $p = 0.5, \epsilon = 0.03$: measured gap $+0.3888$ vs. $O(\delta)$ formula $+0.3878$; at $p = 1$: $+0.3687$ exact).
6. **Test 6 — Universal Gompertz Crossover & Sharp Quench:**
   - For $\mathcal{Q} \in [0.002, 0.25]$, RG-Bessel $\mathcal{A}_{\rm G}$ agrees with the exact Gompertz ODE to `0.20%–0.93%`.
   - For $\mathcal{Q} \in [2, 25]$, sudden-quench $\mathcal{A}_{\rm G} = 1 - \frac{\pi^2}{48\mathcal{Q}^2}$ and $\phi_{\rm G} = -\frac{\gamma_E}{2\mathcal{Q}}$ converge to exact ratios $1.000$ (e.g., at $\mathcal{Q} = 25$: `0.999671` vs. `0.999671`, phase `-0.011534` vs. `-0.011544`).
   - Full ODE at $\epsilon = 10^{-4}$ ($p_{\rm quench} = 7.195$) transitions cleanly from RG-Bessel at $p = 2, 5$ to sudden quench at $p = 10, 20, 50, 100$ (phase error $< 2\times 10^{-5}$ rad at $p = 50$).
7. **Test 7 — Lambert-$W$ Branches & Expansions:** Confirmed exact $\eta = 1$ to $10^{-11}$ on both $W_0$ ($t_{\rm init}$) and $W_{-1}$ ($t_*$) for $0 < p < 1$, and exact $u_L, u_\Lambda$ convergence.
8. **Test 8 — Combined $0 < p < 1$ Initial-Layer + RG-Bessel Matching:** Including (77) drops the amplitude relative error at $p = 0.5, \epsilon = 0.025$ from `3.82e-3` to **`3.19e-5`**, and at $p = 0.75, \epsilon = 0.005$ from `6.09e-4` to **`6.27e-5`**.
