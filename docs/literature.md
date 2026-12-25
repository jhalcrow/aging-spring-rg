# Literature & Context Synthesis: The Generalized Aging Spring and Perturbative Renormalization Group Methods

**Target ODE:**

$$x'' + e^{-\epsilon t^p} x = 0, \qquad t \ge 0,\quad 0 < \epsilon \ll 1,\quad p > 0, \tag{1}$$

with initial conditions $x(0) = \alpha$, $x'(0) = \beta$, and instantaneous stiffness $k(t) = e^{-\epsilon t^p}$ (local frequency $\omega(t) = \sqrt{k(t)} = e^{-\frac{1}{2}\epsilon t^p}$).

**Study Origin:** Prompted by Steven Strogatz to analyze the generalized aging spring model of Edward V. Krisner and William C. Troy (2026) via the perturbative renormalization group (RG) framework of Chen, Goldenfeld, and Oono (1994, 1996). Notably, Krisner & Troy (2026) explicitly cite Strogatz's 2020 Cornell lecture on WKB theory ([Ref. 10] in their paper) as direct motivation for moving beyond the exact Bessel-solvable $p=1$ case of Cheng & Wu (1970).

---

## 1. Public Accessibility Audit of Primary Literature

All sources below were inspected strictly through publicly accessible publisher pages, CrossRef, Semantic Scholar, and arXiv (no paywalls or access controls bypassed).

| Source | Full Text Publicly Accessible? | Access Details & Basis of Citations |
| :--- | :--- | :--- |
| **Krisner & Troy (2026)**, *DCDS* **46**, 331–347, `doi:10.3934/dcds.2025102` | **Yes (Bronze Open Access PDF)** | Freely served by AIMS Press via the official `citation_pdf_url` (`https://www.aimsciences.org/data/article/export-pdf?id=686e33abc925246d3e191ba9`), confirmed open access in Semantic Scholar metadata. All 17 pages (pp. 331–347), theorems, proofs, figures, and references were read and audited directly. |
| **Chen, Goldenfeld & Oono (1994)**, *Phys. Rev. Lett.* **73**, 1311–1315, `doi:10.1103/PhysRevLett.73.1311` | **Yes (arXiv preprint)** | `arXiv:cond-mat/9407024` (full TeX source publicly accessible). |
| **Chen, Goldenfeld & Oono (1996)**, *Phys. Rev. E* **54**, 376–394, `doi:10.1103/PhysRevE.54.376` | **Yes (arXiv preprint)** | `arXiv:hep-th/9506161` (full TeX source `long_rg_sing.tex` publicly accessible; all RG equations below verified directly from the source). |
| **Kunihiro (1995)**, *Prog. Theor. Phys.* **94**, 503–514, `doi:10.1143/PTP.94.503` | **Yes (arXiv preprint)** | `arXiv:hep-th/9505166` (full TeX source publicly accessible; follow-ups `patt-sol/9508001` and `patt-sol/9709003` also on arXiv). |
| **Cheng & Wu (1970)**, *Stud. Appl. Math.* **49**(2), 183–185, `doi:10.1002/sapm1970492183` | **No (Wiley paywall)** | Bibliographic metadata via CrossRef; exact formulation and results summarized via Krisner & Troy (2026) and standard applied-math references. |
| **DeVille, Harkin, Holzer, Josić & Kaper (2008)**, *Physica D* **237**(8), 1029–1052, `doi:10.1016/j.physd.2007.12.009` | **No (Elsevier paywall)** | Bibliographic metadata via CrossRef and public abstract/summaries. |
| **Kirkinis (2012)**, *SIAM Review* **54**(2), 374–388, `doi:10.1137/080731967` | **No (SIAM paywall)** | Bibliographic metadata via CrossRef and public SIAM abstract/section overview. |
| **Bender & Orszag (1978/1999)**; **Jordan & Smith (1977/2007)**; **Hartman (1964/2002)**; **Coddington & Levinson (1955)** | **No (monographs)** | Standard reference textbooks cited for WKB/multiple-scales/non-oscillation theory; specific Bender & Orszag page references verified via CGO (1996). |

---

## 2. Detailed Audit of Krisner & Troy (2026)

### 2.1 Bibliographic Metadata & Citations
- **Title:** *New insights into the behavior of the classic aging spring problem*
- **Authors:** Edward V. Krisner (Univ. of Pittsburgh at Greensburg, corresponding author) and William C. Troy (Univ. of Pittsburgh at Greensburg & Univ. of Pittsburgh)
- **Publication:** *Discrete and Continuous Dynamical Systems*, Vol. **46**, 2026, pp. 331–347 (Communicated by Juncheng Wei). Received March 2025; 1st & 2nd revision June 2025; early access July 9, 2025.
- **DOI:** `10.3934/dcds.2025102`
- **2020 MSC:** Primary `34C11`, `34D05`; Secondary `34A30`.
- **Keywords:** Harmonic oscillator, aging spring, topological shooting, oscillatory phase, bounded solutions.
- **Physical Motivation & References:** Krisner & Troy frame $p > 1$ as **accelerated stiffness degradation** (since $\frac{d^2}{dt^2}(-\epsilon t^p) < 0$ for $t > 0$, e.g., crack-dislocation fatigue in ductile automotive leaf springs), $0 < p < 1$ as **decelerated degradation** ($\frac{d^2}{dt^2}(-\epsilon t^p) > 0$, e.g., elastic bands), and $p = 1$ as **constant-rate degradation**. Their 10 references consist of materials/aging mechanics (Hooke 1678; Burwell 1957; Reh 1968; Bažant & Jirásek 1993; Oh et al. 2005; Altenbach 2011; Lyu, Wu & Xu 2019), Coddington & Levinson (1955), Cheng & Wu (1970), and **Steven Strogatz's 2020 YouTube Lecture 18 ("Introduction to WKB theory")**, from which they quote his observation that oscillations abruptly cease and *"the spring becomes so weak that the mass thinks it's free and goes off linearly, drifting by inertia."*

### 2.2 Main Theorems and Proof Techniques

Let $x(t, \alpha, \beta)$ denote the solution of (1) with $x(0) = \alpha$, $x'(0) = \beta$, and let $x_0(t)$ denote the baseline solution with $x_0(0) = 0$, $x_0'(0) = -1$.

1. **Lemma 1.2 (Existence of arbitrarily many zeros for small $\epsilon$):** For every integer $N \ge 1$ and $p > 0$, there exists $\epsilon_N = \epsilon_N(p) > 0$ such that $0 < \epsilon < \epsilon_N$ implies $x_0(t)$ has at least $N$ positive, non-degenerate zeros (by continuous dependence on $\epsilon$ on compact intervals). By Sturm comparison with $x_0(t)$, every non-constant solution $x(t, \alpha, \beta)$ has at least $N - 1$ positive zeros (in particular at least 3 when $0 < \epsilon < \epsilon_4$).

2. **Theorem 1.3 (Oscillatory Phase Structure — Section 2, pp. 337–338, 340–343):**
   Let $p > 0$, $0 < \epsilon < \epsilon_4$, and let $0 < t_1 < t_2 < t_3$ be any three consecutive non-degenerate zeros of $x(t, \alpha, \beta)$, with consecutive extrema at $T_1 \in (t_1, t_2)$ and $T_2 \in (t_2, t_3)$. Then:
   - **(i) Strictly increasing quarter-period ("interspike") intervals:**

     $$0 < T_1 - t_1 < t_2 - T_1 < T_2 - t_2 < t_3 - T_2. \tag{2}$$

   - **(ii)–(iii) Strictly increasing oscillation amplitudes:**

     $$\begin{cases} 0 < x(T_1) < -x(T_2) & \text{if } x'(t_1) > 0, \\ 0 < -x(T_1) < x(T_2) & \text{if } x'(t_1) < 0. \end{cases} \tag{3}$$

   - *Proof method:* Non-standard reflection comparison functionals (Lemmas 2.1–2.2):

     $$p(t) = x'(t_2+t)x(t_2-t) + x(t_2+t)x'(t_2-t), \qquad q(t) = x'(T_1+t)x(T_1-t) + x(T_1+t)x'(T_1-t),$$

     whose derivatives are $p'(t) = (k(t_2-t) - k(t_2+t))x(t_2+t)x(t_2-t) < 0$ and $q'(t) = (k(T_1-t) - k(T_1+t))x(T_1+t)x(T_1-t) > 0$, together with the ratio functional $\Phi(t) = x(t_2+t)/x(t_2-t)$ satisfying $\Phi(0^+) = -1$ and $\Phi'(t) = p(t)/[x(t_2-t)]^2 < 0$. Notice that this proof depends **only** on strict monotonic decrease of $k(t)$.

3. **Theorem 1.4 (Non-Oscillatory Threshold $t^*(\epsilon, p)$ — Section 3, pp. 338–339, 343–344):**
   For any $\epsilon > 0$ and $p > 0$, there exists $t^* = t^*(\epsilon, p) \ge 0$ such that

   $$0 < \mathcal{I}(t^*) \equiv \int_{t^*}^{\infty} e^{-\epsilon \eta^p} (\eta - t^*)\, d\eta < 1. \tag{4}$$

   If a solution $x(t, \alpha, \beta)$ has a zero at some $\bar{t} > t^*$ with $x'(\bar{t}) < 0$ (respectively $x'(\bar{t}) > 0$), then $x''(t) > 0$ and $x'(t) < 0$ for all $t > \bar{t}$ (resp. $x'' < 0, x' > 0$), and there exists $\bar{v} > 0$ such that

   $$x'(t) \to -\bar{v}, \quad x(t) \sim -\bar{v} t \quad \text{as } t \to \infty \qquad (\text{resp. } +\bar{v},\, +\bar{v} t), \tag{5}$$

   with the explicit drift lower bound $\bar{v} \ge (1 - \mathcal{I}(\bar{t}))|x'(\bar{t})| > 0$.
   - *Optimal threshold (Remarks, pp. 338–339):* The sharpest Krisner–Troy threshold $t^*(\epsilon, p)$ is the unique positive root (when $\mathcal{I}(0) > 1$) of the equality

     $$\mathcal{I}(t^*) \equiv \int_{t^*}^{\infty} e^{-\epsilon \eta^p} (\eta - t^*)\, d\eta = 1. \tag{6}$$

   - *Proof method:* Elementary double-integration bootstrap assuming $x'(t) < 0$ fails: while $x < 0$, $x'' > 0 \implies x'(t) > x'(\bar{t}) \implies x(t) > x'(\bar{t})(t - \bar{t}) \implies x''(\eta) < -x'(\bar{t})e^{-\epsilon \eta^p}(\eta - \bar{t})$, and integrating yields $x'(t) < (1 - \mathcal{I}(\bar{t}))x'(\bar{t}) < 0$ for all $t > \bar{t}$.

4. **Theorem 1.5 (Existence of Bounded Solutions — Section 4, pp. 340, 344–347):**
   For $p > 0$ and $0 < \epsilon < \epsilon_1$, there exists a nontrivial solution $x_\star(t)$ such that

   $$\lim_{t\to\infty} x_\star'(t) = 0 \qquad \text{and} \qquad \lim_{t\to\infty} x_\star(t) = -\ell_\star \tag{7}$$

   for some $\ell_\star > 0$. Combined with any unbounded solution $\bar{x}(t)$ from Theorem 1.4, $\{x_\star, \bar{x}\}$ forms a fundamental basis of (1), so the space of bounded solutions is **one-dimensional** (unique up to scalar multiple).
   - *Proof method (topological shooting):* Define $x(t, \tilde{t})$ by $x(\tilde{t}, \tilde{t}) = 0$, $x'(\tilde{t}, \tilde{t}) = -1$, and let

     $$S = \left\{\tilde{t} > 0 : \forall \hat{t} \ge \tilde{t},\; \exists \hat{v} > 0 \text{ s.t. } x'(t, \hat{t}) < 0\ \forall t \ge \hat{t} \text{ and } x'(t, \hat{t}) \to -\hat{v}\right\}.$$

     Theorem 1.4 gives $[t^*, \infty) \subseteq S \neq \emptyset$; continuous dependence on compact intervals plus the integral estimate proves $S$ is open, so $S = (t_*, \infty)$; Lemma 1.2 gives $t_* = \inf(S) > 0$ (since the first positive zero $t_1$ of $x_0$ satisfies $t_1 \notin S$). The boundary shooting trajectory $x_\star(t) = x(t, t_*)$ must satisfy $x_\star'(t) < 0$ for all $t > t_*$ and $x_\star'(t) \to 0$. Boundedness of $x_\star(t)$ follows from the Lyapunov/energy functional

     $$Q(t) = \frac{1}{2}\dot{x}^2 + \frac{1}{2} e^{-\epsilon t^p} x^2, \qquad Q'(t) = -\frac{1}{2}\epsilon p t^{p-1} e^{-\epsilon t^p} x^2 \le 0, \qquad Q(t_*) = \frac{1}{2},$$

     which gives $e^{-\epsilon t^p} x_\star^2 \le 1 \implies |x_\star(t)| \le e^{+\epsilon t^p/2} \implies x_\star''(t) \le e^{-\epsilon t^p/2}$, and integrating twice yields the finite lower bound

     $$\lim_{t\to\infty} x_\star(t) \ge -\int_{t_*}^{\infty}\!\!\int_{\eta}^{\infty} e^{-\epsilon \nu^p / 2}\, d\nu\, d\eta > -\infty.$$

### 2.3 Exact Incomplete-Gamma Form of Krisner & Troy's $t^*(\epsilon, p)$ and Link to WKB/RG Breakdown

Substituting $u = \epsilon \eta^p$ ($u^* = \epsilon (t^*)^p$) evaluates Krisner & Troy's threshold integral (6) **in exact closed form** via upper incomplete Gamma functions $\Gamma(a, z) = \int_z^\infty \tau^{a-1} e^{-\tau}\,d\tau$:

$$\mathcal{I}(t^*) = \frac{1}{p\,\epsilon^{2/p}}\left[\Gamma\!\left(\frac{2}{p},\, u^*\right) - (u^*)^{1/p}\,\Gamma\!\left(\frac{1}{p},\, u^*\right)\right] = 1, \qquad u^* = \epsilon (t^*)^p. \tag{8}$$

- **Exact specialization at $p = 1$:** Using $\Gamma(2, z) - z\Gamma(1, z) = (1+z)e^{-z} - z e^{-z} = e^{-z}$,

  $$\mathcal{I}(t^*) = \frac{e^{-\epsilon t^*}}{\epsilon^2} = 1 \quad \Longleftrightarrow \quad t^*(1, \epsilon) = \frac{2}{\epsilon}\ln\frac{1}{\epsilon}, \qquad s(t^*) = \frac{2}{\epsilon} e^{-\epsilon t^*/2} = 2. \tag{9}$$

- **Large-$u^*$ asymptotics for arbitrary $p > 0$:** Applying $\Gamma(a, z) \sim z^{a-1} e^{-z}\big[1 + \frac{a-1}{z} + \frac{(a-1)(a-2)}{z^2} + \cdots\big]$, the leading $O(1)$ bracket terms cancel identically, leaving

  $$\mathcal{I}(t^*) = \frac{e^{-\epsilon (t^*)^p}}{\alpha^2}\left[1 + \frac{3(1-p)}{\alpha t^*} + O\!\left((\alpha t^*)^{-2}\right)\right] = 1, \qquad \alpha \equiv \epsilon p (t^*)^{p-1} = \frac{p u^*}{t^*}. \tag{10}$$

  **Crucial Bridge to WKB / RG:** Since $\omega(t) = e^{-\frac{1}{2}\epsilon t^p}$ has local exponential decay rate $\omega'(t)/\omega(t) = -\frac{1}{2}\alpha(t)$, the leading-order Krisner–Troy condition $e^{-\epsilon(t^*)^p}/\alpha^2 = 1$ is **identical** to the WKB/RG adiabaticity breakdown condition

  $$\frac{\omega(t^*)}{\alpha(t^*)} = 1 \quad \Longleftrightarrow \quad \left|\frac{\omega'(t^*)}{\omega(t^*)^2}\right| = \frac{1}{2} \quad \Longleftrightarrow \quad s_{\mathrm{eff}}(t^*) \equiv \frac{2\omega(t^*)}{\alpha(t^*)} = 2, \tag{11}$$

  with an explicit $O(1/\ln(1/\epsilon))$ non-universal shift $+3(1-p)/(\alpha t^*)$ when $p \neq 1$.

### 2.4 Krisner & Troy Numerical Benchmarks, Open Questions, and Errata Audit

**Benchmark comparison: exact ODE ground truth (verified via smooth $u = \sqrt{t}$ / DOP853 forward-backward integration, $|W-1| \le 2.4\times 10^{-12}$, and independent symplectic/mpmath verification) vs. Krisner & Troy (2026) printed Figs. 1–3 & pp. 333–339:**

| $(p, \epsilon)$ | Exact $t^*$ from Eq. (8) | KT printed $t^*$ | Exact $(1,0)$ solution $x_c$: $N_c$, $\bar{t}$, $\nu_c$ | KT printed $(1,0)$ values | Exact bounded $x_\star$: $N_{\mathrm{bdd}}$, $t_*$ | KT printed bounded $t_*$ |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| $(1, 0.05)$ | `119.829291` | `119.8293` (Fig. 1), `119.8` (p. 339) | $N_c = 13$, $\bar{t} = 153.9913$, $\nu_c = -0.12603832$ | 12 (Fig. 1) / 13 (p. 339) zeros; $\bar{t} \approx 154$; $\nu_c \approx -0.126038$ | $N_{\mathrm{bdd}} = 12$, $t_* = 112.456083$ | 11 zeros, $t_* \approx 112.40$ (Fig. 1) |
| $(0.5, 0.05)$ | `151410.586656` | `151410.5867` (Fig. 2), `151410.58665` (p. 339) | $N_c = 1019$, $\bar{t} = 207153.7936$, $\nu_c = -0.00350072$ | 1019 zeros; $\bar{t} \approx 207156.22$; $\nu_c \approx -0.00315051$ (Fig. 2) / $-0.0035$ (Eq. 25) | $N_{\mathrm{bdd}} = 1018$, $t_* = 144892.9058$ | 1018 zeros, $t_* \approx 144700.0$ (Fig. 2) |
| $(1.25, 0.05)$ | `31.296791` | `32.2968` (Fig. 3 — *typo for `31.2968`*) | $N_c = 6$, $\bar{t} = 44.157403$, $\nu_c = +0.22672131$ | 6 zeros; $\bar{t} \approx 44.1574$; $x(t) \sim -0.388614 t$ (Fig. 3) | $N_{\mathrm{bdd}} = 5$, $t_* = 29.034315$ | 5 zeros, $t_* \approx 29.0$ (Fig. 3) |

**Typographical and numerical errata in Krisner & Troy (2026) (noted so downstream verification avoids confusion):**
1. **Eq. (7), p. 334:** Printed as $y'' + \frac{2}{s}y' + y = 0$; the factor should be $\frac{1}{s}$ (order-zero Bessel equation $y'' + \frac{1}{s}y' + y = 0$, matching their use of $J_0, Y_0$).
2. **Eq. (10), p. 335 & Eq. (12), p. 336:** Eq. (12) prints $Y_0'(s) \sim -2/(\pi s)$ and $Y_0(s) \to +\infty$ as $s \to 0^+$; in reality $Y_0(s) \sim \frac{2}{\pi}(\ln\frac{s}{2} + \gamma) \to -\infty$ and $Y_0'(s) \sim +\frac{2}{\pi s}$. This sign flip reverses the Wronskian sign in Eq. (10), which has the **opposite overall sign** (see Section 5, Eq. (27) for the verified formula). The two sign flips cancel in the asymptotic drift velocity $\nu_c = -J_1(2/\epsilon)$!
3. **Fig. 1 caption vs. p. 339 text ($(1,0.05)$):** For $(x(0), x'(0)) = (1,0)$, the exact count is **13** positive zeros (matching p. 339; Fig. 1 caption says 12), and the exact bounded solution $J_0(s(t))$ has **12** positive zeros on $(0,\infty)$ (Fig. 1 caption says 11 and lists slightly perturbed numerical initial data).
4. **Fig. 2 caption vs. exact ODE ($(0.5, 0.05)$):** For $(1,0)$, exact integration gives $\bar{t} = 207153.7936$, $\nu_c = -0.00350072$, and bounded last zero $t_* = 144892.9058$. Krisner & Troy's p. 339 Eq. (25) prints $\lim x'(t,1,0) \approx -0.0035$ (consistent with exact), whereas Fig. 2 caption prints $\bar{t} \approx 207156.2205$, $x(t) \sim -0.00315051 t$ (note even KT's Theorem 1.4 lower bound gives $|\nu_c| \ge (1-\mathcal{I}(\bar{t}))|x_c'(\bar{t})| = 0.00349845 > 0.00315051$), and $t_* \approx 144700.0$, indicating numerical solver drift over 1019 oscillations and/or finite-$t$ $x(t)/t$ slope estimation.
5. **Fig. 3 caption & plot ($(1.25, 0.05)$):** Fig. 3 prints $t^* \approx 32.2968$ (exact Eq. (8): $31.296791$, a single-digit typo) and states $(x(0), x'(0)) = (1,0)$ has 6 positive zeros with $\bar{t} \approx 44.1574$ and $x(t) \sim -0.388614 t$. However, because $x_c(0) = +1$ crosses zero an **even** number of times (6), $x_c(t) > 0$ for all $t > \bar{t}$ and the exact slope is strictly positive: $\nu_c = +0.22672131$ (with last extremum $-2.4423$ at $t = 31.3519$). Inspection of the Fig. 3 upper panel (which begins below zero, peaks near $+4.2$ at $t \approx 31.4$, and exits downward at $\bar{t} = 44.1574$) shows it actually plots the negatively rescaled trajectory $-1.71406\,x_c(t)$ (indeed $-1.71406 \times 0.22672131 = -0.388614$ and $-1.71406 \times (-2.4423) = +4.186$).
6. **Eq. (44)–(46), pp. 343–344:** $\epsilon$ is omitted from the exponent $e^{-\eta^p}$ inside the proof body (present in the theorem statement (39)).
7. **Eq. (66), p. 347:** Printed as $0 > x(t, t_*) \ge -e^{-\epsilon t^p}$; from (65) ($e^{-\epsilon t^p}x^2 \le 1$) it should be $x(t, t_*) \ge -e^{+\epsilon t^p/2}$ (used correctly in the very next line, Eq. (67)).
8. **p. 340 Conclusions:** Prints $\bar{t} \approx 151410.59$ for $p=0.5$ (actually $t^*$; the last zero in Fig. 2 is $\bar{t} \approx 207156.22$).

**Open questions posed by Krisner & Troy (p. 340):**
- Rigorously proving why solutions oscillate longer for $0 < p < 1$ than for $p > 1$ (note: our asymptotic scaling $t^* \sim (\frac{2}{\epsilon}\ln\frac{1}{\epsilon})^{1/p}$ and total phase $\Phi_\infty = \int_0^\infty e^{-\frac{1}{2}\epsilon s^p}ds = (2/\epsilon)^{1/p}\Gamma(1+1/p)$ explains this quantitatively and also reveals when $p$-ordering can reverse if $\epsilon$ is not small enough!).
- $Q_1$: Extending results to more general decaying $k(t)$.
- $Q_2$: Extending results to coupled systems of aging harmonic oscillators.

---

## 3. Broader Literature Context

1. **Cheng & Wu (1970)** (*Stud. Appl. Math.* **49**, 183–185): Introduced the classic $p=1$ aging spring $x'' + e^{-\epsilon t} x = 0$, noting its quantum-mechanical equivalence to the 1D exponential potential, reducing it via $s = \frac{2}{\epsilon} e^{-\epsilon t/2}$ to $J_0, Y_0$, proving finiteness of zeros, linear drift of generic solutions, and existence of the 1D bounded subspace $J_0(s(t))$.
2. **Bender & Orszag (1978/1999)** (*Advanced Mathematical Methods for Scientists and Engineers*, Ch. 10 & Ch. 11): Canonical textbook source for WKB physical optics, higher-order WKB, Langer turning points (Ch. 10), and multiple-scale analysis of slowly varying oscillators (Ch. 11, including the linear time-dependent spring $y'' + (1 - \epsilon t)y = 0$ on p. 567 that Chen, Goldenfeld & Oono 1996 directly re-solved via RG).
3. **Jordan & Smith (1977; 4th ed. 2007)** (*Nonlinear Ordinary Differential Equations*, Oxford Univ. Press) & **Strogatz (2020)** (*Cornell MAE 5790 / MATH 4200, Lecture 18: Introduction to WKB Theory*): Standard dynamical-systems and pedagogical treatments of slowly varying oscillators, adiabatic invariants $I = E/\omega$, and the $p=1$ aging spring as a showcase of amplitude growth $A(t) \sim e^{\epsilon t/4}$ followed by breakdown of WKB when oscillations freeze out.
4. **Classical Linear ODE Non-Oscillation Theory — Hille (1948), Wintner (1949), Leighton (1950), Coddington & Levinson (1955), Hartman (1964/2002):** For $x'' + k(t) x = 0$ ($k > 0$), Hille (*Trans. Amer. Math. Soc.* **64**, 234–252, 1948) proved that $\limsup_{t\to\infty} t \int_t^\infty k(s)\,ds < 1/4$ is sufficient for non-oscillation (comparing with the critical Euler threshold $k(t) = 1/(4t^2)$), and more generally $\int_0^\infty t\, k(t)\,dt < \infty$ guarantees every solution is asymptotically linear $x(t) \sim c_1 t + c_0$ as $t \to \infty$ (with a 1D bounded subspace $c_1 = 0$, $x(t) \to c_0 \neq 0$; Hartman, *Ordinary Differential Equations*, Ch. XI). For $k(t) = e^{-\epsilon t^p}$ ($p > 0$), $\int_0^\infty t\, e^{-\epsilon t^p}\,dt = \frac{1}{p}\epsilon^{-2/p}\Gamma(2/p) < \infty$ holds for all $\epsilon, p > 0$, immediately guaranteeing finite zeros and asymptotic linearity; Krisner & Troy's Theorem 1.4 sharpens this qualitative theorem into a finite quantitative no-more-zeros threshold $t^*(\epsilon, p)$ via $\int_{t^*}^\infty (\eta - t^*) k(\eta)\,d\eta < 1$.
5. **Perturbative Renormalization Group for ODEs:**
   - **Chen, Goldenfeld & Oono (1994)** (*Phys. Rev. Lett.* **73**, 1311; `cond-mat/9407024`) and **Chen, Goldenfeld & Oono (1996)** (*Phys. Rev. E* **54**, 376–394; `hep-th/9506161`): Unified multiple scales, boundary layers, WKB (with and without turning points), switchback, and reductive perturbation theory as perturbative RG resummation of secular divergences.
   - **Kunihiro (1995)** (*Prog. Theor. Phys.* **94**, 503–514; `hep-th/9505166`): Recast CGO RG geometrically as constructing the **envelope** of a one-parameter family of local perturbative solutions parametrized by initial time $t_0$, simplifying calculations and proving uniform $O(\epsilon^n)$ residual accuracy for first-order ODE systems.
   - **DeVille, Harkin, Holzer, Josić & Kaper (2008)** (*Physica D* **237**, 1029–1052): Placed CGO RG for perturbed ODEs on rigorous dynamical-systems footing by establishing its precise equivalence to **normal form theory** and averaging, proving rigorous long-time error bounds.
   - **Kirkinis (2012)** (*SIAM Review* **54**, 374–388): Pedagogical graduate synthesis of CGO/Kunihiro RG across linear oscillators, nonlinear Duffing/Rayleigh oscillators, boundary layers, and WKB problems.

---

## 4. Exact Chen–Goldenfeld–Oono (CGO) & Kunihiro RG Protocols for Slowly Varying Oscillators

> **Section-Numbering Note for CGO (1996):** In the open-access arXiv source (`hep-th/9506161`), the chapters are I. Introduction, II. Multiple Scale Theory and RG (II.C: *Oscillator with Time Dependent Spring Constant*), III. Boundary-Layer Theory, WKB and RG (III.F: *Linear Boundary-layer and WKB problems I: no turning points*; III.G: *WKB analysis II: turning points*), IV. Switchback Problems, V. Reductive Perturbation Theory and RG. (In the published *Phys. Rev. E* **54**, 376 version, some citations refer to the WKB sections under Sec. IV.)

### 4.1 Protocol A: Regular Secular RG Around Constant Frequency (Early-Time Regime)

In CGO (1996, *Oscillator with Time Dependent Spring Constant*, citing Bender & Orszag p. 567), consider $y'' + y - \epsilon t y = 0$ (which is precisely the linearized early-time expansion of $x'' + e^{-\epsilon t} x = 0$ at $p = 1$).
1. **Naive perturbation expansion** in integer powers of $\epsilon$ (no *a priori* guessing of multiple scales $\epsilon^{1/2} t, \epsilon t$): $y = y_0 + \epsilon y_1 + O(\epsilon^2)$ with $y_0 = R_0 \cos(t + \Theta_0)$ yields secular terms growing polynomially from the initial time $t_0$:

   $$y(t) = R_0\cos(t+\Theta_0) + \epsilon R_0\left[\frac{1}{4}(t - t_0)\cos(t+\Theta_0) + \frac{1}{4}(t^2 - t_0^2)\sin(t+\Theta_0)\right] + O(\epsilon^2). \tag{12}$$

   *(Note: CGO's arXiv TeX eq. `\bstwo` accidentally brackets both terms under $\sin$, which is corrected in the immediately following renormalized eq. `\bsthree`.)*
2. **Renormalization at an arbitrary sliding scale $\mu$:** Split $t - t_0 = (t - \mu) + (\mu - t_0)$ and $t^2 - t_0^2 = (t^2 - \mu^2) + (\mu^2 - t_0^2)$, absorb the $(\mu, t_0)$-dependent divergences into multiplicative/additive renormalization constants $R_0 = Z_1(t_0, \mu) R(\mu)$, $\Theta_0 = \Theta(\mu) + Z_2(t_0, \mu)$:

   $$y(t) = \left[R(\mu) + \frac{\epsilon}{4} R(\mu)(t - \mu + a_1)\right]\cos(t + \Theta(\mu)) + \frac{\epsilon}{4} R(\mu)(t^2 - \mu^2 + b_1)\sin(t + \Theta(\mu)) + O(\epsilon^2). \tag{13}$$

3. **RG invariance condition** $\partial y / \partial \mu \big|_{t} = 0$ (up to $O(\epsilon^2)$) produces the slow-flow RG equations:

   $$\frac{dR}{d\mu} = \frac{1}{4}\epsilon R + O(\epsilon^2), \qquad \frac{d\Theta}{d\mu} = -\frac{1}{2}\epsilon\mu + O(\epsilon^2). \tag{14}$$

4. **Integrate and set $\mu = t$** (eliminating secular terms): $R(t) = R(0) e^{\epsilon t/4}$, $\Theta(t) = \Theta(0) - \frac{1}{4}\epsilon t^2$, automatically discovering both scales $T_1 = \epsilon^{1/2} t$ and $T_2 = \epsilon t$.
5. **Domain of validity & subtleties for $x'' + e^{-\epsilon t^p} x = 0$:**
   - Naive perturbation around $k = 1$ (writing $e^{-\epsilon t^p} = 1 - \epsilon t^p + \frac{1}{2}\epsilon^2 t^{2p} - \cdots$) is valid only while $\epsilon t^p \ll 1$, i.e., $t \ll \epsilon^{-1/p}$ (the **aging scale**). Once $\epsilon t^p = O(1)$, the stiffness $k(t)$ departs by $O(1)$ from $1$ and all powers $(\epsilon t^p)^n$ must be resummed non-perturbatively via Protocol B.
   - **Critical $0 < p < 1$ early-time subtlety:** Since $k'(t) = -\epsilon p t^{p-1} e^{-\epsilon t^p}$ diverges at $t \to 0^+$ when $0 < p < 1$, naive expansion of $k(t)$ is non-analytic in $t$ at $t = 0^+$, requiring careful integration of fractional-power secular integrals $\int t^p e^{\pm 2it}\,dt$ (leading to incomplete Gamma / Fresnel-like transients and potential initial-layer shifts relative to outer WKB).

### 4.2 Protocol B: WKB / Adiabatic-Invariant CGO RG (Full Oscillatory Regime $0 \le t \ll t^*$)

In CGO (1996, *Linear Boundary-layer and WKB problems I: no turning points*), a general Schrödinger equation $\mu^2 u_{TT} = Q(T) u$ is solved **without** performing the dependent-variable Liouville–Green scaling $u \mapsto Q^{-1/4} v$. For our aging spring (1), define the slow aging variable $T = \epsilon^{1/p} t$ and small parameter $\mu = \epsilon^{1/p}$, so

$$\mu^2 \frac{d^2 x}{dT^2} + \Omega^2(T)\, x = 0, \qquad \Omega(T) = e^{-\frac{1}{2} T^p} = \omega(t), \qquad Q(T) = -\Omega^2(T) < 0. \tag{15}$$

1. **Independent-variable-only Liouville–Green phase transformation:** Introduce the fast phase coordinate

   $$\tau(t) = \frac{1}{\mu}\int_0^T \Omega(T')\,dT' = \int_0^t \omega(s)\,ds = \int_0^t e^{-\frac{1}{2}\epsilon s^p}\,ds. \tag{16}$$

   Notice $\frac{d}{dt} = \omega \frac{d}{d\tau}$ and $\frac{d^2}{dt^2} = \omega^2 \frac{d^2}{d\tau^2} + \omega'\frac{d}{d\tau}$, so (1) becomes **exact**:

   $$\frac{d^2 x}{d\tau^2} + x = \eta(\tau)\,\frac{dx}{d\tau}, \qquad \eta(\tau) \equiv -\frac{\omega'(t)}{\omega^2(t)} = -\frac{d\ln\omega}{d\tau} = -\frac{\mu\Omega'(T)}{\Omega^2(T)} = \frac{\epsilon p t^{p-1}}{2}\, e^{+\frac{1}{2}\epsilon t^p}. \tag{17}$$

   *(This is the oscillatory counterpart of CGO 1996 Eq. `\lfive`: $u_{\tau\tau} - u = 2\mu S(T) u_\tau$ with $S = -\frac{1}{4} Q^{-3/2} Q'$.)*
2. **Naive perturbation in the small adiabaticity parameter $\eta$** (formally $O(\mu)$ while $T = O(1)$): Expand $x(\tau) = x_0(\tau) + x_1(\tau) + x_2(\tau) + \cdots$, with

   $$x_0(\tau) = A_0 e^{i\tau} + \mathrm{c.c.}, \qquad x_1'' + x_1 = \eta(\tau) x_0'(\tau) = i\eta(\tau) A_0 e^{i\tau} + \mathrm{c.c.}$$

   Variation of parameters from reference phase $\tau_0$ yields

   $$x_1(\tau) = A_0 e^{i\tau} \left[\frac{1}{2}\int_{\tau_0}^{\tau} \eta(\tau')\,d\tau'\right] - A_0 e^{-i\tau}\left[\frac{1}{2}\int_{\tau_0}^{\tau} \eta(\tau') e^{2i\tau'}\,d\tau'\right] + \mathrm{c.c.} \tag{18}$$

   The first bracket is **secular** (accumulates monotonically since $\eta > 0$); the second is oscillatory and bounded $O(\eta)$ (by integration by parts) as long as $|\eta| \ll 1$ and $\eta'(\tau)$ is regular.
3. **First-order CGO RG equation (Adiabatic Invariant):** Splitting $\int_{\tau_0}^{\tau} = \int_{\tau_0}^{\tau_{\mathrm{rg}}} + \int_{\tau_{\mathrm{rg}}}^{\tau}$, renormalizing $A_0 \to A(\tau_{\mathrm{rg}})$, and setting $\partial x / \partial \tau_{\mathrm{rg}} = 0$ gives

   $$\frac{dA}{d\tau_{\mathrm{rg}}} = \frac{1}{2}\eta(\tau_{\mathrm{rg}})\,A = -\frac{1}{2}\frac{d\ln\omega}{d\tau_{\mathrm{rg}}}\,A + O(\eta^2). \tag{19}$$

   Integrating and setting $\tau_{\mathrm{rg}} = \tau$ yields the exact **adiabatic invariant** $A(t)\,\omega(t)^{1/2} = \text{const}$ (equivalently $I(t) = \frac{1}{2}(\omega x^2 + x'^2/\omega) = \text{const}$), recovering the physical-optics WKB amplitude:

   $$A(t) = A(0)\,\omega(t)^{-1/2} = A(0)\,e^{+\frac{1}{4}\epsilon t^p}, \qquad x_{\mathrm{RG}}^{(1)}(t) = e^{+\frac{1}{4}\epsilon t^p}\left[a\cos\tau(t) + b\sin\tau(t)\right]. \tag{20}$$

4. **Second-order CGO RG (Phase/Frequency Correction):** Substituting the non-secular $O(\eta)$ piece of (18) back into $x_2'' + x_2 = \eta(\tau) x_1'(\tau)$ and integrating by parts (equivalently transforming $x = \omega^{-1/2} v$, which yields $v_{\tau\tau} + (1 + \frac{1}{2}\eta_\tau - \frac{1}{4}\eta^2)v = 0$) generates a purely **imaginary** secular drift in $A(\tau_{\mathrm{rg}})$, yielding the NLO phase renormalization:

   $$\frac{d(\arg A)}{d\tau_{\mathrm{rg}}} = \frac{1}{4}\frac{d\eta}{d\tau_{\mathrm{rg}}} - \frac{1}{8}\eta^2 = \frac{3(\omega')^2}{8\omega^4} - \frac{\omega''}{4\omega^3} \implies \Delta\Phi_{\mathrm{NLO}}(t) = \int^t \left(\frac{3(\omega')^2}{8\omega^3} - \frac{\omega''}{4\omega^2}\right) ds. \tag{21}$$

   **Warning for $0 < p < 1$:** Near $s \to 0^+$, $\omega''(s) \sim -\frac{1}{2}\epsilon p(p-1) s^{p-2}$ is non-integrable at $s = 0^+$ whenever $0 < p < 1$ (whereas at $p = 1$ the factor $p-1$ vanishes). Thus standard integration-by-parts in (18) breaks down at the lower endpoint $t = 0^+$ for $0 < p < 1$, signaling an initial boundary layer at $t = O(1)$ that must be matched to the outer slow-time RG!

### 4.3 Protocol C: Kunihiro's Geometrical Envelope RG (1995)

In Kunihiro (1995, *Prog. Theor. Phys.* **94**, 503; `hep-th/9505166`), the ODE is written as a first-order system $\dot{\mathbf{q}} = \mathbf{F}(\mathbf{q}, t; \epsilon)$, and a naive local perturbative expansion $\tilde{\mathbf{q}}(t, t_0)$ around an arbitrary initial point $t_0$ (omitting homogeneous solutions from higher orders $x_1, x_2, \dots$) defines a one-parameter family of curves $\{C_{t_0}\}$ satisfying $\partial_t \tilde{\mathbf{q}}(t, t_0) = \mathbf{F}(\tilde{\mathbf{q}}, t; \epsilon) + O(\epsilon^n)$ locally near $t = t_0$.
- **Envelope condition (RG equation):** The global curve $\mathbf{q}_E(t) = \tilde{\mathbf{q}}(t, t)$ is the envelope of $\{C_{t_0}\}$ tangent at $t_0 = t$, determined by

  $$\left.\frac{\partial \tilde{\mathbf{q}}(t, t_0)}{\partial t_0}\right|_{t_0 = t} = \mathbf{0}. \tag{22}$$

- **Uniform accuracy theorem (Kunihiro 1995, Eqs. 3.21–3.22):** Differentiating $\mathbf{q}_E(t) = \tilde{\mathbf{q}}(t, t)$ gives

  $$\frac{d\mathbf{q}_E}{dt}\Big|_{t=t_0} = \left.\frac{\partial \tilde{\mathbf{q}}}{\partial t}\right|_{t=t_0} + \underbrace{\left.\frac{\partial \tilde{\mathbf{q}}}{\partial t_0}\right|_{t=t_0}}_{=\,\mathbf{0}} = \mathbf{F}(\mathbf{q}_E(t_0), t_0; \epsilon) + O(\epsilon^n) \qquad \forall t_0, \tag{23}$$

  proving that the envelope satisfies the original ODE uniformly to $O(\epsilon^n)$ (and avoiding the explicit multiplicative $Z$-factor bookkeeping of CGO while yielding the exact same RG flow equations).

### 4.4 Turning-Point / Freeze-Out Subtleties and Canonical-Model RG

In CGO (1996, *WKB analysis II: turning points*, Sec. III.G), when $Q(x)$ vanishes at a turning point $x = 0$ of order $\alpha$, the physical-optics factor $Q^{-1/4}$ blows up and $|\eta| \not\ll 1$. CGO replace the naive phase transformation by a **Langer-type independent-variable transformation** $dt = \sqrt{Q/t^\alpha}\,dx/\epsilon$ without transforming the dependent variable, obtaining $u_{tt} = t^\alpha u + \epsilon S(t)\,u_t$, and apply perturbative RG around the canonical special functions ($\mathrm{Ai}(t), \mathrm{Bi}(t)$ for $\alpha = 1$). This yields an Airy-RG adiabatic prefactor

$$C(t) = C(0)\exp\left\{-\pi\int_0^t \mathrm{Ai}'(t')\mathrm{Bi}(t')\,\frac{d}{dt'}\ln\left[(t'/Q)^{1/2}\right]\,dt'\right\} \tag{24}$$

which reduces to Langer's $(t/Q)^{1/4}$ as $t \to \infty$ (via $\mathrm{Ai}'(t)\mathrm{Bi}(t) \sim -\frac{1}{2\pi}$) while remaining uniform across the turning point without explicit Airy connection matching.

**Direct Implications for the Generalized Aging Spring ($x'' + e^{-\epsilon t^p} x = 0$):**
1. **Oscillatory breakdown ("turning point at infinity" / freeze-out):** Here $\omega(t) = e^{-\frac{1}{2}\epsilon t^p} > 0$ never vanishes at finite $t$, so there is no classical finite-time Airy turning point. Instead, the oscillatory RG parameter $\eta(\tau) = \frac{1}{2}\epsilon p t^{p-1} e^{\frac{1}{2}\epsilon t^p}$ grows super-exponentially and reaches $O(1)$ at the freeze-out scale $t^*$ defined by $\frac{1}{2}\alpha(t^*)/\omega(t^*) = O(1)$ (matching Krisner & Troy's integral threshold (11)!).
2. **Universal Bessel canonical model:** Expanding the exponent $\epsilon (t^* + \Delta t)^p = \epsilon (t^*)^p + \alpha \Delta t + \frac{p-1}{2 t^*}\alpha (\Delta t)^2 + \cdots$ shows that for fixed $p > 0$ and $\epsilon \to 0$, the local freeze-out equation reduces universally to the $p = 1$ **order-zero Bessel equation** $s^2 X_{ss} + s X_s + s^2 X = 0$ (with $s = \frac{2\omega}{\alpha}$), perturbed by the small parameter $\delta \sim \frac{p-1}{2\alpha t^*} = O(1/\ln(1/\epsilon))$. Just as CGO ran RG around Airy functions near a linear turning point, the aging-spring transition layer naturally calls for perturbation/RG around $\{J_0(s), Y_0(s)\}$!
3. **Three distinct breakdown/crossover boundaries to track:**
   - **Initial layer ($t \to 0^+$ when $0 < p < 1$):** $|\eta(\tau)| \sim \frac{1}{2}\epsilon p t^{p-1} \to \infty$ as $t \to 0^+$! Even though $\epsilon \ll 1$, adiabaticity is violated on an ultra-early layer $t \lesssim (\epsilon p)^{1/(1-p)}$ (and second-order WKB $\omega''/\omega^2$ is singular at $t=0^+$).
   - **Freeze-out transition layer ($t \sim t^*$):** $|\eta(\tau)| = O(1)$ over width $\Delta t \sim \alpha^{-1} = (\epsilon p (t^*)^{p-1})^{-1}$, matching oscillatory WKB/RG ($s \gg 1$) into late-time free-particle drift $x'' \approx 0$ ($s \ll 1$).
   - **Large-$p$ sudden-quench crossover ($p \gg 1$):** When $p$ becomes comparable to or larger than $\ln(1/\epsilon)$, the Bessel-layer perturbation parameter $\delta \sim \frac{p-1}{2\ln(1/\epsilon)}$ is no longer small; the stiffness $e^{-\epsilon t^p}$ approaches a step-function quench $H(\epsilon^{-1/p} - t)$ at $t_c = \epsilon^{-1/p}$, leaving the universal Bessel-transition regime.

---

## 5. Exact $p = 1$ Benchmark Reference Sheet (Bessel $J_0, Y_0$ Ground Truth)

For $p = 1$, the ODE $x'' + e^{-\epsilon t} x = 0$ ($t \ge 0$, $\epsilon > 0$) with $x(0) = \alpha$, $x'(0) = \beta$ is exactly solvable (Cheng & Wu 1970). Every formula and sign below has been independently verified symbolically and numerically against SciPy/mpmath.

### 5.1 Transformation, Exact Wronskians, and General IVP Solution

Define the decreasing Bessel argument:

$$s(t) = \frac{2}{\epsilon} e^{-\epsilon t / 2}, \qquad s_0 \equiv s(0) = \frac{2}{\epsilon}, \qquad s(\infty) = 0^+, \qquad s'(t) = -e^{-\epsilon t/2} = -\frac{\epsilon}{2} s(t). \tag{25}$$

Setting $x(t) = y(s)$ transforms $x'' + e^{-\epsilon t} x = 0$ into **Bessel's equation of order zero**:

$$s^2 \frac{d^2 y}{ds^2} + s \frac{dy}{ds} + s^2 y = 0 \qquad \Longleftrightarrow \qquad \frac{d^2 y}{ds^2} + \frac{1}{s}\frac{dy}{ds} + y = 0, \qquad 0 < s \le s_0 = \frac{2}{\epsilon}, \tag{26}$$

with boundary conditions $y(s_0) = \alpha$ and $y'(s_0) = -\beta$.

- **Wronskians** (using $J_0'(s) = -J_1(s)$, $Y_0'(s) = -Y_1(s)$):

  $$W_s(J_0, Y_0)(s) \equiv J_0(s)Y_0'(s) - J_0'(s)Y_0(s) = \frac{2}{\pi s}, \qquad W_t\big(J_0(s(t)),\, Y_0(s(t))\big) = s'(t)\,W_s(J_0, Y_0) = -\frac{\epsilon}{\pi}.$$

- **Exact general solution** (correcting the overall sign flip in Krisner & Troy Eq. (10)):

  $$
  \begin{aligned}
  x(t) &= \frac{\pi}{\epsilon}\Big[\big(Y_0'(s_0)\alpha + Y_0(s_0)\beta\big) J_0(s(t)) - \big(J_0'(s_0)\alpha + J_0(s_0)\beta\big) Y_0(s(t))\Big] \\
  &= \frac{\pi}{\epsilon}\Big[\big(-Y_1(s_0)\alpha + Y_0(s_0)\beta\big) J_0(s(t)) + \big(J_1(s_0)\alpha - J_0(s_0)\beta\big) Y_0(s(t))\Big], \qquad s_0 = \frac{2}{\epsilon}.
  \end{aligned} \tag{27}
  $$

- **Exact derivative:**

  $$x'(t) = \frac{\pi}{2}\, s(t)\Big[\big(-Y_1(s_0)\alpha + Y_0(s_0)\beta\big) J_1(s(t)) + \big(J_1(s_0)\alpha - J_0(s_0)\beta\big) Y_1(s(t))\Big]. \tag{28}$$

- **Canonical basis solutions** ($W_t(x_c, x_s) \equiv 1$):

  $$x_c(t) = \frac{\pi}{\epsilon}\big[-Y_1(s_0) J_0(s) + J_1(s_0) Y_0(s)\big] \quad (x_c(0)=1, x_c'(0)=0),$$

  $$x_s(t) = \frac{\pi}{\epsilon}\big[\phantom{-}Y_0(s_0) J_0(s) - J_0(s_0) Y_0(s)\big] \quad (x_s(0)=0, x_s'(0)=1). \tag{29}$$

### 5.2 Small-Argument ($s \to 0^+$, Late Time) & Large-Argument ($s \to \infty$, Oscillatory) Asymptotics

- **Small-argument ($s \to 0^+$, i.e. $t \gg t^* = \frac{2}{\epsilon}\ln\frac{1}{\epsilon}$):** With Euler–Mascheroni constant $\gamma = 0.577215664902\dots$,

  $$J_0(s) = 1 - \frac{s^2}{4} + O(s^4), \qquad J_1(s) = \frac{s}{2} - \frac{s^3}{16} + O(s^5),$$

  $$Y_0(s) = \frac{2}{\pi}\left(\ln\frac{s}{2} + \gamma\right)\left(1 - \frac{s^2}{4}\right) + \frac{s^2}{2\pi} + O(s^4\ln s) = -\frac{\epsilon}{\pi} t + \frac{2}{\pi}\left(\ln\frac{1}{\epsilon} + \gamma\right) + O\!\left(t\,e^{-\epsilon t}\right), \tag{30}$$

  $$Y_1(s) = -\frac{2}{\pi s} + \frac{s}{\pi}\left(\ln\frac{s}{2} + \gamma - \frac{1}{2}\right) + O(s^3\ln s).$$

- **Large-argument Hankel expansions ($s \to \infty$, i.e. $0 \le t \ll t^*$):** Writing $\phi(s) = s - \frac{\pi}{4}$,

  $$J_0(s) = \sqrt{\frac{2}{\pi s}}\left[\cos\phi + \frac{1}{8s}\sin\phi - \frac{9}{128 s^2}\cos\phi + O(s^{-3})\right],$$

  $$Y_0(s) = \sqrt{\frac{2}{\pi s}}\left[\sin\phi - \frac{1}{8s}\cos\phi - \frac{9}{128 s^2}\sin\phi + O(s^{-3})\right], \tag{31}$$

  $$J_1(s) = \sqrt{\frac{2}{\pi s}}\left[\sin\phi + \frac{3}{8s}\cos\phi + \frac{15}{128 s^2}\sin\phi + O(s^{-3})\right],$$

  $$Y_1(s) = \sqrt{\frac{2}{\pi s}}\left[-\cos\phi + \frac{3}{8s}\sin\phi - \frac{15}{128 s^2}\cos\phi + O(s^{-3})\right].$$

  Notice that $\sqrt{\frac{2}{\pi s(t)}} = \sqrt{\frac{\epsilon}{\pi}}\,e^{+\epsilon t/4}$ reproduces the exact WKB/RG amplitude growth $e^{+\epsilon t/4}$, while $\cos\phi + \frac{1}{8s}\sin\phi = \cos\!\left(\phi - \frac{1}{8s}\right) + O(s^{-2})$ reproduces the exact second-order WKB/RG phase shift $+\Delta\Phi_{\mathrm{NLO}}(t) = \int_0^t \left(\frac{3(\omega')^2}{8\omega^3} - \frac{\omega''}{4\omega^2}\right)dt' = +\frac{\epsilon}{16}(e^{\epsilon t/2} - 1) = \frac{1}{8s(t)} - \frac{1}{8s_0}$ since $s(t) - \frac{1}{8s(t)} = \left(s_0 - \frac{1}{8s_0}\right) - \big(\tau(t) + \Delta\Phi_{\mathrm{NLO}}(t)\big)$!

### 5.3 Exact Late-Time Drift Velocity, Bounded-Solution Subspace, and Zero Structure

1. **Exact asymptotic drift velocity** $\nu \equiv \lim_{t\to\infty} x'(t)$ (from (27) and $Y_0(s(t)) \sim -\frac{\epsilon}{\pi} t$):

   $$\nu(\epsilon; \alpha, \beta) = -\alpha J_1\!\left(\frac{2}{\epsilon}\right) + \beta J_0\!\left(\frac{2}{\epsilon}\right) = \alpha J_0'\!\left(\frac{2}{\epsilon}\right) + \beta J_0\!\left(\frac{2}{\epsilon}\right). \tag{32}$$

   In particular, for the canonical basis solutions:

   $$\nu_c(\epsilon) = -J_1\!\left(\frac{2}{\epsilon}\right) \sim -\sqrt{\frac{\epsilon}{\pi}}\sin\!\left(\frac{2}{\epsilon} - \frac{\pi}{4}\right), \qquad \nu_s(\epsilon) = +J_0\!\left(\frac{2}{\epsilon}\right) \sim +\sqrt{\frac{\epsilon}{\pi}}\cos\!\left(\frac{2}{\epsilon} - \frac{\pi}{4}\right). \tag{33}$$

   Notice the exact WKB-consistent RMS amplitude scaling $\sqrt{\nu_c^2 + \nu_s^2} = \sqrt{J_0(s_0)^2 + J_1(s_0)^2} = \sqrt{\frac{\epsilon}{\pi}}\left(1 + O(\epsilon)\right)$.

2. **Exact 1D bounded-solution condition ($\nu = 0$):**

   $$J_1\!\left(\frac{2}{\epsilon}\right)\alpha - J_0\!\left(\frac{2}{\epsilon}\right)\beta = 0 \quad \Longleftrightarrow \quad \tan\theta_{\mathrm{bdd}}(\epsilon) \equiv \frac{\beta}{\alpha} = \frac{J_1(2/\epsilon)}{J_0(2/\epsilon)}. \tag{34}$$

   Its verified NLO asymptotic expansion (modulo $\pi$) is:

   $$\theta_{\mathrm{bdd}}(\epsilon) \equiv \frac{2}{\epsilon} - \frac{\pi}{4} + \frac{\epsilon}{16} + \frac{\epsilon}{8}\sin\!\left(\frac{4}{\epsilon}\right) + O(\epsilon^2) \pmod{\pi}, \tag{35}$$

   where the $O(\epsilon)$ shift combines the initial amplitude-growth slope $+\frac{\epsilon}{4}\cos^2(\frac{2}{\epsilon}-\frac{\pi}{4}) = \frac{\epsilon}{8} + \frac{\epsilon}{8}\sin(\frac{4}{\epsilon})$ with the second-order WKB/RG phase correction $-\frac{\epsilon}{16}$.
   On the bounded subspace, $x_{\mathrm{bdd}}(t) = L\, J_0(s(t))$ with exact finite equilibrium limit

   $$L = \lim_{t\to\infty} x_{\mathrm{bdd}}(t) = \frac{\alpha}{J_0(2/\epsilon)} = \frac{\beta}{J_1(2/\epsilon)}, \qquad |L| = \frac{\sqrt{\alpha^2 + \beta^2}}{\sqrt{J_0(2/\epsilon)^2 + J_1(2/\epsilon)^2}} = \sqrt{\frac{\pi}{\epsilon}}\sqrt{\alpha^2+\beta^2}\left(1 + O(\epsilon)\right). \tag{36}$$

3. **Exact Zero Count & Last Zero:**
   Let $0 < j_{0,1} < j_{0,2} < \cdots$ and $0 < y_{0,1} < y_{0,2} < \cdots$ be the positive zeros of $J_0$ and $Y_0$, with

   $$j_{0,1} = 2.404825557696\dots, \qquad y_{0,1} = 0.893576966279\dots$$

   - **Bounded solution $J_0(s(t))$:** Zeros occur at $t_k = \frac{2}{\epsilon}\ln\frac{2}{\epsilon j_{0,k}}$ for $j_{0,k} < 2/\epsilon$. By McMahon's expansion $j_{0,n} = (n-\frac{1}{4})\pi + \frac{1}{8\pi(n-1/4)} + O(n^{-3})$, the exact number of positive zeros is

     $$N_{\mathrm{bdd}}(\epsilon) = N_{J_0}\!\left(\frac{2}{\epsilon}\right) = \left\lfloor \frac{2}{\pi\epsilon} + \frac{1}{4} - \frac{\epsilon}{16\pi} + O(\epsilon^3) \right\rfloor, \tag{37}$$

     and the **exact last zero** of the bounded solution is

     $$t_*(1, \epsilon) = \frac{2}{\epsilon}\ln\!\left(\frac{2}{\epsilon\, j_{0,1}}\right) = \frac{2}{\epsilon}\ln\frac{1}{\epsilon} - \frac{2\ln(j_{0,1}/2)}{\epsilon} \approx \frac{2}{\epsilon}\ln\frac{1}{\epsilon} - \frac{0.3686603744}{\epsilon} < t^*(1,\epsilon) = \frac{2}{\epsilon}\ln\frac{1}{\epsilon}. \tag{38}$$

   - **Generic (unbounded) solutions $x(t) = A J_0(s) + B Y_0(s)$ ($B \neq 0$):**
     - By Sturm interlacing with $J_0(s)$ (assuming $2/\epsilon \neq j_{0,k}$), there is **always** one zero in $(0, j_{0,1})$, one zero in each of the $N_{J_0}-1$ gaps $(j_{0,k}, j_{0,k+1})$, and $0$ or $1$ zero in $(j_{0,N_{J_0}}, 2/\epsilon)$, hence

       $$N(\epsilon; \alpha, \beta) \in \big\{N_{J_0}(2/\epsilon),\; N_{J_0}(2/\epsilon) + 1\big\}. \tag{39}$$

     - Letting $s_{\min} \in (0, j_{0,1})$ be the smallest positive root of $A J_0(s) + B Y_0(s) = 0$, the **exact last zero** is

       $$t_{\mathrm{last}} = \frac{2}{\epsilon}\ln\!\left(\frac{2}{\epsilon\, s_{\min}}\right) = t^*(1, \epsilon) + \frac{2}{\epsilon}\ln\!\left(\frac{2}{s_{\min}}\right). \tag{40}$$

     - **Subtle relation to Krisner & Troy's $t^*(1, \epsilon)$ ($s = 2$):**
       - For $A/B > -Y_0(2)/J_0(2) \approx -2.27957433$ (generic phase, including $Y_0$ where $s_{\min} = y_{0,1} \approx 0.8936$ and $t_{\mathrm{last}} = t^* + \frac{1.611340}{\epsilon}$), we have $s_{\min} < 2$, so $t_{\mathrm{last}} > t^*$.
       - For $A/B < -2.27957433$ (nearly bounded from one side), $2 < s_{\min} < j_{0,1}$, so the solution IS unbounded ($B \neq 0$) even though its last zero lies in $(t_*, t^*)$ — consistent with Theorem 1.4 being *sufficient* rather than necessary.
       - As $A/B \to +\infty$ (nearly bounded from the opposite side), $s_{\min} \sim 2 e^{-\gamma - \frac{\pi}{2}(A/B)} \to 0^+$, pushing the last zero arbitrarily late: $t_{\mathrm{last}} \sim \frac{2}{\epsilon}\ln\frac{1}{\epsilon} + \frac{2\gamma}{\epsilon} + \frac{\pi}{\epsilon}\frac{A}{B} \to +\infty$ as the tiny linear drift finally drags the near-plateau across zero.

### 5.4 Verified $p = 1$ Numerical Ground-Truth Table

| $\epsilon$ | $s_0 = 2/\epsilon$ | $t^*(1,\epsilon)$ | $t_*(1,\epsilon)$ | $N_{J_0}$ | $N_{x_c}$ | $N_{x_s}$ | $\nu_c = -J_1(s_0)$ | $\nu_s = J_0(s_0)$ | $\theta_{\mathrm{bdd}} \pmod{\pi}$ (rad) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `0.10` | `20` | `46.051702` | `42.365098` | `6` | `7` | `6` | `-0.0668331242` | `+0.1670246643` | `0.38062642` |
| `0.05` | `40` | `119.829291` | `112.456083` | `12` | `13` | `12` | `-0.1260383180` | `+0.0073668906` | `1.51241314` |
| `0.02` | `100` | `391.202301` | `372.769282` | `32` | `32` | `32` | `+0.0771453520` | `+0.0199858503` | `1.82429069` |
| `0.01` | `200` | `921.034037` | `884.168000` | `63` | `64` | `63` | `+0.0543045382` | `-0.0154374399` | `1.29382754` |

---

## 6. Key References

1. **E. V. Krisner and W. C. Troy**, *New insights into the behavior of the classic aging spring problem*, Discrete Contin. Dyn. Syst. **46** (2026), 331–347. `doi:10.3934/dcds.2025102` (Bronze Open Access).
2. **H. Cheng and T. T. Wu**, *An aging spring*, Stud. Appl. Math. **49**(2) (1970), 183–185. `doi:10.1002/sapm1970492183`.
3. **L.-Y. Chen, N. Goldenfeld, and Y. Oono**, *Renormalization group theory for global asymptotic analysis*, Phys. Rev. Lett. **73**(10) (1994), 1311–1315. `doi:10.1103/PhysRevLett.73.1311` (`arXiv:cond-mat/9407024`).
4. **L.-Y. Chen, N. Goldenfeld, and Y. Oono**, *Renormalization group and singular perturbations: Multiple scales, boundary layers, and reductive perturbation theory*, Phys. Rev. E **54**(1) (1996), 376–394. `doi:10.1103/PhysRevE.54.376` (`arXiv:hep-th/9506161`).
5. **T. Kunihiro**, *A geometrical formulation of the renormalization group method for global analysis*, Prog. Theor. Phys. **94**(4) (1995), 503–514. `doi:10.1143/PTP.94.503` (`arXiv:hep-th/9505166`).
6. **R. E. L. DeVille, A. Harkin, M. Holzer, K. Josić, and T. J. Kaper**, *Analysis of a renormalization group method and normal form theory for perturbed ordinary differential equations*, Physica D **237**(8) (2008), 1029–1052. `doi:10.1016/j.physd.2007.12.009`.
7. **E. Kirkinis**, *The renormalization group: A perturbation method for the graduate curriculum*, SIAM Rev. **54**(2) (2012), 374–388. `doi:10.1137/080731967`.
8. **C. M. Bender and S. A. Orszag**, *Advanced Mathematical Methods for Scientists and Engineers*, McGraw-Hill, New York (1978); Springer (1999).
9. **D. W. Jordan and P. Smith**, *Nonlinear Ordinary Differential Equations: An Introduction for Scientists and Engineers*, 4th ed., Oxford University Press (2007).
10. **S. Strogatz**, *Lecture 18: Introduction to WKB Theory* (Cornell MAE 5790 / MATH 4200, 2020), `https://www.youtube.com/watch?v=Z5_wUKbAKC8&t=497s` (cited as Ref. [10] in Krisner & Troy 2026).
11. **E. Hille**, *Non-oscillation theorems*, Trans. Amer. Math. Soc. **64** (1948), 234–252; **P. Hartman**, *Ordinary Differential Equations*, 2nd ed., SIAM (2002); **E. A. Coddington and N. Levinson**, *Theory of Ordinary Differential Equations*, McGraw-Hill (1955).
