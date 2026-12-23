# PC-5807: Post-Conversion Relativistic Kinetic-Energy Decay, Finite-Time Exponent Theory, and Forensic Audit (Partial Result)

## Scope and Honest Status

**Problem:** `PC-005807` (`PC-5807`, *Theoretical prediction of the fluid kinetic-energy decay exponent after strong cosmological phase transitions*, `cosmology` / `inflation-and-the-early-universe`, `open_problem`).

**Primary sources verified from arXiv LaTeX sources:**
1. C. Caprini, R. Jinno, T. Konstandin, A. Roper Pol, H. Rubira, and I. Stomberg, *Gravitational waves from first-order phase transitions: from weak to strong*, JHEP 07 (2025) 217, `doi:10.1007/JHEP07(2025)217`, arXiv:2409.03651 (`main.tex`, `app.tex`).
2. J. Correia, M. Hindmarsh, K. Rummukainen, and D. J. Weir, *Gravitational waves from strong first order phase transitions*, Phys. Rev. D 112 (2025) 12, 123546, `doi:10.1103/8wmq-f635`, arXiv:2505.17824 (`article.tex`).
3. J. Dahl, M. Hindmarsh, K. Rummukainen, and D. J. Weir, *Primordial acoustic turbulence: Three-dimensional simulations and gravitational wave predictions*, Phys. Rev. D 110 (2024) 10, 103512, `doi:10.1103/PhysRevD.110.103512`, arXiv:2407.05826 (`3D_Fluid.tex`).
4. J. Dahl, M. Hindmarsh, K. Rummukainen, and D. J. Weir, *Decay of acoustic turbulence in two dimensions and implications for cosmological gravitational waves*, Phys. Rev. D 106 (2022) 6, 063511, `doi:10.1103/PhysRevD.106.063511`, arXiv:2112.12013 (`2D_Fluid.tex`).

**Honest partial-result scope:** This contribution does **not** prove an exact first-principles closed-form value for the universal 3D nonlinear relativistic turbulent dissipation constant $C_{\mathrm{sh}}$ or for the unrestricted long-time asymptotic decay exponent $b_\infty$ of coupled acoustic-vortical 3D cosmological turbulence starting from multi-bubble collision data (nor does it derive the nonlinear evolution of the vortical fraction $f_T(t)$). Instead, we prove and verify:
- **Theorem 1:** Exact broken-phase bag-EoS conservation identities, a global non-perturbative relativistic entropy-kinetic upper bound $K(t) \le 1 - (\mathcal{S}(t)/\langle E\rangle^{3/4})^{1/c(u_{\max}^2)}$, and the exact linearized acoustic energy invariant $E_{\mathrm{ac}}$ and box-mode oscillation spectrum $\{2 c_s |\mathbf{k}|\}$ (proving $b = 0$ in the linear adiabatic limit).
- **Theorem 2:** Exact 1+1D relativistic Riemann invariants, simple-wave steepening constant $\frac{d\lambda_+}{dv}\big|_{v=0} = \frac{2}{3}$ (exact ratio $\frac{4}{7}$ relative to the non-relativistic $\gamma = \frac{4}{3}$ gas value $\frac{7}{6}$), exact Taub/Rankine-Hugoniot weak-shock entropy jump $\frac{T_1(s_2\gamma_2 v_2 - s_1\gamma_1 v_1)}{\gamma_1 w_1} = \frac{1}{9}(\Delta v)^3 + \frac{\sqrt{3}}{27}(\Delta v)^4 + \frac{2}{27}(\Delta v)^5 + O((\Delta v)^6)$, and exact sawtooth dissipation constants $C_{\mathrm{1D}} = 4$ ($C_{\mathrm{1D}}^{(\xi_L)} = 12\zeta(3)/\pi^3$), $C_{\mathrm{stand}} = 2\sqrt{2}$ ($C_{\mathrm{stand}}^{(\xi_L)} = 6\sqrt{2}\zeta(3)/\pi^3$), together with the explicit uncorrelated-wave benchmark $C_6^{(\xi_L)} = 2\sqrt{6}\zeta(3)/\pi^3$ (explicitly flagged as a toy benchmark, not a 3D turbulence closure).
- **Theorem 3:** Exact dichotomy for the scale-coupled shock-dissipation ODE ($K(t) = K_0(1+\tau/\Delta t_0)^{-b}$ holds identically iff $b = 2(1-\lambda)$ and $\Delta t_0 = b\xi_{L,0}/(C_{\mathrm{sh}}\sqrt{K_0})$, reproducing the scaling relations between $b$ (denoted $\zeta$), $\lambda$, and $\beta$ previously derived by Dahl et al., Phys. Rev. D 106, 063511 (2022) and Phys. Rev. D 110, 103512 (2024)), exact closed-form finite-time fixed-offset projection exponent $b_{\mathrm{eff}}(r,x;b_\infty)$ and its $b_\infty$-independent weak-transition scaling, an exact global non-existence (boundary-escape) theorem for the free-offset fit $K_0[1+\tau/\Delta t_0]^{-b}$ on all concave $\ln K$ profiles (both fixed and free $K_0$), exact small-$x$ Fisher-matrix condition numbers ($\frac{1280}{3x^2}$ for fixed $K_0$ and $\frac{240}{x^2}$ for free $K_0$), and the exact harmonic-oscillation bias bound.
- **Proposition 4:** Exact single-bubble bag-EoS regime classification for all 8 `PC-5807` HPC parameter pairs (showing $(0.15,0.78)$ and $(0.30,0.78)$ are supersonic **hybrids**, not detonations), verification of all 18/18 rows of arXiv:2409.03651 App. B (Table 3, `tab:kappas`) with an erratum identified at $(\alpha, v_w) = (0.05, 0.76)$ (`7.40e-2` printed vs. `7.398e-3` from `bag_espinosa.py` at default `max_step = 0.0005`), a complete forensic audit of `solve.cpp` and all 8 completed HPC shards (`5,907,398` bytes raw; `2,068,278` bytes deterministic `.json.gz`), 13 zero-momentum-frame 1D relativistic shock convergence tests, and 16 instrumented 3D multi-bubble follow-up simulations (`solve_diag.cpp`) testing $E_{\mathrm{ac}}$, entropy monotonicity, resolution convergence, wall-width artifacts, long-time ($20 R_*$) shock onset, multi-seed variance, and larger bubble count ($N_b = 229$).

Every numerical interval bound written with $\le$ is rounded **up** and every bound written with $\ge$ is rounded **down** using `python-flint` (`arb`, `dps = 60`). All symbolic identities and intermediate values are independently checked in `verify.py`.

---

## 1. Setup and Conventions

Consider a perfect relativistic fluid in flat $(3+1)$-dimensional Minkowski space-time with metric $\eta^{\mu\nu} = \mathrm{diag}(1,-1,-1,-1)$ on a periodic cubic torus $\mathbb{T}^3_L$ of side $L$. The energy-momentum tensor is $T^{\mu\nu} = w u^\mu u^\nu - \eta^{\mu\nu} p$, with four-velocity $u^\mu = \gamma(1,\mathbf{v})$, Lorentz factor $\gamma = (1 - v^2)^{-1/2}$, and spatial four-velocity $\mathbf{u} = \gamma\mathbf{v}$ ($u^2 \equiv |\mathbf{u}|^2 = \gamma^2 v^2$).

Under the bag equation of state with $c_s^2 = \frac{1}{3}$ (matching arXiv:2409.03651 Sec. 2.2, labels `wp` and `alpha`, and `src/solve.cpp`):
$$e = e_{\mathrm{th}} + \epsilon, \qquad p = \frac{1}{3} e_{\mathrm{th}} - \epsilon, \qquad w = e + p = \frac{4}{3} e_{\mathrm{th}},$$
with initial symmetric-phase thermal energy density $e_{\mathrm{th},0} = 1$ ($w_n = \frac{4}{3}$) and vacuum energy jump $\epsilon_0 \ge 0$. Hence the strength parameter is
$$\alpha = \frac{\Delta\theta}{3 w_n} = \frac{4\epsilon_0}{3 w_n} = \frac{\epsilon_0}{e_{\mathrm{th},0}}.$$
The conserved variables are $E = T^{00} = w\gamma^2 - p = e_{\mathrm{th}}(1 + \frac{4}{3}u^2) + \epsilon$ and $\mathbf{S} = (T^{0i}) = w\gamma\mathbf{u}$, and the volume-averaged kinetic-energy fraction is
$$K(t) \equiv \frac{\langle w u^2 \rangle}{\langle E \rangle},$$
where $\langle \cdot \rangle \equiv L^{-3}\int_{\mathbb{T}^3_L} (\cdot)\,d^3x$. We write $t_0$ for the post-conversion reference time (in simulations, $t_0 = t_{\mathrm{complete}}$ or later), $\tau \equiv t - t_0 \ge 0$, and $T \equiv t_{\mathrm{end}} - t_0 > 0$.

---

## 2. Theorem 1: Conservation, Relativistic Entropy-Kinetic Bound, and Linear Acoustic Spectrum

**Theorem 1.** Suppose the system is completely in the broken phase ($\epsilon \equiv 0$) for $t \ge t_0$, with periodic boundary conditions on $\mathbb{T}^3_L$ and non-negative thermal energy $e(\mathbf{x},t) > 0$. Then:

1. **(Exact conservation and range.)** The spatial averages $\langle E \rangle$ and $\langle \mathbf{S} \rangle$ are strictly invariant in time ($\frac{d}{dt}\langle E\rangle = 0$, $\frac{d}{dt}\langle \mathbf{S}\rangle = 0$). From initial rest data $\mathbf{u} = \mathbf{0}$ and $e_{\mathrm{th}} = e_{\mathrm{th},0}$, $\langle E\rangle = e_{\mathrm{th},0}(1 + \alpha f_{v,\mathrm{init}})$ where $f_{v,\mathrm{init}} = \langle \epsilon(\cdot, t_{\mathrm{init}})\rangle / \epsilon_0 \in [0,1]$. In the broken phase ($\epsilon \equiv 0$), $E = e + \frac{4}{3}e u^2 = e + w u^2$, so
   $$K(t) = 1 - \frac{\langle e(\cdot,t)\rangle}{\langle E\rangle} \in [0, 1).$$

2. **(Non-perturbative entropy-kinetic upper bound.)** Let $s = a_s e^{3/4}$ ($a_s > 0$; normalize $a_s = 1$) be the proper entropy density and define $\mathcal{S}(t) \equiv \langle e^{3/4}\gamma \rangle$. For any $x \ge 0$, define
   $$\phi(x) \equiv \frac{(1+x)^{1/2}}{(1+\frac{4}{3}x)^{3/4}}, \qquad c(x) \equiv \begin{cases} \frac{3}{8}, & x = 0, \\ \frac{3}{4} - \frac{\ln(1+x)}{2\ln(1+\frac{4}{3}x)}, & x > 0. \end{cases}$$
   Then $c(x)$ is continuous and strictly decreasing on $[0,\infty)$ with range $(\frac{1}{4}, \frac{3}{8}]$. For every $u_{\max} \ge 0$ and every fluid state satisfying $\sup_{\mathbf{x}} |\mathbf{u}(\mathbf{x},t)| \le u_{\max}$ (so $u^2 \le u_{\max}^2$),
   $$\phi(u^2) \le \left(1 + \frac{4}{3}u^2\right)^{-c(u_{\max}^2)}, \qquad 0 \le K(t) \le 1 - \left(\frac{\mathcal{S}(t)}{\langle E\rangle^{3/4}}\right)^{1/c(u_{\max}^2)},$$
   and unconditionally (without any velocity cap, taking $c = \frac{1}{4}$),
   $$\left(1 + \frac{4}{3}u^2\right)^{-3/8} \le \phi(u^2) \le \left(1 + \frac{4}{3}u^2\right)^{-1/4}, \qquad 0 \le K(t) \le 1 - \left(\frac{\mathcal{S}(t)}{\langle E\rangle^{3/4}}\right)^4.$$
   In particular, under the relativistic second law across weak shocks ($\partial_t(s\gamma) + \nabla\cdot(s\gamma\mathbf{v}) \ge 0$, hence $\mathcal{S}(t) \ge \mathcal{S}(t_0)$), the right-hand side furnishes a strictly non-increasing global upper envelope on $K(t)$ for all $t \ge t_0$.

3. **(Linear acoustic energy invariant and box-mode spectrum.)** Expand smooth solutions around uniform rest fluid $e = e_0(1+\delta)$, $\mathbf{v} = O(\delta)$ with $|\delta|, |\mathbf{v}| \ll 1$. To $O(\delta)$, $\partial_\mu T^{\mu\nu} = 0$ reduces to
   $$\partial_t \delta + \frac{4}{3}\nabla\cdot\mathbf{v} = 0, \qquad \partial_t \mathbf{v} + \frac{1}{4}\nabla\delta = 0.$$
   Therefore:
   - (a) The quadratic acoustic energy fraction
     $$E_{\mathrm{ac}}(t) \equiv \frac{1}{2}\left(K(t) + \frac{1}{4}\frac{e_0}{\langle E\rangle}\langle \delta^2\rangle\right)$$
     satisfies $\frac{d}{dt}E_{\mathrm{ac}} = 0$ at leading order $O(\delta^2)$.
   - (b) Writing Fourier modes $\mathbf{v}(\mathbf{x},t) = \sum_{\mathbf{k}} \hat{\mathbf{v}}_{\mathbf{k}}(t) e^{i\mathbf{k}\cdot\mathbf{x}}$ with $\mathbf{k} = \frac{2\pi}{L}\mathbf{n}$ ($\mathbf{n}\in\mathbb{Z}^3$) and decomposing $\hat{\mathbf{v}}_{\mathbf{k}} = \hat{\mathbf{v}}_{L,\mathbf{k}} + \hat{\mathbf{v}}_{T,\mathbf{k}}$ ($\mathbf{k}\times\hat{\mathbf{v}}_{L,\mathbf{k}} = \mathbf{0}$, $\mathbf{k}\cdot\hat{\mathbf{v}}_{T,\mathbf{k}} = 0$), every transverse mode is stationary ($\partial_t \hat{\mathbf{v}}_{T,\mathbf{k}} = 0$), while every nonzero longitudinal mode obeys $\partial_t^2 \hat{\mathbf{v}}_{L,\mathbf{k}} + c_s^2 |\mathbf{k}|^2 \hat{\mathbf{v}}_{L,\mathbf{k}} = 0$ with $c_s = 1/\sqrt{3}$.
   - (c) Each longitudinal mode contributes $|\hat{\mathbf{v}}_{L,\mathbf{k}}(t)|^2 = |\mathbf{a}_{\mathbf{k}}|^2 + |\mathbf{b}_{\mathbf{k}}|^2 + 2\,\mathrm{Re}(\mathbf{a}_{\mathbf{k}}\cdot\mathbf{b}_{\mathbf{k}}^* e^{2i c_s |\mathbf{k}| t})$ to $\langle v^2\rangle$, so $K(t)$ oscillates persistently at the discrete frequency set $\{2 c_s |\mathbf{k}| : \mathbf{k} \in \frac{2\pi}{L}\mathbb{Z}^3\setminus\{0\}\}$ with zero secular decay ($b = 0$).

*Proof.*
(1) Integrating $\partial_t E + \nabla\cdot\mathbf{S} = 0$ and $\partial_t S_j + \partial_i T^{ij} = 0$ over $\mathbb{T}^3_L$ kills all divergence terms by periodicity. Since $e_{\mathrm{th}} > 0$ and $w u^2 = \frac{4}{3}e_{\mathrm{th}}u^2 \ge 0$, $E = e_{\mathrm{th}} + w u^2$ gives $0 \le \langle w u^2\rangle / \langle E\rangle = 1 - \langle e_{\mathrm{th}}\rangle/\langle E\rangle < 1$.

(2) First note $e^{3/4}\gamma = E^{3/4} (1+\frac{4}{3}u^2)^{-3/4}(1+u^2)^{1/2} = E^{3/4}\phi(u^2)$. Let $f(x) \equiv \frac{\ln(1+x)}{\ln(1+\frac{4}{3}x)}$ for $x > 0$. By L'Hôpital's rule, $\lim_{x\to 0^+} f(x) = \frac{3}{4}$ and $\lim_{x\to\infty} f(x) = 1$, so $c(x) = \frac{3}{4} - \frac{1}{2}f(x)$ satisfies $c(0^+) = \frac{3}{8}$ and $c(\infty) = \frac{1}{4}$. Differentiating gives
$$f'(x) = \frac{h(x)}{(1+x)(1+\frac{4}{3}x)[\ln(1+\frac{4}{3}x)]^2}, \qquad h(x) \equiv \left(1+\frac{4}{3}x\right)\ln\left(1+\frac{4}{3}x\right) - \frac{4}{3}(1+x)\ln(1+x).$$
We have $h(0) = 0$ and $h'(x) = \frac{4}{3}\ln\!\left(\frac{1+\frac{4}{3}x}{1+x}\right) > 0$ for all $x > 0$, hence $h(x) > 0$, $f'(x) > 0$, and $c'(x) < 0$ on $(0,\infty)$. Consequently, for all $x \in [0, M]$, $c(M) \le c(x) \le \frac{3}{8}$. Since $\ln\phi(x) = -c(x)\ln(1+\frac{4}{3}x)$ and $\ln(1+\frac{4}{3}x) \ge 0$, we obtain
$$\left(1+\frac{4}{3}x\right)^{-3/8} \le \phi(x) \le \left(1+\frac{4}{3}x\right)^{-c(M)} \le \left(1+\frac{4}{3}x\right)^{-1/4}.$$
Multiplying by $E^{3/4}$ and writing $1+\frac{4}{3}u^2 = E/e$ (with $M = u_{\max}^2$) gives $e^{3/4}\gamma \le e^c E^{3/4 - c}$ for $c = c(u_{\max}^2) \in (\frac{1}{4}, \frac{3}{8}]$ (or $c = \frac{1}{4}$ unconditionally). Note $\frac{4c}{3} + (1 - \frac{4c}{3}) = 1$, so setting $p = \frac{3}{4c} \in [2, 3]$ and $q = \frac{3}{3 - 4c} \in [\frac{3}{2}, 2]$, Hölder's inequality yields
$$\mathcal{S}(t) = \langle e^{3/4}\gamma\rangle \le \langle e^c E^{3/4-c}\rangle \le \langle e^{3/4}\rangle^{4c/3} \langle E^{3/4}\rangle^{1-4c/3} \le \langle e\rangle^c \langle E\rangle^{3/4-c} = (1 - K(t))^c \langle E\rangle^{3/4},$$
where the penultimate inequality uses Jensen's inequality for the concave power $z \mapsto z^{3/4}$ ($\langle e^{3/4}\rangle \le \langle e\rangle^{3/4}$ and $\langle E^{3/4}\rangle \le \langle E\rangle^{3/4}$). Rearranging yields $K(t) \le 1 - (\mathcal{S}(t)/\langle E\rangle^{3/4})^{1/c}$. Setting $c = \frac{1}{4}$ removes the velocity cap.

(3) Substituting $e = e_0(1+\delta)$, $p = \frac{1}{3}e_0(1+\delta)$, $w = \frac{4}{3}e_0(1+\delta)$, $\gamma = 1 + O(\delta^2)$ into $\partial_t(w\gamma^2 - p) + \partial_i(w\gamma^2 v_i) = 0$ and $\partial_t(w\gamma^2 v_j) + \partial_i(w\gamma^2 v_i v_j + p\delta_{ij}) = 0$ gives $e_0\partial_t\delta + \frac{4}{3}e_0\nabla\cdot\mathbf{v} = 0$ and $\frac{4}{3}e_0\partial_t\mathbf{v} + \frac{1}{3}e_0\nabla\delta = 0$, i.e. $\partial_t\delta + \frac{4}{3}\nabla\cdot\mathbf{v} = 0$ and $\partial_t\mathbf{v} + \frac{1}{4}\nabla\delta = 0$. Taking the inner product with $\delta$ and $\mathbf{v}$ and integrating over $\mathbb{T}^3_L$ gives
$$\frac{d}{dt}\left(\frac{4}{3}e_0\langle |\mathbf{v}|^2\rangle + \frac{1}{4}e_0\langle\delta^2\rangle\right) = \frac{8}{3}e_0\left\langle \mathbf{v}\cdot\left(-\frac{1}{4}\nabla\delta\right)\right\rangle + \frac{1}{2}e_0\left\langle \delta\left(-\frac{4}{3}\nabla\cdot\mathbf{v}\right)\right\rangle = -\frac{2}{3}e_0\langle \nabla\cdot(\delta\mathbf{v})\rangle = 0.$$
Since $K = \frac{4}{3}e_0\langle |\mathbf{v}|^2\rangle/\langle E\rangle + O(\delta^3)$, dividing by $2\langle E\rangle$ proves $\frac{d}{dt}E_{\mathrm{ac}} = 0$. In Fourier space, $\partial_t\hat{\delta}_{\mathbf{k}} + \frac{4}{3}i\mathbf{k}\cdot\hat{\mathbf{v}}_{\mathbf{k}} = 0$ and $\partial_t\hat{\mathbf{v}}_{\mathbf{k}} + \frac{1}{4}i\mathbf{k}\hat{\delta}_{\mathbf{k}} = 0$. Projecting orthogonal to $\mathbf{k}$ gives $\partial_t\hat{\mathbf{v}}_{T,\mathbf{k}} = \mathbf{0}$; projecting along $\mathbf{k}$ and differentiating gives $\partial_t^2\hat{\mathbf{v}}_{L,\mathbf{k}} = -\frac{1}{4}i\mathbf{k}(-\frac{4}{3}i\mathbf{k}\cdot\hat{\mathbf{v}}_{L,\mathbf{k}}) = -\frac{1}{3}|\mathbf{k}|^2\hat{\mathbf{v}}_{L,\mathbf{k}}$. Writing $\hat{\mathbf{v}}_{L,\mathbf{k}}(t) = \mathbf{a}_{\mathbf{k}} e^{i c_s |\mathbf{k}| t} + \mathbf{b}_{\mathbf{k}} e^{-i c_s |\mathbf{k}| t}$ yields the exact $2 c_s |\mathbf{k}|$ kinetic-energy oscillation. $\square$

*Numerical bounds on $c(M)$ and $1/c(M)$ with $M = u_{\max}^2$ (outward-rounded via `flint`, `dps = 60`):*
- $M = 0.1$: $c(M) \ge 0.3692562$, $1/c(M) \le 2.7081469$.
- $M = 0.5$: $c(M) \ge 0.3531276$, $1/c(M) \le 2.8318371$.
- $M = 1.0$: $c(M) \ge 0.3409660$, $1/c(M) \le 2.9328434$.
- $M = 4.0$ ($u_{\max} = 2$): $c(M) \ge 0.3140333$, $1/c(M) \le 3.1843757$. (Evaluating $c$ at $u_{\max}^2$ rather than $u_{\max}$ is necessary for $u_{\max} > 1$: for a uniform broken-phase state with $|\mathbf{u}| = u_{\max} = 2$, $u^2 = 4$, equality holds at $c(4)$ with $K = 16/19$ and $\phi(4) = \sqrt{5}/(19/3)^{3/4}$, whereas substituting $c(2)$ violates both inequalities.)

*(Remark: for a pure single-direction traveling wave, $\delta = \frac{4}{\sqrt{3}}v + O(v^2)$, so $\frac{1}{4}\langle\delta^2\rangle = \frac{4}{3}\langle v^2\rangle = K$, hence $E_{\mathrm{ac}} = K$ identically while eliminating the $2 c_s k$ oscillation of standing/superposed waves.)*

---

## 3. Theorem 2: Relativistic Simple-Wave Steepening, Weak-Shock Entropy Law, and Sawtooth Benchmarks

**Theorem 2.** For a (1+1)-dimensional perfect relativistic fluid with $p = e/3$ ($c_s = 1/\sqrt{3}$):

1. **(Exact Riemann invariants and steepening constant.)** Define rapidity $\eta = \operatorname{artanh}(v)$ and $J_\pm \equiv \eta \pm \frac{\sqrt{3}}{4}\ln e$. Smooth solutions of $\partial_t T^{\mu\nu} = 0$ satisfy $(\partial_t + \lambda_\pm \partial_x) J_\pm = 0$ with characteristic speeds $\lambda_\pm = \frac{v \pm c_s}{1 \pm v c_s}$. On a right-moving simple wave ($J_- \equiv \text{const}$),
   $$\left.\frac{d\lambda_+}{dv}\right|_{J_-} = \frac{1 - c_s^2}{(1 + v c_s)^2} = \frac{2}{v^2 + 2\sqrt{3}v + 3}, \qquad \left.\frac{d\lambda_+}{dv}\right|_{v=0} = \frac{2}{3}.$$
   Hence a small-amplitude sinusoidal wave $v(x,0) = v_0\sin(kx)$ forms its first shock at
   $$t_{\mathrm{sh}}^{\mathrm{rel}} = \frac{3}{2 k v_0}$$
   (and reaches peak finite-gradient steepness at $\frac{\pi}{2} t_{\mathrm{sh}}^{\mathrm{rel}}$), a factor of $\frac{7}{4}$ longer than the non-relativistic $\gamma = \frac{4}{3}$ ideal-gas value $t_{\mathrm{sh}}^{\mathrm{NR}} = \frac{6}{7 k v_0}$, because $c_s$ is strictly constant and steepening comes solely from relativistic velocity addition.

2. **(Exact Taub/Rankine-Hugoniot jump and weak-shock entropy production.)** Across a stationary shock separating upstream state $(e_1, v_1)$ ($v_1 > c_s$) and downstream state $(e_2, v_2)$ ($v_2 < c_s$), exact energy-momentum conservation yields
   $$v_1 v_2 = c_s^2 = \frac{1}{3}, \qquad \frac{e_2}{e_1} = \frac{v_1(1-v_2^2)}{v_2(1-v_1^2)} = \frac{1 - 9 v_1^2}{3(v_1^2 - 1)}.$$
   In terms of the Lorentz-invariant relative velocity jump $\Delta v \equiv \frac{v_1 - v_2}{1 - v_1 v_2} > 0$, we have $v_1 = \frac{\Delta v + \sqrt{\Delta v^2 + 3}}{3}$ and $v_2 = \frac{1}{3v_1}$, and the exact proper entropy-flux jump satisfies
   $$\ln\!\left(\frac{s_2\gamma_2 v_2}{s_1\gamma_1 v_1}\right) = \frac{\sqrt{3}}{9}(\Delta v)^3 + \frac{\sqrt{3}}{18}(\Delta v)^5 + O((\Delta v)^7),$$
   $$\frac{T_1(s_2\gamma_2 v_2 - s_1\gamma_1 v_1)}{\gamma_1 w_1} = \frac{T_1\big[s_2\gamma_{2,\mathrm{lab}}(v_1 - v_{2,\mathrm{lab}}) - s_1 v_1\big]}{w_1} = v_1\!\left(\frac{s_2\gamma_2 v_2}{s_1\gamma_1 v_1} - 1\right) = \frac{1}{9}(\Delta v)^3 + \frac{\sqrt{3}}{27}(\Delta v)^4 + \frac{2}{27}(\Delta v)^5 + O((\Delta v)^6),$$
   where $v_{2,\mathrm{lab}} = \frac{v_1 - v_2}{1 - v_1 v_2} = \Delta v$ and $\gamma_{2,\mathrm{lab}} = (1 - v_{2,\mathrm{lab}}^2)^{-1/2}$ denote the downstream velocity and Lorentz factor in the upstream-fluid rest frame.

3. **(Exact sawtooth decay laws and $M$-wave benchmark.)** In the weak-shock zero-momentum-frame Burgers limit $\partial_t v + (c_s + \frac{2}{3}v)\partial_x v = 0$ on a periodic interval of period $\Lambda$:
   - A single right-moving periodic sawtooth wave of jump $\Delta v = 2A$ has $K = \frac{4}{3}\langle v^2\rangle = \frac{4}{9}A^2$, dissipates at rate $\frac{dK}{dt} = -\frac{4}{27}\frac{(\Delta v)^3}{\Lambda} = -4\frac{K^{3/2}}{\Lambda}$, and decays exactly as $K(t) = \frac{\Lambda^2}{4(t + \Delta t_0)^2}$ (exponent $b = 2$, constant $C_{\mathrm{1D}}^{(\Lambda)} = 4$). Since a sawtooth has Fourier power $|v_n|^2 \propto n^{-2}$ at $k_n = 2\pi n/\Lambda$, its longitudinal integral scale is $\xi_L = \frac{\sum_{n\ge 1} n^{-2}/k_n}{\sum_{n\ge 1} n^{-2}} = \frac{3\zeta(3)}{\pi^3}\Lambda$, yielding
     $$C_{\mathrm{1D}}^{(\xi_L)} = \frac{12\zeta(3)}{\pi^3} \in [0.4652181552,\, 0.4652181553].$$
   - A symmetric standing sawtooth (two equal uncorrelated counter-propagating waves, each carrying energy $K/2$) satisfies $\frac{dK}{dt} = -2\sqrt{2}\frac{K^{3/2}}{\Lambda}$ ($C_{\mathrm{stand}}^{(\Lambda)} = 2\sqrt{2}$), giving
     $$C_{\mathrm{stand}}^{(\xi_L)} = \frac{6\sqrt{2}\zeta(3)}{\pi^3} \in [0.3289589122,\, 0.3289589123].$$
   - *(Benchmark, not a 3D turbulence closure.)* For $M$ equal uncorrelated directional sawtooth waves each carrying energy $K/M$, $\frac{dK}{dt} = -\frac{4}{\sqrt{M}}\frac{K^{3/2}}{\Lambda}$. At $M = 6$ (three orthogonal axis pairs $\pm x, \pm y, \pm z$):
     $$C_6^{(\Lambda)} = \frac{4}{\sqrt{6}}, \qquad C_6^{(\xi_L)} = \frac{2\sqrt{6}\zeta(3)}{\pi^3} \in [0.1899245165,\, 0.1899245166].$$

*Proof.*
(1) In the instantaneous rest frame ($v = 0, \gamma = 1$), $\partial_t T^{\mu\nu} = 0$ reduces to $\partial_t\ln e + \frac{4}{3}\partial_x v = 0$ and $\frac{4}{3}\partial_t v + \frac{1}{3}\partial_x\ln e = 0$. Taking $\frac{\sqrt{3}}{4}$ times the first equation plus/minus $\frac{3}{4}$ times the second gives $(\partial_t \pm c_s\partial_x)(\frac{\sqrt{3}}{4}\ln e \pm v) = 0$, i.e. $(\partial_t \pm c_s\partial_x)J_\pm = 0$ at $v = 0$. By Lorentz invariance of the rapidity $\eta$ (additive under boosts), the scalar $\ln e$, and the characteristic velocities $\lambda_\pm = \tanh(\eta \pm \operatorname{artanh} c_s) = \frac{v \pm c_s}{1 \pm v c_s}$, this holds in every inertial frame. When $J_- = \text{const}$, $\lambda_+$ depends solely on $v$, with $\frac{d\lambda_+}{dv} = \frac{(1+vc_s) - c_s(v+c_s)}{(1+vc_s)^2} = \frac{1-c_s^2}{(1+vc_s)^2} = \frac{2}{v^2 + 2\sqrt{3}v + 3}$, evaluating to $\frac{2}{3}$ at $v = 0$. Characteristics cross first at the inflection point of $v(x,0) = v_0\sin(kx)$ where $\partial_x\lambda_+ = -\frac{2}{3} k v_0$, giving $t_{\mathrm{sh}}^{\mathrm{rel}} = 3/(2 k v_0)$.

(2) Equating $T^{0x} = \frac{4}{3}e\gamma^2 v$ and $T^{xx} = \frac{4}{3}e\gamma^2 v^2 + \frac{1}{3}e$ across the shock gives $e_2/e_1 = \frac{v_1(1-v_2^2)}{v_2(1-v_1^2)}$ and $\frac{4 v_1^2 + (1-v_1^2)}{v_1} = \frac{4 v_2^2 + (1-v_2^2)}{v_2}$, i.e. $3v_1 + v_1^{-1} = 3v_2 + v_2^{-1}$, or $(v_1 - v_2)(3 - (v_1 v_2)^{-1}) = 0$. For a non-trivial shock ($v_1 \ne v_2$), $v_1 v_2 = \frac{1}{3}$. Substituting $v_2 = 1/(3v_1)$ into $\Delta v = \frac{v_1 - v_2}{1 - v_1 v_2} = \frac{3}{2}(v_1 - \frac{1}{3v_1})$ gives $3v_1^2 - 2\Delta v\,v_1 - 1 = 0$, whose positive root is $v_1 = \frac{\Delta v + \sqrt{\Delta v^2 + 3}}{3}$. In the upstream-fluid rest frame, $v_{2,\mathrm{lab}} = \Delta v$ satisfies $v_1 - v_{2,\mathrm{lab}} = \frac{v_2(1-v_1^2)}{1-v_1 v_2}$ and $\gamma_{2,\mathrm{lab}} = \gamma_1\gamma_2(1-v_1 v_2)$, hence $\gamma_{2,\mathrm{lab}}(v_1 - v_{2,\mathrm{lab}}) = \gamma_2 v_2 / \gamma_1$. Using $T_1 s_1 = w_1$ (for $p = e/3$), this yields $\frac{T_1(s_2\gamma_2 v_2 - s_1\gamma_1 v_1)}{\gamma_1 w_1} = \frac{T_1[s_2\gamma_{2,\mathrm{lab}}(v_1 - v_{2,\mathrm{lab}}) - s_1 v_1]}{w_1} = v_1\big(\frac{s_2\gamma_2 v_2}{s_1\gamma_1 v_1} - 1\big) = v_1\big((e_2/e_1)^{3/4}\frac{\gamma_2 v_2}{\gamma_1 v_1} - 1\big)$. Expanding $\ln\!\big((e_2/e_1)^{3/4}\frac{\gamma_2 v_2}{\gamma_1 v_1}\big)$ and $v_1\big((e_2/e_1)^{3/4}\frac{\gamma_2 v_2}{\gamma_1 v_1} - 1\big)$ in powers of $\Delta v$ gives the stated series (equivalences and series verified symbolically to $O((\Delta v)^7)$ and $O((\Delta v)^6)$, respectively, in `verify.py`).

(3) On a right-moving simple wave, $\frac{T_1(s_2\gamma_2 v_2 - s_1\gamma_1 v_1)}{\gamma_1 w_1} = \frac{1}{9}(\Delta v)^3 + O((\Delta v)^4)$ gives $\frac{d}{dt}(\langle E\rangle E_{\mathrm{ac}}) = -\frac{1}{9}\frac{w_0}{\Lambda}(\Delta v)^3$ (equivalently $\frac{d}{dt}(e_0 E_{\mathrm{ac}}) = -\frac{1}{9}\frac{w_0}{\Lambda}(\Delta v)^3$ at leading order $\langle E\rangle = e_0 + O(v^2)$), matching Burgers dissipation for $a = \frac{2}{3}$ ($\frac{d}{dt}\int v^2 dx = -\frac{a}{6}(\Delta v)^3 = -\frac{1}{9}(\Delta v)^3$). Dividing by $e_0$ ($w_0/e_0 = \frac{4}{3}$) gives $\frac{dK}{dt} = -\frac{4}{27}\frac{(\Delta v)^3}{\Lambda}$. For a periodic sawtooth $v(x) = 2A(x/\Lambda)$ on $[-\Lambda/2, \Lambda/2)$, $\Delta v = 2A$ and $K = \frac{4}{3}\langle v^2\rangle = \frac{4}{9}A^2$, so $\Delta v = 3 K^{1/2}$ and $\frac{dK}{dt} = -\frac{4}{27}(27 K^{3/2})/\Lambda = -4 K^{3/2}/\Lambda$. Integrating $\frac{d}{dt}(K^{-1/2}) = 2/\Lambda$ yields $K(t) = \Lambda^2/[4(t+\Delta t_0)^2]$. The Fourier coefficients satisfy $v_n \propto (-1)^n / n$, so $\xi_L / \Lambda = \frac{\sum_{n\ge 1} n^{-2}/(2\pi n)}{\sum_{n\ge 1} n^{-2}} = \frac{\zeta(3)}{2\pi(\pi^2/6)} = \frac{3\zeta(3)}{\pi^3} \in [0.1163045388,\, 0.1163045389]$. For $M$ equal uncorrelated waves each with energy $K_j = K/M$, $\frac{dK}{dt} = \sum_{j=1}^M (-4 K_j^{3/2}/\Lambda) = -4 M (K/M)^{3/2}/\Lambda = -\frac{4}{\sqrt{M}} K^{3/2}/\Lambda$; setting $M = 2$ and $M = 6$ gives $C_{\mathrm{stand}}$ and $C_6$. $\square$

---

## 4. Theorem 3: Self-Similar Closure, Finite-Time Exponent Formula, Non-Existence, and Conditioning

**Theorem 3.** Let $\tau = t - t_0 \in [0, T]$ with $T > 0$, and normalize $u = \tau/T \in [0, 1]$.

1. **(Scale-coupled dissipation ODE and exact power-law dichotomy.)** For any continuous $\xi_L(t) > 0$ and constant $C_{\mathrm{sh}} > 0$, the unique positive solution to $\frac{dK}{dt} = -C_{\mathrm{sh}} K^{3/2}/\xi_L(t)$ with $K(t_0) = K_0 > 0$ is
   $$K(t)^{-1/2} - K_0^{-1/2} = \frac{C_{\mathrm{sh}}}{2}\int_{t_0}^{t} \frac{dt'}{\xi_L(t')}.$$
   If $\xi_L(t) = \xi_{L,0}(1 + \tau/\Delta t_0)^\lambda$ with $0 \le \lambda < 1$ and $\Delta t_0 > 0$, then $K(t) = K_0(1 + \tau/\Delta t_0)^{-b}$ holds for all $\tau \ge 0$ **if and only if**
   $$b = 2(1 - \lambda) \qquad \text{and} \qquad \Delta t_0 = \frac{b\,\xi_{L,0}}{C_{\mathrm{sh}}\sqrt{K_0}}.$$
   In particular, combining with a conserved low-$k$ spectral invariant $K\xi_L^{\beta+1} = \text{const}$ (cf. arXiv:2505.17824 Sec. 5.1, where dimensionless velocity power scales as $k^{\beta+1}$ for $k \ll \xi_L^{-1}$) gives $\lambda = \frac{2}{\beta+3}$ and $b = \frac{2(\beta+1)}{\beta+3}$, recovering $(\lambda, b) = (\frac{2}{7}, \frac{10}{7})$ for the analytic causal tail ($\beta = 4$), $(\frac{2}{5}, \frac{6}{5})$ for the Saffman tail ($\beta = 2$), and $(0, 2)$ for box-saturated constant $\xi_L$ ($\beta \to \infty$). These scaling relations between the kinetic-energy decay exponent $b$ (denoted $\zeta$ in their notation), the integral-scale growth exponent $\lambda$, and the low-$k$ spectral slope $\beta$---namely the invariant $\mathcal{E} L^{\beta+1} = \mathrm{const.}$, the power laws $\mathcal{E}(t) = \mathcal{E}_0(1 + Ct/t_s)^{-\zeta}$ and $L(t) = L_0(1 + Ct/t_s)^\lambda$ with $\zeta = \frac{2(\beta+1)}{\beta+3}$ and $\lambda = \frac{2}{\beta+3}$, and the algebraic relations $\lambda(\beta+1) - \zeta = 0$ and $\zeta - 2(1-\lambda) = 0$---were previously derived by J. Dahl, M. Hindmarsh, K. Rummukainen, and D. J. Weir, *Phys. Rev. D* **110**, 103512 (2024) (arXiv:2407.05826, Eq. (83) and Eqs. (92)--(95); see also Eqs. (42)--(51) for their steady 1D Burgers-type relativistic shock-profile reduction, shock velocity, and shock width) and in their 2D precursor, *Phys. Rev. D* **106**, 063511 (2022) (arXiv:2112.12013, Eqs. (51)--(52), alongside Eq. (50) and Eqs. (53)--(54)).

2. **(Finite-time fixed-offset projection exponent.)** Suppose $K_{\mathrm{true}}(\tau) = K_0(1 + \tau/\Delta t_{\mathrm{p}})^{-b_\infty}$ ($b_\infty > 0$, $\Delta t_{\mathrm{p}} = \frac{b_\infty\xi_{L,0}}{C_{\mathrm{sh}}\sqrt{K_0}}$) is fitted in $L^2(\ln K)$ on $\tau \in [0, T]$ by the fixed-offset power law $K_0(1 + \tau/t_0)^{-b}$ (matching arXiv:2409.03651 Sec. 4.2, label `decay`, where $\Delta t_0 = t_0$). Writing $r \equiv T/t_0 > 0$, $x \equiv T/\Delta t_{\mathrm{p}} > 0$, and $\ell_s(u) \equiv \ln(1 + su)$, the unique minimizer is
   $$b_{\mathrm{eff}}(r, x; b_\infty) = b_\infty \frac{\langle \ell_r, \ell_x \rangle}{\|\ell_r\|^2} \quad (\text{fixed } K_0), \qquad b_{\mathrm{eff,free}}(r, x; b_\infty) = b_\infty \frac{\operatorname{Cov}(\ell_r, \ell_x)}{\operatorname{Var}(\ell_r)} \quad (\text{free } K_0).$$
   In the weak-transition limit $\alpha \to 0$ (where $K_0 = O(\alpha^2)$ and $x = \frac{C_{\mathrm{sh}} T\sqrt{K_0}}{b_\infty\xi_{L,0}} \to 0^+$), $b_\infty$ **cancels identically**:
   $$b_{\mathrm{eff}} = C_{\mathrm{sh}}\frac{T\sqrt{K_0(\alpha, v_w)}}{\xi_{L,0}(\alpha, v_w)}\,\Phi(r) + O(K_0), \qquad \Phi(r) \equiv \frac{\int_0^1 u\ln(1+ru)\,du}{\int_0^1 [\ln(1+ru)]^2\,du},$$
   with elementary closed forms $I_0(r) = \frac{1+r}{r}\ln(1+r) - 1$, $I_1(r) = \frac{2r - r^2 + 2(r^2-1)\ln(1+r)}{4r^2}$, $I_2(r) = \frac{2r + (r+1)\ln^2(1+r) - 2(r+1)\ln(1+r)}{r}$, $\Phi(r) = I_1(r)/I_2(r)$, $\Phi_{\mathrm{free}}(r) = (I_1(r) - \frac{1}{2}I_0(r))/(I_2(r) - I_0(r)^2)$, and small-$r$ expansions
   $$r\Phi(r) = 1 + \frac{3}{8}r - \frac{11}{160}r^2 + \frac{13}{384}r^3 + O(r^4), \qquad r\Phi_{\mathrm{free}}(r) = 1 + \frac{1}{2}r - \frac{1}{15}r^2 + \frac{1}{30}r^3 + O(r^4).$$

3. **(Global non-existence of a finite minimizer for the free-offset fit $K_0[1+\tau/\Delta t_0]^{-b}$.)** Write $g(u) \equiv -\ln(K(uT)/K_0)$ and $x \equiv T/\Delta t_0 > 0$.
   - (a) *Fixed $K_0$:* Suppose $g \in C([0,1])$ satisfies $g(0) = 0$, $g \ge 0$, $g \not\equiv 0$, and $g(u)/u$ is non-decreasing on $(0,1]$ (in particular, any convex $g$ with $g(0) = 0$, including pure exponential decay $K_0 e^{-\gamma\tau}$ and accelerating shock-onset decay). Then for **every** $(b, x) \in [0,\infty) \times (0,\infty)$,
     $$J(b, x) \equiv \int_0^1 \big(g(u) - b\ln(1+xu)\big)^2\,du > \|g\|^2 - 3\langle g, u\rangle^2 = \inf_{b \ge 0,\, x > 0} J(b, x).$$
     Thus no finite minimizer $(b, \Delta t_0) \in [0,\infty) \times (0,\infty)$ exists; every minimizing sequence satisfies $b \to +\infty$, $\Delta t_0 \to +\infty$, and $b/\Delta t_0 \to \frac{3}{T}\langle g, u\rangle$.
   - (b) *Free $K_0$:* Suppose $g \in C^2([0,1])$ is convex ($g'' \ge 0$) with $\operatorname{Cov}(g, u) > 0$ (strictly positive linear trend, as for any pure exponential or accelerating-decay profile). Then for **every** $x > 0$ (constraining $b \ge 0$),
     $$R^2_{\mathrm{free},+}(x) \equiv \frac{[\max(0, \operatorname{Cov}(g, \ell_x))]^2}{\operatorname{Var}(g)\operatorname{Var}(\ell_x)} < \frac{\operatorname{Cov}(g, u)^2}{\operatorname{Var}(g)\operatorname{Var}(u)} = \lim_{x\to 0^+} R^2_{\mathrm{free},+}(x),$$
     so again no finite minimizer $(K_0, b, \Delta t_0) \in (0,\infty) \times [0,\infty) \times (0,\infty)$ exists.

4. **(Exact Fisher-matrix conditioning degeneracy.)** For $x = T/\Delta t_0 \to 0^+$, the normalized $2\times 2$ Gauss-Newton Gram matrix $G_{\mathrm{norm}}^{(2)}$ of $(\ell_x(u),\, \frac{xu}{1+xu})$ on $[0,1]$ (fixed $K_0$) and the centered correlation matrix $G_{\mathrm{norm}}^{(3)}$ (free $K_0$) satisfy
   $$\det(G_{\mathrm{norm}}^{(2)}) = \frac{3}{320}x^2 - \frac{47}{3840}x^3 + O(x^4), \qquad \kappa(G_{\mathrm{norm}}^{(2)}) = \frac{1280}{3x^2} + \frac{15040}{27x} + O(1),$$
   $$\det(G_{\mathrm{norm}}^{(3)}) = \frac{1}{60}x^2 - \frac{1}{60}x^3 + O(x^4), \qquad \kappa(G_{\mathrm{norm}}^{(3)}) = \frac{240}{x^2} + \frac{240}{x} + O(1).$$
   Moreover, for $f \equiv -g = \ln(K/K_0)$, the local curvature functionals detecting repulsion from $x = 0^+$ are $Q_{\mathrm{fix}}(f) \equiv \langle f, u^2 - \frac{3}{4}u\rangle = -\langle g, u^2 - \frac{3}{4}u\rangle$ (fixed $K_0$, evaluating to $+\frac{1}{160}x^2 - \frac{1}{180}x^3 + \frac{1}{224}x^4 + O(x^5)$ for $g = \ell_x$) and $Q_{\mathrm{free}}(f) \equiv \langle f, u^2 - u + \frac{1}{6}\rangle = -\langle g, u^2 - u + \frac{1}{6}\rangle$ (free $K_0$, evaluating to $+\frac{1}{360}x^2 - \frac{1}{360}x^3 + \frac{1}{420}x^4 + O(x^5)$ for $g = \ell_x$).

5. **(Harmonic-oscillation bias bound.)** If $g(u)$ contains an additive acoustic standing-wave term $A\cos(\omega T u + \phi)$, the induced error in the fixed-offset fitted exponent is exactly
   $$\delta b = \frac{A\int_0^1 \cos(\omega T u + \phi)\ln(1+ru)\,du}{\|\ell_r\|^2}, \qquad |\delta b| \le \frac{|A|}{\|\ell_r\|}$$
   by Cauchy-Schwarz (and analogously $|\delta b_{\mathrm{free}}| \le |A|/\sqrt{\operatorname{Var}(\ell_r)}$ for free $K_0$).

*Proof.*
(1) Separate variables in $K^{-3/2} dK = -C_{\mathrm{sh}}\xi_L(t)^{-1}dt$ to obtain $-2(K^{-1/2} - K_0^{-1/2}) = -C_{\mathrm{sh}}\int_{t_0}^t \xi_L(t')^{-1}dt'$. For $\xi_L = \xi_{L,0}(1+\tau/\Delta t_0)^\lambda$ ($0 \le \lambda < 1$),
$$K(\tau)^{-1/2} = K_0^{-1/2} + \frac{C_{\mathrm{sh}}\Delta t_0}{2\xi_{L,0}(1-\lambda)}\left[\left(1 + \frac{\tau}{\Delta t_0}\right)^{1-\lambda} - 1\right].$$
This equals $K_0^{-1/2}(1+\tau/\Delta t_0)^{b/2}$ for all $\tau \ge 0$ iff $b/2 = 1-\lambda$ and $\frac{C_{\mathrm{sh}}\Delta t_0}{2\xi_{L,0}(1-\lambda)} = K_0^{-1/2}$, i.e. $b = 2(1-\lambda)$ and $\Delta t_0 = \frac{b\xi_{L,0}}{C_{\mathrm{sh}}\sqrt{K_0}}$. Combining $K \propto \xi_L^{-(\beta+1)}$ with $K \propto t^{-b}$ and $\xi_L \propto t^\lambda$ yields $b = (\beta+1)\lambda = 2(1-\lambda)$, hence $\lambda = \frac{2}{\beta+3}$ and $b = \frac{2(\beta+1)}{\beta+3}$.

(2) Immediate $L^2$-projection onto $\ell_r$ (and centered $\ell_r - \bar{\ell}_r$). Expanding $\ell_x(u) = xu - \frac{1}{2}x^2 u^2 + O(x^3)$ cancels $b_\infty$ against $1/b_\infty$ in $b_\infty x = \frac{C_{\mathrm{sh}} T\sqrt{K_0}}{\xi_{L,0}}$. The elementary integrals $I_0, I_1, I_2$ and their series are verified symbolically in `verify.py`.

(3)(a) Minimizing $J(b,x)$ over $b \ge 0$ for fixed $x > 0$ gives $J^*(x) = \|g\|^2 - \langle g, \ell_x\rangle^2/\|\ell_x\|^2$ (since $g \ge 0, \ell_x > 0$ implies $\langle g, \ell_x\rangle > 0$). For every $x > 0$, $\ell_x(u)/u = \ln(1+xu)/u$ is strictly decreasing on $(0,1]$ because $\frac{d}{du}(\ell_x(u)/u) = \frac{xu/(1+xu) - \ln(1+xu)}{u^2} < 0$. Since $g(u)/u$ is non-decreasing on $(0,1]$, Chebyshev's integral inequality with respect to the probability measure $d\nu(u) = 3u^2\,du$ gives
$$\langle g, \ell_x\rangle = \int_0^1 \frac{g(u)}{u}\frac{\ell_x(u)}{u}\,u^2\,du \le 3\left(\int_0^1 g(u)u\,du\right)\left(\int_0^1 u\ell_x(u)\,du\right) = 3\langle g, u\rangle\langle u, \ell_x\rangle.$$
Because $u$ and $\ell_x(u)$ are linearly independent on $[0,1]$ for every $x > 0$, strict Cauchy-Schwarz gives $\langle u, \ell_x\rangle < \|u\|\|\ell_x\| = \frac{1}{\sqrt{3}}\|\ell_x\|$. Since $g \ge 0, g \not\equiv 0$ implies $\langle g, u\rangle > 0$, we obtain $\langle g, \ell_x\rangle/\|\ell_x\| < \sqrt{3}\langle g, u\rangle$ strictly for every $x > 0$. Meanwhile, $\lim_{x\to 0^+} \ell_x(u)/\|\ell_x\| = \sqrt{3}\,u$ uniformly on $[0,1]$, so $\inf_{b\ge 0, x>0} J(b,x) = \|g\|^2 - 3\langle g, u\rangle^2$ is strictly unattainable at any finite $(b, x)$.

(3)(b) Let $h_x(u) \equiv \ell_x(u) - P_{\mathrm{span}\{1,u\}}\ell_x(u)$ be the $L^2$-residual of $\ell_x$ orthogonalized against affine functions. Since $h_x''(u) = \ell_x''(u) = -x^2/(1+xu)^2 < 0$ everywhere on $(0,1)$, $h_x$ is strictly concave, so by Rolle's theorem $h_x$ has at most two zeros on $[0,1]$. Orthogonality to $1$ and $u$ forces exactly two interior zeros $0 < z_1 < z_2 < 1$, with $h_x < 0$ on $(0,z_1)$, $h_x > 0$ on $(z_1,z_2)$, and $h_x < 0$ on $(z_2,1)$. Let $H_1(u) = \int_0^u h_x(s)\,ds$ and $H_2(u) = \int_0^u H_1(s)\,ds$. Orthogonality yields $H_1(0) = H_1(1) = 0$ and $H_2(0) = H_2(1) = 0$. Since $H_1$ decreases on $(0,z_1)$, increases on $(z_1,z_2)$, and decreases on $(z_2,1)$, $H_1$ has a unique zero $w \in (z_1,z_2)$ with $H_1 < 0$ on $(0,w)$ and $H_1 > 0$ on $(w,1)$. Hence $H_2$ strictly decreases on $(0,w)$ and strictly increases on $(w,1)$, proving $H_2(u) < 0$ strictly for all $u \in (0,1)$. Integrating by parts twice yields
$$\langle g, h_x\rangle = \int_0^1 g''(u) H_2(u)\,du \le 0$$
for every convex $g \in C^2([0,1])$. Therefore,
$$\operatorname{Cov}(g, \ell_x) = \langle g, P_{u-1/2}\ell_x\rangle + \langle g, h_x\rangle \le \frac{\operatorname{Cov}(g, u)\operatorname{Cov}(u, \ell_x)}{\operatorname{Var}(u)} < \operatorname{Cov}(g, u)\sqrt{\frac{\operatorname{Var}(\ell_x)}{\operatorname{Var}(u)}},$$
where the final strict inequality is Cauchy-Schwarz together with $\operatorname{Cov}(g,u) > 0$ and linear independence of $1, u, \ell_x$. Since the right-hand side is strictly positive, taking $\max(0, \cdot)$ and squaring gives $R^2_{\mathrm{free},+}(x) < R^2_{\mathrm{free},+}(0^+)$ for every $x > 0$ (while minimizing sequences escape to $b \to +\infty, \Delta t_0 \to +\infty$ with $b/\Delta t_0 \to \frac{12}{T}\operatorname{Cov}(g,u)$).

(4) Direct integration of $\ell_x(u) = \ln(1+xu)$ and $\frac{xu}{1+xu}$ and series expansion (exact rational coefficients verified symbolically in `verify.py`). Note that for any $2\times 2$ correlation matrix with unit diagonal and determinant $D$, the eigenvalues are $1 \pm \sqrt{1 - D}$, giving $\kappa = \frac{1+\sqrt{1-D}}{1-\sqrt{1-D}} = \frac{4}{D} - 2 + O(D)$.

(5) Linearity of $L^2$-projection plus Cauchy-Schwarz. $\square$

*(Exact numerical values of $\Phi(r)$ at the two HPC window ratios, outward-rounded via `flint`:*
- $r = 1.682$ ($v_w = 0.40$): $\Phi(r) \in [0.9024802,\, 0.9024803]$, $\Phi_{\mathrm{free}}(r) \in [1.0300997,\, 1.0300999]$.
- $r = 3.279$ ($v_w = 0.78$): $\Phi(r) \in [0.5829181,\, 0.5829183]$, $\Phi_{\mathrm{free}}(r) \in [0.7122328,\, 0.7122329]$.)

---

## 5. Proposition 4: Exact Single-Bubble Classification, Table 3 Erratum, and All-8-Shard + Follow-Up Audit

### 5.1 Exact Bag-EoS Single-Bubble Classification and arXiv:2409.03651 Erratum

For the bag EoS ($c_s^2 = \frac{1}{3}$), the Chapman-Jouguet velocity separating supersonic deflagrations (hybrids) from weak detonations is
$$v_{\mathrm{CJ}}(\alpha) = \frac{1/\sqrt{3} + \sqrt{\alpha^2 + 2\alpha/3}}{1 + \alpha}.$$
Outward-rounded `flint` intervals for the four `PC-5807` strengths:
- $\alpha = 0.01$: $v_{\mathrm{CJ}} \in [0.65307922,\, 0.65307923] < 0.78$ (weak detonation).
- $\alpha = 0.06$: $v_{\mathrm{CJ}} \in [0.74165698,\, 0.74165699] < 0.78$ (weak detonation).
- $\alpha = 0.15$: $v_{\mathrm{CJ}} \in [0.80639153,\, 0.80639154] > 0.78$ (**hybrid**, not detonation).
- $\alpha = 0.30$: $v_{\mathrm{CJ}} \in [0.85835903,\, 0.85835904] > 0.78$ (**hybrid**, not detonation).

Thus the characterization of $v_w = 0.78$ simply as "above sound speed" in the HPC job README masks a regime change: shards 1 and 3 are weak detonations, whereas shards 5 and 7 are supersonic deflagrations (hybrids).

Our self-similar 1D spherical ODE solver (`src/bag_espinosa.py`, default `max_step = 0.0005`, integrating rarefaction and deflagration segments separately with stable `kind="mergesort"` so duplicate $\xi = v_w$ points cannot be swapped across hybrid wall discontinuities) matches all 18/18 entries of Table 3 (`tab:kappas`) in arXiv:2409.03651 App. B to relative error $\le 0.33\%$ on $\kappa_\xi$. It also uncovers a **factor-of-10 typographical error** in arXiv:2409.03651 App. B (`app.tex` line 197, row $\alpha = 0.05$, $v_w = 0.76$): the table prints $K_\xi = 7.40 \times 10^{-2}$, whereas $\kappa_\xi \alpha/(1+\alpha) = 0.155 \times 0.05 / 1.05 = 7.381 \times 10^{-3}$ (ODE value $7.398 \times 10^{-3}$ at `max_step = 0.0005`, and $7.3979 \times 10^{-3}$ at `max_step = 0.0001`).

| Shard | $\alpha$ | $v_w$ | Exact regime | $\kappa_\xi$ | $K_\xi$ | $\xi_{\mathrm{sh}}/v_w$ | $\Delta_{\mathrm{sh}}/v_w$ | $K_0/K_\xi$ (HPC) |
|---:|---:|---:|---|---:|---:|---:|---:|---:|
| 0 | 0.01 | 0.40 | deflagration | 0.026538 | 2.62755e-4 | 1.4434 | 0.2694 | 0.9741 |
| 1 | 0.01 | 0.78 | detonation | 0.029147 | 2.88587e-4 | 1.0000 | 0.1569 | 0.5632 |
| 2 | 0.06 | 0.40 | deflagration | 0.128447 | 7.27061e-3 | 1.4441 | 0.2949 | 0.9779 |
| 3 | 0.06 | 0.78 | detonation | 0.163617 | 9.26135e-3 | 1.0000 | 0.1266 | 0.5321 |
| 4 | 0.15 | 0.40 | deflagration | 0.250158 | 3.26293e-2 | 1.4536 | 0.3253 | 0.9944 |
| 5 | 0.15 | 0.78 | hybrid | 0.414796 | 5.41039e-2 | 1.0050 | 0.0810 | 0.4206 |
| 6 | 0.30 | 0.40 | deflagration | 0.382446 | 8.82567e-2 | 1.4747 | 0.3579 | 1.0332 |
| 7 | 0.30 | 0.78 | hybrid | 0.598645 | 1.38149e-1 | 1.0168 | 0.0500 | 0.4383 |

For deflagrations ($v_w = 0.40$, thick shells $\Delta_{\mathrm{sh}}/v_w = 0.27\text{--}0.36$), $K_0/K_\xi \in [0.974, 1.033]$. For $v_w = 0.78$, the compressed hybrid shells ahead of the wall have thickness $(\xi_{\mathrm{sh}}-v_w)/v_w = 0.00498$ (`0.23` grid cells at $N=192$ for shard 5!) and $0.01677$ (`0.76` cells for shard 7), yielding $K_0/K_\xi = 0.421\text{--}0.563$ from combined thin-shell under-resolution (at $d_{\mathrm{wall}} = 1.0$) and collision suppression.

### 5.2 Complete Forensic Audit of `solve.cpp` and All 8 Completed HPC Shards

All 8 shards (`N = 192`, `dx = 1`, `dt = 0.25`, `dwall = 1.0`, `seed = 5807`, `Nbub = 75`, `R* = 45.5282`, `t_end - t_complete = 10 R*`, `final = true`) completed with exact energy conservation (relative drift $\le 9.44 \times 10^{-13}$), zero net momentum ($|\langle S_x\rangle|_{\max} \le 2.11 \times 10^{-16}$), and identical spatial bubble histories (`max|bub[i]-bub[0]| = 0`).

**Six concrete solver/design findings identified:**
1. **Box-mode dominance and standing-wave oscillation bias:** The fundamental box wavenumber is $k_1 R_* = 2\pi / 75^{1/3} = 1.4899$ (exact $1.48990798\ldots$), and `PL_q[1]` carries up to `56.0%` of total power in shard 6. Fitting the four lowest discrete box-mode frequencies $\{2 c_s |n| k_1 : n^2 \in \{1,2,3,4\}\}$ (Theorem 1.3) removes **85.8%–97.4%** of the residual variance of $\ln K(\tau)$ across all 8 shards, confirming standing-wave acoustic beating as the dominant source of raw-fit error (`rms_log = 0.095–0.172`).
2. **Shell-bin merging (`solve.cpp` line 155):** `bin = lround(sqrt(a^2+b^2+c^2))` maps $|n| = \sqrt{2} \approx 1.414$ into bin 1 alongside $|n| = 1$, mixing two distinct acoustic frequencies ($2 c_s k_1$ and $2 c_s \sqrt{2} k_1$).
3. **Duplicate final timestamp (`solve.cpp` lines 393 & 400):** Every shard contains exactly 1 duplicate timestamp at `t_now` (`726.25` for shards 0,2,4,6; `594.154` for shards 1,3,5,7), which breaks naive finite-difference derivatives.
4. **Half-converted completion marker (`solve.cpp` lines 45 & 372):** $t_{\mathrm{complete}} = D_{\max}/v_w$ occurs when the last cell center satisfies $\epsilon = 0.5\,\alpha$ (not $0$). Reaching $\epsilon/\alpha < 0.01$ takes an additional $\operatorname{atanh}(0.98)/v_w$ (`5.74` for $v_w=0.40$; `2.95` for $v_w=0.78$).
5. **Missing $k=0$ power in `LTspec` (`solve.cpp` line 151):** Although $\langle \mathbf{S}\rangle = \mathbf{0}$, $\mathbf{q} = \sqrt{w}\gamma\mathbf{v}$ can have nonzero mean $\langle\mathbf{q}\rangle$, producing a Parseval deficit $|\sum(\mathrm{PL}_q + \mathrm{PT}_q) - K|/K$ up to $4.60 \times 10^{-5}$ in shard 6 (confirmed directly via `q0` in `solve_diag.cpp`).
6. **Thin-wall spurious vorticity, missing diagnostics, and transverse-dissipation deficit:** `dwall = 1.0` triggers a spurious `fTv` spike of `3.70%–3.88%` during wall expansion even at $\alpha = 0.01$ (peaking at `5.75%` in shard 6). Furthermore, `solve.cpp` omits $\langle\delta e^2\rangle$ and $\langle e_{\mathrm{th}}^{3/4}\gamma\rangle$, uses only 1 seed at 1 resolution ($N=192$) over $10 R_*$, and reports the inviscid central-difference `rate_broken` without numerical/shock dissipation: post-conversion, $\mathrm{median}\big(\frac{d}{dt}(\frac{1}{2}\langle S_T^2\rangle)/\mathrm{rate\_broken}\big)$ drops from `1.05` (weak, $\alpha=0.01$) to `0.59–0.68` (strong, $\alpha=0.15, 0.30$), quantifying a 32%–41% transverse-momentum dissipation deficit.

*(In the table below, $b_{42}^{\mathrm{raw}}$, $b_{42}^{\mathrm{cln}}$, $b_{\mathrm{dyn}}$, and $b_{\mathrm{fix\text{-}\xi_L}}$ all use the free-$K_0$ fixed-offset projection with $\Delta t_0 = t_c$, matching arXiv:2409.03651 Sec. 4.2 label `decay` and $\Phi_{\mathrm{free}}(r)$. Here $C_{\mathrm{fit}} = 2\,\mathrm{slope}(K_{\mathrm{cln}}^{-1/2}\,\text{vs.}\,I_\tau)$ is computed by ordinary least squares after subtracting the 4-mode harmonic component of the quadratic-plus-harmonic fit to $\ln K(\tau)$.)*

| Shard | $\alpha$ | $v_w$ | $b_{42}^{\mathrm{raw}}$ | $b_{42}^{\mathrm{cln}}$ | $b_{\mathrm{dyn}}(C_6,\xi_L)$ | Rel. err | $b_{\mathrm{fix\text{-}\xi_L}}(C_6)$ | $C_{\mathrm{fit}}$ | $\mathrm{var}_4$ | $\lambda_\xi$ | $\mathrm{eff}_{R_*}$ | $\mathrm{eff}_{\xi_L}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.01 | 0.40 | 0.1012 | 0.0736 | 0.0924 | +25.5% | 0.0912 | 0.1373 | 0.892 | +0.000 | 0.1009 | 0.3033 |
| 1 | 0.01 | 0.78 | 0.1025 | 0.1349 | 0.0724 | -46.3% | 0.1085 | 0.3585 | 0.903 | +0.164 | 0.0778 | 0.3020 |
| 2 | 0.06 | 0.40 | 0.1624 | 0.1242 | 0.4192 | +237.4% | 0.4145 | 0.0520 | 0.921 | +0.016 | 0.1086 | 0.3058 |
| 3 | 0.06 | 0.78 | 0.3103 | 0.3299 | 0.3421 | +3.7% | 0.5442 | 0.1821 | 0.917 | +0.263 | 0.0795 | 0.2969 |
| 4 | 0.15 | 0.40 | 0.4376 | 0.3889 | 0.7850 | +101.8% | 0.7709 | 0.0875 | 0.963 | +0.049 | 0.1109 | 0.2900 |
| 5 | 0.15 | 0.78 | 0.5566 | 0.5590 | 0.5938 | +6.2% | 1.0103 | 0.1750 | 0.891 | +0.353 | 0.0838 | 0.2933 |
| 6 | 0.30 | 0.40 | 0.7685 | 0.7187 | 1.1358 | +58.0% | 1.1089 | 0.1103 | 0.974 | +0.069 | 0.1116 | 0.2755 |
| 7 | 0.30 | 0.78 | 0.7478 | 0.7364 | 0.8011 | +8.8% | 1.3915 | 0.1666 | 0.858 | +0.397 | 0.0842 | 0.2658 |

**Key quantitative observations across all 8 shards:**
- **Zero-free-parameter dynamic law vs. fixed-scale law:** Plugging the measured $\xi_L(t)$ (from the binned `PL_q` snapshots) and the uncorrelated 6-wave benchmark $C_6^{(\xi_L)} \approx 0.1899$ into Theorem 3.1 matches the harmonic-cleaned fixed-offset exponent $b_{42}^{\mathrm{cln}}$ on all three nonlinear $v_w = 0.78$ shards (`3, 5, 7`) to **+3.7%**, **+6.2%**, and **+8.8%**, whereas holding $\xi_L$ fixed at $\xi_{L,0}$ (`b_fix-xiL`) overpredicts shard 7 by **+89%** (`1.3915` vs. `0.7364`).
- **Regime separation:** Shard 1 ($\alpha=0.01, v_w=0.78$) decays 1.86× faster than $b_{\mathrm{dyn}}$ ($C_{\mathrm{fit}} = 0.3585$), diagnosing numerical-viscosity domination. Shards 2, 4, 6 ($v_w = 0.40$) decay slower than $b_{\mathrm{dyn}}$ during $[0,10R_*]$ because their thick deflagration shells ($\xi_{L,0}/R_* = 0.35\text{--}0.40$) delay shock formation to $t_{\mathrm{sh}} \sim 4\text{--}13 R_*$ (confirmed in Section 5.4).
- **GW efficiency collapse:** Normalizing the post-conversion GW increment $\Delta\mathrm{GW}/\Delta(\int K^2 dt)$ by $\xi_{L,\mathrm{med}}$ instead of $R_*$ collapses the two wall-speed branches from `0.0778–0.1116` into `0.2658–0.3058` across all 8 shards (with a mild ~10% drop at $\alpha=0.30$ accompanying vortical transfer).
- **Free-offset degeneracy observed in data:** On shard 4, the 4-mode harmonic-cleaned quadratic fit to $f(\tau) = \ln(K_{\mathrm{cln}}/K_0)$ has negative curvature ($f_2 = -9.279 \times 10^{-7} < 0$, i.e. $g_2 > 0$ for $g = -f$: $g(u) \approx 0.00785 + 0.2832\,u + 0.09626\,u^2$ on $u = \tau/T \in [0,1]$, with trapezoidal $Q_{\mathrm{free}}(\ln K_{\mathrm{cln}}) = -2.020 \times 10^{-4} < 0$). Consequently, the joint free-offset fit with 4 harmonic modes hits the upper optimization bound `b = 20.0` at $\Delta t_0 / R_* = 522.45$ ($b/\Delta t_0 = 8.408 \times 10^{-4}$, $\mathrm{MSE} = 8.228 \times 10^{-4}$), strictly worse than the exponential limit $\Delta t_0 \to \infty$ ($\gamma_{\mathrm{exp}} = 8.331 \times 10^{-4}$, $\mathrm{MSE} = 8.193 \times 10^{-4}$), directly realizing Theorem 3.3.

### 5.3 Independent 1D Relativistic Shock Verification (`src/hydro1d_zmf.cpp`, `data/hydro1d_results.json`)

Thirteen zero-momentum-frame 1D finite-volume simulations ($p = e/3$, $\langle S\rangle = 0$ enforced by constant rapidity boost) directly verify Theorem 2:
- **Traveling sine wave ($N = 256, 512, 1024, 2048$ at $v_0 = 0.05$):** `dSg_over_RH` converges monotonically to the exact Rankine-Hugoniot coefficient $\frac{1}{9}$ (`1.114 -> 1.060 -> 1.034 -> 1.021`), `t_peak_grad` matches $\frac{\pi}{2} t_{\mathrm{sh}}^{\mathrm{rel}} = 7.500$ (`7.500` at $N=1024, 2048$), and $C_{\mathrm{meas}} = 3.976\text{--}4.095$ (exact `4.0`). Across $v_0 \in \{0.02, 0.05, 0.10, 0.20\}$ at $N=1024$, $C_{\mathrm{meas}} = 3.975\text{--}3.995$ (within `0.63%` of `4.0`).
- **Sawtooth ($v_0 \in \{0.05, 0.10, 0.20\}$, $N = 1024$):** $C_{\mathrm{meas}} = 4.013\text{--}4.037$ (within `0.94%` of `4.0`).
- **Standing wave ($v_0 \in \{0.05, 0.10\}$, $N = 1024$):** $C_{\mathrm{meas}} = 2.8292, 2.8181$ (within `0.37%` of $2\sqrt{2} \approx 2.8284$).
- Every 1D case satisfies `Sg_neg_steps == 0`.

### 5.4 Instrumented 3D Multi-Bubble Follow-Up Suite (`src/solve_diag.cpp`, `data/followup3d_results.json.gz`)

Sixteen targeted 3D simulations adding $\langle\delta e^2\rangle$ (for $E_{\mathrm{ac}}$), $\mathcal{S} = \langle e_{\mathrm{th}}^{3/4}\gamma\rangle$, exact unbinned $\xi_L$, and `q0` confirm every prediction above:
- **Zero clips and strict entropy monotonicity:** All 16/16 runs report `clip_Ep = 0`, `clip_x = 0`, `negS = 0` (every single post-conversion entropy step is strictly non-negative), and satisfy Theorem 1.2's unconditional bound $K(t) \le 1 - (\mathcal{S}(t)/\langle E\rangle^{3/4})^4$ at every post-conversion point.
- **Acoustic-energy variance removal:** Replacing $K$ by $E_{\mathrm{ac}}$ cuts post-conversion log-linear RMS from `0.132–0.186` to `0.003–0.006` (26×–62× reduction) at $\alpha = 0.01$, and from `0.110–0.234` to `0.021–0.130` at $\alpha = 0.30$ (the minimum `0.110` occurs in `seed_s_hyb_2002`).
- **Weak-transition numerical viscosity & wall-width artifact:** At $\alpha = 0.01, v_w = 0.40$, $d_{\mathrm{wall}} = 1.0$: $C_{E_{\mathrm{ac}}}$ drops `0.4069 -> 0.2396 -> 0.1373` and $b_{42}(E_{\mathrm{ac}})$ drops `0.1528 -> 0.1079 -> 0.0736` across $N = 64 \to 96 \to 192$ (using harmonic-cleaned $K$ at $N=192$). Doubling wall width to $d_{\mathrm{wall}} = 2.0$ slashes the spurious vorticity peak `fTmax` from `0.031 -> 0.007` ($N=64$) and `0.021 -> 0.006` ($N=96$), and nearly halves $b_{42}(E_{\mathrm{ac}})$ (`0.1528 -> 0.0798`, `0.1079 -> 0.0587`). By contrast, at $\alpha = 0.30, v_w = 0.78, N = 96$, changing $d_{\mathrm{wall}} = 1 \to 2$ leaves `fTmax` (`0.017 -> 0.015`) and $C_{E_{\mathrm{ac}}}([0,10R_*])$ nearly unchanged (`[0.174, 0.130] -> [0.163, 0.127]`).
- **Shock-onset delay confirmed at $20 R_*$:**
  - `long_15_def_N96` ($\alpha=0.15, v_w=0.40, T \approx 20 R_*$): windowed $C_{E_{\mathrm{ac}}}$ on $[0,5], [5,10], [10,15], [15,20] R_*$ jumps from `0.063` (pre-shock) to a flat plateau **`0.134, 0.133, 0.135`**!
  - `long_s_def_N96` ($\alpha=0.30, v_w=0.40, T \approx 20 R_*$): jumps from `0.097` to **`0.171, 0.159, 0.153`** with late $E_{\mathrm{ac}}$ vs. $\ln(t)$ slope `b(10-20 R*) = 1.1080`!
- **Lifting box-mode saturation ($N_b = 229$):**
  - `box_s_hyb_256` ($\alpha=0.30, v_w=0.78, N_b=229, T \approx 15 R_*$): windowed $C_{E_{\mathrm{ac}}}$ remains flat at **`0.196, 0.172, 0.185`** (right around $C_6^{(\xi_L)} \approx 0.190$) with $\lambda_\xi = +0.320$ (between $\frac{2}{7} \approx 0.286$ and $\frac{2}{5} = 0.400$) and late $E_{\mathrm{ac}}$ vs. $\ln(t)$ slope `b(10-15 R*) = 1.0202`.
  - `box_s_def_256` ($\alpha=0.30, v_w=0.40, N_b=229, T \approx 15 R_*$): $\lambda_\xi$ increases from `+0.009–0.069` ($N_b = 75$) to **`+0.124`** and late $E_{\mathrm{ac}}$ vs. $\ln(t)$ slope `b(10-15 R*)` reaches **`1.3669`** (approaching $\frac{10}{7} \approx 1.4286$ and $\frac{6}{5} = 1.2000$).
- **Multi-seed stability ($N=64, \alpha=0.30$):** Across seeds `5807, 1001, 2002` ($N_b = 75, 80, 162$), $v_w = 0.78$ gives $b_{42}(E_{\mathrm{ac}}) = 0.5966, 0.6032, 0.5973$ ($\pm 0.6\%$), while $v_w = 0.40$ gives $b_{42}(E_{\mathrm{ac}}) = 0.5834, 0.5267, 0.7178$ because the box-scale realization dominates when $N_b$ is small.
