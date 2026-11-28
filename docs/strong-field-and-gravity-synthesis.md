# Strong-Field Binary Void Factories and Void-Mote Swarm Gravity & Tidal Synthesis

This document resolves **Find 14** and **Find 62** in [`sources/47-claude-orions-arm.md`](../sources/47-claude-orions-arm.md), verified numerically by [`src/void_factory_binary.py`](../src/void_factory_binary.py) and [`src/gravity_synthesis.py`](../src/gravity_synthesis.py) and machine-checked for both the single-point zero-tide ($1/\sqrt{3}$) and continuous-shell open-ball uniform ($1/3$) tractor bounds in [`lean/NoReaction/TractorGeometry.lean`](../lean/NoReaction/TractorGeometry.lean):

1. **Void Factory Strong-Field Eccentric Binary Saddle (`Find 14`):** Solve the axisymmetric Brill–Lindquist common apparent horizon threshold $d_{\mathrm{crit}}(q)$, compute the exact Riemann/Weyl tidal eigenvalues and Lyapunov instability rate $\gamma$ at the inter-hole gravitational saddle, integrate eccentric relativistic periapsis passages (Paczyński–Wiita vs. conservative 1PN ADM), and evaluate the picosecond release window and acoustic wave-ringdown fracture limit of injected factory units.
2. **Void-Mote Swarm Gravitational and Tidal Synthesis (`Find 62`):** Characterize the **exact** joint convex hull of $(\vec{g}, E_{ij})$ achievable at a target point by $N$ subluminal heavy void motes on $R_{\min} \le r_a \le R_{\max}$, prove the sharp $\frac{1}{\sqrt{3}}\frac{G N m}{R_{\min}^2}$ zero-tide gravitational tractor theorem, construct explicit finite-$N$ zero-$\vec{g}$ pure-tidal Weyl configurations (and prove why odd $N=3$ has a curved non-polytope boundary), derive sharp spectral and Frobenius slew-rate bounds, and audit Orion's Arm's *"Black Angel"* (`eg-article/4802a9aa5ef30`) $10{,}000\text{ km}$ halo.

---

## Part I. Strong-Field Eccentric Binary Void Factory (`Find 14`)

Orion's Arm's *"Void Factory"* (`https://www.orionsarm.com/eg-article/56a75bc63a599`, $S:4$ design) places a void-bubble generation assembly at the gravitational saddle point between two **unequal planetary-mass (multi-Earth) black holes** in a **highly eccentric orbit**, firing near periapsis just outside coalescence.

### 1.1 Brill–Lindquist Common Apparent Horizon Threshold $d_{\mathrm{crit}}(q)$

Let $L = \frac{G(M_1 + M_2)}{c^2}$ be the total gravitational length scale, $f_i = \frac{M_i}{M_1 + M_2}$, and $q = M_2 / M_1 \in (0, 1]$ the bare puncture mass ratio. On a time-symmetric ($K_{ij} = 0$) Brill–Lindquist slice $\gamma_{ij} = \psi^4 \delta_{ij}$ with $\psi = 1 + \frac{f_1 L}{2 r_1} + \frac{f_2 L}{2 r_2}$ ($\nabla^2 \psi = 0$), a common apparent horizon enclosing both punctures at isotropic separation $d$ is an axisymmetric minimal 2-sphere satisfying:

$$\frac{d A}{ds} = -\frac{\sin A}{\varpi} - 4\big(\sin A\,\partial_\varpi \ln\psi + \cos A\,\partial_z \ln\psi\big), \qquad \frac{d\varpi}{ds} = \cos A, \qquad \frac{dz}{ds} = -\sin A,$$

with regular orthogonal pole crossings $A(0) = 0, A(s_{\max}) = \pi$. Continuing the common minimal-sphere branch by north-pole clearance in [`src/void_factory_binary.py`](../src/void_factory_binary.py) (`critical_surface`) locates the exact fold bifurcation $d_{\mathrm{crit}}(q)$ where outer and inner common apparent horizons merge:

| Mass Ratio $q = M_2/M_1$ | Critical Isotropic Separation $d_{\mathrm{crit}} / L$ | Common Horizon Area $\mathcal{A} / L^2$ | Mesh-Refinement Shift $|\Delta d_{\mathrm{crit}}|/L$ | Literature Benchmark Check |
| :---: | :---: | :---: | :---: | :--- |
| **$1$** (equal mass) | **$0.766197428$** | $49.1020$ | $6.6 \times 10^{-9}$ | Matches Thornburg (2007, Table 2) $0.76619745$ to **8 digits** ($1.53239486\,G M_1/c^2$). |
| **$1/2$** ($10\,M_\oplus : 5\,M_\oplus$) | **$0.746632960$** | $49.2962$ | $1.1 \times 10^{-8}$ | Canonical $15\,M_\oplus$ unequal binary ($L = 6.6526\text{ cm} \implies d_{\mathrm{crit}} = \mathbf{4.9670\text{ cm}}$). |
| **$1/10$** | **$0.626911700$** | $50.0700$ | $2.9 \times 10^{-9}$ | Asymmetric neck shifts toward lighter hole. |
| **$1/100$** | **$0.526520249$** | $50.2608$ | $9.8 \times 10^{-10}$ | Approaches single-Schwarzschild horizon area $16\pi L^2 = 50.2655\,L^2$ and $d \to \frac{1}{2} L$. |

*(Important physical caveat: Brill–Lindquist data has $K_{ij} = 0$ and zero angular momentum, modeling head-on turning points; an eccentric periapsis has $p_r = 0$ but nonzero tangential momentum $p_\phi = j/r_p \ne 0$, which adds Bowen–York extrinsic curvature $K_{ij}K^{ij} > 0$.)*

### 1.2 Saddle Location, Weyl Tidal Tensor, and Finite Curvature at Horizon Merger

Between the two punctures along the $z$-axis ($r_1 + r_2 = d$), $\nabla \psi = 0$ locates the exact gravitational saddle at:

$$\frac{r_1}{r_2} = \sqrt{\frac{M_1}{M_2}} \quad \Longrightarrow \quad r_1 = \frac{\sqrt{f_1}}{\sqrt{f_1} + \sqrt{f_2}}\,d, \qquad r_2 = \frac{\sqrt{f_2}}{\sqrt{f_1} + \sqrt{f_2}}\,d.$$

At this saddle ($\nabla\psi = 0$, ${}^{(3)}R = 0$, $B_{ij} = 0$), the orthonormal 3-Ricci and electric Weyl tidal tensor $E_{\hat{i}\hat{j}} = R_{\hat{i}\hat{0}\hat{j}\hat{0}}$ is diagonal (`saddle` in [`src/void_factory_binary.py`](../src/void_factory_binary.py)):

$$E_{\hat{i}\hat{j}} = \operatorname{diag}(b,\, b,\, -2b), \qquad b = \psi^{-5}\left(\frac{G M_1}{c^2 r_1^3} + \frac{G M_2}{c^2 r_2^3}\right),$$

giving relative geodesic acceleration $\ddot{\xi}^{\hat{i}} = -c^2 E^{\hat{i}}{}_{\hat{j}} \xi^{\hat{j}} = (-c^2 b\,\xi^{\hat{x}},\, -c^2 b\,\xi^{\hat{y}},\, +2 c^2 b\,\xi^{\hat{z}})$ (**transverse compression at frequency $c\sqrt{b}$ and axial stretching at Lyapunov rate $\gamma = c\sqrt{2b}$**) and exact 4D Kretschmann scalar:

$$K_{\mathrm{saddle}} = R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma} = 8 E_{\hat{i}\hat{j}}E^{\hat{i}\hat{j}} = 48 b^2 < \infty.$$

**Key physical result for $M_1 = 10\,M_\oplus, M_2 = 5\,M_\oplus$ ($L = 6.6526\text{ cm}$):**
- Even right at the common-horizon threshold $d = d_{\mathrm{crit}} = 4.9670\text{ cm}$ ($r_1 = 2.909\text{ cm}$), **local curvature at the saddle does NOT diverge**—the common apparent horizon is a global minimal-surface fold enclosing finite saddle curvature $b = 67.3811\text{ m}^{-2}$, $K_{\mathrm{saddle}} = 2.1793 \times 10^5\text{ m}^{-4}$, and axial Lyapunov rate **$\gamma = 3.4802 \times 10^9\text{ s}^{-1}$** ($e$-folding time $287.3\text{ ps}$)!
- However, any macroscopic factory assembly faces **catastrophic nanosecond/picosecond mechanical and guidance constraints**:
  1. **Sub-micrometer tensile fracture limit:** Under $\gamma = 3.48 \times 10^9\text{ s}^{-1}$, a slender free-ended rod of density $\rho_m = 3000\text{ kg/m}^3$ and length $\ell$ experiences peak quasi-static center stress $\sigma_{\max} = \frac{1}{8}\rho_m \gamma^2 \ell^2$. Staying below $1\text{ GPa}$ diamondoid/steel strength restricts unit length to **$\ell \le 0.469\,\mu\text{m}$** (a $1\text{ mm}$ injector experiences $4.54\text{ PPa}$ quasi-statically, and even during a $T = 10\text{ ps}$ impulsive flyby—shorter than the $\ell/c_s = 200\text{ ns}$ acoustic transit time—exact acoustic wave convolution in `injection` shows post-exit ringdown stress hits **$908\text{ GPa}$**, shattering the rod!).
  2. **Sub-picosecond orbital release window:** On an eccentric $e = 0.5$ orbit with periapsis $r_p = 14 L = 0.931\text{ m}$ (`orbit`), the radial orbital period is **$209.4\text{ ns}$** (Paczyński–Wiita, $v_p = 0.3623c$) to **$256.1\text{ ns}$** (conservative 1PN ADM, $v_p = 0.2777c$, apsidal precession $89.8^\circ$ per orbit!). Spending $6.79\text{–}10.07\text{ ns}$ inside $r \le 1.02 r_p$, the moving inter-hole saddle sweeps past a fixed staging point with a $10\,\mu\text{m}$ spatial tolerance window of just **$0.6975\text{ ps}$**, while actively tracking the moving zero-gravity saddle across the $2\%$ periapsis band requires $\Delta v = \int |\ddot{\vec{S}}|\,dt = \mathbf{1.681 \times 10^7\text{ m/s}}$ ($0.056c$)!

---

## Part II. Swarm Gravitational & Tidal Field Synthesis (`Find 62`)

Orion's Arm's *"Void Swarms"* (`eg-article/4b76a3e624ba6`), *Halo Drive* Class II nodes (`eg-article/493e95a3d722c`), and *"Deep Well"* / *"Black Angel"* (`eg-article/4802a9aa5ef30`) synthesize artificial gravity $\vec{g}$ and cancel or sculpt tidal gradients $E_{ij}$ using movable heavy subatomic nodes/motes of positive mass $m > 0$ confined to an exterior shell $R_{\min} \le r_a \le R_{\max}$ around a target at $\vec{x} = 0$, moving at $|\dot{\vec{r}}_a| \le v_{\max} < c$.

Normalize $\vec{g} = g_* \vec{u}$ and $E_{ij} = T_* H_{ij}$ ($E_{ij} = -\partial_i \partial_j \Phi$) by the single-point-cluster ceiling:

$$g_* = \frac{G N m}{R_{\min}^2}, \qquad T_* = \frac{G N m}{R_{\min}^3}.$$

A mote at $\vec{r}_a = r_a \hat{n}_a$ ($|\hat{n}_a| = 1$, $s_a = R_{\min}/r_a \in [s_{\min}, 1]$) contributes $\vec{u}_a = s_a^2 \hat{n}_a$ and $H_a = s_a^3(3 \hat{n}_a \hat{n}_a^\top - I)$.

### 2.1 Theorem 1: Semidefinite Convex Hull of $(\vec{g}, E_{ij})$

**Theorem 1 (`support` in [`src/gravity_synthesis.py`](../src/gravity_synthesis.py)):**
*The closed convex hull of achievable dimensionless pairs $(\vec{u}, H) \in \mathbb{R}^3 \times \mathrm{Sym}^3_0(\mathbb{R})$ across all mote positions in $R_{\min} \le r_a \le R_{\max}$ (independent of $R_{\max} \ge R_{\min}$!) is **exactly** the semidefinite-representable spectrahedron:*

$$\operatorname{tr} H = 0, \qquad H = H^\top, \qquad X(\vec{u}, H) = \begin{pmatrix} 1 & \vec{u}^\top \\ \vec{u} & \frac{1}{3}(I + H) \end{pmatrix} \succeq 0 \quad \Longleftrightarrow \quad \frac{1}{3}(I + H) \succeq \vec{u}\vec{u}^\top.$$

*Proof:* Set $Q = \frac{1}{3}(I + H)$ ($\operatorname{tr} Q = 1$). For a single radial atom $(s^2 \hat{n}, s^3(3\hat{n}\hat{n}^\top - I))$ with $s \in (0, 1]$, $Q - \vec{u}\vec{u}^\top = (s^3 - s^4)\hat{n}\hat{n}^\top + \frac{1 - s^3}{3} I$ has longitudinal eigenvalue $\frac{1 + 2s^3}{3} - s^4 \ge 0$ and transverse eigenvalue $\frac{1 - s^3}{3} \ge 0$ since $0 < s^4 \le s^3 \le 1$; convexity gives necessity. Conversely, any extreme point of $\{X \succeq 0 : X_{00} = 1, \operatorname{tr} Q = 1\}$ has rank $1$ (if $\operatorname{rank} X = k \ge 2$, the symmetric subspace on $\operatorname{Ran} X$ has dimension $\frac{k(k+1)}{2} \ge 3 > 2$, admitting a nonzero two-sided perturbation preserving $X_{00}=1$ and $\operatorname{tr} Q = 1$), hence $X = (1, \hat{n})^\top (1, \hat{n})$ with $|\hat{n}| = 1$, which is a mote on the inner boundary $r = R_{\min}$ ($s = 1$). $\square$

### 2.2 Theorem 2: Single-Point Zero-Tide Ceiling ($\frac{1}{\sqrt{3}}$) vs. Open-Ball Shell Uniformity ($\frac{1}{3}$) (`Find 62` + Lean 4)

How much uniform acceleration $|\vec{g}|$ can positive masses at standoff $r \ge R_{\min}$ pull on a target while suppressing tidal shear—and how does **canceling $E_{ij}(0) = 0$ at a single point** compare with **exact field uniformity across an open interior ball**? Both regimes are kernel-checked in [`lean/NoReaction/TractorGeometry.lean`](../lean/NoReaction/TractorGeometry.lean) (with hypothesis-necessity counterexamples `zero_tide_tooth`, `minimum_radius_tooth`, and `shell_positivity_tooth` in [`lean/NoReaction/Teeth.lean`](../lean/NoReaction/Teeth.lean)):

**Theorem 2A — Discrete Single-Point Zero-Tide Bound (`one_mote_no_zero_tide`, `two_motes_no_zero_tide`, `zero_tide_tractor_bound_3d`, `tripod_achieves_zero_tide_and_optimal` / `tripod_achieves_zero_tide_and_bound`):**
1. **Matrix-rank infeasibility for $N = 1, 2$:** Neither $1$ nor $2$ positive point masses can achieve $E_{ij}(0) = 0$, because $A B = \sum_{a=1}^N 3 w_a \hat{n}_a \hat{n}_a^\top$ has $\operatorname{rank}(A B) \le N < 3 = \operatorname{rank}((\sum w_a) I_3)$ (`one_mote_no_zero_tide`, `two_motes_no_zero_tide`).
2. **Exact single-point global maximum for EVERY integer $N \ge 3$:** Setting $H = 0$ in Theorem 1 yields $3\sum_{i=1}^3 g_i(0)^2 \le \left(\frac{G N m}{R_{\min}^2}\right)^2$, i.e.:
   $$\max_{E_{ij}(0) = 0} |\vec{g}(0)| = \frac{1}{\sqrt{3}}\,\frac{G N m}{R_{\min}^2} \approx 0.57735027\,\frac{G N m}{R_{\min}^2},$$
   attained **with exact equality for every integer $N \ge 3$** by placing all $N$ motes on the inner sphere $r_a = R_{\min}$ equally spaced in azimuth $\phi_a = \frac{2\pi a}{N}$ around the magic-angle cone $\cos\theta = \frac{1}{\sqrt{3}}$ ($\theta \approx 54.7356^\circ$; for $N = 3$, `orthogonalTripod` evaluates `gravField` and `tidalTensor` directly on $R_{\min}\hat{e}_x, R_{\min}\hat{e}_y, R_{\min}\hat{e}_z$).

**Theorem 2B — Finite-Volume Gradient & Continuous Positive-Shell Open-Ball Bound (`shell_axial_ratio`, `positive_shell_uniform_tractor_bound`, `positive_shell_bound_tight`):**
- **Extended-hull octupole gradient of discrete rings:** Vanishing tidal tensor $E_{ij}(0) = 0$ at the origin removes the linear force gradient across a hull, but along the pull axis of a magic-angle ring at radius $R$ leaves quadratic variation $g_z(z)/g_z(0) = 1 - 2(z/R)^2 + O((z/R)^3)$. Indeed, **no finite collection of positive point masses** can produce a nonzero *identically uniform* field on an open ball (harmonic continuation on the connected complement $\mathbb{R}^3 \setminus \{\vec{r}_1, \dots, \vec{r}_N\}$ would force an affine potential globally, contradicting decay at infinity).
- **Sharp $\frac{1}{3}$ continuous-shell ceiling:** A *continuous spherical shell* of radius $R$ disconnects the interior ball from the exterior and achieves exact interior uniformity iff its surface mass density has only $\ell = 0, 1$ spherical harmonics, $\sigma(\cos\theta) = \sigma_0(1 + b\cos\theta)$ for $u = \cos\theta \in [-1, 1]$ ($\sigma_0 > 0$). Integrating over $u \in [-1, 1]$ in Lean (`shell_axial_ratio`) gives total shell mass $M = 2\pi R^2 \int_{-1}^1 \sigma(u)\,du = 4\pi R^2\sigma_0$ and interior axial acceleration ratio
  $$\frac{g_z}{G M / R^2} = \frac{\int_{-1}^1 \sigma_0(1 + b u) u\,du}{\int_{-1}^1 \sigma_0(1 + b u)\,du} = \frac{b}{3}.$$
  Surface-density positivity $\sigma(u) \ge 0$ for all $u \in [-1, 1]$ forces $|b| \le 1$ (`positive_shell_uniform_tractor_bound`, with equality $1/3$ at $b = 1$ in `positive_shell_bound_tight` and counterexample $b = 2 \implies 2/3$ when positivity is dropped in `shell_positivity_tooth`), establishing:
  $$\max_{\substack{\nabla\vec{g} \equiv 0\text{ on }B(0, R) \\ \sigma \ge 0}} |\vec{g}| = \frac{1}{3}\,\frac{G M}{R^2} \approx 0.33333333\,\frac{G M}{R^2}.$$
  Upgrading single-point tidal cancellation ($\frac{1}{\sqrt{3}}$) to open-ball uniformity ($\frac{1}{3}$) thus exacts an exact geometric mass penalty of $\sqrt{3} \approx 1.732\times$—and in any self-contained propulsion ledger (`PayloadDelivery.lean`), positive-mass tractor sources also pull back on the formation and require equal and opposite station-keeping thrust.

*(Verified numerically in [`src/gravity_synthesis.py`](../src/gravity_synthesis.py): HiGHS linear programming over radial/azimuthal rings gives `0.5773502691896258` at the origin, and for $N = 12, m = 10^{12}\text{ kg}, R_{\min} = 100\text{ m}$ achieves $|\vec{g}(0)| = 0.0462409\text{ m/s}^2$ with origin tidal residual $3.6 \times 10^{-19}\text{ s}^{-2}$.)*

### 2.3 Theorem 3: Zero-$\vec{g}$ Pure Tidal Sculpting & Finite-$N$ Geometry

Setting $\vec{u} = 0$ ($\vec{g} = 0$, free-fall tidal sculpting / gravity gradiometry) in Theorem 1 yields $Q \succeq 0, \operatorname{tr} Q = 1$, so the sorted tidal eigenvalues $\lambda_1 \le \lambda_2 \le \lambda_3$ (in units of $T_* = \frac{G N m}{R_{\min}^3}$) span the **exact Weyl triangle** with vertices $(-1, -1, 2)$, $(-1, \frac{1}{2}, \frac{1}{2})$, and $(0, 0, 0)$ (in any $SO(3)$ orientation):
- **Every even $N \ge 4$ realizes the ENTIRE continuous Weyl triangle on $r_a = R_{\min}$** (`spectral_witness` in [`src/gravity_synthesis.py`](../src/gravity_synthesis.py)): for $N = 4$, the four tetrahedral-sign vectors $(\pm\sqrt{q_1}, \pm\sqrt{q_2}, \pm\sqrt{q_3})$ with product $+1$ sum to $\vec{0}$ and have outer-product average $\operatorname{diag}(q_1, q_2, q_3)$; for $N = 6$, pairwise Givens column-norm equalization produces three unit vectors + their antipodes; decomposing any even $N \ge 4$ into $4$s and $6$s covers all even $N \ge 4$ (`zero_g_witness_residual_m_s2 < 1e-17`)!
- **Odd $N = 3$ has a curved, non-polytope boundary:** Force closure $\sum_{a=1}^3 s_a^2 \hat{n}_a = 0$ confines 3 motes to a plane ($\lambda_1 = -\frac{1}{3}\sum s_a^3$), and near $\sum s_a^3 \to 3^-$ with two motes at $R_{\min}$ ($t_1 = t_2 = 1$) and the third at $t = s_3^3$, the maximal in-plane split is $\lambda_3 - \lambda_2 = 2 - t - t^{4/3}$—a strictly **curved** algebraic boundary!

### 2.4 Sharp Subluminal Tidal Slew Bounds and *"Black Angel"* $10{,}000\text{ km}$ Audit

1. **Sharp tidal slew rate (`gravity_synthesis.py`):** Differentiating $E_{ij}$ at $|\dot{\vec{r}}_a| = \sqrt{v_r^2 + |\vec{w}|^2} \le v_{\max} < c$ gives for one mote $\dot{E} = \frac{3 G m}{r^4}[v_r(I - 3\hat{n}\hat{n}^\top) + \vec{w}\hat{n}^\top + \hat{n}\vec{w}^\top]$, with eigenvalues $\big(v_r,\, \frac{-v_r \pm \sqrt{9v_r^2 + 4|\vec{w}|^2}}{2}\big)$ and $\|\dot{E}\|_F^2 = \frac{9 G^2 m^2}{r^8}(6 v_r^2 + 2|\vec{w}|^2)$. Pure radial motion ($v_r = \pm v_{\max}$ at $r = R_{\min}$ when $R_{\max} > R_{\min}$) maximizes both norms; tangential motion ($R_{\max} = R_{\min}$) halves spectral slew:
   $$\max \|\dot{E}\|_{\mathrm{op}} = \frac{6 G N m\, v_{\max}}{R_{\min}^4} \;\;(\text{shell}) \quad\text{vs.}\quad \frac{3 G N m\, v_{\max}}{R_{\min}^4} \;\;(\text{sphere}),$$
   $$\max \|\dot{E}\|_F = \frac{3\sqrt{6}\, G N m\, v_{\max}}{R_{\min}^4} \;\;(\text{shell}) \quad\text{vs.}\quad \frac{3\sqrt{2}\, G N m\, v_{\max}}{R_{\min}^4} \;\;(\text{sphere}).$$
2. **Audit of OA's *"Black Angel"* / *"Deep Well"* (`black_angel_audit`):**
   - To produce $1g = 9.80665\text{ m/s}^2$ across a spherical habitat / halo at radius $R = 10{,}000\text{ km} = 10^7\text{ m}$ (`oa_black_angel.html`), a central singularity requires **$M_{\mathrm{sing}} = \frac{g R^2}{G} = 1.4693 \times 10^{25}\text{ kg} = 2.460\,M_\oplus$** ($R_s = 2.182\text{ cm}$), with benign radial tidal gradient $\frac{2g}{R} = 1.96 \times 10^{-6}\text{ s}^{-2}$.
   - Synthesizing a **zero-tide $1g$ tractor beam** on a ship from standoff $R_{\min} = 100\text{ m}$ via Theorem 2 requires total swarm mass $N m = \frac{\sqrt{3}\, g R_{\min}^2}{G} = \mathbf{2.545 \times 10^{15}\text{ kg}}$ — i.e., **at least $4$ subcritical $1\text{ pm}$ void pockets** (each capped below $6.733 \times 10^{14}\text{ kg}$ by [`docs/void-pocket-capacity.md`](void-pocket-capacity.md)!), which exposes a tight quantitative cross-constraint between `Find 16` and `Find 62`!
