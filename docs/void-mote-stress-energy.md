# The Void Mote Metric, Its Stress-Energy Tensor, and the Displacement Drive Momentum Ledger

This document resolves the first hard problem in [`START.md`](../START.md) and **Find 13** in [`sources/47-claude-orions-arm.md`](../sources/47-claude-orions-arm.md):

1. Recover the equations dropped by text extraction from Orion's Arm's *"Reactionless Drives"* article (`https://www.orionsarm.com/eg-article/493f29cc472f0`) and verify them line-by-line against primary general-relativity papers read in full.
2. State the complete $3+1$ metric of the **void mote** across both its Alcubierre and Natário shift realizations, incorporating Van Den Broeck's microscopic-neck spatial conformal factor $B(r_s)$ and Loup, Waite, and Halerewicz's *Ex Somnium Ad Astra* (ESAA) lapse function $A(r_s)$.
3. Compute the orthonormal Einstein tensor $G_{\hat{a}\hat{b}}$ (and kinematic G-method stress-energy $T_{\hat{a}\hat{b}} := \frac{c^4}{8\pi G}G_{\hat{a}\hat{b}}$) for static and prescribed-trajectory $v_s(t)$ warp metrics, map which pointwise energy conditions fail in each zone, and evaluate the exotic-energy integral on Van Den Broeck's $n=80$ polynomial neck and $C^2$ quintic shift walls via [`src/void_mote.py`](../src/void_mote.py).
4. Separate **kinematic G-method bookkeeping** from **dynamical general relativity**: show why prescribing an Alcubierre metric that equals $\eta_{\mu\nu}$ outside a compact sphere makes $P_x^{\mathrm{ADM}}(t) \equiv 0$ hold **by boundary fiat** (leaving the true dynamical accelerating-bubble problem open until $g_{\mu\nu}$ is coupled to a hyperbolic matter Lagrangian; see [`HORSESHIT.md`](../HORSESHIT.md)), and analyze what ADM/Bondi conservation requires for a positive-mass spacecraft coupled to a void mote (leading directly to the negative-ADM-mass Bondi-runaway pocket construction).

All symbolic Christoffel-to-tetrad derivations and 50-digit quadratures in this document are reproduced by [`src/void_mote.py`](../src/void_mote.py). Primary sources read in full are cataloged in [`docs/sources-checked.md`](sources-checked.md).

---

## 1. Recovery and Primary-Source Audit of Find 13's Dropped Equations

In the raw HTML of Orion's Arm's *"Reactionless Drives"* article (Drashner and Getchell, with additions by Campbell and Bowers, 2007-01-19), mathematical expressions are stored inside `<span class='tex-math'>...</span>` elements rendered client-side by `tex_math.js`, causing plain-text scrapers that strip inline script targets to lose or garble them. Extracting the raw HTML yields two explicit equations in the *"Theoretical Background"* section:

### 1.1 Equation 1: Pfenning–Ford Thin-Wall Negative Energy

The article prints:

```text
E = -1/12*v^2*(R/delta + delta/12)
```

> *"where v = warp bubble velocity, R = warp bubble radius, and delta = warp bubble thickness."*

**Primary-source check (`Pfenning & Ford 1997`, `arXiv:gr-qc/9702026v3`, Eq. 28, p. 8):**
For Alcubierre's metric with a piecewise-linear wall profile $f_{\mathrm{p.l.}}(r_s)$ of radius $R$ and wall thickness $\Delta$, integrating the Eulerian energy density over the constant-$t$ spatial slice in geometric units ($G = c = 1$) gives:

$$E = -\frac{1}{12} v_b^2 \left(\frac{R^2}{\Delta} + \frac{\Delta}{12}\right) \qquad (G = c = 1),$$

or in SI energy and mass-equivalent units:

$$E_{\mathrm{SI}} = -\frac{c^4}{12 G}\left(\frac{v_b}{c}\right)^2\left(\frac{R^2}{\Delta} + \frac{\Delta}{12}\right), \qquad M_{\mathrm{equiv}} = \frac{E_{\mathrm{SI}}}{c^2} = -\frac{c^2}{12 G}\left(\frac{v_b}{c}\right)^2\left(\frac{R^2}{\Delta} + \frac{\Delta}{12}\right),$$

where $\frac{c^4}{G} = 1.210256 \times 10^{44}\text{ N}$ and $\frac{c^2}{G} = 1.346635 \times 10^{27}\text{ kg}\,\text{m}^{-1}$.

**Two errors in the OA transcription:**
1. **Dropped exponent on $R^2$:** Writing `R/delta + delta/12` instead of `R^2/delta + delta/12` adds a dimensionless ratio $[L]/[L] = [1]$ to a length $[L]$, rendering the formula dimensionally inhomogeneous and underestimating $R^2/\Delta$ by a factor of $R$ ($10^2\text{ m}$ for a macroscopic bubble, or $10^{-12}\text{ m}$ in the opposite direction for a picometer void mote!).
2. **Omitted gravitational stiffness factor $c^4/G$ (or $c^2/G$):** Without $c^2/G \approx 1.35 \times 10^{27}\text{ kg/m}$, the numerical value is off by 27 orders of magnitude in kg (or 44 orders of magnitude in Joules).

### 1.2 Equation 2: Loup–Waite–Halerewicz ESAA Wall-Thickness Bound

Immediately below, in discussing the *Ex Somnium Ad Astra* (ESAA) warp metric of Loup, Waite, and Halerewicz (2001), the OA article prints:

```text
delta (less than)= 10^2(v/c)l A0
```

> *"where v = warp bubble velocity, l = Planck length, and A is the minimal lapse function in the ESAA metric."*

**Primary-source check (`Loup, Waite & Halerewicz 2001`, `arXiv:gr-qc/0107097v2`, Eq. 34, p. 8, identical to `orionsarm.com/fm_store/Warp Drive_F-Loup.pdf`):**
Loup et al. modify Alcubierre's metric by introducing a position-dependent lapse function $A(r_s)$:

$$ds^2 = -A(r_s)^2 c^2 dt^2 + \big(dx - v_s f(r_s)\,dt\big)^2 + dy^2 + dz^2,$$

with $A = 1$ inside the passenger region and at spatial infinity, rising to a **large peak value $A_0 \gg 1$ inside the warp wall** (e.g. $A_0 \sim 10^{16}\text{–}10^{49}$ in their Sections 3–4). Their Eq. (34) reads:

$$\Delta \le 10^2 \left(\frac{v_s}{c}\right) \ell_{\mathrm{Pl}} A_0.$$

**Four cascading errors — one in OA's gloss, three in Loup et al. (2001) itself:**
1. **Inverted OA gloss ("minimal lapse"):** Calling $A_0$ *"the minimal lapse function"* inverts the sign of the mechanism: $A_0 \gg 1$ is the **maximal** lapse inside the wall. If $A_0 \ll 1$ were minimal, $\Delta$ would shrink *below* the Planck length $\ell_{\mathrm{Pl}} = 1.616 \times 10^{-35}\text{ m}$ and $|E| \propto 1/(A_0^2 \Delta)$ would *blow up* by $A_0^{-3}$ rather than decrease.
2. **Coordinate $T^{00}$ vs. physical Eulerian energy density ($A_0^{-4}$ vs. $A_0^{-2}$) and dropped exponent on $v_s^2$:** In Loup et al. Eqs. (8), (14), (36), and (38), the authors compute contravariant coordinate $T^{00} = -\frac{v_s^2 (\partial_\rho f)^2}{32\pi A^4}$ (dropping the square on $v_s^2$ in Eqs. 14 and 36, though restoring $v_s^2$ in the integrated Eqs. 38–39) and integrate $\int T^{00}\,d^3x \propto A_0^{-4}$. However, the unit future-directed normal to $\Sigma_t$ is $n^\mu = (1/A, v_s f/A, 0, 0)$ with $n_\mu = (-A, 0, 0, 0)$, so the **physical Eulerian energy density** measured by zero-angular-momentum observers is
   $$\rho_{\mathrm{Euler}} = T_{\mu\nu} n^\mu n^\nu = A^2 T^{00} = -\frac{c^4}{32\pi G}\frac{v_s^2 \big((\partial_y f)^2 + (\partial_z f)^2\big)}{A^2},$$
   which scales as $A_0^{-2}$, **not** $A_0^{-4}$!
3. **Omitted $\nabla A$ curvature stresses that violate NEC, WEC, SEC, and DEC even at $v_s = 0$:** Because $A(r_s)$ must rise from $1$ to $A_0 \gg 1$ and fall back to $1$ across the wall, $A'(r)$ and $A''(r)$ are enormous. Even for a **stationary** bubble ($v_s = 0$), direct differentiation of $ds^2 = -A(r)^2 dt^2 + dr^2 + r^2 d\Omega^2$ (`verify_static_esaa_lapse_shell()` in [`src/void_mote.py`](../src/void_mote.py)) gives:
   $$\rho_{\mathrm{Euler}}\big|_{v_s=0} = 0, \qquad p_{\hat{r}}\big|_{v_s=0} = \frac{c^4}{4\pi G}\frac{A'(r)}{r A(r)}, \qquad p_{\hat{\perp}}\big|_{v_s=0} = \frac{c^4}{8\pi G}\frac{r A''(r) + A'(r)}{r A(r)},$$
   with 4D Kretschmann scalar
   $$K\big|_{v_s=0} = R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma} = \frac{4\big(r^2 A''(r)^2 + 2 A'(r)^2\big)}{r^2 A(r)^2} > 0.$$
   (This immediately refutes Appendix A.1 of **Bobrick & Martire 2021**, which treated the non-closed 1-form $A(r_s)\,dt$ as an exact differential $d\bar{t}$ and claimed Loup's metric is diffeomorphic to Alcubierre; Alcubierre at $v_s = 0$ is flat Minkowski space with $K = 0$.) On the outer half of the ESAA lapse ramp where $A(r)$ falls from $A_0$ back to $1$, $A'(r) < 0$, so:
   $$\rho_{\mathrm{Euler}} + p_{\hat{r}} = \frac{c^4}{4\pi G}\frac{A'(r)}{r A(r)} < 0,$$
   violating NEC, WEC (for radially boosted observers), SEC, and DEC **at zero velocity**, with integrated radial NEC deficit across $[r_{\mathrm{peak}}, r_{\mathrm{out}}]$:
   $$\int_{r_{\mathrm{peak}}}^{r_{\mathrm{out}}} 4\pi r^2 (\rho + p_{\hat{r}})\,dr = \frac{c^4}{G}\int_{r_{\mathrm{peak}}}^{r_{\mathrm{out}}} r (\ln A)'\,dr = -\frac{c^4}{G}\!\left(r_{\mathrm{peak}}\ln A_0 + \int_{r_{\mathrm{peak}}}^{r_{\mathrm{out}}} \ln A(r)\,dr\right) < -\frac{c^4 r_{\mathrm{peak}}}{G}\ln A_0.$$
4. **Invalid application of the Ford–Roman geodesic quantum inequality:** Pfenning and Ford (1997) derived $\Delta \lesssim 10^2 (v_s/c)\ell_{\mathrm{Pl}}$ by sampling $T_{\mu\nu} u^\mu u^\nu$ along a **timelike geodesic** over proper time $\tau_0 \ll (\text{curvature scale})$. In the ESAA metric, an Eulerian observer at fixed $\xi$ has proper 4-acceleration $a_{\hat{i}} = \partial_{\hat{i}} \ln A \sim \frac{\ln A_0}{\Delta}$ (**super-Planckian non-geodesic acceleration** if $\Delta \sim 10^2 \ell_{\mathrm{Pl}} A_0$ is not wide enough, and non-zero everywhere $A' \ne 0$). Meanwhile, actual **timelike geodesics** in the static/slowly moving wall conserve Killing energy $e = A(r)\gamma_{\mathrm{Euler}}(r) = \gamma_\infty$:
   - Any geodesic entering from outside with Lorentz factor $\gamma_\infty \le A_0$ **cannot even penetrate the peak of the wall**—it reflects classically off the gravitational potential barrier $\Phi_{\mathrm{eff}} = c^2 \ln A(r)$ where $A(r) = \gamma_\infty$!
   - Any geodesic energetic enough to cross the peak ($\gamma_\infty > A_0$) has local Lorentz factor $\gamma_{\mathrm{Euler}}(r) = \gamma_\infty / A(r) > A_0$ at the wall edges where $A(r) \approx 1$, boosting the sampled negative energy density by $\gamma_{\mathrm{Euler}}^2 \sim A_0^2$ and **cancelling** the $A_0^{-2}$ suppression!

---

## 2. Exact Metric of the Void Mote

Combining Orion's Arm's *"Void Bubble"*, *"Void Pocket"*, and *"Reactionless Drives"* specifications, a **void mote** is an asymptotically flat $3+1$ ADM spacetime with metric

$$ds^2 = -A(t, \vec{x})^2 c^2 dt^2 + B(t, \vec{x})^2 \delta_{ij}\big(dx^i - v^i(t, \vec{x})\,dt\big)\big(dx^j - v^j(t, \vec{x})\,dt\big),$$

centered on a trajectory $\vec{x}_s(t) = (x_s(t), 0, 0)$ with subluminal instantaneous velocity $v_s(t) = \dot{x}_s(t)$ ($|v_s(t)| < c$) and coordinate acceleration $a_s(t) = \dot{v}_s(t)$. Let $\xi = x - x_s(t)$, $\rho = \sqrt{y^2 + z^2}$, and $r_s = \sqrt{\xi^2 + \rho^2}$, with $\cos\theta = \xi / r_s$ and $\sin\theta = \rho / r_s$.

### 2.1 Four-Region Radial Structure (Van Den Broeck + ESAA)

Following Van Den Broeck (1999) and Drashner's *"Void Pocket"* diagram, the radial coordinate $r_s \ge 0$ is partitioned into four concentric spherical zones ($0 < \tilde{R} < \tilde{R}+\tilde{\Delta} < R - \Delta/2 < R + \Delta/2$):

| Region | Coordinate range $r_s$ | Lapse $A(r_s)$ | Spatial scale $B(r_s)$ | Shift shape $f(r_s)$ | Physical role |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **I (Interior pocket)** | $[0,\, \tilde{R}]$ | $1$ | $1 + \alpha$ | $1$ | Flat interior pocket of proper radius $R_{\mathrm{int}} = (1+\alpha)\tilde{R}$ ($50\text{–}200\text{ m}$) |
| **II (VDB neck)** | $(\tilde{R},\, \tilde{R}+\tilde{\Delta})$ | $1$ | $1 + \alpha\, h_{\mathrm{VDB}}(w)$ | $1$ | Spatial funnel shrinking areal radius $r_s B(r_s)$ down to throat $R_{\mathrm{throat}} \sim 1\text{ pm}$ |
| **III (Buffer)** | $[\tilde{R}+\tilde{\Delta},\, R - \frac{\Delta}{2}]$ | $1$ | $1$ | $1$ | Locally flat co-moving collar separating pocket curvature from shift shear |
| **IV (Warp/ESAA wall)** | $(R - \frac{\Delta}{2},\, R + \frac{\Delta}{2})$ | $A_{\mathrm{ESAA}}(r_s) \ge 1$ | $1$ | $f_{\mathrm{wall}}(r_s) \in (0, 1)$ | Shift transition from $f=1$ (co-moving) to $f=0$ (exterior rest frame) |
| **Exterior** | $[R + \frac{\Delta}{2},\, \infty)$ | $1$ | $1$ | $0$ | Exact Minkowski spacetime $\eta_{\mu\nu}$ (for an empty mote) |

In Region II, Van Den Broeck (1999, Eq. 8) sets $w = (\tilde{R} + \tilde{\Delta} - r_s)/\tilde{\Delta} \in (0, 1)$ and $h_{\mathrm{VDB}}(w) = n w^{n-1} - (n-1) w^n$ ($n = 80$), which is $C^1$ at $w = 0, 1$ ($B'=0$ at both ends) and $C^{n-2}$ at the outer edge $w = 0$.

### 2.2 Shift Vector Variants: Alcubierre vs. Natário

Orion's Arm specifies two shift topologies (`oa_reactionless_drives.html`):
1. **Alcubierre shift** (used in *Displacement Drive* nodes):
   $$\vec{v}_{\mathrm{Alc}}(t, \vec{x}) = v_s(t)\, f(r_s)\, \hat{e}_x, \qquad \theta_{\mathrm{Euler}} = \nabla\cdot \vec{v}_{\mathrm{Alc}} / A = \frac{v_s(t)}{A(r_s)} f'(r_s)\cos\theta \ne 0.$$
2. **Natário zero-expansion shift** (used in *Void Drive* nodes; Natário 2002, `arXiv:gr-qc/0110086v3`, §2):
   Writing $n_{\mathrm{Nat}}(r_s) = \frac{1}{2} f(r_s)$ so $f(0) = 1$ and $f(\infty) = 0$, the divergence-free vector field $\vec{v}_{\mathrm{Nat}}$ ($\nabla\cdot \vec{v}_{\mathrm{Nat}} \equiv 0$ on Euclidean $\mathbb{R}^3$ where $B=1$) has spherical components:
   $$v^{\hat{r}}_{\mathrm{Nat}}(t, r_s, \theta) = v_s(t)\, f(r_s)\cos\theta, \qquad v^{\hat{\theta}}_{\mathrm{Nat}}(t, r_s, \theta) = -\frac{1}{2} v_s(t)\big(2 f(r_s) + r_s f'(r_s)\big)\sin\theta, \qquad v^{\hat{\phi}}_{\mathrm{Nat}} = 0.$$
   Because $v^{\hat{\theta}}_{\mathrm{Nat}}$ contains $r_s f'(r_s) \sim R/\Delta \gg 1$, **maintaining zero volume expansion forces relativistic/superluminal tangential shear velocities inside any thin wall** ($\Delta \ll R$).

---

## 3. Orthonormal Stress-Energy Tensor $T_{\hat{a}\hat{b}}$

Projecting $G_{\mu\nu} = \frac{8\pi G}{c^4} T_{\mu\nu}$ onto the Eulerian orthonormal tetrad
$$e_{\hat{0}}^\mu = n^\mu = \left(\frac{1}{A},\, \frac{v^i}{A}\right), \qquad e_{\hat{i}}^\mu = \left(0,\, \frac{\delta_i^j}{B}\right)$$
(verified by direct 4D Christoffel differentiation in [`src/void_mote.py`](../src/void_mote.py), functions `verify_static_vdb_pocket`, `verify_void_mote_axisymmetric_adm`, `verify_overlapping_vdb_esaa_alcubierre`, and `verify_natario_void_mote_and_thin_wall_scaling`):

### 3.1 Region II: Van Den Broeck Pocket Neck ($A = 1, f = 1, B = B(r_s)$)

Inside $f(r_s) \equiv 1$, the co-moving coordinate transformation $\xi = x - x_s(t)$ eliminates $v_s(t)$ and $\dot{v}_s(t)$ ($d\xi = dx - v_s(t)\,dt$), so Region II's local curvature is **static and spherical** even when the mote accelerates. Its orthonormal components ($r \equiv r_s$, prime $= d/dr$) are:

$$\rho_{\mathrm{II}}(r) = \frac{c^4}{8\pi G}\left(\frac{B'^2}{B^4} - \frac{2 B''}{B^3} - \frac{4 B'}{r B^3}\right),$$

$$p_{\hat{r},\mathrm{II}}(r) = \frac{c^4}{8\pi G}\frac{B'(2 B + r B')}{r B^4}, \qquad p_{\hat{\theta},\mathrm{II}}(r) = p_{\hat{\phi},\mathrm{II}}(r) = \frac{c^4}{8\pi G}\frac{r B B'' - r B'^2 + B B'}{r B^4}, \qquad f_{\hat{i},\mathrm{II}} = 0.$$

**Two general identities in Region II:**
1. **Universal Transverse NEC Violation Identity:** Adding $\rho_{\mathrm{II}}$ and $p_{\hat{\theta},\mathrm{II}}$ cancels the $B'^2/B^4$ nonlinearity identically:
   $$\rho_{\mathrm{II}}(r) + p_{\hat{\theta},\mathrm{II}}(r) = -\frac{c^4}{8\pi G\, r^3 B(r)^3}\frac{d}{dr}\!\big(r^3 B'(r)\big).$$
   Multiplying by $8\pi r^3 B^3 > 0$ and integrating across ANY smooth neck $[\tilde{R}, \tilde{R}+\tilde{\Delta}]$ with $B'(\tilde{R}) = B'(\tilde{R}+\tilde{\Delta}) = 0$ yields:
   $$\int_{\tilde{R}}^{\tilde{R}+\tilde{\Delta}} 8\pi r^3 B(r)^3 \big(\rho_{\mathrm{II}}(r) + p_{\hat{\theta},\mathrm{II}}(r)\big)\,dr = -\frac{c^4}{G}\Big[r^3 B'(r)\Big]_{\tilde{R}}^{\tilde{R}+\tilde{\Delta}} = 0.$$
   Since $r^3 B'(r)$ cannot be identically zero when $B(\tilde{R}) = 1+\alpha > 1 = B(\tilde{R}+\tilde{\Delta})$, **every $C^2$ Van Den Broeck pocket profile must strictly violate the Null Energy Condition ($\rho + p_{\hat{\perp}} < 0$) on a subinterval of the neck**, no matter how the shape function $B(r)$ is engineered!
2. **Misner–Sharp Mass and Zero-ADM-Mass Screening Identity:** Let $R_{\mathrm{areal}}(r) = r B(r)$ be the areal radius of coordinate spheres. Defining the Misner–Sharp gravitational mass
   $$m(r) = \frac{c^2 R_{\mathrm{areal}}(r)}{2G}\!\left[1 - \left(\frac{R_{\mathrm{areal}}'(r)}{B(r)}\right)^2\right] = -\frac{c^2}{2G}\frac{r^2 B'(2B + r B')}{B},$$
   direct differentiation gives the exact identity
   $$\frac{dm}{dr} = \frac{4\pi}{c^2} R_{\mathrm{areal}}(r)^2 R_{\mathrm{areal}}'(r)\, \rho_{\mathrm{II}}(r).$$
   Because $B'(r) = 0$ in Region I ($r \le \tilde{R}$) and in Region III ($r \ge \tilde{R}+\tilde{\Delta}$), an empty Van Den Broeck pocket has $m(\tilde{R}) = 0$ and **$m(\tilde{R}+\tilde{\Delta}) = M_{\mathrm{ADM}} = 0$ identically**, even though its proper-volume integrals $E_{\mathrm{II},-} = \int_{\rho<0} 4\pi r^2 B^3 \rho\,dr$ and $E_{\mathrm{II},+} = \int_{\rho>0} 4\pi r^2 B^3 \rho\,dr$ are each of **solar-mass magnitude** ($|E_{\mathrm{II},\pm}| \sim M_\odot c^2$)! Why don't $+2.45\,M_\odot$ and $-0.69\,M_\odot$ leave $+1.75\,M_\odot$ of exterior ADM mass? Because inside the funnel where $R_{\mathrm{areal}}$ shrinks from $100\text{ m}$ down to $1.46\text{ fm}$, **$R_{\mathrm{areal}}'(r) < 0$ reverses the sign of $dm/dr$**, while at the minimum areal throat $r_{\mathrm{throat}}$ (where $R_{\mathrm{areal}}'(r_{\mathrm{throat}}) = 0$), the Misner–Sharp mass hits its horizon saturation ceiling $m(r_{\mathrm{throat}}) = \frac{c^2 R_{\mathrm{throat}}}{2G}$!

### 3.2 Overlapping $(A, B, f)$ Theorem: Why ESAA Cannot Suppress the VDB Neck

In `verify_overlapping_vdb_esaa_alcubierre()` ([`src/void_mote.py`](../src/void_mote.py)), we compute $\rho_{\mathrm{Euler}}$ when $A(r)$, $B(r)$, and $f(r)$ all vary on the same interval:

$$\rho_{\mathrm{Euler}}(r,\theta) = \underbrace{\frac{c^4}{8\pi G}\left(\frac{B'^2}{B^4} - \frac{2B''}{B^3} - \frac{4B'}{r B^3}\right)}_{\text{3-Ricci scalar } {}^{(3)}R / (16\pi) \text{ — independent of } A(r)!} - \frac{c^4 v_s(t)^2}{32\pi G A(r)^2 B(r)^2}\Big[B^2 f'^2 \sin^2\theta - 4(f-1)B'(3(f-1)B' + 2 B f')\cos^2\theta\Big].$$

Because the spatial 3-Ricci scalar ${}^{(3)}R$ of $\gamma_{ij} = B(r)^2 \delta_{ij}$ is intrinsic to the $K_{ij} = 0$ slice $\Sigma_t$ (the textbook Hamiltonian constraint when extrinsic curvature vanishes), **$A(r)^2$ does not enter the static Van Den Broeck neck energy density**. Loup et al.'s claimed $A_0$-suppression applies only to the $K_{ij} \ne 0$ shift wall (Region IV); overlapping an arbitrarily large ESAA lapse $A_0$ on top of Region II leaves $E_{\mathrm{II},-}$ unchanged (for Van Den Broeck's $n = 80$ polynomial profile, $-0.347\,M_\odot$ on a $50\text{ m}$ pocket; note that the numerical coefficient depends at $O(1)$ on the chosen neck profile $B(r)$, whereas NEC violation itself is profile-independent by §3.1).

### 3.3 Region IV: Accelerating Alcubierre + ESAA Wall ($B = 1$, $v_s(t)$ Time-Dependent)

In comoving cylindrical coordinates $(t, \xi, \rho, \phi)$ with $G = c = 1$ (multiply by $\frac{c^4}{G}$ for SI), the 4D Christoffel-to-tetrad projection for arbitrary axisymmetric $f(\xi, \rho)$, $A(\xi, \rho)$, and **accelerating** $v_s(t)$ yields:

$$\rho_{\mathrm{IV}} = T_{\hat{0}\hat{0}} = -\frac{v_s(t)^2 (\partial_\rho f)^2}{32\pi A^2},$$

$$f_{\hat{\xi}} = T_{\hat{0}\hat{\xi}} = \frac{v_s(t)}{16\pi \rho A^2}\Big(\rho A\,\partial_\rho^2 f + A\,\partial_\rho f - \rho (\partial_\rho A)(\partial_\rho f)\Big),$$

$$f_{\hat{\rho}} = T_{\hat{0}\hat{\rho}} = \frac{v_s(t)}{16\pi A^2}\Big(-A\,\partial_\xi\partial_\rho f + 2(\partial_\rho A)(\partial_\xi f) - (\partial_\xi A)(\partial_\rho f)\Big), \qquad f_{\hat{\phi}} = 0.$$

**Acceleration dependence ($\dot{v}_s(t) \ne 0$):**
Neither the Eulerian energy density $\rho_{\mathrm{IV}}$ nor the momentum density components $T^{\hat{0}\hat{i}} = -f_{\hat{i}}$ contain $\dot{v}_s(t)$, because the extrinsic curvature $K_{ij} = \frac{1}{2A}\mathcal{L}_\beta \gamma_{ij}$ depends only on the instantaneous velocity $v_s(t)$. The acceleration $\dot{v}_s(t)$ enters **exclusively** in the spatial stress tensor $T_{\hat{i}\hat{j}}$ via the Lie derivative $\mathcal{L}_n K_{ij}$:

$$\frac{\partial p_{\hat{\xi}}}{\partial \dot{v}_s} = 0, \qquad \frac{\partial p_{\hat{\rho}}}{\partial \dot{v}_s} = \frac{\partial p_{\hat{\phi}}}{\partial \dot{v}_s} = -\frac{\partial_\xi f}{8\pi A^2}, \qquad \frac{\partial T_{\hat{\xi}\hat{\rho}}}{\partial \dot{v}_s} = +\frac{\partial_\rho f}{16\pi A^2}.$$

Setting $A \equiv 1$ gives the complete time-dependent Alcubierre stress tensor:

$$\begin{aligned}
p_{\hat{\xi}}\big|_{A=1} &= -\frac{3 v_s(t)^2 (\partial_\rho f)^2}{32\pi} = 3\rho_{\mathrm{IV}}, \\
p_{\hat{\rho}}\big|_{A=1} &= \frac{v_s(t)^2\big((\partial_\rho f)^2 - 4(\partial_\xi f)^2 + 4(1 - f)\partial_\xi^2 f\big) - 4\dot{v}_s(t)\,\partial_\xi f}{32\pi}, \\
p_{\hat{\phi}}\big|_{A=1} &= \frac{v_s(t)^2\big(-(\partial_\rho f)^2 - 4(\partial_\xi f)^2 + 4(1 - f)\partial_\xi^2 f\big) - 4\dot{v}_s(t)\,\partial_\xi f}{32\pi}, \\
T_{\hat{\xi}\hat{\rho}}\big|_{A=1} &= \frac{v_s(t)^2\big(2(\partial_\rho f)(\partial_\xi f) - (1 - f)\partial_\xi\partial_\rho f\big) + \dot{v}_s(t)\,\partial_\rho f}{16\pi}.
\end{aligned}$$

On the equatorial plane $\xi = 0$ at constant velocity ($\partial_\xi f = \partial_\xi\partial_\rho f = \dot{v}_s = 0$), a spherical wall $f = F(\sqrt{\xi^2+\rho^2})$ has $\partial_\xi^2 f\big|_{\xi=0} = \frac{F'(\rho)}{\rho} \ne 0$, so the spatial block is diagonal with principal pressures $(p_{\hat{\xi}}, p_{\hat{\rho}}, p_{\hat{\phi}}) = \left(+3\rho_{\mathrm{IV}},\, -\rho_{\mathrm{IV}} + \frac{v_s^2(1-F)F'(\rho)}{8\pi\rho},\, +\rho_{\mathrm{IV}} + \frac{v_s^2(1-F)F'(\rho)}{8\pi\rho}\right)$ (reducing to $(+3\rho_{\mathrm{IV}}, -\rho_{\mathrm{IV}}, +\rho_{\mathrm{IV}})$ only on a cylindrical wall where $\partial_\xi^2 f = 0$).

### 3.4 Region IV: Natário Zero-Expansion Wall & the $O(R^4/\Delta^3)$ Thin-Wall Penalty

For Natário's divergence-free shift ($K = 0$) with lapse $A(r)$ and $B = 1$, the orthonormal extrinsic curvature components are
$$K_{\hat{r}\hat{r}} = \frac{v_s f'(r)\cos\theta}{A(r)}, \qquad K_{\hat{\theta}\hat{\theta}} = K_{\hat{\phi}\hat{\phi}} = -\frac{v_s f'(r)\cos\theta}{2 A(r)}, \qquad K_{\hat{r}\hat{\theta}} = -\frac{v_s \big(2 f'(r) + r f''(r)\big)\sin\theta}{4 A(r)},$$
giving Eulerian energy density:

$$\rho_{\mathrm{Nat}}(r,\theta) = -\frac{c^4}{16\pi G} K_{\hat{i}\hat{j}}K^{\hat{i}\hat{j}} = -\frac{c^4 v_s^2}{128\pi G A(r)^2}\Big[12 f'(r)^2 \cos^2\theta + \big(2 f'(r) + r f''(r)\big)^2 \sin^2\theta\Big] \le 0.$$

Integrating over solid angle $d\Omega = 2\pi \sin\theta\,d\theta$ compares Alcubierre and Natário shell-by-shell:

$$\frac{dE_{\mathrm{Alc}}}{dr} = -\frac{c^4 v_s^2}{12 G}\frac{r^2 f'(r)^2}{A(r)^2}, \qquad \frac{dE_{\mathrm{Nat}}}{dr} = -\frac{c^4 v_s^2}{48 G}\frac{r^2\big(r^2 f''(r)^2 + 4 r f'(r) f''(r) + 10 f'(r)^2\big)}{A(r)^2}.$$

Note that Pfenning and Ford's piecewise-linear profile has a Dirac-delta $f''(r)$ at the wall corners, which gives **infinite** negative energy ($-\infty$) in Natário's metric! Evaluating both on the smooth $C^2$ quintic transition $f_q(u) = 1 - 10u^3 + 15u^4 - 6u^5$ ($u = \frac{r - (R - \Delta/2)}{\Delta} \in [0, 1]$, where $f_q' = f_q'' = 0$ at both boundaries) at $A = 1$ gives exact rational formulas (`verify_natario_void_mote_and_thin_wall_scaling()`):

$$E_{\mathrm{Alc}}^{(C^2)} = -\frac{5 c^4 v_s^2}{42 G c^2}\left(\frac{R^2}{\Delta} + \frac{\Delta}{44}\right), \qquad E_{\mathrm{Nat}}^{(C^2)} = -\frac{c^4 v_s^2}{G c^2}\left(\frac{5 R^4}{14 \Delta^3} + \frac{25 R^2}{84 \Delta} + \frac{15 \Delta}{2464}\right).$$

**Result:** For any thin wall $\Delta \ll R$, Natário's zero-expansion bubble requires $\frac{3}{\Delta^2} R^2$ times **more** negative energy than Alcubierre's ($\frac{E_{\mathrm{Nat}}}{E_{\mathrm{Alc}}} \to 3 \left(\frac{R}{\Delta}\right)^2$). For a $R = 1\text{ pm}$ void mote with a quantum-inequality wall $\Delta \sim 10^2 \ell_{\mathrm{Pl}} \approx 1.6 \times 10^{-33}\text{ m}$, $(R/\Delta)^2 \approx 4 \times 10^{41}$—so switching from Alcubierre to Natário *worsens* the negative-energy deficit by **42 orders of magnitude**!

---

## 4. Which Energy Conditions Fail, and Where

Recall the four standard pointwise energy conditions for $T_{\mu\nu}$:
- **Null Energy Condition (NEC):** $T_{\mu\nu} k^\mu k^\nu \ge 0$ for all null $k^\mu$.
- **Weak Energy Condition (WEC):** $T_{\mu\nu} u^\mu u^\nu \ge 0$ for all timelike $u^\mu$ (implies NEC by continuity).
- **Strong Energy Condition (SEC):** $(T_{\mu\nu} - \frac{1}{2} T g_{\mu\nu}) u^\mu u^\nu \ge 0$ for all timelike $u^\mu$ (implies NEC by continuity).
- **Dominant Energy Condition (DEC):** WEC holds and $-T^\mu{}_\nu u^\nu$ is future-directed causal for all future-directed timelike $u^\mu$ (implies WEC and NEC).

Furthermore, in Hawking and Ellis's (1973, §4.3) algebraic classification of $T^\mu{}_\nu$, a stress-energy tensor is **Type I** if it admits a timelike eigenvector (diagonalizable by a local Lorentz boost to $\operatorname{diag}(\tilde{\rho}, \tilde{p}_1, \tilde{p}_2, \tilde{p}_3)$), **Type II** at the null-eigenvector boundary, and **Type IV** if the full $4\times 4$ mixed Lorentz operator $T^{\hat{a}}{}_{\hat{b}}$ has complex conjugate eigenvalues and no real causal eigenvector. When off-axis spatial shear vanishes along $\hat{f}$, negativity of the 2D $(\hat{0}, \hat{f})$ projected discriminant
$$\Delta_{\mathrm{2D}} = (\rho + p_{\parallel})^2 - 4 |\vec{f}|^2 < 0$$
characterizes Type IV directly; when transverse spatial shear $T_{\hat{\xi}\hat{\rho}} \ne 0$ is present, $\Delta_{\mathrm{2D}} < 0$ alone does not fix the $4\times 4$ Segre type (for example, $T_{\hat{0}\hat{x}} = 1, T_{\hat{x}\hat{y}} = 2$ has $\Delta_{\mathrm{2D}} = -4 < 0$ yet $(2,0,-1,0)$ is a timelike zero eigenvector so the tensor is Type I; see [`reviews/wave2-astra-blind-framing-audit.md`](../reviews/wave2-astra-blind-framing-audit.md) §2), **but $\Delta_{\mathrm{2D}} < 0$ STILL unconditionally violates NEC, WEC, SEC, and DEC** along $\hat{k}_\pm = \hat{e}_0 \mp \vec{f}/|\vec{f}|$, since $T_{\hat{a}\hat{b}} k_\pm^{\hat{a}} k_\pm^{\hat{b}} = \rho + p_\parallel - 2|\vec{f}| < \rho + p_\parallel - |\rho + p_\parallel| \le 0$.

| Spatial Zone of the Void Mote | Hawking–Ellis / Null Flux Structure | NEC | WEC | SEC | DEC | Mechanism & Locus of Failure |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **Region I** ($0 \le r_s \le \tilde{R}$, empty interior) | Type I ($T_{\hat{a}\hat{b}} = 0$) | Holds | Holds | Holds | Holds | Locally flat Minkowski interior ($R^\mu{}_{\nu\rho\sigma} = 0$). |
| **Region IIa: Inner VDB neck** ($w \in (w_0, 1]$, i.e. $\tilde{R} < r_s < r_0$ with $w_0 = 0.981190$ for $n=80$) | Type I ($\rho_{\mathrm{II}} > 0$) | **Fails** on $(w_0, w_{\mathrm{NEC}})$; holds on $[w_{\mathrm{NEC}}, 1]$ | **Fails** on $(w_0, w_{\mathrm{NEC}})$ | Holds near $w=1$; **Fails** on $(w_0, w_{\mathrm{NEC}})$ | **Fails** on $(w_0, w_{\mathrm{NEC}})$ | By §3.1, $\rho_{\mathrm{II}} + p_{\hat{\perp}} \propto -(r B'' + 3 B')$, which for $n=80, \tilde{R}=\tilde{\Delta}$ ($r/\tilde{\Delta} = 2 - w$) vanishes at $82 w^2 - 239 w + 156 = 0$, i.e. $w_{\mathrm{NEC}} = \frac{239 - \sqrt{5977}}{164} \approx 0.98685557$ (just inside the inflection point $w = \frac{78}{79} \approx 0.98734$ where $B'' = 0$). On $(0.981190, 0.986856)$, $\rho_{\mathrm{II}} > 0$ while $\rho_{\mathrm{II}} + p_{\hat{\perp}} < 0$, violating NEC, WEC, SEC, and DEC. |
| **Region IIb: Outer VDB neck & throat** ($w \in (0, w_0)$, containing $w_{\mathrm{throat}} = 0.54404$) | Type I ($\rho_{\mathrm{II}} < 0$) | **Fails** | **Fails** | **Fails** | **Fails** | $\rho_{\mathrm{II}} < 0$ everywhere on $(0, 0.98119)$, peaking for $\tilde{R}=\tilde{\Delta}, n=80$ at $w_{\mathrm{peak}} = 0.57577$ with $\rho_{\min} = -175.93\,\frac{c^4}{G\tilde{\Delta}^2}$ (correcting a misprint in Van Den Broeck 1999, p. 4, which printed $w = 0.349$ and $-4.9\times 10^2/\tilde{\Delta}^2$, where in fact $\rho_{\mathrm{II}}(0.349) \approx -1.6\times 10^{-14}\,\frac{c^4}{G\tilde{\Delta}^2}$), and $\rho_{\mathrm{II}} + p_{\hat{\perp}} < 0$ across the entire outer 98.69% of the neck. |
| **Region III** ($\tilde{R}+\tilde{\Delta} \le r_s \le R - \Delta/2$) | Type I ($T_{\hat{a}\hat{b}} = 0$) | Holds | Holds | Holds | Holds | Locally flat co-moving buffer. |
| **Region IVa: Alcubierre shift wall ($A=1$), off-axis ($\rho > 0$)** | $\Delta_{\mathrm{2D}} < 0$ generic for $v_s \ll 1$ (**Type IV** where $T_{\hat{\xi}\hat{\rho}} = 0$ and $2|f_{\hat{\xi}}| > |\rho_{\mathrm{IV}} + p_{\hat{\xi}}|$) | **Fails** everywhere | **Fails** everywhere | **Fails** everywhere | **Fails** everywhere | $\rho_{\mathrm{IV}} = -\frac{v_s^2(\partial_\rho f)^2}{32\pi} < 0$ violates WEC & DEC directly; $p_{\hat{\xi}} = 3\rho_{\mathrm{IV}} < 0$ gives $\rho_{\mathrm{IV}} + p_{\hat{\xi}} = 4\rho_{\mathrm{IV}} < 0$, violating NEC and hence SEC everywhere $\partial_\rho f \ne 0$. |
| **Region IVb: Alcubierre forward/aft polar axis ($\rho = 0, \xi = \pm r_s, A=1$)** | **Pure Type IV** (on axis $T_{\hat{\xi}\hat{\rho}} = 0$ and $\partial_\rho^2 f \ne 0$) | **Fails** (where $\partial_\rho^2 f \ne 0$) | **Fails** | **Fails** | **Fails** | On the axis $\rho = 0$, $\partial_\rho f = 0$ and shear $T_{\hat{\xi}\hat{\rho}} = 0$, **but** by L'Hôpital's rule $f_{\hat{\xi}}\big|_{\rho=0} = \frac{v_s}{8\pi}\partial_\rho^2 f \ne 0$ for spherical $f(\sqrt{\xi^2+\rho^2})$ ($(\partial_\rho^2 f)|_{\rho=0} = f'(r_s)/r_s < 0$)! With $\rho_{\mathrm{IV}} = 0$, $p_{\hat{\xi}} = 0$, and zero off-axis shear, $\Delta_{\mathrm{HE}} = -4 f_{\hat{\xi}}^2 < 0$ is genuinely Type IV on the polar axis, violating NEC, WEC, SEC, and DEC. |
| **Region IVc: Natário wall ($A=1$)** | **Type IV** / **Type I** ($\rho_{\mathrm{Nat}} < 0$) | **Fails** everywhere | **Fails** everywhere | **Fails** | **Fails** | Unlike Alcubierre, $\rho_{\mathrm{Nat}} < 0$ **even on the polar axis $\theta = 0, \pi$** ($\rho_{\mathrm{Nat}}(r, 0) = -\frac{3 v_s^2 f'(r)^2}{32\pi} < 0$), enveloping the entire $4\pi$ sphere in negative energy density. |
| **Region IVd: ESAA lapse shell ($A_0 > 1$), outer ramp ($A'(r) < 0$)** | Type I (at $v_s = 0$); Type I / IV (at $v_s > 0$) | **Fails** even at $v_s = 0$! | **Fails** even at $v_s = 0$! | **Fails** | **Fails** | At $v_s = 0$, $\rho = 0$ while $p_{\hat{r}} = \frac{A'}{4\pi r A} < 0 \implies \rho + p_{\hat{r}} < 0$ across the entire outer ramp $A' < 0$. |

> **Comparison with Lentz (2021) and Santiago–Schuster–Visser (2022):** Lentz (`arXiv:2006.07125v2`) constructed shift vectors with $\rho_{\mathrm{Euler}} = T_{\hat{0}\hat{0}} \ge 0$ by making $K^2 > K_{ij}K^{ij}$, claiming WEC satisfaction. As Santiago, Schuster, and Visser (`arXiv:2105.03079v2`) proved for all unit-lapse flat-slice ($A=1, B=1$) warp metrics via the spatial curl identity $f_{\hat{i}} = \frac{1}{8\pi}(\nabla\times\vec{K})_i$, the isotropic-pressure relation $\bar{p} = \rho - \frac{1}{12\pi}\nabla_a(K n^a)$, and the integrated SEC identity $\int (\rho + \operatorname{tr} p)\,d^3x = -\frac{1}{4\pi}\int K_{ij}K^{ij}\,d^3x < 0$ (at constant velocity), checking $\rho_{\mathrm{Euler}} \ge 0$ in a single frame misses Hawking–Ellis Type IV flux violations ($|f_{\hat{i}}|$) and negative principal pressures: **every** nontrivial localized $A=1, B=1$ warp bubble violates NEC, WEC, SEC, and DEC. Our Region II + Region IV derivation above closes the $A \ne 1, B \ne 1$ loophole noted in Appendix B of Santiago et al. (2022) for the void mote: neither Van Den Broeck's $B(r)$ nor Loup's $A(r)$ can restore NEC, WEC, or DEC, and overlapping $A(r)$ cannot screen Region II's $-0.347\,M_\odot$ pocket-neck deficit.

---

## 5. How Much Negative Energy the Void Mote Actually Needs

Evaluating [`src/void_mote.py`](../src/void_mote.py) on the $C^2$ quintic shift profile $f_q(u)$ and Van Den Broeck's $n = 80$ neck polynomial gives the negative-energy mass equivalents $M_- = E_- / c^2$ across all five canonical regimes (`1 M_sun = 1.98841 × 10^30 kg`, `l_Pl = 1.616255 × 10^-35 m`; scaling exponents in $R_{\mathrm{ext}}, \Delta, R_{\mathrm{int}}$ are universal across smooth profiles, while numerical prefactors such as $\frac{5}{42}$ vs. $\frac{1}{12}$ and $-0.347$ depend at $O(1)$ on the specific wall/neck profile):

| Regime | $R_{\mathrm{ext}}$ | Wall $\Delta_{\mathrm{warp}}$ | $v_s/c$ | $A_0$ | Region IV Alcubierre ($C^2$ smooth) | Region IV Natário ($C^2$ smooth) | ESAA static lapse NEC ($v_s=0$) | Region II VDB Neck $E_{\mathrm{II},-}$ | **Total Mote Negative Energy (Alcubierre)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1. Macroscopic bubble** (no VDB pocket) | $100\text{ m}$ | $100\,\ell_{\mathrm{Pl}}$ | $1.00$ | $1$ | $-9.92 \times 10^{62}\text{ kg}$ ($-4.99\times 10^{32}\,M_\odot$) | $-1.14 \times 10^{133}\text{ kg}$ | $0$ | $0$ | **$-9.92 \times 10^{62}\text{ kg}$** ($\sim 10^{10}\times M_{\text{obs. univ.}}$) |
| **2. Van Den Broeck (1999) femtometer mote** ($100\text{ m}$ pocket) | $3\text{ fm}$ | $100\,\ell_{\mathrm{Pl}}$ | $1.00$ | $1$ | $-8.93 \times 10^{29}\text{ kg}$ ($-0.449\,M_\odot$) | $-9.23 \times 10^{66}\text{ kg}$ | $0$ | $-1.380 \times 10^{30}\text{ kg}$ ($-0.694\,M_\odot$) | **$-2.27 \times 10^{30}\text{ kg}$** (**$-1.14\,M_\odot$**) |
| **3. OA S:4 Displacement mote** ($50\text{ m}$ pocket, unit lapse) | $1\text{ pm}$ | $84\,\ell_{\mathrm{Pl}}$ | $0.84$ | $1$ | $-8.33 \times 10^{34}\text{ kg}$ ($-4.19\times 10^4\,M_\odot$) | $-1.36 \times 10^{77}\text{ kg}$ | $0$ | $-6.901 \times 10^{29}\text{ kg}$ ($-0.347\,M_\odot$) | **$-8.33 \times 10^{34}\text{ kg}$** (**$-41{,}900\,M_\odot$**) |
| **4. OA S:4 Displacement mote + ESAA lapse** ($50\text{ m}$ pocket) | $1\text{ pm}$ | $8.4\times 10^7\,\ell_{\mathrm{Pl}}$ | $0.84$ | $10^6$ | $-8.33 \times 10^{16}\text{ kg}$ | $-1.36 \times 10^{47}\text{ kg}$ | $-1.86 \times 10^{16}\text{ kg}$ | $-6.901 \times 10^{29}\text{ kg}$ ($-0.347\,M_\odot$) | **$-6.90 \times 10^{29}\text{ kg}$** (**$-0.347\,M_\odot \approx -1150\,M_{\mathrm{Jup}}$**) |
| **5. OA S:5 Halo mote** ($200\text{ m}$ pocket, unit lapse) | $1\text{ pm}$ | $99\,\ell_{\mathrm{Pl}}$ | $0.99$ | $1$ | $-9.82 \times 10^{34}\text{ kg}$ ($-4.94\times 10^4\,M_\odot$) | $-1.15 \times 10^{77}\text{ kg}$ | $0$ | $-2.760 \times 10^{30}\text{ kg}$ ($-1.388\,M_\odot$) | **$-9.82 \times 10^{34}\text{ kg}$** (**$-49{,}400\,M_\odot$**) |

*(Note: Pfenning–Ford piecewise-linear wall values have dominant $R^2/\Delta$ term equal to $\frac{7}{10}$ of the $C^2$ quintic Alcubierre value, since $\frac{1/12}{5/42} = \frac{7}{10}$, differing only at subleading $O(\Delta)$. In Regime 4, the $1/A_0^2$ suppression assumes $A(r) \equiv A_0$ is a flat plateau across the support of $f'(r)$, and the static ESAA radial NEC integral $\int_{\text{ramp}} 4\pi r^2(\rho + p_{\hat{r}})\,dr \approx -\frac{c^2}{G} R \ln A_0 = -1.86\times 10^{16}\text{ kg}$ is reported separately rather than added to Eulerian $\rho < 0$ energy, since $\rho_{\mathrm{ESAA}}|_{v_s=0} = 0$.)*

**Three stark quantitative conclusions:**
1. **Why OA's $1\text{ pm}$ mote is $10^5\times$ costlier in Region IV than Van Den Broeck's $3\text{ fm}$ mote:** Because $E_{\mathrm{IV}} \propto R_{\mathrm{ext}}^2 / \Delta$, enlarging the exterior radius from $3\times 10^{-15}\text{ m}$ to $10^{-12}\text{ m}$ multiplies the shift-wall negative energy by $(333.3)^2 \approx 1.11 \times 10^5$, pushing a single unit-lapse $1\text{ pm}$ mote to **$-41{,}900$ solar masses**!
2. **Even if one grants ESAA $A_0 = 10^6$ (or $A_0 \to \infty$), each $50\text{ m}$-pocket mote still requires $-0.347\,M_\odot$ ($-6.90 \times 10^{29}\text{ kg}$) of negative energy:** Because $A(r)$ cancels out of ${}^{(3)}R$, Region II's pocket neck scales linearly with internal pocket radius $R_{\mathrm{int}} = \alpha \tilde{R}$ ($E_{\mathrm{II},-} \approx -1.380 \times 10^{28}\text{ kg}\cdot (R_{\mathrm{int}} / 1\text{ m})$ when $\tilde{R} = \tilde{\Delta}$ and $n = 80$, independent of $\tilde{\Delta}$!). Even a **pocketless** $1\text{ pm}$ Alcubierre mote ($\alpha = 0$) with $A_0 = 10^6$ still requires $-8.33 \times 10^{16}\text{ kg}$ of dynamic negative energy plus $-1.86 \times 10^{16}\text{ kg}$ of static lapse-ramp NEC violation; reducing that below $1\text{ kg}$ would require $A_0 \gtrsim 10^{12}$ (an internal time-dilation gradient of a trillion-to-one across $10^{-12}\text{ m}$, still carrying $-3.7 \times 10^{16}\text{ kg}$ of static radial NEC violation $-\frac{c^2}{G} R \ln A_0$!).
3. **Natário nodes cannot have quantum-inequality-thin walls:** A $1\text{ pm}$ Natário void mote with $\Delta \sim 10^2 \ell_{\mathrm{Pl}}$ requires $-1.36 \times 10^{77}\text{ kg}$ of negative energy ($\sim 10^{24}$ observable-universe masses) due to the $(R/\Delta)^2$ tangential shear blowup. Only a **thick-walled** Natário bubble ($\Delta \sim R_{\mathrm{ext}} = 1\text{ pm}$, violating Ford–Roman quantum inequalities by 21 orders of magnitude) brings Region IV down to $-\frac{c^2}{G} R_{\mathrm{ext}} v_s^2 \sim -10^{15}\text{ kg}$.

---

## 6. Accelerating Bubbles and the Displacement Drive Momentum Ledger

### 6.1 Global Conservation of 4-Momentum in Asymptotically Flat General Relativity

Orion's Arm's *"Reactionless Drives"* article asserts under **Momentum**:

> *"Thus, the momentum gained by the spacecraft with displacement, halo, and void drives is stored in the void bubbles... While momentum is conserved in Newtonian physics and special relativity, in general relativity (upon which the void drive, halo drive, and displacement drive are based) mass-energy and momentum are not globally conserved (since it's impossible to unambiguously define their totals)."*

**This statement is false for isolated systems in asymptotically flat spacetimes.** General relativity lacks a global 4-momentum vector only in spatially closed or non-asymptotically-flat cosmologies (such as FLRW). A spacecraft accelerating in interstellar space is modeled on an asymptotically flat manifold $(M, g_{\mu\nu})$, where **two** exact, coordinate-covariant global conservation laws hold unconditionally:

1. **ADM 4-momentum and center-of-energy at spatial infinity $i^0$** (Arnowitt, Deser & Misner 1962; Regge & Teitelboim 1974; Beig & Ó Murchadha 1987):
   $$E_{\mathrm{ADM}} = \frac{c^4}{16\pi G}\oint_{S^2_\infty} (\partial_j \gamma_{ij} - \partial_i \gamma_{jj})\,dS^i, \qquad P_i^{\mathrm{ADM}} = \frac{c^3}{8\pi G}\oint_{S^2_\infty} (K_{ij} - \gamma_{ij} K)\,dS^j.$$
   Along any asymptotically Minkowskian foliation $\Sigma_t$, Einstein's evolution equations imply **strict conservation**:
   $$\frac{d E_{\mathrm{ADM}}}{dt} = 0, \qquad \frac{d P_i^{\mathrm{ADM}}}{dt} = 0, \qquad \frac{d C_i^{\mathrm{ADM}}}{dt} = c^2 P_i^{\mathrm{ADM}}.$$
2. **Bondi–Sachs 4-momentum at future null infinity $\mathcal{I}^+$** (Bondi, van der Burg & Metzner 1962; Sachs 1962):
   $$\frac{d P^\mu_{\mathrm{Bondi}}(u)}{du} = -\mathcal{F}^\mu_{\mathrm{rad}}(u),$$
   where $\mathcal{F}^\mu_{\mathrm{rad}}(u)$ is the outgoing electromagnetic plus gravitational-wave 4-momentum flux across $\mathcal{I}^+$. Since classical electromagnetic radiation and gravitational waves (the Bondi news square $|N_{AB}|^2 \ge 0$) carry causal, future-directed energy-momentum ($|\vec{\mathcal{F}}_{\mathrm{rad}}| \le \frac{1}{c}\mathcal{F}^0_{\mathrm{rad}}$), any recoil gained by radiating to $\mathcal{I}^+$ obeys the **photon/GW rocket bound** $|\Delta \vec{P}_{\mathrm{Bondi}}| \le \Delta E_{\mathrm{rad}} / c$ — which is a relativistic photon/gravitational-wave rocket ($300\text{ MW/N}$), **not** a reactionless drive.

Equivalently, in asymptotically Cartesian (or harmonic) coordinates on $\mathbb{R}^{1,3}$, Landau and Lifshitz's symmetric stress-energy-momentum complex $\tau^{\mu\nu} = (-g)(T^{\mu\nu} + t^{\mu\nu}_{\mathrm{LL}}) = \partial_\alpha \partial_\beta H^{\mu\alpha\nu\beta}$ satisfies $\tau^{\mu\nu} = \tau^{\nu\mu}$ and $\partial_\mu \tau^{\mu\nu} = 0$ **as an exact nonlinear algebraic identity of Einstein's equations** $G^{\mu\nu} = \frac{8\pi G}{c^4} T^{\mu\nu}$, with $\int_{\mathbb{R}^3} \tau^{0\mu}\,d^3x = c P^\mu_{\mathrm{ADM}}$ and
$$\frac{d}{dt}\int_{\mathbb{R}^3} x^i \tau^{00}(t, \vec{x})\,d^3x = c^2 P_i^{\mathrm{ADM}} = \text{const}.$$

### 6.2 Kinematic G-Method Bookkeeping vs. the Open Dynamical Acceleration Problem

> **Scope Warning (Synge's G-Method):** The calculation below is **kinematic G-method bookkeeping**, NOT a dynamical solution for an accelerating warp bubble. Declaring $g_{\mu\nu} = \eta_{\mu\nu}$ outside $r_s > R + \Delta/2$ for a prescribed trajectory $x_s(t)$ forces $E_{\mathrm{ADM}}(t) \equiv 0$ and $P_x^{\mathrm{ADM}}(t) \equiv 0$ **by boundary fiat**, and checking $\partial_t T^{\hat{0}\hat{\xi}} + \frac{1}{\rho}\partial_\rho(\rho T^{\hat{\xi}\hat{\rho}}_{\mathrm{accel}}) = 0$ (`src/void_mote.py:361-366`) merely expands the contracted Bianchi identity $\nabla_\mu G^{\mu\nu} \equiv 0$, which holds identically for *every* smooth metric regardless of physical realizability. Once exotic stress-energy obeys its own hyperbolic field equations from rest, an accelerating stress-energy distribution develops a time-varying quadrupole and cannot keep a strictly flat exterior without either radiating Bondi momentum to $\mathcal{I}^+$ or failing to accelerate. We do **not** claim §6.2 solves the dynamical accelerating warp bubble; see [`HORSESHIT.md`](../HORSESHIT.md) §0.

Consider the prescribed Alcubierre ansatz whose metric is set equal to $\eta_{\mu\nu}$ outside $r_s > R + \Delta/2$ along a trajectory $x_s(t)$ with $\dot{v}_s(t) \ne 0$:
- Because $\gamma_{ij} = \delta_{ij}$ and $K_{ij} = 0$ by fiat for all $r > |x_s(t)| + R + \Delta/2$, the ADM surface integrals on $S^2_\infty$ vanish trivially:
  $$E_{\mathrm{ADM}}(t) \equiv 0, \qquad P_x^{\mathrm{ADM}}(t) \equiv 0, \qquad C_x^{\mathrm{ADM}}(t) \equiv 0.$$
- How does the resulting Einstein tensor $G^{\mu\nu}/(8\pi)$ satisfy the Bianchi identity $\nabla_\mu G^{\mu\nu} \equiv 0$ when $\dot{v}_s(t) \ne 0$? In Step `[3/5]` of [`src/void_mote.py`](../src/void_mote.py) (`cyl_div` and `div_shear_accel`), at $A = 1$ the Eulerian $x$-momentum density $T^{\hat{0}\hat{\xi}} = -f_{\hat{\xi}}$ is a cylindrical divergence in $\rho = \sqrt{y^2+z^2}$:
  $$T^{\hat{0}\hat{\xi}}(t, \xi, \rho) = -\frac{c^3 v_s(t)}{16\pi G\,\rho}\frac{\partial}{\partial\rho}\!\left(\rho \frac{\partial f}{\partial\rho}\right).$$
  Integrating across any transverse plane $\xi = \text{const}$ gives:
  $$\int_0^\infty 2\pi \rho\, T^{\hat{0}\hat{\xi}}(t, \xi, \rho)\,d\rho = -\frac{c^3 v_s(t)}{8 G}\Big[\rho \frac{\partial f}{\partial\rho}\Big]_0^\infty = 0 \qquad \forall\,\xi, t!$$
  Near the symmetry axis ($\rho$ small, where $\partial_\rho(\rho\partial_\rho f) < 0$), $T^{\hat{0}\hat{\xi}} > 0$ (forward momentum); near the outer wall edge ($\partial_\rho(\rho\partial_\rho f) > 0$), $T^{\hat{0}\hat{\xi}} < 0$ (equal and opposite backward momentum). When the bubble accelerates ($\dot{v}_s(t) > 0$), the transverse acceleration shear stress $T^{\hat{\xi}\hat{\rho}}_{\mathrm{accel}} = +\frac{c^4 \dot{v}_s(t)}{16\pi G}\partial_\rho f$ satisfies
  $$\frac{\partial T^{\hat{0}\hat{\xi}}}{\partial t} + \frac{1}{\rho}\frac{\partial}{\partial\rho}\!\big(\rho\, T^{\hat{\xi}\hat{\rho}}_{\mathrm{accel}}\big) = -\frac{\dot{v}_s(t)}{16\pi \rho}\frac{\partial}{\partial\rho}\!\left(\rho \frac{\partial f}{\partial\rho}\right) + \frac{\dot{v}_s(t)}{16\pi \rho}\frac{\partial}{\partial\rho}\!\left(\rho \frac{\partial f}{\partial\rho}\right) = 0,$$
  pumping positive $x$-momentum radially inward and negative $x$-momentum radially outward **with zero net momentum at every instant**.

### 6.3 Proof That the Displacement Drive's Magnetic Coupling Cannot Transmit Sustained Reactionless Thrust

Now place a positive-mass spacecraft ($M_{\mathrm{ship}} > 0$) into the ledger. In Orion's Arm's *Displacement Drive* (`oa_displacement_drive.html`), the spacecraft sits **outside** an array of subatomic void motes and pushes against them **magnetically**, claiming the ship + mote array accelerates from rest ($v = 0$) to a steady subluminal cruise ($v = 0.84c$) without expelling propellant or radiating $M_{\mathrm{ship}} v c$ in photons.

> **Gauge Warning on $\tau^{00}$ vs. Covariant Energy Conditions (`reviews/wave2-astra-blind-framing-audit.md` §2):** On flat Minkowski space ($T^{\mu\nu} \equiv 0$), the special-relativistic stress-energy tensor $T^{00}$ IS observer-covariant under WEC ($T^{00} \ge 0 \iff E_- = 0$). In curved general relativity, however, Landau–Lifshitz $\tau^{00} = (-g)(T^{00} + t^{00}_{\mathrm{LL}})$ is coordinate-dependent: even in empty Minkowski vacuum ($T_{\mu\nu} = 0, R^\mu{}_{\nu\rho\sigma} = 0$), a curved spacelike time-function $T = t + \frac{1}{2}\epsilon |\vec{x}|^2$ (tapered outside a ball) yields $16\pi \tau^{00} = \|\operatorname{Hess} f\|^2 - (\Delta f)^2 = -6\epsilon^2 < 0$, producing $\int \tau_-\,d^3x > 0$ with **zero exotic matter**! Consequently, while $E_{\mathrm{ADM}} = \int \tau^{00}\,d^3x$ and $P_i^{\mathrm{ADM}} = \int \tau^{0i}\,d^3x$ are coordinate-invariant asymptotic charges, the local split $\tau^{00} = \tau_+ - \tau_-$ measures special-relativistic negative matter energy directly in flat space whereas in curved GR the **gauge-invariant** connection to DEC/WEC failure passes through **Schoen–Yau / Witten Positive-Mass & Zero-Mass Rigidity** (if DEC holds everywhere on a complete asymptotically flat slice, $E_{\mathrm{ADM}} \ge |\vec{P}_{\mathrm{ADM}}| \ge 0$, with $E_{\mathrm{ADM}} = 0 \implies$ global Minkowski space; `Hirsch & Zhang 2022`) together with the **Finite-Cycle Asymptotic 4-Momentum Delivery Bound** ($M_i \ge \gamma(1 + |\beta|)m$ whenever a drive releases an ordinary positive-mass payload $m$ at speed $\beta c$ and all remaining remnants/radiation are future-causal!).

**Theorem 1 (Compact-Support Zero-Exhaust Displacement Bound):**
*Suppose at $t = 0$ the combined `(ship + drive + fields)` system has zero net ADM momentum ($P_x^{\mathrm{ADM}} = 0$), emits zero radiation/exhaust to infinity, has $E_{\mathrm{tot}} = M_{\mathrm{ADM}} c^2 \ge 0$, and at times $0$ and $t$ has its energy distribution concentrated within fixed radius $R$ of $\vec{x}_s(0)$ and $\vec{x}_s(t)$ respectively ($\left|\int (x - x_s)\tau^{00}\,d^3x\right| \le R(E_+ + E_-)$).*
*Then the displacement $D(t) = x_s(t) - x_s(0)$ satisfies:*

$$|D(t)|\, E_{\mathrm{tot}} \le 2 R \big(E_{\mathrm{tot}} + E_-(0) + E_-(t)\big).$$

*(Note: When $E_{\mathrm{tot}} = 0$, both sides permit arbitrary $|D(t)|$ — Theorem 1 intentionally places no bound on zero-ADM-mass systems, which can indeed self-translate indefinitely via Bondi negative/positive mass runaway or screened warp bubbles. If small electromagnetic or gravitational-wave radiation $E_{\mathrm{rad}}$ escapes to $\mathcal{I}^+$, the Bondi–Sachs balance replaces exact closure with the photon/GW-rocket ceiling $|\Delta P_x| \le E_{\mathrm{rad}}/c$, i.e. $\ge 300\text{ MW/N}$.)*

*Proof:* Since $P_x^{\mathrm{ADM}} = 0$ and boundary fluxes vanish, $C_x(t) = \int x\,\tau^{00}(t,\vec{x})\,d^3x = C_x(0)$. Writing $x = x_s(\cdot) + \xi$ at $0$ and $t$ gives
$$(x_s(t) - x_s(0)) E_{\mathrm{tot}} = \int \xi\,\tau^{00}(0,\vec{x})\,d^3x - \int \xi\,\tau^{00}(t,\vec{x})\,d^3x.$$
Using $|\xi| \le R$ and $|\tau^{00}| = \tau_+ + \tau_-$ together with $E_+(\cdot) + E_-(\cdot) = E_{\mathrm{tot}} + 2 E_-(\cdot)$ gives $|D(t)| E_{\mathrm{tot}} \le R(E_{\mathrm{tot}} + 2E_-(0) + E_{\mathrm{tot}} + 2E_-(t)) = 2R(E_{\mathrm{tot}} + E_-(0) + E_-(t))$. $\square$

*(Machine-checked in Lean 4 in [`lean/NoReaction/MomentumLedger.lean`](../lean/NoReaction/MomentumLedger.lean), theorems `compact_displacement` and `zero_adm_mass_steady_cruise`.)*

**Corollary 1 (Zero-ADM-Mass Steady Cruise Necessity):**
*If the spacecraft + drive core settles into a steady zero-exhaust subluminal cruise $x_s(t) = x_s(0) + v t$ ($0 < |v| < c$) within a fixed support radius $R$ and with uniformly bounded internal negative energy $E_-(t) \le E_{\max} < \infty$ as $t \to \infty$ (ruling out unbounded dynamic deepening $E_-(t) \propto |D(t)|$), dividing Theorem 1 by $t \to \infty$ forces:*

$$|v|\, E_{\mathrm{tot}} \le \lim_{t\to\infty}\frac{2R(E_{\mathrm{tot}} + E_-(0) + E_{\max})}{t} = 0 \quad \Longrightarrow \quad E_{\mathrm{tot}} = M_{\mathrm{ADM}} c^2 = 0!$$

**Consequences for the Displacement Drive, Halo Drive, and Void Ship:**
1. **Why magnetic coupling to standard void motes fails (`Displacement Drive` & `Halo Drive`):**
   - As proved in Section 3.1 and Section 6.2, every standard Van Den Broeck / Alcubierre / Natário void mote has **zero exterior ADM mass** ($M_{\mathrm{ADM,mote}} = 0$).
   - Attaching $N$ such motes magnetically to an external spacecraft of positive mass $M_{\mathrm{ship}} > 0$ yields total conserved ADM mass $M_{\mathrm{ADM,total}} = M_{\mathrm{ship}} + N \cdot 0 + E_{\mathrm{EM}}/c^2 > 0$.
   - Electromagnetic coupling acts purely via the Maxwell stress tensor ($\partial_\mu T^{\mu\nu}_{\mathrm{EM}} = -F^{\nu\lambda} J_\lambda$, obeying local momentum conservation with positive energy density $T^{00}_{\mathrm{EM}} = \frac{1}{2}(\epsilon_0 E^2 + B^2/\mu_0) \ge 0$). Pushing backward on a $M_{\mathrm{ADM,mote}} = 0$ mote with force $-F\hat{x}$ applies $+F\hat{x}$ to the hull, **unless and only insofar as**:
     - **(a) The motes are expelled backward as propellant** ($x_{\mathrm{mote}}(t) \to -\infty$ carrying positive kinetic/electromagnetic energy), which is a conventional reaction drive; OR
     - **(b) The magnetic coils radiate backward electromagnetic / gravitational waves** carrying $\Delta E_{\mathrm{rad}} \ge c |\Delta P_{\mathrm{ship}}|$, which is a photon rocket; OR
     - **(c) The mote does NOT detach or radiate, in which case Corollary 1 forbids unbounded steady cruise ($v = 0$ as $t \to \infty$ whenever total ADM energy $E_{\mathrm{tot}} > 0$ and the system's negative-moment tail stays uniformly bounded around the hull)!** *(Note: in Theorem 1, $R$ bounds the first moment of the **entire** ship + motes + long-range fields—never $R_{\mathrm{mote}} = 1\text{ pm}$ alone—and total $M_{\mathrm{ADM}}$ of an interacting hull + mote + EM configuration must be solved via the nonlinear Einstein constraints rather than naive linear sum, as carried out in Wave 2.)*
2. **What WOULD be required to cruise reactionlessly at $v = 0.84c$ — and the Shutdown / Payload-Delivery Catch:**
   By Corollary 1 and Positive-Mass Rigidity, any isolated system cruising without exhaust from rest with bounded internal moments must violate DEC to achieve **$M_{\mathrm{ADM,total}} = 0$ before departure** — **AND even then (`reviews/wave2-astra-blind-framing-audit.md` §3.1)**, if the initial isolated system starts at rest with total 4-momentum $(M_i c, \vec{0})$ and at its destination releases an ordinary positive-mass payload $m > 0$ moving at speed $\beta c$ while all other final remnants and radiation are future-causal ($E_{\mathrm{rem}} \ge c|\vec{P}_{\mathrm{rem}}|$), asymptotic 4-momentum conservation forces $M_i \ge \gamma m(1 + |\beta|)$ ($M_i \ge 3.391 m$ at $\beta = 0.84$)! Thus a $M_i = 0$ Void Ship or Bondi pair **cannot simply turn off its exotic bubble at destination and leave the payload with positive energy-momentum**: releasing $+(\gamma m c, \gamma m \vec{v})$ from a $P^\mu_{\mathrm{ADM}} = (0, \vec{0})$ state leaves behind an indestructible negative-energy remnant of 4-momentum $(-\gamma m c, -\gamma m \vec{v})$!
   - In an **encompassing Void Ship** (where the entire $M_{\mathrm{ship}} > 0$ spacecraft sits *inside* Region I of a single bubble whose exterior $r > R + \Delta/2$ is strictly flat $\eta_{\mu\nu}$), solving the Einstein Hamiltonian constraint across the bubble wall with $M_{\mathrm{ship}} > 0$ inside and $\eta_{\mu\nu}$ outside **forces the bubble wall's ADM mass contribution to equal $-M_{\mathrm{ship}}$**, so the ship's positive gravitational mass is completely screened to $M_{\mathrm{ADM,total}} = 0$ at infinity!
   - In an **external magnetically coupled Displacement Drive**, achieving $M_{\mathrm{ADM,total}} = 0$ requires the drive core to possess **net unscreened negative ADM gravitational mass** $M_{\mathrm{ADM,core}} = -M_{\mathrm{ship}} < 0$ (making the ship + drive core an exact relativistic **Bondi 1957 negative-mass runaway pair** $(+M_{\mathrm{ship}}, -M_{\mathrm{ship}})$, where the ship's magnet pushes the negative-ADM-mass core backward with force $-F\hat{x}$ and negative inertia $-M_{\mathrm{ship}} a = -F \implies a = +F/M_{\mathrm{ship}}$ accelerates the core *forward* alongside the ship!). That requires:
     1. At least **$-M_{\mathrm{ship}}$ of net negative ADM mass** (tonnes to megatonnes of unscreened negative gravitational mass, never milligrams, and **not** a $M_{\mathrm{ADM}} = 0$ Van Den Broeck mote!);
     2. Docking a ship of mass $M_{\mathrm{ship}}$ to a drive core of mass $M_{\mathrm{ADM,core}} = -M_{\mathrm{ship}}$ makes the combined vessel **gravitationally weightless ($M_{\mathrm{ADM}} = 0$)** in orbit even when the drive is "idle", and any cargo mass change $\Delta M_{\mathrm{cargo}} \ne 0$ breaks $M_{\mathrm{ADM,total}} = 0$ so the unequal pair $(M_{\mathrm{ship}} + \Delta M,\, -M_{\mathrm{ship}})$ cannot maintain constant-velocity cruise without continuous Bondi runaway acceleration or ballast shedding!
