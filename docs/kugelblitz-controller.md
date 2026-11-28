# The Schwarzschild Kugelblitz Drive: Evaporation Physics, Radiative Feeding, and Delayed Feedback Control

This document analyzes **Find 20** in [`sources/47-claude-orions-arm.md`](../sources/47-claude-orions-arm.md), verified numerically by [`src/kugelblitz_control.py`](../src/kugelblitz_control.py) against primary black-hole evaporation and starship papers read in full (`Crane & Westmoreland 2009`, `arXiv:0908.1803v1`; `MacGibbon, Carr & Page 2008`, `arXiv:0709.2380v6`; `Ukwatta et al. 2016`, `arXiv:1510.04372v3`) and Orion's Arm's forum thread `tid=2644` and article *"Hawking's Knot"* (`https://www.orionsarm.com/eg-article/49a58545cf19f`).

> **Architecture Scope Note (See [`HORSESHIT.md`](../HORSESHIT.md) §2):** Section 3 below solves the *deterministic* mass-balance delay differential equation $\dot{M}(t) = \dot{m}_{\mathrm{feed}}(t - \tau) - \alpha(M)/M^2$ assuming the `tid=2644` standoff ($d = 20\text{ miles}$) and assuming the feed actually couples into the hole. As shown in [`HORSESHIT.md`](../HORSESHIT.md) §2, for an *uncharged, unconfined* $10^5\text{ kg}$ black hole fed by a $20\text{-mile}$ aimed pencil beam, discrete Hawking recoil wanders the hole's position by $\Delta x_{\mathrm{rms}}(\tau) \approx 4.2 \times 10^{-11}\text{ m} = 2.85 \times 10^{11}\,R_s$ per round-trip delay—so a remote pencil beam misses by 11 orders of magnitude unless replaced by short-standoff / $4\pi$ converging feeds or passive electromagnetic trapping of a charged hole, together with detailed-balance Page greybody absorption rather than geometric $\frac{27}{4}\pi R_s^2$ capture.

---

## 1. Primary-Source Audit of *"228 Tonnes at 1 Second"* and *"Hawking's Knot"*

### 1.1 Why Bowers' `228 Tonnes` (`tid=2644`) Is $5.87\times$ Too Light in Real Particle Physics

On `01-20-2017` (`tid=2644`, `pid=29142`), `stevebowers` wrote:

> *"Jim Wisniewski's Hawking Radiation calculator says that a black hole with one second left to live still contains 228 tonnes of mass energy; this will be radiated away over the course of that second, getting brighter all the time."*

Integrating $\frac{dM}{dt} = -\frac{\alpha(M)}{M^2} \implies t_{\mathrm{left}}(M) = \int_0^M \frac{m^2}{\alpha(m)}\,dm$ in [`src/kugelblitz_control.py`](../src/kugelblitz_control.py) (`one_second`) pinpoints the exact origin of Wisniewski's number—and why it omits 99.5% of the actual evaporation rate at $T_H \sim 10^4\text{ GeV}$:

| Evaporation Model | Rate Coefficient $\alpha(M)$ ($\text{kg}^3/\text{s}$) | Mass at $t_{\mathrm{left}} = 1\text{ s}$ | Remaining Energy $M c^2$ | True Lifetime of a $228.0\text{ t}$ Hole |
| :--- | :---: | :---: | :---: | :---: |
| **1. Naive horizon-area photon blackbody (`surface_SB`)** ($P = 4\pi R_s^2 \sigma_{\mathrm{SB}} T_H^4$) | $\frac{\hbar c^4}{15360\pi G^2} = 3.96285 \times 10^{15}$ | **$228.232\text{ tonnes}$** ($2.2823 \times 10^5\text{ kg}$) | $2.051 \times 10^{22}\text{ J}$ ($4.90\text{ Tt TNT}$) | $0.99696\text{ s}$ |
| **2. Standard Evaporation Model (`SEM_steps`, Ukwatta–MacGibbon 2016)** (Page greybody factors + all SM quarks, gluons, leptons, $\gamma, W^\pm, Z^0, H$) | $8.00 \times 10^{17}$ (hot SM plateau $k_B T_H \gg m_t c^2$) | **$1{,}338.866\text{ tonnes}$** ($1.3389 \times 10^6\text{ kg}$) | $1.203 \times 10^{23}\text{ J}$ ($28.76\text{ Tt TNT}$) | **$4.9385\text{ ms}$**! |
| **3. Smooth exponential-threshold SEM (`SEM_smooth`)** | $7.995 \times 10^{17}$ at $1.34\times 10^6\text{ kg}$ | **$1{,}338.613\text{ tonnes}$** | $1.203 \times 10^{23}\text{ J}$ | **$4.9390\text{ ms}$** |

**Two physical omissions in `surface_SB`:**
1. Geometric-optics capture occurs at the photon-sphere impact parameter $b_c = \frac{3\sqrt{3}}{2} R_s$, not $R_s$ (which would multiply blackbody area by $27/4 = 6.75$, before spin-$s$ centrifugal barrier greybody suppression reduces single-species photon emission to $\alpha_\gamma = 2 \times 1.56 \times \text{norm} \approx 3.33 \times 10^{15}\text{ kg}^3/\text{s}$).
2. At $M \sim 10^5\text{–}10^6\text{ kg}$, $k_B T_H = \frac{\hbar c^3}{8\pi G M} \approx 7.9\text{–}105\text{ TeV}$ sits far above the top-quark, Higgs, and electroweak thresholds, so the black hole radiates **all 118 Standard Model helicity/color degrees of freedom** (16 gluons, 72 quark/antiquark states, 12 charged leptons, 6 neutrinos, $\gamma, W^\pm, Z^0, H$), boosting $\alpha(M)$ by **$201.9\times$** over `surface_SB` and increasing $M(1\text{ s}) = (3\alpha)^{1/3}$ by $201.9^{1/3} = \mathbf{5.866\times}$! Similarly, Drashner1's *"10 million megatons"* final burst (`tid=2644`, `pid=29140`, $4.184 \times 10^{22}\text{ J} \equiv 4.655 \times 10^5\text{ kg}$) is emitted in the final **$42.04\text{ ms}$** under the Standard Model.

### 1.2 Factor-of-$2\pi$ ($h$ vs. $\hbar$) Error in OA's *"Hawking's Knot"*

Orion's Arm actually **does** canonize an artificial subatomic black-hole power plant—*"Hawking's Knot"* (`eg-article/49a58545cf19f`, $M \sim 10^{12}\text{ kg}$)—whose text prints the Hawking temperature formula:

```text
k_b T = 6.66E19 eV kg / M
```

Checking directly in [`src/kugelblitz_control.py`](../src/kugelblitz_control.py) (`hawkings_knot_audit`):
- True Hawking temperature: $k_B T_H = \frac{\hbar c^3}{8\pi G M} \implies (k_B T_H)\cdot M = \mathbf{1.05726 \times 10^{19}\text{ eV}\cdot\text{kg}}$.
- Substituting **unreduced Planck constant $h = 2\pi\hbar$** in place of $\hbar$: $\frac{h c^3}{8\pi G e} = \mathbf{6.64297 \times 10^{19}\text{ eV}\cdot\text{kg}}$ ($\approx 6.66 \times 10^{19}$ with 3-digit rounded $G, c$).
- **Diagnosis:** *"Hawking's Knot"* substituted $h$ for $\hbar$, overstating $T_H$ by $2\pi \approx 6.283$!

---

## 2. Quantitative Audit of the Four `tid=2644` Objections and Feeding Physics

Evaluating Crane & Westmoreland's (`0908.1803`) starship regime ($M \in [10^5,\, 10^{10}]\text{ kg}$, standoff $d = 20\text{ miles} = 32{,}186.88\text{ m}$) across a 21-point sweep in [`src/kugelblitz_control.py`](../src/kugelblitz_control.py):

| Hole Mass $M$ ($\text{kg}$) | $R_s = \frac{2GM}{c^2}$ ($\text{m}$) | $k_B T_H$ ($\text{GeV}$) | SEM Power $P$ ($\text{W}$) | SEM Lifetime | Ideal Thrust $P/c$ ($\text{N}$) | Force for $0.2g$ on Hole ($\text{N}$) | $P / L_{\mathrm{Edd,T}}$ | Min Diffraction Photon $h c / R_s$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$10^5$** ($100\text{ t}$) | $1.485 \times 10^{-22}$ | $1.057 \times 10^5$ | $7.190 \times 10^{24}$ | $416.7\,\mu\text{s}$ | $2.398 \times 10^{16}$ | $1.961 \times 10^5$ | **$1.14 \times 10^{19}$** | **$8.348\text{ PeV}$** |
| **$10^8$** ($100\text{ kt}$) | $1.485 \times 10^{-19}$ | $105.7$ | $7.190 \times 10^{18}$ | $115.7\text{ hr}$ | $2.398 \times 10^{10}$ | $1.961 \times 10^8$ | **$1.14 \times 10^{10}$** | **$8.348\text{ TeV}$** |
| **$10^9$** ($1\text{ Mt}$, *"2 Empire State Bldgs"*) | $1.485 \times 10^{-18}$ | $10.57$ | $5.965 \times 10^{16}$ | $15.92\text{ yr}$ | $1.990 \times 10^8$ | **$1.961 \times 10^9$** | **$9.44 \times 10^6$** | **$834.8\text{ GeV}$** |
| **$10^{10}$** ($10\text{ Mt}$) | $1.485 \times 10^{-17}$ | $1.057$ | $5.965 \times 10^{14}$ | $15{,}915\text{ yr}$ | $1.990 \times 10^6$ | **$1.961 \times 10^{10}$** | **$9.44 \times 10^3$** | **$83.48\text{ GeV}$** |

### 2.1 Audit of Drashner1's Four Objections (`tid=2644`, `pid=29140`) and Rynn's Thesis (`pid=29135`)

1. **Objection 1 — Forward Dyson Cap Force Sign:** Drashner1 argued a cap ahead of the hole intercepts forward radiation and pushes the ship forward, *away* from the unattached black hole, rather than reflecting thrust aft.
   - **Verdict:** *Valid for an uncoupled neutral hole, solvable only below $M_{\max}(a)$.* A parabolic mirror cap ahead of the hole reflecting forward Hawking quanta aft transfers $+2 P_{\mathrm{hit}}/c$ forward to the cap while leaving net backward escaping radiation momentum, **provided** a coupling force $F_{\mathrm{couple}} = M a$ drags the hole forward with the ship! Look at columns 6–7 above: at $M = 10^9\text{ kg}$ ("two Empire State Buildings") and $a = 0.2g$, **accelerating the hole alone requires $M a = 1.961 \times 10^9\text{ N}$, which is $9.85\times$ LARGER than the hole's entire $P/c = 1.990 \times 10^8\text{ N}$ radiation momentum flux!** Self-acceleration at $a$ requires $P(M)/c > (M + M_{\mathrm{ship}}) a \implies M < \left(\frac{\alpha c^2}{c a}\right)^{1/3} \approx 4.6 \times 10^8\text{ kg}$ even for a zero-mass hull! Moreover, a full $20\text{-mile}$ spherical shell has area $4\pi d^2 = 1.302 \times 10^{10}\text{ m}^2$ ($1.3 \times 10^{10}\text{ kg}$ even at $1\text{ kg/m}^2$).
2. **Objection 2 — Waste Heat and Carnot Limit:** Drashner1 assumed $40\text{–}60\%$ conversion efficiency, dumping ~50% as heat.
   - **Verdict:** *Thermodynamically overstated in principle ($T_H \sim 10^{14}\text{ K}$ gives Carnot $1 - T_c/T_h \approx 1$), but deadly in practice because 70%+ of SEM output is quark-gluon jets, neutrinos ($\sim 16\%$ invisible loss!), and multi-GeV gamma rays* that deposit bulk nuclear heating into any solid reflector. At $M = 10^8\text{ kg}$ and $d = 20\text{ mi}$, blackbody equilibrium on an absorbing face is **$9{,}934\text{ K}$** (vaporizing every known solid); at $M = 10^9\text{ kg}$ it is **$2{,}998\text{ K}$**.
3. **Objection 3 — Runaway Power Ramp & Feeding Physics:** Can you stabilize or refuel the hole by feeding it matter or radiation?
   - **Why diffuse gas/plasma accretion fails completely:** Comparing $P_{\mathrm{SEM}}$ to the Thomson Eddington limit $L_{\mathrm{Edd,T}} = \frac{4\pi G M m_p c}{\sigma_T} = 6.322\,\text{W/kg}\cdot M$ shows a $10^9\text{ kg}$ kugelblitz is **$9.4 \times 10^6\times$ super-Eddington** (and a $10^5\text{ kg}$ hole is **$1.14 \times 10^{19}\times$ super-Eddington**)! Outgoing gamma/lepton/hadron flux violently blows away any thermal accretion disk.
   - **Why ballistic beam feeding proves Rynn's thesis (`pid=29135`):** While MacGibbon, Carr & Page (`0709.2380`) proved outgoing Hawking quanta do not form a self-interacting photosphere (and our explicit head-on Breit–Wheeler $\gamma\gamma \to e^+e^-$ and Born $\gamma g \to q\bar{q}$ optical-depth integrals in `beam_depths` confirm $\tau_{\mathrm{QED}}, \tau_{\mathrm{QCD}} \sim 10^{-9} \ll 1$ outside $30 R_s$!), focusing an electromagnetic feed beam onto the capture cross-section $\sigma_{\mathrm{rel}} = \frac{27}{4}\pi R_s^2 = 4.68 \times 10^{-37}\text{ m}^2$ (at $10^8\text{ kg}$) requires wavelength $\lambda \lesssim R_s \implies E_\gamma \ge \frac{h c}{R_s} = \mathbf{8.35\text{ TeV}}$ (or $835\text{ GeV}$ at $10^9\text{ kg}$, $8.35\text{ PeV}$ at $10^5\text{ kg}$), with paraxial aperture $D_a \gtrsim 1.22 \frac{\lambda d}{b_c} \sim d \approx 32\text{ km}$! **If a ship already carries a $66\text{ PW}$–$7\text{ EW}$ TeV/PeV diffraction-limited gamma-ray or relativistic-beam cannon capable of hitting a $10^{-18}\text{ m}$ spot $32\text{ km}$ away, firing that beam directly aft IS already an ideal $P/c$ photon/relativistic-beam rocket** without the $16\%$ neutrino loss, isotropic geometry penalty, or $10^9\text{ kg}$ deadweight of the black hole! Rynn's one-sentence intuition in `pid=29135` is completely vindicated.
4. **Objection 4 — Propellant vs. Photon Rocket:** Valid (`MomentumLedger.photon_rocket`): without onboard reaction mass, net thrust cannot exceed $P_{\mathrm{esc}}/c$ ($300\text{ MW/N}$).

---

## 3. Delayed-Feedback Stabilization of an Evaporating Black Hole

Suppose one *does* possess a captured-feed actuator delivering $\dot{m}_{\mathrm{feed}}(t - \tau) \in [0, U]$ after round-trip light/sensor/beam delay $\tau = 2d/c$ ($214.728\,\mu\text{s}$ at $d = 20\text{ miles}$):

$$\frac{dM}{dt} = \dot{m}_{\mathrm{feed}}(t - \tau) - L(M(t)), \qquad L(M) = \frac{\alpha(M)}{M^2}.$$

### 3.1 Linear Stability Boundary (`margins` in [`src/kugelblitz_control.py`](../src/kugelblitz_control.py))

Around equilibrium $M_0$ ($\dot{m}_{\mathrm{trim}} = L(M_0) < U$), let $\delta M = M - M_0$ and $\lambda_u = -L'(M_0) = \frac{2\alpha(M_0)}{M_0^3} - \frac{\alpha'(M_0)}{M_0^2} > 0$ ($\lambda_u = \frac{2}{3 t_{\mathrm{left}}(M_0)}$ on the hot SM plateau!). Under delayed proportional control $u(t) = \operatorname{clip}\big(L(M_0) - K_p\,\delta M(t),\, 0,\, U\big)$, the linearized characteristic quasi-polynomial is:

$$s - \lambda_u + K_p e^{-s\tau} = 0.$$

**Theorem (Delayed Unstable Black-Hole Stabilization):**
1. **Necessary and sufficient delay ceiling:** A stabilizing proportional gain $K_p$ exists **if and only if**
   $$\lambda_u \tau < 1 \quad \Longleftrightarrow \quad \tau < \frac{1}{\lambda_u} \approx \frac{3}{2}\,t_{\mathrm{left}}(M_0).$$
   At $d = 20\text{ miles}$ ($\tau = 214.728\,\mu\text{s}$), $\lambda_u \tau < 1$ holds down to $M_{\min,\mathrm{lin}} = (2\alpha_{\mathrm{SM}}\tau)^{1/3} = \mathbf{70{,}038\text{ kg}}$ ($t_{\mathrm{left}} = 143.2\,\mu\text{s}$); below $70.04\text{ tonnes}$, **no proportional controller can stabilize the black hole from 20 miles away** because open-loop e-folding outruns the speed of light!
2. **Gain window and critical delay margin:** For any $K_p > \lambda_u$, imaginary-axis Hopf crossings occur at $\omega_c = \sqrt{K_p^2 - \lambda_u^2}$ and critical delay
   $$\tau_c(K_p) = \frac{\arccos(\lambda_u / K_p)}{\sqrt{K_p^2 - \lambda_u^2}},$$
   with rightmost spectrum $\operatorname{Re}(s_{\max}) = \lambda_u + \frac{1}{\tau}\operatorname{Re} W_0\!\big(-K_p \tau e^{-\lambda_u \tau}\big) < 0$ for $\tau < \tau_c(K_p)$, defining the open gain interval $K_p \in \left(\lambda_u,\, \frac{\theta}{\tau\sin\theta}\right)$ where $\theta\cot\theta = \lambda_u\tau$, $\theta \in (0, \frac{\pi}{2})$.

### 3.2 Actuator Saturation, Reachability Floor $M_b$, and Nonlinear DDE Verification

Linear stability does **not** protect against finite mass drops when feed power is capped at $U = \dot{m}_{\max} > L(M_0)$:
- Let $M_* < M_0$ solve $L(M_*) = U$ ($M_* = M_0 / \sqrt{U / L(M_0)}$ on the plateau): once $M(t) \le M_*$, $\dot{M} \le U - L(M) \le 0$ even at 100% max feed, so evaporation to $M = 0$ is **unstoppable**.
- Because commands take $\tau$ to arrive while pre-disturbance feed $q \in [0, U)$ is in flight, backward integration of $\dot{M} = q - L(M)$ from $M(\tau) = M_*$ over $[0, \tau]$ yields the **strict reachability floor $M_b > M_*$** (`recoverability`):
  - On the plateau with empty queue ($q = 0$): $M_b = (M_*^3 + 3\alpha\tau)^{1/3}$.
  - At **$M_0 = 100{,}000\text{ kg}$ ($100\text{ t}$), $d = 20\text{ miles}$ ($\tau = 214.728\,\mu\text{s}$), $U = 2 L(M_0) = 1.60 \times 10^8\text{ kg/s}$, $K_p = 2\lambda_u = 3{,}199.9\text{ s}^{-1}$**:
    - Unstable growth rate $\lambda_u = 1{,}599.95\text{ s}^{-1}$ ($\lambda_u\tau = 0.3436 < 1$); stabilizing P-gain window $(1{,}599.95,\, 6{,}330.97)\text{ s}^{-1}$; critical delay $\tau_c = 377.89\,\mu\text{s}$ ($+163.16\,\mu\text{s}$ delay margin, $0.4521\text{ rad}$ phase margin).
    - Saturation separatrix: $M_* = 70{,}711.3\text{ kg}$.
    - **Reachability floor with trim in flight ($q = L(M_0)$):** **$M_b = 82{,}442.4\text{ kg}$** (recoverable drop $< 17.56\text{ tonnes}$); with an empty pipe ($q = 0$), **$M_b = 95{,}423.2\text{ kg}$** (any drop $\ge 4.58\text{ tonnes}$ is fatal!).
    - **Nonlinear method-of-steps DDE (`dde` & `scheduled_rescue`):** Perturbations to $0.99 M_0$, $1.01 M_0$, and $0.85 M_0$ ($85\text{ t}$) converge smoothly back to $100\text{ t}$ under delayed P-control. At $0.825 M_0$ ($82.5\text{ t}$, just $57.6\text{ kg}$ above $M_b$), delayed proportional feedback overshoots during recovery and loses the hole at $t = 789.6\,\mu\text{s}$, whereas an optimal **bang-trim feed schedule** (holding $U$ for $1.3521\text{ ms}$, then switching to trim) rescues the hole cleanly at $t = 1.5669\text{ ms}$! At $0.65 M_0$ ($65\text{ t} < M_*$), the hole explodes at $t = 156.63\,\mu\text{s}$—before the very first emergency photon even reaches $20\text{ miles}$.
