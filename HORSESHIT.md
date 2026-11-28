# HORSESHIT.md — What Still Smells Like Horseshit (In This Repo, In the Literature, and In OA)

A rigorous audit turns the knife on itself first. This file records (0) where our own Wave-1 writeup (`docs/void-mote-stress-energy.md` §6.2) fell into the **exact same kinematic G-method trap** we criticized in the warp-drive literature, (1) the remaining mathematical and numerical seams inside `noreaction`, and (2) the Wave-2 dynamical, variational, and field-theoretic constructions underway to replace prose and kinematic cartoons with real theorems and evolutions (see [`reviews/wave1-claude-steer.md`](reviews/wave1-claude-steer.md)).

---

## 0. The Central Seam: Our Own Section 6.2 Was Synge's G-Method

In [`docs/void-mote-stress-energy.md`](docs/void-mote-stress-energy.md) §6.2 and [`src/void_mote.py`](src/void_mote.py) (`lines 361–366`), we wrote down an Alcubierre metric with a prescribed time-dependent velocity $v_s(t)$, set the metric equal to flat Minkowski space $\eta_{\mu\nu}$ outside $r_s > R + \Delta/2$ by fiat, read $T_{\mu\nu}$ off $\frac{c^4}{8\pi G}G_{\mu\nu}$, observed $P_x^{\mathrm{ADM}}(t) \equiv 0$, and verified $\partial_t T^{\hat{0}\hat{\xi}} + \frac{1}{\rho}\partial_\rho(\rho T^{\hat{\xi}\hat{\rho}}_{\mathrm{accel}}) = 0$.

**Why that did NOT solve the accelerating warp bubble (`Find 13`):**
1. **Zero ADM momentum by boundary fiat:** Any metric set identically equal to $\eta_{\mu\nu}$ outside a compact sphere has $E_{\mathrm{ADM}} = 0$ and $P_i^{\mathrm{ADM}} = 0$ by construction of the boundary integral—no dynamics decided it.
2. **Checking the Bianchi identity has no dynamical tooth:** Asserting $\nabla_\mu T^{\mu\nu} = 0$ on $T^{\mu\nu} := \frac{c^4}{8\pi G}G^{\mu\nu}$ merely expands the contracted Bianchi identity $\nabla_\mu G^{\mu\nu} \equiv 0$, which holds identically for *every* smooth Lorentzian metric (except through an algebra slip).
3. **Why real matter cannot keep the exterior flat while accelerating:** As Synge noted in 1960 ("Synge's G-method"), prescribing $g_{\mu\nu}$ without an independent hyperbolic matter Lagrangian $S_{\mathrm{matter}}[g, \psi]$ has zero physical predictive power—particularly in Hawking–Ellis Type IV regions where $T^\mu{}_\nu$ has complex eigenvalues and no real fluid stress tensor exists. Once exotic matter obeys its own diffeomorphism-invariant field equations starting from constraint-satisfying initial data at rest, an accelerating stress-energy distribution develops a time-varying mass/stress quadrupole, so the exterior **cannot** remain strictly flat: either gravitational and matter radiation carry opposite Bondi momentum to $\mathcal{I}^+$, or the bubble fails to accelerate / disperses / collapses (`Clough, Dietrich & Khan 2024`, `arXiv:2406.02466`).

We explicitly withdraw any claim that §6.2 solved dynamical warp acceleration from rest.

---

## 1. Other Wave-1 Seams Inside `noreaction`

1. **Integrated Algebraic Ledger vs. Continuum Field Theory in `lean/`:**
   - Wave-1 [`MomentumLedger.lean`](lean/NoReaction/MomentumLedger.lean) assumed conservation (`Balance s₀ s₁ t₀ t₁ outflow`) and compact support (`Supported`) as rational inequalities rather than deriving the center-of-energy law from $\partial_\mu T^{\mu\nu} = 0$ via integration by parts.
   - **Where long-range tails bite (`Find 21`):** Coulomb fields ($T^{00} \propto q^2/r^4$), static Newtonian / Landau–Lifshitz gravitational energy ($\tau^{00} \propto G M^2 / r^4$), and radiation all violate compact support; worse, at $O(r^{-4})$ in $3$ spatial dimensions, the absolute first moment $\int_{|x|\le R} |x|\,|\tau^{00}|\,d^3x \propto \int^R r^{-1}\,dr = \ln R$ **diverges logarithmically**, so defining a closed device requires explicit decay and asymptotic parity conditions ($p > 4$ vs. parity-even $p = 4$ tails).
   - Similarly, in Wave-1 [`DriveClassifier.lean`](lean/NoReaction/DriveClassifier.lean), `zero_tide_tractor_le_bound` proved Cauchy–Schwarz on `List Rat` and `3*(1+1+1) = 9` while leaving the 3D field map $(s_a, \hat{n}_a) \mapsto (\vec{g}, E_{ij})$ in comments, and `propellantless_displacement_classification` is a contrapositive disjunction whose assignment to EmDrive/Woodward/MiHsC in [`docs/momentum-ledger-classifier.md`](docs/momentum-ledger-classifier.md) was done in prose.
   - Wave-1 `lean/` also lacked mutation/counterexample checks (`#tooth`) proving each hypothesis (`bounded`, `Admissible q`, `0 ≤ energy`) is non-redundant.
2. **Vacuity at $M_{\mathrm{ADM}} = 0$ Is a Construction Opportunity, Not Just a Footnote:**
   - As flagged in [`reviews/wave1-devin-void-mote-audit.md`](reviews/wave1-devin-void-mote-audit.md) (§3.2) and [`reviews/wave1-claude-steer.md`](reviews/wave1-claude-steer.md) (§7), `compact_displacement` places no bound when $E_{\mathrm{tot}} = M_{\mathrm{ADM}} c^2 = 0$. Together with pocket mass-screening at manufacture ([`docs/void-pocket-capacity.md`](docs/void-pocket-capacity.md) §2.1), this means a magnetically/tether-coupled drive conserves global 4-momentum **if and only if** the pocket is manufactured with **negative exterior ADM mass $M_{\mathrm{ADM,pocket}} = -M_{\mathrm{hull}} < 0$** (a relativistic Bondi 1957 runaway pair). Constructing that negative-overshoot pocket initial data, bounding its exotic-energy cost across *all* profiles (rather than quoting 50 digits of Van Den Broeck's arbitrary $n=80$ polynomial!), and evolving the `(pocket + hull)` runaway pair tests whether OA's drive actually has a consistent GR realization—and what breaks it (cargo mismatch, GW jerk radiation, neck stability).
3. **Uncertified `binary64` Solvers and Spliced Binary Approximations:**
   - [`src/void_factory_binary.py`](src/void_factory_binary.py) solved minimal surfaces on a time-symmetric $K_{ij} = 0$ Brill–Lindquist slice (head-on drop from rest) using floating-point `solve_bvp`, even though an eccentric binary at periapsis has $v_p \sim 0.3c$ tangential momentum ($K_{ij} \ne 0$, Bowen–York extrinsic curvature, magnetic Weyl $B_{ij} \ne 0$).
   - [`src/gravity_synthesis.py`](src/gravity_synthesis.py) used instantaneous Newtonian $1/r^2$ superposition, omitting $O(v/c)$ gravitomagnetic curl forces and $O((v/c)^5)$ quadrupole GW radiation reaction during rapid swarm slews.
   - [`src/canon_consistency.py`](src/canon_consistency.py) used a toy backtracking solver over 18 hand-encoded Boolean variables rather than `PySAT`/MARCO MUS enumeration over the full 86-bullet canon dependency graph.

---

## 2. Kugelblitz Recoil vs. Architecture Space: Reconciling the Two Regimes

In Wave-1 [`docs/kugelblitz-controller.md`](docs/kugelblitz-controller.md), we analyzed deterministic delayed feedback $\dot{M}(t) = \dot{m}_{\mathrm{feed}}(t - \tau) - \alpha(M)/M^2$ for the 2017 forum's inherited geometry: a **20-mile standoff pencil beam** aimed at a $M_0 = 10^5\text{ kg}$ neutral Schwarzschild hole ($R_s = 1.485 \times 10^{-22}\text{ m}$).

1. **Why Hawking shot-noise recoil kills the 20-mile aimed pencil beam:**
   - At $M_0 = 10^5\text{ kg}$ ($k_B T_H = 105.7\text{ TeV}$, $P_{\mathrm{SEM}} = 7.19 \times 10^{24}\text{ W}$), discrete quanta of typical energy $\bar{E} \sim 4 k_B T_H \approx 423\text{ TeV}$ carry recoil $\delta p = \bar{E}/c = 2.26 \times 10^{-16}\text{ N}\cdot\text{s}$ at rate $\dot{N} \approx 1.06 \times 10^{32}\text{ s}^{-1}$.
   - Across a single $20\text{-mile}$ speed-of-light round-trip $\tau = 2d/c = 214.7\,\mu\text{s}$ ($N = \dot{N}\tau \approx 2.28 \times 10^{28}$ emissions), random-walk momentum $\Delta P_{\mathrm{rms}} = \sqrt{N}\bar{E}/c \approx 3.41 \times 10^{-2}\text{ N}\cdot\text{s}$ ($\Delta v_{\mathrm{rms}} \approx 3.41 \times 10^{-7}\text{ m/s}$) wanders the hole's position by
     $$\Delta x_{\mathrm{rms}}(\tau) = \frac{1}{\sqrt{3}}\,\Delta v_{\mathrm{rms}}(\tau)\,\tau \approx 4.23 \times 10^{-11}\text{ m} = 2.85 \times 10^{11}\,R_s \gg b_c = \frac{3\sqrt{3}}{2}R_s.$$
2. **Why that does NOT settle the kugelblitz from first principles (the real Wave-2 questions):**
   - Because $\Delta x_{\mathrm{rms}}(\tau) \propto \tau^{3/2}$, the $2.85 \times 10^{11}\,R_s$ miss is an artifact of the **20-mile sensor-steered pencil-beam architecture**, not a universal theorem!
   - Testing black-hole feeding from first principles requires:
     - **(i) Detailed-balance Page greybody absorption:** Replace geometric capture $\frac{27}{4}\pi R_s^2$ with the true spin- and frequency-dependent greybody absorption cross-section $\sigma_{\mathrm{abs},s}(\omega)$ (`Page 1976`; `Unruh 1976` for massive s-waves), testing the **mass-independent hardness law** $E_{\mathrm{feed}} / (k_B T_H)$ required to overcome low-frequency $(R_s \omega)^{2\ell+2s+2}$ barrier reflection;
     - **(ii) Passive electromagnetic confinement of a charged hole:** A Reissner–Nordström charge $Q$ in a Penning/Paul trap supplies a zero-delay restoring force, traded off against **Schwinger $e^+e^-$ pair discharge** (`Gibbons 1975`) and stochastic Hawking charge emission;
     - **(iii) Converging $4\pi$ / short-standoff geometries:** Evaluate the coupled stochastic $(M, Q, \vec{x}, \vec{v})$ plant across all architectures to determine whether any genuine stability + net-thrust regime exists.
