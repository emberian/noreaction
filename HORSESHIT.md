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

## 2. Kugelblitz recoil, absorption and coupling

At $10^5$ kg and $d=32{,}186.88$ m, the proportional controller can stabilize the mass **if the feed arrives**. The original recoil estimate contained a TeV-to-joule conversion error. At $P=7.19\times10^{24}$ W, a monoenergetic $423$ TeV spectrum gives $6.78\times10^{-5}$ J per quantum, $2.26\times10^{-13}$ kg m/s per kick and $1.06\times10^{29}$ kicks/s. In $214.73\,\mu$s the resulting three-dimensional RMS displacement is $1.34\times10^{-9}$ m. Integrating the hot free-field spectrum gives $1.53\times10^{-9}$ m. Either exceeds the ray capture radius by trillions.

A centered, full-sphere dipole absorbs half its incident photon power at $E/(k_BT_H)=6.3681361591$. A small single aperture sees only a fraction of this angular mode. An extended shell still needs a center, sufficient power and a heat budget. For the charged design, even the extremal charge-to-mass ratio permits only $0.0862$ m/s² of comoving electric acceleration at $10^9$ V/m. The hot emission calculation gives charge fluctuations of a few elementary charges.

The three architectures have different power sources and coupling requirements. The new calculation gives the conditional boundaries in $(M,d)$, a charged-current balance and the detector likelihood for beacon tracking. Ion species, detector response, trap geometry, damping and wall limits determine the remaining engineering outcomes. [Greybody feeding and trapping](docs/kugelblitz-greybody-and-trapping.md) · [Mass controller](docs/kugelblitz-controller.md)
