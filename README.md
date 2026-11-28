# noreaction

What must a propellantless drive violate? A checked ledger of momentum, energy conditions, and causality, applied to the schemes in Orion's Arm and the propulsion literature.

Orion's Arm allows one reactionless drive, the **void mote**, built on a Van Den Broeck + *Ex Somnium Ad Astra* (ESAA) warp metric, and forbids faster-than-light travel in the same breath. Its contributors judged EmDrive, Cannae's null-article control, Mach-effect thrusters, and Harold White's warp interferometer soundly by reading experimental controls and momentum conservation—yet asserted in *"Reactionless Drives"* that mass-energy and momentum are not globally conserved in general relativity. Here we build the continuum and Lean 4 proofs for isolated asymptotically flat systems, compute the void mote's 4D Einstein tensor and profile-specific exotic-energy integrals, and audit—then constructively extend—the void pocket, kugelblitz starship, binary void factory, swarm gravity synthesis, and OA's canon axioms against primary physics papers read in full.

---

## Headline Results (Wave 1 Baseline & Open Seams)

- **Machine-Checked Rational Momentum Ledger & Contrapositive Classifier ([`lean/`](lean/NoReaction.lean), [`docs/momentum-ledger-classifier.md`](docs/momentum-ledger-classifier.md)):**
  - Zero-`sorry` Lean 4 (`v4.36.0`, standard kernel axioms only) proofs over integrated rational Poincaré/ADM charges: center-of-energy balance, bounded internal sloshing $|\Delta x_{\mathrm{ship}}| \le \frac{2 E_{\mathrm{int}}}{E_{\mathrm{ship}}+E_{\mathrm{int}}} L$, compact-support displacement $|x_1 - x_0|\,E_{\mathrm{tot}} \le 2R(E_{\mathrm{tot}} + E_-(t_0) + E_-(t_1))$, **Zero-ADM-Mass Steady Cruise** (`zero_adm_mass_steady_cruise`: steady subluminal zero-exhaust cruise with bounded $E_-$ forces $M_{\mathrm{ADM}} = 0$ and $E_-(0) \ge M_{\mathrm{ship}} c^2$), pointwise energy-condition hierarchy `DEC → WEC → NEC` and `SEC → NEC` with Hawking–Ellis Type IV counterexamples (`type_iv_witness`, refuting single-observer $\rho \ge 0$ warp claims), rational $\mathrm{SO}^+(1,1;\mathbb{Q})$ tachyonic antitelephone (`tachyonic_closed_loop`), and the Cauchy–Schwarz $\frac{1}{\sqrt{3}}$ zero-tide bound (`zero_tide_tractor_le_bound`). *(Wave 2 lifts `lean/` onto Mathlib continuum field integrals with long-range $O(r^{-p})$ decay thresholds, 3D field types, and mutation teeth; see [`HORSESHIT.md`](HORSESHIT.md).)*
- **Void Mote Stress-Energy & Kinematic G-Method Audit ([`src/void_mote.py`](src/void_mote.py), [`docs/void-mote-stress-energy.md`](docs/void-mote-stress-energy.md)):**
  - Recovers Find 13's dropped equations from raw HTML (`E = -1/12*v^2*(R/delta + delta/12)` missing the $R^2$ exponent and $c^4/G$; `delta <= 10^2(v/c)l A0` inverting minimal vs. maximal lapse $A_0$ and resting on Loup et al.'s $A_0^{-4}$ coordinate-$T^{00}$ vs. $A_0^{-2}$ Eulerian-$\rho$ error, with static Kretschmann $K|_{v_s=0} > 0$ refuting Bobrick & Martire 2021 Appendix A.1).
  - Shows that on the $K_{ij} = 0$ Van Den Broeck pocket neck, ${}^{(3)}R$ contains no lapse $A(r)$, so overlapping ESAA cannot reduce Region II's exotic-energy cost ($-0.347\,M_\odot$ on a $50\text{ m}$ pocket for VDB's $n=80$ polynomial profile); shows Natário's zero-expansion shift incurs a $3(R/\Delta)^2$ thin-wall shear penalty; and notes plainly that prescribing an Alcubierre trajectory with a flat exterior (§6.2) is **kinematic G-method bookkeeping**, leaving coupled Einstein–matter acceleration from rest open for Wave 2.
- **Void Pocket Capacity & Negative-Mass Runaway Construction ([`src/void_pocket.py`](src/void_pocket.py), [`docs/void-pocket-capacity.md`](docs/void-pocket-capacity.md)):**
  - Birkhoff/Schwarzschild collapse threshold at $R_{\mathrm{ext}} = 1\text{ pm}$ is $\frac{c^2 R_{\mathrm{ext}}}{2G} = 6.733 \times 10^{14}\text{ kg}$ (`3.06` Halley masses; OA's $1.49 \times 10^{15}\text{ kg}$ is $2.213\times$ higher). Manufacture initial data can screen $M_{\mathrm{in}} < 3.37 \times 10^{28}\text{ kg}$, whereas post-manufacture cargo loading conserves exterior Birkhoff/ADM mass with no multiplicative gain from $K$-level nesting.
  - A 50 m negative-ADM pocket with a 0.5 pm throat and 1 pm matching sphere can use $3.946\times10^{14}$ kg of proper negative mass for a $10^9$ kg hull. The sharp bound, Arb certificates, two-body binding correction, and relativistic signed-rod radiation model are in [Negative-mass pocket and drive](docs/negative-mass-pocket-drive.md).
- **Kugelblitz Starship, Greybody Feeding & Recoil ([`src/kugelblitz_control.py`](src/kugelblitz_control.py), [`docs/kugelblitz-controller.md`](docs/kugelblitz-controller.md)):**
  - Steve Bowers' *"228 tonnes at 1 second left"* (`tid=2644`) uses horizon-area photon blackbody (`228.2 t`); Standard Model evaporation (`Ukwatta & MacGibbon 2016`) gives **$1{,}338.9\text{ tonnes}$** (`228 t` lasts **$4.94\text{ ms}$**). Identifies a $2\pi$ ($h$-for-$\hbar$) slip in OA's *"Hawking's Knot"*, solves the deterministic delayed unstable plant $s - \lambda_u + K_p e^{-s\tau} = 0$ ($\lambda_u \tau < 1$), and computes the photon dipole half-absorption energy $6.3681361591\,k_BT_H$. At $10^5$ kg the hot spectrum gives 1.53 nm of three-dimensional RMS recoil displacement over a 20-mile round trip. [Partial waves, charge relaxation and architecture boundaries](docs/kugelblitz-greybody-and-trapping.md).
- **Void Factory Binary Horizons & Swarm Tidal Synthesis ([`src/void_factory_binary.py`](src/void_factory_binary.py), [`src/gravity_synthesis.py`](src/gravity_synthesis.py), [`docs/strong-field-and-gravity-synthesis.md`](docs/strong-field-and-gravity-synthesis.md)):**
  - Time-symmetric Brill–Lindquist common apparent horizon fold $d_{\mathrm{crit}}/L \approx 0.76619743$ ($q=1$), $0.74663296$ ($q=1/2$), finite saddle curvature $K = 48 b^2$ with $\gamma = 3.48 \times 10^9\text{ s}^{-1}$ (noting $K_{ij} \ne 0$ Bowen–York momentum is needed for a true eccentric periapsis); Newtonian SDP spectrahedron $\begin{pmatrix}1 & u^\top \\ u & (I+H)/3\end{pmatrix} \succeq 0$, magic-angle zero-tide tractor ring $\frac{1}{\sqrt{3}}\frac{G N m}{R_{\min}^2}$ for $N \ge 3$, and $6 G N m v_{\max}/R_{\min}^4$ slew bound.
- **Canon Axiom Consistency Audit ([`src/canon_consistency.py`](src/canon_consistency.py), [`docs/canon-axioms.md`](docs/canon-axioms.md)):**
  - Identifies 8 minimal unsatisfiable cores in `oa_canon.html` + FAQs (including `I3`'s clash with OA's own *"Bremermann's Limit"* article and Wisniewski's `page/322` single-wormhole test vs. multi-link Roman-ring CTCs).

---

## Repository Map & Reproduction

- [`lean/`](lean/NoReaction.lean): Lean 4 (`v4.36.0`) package `NoReaction` (`lake build` inside `lean/`):
  - [`NoReaction/Basic.lean`](lean/NoReaction/Basic.lean) — exact ordered-field quadratic boundary lemma over `Rat`.
  - [`NoReaction/MomentumLedger.lean`](lean/NoReaction/MomentumLedger.lean) — Poincaré/ADM flux balance, internal sloshing, compact negative-energy displacement, zero-ADM steady cruise, and photon-rocket bound.
  - [`NoReaction/EnergyConditions.lean`](lean/NoReaction/EnergyConditions.lean) — `DEC`, `WEC`, `SEC`, `NEC`, 3D Pythagorean null cone, and Hawking–Ellis Type IV witnesses.
  - [`NoReaction/FTLTrilemma.lean`](lean/NoReaction/FTLTrilemma.lean) — rational $\mathrm{SO}^+(1,1;\mathbb{Q})$ boosts, `tachyonic_antitelephone`, `tachyonic_closed_loop`, and preferred-frame / subluminal escapes.
  - [`NoReaction/DriveClassifier.lean`](lean/NoReaction/DriveClassifier.lean) — master propellantless drive classification theorems and sharp $\frac{1}{\sqrt{3}}$ zero-tide tractor theorem.
- [`src/`](src/): Standalone symbolic & numerical solvers (`python3 src/<script>.py`):
  - [`src/void_mote.py`](src/void_mote.py) — SymPy 4D Christoffel/Einstein tetrad derivations + 50-digit `mpmath` Van Den Broeck / ESAA / Natário integrals.
  - [Coupled Einstein–scalar rest releases](docs/dynamical-warp-acceleration.md) — positive- and zero-ADM-mass initial data, an internal momentum pulse, axisymmetric 3+1 BSSN evolution, and scalar and gravitational-wave momentum extraction. [Runner](src/dynamical_warp.py)
  - [`src/void_pocket.py`](src/void_pocket.py) — single & $K$-nested pocket Hamiltonian constraint + $1\text{ pm}$ horizon & loading audit.
  - [`src/kugelblitz_control.py`](src/kugelblitz_control.py) — SB vs. Standard Model black-hole evaporation, QED/QCD beam optical depths, and delayed feedback DDE solver.
  - [`src/kugelblitz_greybody.py`](src/kugelblitz_greybody.py) — partial-wave absorption, finite-mass Hawking spectra, stochastic charge and architecture bounds.
  - [`src/void_factory_binary.py`](src/void_factory_binary.py) — Brill–Lindquist apparent-horizon BVP solver, saddle Weyl curvature, PW/1PN eccentric orbits, and rod wave-ringdown stress.
  - [`src/gravity_synthesis.py`](src/gravity_synthesis.py) — SDP support solver, HiGHS LP & magic-angle zero-tide tractor ring, even-$N$ Weyl witnesses, and tidal slew bounds.
  - [`src/canon_consistency.py`](src/canon_consistency.py) — minimal unsatisfiable cores and technology dependency closure for OA Canon axioms.
- [`docs/`](docs/):
  - [`docs/sources-checked.md`](docs/sources-checked.md) — bibliography and reading notes for the physics papers and OA primary pages, including access limits.
  - [`docs/void-mote-stress-energy.md`](docs/void-mote-stress-energy.md) — `START.md` & Find 13 solution.
  - [`docs/momentum-ledger-classifier.md`](docs/momentum-ledger-classifier.md) — `README.md` general classifier, Find 21 forum audit, & Find 61 FTL trilemma.
  - [`docs/void-pocket-capacity.md`](docs/void-pocket-capacity.md) — Find 16 solution.
  - [`docs/kugelblitz-controller.md`](docs/kugelblitz-controller.md) — Find 20 solution.
  - [`docs/strong-field-and-gravity-synthesis.md`](docs/strong-field-and-gravity-synthesis.md) — Find 14 & Find 62 solutions.
  - [`docs/canon-axioms.md`](docs/canon-axioms.md) — Find 59 solution.
- [`START.md`](START.md), [`TERMINAL.md`](TERMINAL.md), [`sources/47-claude-orions-arm.md`](sources/47-claude-orions-arm.md): original prompt and source finds.
- [`HORSESHIT.md`](HORSESHIT.md) & [`reviews/`](reviews/): candid audit of what Wave 1 left open or overstated—most importantly that prescribing an Alcubierre trajectory with a flat exterior (`docs/void-mote-stress-energy.md` §6.2) is kinematic Synge G-method bookkeeping rather than a dynamical accelerating-bubble solution—plus the Wave-2 program on coupled Einstein–matter acceleration, negative-exterior-mass Bondi-runaway pockets, detailed-balance greybody black-hole feeding & trapping, and continuum Mathlib field-ledger proofs.

---

## Computational Bridges

- **Validated interval & flowpipe enclosures ([`spice-smt-bench`](https://github.com/emberian/spice-smt-bench), [`obend`](https://github.com/emberian/obend)):** Our Python BVP/DDE solvers (`src/void_factory_binary.py`, `src/kugelblitz_control.py`, `src/void_mote.py`) currently rely on `scipy` `binary64` tolerances and `mpmath` floats; certified ball arithmetic (`python-flint` / `Arb`) and Lean-checked rational Taylor-model / interval enclosures (`LeanCert`, `Obend.Analysis.Flowpipe`) are the concrete computational bridge for turning numerical diagnostics into proved bounds. *(Note: `obend`'s 1D spherical/planar `BonaMassoZ4c1D` solver cannot carry a 3D warp bubble translating along an axis, which requires at least 2D axisymmetric 3+1 numerical relativity via `NRPy+` / `Einstein Toolkit` / `GRChombo`.)*
