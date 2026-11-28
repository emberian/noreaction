# noreaction

What must a propellantless drive violate? A machine-checked ledger of momentum, energy conditions, and causality, applied to every scheme in Orion's Arm and the propulsion literature.

Orion's Arm allows one reactionless drive, the **void mote**, built on a Van Den Broeck + *Ex Somnium Ad Astra* (ESAA) warp metric, and forbids faster-than-light travel in the same breath. Its contributors judged EmDrive, Cannae's null-article control, Mach-effect thrusters, and Harold White's warp interferometer soundly by reading experimental controls and momentum conservation—yet asserted in *"Reactionless Drives"* that mass-energy and momentum are not globally conserved in general relativity. Here we build the exact continuum and Lean 4 proofs for isolated asymptotically flat systems, compute the void mote's full 4D stress-energy tensor and 50-digit exotic-energy budget, and audit the void pocket, kugelblitz starship, strong-field binary void factory, swarm gravity synthesis, and OA's canon axioms against primary physics papers read in full.

---

## Headline Results

- **Machine-Checked Momentum Ledger & Drive Classifier ([`lean/`](lean/NoReaction.lean), [`docs/momentum-ledger-classifier.md`](docs/momentum-ledger-classifier.md)):**
  - Zero-`sorry` Lean 4 (`v4.36.0`, standard kernel axioms only) proofs of center-of-energy balance, bounded internal sloshing $|\Delta x_{\mathrm{ship}}| \le \frac{2 E_{\mathrm{int}}}{E_{\mathrm{ship}}+E_{\mathrm{int}}} L$, compact-support displacement $|x_1 - x_0|\,E_{\mathrm{tot}} \le 2R(E_{\mathrm{tot}} + E_-(t_0) + E_-(t_1))$, **Zero-ADM-Mass Steady Cruise** (`zero_adm_mass_steady_cruise`: steady subluminal zero-exhaust cruise with bounded $E_-$ forces $M_{\mathrm{ADM}} = 0$ and $E_-(0) \ge M_{\mathrm{ship}} c^2$), pointwise energy-condition hierarchy `DEC → WEC → NEC` and `SEC → NEC` with Hawking–Ellis Type IV counterexamples (`type_iv_witness`, refuting single-observer $\rho \ge 0$ warp claims), exact $\mathrm{SO}^+(1,1;\mathbb{Q})$ tachyonic antitelephone (`tachyonic_closed_loop`), and the sharp $\frac{1}{\sqrt{3}}$ zero-tide gravitational tractor bound (`zero_tide_tractor_le_bound`).
- **Void Mote Stress-Energy & Displacement Drive Audit ([`src/void_mote.py`](src/void_mote.py), [`docs/void-mote-stress-energy.md`](docs/void-mote-stress-energy.md)):**
  - Recovers Find 13's dropped equations from raw HTML (`E = -1/12*v^2*(R/delta + delta/12)` missing the $R^2$ exponent and $c^4/G$; `delta <= 10^2(v/c)l A0` inverting minimal vs. maximal lapse $A_0$ and resting on Loup et al.'s $A_0^{-4}$ coordinate-$T^{00}$ vs. $A_0^{-2}$ physical-$\rho$ error).
  - Proves ${}^{(3)}R$ of the Van Den Broeck pocket neck is **independent of lapse $A(r)$**, so ESAA cannot reduce the $-0.347\,M_\odot$ (`-6.901e29 kg`) negative-energy cost of a $50\text{ m}$ pocket; proves Natário's zero-expansion shift incurs a $3(R/\Delta)^2 \sim 10^{42}\times$ thin-wall shear penalty; and proves **magnetic coupling to $M_{\mathrm{ADM}} = 0$ void motes cannot propel a $M_{\mathrm{ship}} > 0$ hull into steady reactionless cruise**.
- **Void Pocket Capacity & Nesting ([`src/void_pocket.py`](src/void_pocket.py), [`docs/void-pocket-capacity.md`](docs/void-pocket-capacity.md)):**
  - Exact $1\text{ pm}$ exterior Schwarzschild collapse limit is $\frac{c^2 R_{\mathrm{ext}}}{2G} = \mathbf{6.73295 \times 10^{14}\text{ kg}}$ (`3.06` Halley masses; OA's $1.49 \times 10^{15}\text{ kg}$ is $2.213\times$ too high from plugging diameter $2\text{ pm}$ for radius plus rounding). Manufacture initial data can screen $M_{\mathrm{in}} < 3.37 \times 10^{28}\text{ kg}$, whereas post-manufacture cargo loading conserves exterior Birkhoff/ADM mass with **zero** multiplicative gain from $K$-level nesting.
- **Kugelblitz Starship & Delayed Feedback Control ([`src/kugelblitz_control.py`](src/kugelblitz_control.py), [`docs/kugelblitz-controller.md`](docs/kugelblitz-controller.md)):**
  - Steve Bowers' *"228 tonnes at 1 second left"* (`tid=2644`) uses naive horizon-area photon blackbody (`228.232 t`); full Standard Model evaporation (`Ukwatta & MacGibbon 2016`) gives **$1{,}338.866\text{ tonnes}$** (`228 t` lasts **$4.94\text{ ms}$**). Catches a $2\pi$ ($h$ vs. $\hbar$) error in OA's *"Hawking's Knot"*, proves $10^7\text{–}10^{19}\times$ super-Eddington blowoff + TeV/PeV diffraction limits vindicate Rynn's direct-beam thesis, and solves the delayed unstable plant $s - \lambda_u + K_p e^{-s\tau} = 0$ ($\lambda_u \tau < 1 \implies M > 70.04\text{ t}$ at $20\text{ miles}$) and saturated reachability floor $M_b$.
- **Void Factory Binary Horizons & Swarm Tidal Synthesis ([`src/void_factory_binary.py`](src/void_factory_binary.py), [`src/gravity_synthesis.py`](src/gravity_synthesis.py), [`docs/strong-field-and-gravity-synthesis.md`](docs/strong-field-and-gravity-synthesis.md)):**
  - Exact axisymmetric Brill–Lindquist common apparent horizon fold $d_{\mathrm{crit}}/L = 0.76619743$ ($q=1$), $0.74663296$ ($q=1/2$), finite saddle curvature $K = 48 b^2$ with $\gamma = 3.48 \times 10^9\text{ s}^{-1}$ ($0.6975\text{ ps}$ window, $\ell \le 0.47\,\mu\text{m}$ tidal fracture limit); exact SDP spectrahedron $\begin{pmatrix}1 & u^\top \\ u & (I+H)/3\end{pmatrix} \succeq 0$, sharp $\frac{1}{\sqrt{3}}\frac{G N m}{R_{\min}^2}$ zero-tide tractor ring for all $N \ge 3$, and $6 G N m v_{\max}/R_{\min}^4$ slew bound.
- **Canon Axiom Consistency Audit ([`src/canon_consistency.py`](src/canon_consistency.py), [`docs/canon-axioms.md`](docs/canon-axioms.md)):**
  - Extracts all 8 minimal unsatisfiable cores in `oa_canon.html` + FAQs (including `I3`'s direct clash with OA's own *"Bremermann's Limit"* article and Wisniewski's `page/322` single-wormhole test vs. multi-link Roman-ring CTCs) and verifies a minimal consistent replacement set.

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
  - [`src/void_pocket.py`](src/void_pocket.py) — single & $K$-nested pocket Hamiltonian constraint + $1\text{ pm}$ horizon & loading audit.
  - [`src/kugelblitz_control.py`](src/kugelblitz_control.py) — SB vs. Standard Model black-hole evaporation, QED/QCD beam optical depths, and delayed feedback DDE solver.
  - [`src/void_factory_binary.py`](src/void_factory_binary.py) — Brill–Lindquist apparent-horizon BVP solver, saddle Weyl curvature, PW/1PN eccentric orbits, and rod wave-ringdown stress.
  - [`src/gravity_synthesis.py`](src/gravity_synthesis.py) — SDP support solver, HiGHS LP & magic-angle zero-tide tractor ring, even-$N$ Weyl witnesses, and tidal slew bounds.
  - [`src/canon_consistency.py`](src/canon_consistency.py) — minimal unsatisfiable cores and technology dependency closure for OA Canon axioms.
- [`docs/`](docs/):
  - [`docs/sources-checked.md`](docs/sources-checked.md) — full bibliography of 20 physics papers and 25+ OA primary pages/threads read 100% in full (and what could not be accessed).
  - [`docs/void-mote-stress-energy.md`](docs/void-mote-stress-energy.md) — `START.md` & Find 13 solution.
  - [`docs/momentum-ledger-classifier.md`](docs/momentum-ledger-classifier.md) — `README.md` general classifier, Find 21 forum audit, & Find 61 FTL trilemma.
  - [`docs/void-pocket-capacity.md`](docs/void-pocket-capacity.md) — Find 16 solution.
  - [`docs/kugelblitz-controller.md`](docs/kugelblitz-controller.md) — Find 20 solution.
  - [`docs/strong-field-and-gravity-synthesis.md`](docs/strong-field-and-gravity-synthesis.md) — Find 14 & Find 62 solutions.
  - [`docs/canon-axioms.md`](docs/canon-axioms.md) — Find 59 solution.
- [`START.md`](START.md), [`TERMINAL.md`](TERMINAL.md), [`sources/47-claude-orions-arm.md`](sources/47-claude-orions-arm.md): original prompt and source finds.
- [`HORSESHIT.md`](HORSESHIT.md): candid self-audit of what is still approximate or unclosed in this repository and in the warp/kugelblitz literature (including the $2.85 \times 10^{11}\,R_s$ quantum Hawking shot-noise recoil killer on beam-fed kugelblitzes and Synge's G-method problem), external SOTA libraries to pull in (`FLINT`/`Arb`, `Clarabel`, `TwoPunctures`, `CAPD`), and concrete technical bridges to our sister repositories.

---

## Next Directions & Sister Repositories

Full details and equations for each seam and cross-repo bridge are in [`HORSESHIT.md`](HORSESHIT.md):

- **[`obend`](https://github.com/emberian/obend) & [`obebuilder`](https://github.com/emberian/obebuilder):** Evolve localized shift/exotic-matter pulses dynamically inside `obend`'s certified `BonaMassoZ4c1D` and `BssnZ4cConstraint3D` hyperbolic relativity solvers (`#pde_solver` → `EndToEndPdeCert` Q32.32 error tubes + RDNA2 WGSL + Yosys-LEC RTL) instead of prescribing static kinematics via Synge's G-method; port our delayed kugelblitz separatrix and $\frac{1}{\sqrt{3}}$ tidal spectrahedron into `Obend.Judge.registry` (`Flowpipe`, `SosLyapunov`); enforce `#tooth` mutation/non-vacuity gates on [`lean/`](lean/NoReaction.lean); and run [`docs/canon-axioms.md`](docs/canon-axioms.md) as constructive frontmatter `law` clauses in an `obend open` vault.
- **[`minidregg`](https://github.com/emberian/minidregg):** Turn `MomentumLedger` + `DriveClassifier` into a constructive `World.admit` / `can --any` maneuver referee (paired with validated orbital Taylor-model enclosures and exposed to resident agents through the `mini_oracle_call` specialist appliance), refusing unbudgeted $\Delta v$ proposals by naming the violated conservation clause and returning the minimum propellant or $300\text{ MW/N}$ radiation flux required.
- **[`dregg`](https://github.com/emberian/dregg) (`breadstuffs`):** Mirror ADM zero-sum conservation ($M_{\mathrm{ADM}} = 0$ gravitationally shielded Void Ships vs. unbacked positive-mass moves) onto `dregg`'s linear zero-sum cell balances and `shield`/`unshield` verbs, enforcing subluminal causality (`FTLTrilemma`) and Roman-ring-free wormhole DAGs as turn-level laws in persistent multi-agent worlds.
- **[`spice-smt-bench`](https://github.com/emberian/spice-smt-bench) & [`whatember`](https://github.com/emberian/whatember):** Lift our floating-point `scipy` BVP/DDE numerics (`void_factory_binary.py`, `kugelblitz_control.py`) to exact rational lexing, `FLINT`/`Arb` ball enclosures, and `LeanCert` continuous-time ODE/stochastic-recoil certificates; see [`whatember`](https://github.com/emberian/whatember) for the workshop-wide map.
