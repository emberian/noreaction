# HORSESHIT.md — What Still Smells Like Horseshit (In the Literature, In OA, and In This Repo)

A good audit turns the knife on itself before calling the job done. Here is an unvarnished inventory of (1) what is still unproved, approximate, or spliced across incompatible models **inside `noreaction` itself**, (2) physical killers that **every** published paper we read (`Crane & Westmoreland 2009`, `Alcubierre 1994`, `Loup et al. 2001`, `Van Den Broeck 1999`, `Bobrick & Martire 2021`, `Lentz 2021`) quietly sweeps under the rug, and (3) the exact external libraries and sister-repository machinery needed to close each seam.

---

## Part I. Seams Inside `noreaction` Right Now

### 1. The Continuum-to-Algebra Gap Between `src/void_mote.py` and `lean/`
- **What we actually proved in Lean 4 ([`lean/`](lean/NoReaction.lean)):** Exact conservation, sloshing, compact-support exotic displacement, zero-ADM steady cruise, pointwise energy-condition implications (`DEC → WEC → NEC`, `SEC → NEC`), Type IV witnesses, $\mathrm{SO}^+(1,1;\mathbb{Q})$ tachyonic closed loops, and the $\frac{1}{\sqrt{3}}$ tractor bound **starting from integrated Poincaré/ADM charges over `Rat`**.
- **Where the seam is:** `MomentumLedger.lean` takes `Balance s₀ s₁ t₀ t₁ outflow` as a *hypothesis*, while `src/void_mote.py` computes Christoffel symbols $\Gamma^\alpha_{\mu\nu}$ and orthonormal Einstein components $G_{\hat{a}\hat{b}}$ in *SymPy*. Nowhere in `lean/` do we differentiate a metric tensor, derive $\partial_\mu \tau^{\mu\nu}_{\mathrm{LL}} = 0$ from the contracted Bianchi identity $\nabla_\mu G^{\mu\nu} \equiv 0$, or prove the Stokes boundary integral over $\Sigma_t$. Until the differential-geometric / PDE layer sits inside the Lean kernel, the bridge from $ds^2$ to `State` is prosechecked, not kernel-checked.

### 2. Uncertified `binary64` ODE/BVP Solvers Instead of Rigorous Enclosures
- **Where it bites:**
  - [`src/void_factory_binary.py`](src/void_factory_binary.py) locates the Brill–Lindquist apparent-horizon fold $d_{\mathrm{crit}}/L = 0.766197428$ using `scipy.integrate.solve_bvp` + `minimize_scalar` in IEEE-754 `float64`, reporting a mesh-refinement shift of $6.6 \times 10^{-9}$. **Mesh convergence is a diagnostic, not an error bound.** Near a saddle-node fold bifurcation of minimal surfaces, floating-point collocation has no theorem guaranteeing it did not jump branches or miss an earlier self-intersection.
  - [`src/kugelblitz_control.py`](src/kugelblitz_control.py) integrates nonlinear delay-differential trajectories (`solve_ivp` `DOP853` method of steps) and locates the actuator-saturated separatrix $M_b = 82{,}442.4\text{ kg}$ in `float64`. Near an unstable separatrix ($\lambda_u = 1600\text{ s}^{-1}$), a $10^{-12}$ local truncation drift grows exponentially across steps without outward-rounded interval enclosures.
  - Even [`src/void_mote.py`](src/void_mote.py)'s 50-digit `mpmath` Van Den Broeck quadrature (`M_ADM = -4.3e-24 kg`) is arbitrary-precision floating-point, **not** rigorous ball arithmetic (`Arb`) with certified remainder bounds on $w^{78}$ near the endpoints.

### 3. Splicing $K_{ij} = 0$ Brill–Lindquist Slices onto Relativistic Eccentric Periapsides (`Find 14`)
- In [`src/void_factory_binary.py`](src/void_factory_binary.py), the common-horizon threshold $d_{\mathrm{crit}}(q)$ and saddle Weyl eigenvalues $(b, b, -2b)$ are solved on a **time-symmetric ($K_{ij} = 0$, zero-angular-momentum)** Brill–Lindquist slice—the exact initial data for two black holes dropped **from rest** head-on!
- Yet an eccentric binary at periapsis ($r_p = 14 L, e = 0.5$) has radial momentum $p_r = 0$ and **tangential velocity $v_p \approx 0.28c\text{–}0.36c$** ($K_{ij} \ne 0$, nonzero magnetic Weyl tensor $B_{ij} \ne 0$, and frame-dragging shift $\beta^i \ne 0$). Conversely, both orbital models (`Paczyński–Wiita` and conservative `1PN ADM`) break down long before $r \to d_{\mathrm{crit}} \approx 0.75 L$. Treating the periapsis of a relativistic binary as a frozen $K_{ij} = 0$ Brill–Lindquist slice underestimates both horizon capture and gravitomagnetic shear.

### 4. Instantaneous Newtonian Superposition for Relativistically Moving Swarms (`Find 62`)
- [`src/gravity_synthesis.py`](src/gravity_synthesis.py) proves the sharp $\frac{1}{\sqrt{3}}\frac{G N m}{R_{\min}^2}$ zero-tide tractor bound and the $\frac{6 G N m v_{\max}}{R_{\min}^4}$ tidal slew bound under **instantaneous Newtonian $1/r^2$ superposition** while allowing $|\dot{\vec{r}}_a| = v_{\max} < c$.
- The moment heavy motes move at relativistic speeds $v_{\max} \sim 0.1c\text{–}0.9c$ to slew a tidal tensor rapidly:
  1. **Retardation & 1PN gravitomagnetic induction** ($\vec{g} \to -\nabla\Phi - \partial_t \vec{A}_g + \vec{v}_{\mathrm{target}}\times(\nabla\times\vec{A}_g)$ with $\vec{A}_g \sim -\frac{4 G m \vec{v}_a}{c^2 r_a}$) add non-conservative curl forces $\nabla\times\vec{g} = -\partial_t \vec{B}_g \ne 0$ that cannot be canceled by static magic-angle rings!
  2. **Quadrupole gravitational-wave emission** $P_{\mathrm{GW}} = \frac{G}{5 c^5}\langle \dddot{Q}_{ij}\dddot{Q}^{ij}\rangle \propto \frac{G (N m)^2 v_{\max}^6}{c^5 R_{\min}^2}$ radiates real energy-momentum to $\mathcal{I}^+$, invalidating lossless conservative swarm control.

### 5. Hand-Encoded Physics Bridge Clauses in `src/canon_consistency.py`
- [`src/canon_consistency.py`](src/canon_consistency.py) finds all 8 minimal unsatisfiable cores of `oa_canon.html` in propositional logic—**assuming** our seven `theorems_of_physics` clauses faithfully summarize GR, QFT, and quantum information. Two of those bridges (`THM_ANTITELEPHONE_*` and `THM_ADM_LEDGER`) are backed by Lean 4 proofs in `lean/`; the other five (Margolus–Levitin $\nu \le \frac{2E}{\pi\hbar}$, Bousso light-sheet entropy $S \le \frac{k_B A}{4\ell_{\mathrm{Pl}}^2}$, Bennett reversible gates, and Kay–Radzikowski–Wald chronology-horizon divergence) are still human-encoded propositional implications.

### 6. Missing `#tooth` Mutation / Non-Vacuity Gates on `lean/`
- `lean/` has zero `sorry` and zero custom axioms, **but** we have not yet wired automated kernel-level mutation tests (`#tooth`: negate a conclusion, drop `bounded` from `zero_adm_mass_steady_cruise`, weaken `Admissible q` from `|q| < 1` to `|q| ≤ 1`, or drop `0 ≤ s₀.energy` from `compact_displacement` and verify the build turns red) or automated hypothesis-inhabitation witnesses on every exported theorem.

---

## Part II. Horseshit in the Literature That Even Our Earlier Docs Were Too Polite About

### 7. Hawking Shot-Noise Brownian Recoil Destroys Kugelblitz Beam-Feeding (`11` Orders of Magnitude Worse Than Delay!)
In [`docs/kugelblitz-controller.md`](docs/kugelblitz-controller.md), we solved the deterministic delayed ODE $\dot{M}(t) = \dot{m}_{\mathrm{feed}}(t - \tau) - \alpha(M)/M^2$ at $M_0 = 10^5\text{ kg}$ ($R_s = 1.485 \times 10^{-22}\text{ m}$) and standoff $d = 20\text{ miles}$ ($\tau = 2d/c = 214.7\,\mu\text{s}$), following Crane & Westmoreland (2009) in treating Hawking emission as a smooth fluid flux.

**That continuum assumption is catastrophically false for black-hole *position*:**
- At $M_0 = 10^5\text{ kg}$, $k_B T_H = 105.7\text{ TeV}$ and $P_{\mathrm{SEM}} = 7.19 \times 10^{24}\text{ W}$. Typical emitted quanta carry $\bar{E} \sim 4 k_B T_H \approx 423\text{ TeV} = 6.77 \times 10^{-8}\text{ J}$ and recoil impulse $\delta p = \bar{E}/c = 2.26 \times 10^{-16}\text{ N}\cdot\text{s}$, emitted in Poisson-random directions at rate $\dot{N} = P_{\mathrm{SEM}} / \bar{E} \approx 1.06 \times 10^{32}\text{ quanta/s}$.
- Over **one single speed-of-light round-trip delay $\tau = 214.7\,\mu\text{s}$** (before any sensor at $20\text{ miles}$ can see where the hole recoiled and steer the feed beam!), the hole emits $N = \dot{N}\tau \approx 2.28 \times 10^{28}$ discrete quanta, accumulating an unpredictable 3D momentum random walk:
  $$\Delta P_{\mathrm{rms}}(\tau) = \sqrt{N}\,\frac{\bar{E}}{c} \approx 3.41 \times 10^{-2}\text{ N}\cdot\text{s} \quad \Longrightarrow \quad \Delta v_{\mathrm{rms}}(\tau) = \frac{\Delta P_{\mathrm{rms}}}{M_0} \approx 3.41 \times 10^{-7}\text{ m/s},$$
  which wanders the black hole's position by:
  $$\Delta x_{\mathrm{rms}}(\tau) = \frac{1}{\sqrt{3}}\,\Delta v_{\mathrm{rms}}(\tau)\,\tau \approx \mathbf{4.23 \times 10^{-11}\text{ m}} = \mathbf{2.85 \times 10^{11}\,R_s}!$$
- To be captured by the black hole, the feed beam must hit a spot of radius $b_c = \frac{3\sqrt{3}}{2} R_s = \mathbf{3.86 \times 10^{-22}\text{ m}}$. **Unavoidable quantum Hawking shot noise jitters the target across $285\text{ billion}$ capture radii during a single light-travel time!** Even at $M_0 = 10^9\text{ kg}$ ($R_s = 1.485 \times 10^{-18}\text{ m}$, $\bar{E} \sim 42\text{ GeV}$), $\Delta x_{\mathrm{rms}}(\tau) \approx 3.8 \times 10^{-16}\text{ m} \approx \mathbf{256\,R_s} \gg b_c$. Remote ballistic beam-feeding of an uncharged Schwarzschild kugelblitz from kilometer standoffs is killed dead by quantum recoil Brownian motion before deterministic control theory even starts.

### 8. "Synge's G-Method" (Prescribing $g_{\mu\nu}$ Without Hyperbolic Matter Field Equations)
Every warp-drive paper from Alcubierre (1994) through Van Den Broeck (1999), Loup et al. (2001), Natário (2002), Bobrick & Martire (2021), and Lentz (2021) runs Einstein's equations **backwards**:
1. Pick a desired kinematics $g_{\mu\nu}(t, \vec{x})$;
2. Compute $T_{\mu\nu} := \frac{c^4}{8\pi G} G_{\mu\nu}$;
3. Declare $T_{\mu\nu}$ "the matter distribution".

As Synge pointed out in 1960, **every** smooth Lorentzian manifold satisfies Einstein's equations if $T_{\mu\nu}$ has no constitutive law of its own! In real physics, matter/quantum fields obey **hyperbolic PDEs** derived from a diffeomorphism-invariant action $S[g, \psi]$ whose stress-energy $T_{\mu\nu}[g, \psi]$ must simultaneously satisfy initial-value constraints and evolve causally without tachyonic/ghost instabilities (`Hawking–Ellis Type IV`, where $T^\mu{}_\nu$ has **complex eigenvalues** and cannot even be realized by any real classical fluid!). Without a well-posed coupled Einstein–matter Cauchy evolution, a warp metric is a kinematic cartoon, not a solution of general relativity.

---

## Part III. SOTA External Libraries & Sister-Repo Bridges Worth Building Next

### External Crates & Packages We Should Pull In
1. **`python-flint` / C `FLINT` + `Arb` (Johansson midpoint-radius ball arithmetic):** Replace `mpmath` and `scipy.integrate.quad` in [`src/void_mote.py`](src/void_mote.py) and [`src/void_pocket.py`](src/void_pocket.py) with rigorous outward-rounded ball integration (`acb_calc_integrate`) and root isolation (`arb_calc_isolate_roots`).
2. **`clarabel` (Rust interior-point conic/SDP solver, Oxford Control Group):** Solve multi-target, collision-constrained, retarded swarm field-synthesis SDPs (`Find 62`) in native `f64`/quad precision and emit rational dual Schur/SOS certificates verifiable in Lean 4.
3. **`TwoPunctures` / `NRPy+` (spectral Bowen–York elliptic solver + C BSSN/Z4c codegen):** Replace time-symmetric $K_{ij} = 0$ Brill–Lindquist slices in [`src/void_factory_binary.py`](src/void_factory_binary.py) with genuine spinning, tangentially boosted eccentric binary initial data ($\nabla_j K^{ij} = 0, K \ne 0$).
4. **`CAPD` (rigorous C++ Lohner-set ODE/PDE enclosure library) & `LeanCert`:** Replace `binary64` `DOP853` and `solve_bvp` trajectories in [`src/kugelblitz_control.py`](src/kugelblitz_control.py) (augmented into a stochastic Langevin/Fokker–Planck recoil equation!) with machine-checked continuous-time flowpipes.

### Concrete Bridges to Sister Repositories

1. **[`obend`](https://github.com/emberian/obend) & [`obebuilder`](https://github.com/emberian/obebuilder):**
   - **Live Hyperbolic Z4c Evolution of Exotic Warp Shells (`lean/Obend/Analysis/RelativityBssnZ4c3D.lean` & `#pde_solver`):** `obend` already compiles `BonaMassoZ4c1D`, `BssnZ4cConstraint3D`, and `CurvedSpacetimeMaxwell` into 6-rung `EndToEndPdeCert` certificates (exact rational Fréchet Jacobians, Lax–Wendroff weak-form bounds, Q32.32 error tubes, RDNA2 WGSL compute shaders, and Yosys-LEC SystemVerilog). Feeding a localized Alcubierre/ESAA shift pulse coupled to an explicit hyperbolic exotic-field model into `BonaMassoZ4c1D` lets us watch **whether a subluminal warp wall holds together or disperses/shocks dynamically** with certified Q32.32 error tubes—killing Synge's G-method by direct hyperbolic evolution.
   - **Judge Certificates & `#tooth` Anti-Vacuity Gates (`Obend.Judge.registry`, `SosLyapunov`, `Flowpipe`):** Register `noreaction`'s $\frac{1}{\sqrt{3}}$ / Schur-complement tidal spectrahedron and delayed kugelblitz control barrier inside `Obend.Judge.registry`, and run `obb`'s `#tooth` mutation gate across `noreaction/lean/`.
   - **Constructive Lore-Vault Laws (`obend open`):** Express [`docs/canon-axioms.md`](docs/canon-axioms.md) as frontmatter `law` clauses on a markdown worldbuilding vault so any new article asserting unscreened reactionless cruise or Bekenstein-bypassing wormhole buses is **constructively refused** with its minimal unsatisfiable core and passing `T5'`/`I2'` repair.

2. **[`minidregg`](https://github.com/emberian/minidregg):**
   - **Propulsion & Orbital Conjunction Referee (`Kernel/World.lean`, `Pred/`, `can --any`):** `DriveClassifier.steady_cruise_classification` is structurally a resource admission law: when an agent or spacecraft operator proposes a maneuver in a shared orbital referee (`Right of Way`), `World.admit` checks conservation + validated Taylor-model ephemeris enclosures, refuses unbudgeted-"reactionless" $\Delta v$ naming the violated conservation clause, and `can --any` synthesizes the minimum propellant mass or photon-rocket power ($299.79\text{ MW/N}$) needed to make the maneuver admissible.
   - **Verified Physics Specialist for the Oracle Appliance (`docs/oracle-appliance.md`):** Package `noreaction`'s symbolic/ball-arithmetic GR and conservation checkers behind `mini_oracle_call` so resident agents get deterministic, replayable receipts on relativity/propulsion budgets rather than LLM folklore.

3. **[`dregg`](https://github.com/emberian/dregg) (`breadstuffs`) & [`whatember`](https://github.com/emberian/whatember):**
   - **Gravitationally Shielded Cells vs. Unbacked Minting (`VerbRegistry.lean`):** `dregg`'s linear *value* discipline (every asset sums to zero across issuer `−supply` and holders `+balance`, even across `shield`/`unshield`) is the exact discrete analogue of ADM mass-momentum conservation in asymptotically flat GR: an encompassing Void Ship is a **shielded cell** ($+M_{\mathrm{ship}}$ inside balanced by $-M_{\mathrm{ship}}$ of exotic wall curvature so $M_{\mathrm{ADM}} = 0$), whereas OA's magnetically coupled Displacement Drive attempts an unbacked positive-mass move with no counter-entry and zero boundary `move` flux.
   - **Kernel-Enforced Causality & Momentum in Shared Hard-SF Worlds (`dreggnet` / `delvetalk`):** Enforce `MomentumLedger`, `FTLTrilemma` subluminal cones, and Roman-ring-free chronology DAGs directly as cell-program invariants on persistent multi-agent worlds.
