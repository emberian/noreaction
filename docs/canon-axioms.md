# Formal Consistency Audit and Dependency Map of Orion's Arm's Canon Axioms

This document resolves **Find 59** (and cross-links **Find 61**) in [`sources/47-claude-orions-arm.md`](../sources/47-claude-orions-arm.md), backed by exact propositional unsatisfiable-core and dependency-closure verification in [`src/canon_consistency.py`](../src/canon_consistency.py) and machine-checked Lorentz/ADM theorems in [`lean/`](../lean/NoReaction.lean).

All primary Orion's Arm pages cited below were read 100% in full from raw HTML/PDF:
- *"Orion's Arm Canon"* (`https://www.orionsarm.com/xcms.php?r=oa-page&page=gen_canon`)
- *"FTL in OA"* (`https://www.orionsarm.com/xcms.php?r=oa-faq&topic=FTL%20in%20OA`)
- *"Why are certain things excluded?"* (`https://www.orionsarm.com/xcms.php?r=oa-faq&topic=Why%20are%20certain%20things%20excluded?`)
- *"Why No Time Travel in OA"* (`https://www.orionsarm.com/page/240`) & *"Wormholes and Causality"* by Jim Wisniewski (`https://www.orionsarm.com/page/322`)
- *"Traversable Lorentzian Wormholes: An Overview"* by Adam Getchell (`orionsarm.com/fm_store/TraversableLorenzianWormholes-Overview.pdf`) & *"Wormholes - A Layman's Guide"* (`eg-article/48545a0f6352a`)
- *"Bremermann's Limit"* (`eg-article/4611947064514`), *"Bekenstein Bound"* (`eg-article/460c382e16353`), and *"Wormhole Bus"* (`eg-article/47003b750f81a`).

---

## 1. Complete Formal Inventory of `oa_canon.html`

The Canon page (`136` HTML lines) contains a boxed **Please Note** preamble plus **86 `<li>` items** across 13 sections:
- **Load-bearing physical, information-theoretic, and engineering axioms (`19` bullets + `Please Note`):** itemized verbatim below (`PN1–PN2`, `U1–U2`, `P1–P5`, `I1–I4`, `T1–T6`).
- **Scenario, sociological, historical, and narrative stipulations (`69` bullets):** *Point of View* (`2`), *Astronomy & Planetology* (`3`), *Biology & Exobiology* (`4`), *Xenosophonts* (`7`), *Mind, Consciousness & Toposophics* (`14`, where `M14` reinforces `PN2` by stating archailects do not vanish into *"nanoscopic space"*), *Epistemology* (`2`), *Timeline* (`13`), *Societies & Hierarchy* (`9`), *Paranormal & Mysticism* (`5`, `R1` bans sf psionics), *Common Knowledge* (`6`), and *Adventure & Storytelling* (`4`). None of those 69 scenario stipulations states a false mathematical theorem; all physical inconsistencies reside in the 19 core axioms and linked FAQs.

| ID | Verbatim Text in `oa_canon.html` | Formal Role & Verdict |
| :--- | :--- | :--- |
| **PN1** | *Wormholes:* points to Getchell's PDF and *Wormholes - A Layman's Guide* as superseding older material. | **Partially repairs** wormhole physics (adopts Visser chronology collapse), but collides with `oa_faq_ftl.html` and Roman-ring boosts (see §2.4). |
| **PN2** | *Picotech and Femtotech:* *"deleted from the setting... determined that these were not plausible in a 'hard science' setting."* | **Consistent** — and **directly contradicted by `I3`** on the very same page! |
| **U1** | *"The Earth and the known universe as it exists now (same laws of physics, biology, and the other sciences...) all apply to this setting."* | **Meta-axiom:** Imports standard GR, unitary QM, and statistical mechanics; rules out ad-hoc conservation exemptions. |
| **U2** | *"The Orion's Arm universe conforms to what is known and observed now. There are no big obvious nearby alien civilizations."* | Empirical boundary condition; consistent. |
| **P1** | *"Relativity holds."* | Imports Lorentz boost invariance $\mathrm{SO}^+(1,3)$ locally and ADM/Bondi 4-momentum conservation in asymptotically flat GR. |
| **P2** | *"Causality Holds."* | No closed causal curves (`Chronology_causality`). |
| **P3** | *"Faster-than-light (FTL) travel is impossible due to the existence of both Relativity and Causality."* | True theorem of `P1 + P2` (`FTLTrilemma.tachyonic_closed_loop`), **violated if `T5` permits unrestricted shortcut wormholes**. |
| **P4** | *"Laws of Thermodynamics hold (on the macro scale)."* | Imports 1st & 2nd laws ($\eta \le 1 - T_C/T_H$, Landauer erasure $\Delta Q \ge k_B T \ln 2$). *(Note: `oa_canon.html` has no separate "Quantum Mechanics holds" bullet; QM enters via `U1`.)* |
| **P5** | *"Exotic matter exists and - given transapient metric engineering - can be made stable."* | **Overstrong:** Casimir NEC violation exists in QFT, but unconditional stability against chronology-horizon vacuum polarization (`Hawking 1992`) contradicts `P1 + P2`! |
| **I1** | *"Reversible computing allows computation and computronium without excessive heat, though it doesn't do away with heat output altogether."* | **Physically accurate** (Bennett 1973; Fredkin & Toffoli 1982): logical reversibility eliminates per-gate Landauer erasure, leaving only finite-rate scatter/initialization heat. |
| **I2** | *"The Bekenstein Bound holds, but can be circumvented by expensive wormhole buses."* | **Physically false** ("circumvented"): wormhole throats obey the **Bousso covariant entropy bound** $S \le \frac{k_B A_{\mathrm{throat}}}{4\ell_{\mathrm{Pl}}^2}$, which is *stricter* per unit exotic mass-energy than Bekenstein's bound! |
| **I3** | *"Bremmerman's Limit holds only for nano and larger scales, and given advanced clarketech is bypassed"* | **Doubly false & internally contradictory:** (1) Margolus–Levitin / Bremermann depends on $E/\hbar$, with **zero length-scale cutoff**; (2) contradicts `PN2` (picotech ban) **and** OA's own *"Bremermann's Limit"* article! |
| **I4** | *"The Holographic Principle holds. All of the information contained in a volume of space can be represented by a theory which lives in the boundary of that region."* | **Needs Bousso light-sheet formulation** (spacelike volumes inside collapsing spheres or Wheeler bags of gold exceed outer area; Bousso's null light-sheets hold universally and **refute `I2`**). |
| **T1–T3** | Mature nanotech (`T1`), bionanotech (`T2`), dry/hylonanotech (`T3`) are viable. | Consistent with `U1, P4`. |
| **T4** | *"No device is 100% efficient."* | **False as a universal bound on reversible gates** (`I1` approaches $100\%$ adiabatic gate transfer as clock speed $\to 0$, and lossless superconducting persistent currents have $\eta = 1$); true as Carnot $\eta \le 1 - T_C/T_H < 1$ for cyclic heat engines at $T_C > 0$. |
| **T5** | *"Wormholes, space-time engineering, 'reactionless' drives, and so on are viable, but require archailect-level technology ('godtech') and intelligence to construct."* | **Collides with `P1, P2, P3`** unless wormholes are chronology-DAG restricted (`c\Delta t \ge \Delta x$ or zero-time-machine foliation) **and** "reactionless" drives have $M_{\mathrm{ADM,total}} = 0$ (Void Ships) or external flux! |
| **T6** | *"Megascale engineering projects of many sorts can be and have been achieved."* | Consistent inside `P1, P4, I4'`. |

---

## 2. Exact Proofs of the Five Canon Contradictions (`minimal_unsatisfiable_cores`)

Running [`src/canon_consistency.py`](../src/canon_consistency.py) extracts **8 minimal unsatisfiable cores** grouping into five exact physical clashes:

### 2.1 Clash 1: Wormhole Buses vs. Bekenstein & Bousso Holographic Bounds (`{I2, I4}`)

- **What `oa_canon.html` (`I2`) and `oa_wormhole_bus.html` claim:** Inside a megascale brain of radius $R$, Bekenstein's weakly gravitating bound $I \le \frac{2\pi E R}{\hbar c \ln 2}$ (`oa_bekenstein_bound.html`) limits state count; inserting *"communication-gauge Hayward wormholes"* (`oa_wormhole_bus.html`) supposedly *"circumvents"* (`I2`) / *"mitigates"* this bound.
- **Why this fails in general relativity + quantum information (`Bousso 1999`, *JHEP* 07, 004):**
  1. Bekenstein's $S \le \frac{2\pi k_B R E}{\hbar c}$ assumes **weak gravity and trivial spherical topology**. Puncturing a sphere of outer area $A_{\mathrm{out}} = 4\pi R^2$ with $K$ wormhole mouths of throat radii $r_1, \dots, r_K$ creates an interior manifold whose boundary is $S^2_{\mathrm{out}} \sqcup \bigsqcup_{j=1}^K S^2_{\mathrm{throat},j}$.
  2. By **Bousso's Covariant Entropy Bound**, the maximum information capacity (and maximum channel flux integrated along a null light-sheet through throat $j$) is bounded by **one quarter bit/nat per Planck area of the throat itself**:
     $$I_{\mathrm{throat},j} \le \frac{A_{\mathrm{throat},j}}{4 \ell_{\mathrm{Pl}}^2 \ln 2} = \frac{\pi r_j^2}{\ell_{\mathrm{Pl}}^2 \ln 2} \approx 1.735 \times 10^{70}\left(\frac{r_j}{1\text{ m}}\right)^2\text{ bits}.$$
  3. Meanwhile, holding open a traversable Morris–Thorne / Visser thin-shell throat of radius $r_j$ requires exotic negative energy of magnitude $|E_{\mathrm{exotic},j}| \sim \frac{c^4 r_j}{G}$ (`Getchell 2003` Eq. 19; Visser 1995: $E_{\mathrm{shell}} = -\frac{r_j c^4}{G}$ for a flat-exterior thin shell, or $|M_{\mathrm{mouth}}| = \frac{r_j c^2}{2G}$). Comparing information capacity per unit mass-energy invested at radius $R \gg r_j$:
     $$\frac{I_{\mathrm{throat},j}}{|E_{\mathrm{exotic},j}|} \sim \frac{r_j^2 / \ell_{\mathrm{Pl}}^2}{c^4 r_j / G} = \frac{r_j}{\hbar c} \ll \frac{R}{\hbar c} \sim \frac{I_{\mathrm{Bekenstein}}}{E}!$$
     **A sub-meter wormhole bus inside a light-minute megabrain gives $(r_j / R) \sim 10^{-11}$ TIMES LESS entropy/state capacity per Joule than ordinary Bekenstein matter!** Wormhole buses can reduce *signal latency* across a $R = 1\text{ light-minute}$ brain (provided they obey chronology protection, §2.4), **never** circumvent the holographic/Bekenstein entropy bound.

### 2.2 Clash 2: Bremermann's Limit Nano-Cutoff vs. Unitary QM & OA's Own Article (`{I3, P4}`, `{I3, PN2}`)

- **Why `I3` violates quantum mechanics (`U1`):** Under unitary Schrödinger evolution $i\hbar \partial_t |\psi\rangle = H|\psi\rangle$ with ground state $E_0 = 0$, the **Margolus–Levitin theorem** (1998, *Physica D* 120, 188) proves the minimum time to evolve to an orthogonal quantum state is $\tau_{\perp} \ge \frac{\pi \hbar}{2 \langle E \rangle}$, giving maximum gate/transition rate
  $$\nu_{\mathrm{ML}} = \frac{2 E}{\pi \hbar} = \frac{4 E}{h} \approx 5.4258 \times 10^{47}\text{ ops}\,\text{s}^{-1}\,\text{g}^{-1},$$
  (four times Bremermann's 1962 heuristic $\frac{m c^2}{h} = 1.3564 \times 10^{47}\text{ Hz/g}$). **Neither Planck's constant $h$, $c$, nor $E$ contains any spatial length scale $L$**—the proof lives purely in Hilbert space! Claiming it *"holds only for nano and larger scales"* is a category error.
- **Direct internal contradiction inside Orion's Arm:**
  1. On the **same page** (`oa_canon.html`), `PN2` deletes picotech and femtotech as unphysical, leaving no sub-nanometer substrate for `I3` to apply to.
  2. Worse, OA's own Encyclopedia Galactica article *"Bremermann's Limit"* (`eg-article/4611947064514`, Parisi & Bowers 2007) explicitly enforces Bremermann's limit **at the femtometer proton scale ($10^{-15}\text{ m}$, six orders of magnitude below nano!)**:
     > *"Bremermann's Limit represents the limits of physical computation, and the fundamental limit to how densely-packed and fast ultratech computronium nodes can be... This is the reason why there are no proton-sized Archailects... A proton masses on the order of E-24 grams. Thus even with the Bremermann Limit a proton-sized computronium node has a theoretical maximum processing density of E23 bps..."*

### 2.3 Clash 3: Reversible Computing vs. Universal Sub-100% Efficiency (`{I1, T4}`)

- **The collision:** `T4` (*"No device is 100% efficient"*) stated without qualification contradicts `I1` (reversible computing): Landauer's principle ($\Delta Q \ge k_B T \ln 2 = 2.87 \times 10^{-21}\text{ J/bit}$ at $300\text{ K}$) applies **solely to logically irreversible many-to-one bit erasure**, whereas bijective Fredkin/Toffoli ballistic or adiabatic gates have **zero fundamental thermodynamic lower bound on energy dissipation per logical operation** as switching time $\tau_{\mathrm{gate}} \to \infty$ ($\Delta Q_{\mathrm{gate}} \propto \tau_{\mathrm{gate}}^{-1} \to 0$).
- **Clean resolution (`T4'`):** Restrict `<100%` efficiency to cyclic heat engines converting heat at $T_H$ to work at $T_C > 0$ ($\eta \le 1 - T_C/T_H < 1$) and irreversible state erasure/measurement ($\Delta Q \ge k_B T \ln 2$ per erased bit).

### 2.4 Clash 4: Shortcut Wormholes vs. Relativity & Causality — Closing Wisniewski's Roman-Ring Gap (`{P1, P2, T5a}`, `{P1, P3, T5a}`, `{P1, P2, P5}`)

 across OA's wormhole documents, **three mutually inconsistent claims** coexist:
1. `oa_faq_ftl.html` writes: *"Because wormholes are not technically FTL travel they do not conflict with causality."* — **False:** As machine-checked in [`FTLTrilemma.lean`](../lean/NoReaction/FTLTrilemma.lean) (`tachyonic_closed_loop`), the antitelephone depends **exclusively** on exterior event coordinates $(\Delta t, \Delta x)$ with $0 < c\Delta t < \Delta x$, regardless of whether the signal traveled through flat space or a $1\text{ m}$ wormhole throat!
   - Specifically, reconstructing the omitted coordinates of `oa_faq_ftl.html`'s own Alice–Bob–Carol ansible story (`S'` moving at $+v$ from narrator $x=0$ toward Alice $x=L$): Narrator sends $A=(0,0) \to B=(0, L)$ (instantaneous in $S$); Alice hands to Carol at $B$; Carol sends $B \to C$ instantaneous in $S'$ ($t'_C = t'_B = -\gamma v L / c^2 \implies t_C = -v L / c^2 < 0$ at $x_C = 0$!). At $\beta = 3/5$ ($\gamma = 5/4$), $t_C = -0.6\,L/c$: **replacing both ansibles with wormhole pairs synchronized in $S$ and $S'$ respectively gives the EXACT same closed causal curve $A \to B \to C \to A$!**
   - *(Side audit on `oa_faq_ftl.html`)*: Its tachyon-radio refusal also misstates quantum mechanics, writing that imaginary mass violates *"Hermiticity"* of *"eigenstates"*—Hermiticity ($H = H^\dagger$) is a property of operators guaranteeing real eigenvalues, whereas $m^2 < 0$ signals spinodal vacuum instability (tachyon condensation) rather than non-Hermitian Hilbert states.
2. Jim Wisniewski's *"Wormholes and Causality"* (`page/322`) draws a Minkowski diagram showing a single spacelike wormhole $A \to H$ ($|\Delta x| > c|\Delta t|$) cannot return to $A$'s past via a subluminal path $H \to A$, concluding *"Wormhole A is allowed, because it does not violate causality"*, with Visser collapse occurring only when $A$ is moved inside $H$'s 45-degree light cone.
   - **The Roman-Ring Loophole (`Visser 1995`, Ch. 18; `Everett 1996`):** Wisniewski's test checks $N = 1$ wormhole! In a **Wormhole Nexus** with $N \ge 2$ wormholes (`A1 -> H1` at rest in $S$, `A2 -> H2` boosted in $S'$), **each individual wormhole remains strictly spacelike (outside its own partner's light cone, passing Wisniewski's single-link test!), yet the 2-link cycle $A_1 \to H_1 \to A_2 \to H_2 \to A_1$ forms a closed causal loop!**
   - Therefore, keeping `P2` (*Causality holds*) across the Wormhole Nexus requires Hawking/Visser vacuum-polarization backreaction (`Kay–Radzikowski–Wald 1997`) to monitor the **global multi-wormhole causal graph**, collapsing any link whose boost or gravitational redshift would close a cycle anywhere in the network (enforcing a global **directed acyclic chronology order**, breaking unrestricted boost symmetry `P1` for Nexus topology, and refuting unconditional exotic stability `P5`!).

### 2.5 Clash 5: External Magnetic Reactionless Drives vs. ADM Momentum Conservation (`{P1, T5b}`)

As proved in [`docs/void-mote-stress-energy.md`](void-mote-stress-energy.md) and machine-checked in `DriveClassifier.steady_cruise_classification`, `P1` (asymptotically flat general relativity) forbids a positive-ADM-mass ship ($M_{\mathrm{ship}} > 0$) coupled magnetically to $M_{\mathrm{ADM}} = 0$ void motes from cruising reactionlessly (`T5b`). Only an **encompassing Void Ship** whose exotic wall screens the ship's mass to $M_{\mathrm{ADM,total}} = 0$ (requiring $E_- \ge M_{\mathrm{ship}} c^2$, plus $-0.347\,M_\odot c^2$ per $50\text{ m}$ VDB pocket), or a Bondi negative-ADM-mass pair $(+M_{\mathrm{ship}}, -M_{\mathrm{ship}})$, or an open photon/mote-expelling reaction drive satisfies `P1`.

---

## 3. Minimal Consistent Replacement Axioms and Technology Dependency Map

Replacing only the five overstrong clauses (`P5 -> P5'`, `I2 -> I2'`, `I3 -> I3'`, `I4 -> I4'`, `T4 -> T4'`, `T5 -> T5'`) yields a **100% satisfiable** canon (`weakened_canon_satisfiable: true` in [`src/canon_consistency.py`](../src/canon_consistency.py)):

- **`P5'` (Quantum Exotic Stress with Chronology Backreaction):** Quantum fields permit negative energy densities violating pointwise NEC/WEC, but semiclassical vacuum polarization $\langle T_{\mu\nu}\rangle_{\mathrm{ren}}$ destabilizes any configuration approaching a chronology horizon.
- **`I2'` & `I4'` (Bousso Light-Sheet & Throat-Area Bound):** Entropy crossing any null light-sheet of area $A$ satisfies $S \le \frac{k_B A}{4 \ell_{\mathrm{Pl}}^2}$; a wormhole bus of throat radius $r_0$ reduces latency across large structures while carrying at most $\frac{\pi r_0^2}{\ell_{\mathrm{Pl}}^2 \ln 2}$ bits at exotic cost $|E| \sim \frac{r_0 c^4}{G}$.
- **`I3'` (Universal Quantum Speed Limit):** Unitary quantum mechanics enforces $\nu \le \frac{2E}{\pi\hbar}$ at **every** length scale; picotech and femtotech remain excluded (`PN2`).
- **`T4'` (Carnot & Landauer Bounds):** Cyclic heat engines obey $\eta \le 1 - T_C/T_H < 1$ and irreversible bit erasure dissipates $\Delta Q \ge k_B T \ln 2$, while logically reversible gates (`I1`) have no positive per-gate dissipation floor.
- **`T5'` (Chronology-DAG Wormholes & Zero-ADM Encompassing Warp):** Traversable wormholes exist only on networks free of multi-link Roman-ring closed causal curves ($c\Delta t \ge \Delta x$ or shared cosmic foliation enforced by Visser collapse); subluminal reactionless cruise requires total ADM gravitational screening $M_{\mathrm{ADM,total}} = 0$ (encompassing Void Ships), whereas external magnetic/gravitational drives must expel reaction mass/motes or radiate $\ge 300\text{ MW/N}$.

| Orion's Arm Technology | Required Axioms | Status Under Consistent Canon (`canon_consistency.py`) |
| :--- | :--- | :--- |
| **Nanotech, Bionano, Hylonano, Uploading, Toposophics** | `U1, P4, I1, T1–T3` | **Survives unchanged** |
| **Reversible Computronium & Matrioshka Brains** | `U1, P4, I1, I3', I4', T4'` | **Survives** (bounded by $\frac{2E}{\pi\hbar}$ ops/s, $k_B T \ln 2$ per erased bit, and Bousso area) |
| **Picotech, Femtotech, Proton-Sized Archailects** | `~PN2, I3` | **Excluded** (consistent with `PN2`, `M14`, and `oa_bremermann_limit.html`) |
| **Latency-Reducing Wormhole Buses (Area-Bounded)** | `P5', I2', I4', T5'` | **Survives** as a low-latency interconnect ($\le \frac{\pi r_0^2}{\ell_{\mathrm{Pl}}^2 \ln 2}$ bits/channel; **no** Bekenstein free lunch) |
| **Wormhole Nexus & God Web** | `P1, P2, P3, P5', T5'` | **Survives** iff global Roman-ring chronology protection prunes boosted/time-shifted cycles into a DAG |
| **Encompassing Subluminal Void Ships ($M_{\mathrm{ADM}} = 0$)** | `P1, P5', T5'` | **Survives** in classical GR at solar-mass exotic neck cost ($-0.35\,M_\odot$ per $50\text{ m}$ pocket; post-manufacture cargo $< 6.73 \times 10^{14}\text{ kg}$ at $1\text{ pm}$) |
| **External Magnetic Displacement / Halo Drive (Zero-Exhaust)** | `P1 + Unscreened_reactionless` | **Fails ADM boost conservation** unless motes carry net negative ADM mass $-M_{\mathrm{ship}}$ or are expelled as propellant |
| **Void-Mote Artificial Gravity & Zero-Tide Swarms** | `P1, P5', T5'` | **Survives** for positive-ADM-mass pockets ($\le \frac{1}{\sqrt{3}}\frac{G N m}{R_{\min}^2}$ zero-tide tractor bound; $\ge 4$ motes of $1\text{ pm}$ for $1g$ at $100\text{ m}$) |
| **Hawking's Knot & Kugelblitz Radiation Drive** | `U1, P1, P4` | **Survives** as open $P/c$ radiation plant/rocket (fixing the $2\pi$ $h$-vs-$\hbar$ typo in *Hawking's Knot* and $1{,}339\text{ t}$ SM 1-second mass) |
| **FTL Warp, Quantum Ansible, & Tachyon Radio** | `~P3` | **Excluded** (`FTLTrilemma.tachyonic_closed_loop` + no-communication theorem) |
