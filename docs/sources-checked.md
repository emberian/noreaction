# Primary Sources Checked

Every outside claim and equation in `sources/47-claude-orions-arm.md` is treated as unchecked until verified line-by-line against primary sources read in full. This file records which primary sources have been read in full and what they establish.

---

## 1. Orion's Arm Primary Encyclopedia Articles Read in Full

1. **Todd Drashner and Adam Getchell, with additions by Luke Campbell and Steve Bowers**, *"Reactionless Drives"*, Orion's Arm Encyclopedia Galactica (`https://www.orionsarm.com/eg-article/493f29cc472f0`, initially published 2007-01-19). Read in full from raw HTML prior to client-side `tex_math.js` substitution.
   - **Recovered equations dropped from Find 13**:
     1. Negative energy formula as printed in the article:
        ```text
        E = -1/12*v^2*(R/delta + delta/12)
        ```
        *"where v = warp bubble velocity, R = warp bubble radius, and delta = warp bubble thickness."*
     2. ESAA wall-thickness bound as printed in the article:
        ```text
        delta (less than)= 10^2(v/c)l A0
        ```
        *"where v = warp bubble velocity, l = Planck length, and A is the minimal lapse function in the ESAA metric."*
   - **Primary-source audit of those two equations**:
     - The first equation is copied from **Pfenning and Ford (1997)**, Eq. (28), which in geometric units ($G = c = 1$) reads
       $$E = -\frac{1}{12} v_b^2 \left(\frac{R^2}{\Delta} + \frac{\Delta}{12}\right), \qquad \text{or in SI units} \qquad E = -\frac{c^4}{12 G}\left(\frac{v_b}{c}\right)^2\left(\frac{R^2}{\Delta} + \frac{\Delta}{12}\right).$$
       The OA article dropped the exponent $2$ on $R^2$, rendering `R/delta + delta/12` dimensionally inhomogeneous (`[1] + [L]`), and omitted the $c^4/G \approx 1.210 \times 10^{44}\text{ N}$ gravitational stiffness factor.
     - The second equation is copied verbatim from **Loup, Waite, and Halerewicz (2001)**, Eq. (34):
       $$\Delta \le 10^2 \left(\frac{v}{c}\right) \ell_{\mathrm{Pl}} A_0.$$
       The OA gloss calls $A$ *"the minimal lapse function in the ESAA metric"*, inverting its role: in Loup et al. (Section 2, p. 3; Section 3, Eq. 33–34), $A = 1$ at the ship and at spatial infinity while $A_0 \gg 1$ is the **large** lapse engineered inside the bubble wall. Setting $A_0 < 1$ would shrink $\Delta$ below the Planck scale and *increase* $|E|$.
     - Furthermore, as proven in `docs/void-mote-stress-energy.md` and `src/void_mote.py`, Loup et al.'s Eq. (34) and $A_0^{-4}$ energy-reduction claim are themselves mathematically invalid in general relativity (confusing coordinate $T^{00}$ with Eulerian $T_{\mu\nu} n^\mu n^\nu = A^2 T^{00}$, dropping $\partial_i \partial_j A$ spatial stresses that violate the null and weak energy conditions even at $v_s = 0$, and applying flat-space geodesic quantum inequalities to worldlines with Planckian proper acceleration $a_i = \partial_i \ln A$).
   - **Other technical claims in the OA article verified against primary sources**:
     - Opening subluminal restriction (*"dynamical instability of the warp metric at speeds greater than light and a suspected high flux of Hawking radiation that would turn anything inside a faster-than-light void bubble into a plasma of fundamental particles"*): matches **Hiscock (1997)**, **Clark, Hiscock, and Larson (1999)**, and **Finazzi, Liberati, and Barceló (2009)**, who compute a Hawking thermal flux inside a superluminal bubble at $T_H = \hbar \kappa / (2\pi k_B) \gtrsim 10^{-2} T_{\mathrm{Pl}} \sim 10^{30}\text{ K}$ for QI-thin walls and exponential growth $\rho_{\mathrm{RSET}} \propto e^{+2\kappa t}$ on the front (white-hole) and Cauchy horizons on timescale $\kappa^{-1} \sim \Delta / c$.
     - MGMU report's CTC remark (*"while still maintaining a causally connected interaction region, at the cost of introducing Closed Timelike Curves within the warp metric"*): traces directly to **González-Díaz (2000)** (Ref. 7 of the OA article), who embeds the 1+1 superluminal Alcubierre interior into multiply connected 3D Misner space with internal CTCs to cancel Hiscock's Boulware-like horizon divergence, and to **Everett (1996)** for two-bubble CTCs.
     - Orientation claim (*"Due to warp metric configuration, Alcubierre nodes must always be perpendicular to the vessel and the direction of motion to achieve full thrust capability. Natario nodes must be parallel."*): does not come from Alcubierre (1994) or Natário (2002), where the bubble motion vector $\vec{v}_s$ defines the polar axis in both metrics; it appears to be an OA worldbuilding inference from the toroidal equatorial support ($\theta = \pi/2$, perpendicular to motion) of $\rho_{\mathrm{Alc}} \propto \sin^2\theta$ versus the polar compression/expansion ($\theta = 0, \pi$, parallel to motion) of $K_{rr} = -2 v_s f'(r)\cos\theta$ in Natário.
     - Momentum section (*"the momentum gained by the spacecraft with displacement, halo, and void drives is stored in the void bubbles... mass-energy and momentum are not globally conserved in GR (since it's impossible to unambiguously define their totals)"*): **false for asymptotically flat spacetimes**, where the ADM 4-momentum $P^\mu_{\mathrm{ADM}}$ at spatial infinity $i^0$ is unambiguously defined, coordinate-covariant under asymptotic Poincaré transformations, and strictly constant in time ($d P^\mu_{\mathrm{ADM}} / dt = 0$), while Bondi-Sachs 4-momentum $P^\mu_{\mathrm{Bondi}}(u)$ at $\mathcal{I}^+$ changes solely by outgoing radiation flux.

2. **Adam Getchell and Todd Drashner**, *"Void Bubble"* (`https://www.orionsarm.com/eg-article/4b53cbf383f6a`, 2010-01-17). Read in full.
3. **Adam Getchell, Todd Drashner, Mark McAmuk, and Chris Shaeffer**, *"Displacement Drive"* (`https://www.orionsarm.com/eg-article/493f257196523`, 2008-12-09). Read in full.
4. **Todd Drashner, Adam Getchell, Mark McAmuk, and Chris Shaeffer**, *"Halo Drive"* (`https://www.orionsarm.com/eg-article/493ea0a001290`, 2008-12-09). Read in full.
5. **Todd Drashner, Adam Getchell, Mark McAmuk, and Chris Shaeffer**, *"Void Ships"* (`https://www.orionsarm.com/eg-article/493e974094949`, 2008-12-09). Read in full.
6. **Marcel Lossi**, *"Void Swarms"* (`https://www.orionsarm.com/eg-article/4b76a3e624ba6`, 2010-02-13). Read in full.
7. **Todd Drashner**, *"Void Pocket"* (`https://www.orionsarm.com/eg-article/5624484e9ce65`, 2015-10-18). Read in full. Diagram caption explicitly adopts Van Den Broeck's four-region decomposition (Regions I, II, III, IV). States black-hole collapse limit of $1.49 \times 10^{15}\text{ kg}$ for a $1\text{ pm}$ ($10^{-12}\text{ m}$) radius bubble (note: Schwarzschild horizon radius $r_s = 2GM/c^2$ equals diameter $2R = 2\times 10^{-12}\text{ m}$ at $M = R c^2 / G = 1.3466 \times 10^{15}\text{ kg}$, and equals radius $R = 10^{-12}\text{ m}$ at $M = R c^2 / (2G) = 6.733 \times 10^{14}\text{ kg}$).
8. **Todd Drashner**, *"Void Factory"* (`https://www.orionsarm.com/eg-article/56a75bc63a599`, 2016-01-26). Read in full. Note discrepancy with Find 14's summary: the article states S4 void factories suffice *"for the creation of a Displacement drive core every few years"* (since one Displacement drive core comprises many individual void bubbles), while each S4 factory produces *"one to a few dozen void bubbles per day"* (and an S5 factory produces $1\text{ s}^{-1} = 31{,}536{,}000\text{ yr}^{-1}$).
9. **Orion's Arm Canon & FAQ Pages**, read in full from raw HTML:
   - *"Canon"* (`https://www.orionsarm.com/xcms.php?r=oa-page&page=gen_canon`).
   - *"FTL in OA"* (`https://www.orionsarm.com/xcms.php?r=oa-faq&topic=FTL%20in%20OA`).
   - *"Why are certain things excluded?"* (`https://www.orionsarm.com/xcms.php?r=oa-faq&topic=Why%20are%20certain%20things%20excluded?`).
10. **Orion's Arm Primary Forum Threads**, read in full across all pages:
   - `tid=2644` (*"Kugelblitz drive?"*, 2017-01-19 to 2017-01-20).
   - `tid=146` (*"Warp Field Mechanics 101 / Harold White's interferometer"*, 2013, 3 pages).
   - `tid=1075` (*"NASA tests 'impossible' thruster (Cannae / EmDrive)"*, 2014-08, 3 pages).
   - `tid=1493` (*"NASA Eagleworks EMDrive vacuum test"*, 2015-04 to 2015-05, 2 pages).
   - `tid=2513` (*"Peer-reviewed Eagleworks AIAA JPP paper"*, 2016-11).

---

## 2. Physics Research Papers Read in Full

All nineteen papers below were archived locally as `.pdf` and `.txt` pairs and read from line 1 to the end of the paper:

1. **Miguel Alcubierre (1994)**, *"The warp drive: hyper-fast travel within general relativity"*, *Class. Quantum Grav.* **11**, L73–L77 (`arXiv:gr-qc/0009013v1`). Read in full (10 pp.).
2. **Michael J. Pfenning and L. H. Ford (1997)**, *"The unphysical nature of 'Warp Drive'"*, *Class. Quantum Grav.* **14**, 1743–1751 (`arXiv:gr-qc/9702026v3`). Read in full (11 pp.).
3. **Chris Van Den Broeck (1999)**, *"A 'warp drive' with more reasonable total energy requirements"*, *Class. Quantum Grav.* **16**, 3973–3979 (`arXiv:gr-qc/9905084v5`). Read in full (9 pp.).
4. **Chad Clark, William A. Hiscock, and Shane L. Larson (1999)**, *"Null geodesics in the Alcubierre warp drive spacetime: the view from the bridge"*, *Class. Quantum Grav.* **16**, 3965–3972 (`arXiv:gr-qc/9907019v1`). Read in full (14 pp.).
5. **Pedro F. González-Díaz (2000)**, *"On the warp drive space-time"*, *Phys. Rev. D* **62**, 044005 (`arXiv:gr-qc/9907026v2`). Read in full (7 pp.).
6. **F. Loup, D. Waite, and E. Halerewicz, Jr. (2001)**, *"Reduced total energy requirements for a modified Alcubierre warp drive spacetime"*, `arXiv:gr-qc/0107097v2` *and* the copy hosted by Orion's Arm at `orionsarm.com/fm_store/Warp Drive_F-Loup.pdf` (verified identical text content up to PDF line-wrap spacing). Read in full (14 pp.).
7. **José Natário (2002)**, *"Warp drive with zero expansion"*, *Class. Quantum Grav.* **19**, 1157–1165 (`arXiv:gr-qc/0110086v3`). Read in full (9 pp.).
8. **Francisco S. N. Lobo and Matt Visser (2004)**, *"Fundamental limitations on 'warp drive' spacetimes"*, *Class. Quantum Grav.* **21**, 5871–5892 (`arXiv:gr-qc/0406083v2`). Read in full (18 pp.).
9. **Stefano Finazzi, Stefano Liberati, and Carlos Barceló (2009)**, *"Semiclassical instability of dynamical warp drives"*, *Phys. Rev. D* **79**, 124017 (`arXiv:0904.0141v2`). Read in full (16 pp.).
10. **Alexey Bobrick and Gianni Martire (2021)**, *"Introducing Physical Warp Drives"*, *Class. Quantum Grav.* **38**, 105009 (`arXiv:2102.06824v2`). Read in full (24 pp.). Note: Appendices A.1 and A.2 contain a mathematical error, treating the non-closed Pfaffian 1-forms $A(r_s)\,dt$ and $B(r_s)\,dx^i$ ($d(A\,dt) \ne 0$, $d(B\,dx^i) \ne 0$) as exact coordinate differentials and falsely concluding that the Loup and Van Den Broeck metrics are diffeomorphic to Alcubierre. Setting $v_s = 0$ immediately refutes this: Alcubierre at $v_s = 0$ is flat Minkowski space ($R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma} = 0$), whereas both Loup and Van Den Broeck have strictly positive 4D Kretschmann scalar $R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma} > 0$.
11. **Erik W. Lentz (2021)**, *"Breaking the Warp Barrier: Hyper-Fast Solitons in Einstein-Maxwell-Plasma Theory"*, *Class. Quantum Grav.* **38**, 075015 (`arXiv:2006.07125v2`). Read in full (14 pp.).
12. **Jessica Santiago, Sebastian Schuster, and Matt Visser (2022)**, *"Generic warp drives violate the null energy condition"*, *Phys. Rev. D* **105**, 064038 (`arXiv:2105.03079v2`). Read in full (45 pp.). Proves that every nontrivial localized shift-only warp drive ($N = 1, \gamma_{ij} = \delta_{ij}$, covering Alcubierre, Natário, and Lentz) violates NEC, WEC, SEC, and DEC, and explicitly notes in Appendix B that variable-lapse ($A \ne 1$) and conformally curved Van Den Broeck ($B \ne 1$) warp drives lie outside that theorem and require separate treatment — which we carry out directly for the void mote.
13. **Louis Crane and Shawn Westmoreland (2009)**, *"Are Black Hole Starships Possible?"*, `arXiv:0908.1803v1` (20 pp.). Read in full. Primary reference for artificial subatomic black hole ("kugelblitz") starships ($R_s \sim 0.9\text{–}6\text{ am}$, $M \sim 0.6\text{–}4\text{ Mt}$, gamma-ray laser creation, MacGibbon $f(T)$ power table, and open problem of feeding a sub-attometer Schwarzschild target).
14. **Jane H. MacGibbon, Bernard J. Carr, and Don N. Page (2008)**, *"Do Evaporating Black Holes Form Photospheres?"*, *Phys. Rev. D* **78**, 064043 (`arXiv:0709.2380v6`, 25 pp.). Read in full. Proves that outgoing Hawking quanta do not form a self-interacting QED/QCD Heckler photosphere due to radial exclusion cones, causal emission spacing $\Delta t_e \gg 1/(\gamma m_e)$, and off-shell formation lengths $d_{\mathrm{form}} \sim E/m_e^2$ and $E/\Lambda_{\mathrm{QCD}}^2$.
15. **T. N. Ukwatta, D. R. Stump, J. T. Linnemann, J. H. MacGibbon, S. S. Marinelli, T. Yapici, and K. Tollefson (2016)**, *"Primordial Black Holes: Observational Characteristics of The Final Evaporation"*, *Astropart. Phys.* **80**, 90–114 (`arXiv:1510.04372v3`, 71 pp.). Read in full. Establishes the post-LHC Standard Evaporation Model asymptotic rate $\alpha_{\mathrm{SM}} = 8.0 \times 10^{17}\text{ kg}^3\,\text{s}^{-1}$, yielding $M_{\mathrm{BH}}(\tau = 1\text{ s}) = (3\alpha_{\mathrm{SM}}\tau)^{1/3} = 1.34 \times 10^6\text{ kg}$ ($1{,}339\text{ tonnes}$, $5.87\times$ larger than Steve Bowers' $228\text{ tonne}$ naive Stefan–Boltzmann figure).
16. **Eduardo Guéron, Clóvis A. S. Maia, and George E. A. Matsas (2006)**, *"'Swimming' versus 'swinging' effects in spacetime"*, *Phys. Rev. D* **73**, 024020 (`arXiv:gr-qc/0510054v2`, 4 pp.). Read in full. Separates Wisdom's high-frequency general-relativistic geometric-phase "spacetime swimming" ($\Delta r \sim (GM/c^2 r_0)(l/r_0)^2 \Delta\alpha \Delta l$, vanishing in flat space $R^\mu{}_{\nu\rho\sigma} = 0$) from Newtonian tidal "swinging" ($\Delta r \propto GM l\Delta l / (r_0^4 \omega^2)$).
17. **Raissa F. P. Mendes and Eric Poisson (2017)**, *"Swimming in spacetime: the view from a Fermi observer"*, `arXiv:1707.08870v2` (12 pp.). Read in full. Computes the Fermi-normal-coordinate motion of Wisdom's cyclic tripod in de Sitter and Schwarzschild spacetimes, reconciles it with the Mathisson–Papapetrou–Dixon equations, and highlights in its introductory note how externally prescribed holonomic shape cycles without accounting for internal stress-energy can mimic spurious flat-space drift unless the relativistic center of energy is tracked.
18. **M. E. McCulloch (2016)**, *"Testing quantised inertia on the emdrive"*, *EPL* **118**, 34003 / `arXiv:1604.03449v1` (9 pp.). Read in full. Primary source for Quantised Inertia (MiHsC) applied to asymmetric microwave cavities ($F = -\frac{6 P Q L}{c}\left(\frac{1}{L+4w_s} - \frac{1}{L+4w_b}\right)$), explicitly resting on spatially varying photon inertial mass $\partial_x m \ne 0$ that breaks spatial translation invariance (momentum conservation) unless compensated by an unmodeled Rindler/cavity boundary reaction.
19. **Sachie Shiomi (2006)**, *"Acceleration disturbances due to local gravity gradients in ASTROD I"*, *Class. Quantum Grav.* **23**, S1–S12 (`arXiv:gr-qc/0510045v2`, 12 pp.). Read in full. Exact spherical-harmonic inner/outer gravitational multipole expansion ($q_{lm}, Q_{lm}$) for test-mass force and gravity-gradient stiffness coupling.
