# Wave-1 Review Steer (Claude Reviewer)

This file archives the Wave-1 adversarial review of `noreaction` (at commit `c7846f8`), recording what survived primary-source verification, what assumed the hard problems away, and the Wave-2 research program launched in response.

---

## 1. Verified Results Worth Keeping

1. **Bobrick & Martire (2021) Appendix A.1 Refutation (`docs/void-mote-stress-energy.md` §1.2):** Substituting $A(r_s)\,dt \mapsto d\bar{t}$ treats a non-closed 1-form ($d(A\,dt) \ne 0$ when $\nabla A \ne 0$) as exact; the static ESAA Kretschmann scalar $K|_{v_s=0} > 0$ proves Loup's metric is not diffeomorphic to Alcubierre ($K|_{v_s=0} = 0$).
2. **Find 13 Equation Recovery:** Both `tex_math.js` equations in OA's *"Reactionless Drives"* were recovered from raw HTML and checked against Pfenning–Ford (1997) Eq. 28 and Loup, Waite & Halerewicz (2001) Eq. 34, including the coordinate-$T^{00}$ ($A_0^{-4}$) vs. Eulerian-$\rho$ ($A_0^{-2}$) error.
3. **Kugelblitz Primary-Source Checks:** Reconciliation of Steve Bowers' `228.232 t` (`surface_SB`) vs. `1,338.866 t` (`Ukwatta & MacGibbon 2016` Standard Model emission) at $t_{\mathrm{left}} = 1\text{ s}$, the $2\pi$ ($h$-for-$\hbar$) slip in OA's *"Hawking's Knot"*, the linear delay ceiling $\lambda_u \tau < 1$, and the arithmetic of the Hawking shot-noise recoil estimate ($N = 2.28\times 10^{28}$, $\Delta p_{\mathrm{rms}} = 3.4\times 10^{-2}\text{ N}\cdot\text{s}$, $\Delta x_{\mathrm{rms}} = 4.2\times 10^{-11}\text{ m}$ over $214.7\,\mu\text{s}$ at $M_0 = 10^5\text{ kg}$).

---

## 2. Load-Bearing Criticisms Driving Wave 2

1. **Section 6.2 of `docs/void-mote-stress-energy.md` Is Itself Synge's G-Method:**
   - Writing an Alcubierre-form metric with prescribed $v_s(t)$, setting the exterior to exact Minkowski space $\eta_{\mu\nu}$ outside a compact sphere by fiat, and reading $T_{\mu\nu}$ off $G_{\mu\nu}$ forces $P_x^{\mathrm{ADM}}(t) \equiv 0$ **by boundary construction**, not dynamics.
   - Checking $\partial_t T^{\hat{0}\hat{\xi}} + \frac{1}{\rho}\partial_\rho(\rho T^{\hat{\xi}\hat{\rho}}_{\mathrm{accel}}) = 0$ (`src/void_mote.py:361-366`)merely verifies a component of the contracted Bianchi identity $\nabla_\mu G^{\mu\nu} \equiv 0$, which holds identically for every smooth metric.
   - **Real open problem:** Couple $g_{\mu\nu}$ to an explicit matter Lagrangian (phantom/non-minimal scalar or relativistic exotic fluid, building on `Clough, Dietrich & Khan 2024` and `Warp Factory` `Helmerich et al. 2024`), construct constraint-satisfying initial data at rest, evolve dynamically, and measure whether the bubble accelerates with quadrupole GW/Bondi recoil or fails to accelerate/collapses.
2. **Negative-Exterior-Mass Pocket + Hull as a Constructive Bondi Runaway Drive:**
   - Combining manufacture mass-screening (`docs/void-pocket-capacity.md` §2.1) with the $M_{\mathrm{ADM,total}} = 0$ necessity (`MomentumLedger.lean`) means OA's magnetically/tether-coupled drive is permitted by global conservation **if and only if** a Van Den Broeck pocket is manufactured with negative exterior ADM mass $M_{\mathrm{ADM,pocket}} = -M_{\mathrm{hull}}$.
   - **Real open problem:** Construct smooth time-symmetric initial data for a pocket overshooting to $M_{\mathrm{ADM}} = -M_{\mathrm{hull}} < 0$, prove profile-independent variational bounds on its exotic-energy cost, set up two-body `(pocket + hull)` initial data, evolve the runaway pair, and determine what physically limits it (cargo mismatch, GW jerk radiation, tidal/neck stability).
3. **First-Principles Black-Hole Feeding & Confinement Beyond the 20-Mile Pencil Beam:**
   - Replace geometric capture at $b_c = \frac{3\sqrt{3}}{2} R_s$ with **detailed-balance Page greybody absorption** ($\sigma_{\mathrm{abs}}(\omega)$), testing the mass-independent law for required feed hardness $E_{\mathrm{feed}} / (k_B T_H)$ across spins and matter de Broglie wavelengths.
   - Analyze passive electromagnetic trapping of a charged hole against Schwinger $e^+e^-$ discharge and Hawking charge emission, plus $4\pi$ converging isotropic feeds, across the full stochastic $(M, Q, \vec{x}, \vec{v})$ plant—reconciling `docs/kugelblitz-controller.md` and `HORSESHIT.md`.
4. **Continuum Field-Theory Ledger, Long-Range Decay Threshold, & Mutation Teeth in `lean/`:**
   - Lift `lean/` onto Mathlib (`v4.36.0`) so conservation and the center-of-energy theorem are derived from $\partial_\mu T^{\mu\nu} = 0$ with an explicit spatial decay threshold (showing where $O(r^{-4})$ Coulomb / Landau–Lifshitz tails make $\int |x|\,|T^{00}|\,d^3x$ diverge logarithmically and require parity/flux care).
   - Put actual 3D vector fields $\vec{g}$ and tidal tensors $E_{ij}$ over arbitrary radii $r_a \ge R_{\min}$ into the Lean type signature of the $\frac{1}{\sqrt{3}}$ tractor bound, and add kernel-checked mutation/counterexample teeth proving every key hypothesis is load-bearing.
   - Replace `src/canon_consistency.py`'s toy SAT loop with `PySAT` / MARCO MUS enumeration over the full canon dependency graph, strip precision theatre (`"exact"`, profile-dependent 50-digit numbers stated without profile-dependence caveats), and delete decorative sister-repo metaphors.
