# Independent Audit: `noreaction` Void Mote Stress-Energy Analysis (Wave 1, Devin)

Audited files (read-only, at commit `5277933` / `b95b75c`):
- `src/void_mote.py`
- `docs/void-mote-stress-energy.md`
- `START.md`, `sources/47-claude-orions-arm.md` (Finds 13, 16)
- Primary papers: Alcubierre (1994), Pfenning & Ford (1997), Van Den Broeck (1999), Loup, Waite & Halerewicz (2001), Natário (2002), Lobo & Visser (2004), Santiago, Schuster & Visser (2022).

Independent verification method: re-derived every displayed formula by hand; re-ran the 50-digit VDB neck quadrature and the Natário/Alcubierre quintic integrals in a clean `mpmath`/`sympy` environment; and recomputed $G_{\hat{a}\hat{b}}$ for the accelerating Alcubierre wall by direct 4D Christoffel differentiation at a numerical point.

**Headline verdict:** Every equation checked against primary literature or fresh symbolic/numerical computation verified (`32π`, `16π`, `8π`, `5/42`, `5/14`, `25/84`, `15/2464`, `Δ/44`, `w_zero`, `w_throat`, `E_{II,±}`, `M_ADM = 0`, and `m(throat) = R_throat c²/2G`). Specific citation fixes and load-bearing theorem caveats follow.

---

## 1. Citation & Equation Fixes (Applied in `a7a5310`)

1. **ADM momentum prefactor (§6.1):** Standard Regge–Teitelboim/ADM momentum carries $\frac{c^3}{8\pi G}$, not $\frac{c^3}{16\pi G}$.
2. **Loup et al. equation numbers (§1.2):** Linear $v_s$ appears in Eqs. 14 and 36; Eqs. 38–39 restore $v_s^2$.
3. **Santiago–Schuster–Visser identity (§4):** Their integrated result is $\int(\rho+\mathrm{tr}\,p)\,d^3x = -\frac{1}{4\pi}\int K_{ij}K^{ij}\,d^3x < 0$ (strict integrated SEC failure on constant-$t$ slices), not $\int(\rho+\tfrac{1}{3}\mathrm{tr}\,p)\,d^3x = 0$.
4. **Dominant $7/10$ ratio (§5):** $E_{\mathrm{PF}} / E_{C^2} = 7/10$ holds on the leading $R^2/\Delta$ term; subleading $O(\Delta)$ terms have $\Delta/12$ vs. $\Delta/44$.
5. **Van Den Broeck (1999) misprint (§4):** VDB p. 4 claims peak negative density at $w = 0.349$ ($-4.9\times 10^2/\tilde{\Delta}^2$), where actually $\rho(0.349) \approx -1.6\times 10^{-14}/\tilde{\Delta}^2$; for $n=80, \tilde{R}=\tilde{\Delta}$, the true minimum is at $w = 0.5758$ with $-175.93\,c^4/(G\tilde{\Delta}^2)$.

---

## 2. Load-Bearing Hypotheses & Scope Limits on the Displacement Theorems (§6.2–6.3)

1. **Landau–Lifshitz coordinate gauge:** $\tau^{\mu\nu}$ and $\tau^{00} = \tau_+ - \tau_-$ require asymptotically Cartesian coordinates to identify $\int \tau^{00}\,d^3x = E_{\mathrm{ADM}}$.
2. **Vacuity at $E_{\mathrm{tot}} = 0$ (Crucial):** Theorem 1's bound $|D(t)|\,E_{\mathrm{tot}} \le 2R(E_{\mathrm{tot}} + E_-(0) + E_-(t))$ gives **no bound** when $M_{\mathrm{ADM}} = 0$—precisely the regime where Bondi negative/positive mass runaway pairs and gravitationally screened ships operate.
3. **Bounded-$E_-$ and fixed-$R$ hypotheses:** Steady cruise at $E_{\mathrm{tot}} > 0$ is ruled out only if support radius $R$ stays fixed and $E_-(t)$ cannot deepen linearly with displacement $D(t)$.
4. **Zero-radiation idealization:** Real accelerating systems radiate GWs/EM waves, softening "impossible" to "bounded by the $300\text{ MW/N}$ photon/GW rocket limit".
5. **Subluminal scope ($|v_s| < c$):** At $v_s \ge c$, $\partial_t$ becomes spacelike inside the wall and constant-$t$ ADM/Eulerian foliations change character.
