# Void Pocket Mass Capacity, Traversable Throat Flare-Out, and Nested Pocket Scaling

This document resolves **Find 16** in [`sources/47-claude-orions-arm.md`](../sources/47-claude-orions-arm.md), verified numerically by [`src/void_pocket.py`](../src/void_pocket.py) and [`src/void_mote.py`](../src/void_mote.py):

1. Audit Orion's Arm's *"Void Pocket"* (`https://www.orionsarm.com/eg-article/5624484e9ce65`) claim that a $1\text{ pm}$ ($10^{-12}\text{ m}$) radius exterior bubble enclosing a $50\text{ m}$ radius interior pocket collapses into a black hole above **$1.49 \times 10^{15}\text{ kg}$** (*"nearly seven times the mass of Halley's Comet"*).
2. Solve the general spherically symmetric Einstein Hamiltonian constraint across single and $K$-nested pockets, separating **initial-value screening at manufacture** from **post-manufacture cargo loading** (such as placing a *Void Ship* hull or cargo inside an existing pocket).
3. Determine whether concentric pocket nesting (`Void Ships`, `eg-article/493e974094949`) increases the external mass capacity before black-hole collapse.

---

## 1. Primary-Source Audit of the $1.49 \times 10^{15}\text{ kg}$ Limit

In *"Void Pocket"* (Drashner, published 2015-10-18), the text specifies:
- Exterior Region IV radius: **$R_{\mathrm{ext}} = 1\text{ pm} = 10^{-12}\text{ m}$** (explicitly labeled *"radius"*, not diameter).
- Interior Region I flat pocket radius: **$R_{\mathrm{int}} = 50\text{ m}$** (volume $\frac{4}{3}\pi R_{\mathrm{int}}^3 = 5.236 \times 10^5\text{ m}^3$).
- Claimed collapse mass: **$1.49 \times 10^{15}\text{ kg}$**.

Outside the outer exotic wall ($r \ge R_{\mathrm{ext}}$), stress-energy vanishes ($T_{\mu\nu} = 0$). By Birkhoff's theorem, any spherically symmetric vacuum exterior is isometric to the Schwarzschild metric of gravitational mass $M_{\mathrm{ADM}}$, whose event-horizon areal radius is $R_s = \frac{2 G M_{\mathrm{ADM}}}{c^2}$. Setting $R_s < R_{\mathrm{ext}}$ so the outer bubble wall sits strictly outside its own Schwarzschild horizon gives:

$$M_{\mathrm{crit}}(R_{\mathrm{ext}}) = \frac{c^2 R_{\mathrm{ext}}}{2 G} = 6.732955 \times 10^{14}\text{ kg} \approx 3.06\,M_{\mathrm{Halley}} \qquad (M_{\mathrm{Halley}} \approx 2.2 \times 10^{14}\text{ kg}).$$

| Quantity | Value ($\text{kg}$) | Ratio to True $R_{\mathrm{ext}} = 1\text{ pm}$ Horizon Limit | Diagnosis |
| :--- | :---: | :---: | :--- |
| **True $R_s = R_{\mathrm{ext}} = 1\text{ pm}$ limit** ($\frac{c^2 R_{\mathrm{ext}}}{2G}$) | **$6.732955 \times 10^{14}$** | $1.0000\times$ | Exact Birkhoff/Schwarzschild threshold (`3.06` Halley masses). |
| **Diameter-for-radius slip** ($R_s = 2 R_{\mathrm{ext}} = 2\text{ pm}$) | $1.346591 \times 10^{15}$ | $2.0000\times$ | Plugging bubble diameter $2\text{ pm}$ into $M = \frac{c^2 R_s}{2G}$. |
| **OA *"Void Pocket"* printed figure** | $1.49 \times 10^{15}$ | **$2.2130\times$** | Exceeds true $1\text{ pm}$ radius limit by $2.213\times$ (and exceeds even $R_s = 2\text{ pm}$ by $10.65\%$; corresponds to $R_s = 2.213\text{ pm}$). |
| **Interior $R_{\mathrm{int}} = 50\text{ m}$ compactness limit** ($\frac{c^2 R_{\mathrm{int}}}{2G}$) | $3.366477 \times 10^{28}$ | $5.000 \times 10^{13}\times$ | Upper bound on unscreened Region I mass before Region I itself forms an internal horizon ($\sim 17.7\,M_{\mathrm{Jup}}$). |

---

## 2. Exact Hamiltonian Constraint: Manufacture Screening vs. Traversability

Write the general static/time-symmetric ($K_{ij} = 0$) spherically symmetric metric in proper radial gauge $\ell \ge 0$ ($\ell = 0$ at the pocket center):

$$ds^2 = -A(\ell)^2 c^2 dt^2 + d\ell^2 + R(\ell)^2 (d\theta^2 + \sin^2\theta\,d\phi^2),$$

where $R(\ell)$ is the areal radius of coordinate 2-spheres. Let $C = \frac{c^2}{2G} = 6.732955 \times 10^{26}\text{ kg/m}$, $v(\ell) = R'(\ell) = \frac{dR}{d\ell}$, and $\mu(\ell) = \rho(\ell)/c^2$. The Misner–Sharp mass $m(\ell)$ and the Einstein $(0,0)$ Hamiltonian constraint are exact:

$$m(\ell) = C R(\ell)\big(1 - v(\ell)^2\big), \qquad m'(\ell) = 4\pi R(\ell)^2 v(\ell)\,\mu(\ell), \qquad 4\pi R(\ell)^2 \mu(\ell) = C\big(1 - v(\ell)^2 - 2 R(\ell) v'(\ell)\big).$$

### 2.1 Why `dm/dℓ` Can Screen Arbitrarily Large Interior Mass at Manufacture

Notice the factor $v(\ell) = R'(\ell)$ in $m'(\ell) = 4\pi R^2 R' \mu$:
- Inside **Region I** ($0 \le \ell \le \ell_{\mathrm{int}}$, $R$ growing from $0$ to $50\text{ m}$), $R'(\ell) > 0$, so positive cargo density $\mu > 0$ increases $m(\ell)$ up to $M_{\mathrm{in}} < C R_{\mathrm{int}} = 3.366 \times 10^{28}\text{ kg}$.
- Inside the **pocket funnel** (where $R(\ell)$ shrinks from $50\text{ m}$ down to a minimal throat $R_{\mathrm{throat}} \le 1\text{ pm}$), **$R'(\ell) < 0$**!
  - **Case A — Positive-density Wheeler "bag of gold" (`src/void_pocket.py`, `cap_layer`):** Even with **strictly positive energy density $\mu(\ell) \ge 0$ everywhere**, $R'(\ell) < 0$ makes $m'(\ell) = 4\pi R^2 R' \mu \le 0$, reducing $m(\ell)$ from $3.40 \times 10^{28}\text{ kg}$ at the $50.5\text{ m}$ equator all the way down to $M_{\mathrm{ADM}} = 3.366 \times 10^{14}\text{ kg}$ at the $R_{\mathrm{throat}} = 0.5\text{ pm}$ minimal sphere (`mass_ODE_max_relative_endpoint_error < 1e-14`)!
  - **Why Case A is NOT a traversable Void Pocket:** Along radial null rays $k^\mu = (1/A, \pm 1, 0, 0)$, the null expansions are $\theta_\pm = \pm \frac{2 R'(\ell)}{R(\ell)}$. At the minimal throat $R'(\ell_{\mathrm{throat}}) = 0$ ($R''(\ell_{\mathrm{throat}}) > 0$), $m(\ell_{\mathrm{throat}}) = C R_{\mathrm{throat}}$ holds identically, and summing the $(0,0)$ and $(\hat{\ell},\hat{\ell})$ static Einstein equations reads:
    $$\rho(\ell) + p_{\hat{\ell}}(\ell) = \frac{c^4}{4\pi G R(\ell)}\left[\frac{A'(\ell)}{A(\ell)} R'(\ell) - R''(\ell)\right].$$
    Evaluating at $R'(\ell_{\mathrm{throat}}) = 0$ gives the **Universal Traversable Throat Identity**:
    $$\text{If } A(\ell_{\mathrm{throat}}) > 0 \text{ (traversable, horizon-free throat):} \qquad \big(\rho + p_{\hat{\ell}}\big)\Big|_{\ell_{\mathrm{throat}}} = -\frac{c^4 R''(\ell_{\mathrm{throat}})}{4\pi G R_{\mathrm{throat}}} < 0!$$
    Case A specifies a spatial metric and density. The Schwarzschild vacuum continuation of its bridge has a bifurcation sphere at the throat. Choosing a positive static lapse there instead requires radial NEC violation.
  - **Case B — Traversable Van Den Broeck Pocket (`src/void_mote.py`):** Unit lapse across the throat gives a traversable static completion. The $n=80$ profile has $E_{\mathrm{II},-}/c^2=-6.901\times10^{29}$ kg for a 50 m pocket. The variational theorem gives the sharp cost over all profiles and constructs a negative exterior mass. At manufacture, adjusting the VDB neck profile $B(r)$ while enclosing $M_{\mathrm{in}} < 3.366 \times 10^{28}\text{ kg}$ inside Region I can tune $M_{\mathrm{ADM}} \in [0,\, C R_{\mathrm{ext}})$ to zero or any subcritical value—consistent with OA's *"Void Factory"* statement that $S:4/S:5$ fuel motes are **pre-loaded at creation** inside a multi-Earth binary strong-field factory. [Negative-mass pocket and drive](negative-mass-pocket-drive.md)

---

## 3. Post-Manufacture Cargo Loading and Nested Pockets (`Void Ships`)

Why, then, does OA's *"Void Pocket"* warn that loading more than $\sim 10^{15}\text{ kg}$ collapses a $1\text{ pm}$ pocket—and can **nesting** pockets inside pockets (`Void Ships`) evade that ceiling?

### 3.1 Dynamical Loading Theorem (ADM and Bondi Mass Conservation)

Suppose an empty or partially loaded traversable void pocket has **already been manufactured** in asymptotically flat space with fixed outer wall radius $R_{\mathrm{ext}} = 1\text{ pm}$ and initial exterior Schwarzschild mass $M_i \in [0,\, C R_{\mathrm{ext}})$ (e.g. $M_i = 0$ for a standard VDB pocket, or $M_i = 3.366 \times 10^{14}\text{ kg}$ in [`src/void_pocket.py`](../src/void_pocket.py)).

Now bring a spacecraft hull or cargo of energy-at-infinity $E_{\mathrm{cargo}}^\infty = M_{\mathrm{cargo}} c^2 > 0$ from $r \gg R_{\mathrm{ext}}$ and pass it across the $1\text{ pm}$ outer boundary into Region I (emitting $E_{\mathrm{rad}}^\infty \ge 0$ of electromagnetic/gravitational radiation to $\mathcal{I}^+$ during insertion, without injecting new negative-ADM-mass exotic matter from infinity):
1. On the complete isolated Cauchy foliation $\Sigma_t$ containing both pocket and cargo, **$E_{\mathrm{ADM}} = (M_i + M_{\mathrm{cargo}}) c^2$ is strictly constant**; at future null infinity $\mathcal{I}^+$, the settled final Bondi/Schwarzschild exterior mass is **exact**:
   $$M_f = M_i + M_{\mathrm{cargo}} - \frac{E_{\mathrm{rad}}^\infty}{c^2}.$$
2. Once the cargo is inside ($r < R_{\mathrm{ext}}$), the region $r \ge R_{\mathrm{ext}}$ is again spherically symmetric vacuum. By Birkhoff's theorem, if
   $$M_f = M_i + M_{\mathrm{cargo}} - \frac{E_{\mathrm{rad}}^\infty}{c^2} \ge \frac{c^2 R_{\mathrm{ext}}}{2 G} = 6.732955 \times 10^{14}\text{ kg},$$
   an **event horizon forms at $R_s = \frac{2 G M_f}{c^2} \ge R_{\mathrm{ext}}$ outside the entire void pocket**, cutting the pocket off from the external universe permanently!

### 3.2 Nested Pockets Multiply Volume, Not Post-Manufacture Mass Capacity

In [`src/void_pocket.py`](../src/void_pocket.py) (`--levels 3`), we explicitly construct $K = 3$ concentric pocket layers with outlet radii $R_{\mathrm{ext},1} = 0.25\text{ pm}$, $R_{\mathrm{ext},2} = 0.50\text{ pm}$, and $R_{\mathrm{ext},3} = 1.00\text{ pm}$, each opening into a $50\text{ m}$ interior pocket:
- **At manufacture (initial-value slice):** The 3-layer nested configuration encloses $4.094 \times 10^{29}\text{ kg}$ of total proper matter across the three transition caps while maintaining outer ADM mass $M_{\mathrm{ADM}} = 3.36648 \times 10^{14}\text{ kg} < 6.73295 \times 10^{14}\text{ kg}$ (and off-center disjoint child pockets inside a $50\text{ m}$ parent pocket multiply usable interior **volume** arbitrarily: $N_{\mathrm{child}} \times 5.24 \times 10^5\text{ m}^3$).
- **Under post-manufacture loading from outside:** Any cargo $M_{\mathrm{cargo}}$ brought in from the exterior universe crosses the outermost $R_{\mathrm{ext,outer}} = 1\text{ pm}$ boundary first, adding $+M_{\mathrm{cargo}} - E_{\mathrm{rad}}/c^2$ to the outermost Birkhoff mass $M_f$—and if passed deeper into an inner nested pocket of smaller outlet radius $R_{\mathrm{ext},j} < R_{\mathrm{ext,outer}}$, must **also** satisfy $m_j + \delta E_j/c^2 < \frac{c^2 R_{\mathrm{ext},j}}{2G}$ at every crossed inner throat! Thus concentric nesting **tightens** or leaves unchanged the external cargo limit $\frac{c^2 R_{\mathrm{ext,outer}}}{2G} = 6.733 \times 10^{14}\text{ kg}$; it never multiplies mass capacity.
