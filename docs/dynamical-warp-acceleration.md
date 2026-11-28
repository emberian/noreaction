# Releasing interacting positive and negative scalar energy from rest

This experiment asks whether localized positive and negative energy can set a payload in motion and keep it localized. The payload is the positive scalar field. Its energy centroid, width and energy remaining in the central region distinguish translation from dispersion. The observable for the exterior is outgoing Weyl curvature, accompanied by signed matter flux. Units are $G=c=1$, with length measured in the initial transverse Gaussian width.

Clough, Dietrich and Khan initialized an Alcubierre geometry at nonzero speed and relaxed its stresses toward a stiff fluid. Their shock-avoiding slicing improved extraction during collapse. Fuchs et al. found that moving their prescribed shell center during acceleration would require negative density extending to infinity. Helmerich et al. studied the Eulerian currents and energy conditions of prescribed metrics. Here the two field profiles are freely specifiable **initial data**. Einstein and scalar equations determine every subsequent time slice. [Collapse, §§2–3](https://arxiv.org/abs/2406.02466) · [Constant-velocity shell, §5.3](https://arxiv.org/abs/2405.02709) · [Warp Factory, §3](https://arxiv.org/abs/2404.03095)

## Field equations and local well-posedness

With signature $(-+++)$, take

$$
S=\int d^4x\sqrt{-g}\left[\frac{R}{16\pi}
-\frac12(\nabla\phi)^2+\frac12(\nabla\chi)^2-V\right],
\qquad V=\lambda\phi^2\chi^2,\quad\lambda=80 .
$$

Both bare masses are zero so both sectors can carry flux through future null infinity. In a massive generalization the potential would contain $+m_\phi^2\phi^2/2-m_\chi^2\chi^2/2$. Those signs give $\omega^2=k^2+m^2$ for each field about the vacuum. The quartic coupling is translation invariant. Variation gives

$$
\Box\phi=V_\phi,\quad \Box\chi=-V_\chi,\qquad
T_{ab}=\phi_a\phi_b-\chi_a\chi_b-
g_{ab}\left[\tfrac12((\nabla\phi)^2-(\nabla\chi)^2)+V\right].
$$

Thus $\nabla_aT^a{}_b=(\Box\phi-V_\phi)\phi_b-(\Box\chi+V_\chi)\chi_b=0$ on the scalar equations. For null $k$, $T_{kk}=(k\cdot d\phi)^2-(k\cdot d\chi)^2$. At the origin of the positive-mass rest slice, $T_{nn}=-1.98\times10^{-4}$ and $T_{kk}=-4.81\times10^{-4}$ for $k=n+e_{\hat z}$. The action actually samples WEC and NEC violation.

Write $P_A=n^a\partial_a A$ and $\partial_0=\partial_t-\beta^i\partial_i$. The implemented equations are $\partial_0 A=\alpha P_A$ and

$$
\partial_0 P_A=\alpha(D^iD_i A+K P_A+f_A)+D^i\alpha D_i A,
\qquad(f_\phi,f_\chi)=(-V_\phi,+V_\chi).
$$

The principal scalar block on $(P_A,D_i A)$ has symmetrizer $\mathrm{diag}(1,\gamma^{ij})$, speeds $0,\pm1$ relative to the normal, and characteristic cone $g^{ab}\xi_a\xi_b=0$. This positive PDE norm coexists with an indefinite gravitational energy source. In a first-order or pseudo-differential reduction, first metric derivatives in the scalar equations and first scalar derivatives in the Einstein sources are lower order. The coupled principal symbol therefore inherits the scalar wave blocks and the gauge-dependent BSSN block. For the advected Gamma driver used here, the flat scalar lapse and longitudinal shift speeds are $\sqrt2$ and 1, respectively. Strong hyperbolicity persists in the open neighborhood with positive lapse, positive spatial metric and separated lapse/longitudinal-shift speeds, $\alpha^2 f W^2\ne1$, where $W=(\det\gamma)^{-1/6}$. This is a local Cauchy statement. The scalar symmetrizer alone would give no proof of a symmetric-hyperbolic formulation of the entire gauged system, global regularity, or stability of a quantum ghost vacuum. [Brown](https://arxiv.org/abs/0902.3652) · [Gundlach and Martín-García](https://arxiv.org/abs/gr-qc/0604035)

## Solving the constraints

Choose $\gamma_{ij}=\psi^4\delta_{ij}$, maximal slicing initially, $K^{ij}=\psi^{-10}\tilde A^{ij}$, and specify densitized scalar momenta $p=\psi^6P_\phi, q=\psi^6P_\chi$. Then

$$
\partial_j\tilde A^{ij}=8\pi J^i,\quad J_i=-p\,\partial_i\phi+q\,\partial_i\chi,
$$
$$
\Delta\psi+\pi\psi(|\partial\phi|^2-|\partial\chi|^2)
+2\pi\psi^5 V+
\psi^{-7}\left[\pi(p^2-q^2)+\tfrac18\tilde A_{ij}\tilde A^{ij}\right]=0 .
$$

In particular $J_i=\sqrt\gamma\,S_i$. Its integral gives the asymptotic ADM momentum for these conformally flat maximal data. This distinguishes a zero asymptotic charge from a coordinate-volume cancellation with the wrong conformal weight.

**Time-symmetric releases.** Set $p=q=\tilde A=0$. With $s=\sqrt{x^2+y^2}$, take

$$
\phi=.055\exp[-(s^2+(z/1.35)^2)/2],\quad
\chi=b\exp[-((s/1.1)^2+((z-1.2)/.85)^2)/2].
$$

The momentum constraint and ADM momentum vanish identically. For screening, Brent's method varies $b$ through the nonlinear metric solve. A Gauss–Legendre transform resolves latitude at every radial Chebyshev point. Each multipole of $u=\psi-1$ solves the radial Poisson equation with regular origin and $r u_\ell'+(\ell+1)u_\ell=0$ at $r=15$. Outside this sphere each multipole continues to infinity. The omitted Gaussian source tails there are exponentially small. The source is iterated with its full nonlinear powers of $\psi$. The mass checks use $2r u_0(r)$ in the exterior and $M=-\int\Delta\psi\,d^3x/(2\pi)$ from spectral integration of the source.

**Momentum pulse.** Write $e=\exp(-r^2/2),\ A=.055,\ b=.036,\ C=.002$. Specify

$$
\phi=Aze,\quad\chi=be,\quad
p=-Ce(4r^2-20/3)/(8\pi A),\quad
q=[Azp-(4/3)Cze/(8\pi)]/b .
$$

These primitive data give $8\pi J=C e^2[(4r^2-20/3)\hat z+(4/3)z\mathbf{x}]$, with negative axial current in the core and positive axial current in the annulus at $z=0$. The cancellation is over the three-dimensional volume. The current can have nonzero integral on an individual transverse plane. The Helmholtz split of $\Delta_L W=8\pi J$ has $\mathrm{div}\,W=-2Cze^2$, zero transverse vector potential and $\Delta W^z=C(4r^2-6)e^2$. The radial solver computes $W^z$ and differentiates it for $\tilde A=LW$. The exact decaying solution $W^z=Ce^2$ checks the result. The vector equation decouples from $\psi$ because the freely specified variables are $p,q$. Its square and both physical scalar momenta still enter the Hamiltonian solve. $P_z^{\rm ADM}=0$ follows from the rapidly decaying $LW$. The individual fields already carry current on this slice. All three cases start with lapse one, shift and shift driver zero.

| Initial slice | $b$ | Exterior mass | Source mass | $\int J_z d^3x$ |
|---|---:|---:|---:|---:|
| Positive | .036 | .00927579907635 | .00927579907634 | 0 |
| Screened | .0598596033011200 | $5.3\times10^{-19}$ | $-6.0\times10^{-16}$ | 0 |
| Pulse | .036 | .00500462817274 | .00500462817273 | $4.9\times10^{-19}$ |

The $93\times36$ radial/angular fixed-point changes are at most $4.5\times10^{-16}$. The largest absolute residuals of the derivative collocation equations multiplied by $r^2$ are $2.3\times10^{-13}$ or smaller. Differentiating the numerical York solution gives maximum absolute error $1.2\times10^{-16}$. Holding the tuned amplitude fixed on a $117\times48$ solve gives $M_{\rm ADM}=-5.0\times10^{-16}$. Sampling these spectral data on the evolution mesh introduces ordinary finite-difference truncation error. [Initial-data refinements and subsystem forces](data/dynamical-warp/initial-refinement.json)

## Evolution and instruments

### What starts the motion

The initial slice already predicts the first acceleration of the positive-energy centroid. At time symmetry, $\dot z_+=0$, $\dot\gamma_{ij}=0$, $\dot\beta^i=0$ and $\dot P_\phi=D^2\phi-V_\phi$. Differentiate $\int\sqrt\gamma\,(z-z_+)e_+\,d^3x$ twice and integrate the spatial derivative of $\dot P_\phi$ by parts. The result is

$$
E_+\ddot z_+=\int\sqrt\gamma\left\{
 -\dot P_\phi D^z\phi
 +(z-z_+)\left[-\dot P_\phi V_\phi+\dot K^{ij}\phi_i\phi_j-\dot K e_+\right]\right\}d^3x .
$$

The first term transports field energy. The terms multiplied by $z-z_+$ change the distribution of energy through the coupling and the evolving volume and inverse metric. The initial Einstein equations give $\dot K_{ij}=R_{ij}-8\pi(\phi_i\phi_j-\chi_i\chi_j+\gamma_{ij}V)$ and $\dot K=-8\pi V$. Independent quadrature gives the following accelerations in the initial asymptotically inertial chart.

| Release | Transport | Redistribution | $\ddot z_+(0)$ |
|---|---:|---:|---:|
| Positive | −.0258933 | +.0796000 | +.0537067 |
| Screened | −.0714849 | +.2460088 | +.174524 |

The early shift of the centroid toward the phantom lobe thus coexists with **negative** initial momentum transfer to the positive field. For its free stress tensor the integrated balance is $\dot P_{\phi z}=\int\sqrt\gamma[V_\phi\partial_z\phi+\tfrac12T_\phi^{ab}\partial_z g_{ab}]\,d^3x$. The two contributions are $-3.739\times10^{-4}$ and $+6.52\times10^{-6}$ in the positive-mass release, $-1.014\times10^{-3}$ and $+1.80\times10^{-5}$ in the screened release. The interaction is an internal force, present before the radiation burst reaches the detector. [Initial-slice centroid calculation](../src/warp_nr/release.py)

The positive-mass exterior has a Coulomb monopole on the initial slice. Screening removes that monopole while leaving a dipole coefficient $-0.00888290$ in $\psi=1+\sum c_\ell P_\ell(\cos\theta)/r^{\ell+1}$. Its tidal field is already nonzero. The Gaussian matter profiles have exponentially small tails at all radii. Under isolated asymptotically flat evolution, ADM momentum at spatial infinity retains its initial value. A sphere crossed by outgoing waves can gain or lose enclosed momentum. The Bondi charge tracks the latter balance in the null limit.

### Coupled time evolution

The code generator takes the Cartesian NRPy 2.2026.10 BSSN equations, adds the ADM projections $\rho,j_i,S_{ij}$ of both scalars and emits common-subexpression-eliminated C. All tensor components needed by twist-free axisymmetry are retained. At $y=0,x=s>0$, rotational covariance fixes $\partial_y F=JF/s$ and $\partial_y^2 F=\partial_s F/s+J^2F/s^2$, where $J$ acts on **every tensor index**. This retains the off-plane curvature of a 3+1 solution. Cell centers avoid $s=0$, and a half-turn fills the three axis ghosts with exact tensor parity. Spatial derivatives in the meridian are fourth-order centered, time stepping is coupled RK4, and sixth-derivative Kreiss–Oliger dissipation has coefficient .12. The outer three cells implement outgoing $1/r$ Sommerfeld conditions. Each full step projects the conformal metric determinant and trace of conformal extrinsic curvature.

The baseline lapse satisfies $\partial_0\alpha=-(\alpha^2+1)K$. Both slicings use $\partial_0\beta^i=3B^i/4, \partial_0 B^i=\partial_0\tilde\Gamma^i-B^i$. A matched run uses $\partial_0\alpha=-2\alpha K$. At $\alpha=1$ the speeds match, and the two lapse coefficients differ by $(\alpha-1)^2$. Grids span $0<s<L,\ -L<z<L$, with $L=32$ and $128\times256, 160\times320, 200\times400$ points. The wider positive-mass run uses $L=48$, $240\times480$ cells and the medium spacing $h=.2$. Each diagnostic time is an exact step endpoint.

The free sector energies are $e_+=(P_\phi^2+|D\phi|^2)/2$ and $|e_-|=(P_\chi^2+|D\chi|^2)/2$. Their full-grid proper-volume centroids weight $z$ by those densities. The interaction $V$ has its own column. The radius-three energy fractions count both normal derivatives and spatial gradients. We sample $\theta=-K$ on the first cell off-axis one unit to either side of $z_+$. The grid-wide shift extrema and both expansion samples describe the chosen slicing. We compute $\mathcal H$ from the spatial Ricci tensor of the differentiated metric, independently of the evolved conformal connection, and $\mathcal M^i$ from the NRPy momentum constraint with its scalar source.

At each coordinate sphere we integrate $(-g)T^{i0}\hat r_i$ and $(-g)T^{iz}\hat r_i$ with coordinate area $R^2d\Omega$. These are the matter contributions to the same finite-sphere four-momentum used below. Their large-radius limits give the signed scalar radiation fluxes. The curvature tetrad uses the outward **metric** normal $e_r$, the normalized polar tangent and normalized azimuthal tangent. With $k=(n-e_r)/\sqrt2$, our curvature convention is $\Psi_4=C(k,\bar m,k,\bar m)$. The electric projection includes $[{}^{(3)}R_{ij}+KK_{ij}-K_{ik}K^k{}_j-4\pi S_{ij}]^{\rm TF}$, and the magnetic projection uses the covariant curl of $K_{ij}$. An Einstein–Rosen cylindrical wave of amplitude $10^{-6}$ checks the electric and magnetic pieces separately. The maximum errors divided by amplitude are $1.62\times10^{-6}$ and $9.79\times10^{-7}$.

Six-point interpolation and 64-point Gauss–Legendre quadrature give the real $m=0$ spin-weight $-2$ modes. Reflection symmetry removes cross polarization. For $N=\int \Psi_4dt$, the finite-radius radiative estimates are

$$
(\dot E,\dot P^z)_{\rm GW}=\frac{R^2}{16\pi}\int (1,\cos\theta)|N|^2d\Omega .
$$

The angular integral includes all resolved modes. The isolated $2,3$ interference contribution is $2R^2N_{20}N_{30}/(16\pi\sqrt7)$. Higher adjacent multipoles can also carry $z$-momentum. Static exterior multipoles can contribute finite-radius Weyl curvature at the initial time. Radius scaling, retarded-time alignment and the integration constant matter when inferring news. [Multipolar flux formulas](https://arxiv.org/abs/0707.4654)

### Independent finite-sphere balance

The Landau–Lifshitz complex gives a separate time-dependent check on **both** energy and axial momentum, including the gravitational near field. In the asymptotically Cartesian chart let $H^{aibj}=(-g)(g^{ab}g^{ij}-g^{aj}g^{ib})$ with spacetime indices in the divergence. Then $16\pi\tau^{ab}=\partial_i\partial_jH^{aibj}$. The surface integrals of $\partial_j H^{0ibj}/(16\pi)$ give the enclosed charges. One integration by parts gives the enclosed total energy dipole $D_z=\int z\tau^{00}d^3x$. This avoids division by a signed energy that can cross zero. The normalized center when defined is $D_z/E_{\rm LL}$.

Independently, the worldtube routine differentiates the interpolated four-metric once. In $16\pi(-g)t_{\rm LL}^{ab}=\partial_i\partial_j H^{aibj}-2(-g)G^{ab}$ all second metric derivatives cancel. Both terms can therefore be evaluated on the affine metric having the same value and first derivatives at each quadrature point. Adding $(-g)T^{ib}$ gives the full outward flux. The defect $P^b(t)-P^b(0)+\int_0^t\oint\tau^{ib}dS_i\,dt'$ tests Einstein evolution, interpolation and quadrature together. The finite-sphere LL gravitational flux contains near-field and gauge terms. The radiative flux above uses the independently measured Weyl field.

### Expansion, shift and the energy dipole

The fine-grid values at $t=2$ show three different responses in the same gauge. Here “ahead” is $z_++1$, toward the initial phantom lobe in the rest releases. The dipole is inside $R=8$.

| Release | $\min\beta^z$ | $\max\beta^z$ | $-K$ ahead | $-K$ behind | $D_z$ |
|---|---:|---:|---:|---:|---:|
| Positive | −.00453 | +.00612 | +.00208 | +.0126 | −.00647 |
| Screened | −.0106 | +.0115 | −.00664 | +.0222 | −.0178 |
| Pulse | −.00794 | +.00933 | −.00291 | −.00237 | $5.0\times10^{-14}$ |

The screened release briefly has contraction ahead and expansion behind. A shift and this expansion pattern can coexist with a dispersing payload. A sign change in $K$ alone does not establish geodesic transport.

### Can this particular action hold a static payload?

There is an analytic obstruction for regular static end states in this model. Suppose the metric is static with positive lapse, the two real fields share the static symmetry and vanish at infinity, and the slice is complete with no interior boundary. The positive scalar equation becomes $D_i(\alpha D^i\phi)=2\alpha\lambda\phi\chi^2$. Multiply by $\phi$ and integrate. Decay eliminates the surface term, giving

$$
\int \alpha\big(|D\phi|^2+2\lambda\phi^2\chi^2\big)\sqrt\gamma\,d^3x=0 .
$$

Both terms are nonnegative, so $\phi=0$. The remaining equation $D_i(\alpha D^i\chi)=0$ then gives $\chi=0$ by the same integration. Even exact mass screening supplies no static localized pair of symmetry-inheriting scalar fields. Time-dependent bound states and different actions require their own analysis.

## Results, convergence, and momentum-ledger verdict

![Coupled Einstein–scalar evolution, Weyl waveforms, slicing check, and momentum balance](dynamical-warp-summary.png)

All eleven evolutions—the three $L=32$ resolutions ($128\times256$, $160\times320$, $200\times400$) across `Positive`, `Screened` ($M_{\mathrm{ADM}}=0$), and `Pulse` ($P_z^{\mathrm{ADM}}=0$) to $t=14.5$, the matched $1+\log$ gauge control (`Positive`, $160\times320$), and the wider $L=48$ domain (`Positive`, $240\times480$, $R\in\{6,8,10,12,14,16\}$ to $t=20.5$)—remain regular throughout, with positive lapse and conformal factor everywhere. [Time-series archive](data/dynamical-warp/series.csv.gz) · [Three-grid convergence](data/dynamical-warp/convergence.csv) · [Extrapolated Bondi table](data/dynamical-warp/bondi.csv)

### Three-grid self-convergence

With step ratio $160/128 = 200/160 = 1.25$, the RMS differences $\varepsilon_{12}=\mathrm{rms}(q_{128}-q_{160})$ and $\varepsilon_{23}=\mathrm{rms}(q_{160}-q_{200})$ over $t\in[0,14.5]$ give empirical self-convergence orders $\ln(\varepsilon_{12}/\varepsilon_{23})/\ln(1.25)$ consistent with the fourth-order spatial and RK4 discretization across all three setups and extraction radii ($R=6,8,10$). Representative $R=8$ self-convergence orders are:

| Setup | $\mathcal{H}_{\mathrm{rms}}$ | $\mathcal{M}_{\mathrm{rms}}$ | $\Psi_4^{20}$ | $\Psi_4^{30}$ | $z_+$ | $P_{\mathrm{LL}}$ | `balance_E` | `balance_P` | $\dot{E}_{\mathrm{GW}}$ | $\dot{P}_{\mathrm{GW}}^z$ | $\dot{P}_{\mathrm{mat}}^z$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Positive | 3.54 | 3.46 | 3.72 | 3.62 | 3.96 | 3.55 | 3.69 | 3.55 | 3.72 | 3.72 | 3.79 |
| Screened | 3.33 | 3.24 | 3.74 | 3.59 | 4.03 | 3.53 | 3.70 | 3.53 | 3.72 | 3.69 | 3.68 |
| Pulse | 3.44 | 3.37 | 3.51 | 3.60 | 4.26 | 3.53 | 3.43 | 3.57 | 3.54 | 3.61 | 3.89 |

At $R=8$ on the $200\times400$ grid, peak proper-volume constraint norms stay at or below $\max_t\mathcal{H}_{\mathrm{rms}} = 3.34\times10^{-5}$ (`Positive`), $6.60\times10^{-5}$ (`Screened`), and $5.60\times10^{-5}$ (`Pulse`), decaying to $\le 2.51\times10^{-6}$ by $t=14.5$ as the wave packets leave the sphere.

### Centroid displacement versus wave-packet dispersion

None of the three initial configurations produces a localized, coherently translating payload. Instead, internal coupling shifts the sector energy centroids while both massless scalar wave packets disperse at the light speed:

| Setup ($200\times400$) | Peak $+\Delta z_+$ ($t$) | $\Delta z_+(14.5)$ | $\Delta z_-(14.5)$ | $\sigma_+(0)\to\sigma_+(14.5)$ | `core_plus` ($t=0\to4\to14.5$) | `core_minus` ($t=0\to4\to14.5$) | $E_{\mathrm{int}}(0)\to E_{\mathrm{int}}(14.5)$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Positive | $+3.81\times10^{-3}$ ($0.625$) | $-0.21141$ | $-0.59084$ | $1.757\to14.494$ | $0.9837\to0.1015\to3.7\times10^{-11}$ | $0.9588\to0.2142\to1.1\times10^{-9}$ | $3.99\times10^{-4}\to2.53\times10^{-7}$ |
| Screened | $+1.19\times10^{-2}$ ($0.625$) | $-0.56690$ | $-0.58957$ | $1.757\to14.527$ | $0.9837\to0.1038\to1.1\times10^{-9}$ | $0.9588\to0.1999\to1.0\times10^{-9}$ | $1.08\times10^{-3}\to6.84\times10^{-7}$ |
| Pulse | $0$ ($0.0$) | $-1.35215$ | $-2.51401$ | $1.644\to14.483$ | $0.9905\to0.1573\to4.1\times10^{-10}$ | $0.9934\to0.1114\to1.1\times10^{-10}$ | $1.57\times10^{-4}\to8.37\times10^{-8}$ |

In the two time-symmetric releases, the positive initial second derivative $\ddot{z}_+(0)>0$ (driven by energy-redistribution terms in the overlap region) produces only a brief forward excursion peaking at $t=0.625$ ($\Delta z_+ = +3.81\times10^{-3}$ in `Positive`, $+1.19\times10^{-2}$ in `Screened`). Thereafter, the negative axial force $-\int\sqrt\gamma\,V_\phi\partial_z\phi\,d^3x < 0$ dominates transport and reverses $\Delta z_+$ toward $-z$, reaching $\Delta z_+ = -0.30841$ and $\Delta z_- = -0.85217$ by $t=20.5$ on the $L=48$ wide grid (`Positive`, $240\times480$, where $\sigma_+(20.5)=20.460$ and `core_plus` $=8.67\times10^{-13}$). Both centroids can shift toward $-z$ simultaneously without violating $P_z^{\mathrm{ADM}}=0$ because the phantom field carries negative energy density: a net backward shift of negative energy represents positive axial momentum, compensating the negative axial momentum of the backward-moving positive sector. Even in `Screened`, where $\theta=-K$ at $t=2$ briefly displays Alcubierre-like contraction ahead ($-0.00664$) and expansion behind ($+0.0222$), over $89\%$ of the positive sector's energy has exited $r<3$ by $t=4$ and all but $\sim10^{-9}$ has radiated out of the central core by $t=14.5$.

### Shock-avoiding versus $1+\log$ slicing in the wave zone

On the matched $160\times320$ `Positive` evolution, shock-avoiding slicing ($\partial_0\alpha=-(\alpha^2+1)K$) and Bona–Massó $1+\log$ slicing ($\partial_0\alpha=-2\alpha K$) remain in the weak-lapse-perturbation regime throughout dispersion, with $\max|\alpha-1| = 5.71\times10^{-3}$ at $R=6$, $4.31\times10^{-3}$ at $R=8$, and $3.47\times10^{-3}$ at $R=10$. Because $(\alpha-1)^2\lesssim 3.3\times10^{-5}$, no gauge shock forms and the extracted waveforms and fluxes are nearly indistinguishable:

- At $R=8$, $\max_t|\Delta\Psi_4^{20}|/\max_t|\Psi_4^{20}| = 9.34\times10^{-5}$ ($\max_t|\Delta\Psi_4^{20}|=8.81\times10^{-8}$) and $\max_t|\Delta\Psi_4^{30}|/\max_t|\Psi_4^{30}| = 4.47\times10^{-4}$ ($\max_t|\Delta\Psi_4^{30}|=8.22\times10^{-8}$).
- Constraint peaks match to four digits ($\max_t\mathcal{H}_{\mathrm{rms}} = 7.7901\times10^{-5}$ vs. $7.7903\times10^{-5}$; $\max_t\mathcal{M}_{\mathrm{rms}} = 4.3336\times10^{-5}$ vs. $4.3337\times10^{-5}$), final centroids agree to $4\times10^{-9}$ ($z_+(14.5)=-0.21209626$ vs. $-0.21209627$), and cumulative $R=8$ radiative momentum fluxes match to six figures (`gw_Pout` $=3.39351\times10^{-7}$ in both slicings; `mat_Pout` $=1.74930\times10^{-6}$ vs. $1.74923\times10^{-6}$).

### Finite-sphere ledger, Bondi radiation, and momentum verdict

Across every worldtube, the enclosed Landau–Lifshitz four-momentum and the independently interpolated first-derivative matter plus gravitational surface fluxes close to fourth-order truncation error. At $R=8$ on the $200\times400$ grid ($t=14.5$), the time-series RMS balance defects are $\mathrm{rms}(\mathrm{balance\_E}) = (4.11, 4.50, 5.48)\times10^{-5}$ and $\mathrm{rms}(\mathrm{balance\_P}) = (1.24, 3.62, 0.217)\times10^{-5}$ for `Positive`, `Screened`, and `Pulse` respectively. As the asymmetric scalar shells cross $R=8$ near $t\approx 8.4$, the earlier arrival of the $+z$-offset phantom lobe exports negative axial momentum first, producing a transient enclosed momentum peak $P_{\mathrm{LL}}(8.375)=+1.10\times10^{-3}$ (`Positive`) and $+3.05\times10^{-3}$ (`Screened`), while `Pulse` peaks at $P_{\mathrm{LL}}(8.50)=-1.43\times10^{-4}$. Once the trailing wave front exits $R=8$ by $t=14.5$, the interior returns to vacuum ($|P_{\mathrm{LL}}(14.5)|\le 4.39\times10^{-8}$) and the cumulative finite-sphere and Bondi-extrapolated ($u\in[-5,4]$, linear $1/R$ fit) radiation ledgers read:

| Setup | $R=8$ $P_{\mathrm{mat}}^{\mathrm{out}}$ | $R=8$ $P_{\mathrm{LL,grav}}^{\mathrm{out}}$ | $R=8$ $E_{\mathrm{mat}}^{\mathrm{out}}$ | $R=8$ $E_{\mathrm{GW}}^{\mathrm{out}}$ | $\mathscr{I}^+$ $E_{\mathrm{mat}}^{\mathrm{out}}$ | $\mathscr{I}^+$ $E_{\mathrm{GW}}^{\mathrm{out}}$ | $\mathscr{I}^+$ $P_{\mathrm{GW}}^{\mathrm{out}}$ ($\ell=2,3$ piece) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Positive | $+1.856\times10^{-6}$ | $-1.885\times10^{-6}$ | $+9.295\times10^{-3}$ | $+9.980\times10^{-6}$ | $+9.269\times10^{-3}$ | $+3.430\times10^{-6}$ | $-6.887\times10^{-8}$ ($-7.655\times10^{-8}$) |
| Screened | $+7.187\times10^{-6}$ | $-7.457\times10^{-6}$ | $-1.125\times10^{-5}$ | $+2.370\times10^{-5}$ | $-2.722\times10^{-5}$ | $+8.814\times10^{-6}$ | $-4.506\times10^{-7}$ ($-5.794\times10^{-7}$) |
| Pulse | $-3.794\times10^{-7}$ | $+2.243\times10^{-7}$ | $+5.003\times10^{-3}$ | $+1.315\times10^{-5}$ | $+4.984\times10^{-3}$ | $+4.706\times10^{-6}$ | $+7.877\times10^{-10}$ ($+9.509\times10^{-10}$) |

Three physical conclusions follow from the ledger:

1. **No reactionless propulsion from rest or zero-ADM-momentum data:** Total ADM momentum remains zero throughout all three evolutions. Every internal momentum transfer between $\phi$ and $\chi$ is balanced by opposite momentum carried in the dispersing signed scalar waves and gravitational radiation; once the radiation train clears $R=8$, enclosed momentum vanishes to $O(10^{-8})$ and cumulative $P_{\mathrm{mat}}^{\mathrm{out}} + P_{\mathrm{LL,grav}}^{\mathrm{out}}$ cancels to truncation error.
2. **Positive gravitational-wave energy forces negative net scalar energy flux when $M_{\mathrm{ADM}}=0$:** In `Screened`, outgoing Weyl waves carry strictly positive Bondi energy ($E_{\mathrm{GW}}^{\mathrm{out}} = +8.81\times10^{-6}$ on $u\in[-5,4]$; $+2.37\times10^{-5}$ at $R=8$), so energy conservation on a zero-ADM-mass spacetime forces the escaping phantom flux to outweigh the positive scalar flux ($E_{\mathrm{mat}}^{\mathrm{out}} < 0$ at every worldtube and in every $1/R$ extrapolation). In `Positive` and `Pulse`, dispersing scalar waves carry away $>99.6\%$ of $M_{\mathrm{ADM}}$, while gravitational waves radiate $3.43\times10^{-6}$ ($0.037\%\,M_{\mathrm{ADM}}$) and $4.71\times10^{-6}$ ($0.094\%\,M_{\mathrm{ADM}}$) respectively.
3. **Scalar radiation dominates gravitational-wave recoil by $10^1$–$10^3\times$:** Adjacent-multipole Weyl beaming (dominated by $\ell=2,3$ interference) carries $|P_{\mathrm{GW}}^{\mathrm{out}}| = 6.89\times10^{-8}$ (`Positive`, `10/12/14/16` fit), $4.51\times10^{-7}$ (`Screened`, `6/8/10` fit), and $7.88\times10^{-10}$ (`Pulse`, where odd-$\ell$ curvature is suppressed to $\mathrm{rms}(\Psi_4^{30})/\mathrm{rms}(\Psi_4^{20}) = 5.47\times10^{-3}$ at $R=8$). Replacing prescribed Alcubierre/Van Den Broeck trajectories with genuine Einstein–scalar Cauchy evolution from rest turns the bubble into a dispersing signed-radiation rocket that obeys standard Bondi and Landau–Lifshitz conservation at every radius.

## Reproduction

The local algebra check uses the Python standard library and writes no grid files.

```sh
python3 src/dynamical_warp.py smoke
```

For the complete campaign, export `REMOTE_HOST`, `REMOTE_DIR` (a dedicated absolute directory on the build host) and `REMOTE_PYTHON` (the absolute path to its interpreter). The remote environment needs NRPy 2.2026.10, NumPy, SymPy, SciPy, OpenMP GCC, and the memory-capped `swarm-build` wrapper. The client uses SSH, rsync, NumPy, SciPy and Matplotlib for the small diagnostic outputs. The runner generates and checks the kernels, evolves the nine resolution runs and the two controls, and writes the collected data, tables and figures to `RESULT_DIR`.

```sh
RESULT_DIR=warp-results bash src/warp_nr/campaign.sh
```

The individual `initial`, `build`, `verify` and `run` commands are also available on the compute host. For example, from the staged source directory, these commands repeat the fixed-amplitude refinement and one full evolution. Set `PYTHON` to the environment interpreter.

```sh
SWARM_MEM_MAX=24G ~/.local/bin/swarm-build env OPENBLAS_NUM_THREADS=1 \
  "$PYTHON" dynamical_warp.py initial --case screened --amplitude .059859603301120036 --radial 117 --angular 48
SWARM_MEM_MAX=24G ~/.local/bin/swarm-build "$PYTHON" dynamical_warp.py build
SWARM_MEM_MAX=24G ~/.local/bin/swarm-build env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 \
  "$PYTHON" dynamical_warp.py run --case screened --length 32 --nr 200 \
  --end 14.5 --radii 6 8 10 --output runs/screened-200-shock.csv
```

The published archive contains one row per time and extraction sphere. `E_minus_abs` is the magnitude of the free phantom energy. `core_plus` and `core_minus` are fractions of the respective sector energies. `dipole_LL` includes gravitational energy, while `matter_dipole` uses only proper matter energy inside the sphere. `mat_*dot` and `ll_grav_*dot` are the matter and gravitational pieces of the finite-sphere balance. `gw_*dot` is the separate radiation estimate. Adding both gravitational columns would double count. The `out` columns integrate from the initial time by the trapezoid rule. The normalized proper-volume RMS constraints use Cartesian components for the momentum residual. `psi20` through `psi80` contain unscaled curvature with dimension inverse length squared. The Bondi table uses radius-scaled modes and Simpson integration from its first retarded time.

```sh
python3 src/warp_nr/radiation.py tables docs/data/dynamical-warp/series.csv.gz warp-results
python3 src/warp_nr/radiation.py figure docs/data/dynamical-warp/series.csv.gz warp-results
```
