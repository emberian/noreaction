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
