# What a Schwarzschild hole absorbs, and what can move with it

A centered electromagnetic dipole deposits half its incoming power at $E=6.3681361591\,k_BT_H$. This result applies to every Schwarzschild mass. A $10^5$ kg hole has another scale that matters to a ship. Its hot Hawking spectrum gives an unpredictable three-dimensional displacement of **1.53 nm** during a 20-mile light round trip. Its Schwarzschild radius is $1.49\times10^{-22}$ m. A charge of a few elementary units can exchange momentum with an external field, but the field must supply the impulse on the available timescale.

The calculations below assume semiclassical fields, an isolated nonrotating hole, no incoming thermal bath and quasistationary emission. Feed energies and primary spectra refer to a distant observer. The mass controller takes **absorbed** power as its input. [Radial and charge solver](../src/kugelblitz_greybody.py) · [Delayed mass controller](kugelblitz-controller.md)

## 1. Absorption eigenchannels

Set $r_g=GM/c^2$, $t_g=GM/c^3$, $w=E t_g/\hbar$, $u=\mu_{\rm SI}c^2t_g/\hbar$. Use $r_g$ as the unit of length. The Schwarzschild equation becomes

$$
 [\partial_{r_*}^2+w^2-V]\phi=0,\qquad
 f=1-2/r,\quad r_*=r+2\ln(r/2-1).
$$

For integer spin $V=f[\ell(\ell+1)/r^2+2(1-s^2)/r^3]$. The scalar mass adds $fu^2$. For gravity this is the axial equation, with equal transmission in the polar channel. For massless Dirac fields the two scalar potentials are $W^2\pm\partial_{r_*}W$, $W=\kappa\sqrt f/r$, $|\kappa|=j+1/2$. The first-order intertwining map preserves transmission because $W$ vanishes at both ends. The electromagnetic Eq. 5 of Crispino et al. gives the equal polarization potentials. Their plotted differential scattering intensity is a different observable from power absorbed at the horizon. [Crispino, Dolan & Oliveira](https://arxiv.org/abs/0905.3339) · [Page](https://doi.org/10.1103/PhysRevD.13.198)

With $k=\sqrt{w^2-u^2}$, the numerical boundary conditions are unit ingoing amplitude at the future horizon and a sum of incoming and outgoing waves at large radius. For the scalar, $\Gamma=(p_+/k)/|A_{\rm in}|^2$ and $\mathcal R=|A_{\rm out}/A_{\rm in}|^2$. On Schwarzschild $p_+=w$. For charged fields below, $p_+=w-g/r_+$ with $g=q\alpha Z$ and particle charge $q$ in elementary units. The first-order massive Dirac system is

$$
 \partial_* P=-i(w-g/r)P+\sqrt f(\kappa/r+iu)S,\qquad
 \partial_* S=i(w-g/r)S+\sqrt f(\kappa/r-iu)P .
$$

Its inward current is $|P|^2-|S|^2$. The horizon state is $(1,0)$ and the two far eigenvectors have current $\pm1$. The unpolarized massive cross section averages the two signed-$\kappa$ transmissions for each $j$. Near the continuum threshold a plane-wave boundary at finite radius gives a large matching error. The phase with respect to $r$ is $kr+[(2w^2-u^2-wg)/k]\ln r$. The solver obtains the inverse-radius coefficients of both waves recursively, removes the ingoing carrier near the horizon and measures both fluxes independently. [Doran et al.](https://arxiv.org/abs/gr-qc/0503019) · [Dolan, Doran & Lasenby](https://arxiv.org/abs/gr-qc/0605031)

For $u=g=0$ only $s$, the angular channel and $w$ remain. Since $x=E/(k_BT_H)=8\pi w$, the transmission of each normalized partial wave is a universal function of $x$. For a single incoming spherical mode its transmission is exactly its absorption probability. The following entries are numerical roots for the lowest mode.

| Spin | Angular channel | $x_{50\%}$ | $x_{90\%}$ | $M^2 P_s$ per internal state |
|---|---|---:|---:|---:|
| 0 | $\ell=0$ | 3.0722962085 | 4.9343652359 | $7.43869\times10^{-5}$ |
| 1/2 | $j=1/2$ | 4.7492154538 | 6.5016735038 | $4.09165\times10^{-5}$ |
| 1 | $\ell=1$ | 6.3681361591 | 8.0377506531 | $1.68193\times10^{-5}$ |
| 2 | $\ell=2$ | 9.4804678078 | 11.0803733020 | $1.91837\times10^{-6}$ |

For a photon at half absorption $\lambda/R_s=8\pi^2/x=12.40$. The older choice $\lambda=R_s$ fixes a convenient geometric scale and substantially overstates the energy required by a centered dipole.

**Numerical checks.** At the eight crossings, order-20 far matching at 1.4 times the reference radius gave $|\Gamma+\mathcal R-1|\le5.1\times10^{-14}$. A second solver uses the regular horizon series in $y=\sqrt f$, local Taylor continuation with 176-bit Arb coefficient arithmetic, and a separate mpmath far series. It reproduces both probabilities at all eight crossings within $10^{-13}$ using the unrounded frequencies. For the spinor this also changes the radial equation to its scalar partner. These are convergence and flux checks. Neither controls the Taylor remainder by interval arithmetic. The flux residual can be larger near a massive threshold even when root and radius refinements agree to many digits.

The power column integrates $w\sum_j(2j+1)\Gamma_j/[2\pi(\exp(8\pi w)-(-1)^{2s})]$. For two states the spinor, photon and graviton coefficients are respectively $8.1833\times10^{-5}$, $3.3639\times10^{-5}$ and $3.8367\times10^{-6}$. Varying from 48 to 80 energy nodes, six to eight angular channels, and from 34 to 40 thermal units in the tail changes the power column by at most $2.3\times10^{-6}$ relatively. The same quadrature with weights $1$ and $w^2-u^2$ supplies the number and recoil moments. [Page, Tables I–II](https://doi.org/10.1103/PhysRevD.13.198)

The SI mass-loss coefficient is $(\hbar c^4/G^2)\sum_s n_s M^2P_s$. Counting 1 scalar, 90 fermionic states and 27 vector states gives $8.053\times10^{17}$ kg³/s in the neutral massless equations. Counting the three longitudinal weak modes as scalars gives $8.383\times10^{17}$ kg³/s. These free-field counts omit gravitons and stochastic charge corrections. Ukwatta et al. use slightly charge-dependent spinor weights and quote respectively $8.0$ and about $8.3\times10^{17}$ kg³/s. Their adopted SEM plateau and its threshold model remain available for reproducing the original controller. [Ukwatta et al., Eqs. 14–19](https://arxiv.org/abs/1510.04372)

### A finite aperture

Fix one incident helicity and normalize its angular spectrum $a(\mathbf n)$ to unit incoming flux on the direction sphere. For a centered hole expand it in orthonormal helicity harmonics $Y^s_{jm}$. Orthogonality at the horizon gives the exact result

$$
 \eta=\sum_{jm}\Gamma_j |\langle Y^s_{jm},a\rangle|^2 .
$$

If the support is a cap of half-angle $\theta$, put $h_\Omega=(1-\cos\theta)/2$. The positive absorption operator restricted to that cap has norm at most its trace. The helicity addition theorem gives $\sum_m|Y^s_{jm}(\mathbf n)|^2=(2j+1)/(4\pi)$ everywhere. Consequently

$$
 \eta\le\min\left\{\sup_j\Gamma_j,\ h_\Omega\sum_j(2j+1)\Gamma_j\right\}
 =\min\left\{\sup_j\Gamma_j,\ h_\Omega k^2\sigma_{\rm abs}/\pi\right\}.
$$

This holds for any pupil, phase or polarization mixture in neutral massless scattering. At high $w$, $\sigma_{\rm abs}\to27\pi$ in units of $r_g^2$. At small $\theta$ the trace is then $\sim(27/4)w^2\theta^2$. An efficiency of order one requires $x$ at least of order $1/\theta$. The geometric asymptote oscillates at finite frequency. The trace formula retains those oscillations. A literal electromagnetic $\ell=0$ spherical wave is unavailable.

Numerical aperture alone leaves infinitely many incident states. For a reproducible example take an axially symmetric helicity pupil with $J_z=s$ and amplitude $a(v)=\exp[-(1-v)/(1-\cos\theta)]$, $v=\cos\vartheta$, inside the cap. It is Gaussian in angle in the paraxial limit. Its projection uses $d^j_{ss}(\vartheta)=[(1+v)/2]^s P_{j-s}^{(0,2s)}(v)$. At the photon $x_{50\%}$ the following are captured power fractions. Going from 8 to 12 channels changes each entry by less than $1.1\times10^{-10}$.

| Half-angle | Photon | Massless spinor |
|---|---:|---:|
| 0.02 rad | 0.00013887 | 0.00016747 |
| 0.30 rad | 0.030435 | 0.037003 |
| Hemisphere | 0.43375 | 0.64383 |

For the first photon example the pupil-independent ceiling is about $0.0001503$. At large standoff $\theta\simeq R_{\rm aperture}/d$. The equivalent paraxial ray estimate is $D_a\gtrsim1.22\lambda d/b_c$ for the first Airy zero at $b_c$. The pupil integral defines the efficiency through the wave regime. A displaced source multiplies the angular amplitudes by a translation phase $\exp(i k\mathbf n\cdot\delta\mathbf x)$ in the far-field approximation. Coherent full-sphere feeding also loses its mode match when the hole moves.

### Massive particles and the wind

For $w\ll1$, write $A=4\pi r_+^2$, $\beta=k/w$ and $h=2\pi w(1+\beta^2)/\beta$ on Schwarzschild. The leading scalar cross section is $(A/\beta)h/(1-e^{-h})$. The unpolarized spinor result is one eighth as large at this order. For $2\pi u\ll\beta\ll1$ the scalar scales as $A/\beta$. At fixed small $u$ and $\beta\to0$ it scales as $2\pi A u/\beta^2$. At $u=0.001$ the solver gives scalar areas $518.92$, $316472$ and $1263529$ in $r_g^2$ for speeds $0.1,0.001,0.0005$. The corresponding spinor areas are $64.87$, $39560$ and $157945$. At high energy the unstable null orbit sets $b_c=3\sqrt3\,r_g$. At $w=6$, $u=0.1$ the scalar and spinor sums give respectively $0.9954$ and $1.0053$ times $27\pi r_g^2$. [Benone et al., addendum](https://arxiv.org/abs/1702.06591) · [Doran et al., Eq. 31](https://arxiv.org/abs/gr-qc/0503019)

Gravitational focusing improves the plane-wave **area**. A finite slow beam also has a large de Broglie wavelength. The relevant angular factors still contain $k^2\sigma$ and the captured mass rate needs the incident flux. In the very slow low-frequency limit $k^2\sigma_0/\pi\simeq32\pi u^3$ on Schwarzschild. For protons $u\simeq3.53\times10^{-7}(M/10^5\,{\rm kg})$. For a point Dirac particle this threshold overlap scales as $4\pi u^3$, whereas at the same small energy the photon sum scales as $(64/3)w^4$. Slow matter can therefore improve the small-aperture overlap relative to soft photons while still capturing a minute fraction. In the opposite semiclassical regime $u\gg1$, marginally bound timelike rays approach $r=4r_g$ with $b_{\rm crit}\simeq4r_g/\beta$. The number of accessible angular channels is set by $kb_{\rm crit}\simeq4u$, independently of speed in this limit. For an ion with mass number 200 at $10^{10}$ kg one would obtain $u\simeq7$ by treating it as a point particle. Its nuclear size exceeds this hole's $1.49\times10^{-17}$ m horizon radius. Nuclear structure, charge state, excitation and breakup affect what actually crosses the horizon.

There is no deterministic $\gamma_{\min}(M)$ for arriving at $3r_g$. In vacuum a neutral radial particle released from rest at infinity reaches that radius. In a prescribed dilute wind even the zero-collision outcome has probability $e^{-\tau_i}$ for any finite interaction depth. For an incident ion $i$, a local collision model gives $d\tau_i=\sum_a n_a(E,\Omega,r)\,\sigma_{ia}(s)\,v_{\rm rel}\,dt_{\rm local}\,dE\,d\Omega$ integrated along the path. Energy and angular redistribution require the differential kernels, including how stripped fragments are counted. Changing the isotope, launch angular momentum or required survival probability changes the answer at the same mass. The Thomson Eddington luminosity assumes a specified momentum-transfer opacity. MacGibbon et al. studied interactions **between outward primaries**. Their formation-length and causality result supplies neither an incoming-ion opacity nor an inevitable blowback threshold. [MacGibbon, Carr & Page](https://arxiv.org/abs/0709.2380)

## 2. Charge relaxation and single-sign feeding

Let $b=Ze/(M\sqrt{4\pi\epsilon_0 G})$, $r_\pm=1\pm\sqrt{1-b^2}$, $f=1-2/r+b^2/r^2$, and $T_*=(r_+-r_-)/(4\pi r_+^2)$. The exact horizon chemical potential in these units is $g/r_+$. For a particle of charge $+e$ the ratio to temperature approaches $4\pi\alpha Z=0.09170124 Z$ at small $|b|$. This fixes the thermal factor. The electric potential also changes the transmission.

For each freely propagating species and angular channel, the emitted number per $dt/t_g$ per $dw$ is

$$
 n_a(w,Z)=\frac{d_a}{2\pi}
 \frac{\sum_j(2j+1)\Gamma_{aj}(w,Z)}
 {\exp[(w-q_a\alpha Z/r_+)/T_*]-(-1)^{2s_a}},\qquad w>u_a .
$$

Here $d_a$ counts internal states with the stated charge. The massive scalar uses $V=f(u^2+L/r^2+f'/r)$, $L=\ell(\ell+1)$, and kinetic frequency $w-g/r$. In the bosonic band $u<w<g/r_+$ both numerator and denominator are negative. Fermion number transmission stays positive there. The zero-temperature limit of the same outgoing occupation includes spontaneous electric pair production in the open band. Adding an independent flat-space Schwinger volume rate to this integral would count the same channel twice. Kim & Page's Eq. 98 gives a turning-point action. Eqs. 100–101 describe vacuum persistence, which differs from a mean number current. Their Coulomb condition $|q\alpha Z|>\ell+1/2$ is mode dependent. In particular there is no discontinuous switch for all species at $|Z|=137$. [Kim & Page](https://arxiv.org/abs/gr-qc/0401057) · [Page on charged leptons](https://doi.org/10.1103/PhysRevD.16.2402)

**Charged vector field.** The electroweak vector has gyromagnetic ratio two. The solver includes the $-iq W_\mu^\dagger W_\nu F^{\mu\nu}$ term. There is one axial channel at $\ell\ge1$, two coupled polar channels at $\ell\ge1$, and one polar monopole. For $W_A=h\partial_A Y$, propagate $t=rW_t$, $X=r(D_rW_t-D_tW_r)$, $H=f(h'-W_r)$ and $U=rfW_r$ along with $h$. The Lorenz condition propagates $U$ without dividing by the local kinetic frequency at its zero. The conserved inward radial current is $\Im(t^*X-Lh^*H)$. Ingoing physical horizon columns have current $p_+$ and the Jost columns at infinity have magnitude $k$. If $A$ is the incoming amplitude matrix, the polar transmission sum is $(p_+/k)\operatorname{tr}[(A^{-1})^\dagger A^{-1}]$. At $w=0.2$, $u=0.1$, $g=0.5$, negligible metric charge, the polar monopole gives $\Gamma=-0.05199$, $\mathcal R=1.05199$. At $w=0.25$ and $g=0$, reducing $u$ from 0.01 to 0.003 brings the $\ell=1$ polar sum from 0.643345 to 0.643743, approaching the scalar plus transverse massless value 0.643783. [Wang, Sampaio & Herdeiro, Eqs. 1–5 and 16–19](https://arxiv.org/abs/1212.2197)

Write $R_a=\int n_a\,dw$, $J=\sum q_a R_a$, $B_Z=\sum q_a^2 R_a$, $N=\sum R_a$, $A=\sum\int w n_a\,dw$, $B=\sum\int (w^2-u_a^2)n_a\,dw$. The instantaneous unfed drift is $-J/t_g$. The linear relaxation time is $t_g/J'(0)$. Independent primary emission gives charge jump variance rate $B_Z/t_g$, hence the linear diffusion estimate $\langle Z^2\rangle=B_Z(0)/(2J'(0))$. A stationary jump calculation uses transitions $Z\mapsto Z-q_a$ at rate $R_a$. Independent quarks require the lattice $Z=n/3$, $n\in\mathbb Z$. An integer-only chain requires a prescription for correlated color-neutral emissions.

| $M$ (kg) | $T_H$ in energy units (GeV) | $J'(0)$ | $\tau_Q$ (s) | $\langle Z^2\rangle$ linear | $\langle Z^2\rangle$ jump chain |
|---:|---:|---:|---:|---:|---:|
| $10^5$ | $1.057\times10^5$ | $4.002\times10^{-4}$ | $6.19\times10^{-28}$ | 11.74 | 11.765 |
| $10^8$ | 105.7 | $3.811\times10^{-4}$ | $6.50\times10^{-25}$ | 11.67 | 11.70 |
| $10^9$ | 10.57 | $2.760\times10^{-4}$ | $8.98\times10^{-24}$ | 11.79 | 11.81 |
| $10^{10}$ | 1.057 | $2.551\times10^{-4}$ | $9.71\times10^{-23}$ | 11.77 | 11.80 |

The three finite-mass jump chains use nine rate knots on $|Z|\le22$ with less than $7\times10^{-10}$ probability in the outermost charge unit. The finite-mass calculations at 32 and 40 energy nodes, using five and seven angular channels respectively, agree at the precision shown for the relaxation times. The table uses free quarks, three active neutrino flavors including antiparticles, the three charged leptons, six quark flavors, photons, gluons, Higgs and the three physical polarizations of each massive weak boson. It uses the signs **before** each jump. In the hot limit the full lattice gives $\langle Z^2\rangle=11.765$ with the outermost unit of charge carrying $1.9\times10^{-13}$ probability at $|Z|\le26$. Reducing the window to 20 and the number of rate-interpolation knots from 15 to 9 gives 11.766. A hot lepton-only calculation gives RMS 3.44 elementary charges. Page's 1977 Table I gives 6.14 in its massless limit. A modern QED calculation also finds 3.44 and discusses the distinction between a fluctuating effective charge near the horizon and assigning that charge to the horizon itself. The multi-species extrapolation here assumes independent Abelian test fields. For independent stationary thermal modes with occupation $n$, integrated particle-count variance per mode contains $n(1+n)$ for bosons and $n(1-n)$ for fermions. The jump model uses the Poisson term $n$. A precision measurement of noise would also require these counting correlations. It omits color-charge correlations, fermion counting corrections, electroweak medium effects and fragmentation. [Vasquez et al.](https://arxiv.org/abs/2407.09724) · [Page](https://doi.org/10.1103/PhysRevD.16.2402)

For a steady **absorbed** one-sign unit-charge feed, power balance gives $I_{\rm cap}/e= P(Z)/E_{\rm feed}$, with a minus sign for electrons. For fixed feed energy put $w_f=E_{\rm feed}t_g/\hbar$ and $x=8\pi w_f$, using the Schwarzschild temperature at the chosen mass to label the beam. The drift in natural time units is $A(Z)/w_f-J(Z)$. All deterministic equilibria can be parameterized by $x(Z)=8\pi A(Z)/J(Z)$ for $J>0$. Negative-slope branches of this curve are attracting at fixed $x$ and positive-slope branches are repelling. Charge conjugation gives the negative-sign solutions. The actual mean of a noisy stationary distribution need not coincide with its deterministic drift zero.

| $Z$ | $J$ | $A$ | Required $x$ in hot limit |
|---:|---:|---:|---:|
| 4 | 0.001604 | 0.004412 | 69.14 |
| 32 | 0.01439 | 0.006302 | 11.01 |
| 150 | 0.2230 | 0.09499 | 10.71 |

A numerical root at $x=70$ gives $Z_{\rm ss}=3.9505$ on the low-charge branch. For example $x(Z)$ falls from 11.21 to 10.82 between $Z=31$ and 33, and rises from 10.54 to 10.87 between 145 and 155. Continuity already gives two drift zeros at the same $x=10.7$, one between 33 and 145 and another between 145 and 150. Consequently a quoted charge root requires a branch and an actuator model. The $Z=150$ row is a formal **absorbed-current** balance. Like-sign bosonic modes with energy below the chemical potential are superradiant. Even for fermions the available incoming states, transmission, and Pauli blocking limit the realizable current. At $10^5$ kg, $Z=4$ needs $6.47\times10^{27}$ captured elementary charges/s. It has $|b|=7.44\times10^{-14}$. The extremal scale is $|Z|_{\rm ext}=5.379\times10^8(M/{\rm kg})$. The weak-metric-charge samples include electric scattering at $|q\alpha Z|$ of order unity. At $Z=150$ the finite-mass calculation gives $J=0.212,0.158,0.141$ at $10^8,10^9,10^{10}$ kg respectively. Divide by $t_g$ for the emitted elementary charges per second. Near zero the same masses have the linear slopes tabulated above. Extending a finite angular sum toward extremality requires changing the cutoffs and checking quasistationarity.

## 3. Recoil, sensing and confinement

For the independent-emission model, the SI number rate, power and **three-axis** momentum variance rate are
$$
 \dot N=N/t_g,\qquad P=\hbar A/t_g^2,\qquad
 D=\frac{d\langle|\Delta\mathbf p|^2\rangle}{dt}
   =\frac{\hbar^2 B}{c^2t_g^3}.
$$
The per-axis rate is $D/3$. For an unconfined hole at constant mass with perfectly known initial position and velocity, integrating the white acceleration noise twice gives
$$
 \langle|\delta\mathbf x(\tau)|^2\rangle=\frac{D\tau^3}{3M^2}.
$$
This is a conditional prediction error over the interval with no fresh information or local forces. A real beam adds its own momentum noise. Feeding and unfed evaporation require keeping track of mass changes when they are substantial within $\tau$.

At $M=10^5$ kg the neutral hot free-field model gives $\dot N=1.061\times10^{29}$/s, $P=7.534\times10^{24}$ W and $D=7.078\times10^3$ kg² m²/s³. During $\tau=214.73\,\mu$s the momentum RMS is $1.23$ kg m/s and the displacement RMS is $1.53$ nm, or $3.96\times10^{12}b_c$. Using the original monoenergetic $4k_BT_H$ estimate and the SEM plateau gives 1.34 nm. In particular $423$ TeV is $6.78\times10^{-5}$ J. The earlier 42 pm result used a momentum per quantum too small by $10^3$ and a count rate too large by $10^3$.

**Beacon localization.** Consider an unresolved stationary point with isotropic independent emissions, a complete spherical detector of radius $d$, and uniform detection probability $f_d$. If a hit supplies only its wall coordinate $d\mathbf n$, solid-angle projection gives the density per unit wall solid angle
$$
 p(\mathbf n|\mathbf x)=\frac{d^2(d-\mathbf n\cdot\mathbf x)}
 {4\pi|d\mathbf n-\mathbf x|^3}.
$$
The score at the center is $2\mathbf n/d$, so an expected $K=f_d\dot N\Delta t$ detections give Fisher matrix $4K\mathbf I/(3d^2)$. The one-axis Cramér–Rao floor is $\sqrt3 d/(2\sqrt K)$. At 20 miles with $\Delta t=2d/c$ and perfect counting it is **5.84 nm**. If each detected track also supplies a direction with independent small-angle Gaussian error $\sigma_\theta$ per transverse component, its additional Fisher matrix is $2K\mathbf I/(3d^2\sigma_\theta^2)$. Reaching a nominal 1 pm floor in that interval would require $\sigma_\theta\lesssim1.21\times10^{-4}\sqrt{f_d}$ rad under this ideal likelihood. Infinite directional precision on a true point gives intersecting rays. Finite angular resolution, coverage, timing, particle species and correlated jet secondaries determine the actual information. A detector observing motion estimates a retarded trajectory. It still cannot observe an emission kick that occurs after its last accessible light cone.

**Electromagnetic forces.** In the nonrelativistic ship frame a jump-diffusion approximation with slowly varying mass reads
$$
 d\mathbf x=\mathbf v\,dt,\qquad
 M\,d\mathbf v=[Ze(\mathbf E+\mathbf v\times\mathbf B)+
 \mathbf F_{\rm feed}+\mathbf F_{\rm damp}-M\mathbf a_{\rm ship}]dt
 +\sqrt{D/3}\,d\mathbf W .
$$
At each emission $Z$ jumps by $-q_a$ and momentum by minus the emitted momentum. Keeping these jumps retains their joint statistics. In an isotropic state their vector cross covariance vanishes by angular symmetry. An actual feed can correlate both strongly. In the local charge diffusion approximation a Poisson feed adds its own jump variance. For captured unit charges of positive sign at rate $F$ per $t_g$, $dZ=(F-J)dt/t_g+\sqrt{(F+B_Z)/t_g}\,dW_Z$. A regulated current with different counting statistics changes this last term. For unfed exponentially correlated charge the variance of its time average over $\tau\gg\tau_Q$ is $2\langle Z^2\rangle\tau_Q/\tau$. The hot $10^5$ kg example averages to a charge RMS of only $8.2\times10^{-12}e$ over the 20-mile round trip. A static electrostatic potential has zero Laplacian in an empty cavity. An axially restoring quadrupole defocuses transversely. For a fixed charge, an ideal Penning trap has axial frequency $\omega_z^2=|Ze|G_E/M$ for axial gradient $G_E$, cyclotron frequency $\omega_c=|Ze|B/M$, and radial stability requires $\omega_c^2>2\omega_z^2$. A Paul quadrupole with sinusoidal gradient $G_E$ and drive frequency $\Omega$ has small-Mathieu-parameter secular frequency $|Ze|G_E/(\sqrt2 M\Omega)$. The sign and correlation time of $Z$ matter. The unfed RMS charge cannot be substituted as a permanent signed charge.

For $M=10^5$ kg, fixed $|Z|=4$, $E_{\max}=10^9$ V/m, $B=100$ T and center-to-wall $R=1$ m, the favorable quadrupole scale $G_E=E_{\max}/R$ gives $\omega_z=8.01\times10^{-8}$/s against $\omega_c=6.41\times10^{-22}$/s. This Penning operating point fails radial stability. Weakening the gradient permits stability at much smaller stiffness. In one round trip the maximum electric impulse is $1.38\times10^{-13}$ kg m/s against the $1.23$ kg m/s RMS random impulse. Improved imaging alone cannot provide the missing force.

For constant charge, no damping, and a time-independent conservative well, Itô's formula gives $d\langle H\rangle/dt=D/(2M)$ for **total mechanical energy**. The mean kinetic energy alone obeys this law for a free hole. For a continuous diffusion stopped on the energy surface $H=U$ enclosing its initial state, the mean hitting time is exactly $2M(U-H_0)/D$ when the interior is bounded and the potential has a lower bound. Apply the stopped martingale to $t\wedge T_U$ and take the limit. Even using the full voltage work $U=|Ze|E_{\max}R$, this example has $U=6.41\times10^{-10}$ J, heating $0.0354$ W and an energy crossing in **18.1 ns** on average from $H_0=0$. A wall is a position boundary. A particle may cross the energy surface long before it reaches the wall. Field shape, absorbing boundary, charge jumps, damping and initial data determine physical survival. For a specified Markov model its mean solves $\mathcal L T=-1$ with killing at escape.

For a linear trap with restoring frequency $\omega_0$ and viscous acceleration $-\gamma\mathbf v$, the ideal stationary moments are $\langle v^2\rangle=D/(2\gamma M^2)$ and $\langle x^2\rangle=D/(2\gamma M^2\omega_0^2)$. Self-emission isotropic in the instantaneous rest frame has four-force parallel to four-velocity. It changes rest mass and gives no mean acceleration. A distinct, imposed isotropic radiation bath with constant absorption cross section gives the low-velocity drag $\gamma=4P_{\rm abs}/(3Mc^2)$ from the Lorentz transformation of radiation stress. At hot trim that would give $1.12\times10^3$/s and velocity RMS $1.78\times10^{-5}$ m/s. Without stiffness the position still diffuses. A coherent focused feed or a frequency-dependent cross section needs its own transformed momentum flux. With this ideal viscous drag and no positional spring, the exact three-axis innovation variance after a known initial state is
$$
 \frac{D}{M^2\gamma^2}\left[\tau-\frac{2(1-e^{-\gamma\tau})}{\gamma}
 +\frac{1-e^{-2\gamma\tau}}{2\gamma}\right].
$$
At 20 miles this reduces the RMS from 1.53 nm to 1.40 nm.

One fully specified position-boundary example is an overdamped isotropic trap with drift $-a\mathbf x$ and spatial diffusion coefficient $K$, absorbing at $|\mathbf x|=R$. In the overdamped limit of the preceding Langevin equation, $a=\omega_0^2/\gamma$ and $K=D/(6M^2\gamma^2)$. From the radial backward equation $K(T''+2T'/r)-arT'=-1$, the exact mean physical wall time from the center in this model is
$$
 T(0)=\frac1K\int_0^R\frac{e^{ay^2/(2K)}}{y^2}
          \int_0^y z^2 e^{-az^2/(2K)}\,dz\,dy .
$$
It recovers $R^2/(6K)$ at zero stiffness. Changing the damping changes the answer even at identical wall voltage, radius, mass and charge.

## 4. Which regions of the mass–standoff plane survive?

![Black-hole propulsion bounds for equal hull and hole mass](kugelblitz-architecture.png)

The plotted domain is $10^4\le M/{\rm kg}\le10^{11}$, $0.01\le d/{\rm m}\le10^5$. The red dashed heat boundary assumes full absorption and a user-replaceable wall limit of $10^8$ W/m². The figure uses numerical free-field spectra throughout. The solver tabulates the primary number, power and squared-momentum moments and interpolates their logarithms in log mass. Differentiating the interpolated luminosity supplies the mass-control slope. The cold end extrapolates free quarks through the QCD regime, where the choice of emitted degrees of freedom matters. [Tabulated primary moments](kugelblitz-primary-moments.csv) The center shading is conditional on a prepared centered wave and sufficient launched power.

**Unfed rocket.** An ahead-of-hole reflector that reverses a forward ray gains forward momentum. The hole initially emitted isotropically. It needs a force $Ma$ to stay with the reflector. If the escaping radiation has aft axial momentum $\eta P/c$ per second, the common acceleration obeys
$$
 a\le \frac{\eta P}{c(M+M_{\rm ship})},\qquad 0\le\eta\le1 .
$$
For a forward hull with all mass at least $d$ away, Newtonian attraction gives the additional necessary bound $a\le GM_{\rm ship}/d^2$. A closed uniform sphere gives zero gravity everywhere inside. In the first panel the ideal ray-thrust ceiling requires points to the left of the purple line, and the gravity bound requires points below blue. Neither suffices for stable three-axis support. At $10^9$ kg the smooth SEM gives $5.95\times10^{16}$ W and about 15.7 yr unfed. At equal hull mass even perfect collimation gives $0.0993$ m/s². The power source in this case is the initial hole mass. [Crane & Westmoreland, §§III–V](https://arxiv.org/abs/0908.1803)

**Neutral mass trim.** For local delayed proportional control of captured feed, the delay ceiling is $d<c/(2\lambda_u)$, $\lambda_u=-L'(M)$. The heat floor is $d\ge\sqrt{f_{\rm heat}P/(4\pi F_{\rm lim})}$. A chosen three-dimensional RMS centering tolerance $b_0$ sets $d\le(c/2)(3M^2b_0^2/D)^{1/3}$ for unobserved free recoil. The figure uses $b_0=b_c$ as an explicit tolerance. With a broad spot, a different acceptable miss probability, or local confinement, this cut moves. Power trim also requires $P_{\rm launched}\langle\eta\rangle\ge P(M)$ and some headroom to recover from a mass deficit. A controller that commands launched power sees the derivative of the **product** of power and capture efficiency as $M$ varies. A centered multipole at $x_{50\%}$ already requires twice the Hawking luminosity in incident power. In particular, let $\eta=\Gamma_1(w)$ for a perfectly centered dipole of fixed photon energy. At trim the open-loop growth rate becomes
$$
 \lambda_{\rm launched}=-L'(M)+\frac{L(M)}{M}\frac{d\ln\Gamma_1}{d\ln w}.
$$
The logarithmic derivatives at 50% and 90% are 4.34082 and 1.02574. At $10^5$ kg they give $\lambda_{\rm launched}\tau=1.141$ and $0.545$ for a 20-mile loop, against $0.360$ for a captured-power command. Even **perfect centering** therefore leaves the fixed-energy 50% operating point outside the proportional-control region at this distance. The 90% operating point passes this mass-only test.

| $M$ (kg) | Proportional delay ceiling (m) | Free-recoil ceiling for RMS $=b_c$ (m) | Incident flux at 20 mi (W/m²) |
|---:|---:|---:|---:|
| $10^4$ | 93.7 | $6.06\times10^{-7}$ | $5.52\times10^{16}$ |
| $10^5$ | $9.37\times10^4$ | $1.31\times10^{-4}$ | $5.52\times10^{14}$ |
| $10^6$ | $9.37\times10^7$ | 0.0281 | $5.52\times10^{12}$ |
| $10^7$ | $9.40\times10^{10}$ | 6.07 | $5.49\times10^{10}$ |
| $10^8$ | $9.64\times10^{13}$ | $1.33\times10^3$ | $5.26\times10^8$ |
| $10^9$ | $1.11\times10^{17}$ | $3.00\times10^5$ | $4.57\times10^6$ |
| $10^{10}$ | $1.24\times10^{20}$ | $6.77\times10^7$ | $3.97\times10^4$ |
| $10^{11}$ | $1.66\times10^{23}$ | $1.61\times10^{10}$ | $2.96\times10^2$ |

**A bound for any coherent feed with an uncertain center.** A Gaussian residual displacement of variance $\sigma^2$ per axis multiplies the angular absorption kernel by
$\exp[-k_{\rm SI}^2\sigma^2|\mathbf n-\mathbf n'|^2/2]$ upon averaging the translation phase. Write $S=\sum_j(2j+1)\Gamma_j$. Cauchy–Schwarz bounds the modulus of the centered kernel by $S/(4\pi)$ at every pair of directions. Its attenuated absolute row and column integrals on the whole sphere are therefore bounded by $S(1-e^{-2b})/(2b)$, $b=k_{\rm SI}^2\sigma^2$. The Schur test and the cap bound give
$$
 \langle\eta\rangle\le\min\!\left\{\sup_j\Gamma_j,\,
 h_\Omega S,\, S\frac{1-e^{-2b}}{2b}\right\}.
$$
This theorem assumes the wave is chosen using information available before the random displacement. It also applies with perfect knowledge of the starting position and velocity if the remaining error arises from future independent kicks. At $10^5$ kg, 20 miles and the photon half-absorption frequency, $S\simeq1.503$, $\sigma=1.53\,{\rm nm}/\sqrt3$. Even a full-sphere wave has mean capture fraction at most about $8.3\times10^{-26}$ in this free-diffusion model. Shortening the standoff reduces $b\propto d^3$. At $d=1$ cm and $10^5$ kg the hot free-hole displacement is still $2.65\times10^{-19}$ m, about 690 capture radii, while a fully intercepting wall receives $6.0\times10^{27}$ W/m². A symmetric shell cancels mean incident momentum, but moving the source closer increases its heat load as $d^{-2}$.

**Charged co-acceleration.** At zero mean relative velocity a static magnetic field supplies no force on the centered hole. For purely electric coupling the RN extremality condition gives an architecture-independent upper bound
$$
 \frac{|Ze| E_{\max}}{M}\le\sqrt{4\pi\epsilon_0G}\,E_{\max}
   =0.08618\ {\rm m/s^2}\left(\frac{E_{\max}}{10^9\ {\rm V/m}}\right).
$$
Thus **electric pulling alone excludes $0.2g$ throughout this plane**, even granting extremal charge. For $Z=4$ at $10^5$ kg the actual bound is $6.41\times10^{-15}$ m/s². The right panel asks a less demanding question. Its contours give the charge needed for the maximum electric impulse in a round trip to equal one RMS Hawking kick accumulated over that trip, $|Z|=\sqrt{D/\tau}/(e E_{\max})$. They omit sensing errors and actuator dynamics. A single directed feed can itself impart thrust of order $P_{\rm cap}/c$ to the hole. The ship receives the corresponding launch recoil. Such a momentum feed is a different coupling mechanism.

**Direct-beam comparison.** In mass trim with an onboard photon source, $P_{\rm Hawking}=P_{\rm cap}\le P_{\rm launched}$. Count all escaping quanta including the missed feed and all internal forces once. Their net axial momentum per second is at most the total escaping energy per second divided by $c$. Direct photon exhaust attains this bound at the same launched power. For massive exhaust with total beam energy as the budget the single-particle ratio is $p/E=\beta/c$. A comparison at equal kinetic power alone must separately debit the expelled rest mass. The unfed rocket expends stored black-hole rest energy and need not supply that luminosity onboard as an incident beam.

There is no unique feasible subset of $(M,d)$ from the specified data. At the same point a centered dipole and an incoming mode with arbitrarily large $j$ have arbitrarily different coupling. A detector that counts hits and one that measures track directions have different Fisher matrices. A static quadrupole and a damped dynamical trap have different first-passage laws even with identical peak fields. These examples distinguish the universal bounds from the numerical cuts that require an actual ship.

## Reproduction

The numerical program uses NumPy and SciPy. The independent radial check also uses mpmath and python-flint. The figure requires Matplotlib. The default point and plot commands read the checked-in finite-mass spectrum. The direct point command recomputes the three moments and the mass derivative. The `mode` command takes $w=M\omega$ and $u=M\mu$ in geometrized units. Charge-current output gives $J,B_Z,N,A,B$ in that order.

```sh
python src/kugelblitz_greybody.py thresholds
python src/kugelblitz_greybody.py independent
python src/kugelblitz_greybody.py powers
python src/kugelblitz_greybody.py mode 0.5 -1 0.2 --mu 0.1
python src/kugelblitz_greybody.py cross-section 0.5 6 --mu 0.1 --modes 38
python src/kugelblitz_greybody.py aperture 1 6.3681361591 0.02
python src/kugelblitz_greybody.py charge 150
python src/kugelblitz_greybody.py charge 0.1 --mass-kg 1e9
python src/kugelblitz_greybody.py stationary
python src/kugelblitz_greybody.py balance 70 3.85 4.05
python src/kugelblitz_greybody.py point 1e5 32186.88 --dipole-x 6.3681361591
python src/kugelblitz_greybody.py point 1e9 32186.88 --finite-sm
python src/kugelblitz_greybody.py spectrum-grid new-moments.csv
python src/kugelblitz_greybody.py plane kugelblitz-architecture.png
```

`emission_moments` exposes the energy nodes, angular cutoff and thermal tail. The finite-mass current calculation additionally exposes a relativistic approximation below $u/T_*=0.01$ and omits species on each sign beyond the thermal tail. These approximations can be varied separately. Strong charge, slow massive modes and proximity to extremality require individual convergence checks. The quoted flux tests at the neutral transmission crossings do not establish uniform numerical accuracy in those limits. The full architecture figure uses the inputs in its caption and in `draw_plane`.
