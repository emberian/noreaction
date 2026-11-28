# A negative-exterior-mass pocket, its sharp proper-mass cost, and a signed-mass binary

A 50 m ball can have a 0.5 pm throat, a 1 pm matching sphere, a regular center and negative Schwarzschild mass. For a $10^9$ kg exterior mass deficit, a smooth example uses $3.946\times10^{14}$ kg of proper negative mass. The positive mass has a sharp lower limit of $1.34659\times10^{29}$ kg at these radii. The example comes within $0.07262\%$ of the joint total-mass infimum and violates the radial null energy condition (NEC). These numbers describe an Einstein stress tensor. A material capable of producing it and maintaining its shape under acceleration is an additional physical input.

The construction below solves the spherical optimization, gives static four-metrics for two profiles, solves a two-center Hamiltonian constraint, and computes a relativistic radiation example for a specified coupling stress. Each step introduces different physical data. In particular, momentum conservation permits a zero-four-momentum body to change velocity. It supplies no equation of motion for that body. [Implementation and reproduction CLI](../src/bondi_pocket_drive.py)

## 1. Sharp variational theorem

Write $I=R_{\rm int}$, $t=R_{\rm throat}$, $e=R_{\rm ext}$, $C=c^2/(2G)$, $H=M_{\rm hull}\ge0$, and $h=H/C$. Use mass density $\mu$ in kg/m³. Regularity gives $R(0)=0$ and $R>0$ elsewhere. The admissible range is $0<t<e<I$. The proposed endpoint $t=e$ gives an empty class, because $R'(\ell_e)>0$ forces $R(\ell_e-\epsilon)<e$. At a stationary sphere the time-symmetric Hamiltonian constraint holds without division by $R'$.

$$
m=CR(1-v^2),\qquad m'=4\pi R^2 v\mu,\qquad
4\pi R^2\mu=C(1-v^2-2Rv'),\quad v=R'.
$$

**Theorem.** Over all $C^2$ radial profiles $R(\ell)$ on $[\ell_I,\ell_e]$ matching a regular flat interior ball of areal radius $I$ ($R(\ell_I)=I$, $R'(\ell_I)=+1$, $m(\ell_I)=0$) to an increasing negative-mass Schwarzschild exterior at $\ell_e>\ell_I$ ($R(\ell_e)=e$, $R'(\ell_e)=\sqrt{1+h/e}$, $m(\ell_e)=-H$) with global neck minimum $\min_{\ell\in[\ell_I,\ell_e]}R(\ell)=t$ ($0<t<e<I$), arbitrary neck length, and no monotonicity or curvature bound, the infimum of $M_-=\int_{\ell_I}^{\ell_e}4\pi R^2[-\mu]_+\,d\ell$ is

$$
\boxed{\displaystyle F(t,e,H)=
\frac{2C(t+h)}{\sqrt{1+h/x}+\sqrt{1-t/x}},
\qquad x=\begin{cases}
 e & h(e-t)\le et,\\
 ht/(h-t)&h(e-t)>et .
\end{cases}}
$$

It is independent of $I$ in this range. The infimum is strict for each individual $C^2$ profile. In the interior-optimum case it equals $2C\sqrt{ht}$.

**Lower bound including repeated turn-arounds.** The final increasing branch starts at the *last* zero of $v$. Such a zero exists by the prescribed interior slope, decrease in radius and positive exterior slope. If its radius is $s$, then $s\ge t$ and its mass is $Cs$. On this branch $dM_-=[-dm]_+/\sqrt{1-m/(CR)}$, where the numerator is downward variation along the path. Let $y$ be the radius of the first crossing of $m=0$ on the branch, including the exterior endpoint if necessary. Prior to that crossing $R\le y$. Each positive level from $Ct$ to zero must be crossed downward, and it costs at least $|dm|/\sqrt{1-m/(Cy)}$. After the crossing, $R\ge y$. Each level from zero to $-H$ must now be crossed downward, and for **negative** $m$ the same weight is again a lower bound. Integrating gives

$$
M_-\ge 2Cy\left(\sqrt{1+h/y}-\sqrt{1-t/y}\right).
$$

Equivalently one can integrate the primitive of each weight along the mass path, keeping only its downward variation within the specified mass interval. Truncating at $Ct-\epsilon$ and taking the limit handles the integrable square-root endpoint. Extra oscillations cannot lower the estimate. Equality would require essentially every downward positive mass crossing to occur at the single radius $y$. The continuously differentiable mass on a strictly increasing radial branch cannot do this. Rationalizing gives the displayed theorem after maximizing $\sqrt{1+hu}+\sqrt{1-tu}$ on $1/e\le u\le1/t$. This function is concave and its interior stationary point is $u=(h-t)/(ht)$.

**Why contraction can cost zero negative mass.** Just beyond the flat ball $R$ is *increasing*. It reaches an equator with $m=CR_{\rm eq}>0$ before contraction starts. Using $m(I)=0$ as the initial mass of a monotone contracting segment skips that equator. A positive density cap can turn the expansion into contraction and leave $m=Ct$. Continue with $v=-\sqrt{1-t/R}$ down to $R=t$, then with $v=+\sqrt{1-t/R}$ on the other side. In proper distance $R''=t/(2R^2)$ on both sides, including at the throat. The spatial scalar curvature vanishes throughout this bridge. With constant positive lapse the radial pressure is negative, the throat is traversable and its radial NEC is strictly violated. There is no need for $|v|\ge1$ on the descending branch. The construction of the cap and outer mass change follows below.

**Mass-only and marginal bounds.** At fixed $e,H>0$, taking $t\downarrow0$ gives $F=2\sqrt{CtH}\to0$. Thus zero is the sharp lower bound from $H$ alone. The positive-mass theorem excludes a regular complete negative-ADM slice satisfying its energy hypothesis. It does not give the proposed proper-mass inequality. For fixed radii the marginal cost of the *optimized infimum* is
$$
\partial_H F=(1+h/e)^{-1/2}
\quad\text{on the endpoint branch},\qquad
\partial_H F=\sqrt{t/h}
\quad\text{on the interior branch}.
$$
The two slopes agree at the transition. Their infimum over admissible parameters is zero. If the infimum of derivatives is taken literally over *all differentiable families*, it is $-\infty$. Add a small spatial bump $s(H)\eta(z)$ to an affine segment $f$ of the outer bridge away from its endpoints and throat, in the isotropic representation below. For positive small $s$, it adds $4Ce\,s\int(f+s\eta)[\eta'']_+dz$ to $M_-$. The derivative with respect to $s$ is positive near zero. A bounded positive $s(H)$ can have arbitrarily steep negative derivative at a specified $H>0$, without changing any boundary data. In the requested weak-exterior regime and at fixed $t=e/2$, the cost is $2Ce(1-1/\sqrt2)+H+O(H^2/(Ce))$, with a *negative* quadratic correction. The change from $6.90\times10^{29}$ kg to $3.95\times10^{14}$ kg is a factor of $1.75\times10^{15}$.

### Joint sharp cost of positive and negative proper mass

For the same endpoint data define $P(I,t)=2CI(1+\sqrt{1-t/I})$. The componentwise sharp lower corner and total variation are
$$
\boxed{(\inf M_-,\inf M_+)=(F,P),\qquad \inf(M_++M_-)=P+F.}
$$
Both inequalities are strict for each smooth profile. The Pareto frontier of the **closure** of the attainable pairs consists of the single point $(F,P)$. The smooth class has no nondominated pair. For a budget $M_-\le N$, feasibility requires $N>F$, and every such budget gives $\inf M_+=P$. More generally the infimum of $aM_-+bM_+$ is $aF+bP$ for $a,b\ge0$. In particular, allowing arbitrarily much negative mass cannot reduce the positive cost below $P$.

**Proof.** Stop at the prescribed minimum $t$. Let $B$ be the largest radius between the flat ball and that throat, and split the path at a point attaining $B$. The initial slope is $+1$, so $B>I$ and this split is at a stationary sphere of mass $CB$. Write $w=4\pi R^2\mu$ and $m'=vw$. Away from a turning sphere the absolute proper mass measure is $|dm|/|v|$. A stationary interval itself carries $w=C$ and can only add to the positive cost.

Introduce a nondecreasing primitive $g$ with $g(0)=0$ and derivative
$$
g'(m)=\frac{\mathbf1_{0<m<CB}}{\sqrt{1-m/(CB)}}.
$$
First truncate the derivative at a finite height. Since $R\le B$, $|v|g'(m)\le1$ wherever $0<m<CB$. Where $|v|>1$, $m<0$ and the weight vanishes. Thus $[w]_+\ge (g\circ m)'$ on increasing branches and $[w]_+\ge -(g\circ m)'$ on decreasing branches. At $v=0$, $m'=0$.

Before the split, each connected component of $v<0$ begins and ends at a stationary sphere. Its net change in $g(m)$ is nonpositive because $m=CR$ at both ends and $R$ fell. The integral of $(g\circ m)'$ over $v>0$ therefore covers at least the full rise $g(CB)-g(0)$. After the split, each component of $v>0$ similarly contributes a nonnegative change. The integral of $-(g\circ m)'$ over $v<0$ covers at least $g(CB)-g(Ct)$. This argument allows infinitely many reversals. For the truncated weight the composite is absolutely continuous, its derivative vanishes almost everywhere on $v=0$, and the component integrals are absolutely summable. Removing the truncation by monotone convergence in the endpoint primitives gives
$$
 M_+\ \ge\ 2CB+2CB\sqrt{1-t/B}\ >\ P(I,t).
$$
The bound on $M_-$ already proved applies independently beyond the last stationary sphere. For joint sharpness use the two joins in §2. In the thin inner cap $R\to I$ uniformly and $v$ goes from $+1$ to $-\sqrt{1-t/I}$. Its positive cost tends to $2CI(1+\sqrt{1-t/I})$ by the shell identity $-4Ce\int ff''dz$. The bridge contributes zero proper mass and the outer join contributes only negative mass tending to $F$. This one sequence strictly improves both coordinates of any fixed admissible profile eventually.

## 2. Smooth profiles and static four-metrics

Use dimensionless isotropic radius $z=r_{\rm iso}/e$, areal radius $R/e=f^2/z$, $f=z\psi$, spatial line factor $B=\psi^2$, and $d\ell=eB\,dz$. In this section set $e=1$ in all lengths, including $t,I,h$. Flat space and the two spatial Schwarzschild branches all have $f=az+b$. In particular $v=2zf'/f-1$. A matter layer obeys the proper mass identity $4\pi R^2\mu\,d\ell=-4Ce f f''\,dz$. In the exterior $f=z-q$ with $q=h/4$, and $A=(z+q)/(z-q)$. The matching coordinate is $z_e=(1+\sqrt{1+h})^2/4$. The exterior lapse is positive and the singular point at $z=q$ lies outside the exterior chart's domain.

**A minimizing sequence.** At an increasing-branch areal radius approaching the optimal $x$ of §1, join $az+b$ ($4ab=t$) to $z-q$. The crossing coordinate for an ideal shell at $x$ is $s_0=(\sqrt{x}+\sqrt{x+h})^2/4$. In the code take $s=s_0/(1+2\epsilon)$, so even an endpoint optimizer leaves an exterior vacuum collar. Choose
$$
a=\frac{s-q+\sqrt{(s-q)^2-st}}{2s},\qquad b=t/(4a).
$$
For sufficiently small $\epsilon$, the throat $z=b/a$ precedes this join. Connect the flat center $kz$ to $az+b$ at $u$, where $I_0=I/(1-\epsilon)$, $u=[2b/(\sqrt{I_0}+\sqrt{I_0-t})]^2$, $k=a+b/u$. Then $k^2u(1-\epsilon)=I$. For either crossing at $s_j$, round it on $[s_j(1-\epsilon),s_j(1+\epsilon)]$. Add $\Delta a\,w(U^3-U^4/2)$ to the incoming affine line, where $w=2\epsilon s_j$, $U$ runs from zero to one across the interval and $\Delta a$ is the slope jump. Values and first two derivatives match exactly. The inner join has $f''\le0$, the outer join $f''\ge0$. The inner radius stays near $I>t$ during its short cap. Beyond the cap the exact bridge reaches the prescribed minimum, and the outer rounded convex join lies above the incoming bridge line.

The only contribution to $M_-$ is $4C e\int f f''\,dz$ at the outer join. As $\epsilon\downarrow0$, it tends to $4Ce f(s_0)(1-a)=2Ce x(v_{\rm out}-v_{\rm in})$, which attains the §1 lower bound in the limit. The symbol $a$ in this limit denotes its limiting value. The construction also admits $C^\infty$ roundings by replacing the unit integral kernel $6U(1-U)$ with a symmetric, nonnegative smooth bump of unit integral. Unbounded limiting curvature is allowed by the variational class.

**Classical neck for comparison.** In $d\le z\le2d$, $d=1/4$, use $B=a^2[1+\alpha(80y^{79}-79y^{80})]$, $a=1-q/s$, $\alpha=I/(da^2)-1$. The middle line is now $az$. The same convex join brings it to the negative-mass exterior. Van Den Broeck's polynomial has nonzero second derivative at its *inner* endpoint. To join a flat ball in $C^2$, set $w=2-z/d$ and $y=w$ except in the last $\delta=1/1024$ of its range. There $U=(w-1+\delta)/\delta$ and $y=1-\delta+\delta(U+U^3-U^4)$. This preserves the outer polynomial and the interior radius. [Van Den Broeck, Eqs. 11–16](https://arxiv.org/abs/gr-qc/9905084)

**Spacetime completion and observables.** The Hamiltonian constraint alone determines neither NEC integrals nor a four-dimensional curvature maximum. For both examples take $A=1$ up to the outer shell, $A=1+2q S(U)/(z-q)$ inside that shell, and Schwarzschild lapse outside, with $S=10U^3-15U^4+6U^5$. Then $A\ge1$ and the metric is $C^2$ across both shell faces. Everywhere $\psi\ge a>0$ by the cap slope bound, positive bridge intercept and convex outer join (for the classical neck, $B\ge a^2$ inside). The regular flat center, compact smooth matter region and increasing vacuum end have finite curvature. Outgoing radial light satisfies $d\ell/dt=cA>0$ and escapes any finite sphere. Both time-symmetric null expansions vanish at a turning sphere. That fact alone cannot identify an event horizon.

For the following equations primes denote proper distance derivatives in physical units. Put $p=A''/A$, $b_1=vA'/(RA)$, $b_2=R''/R$, $b_3=(1-v^2)/R^2$. In mass units the radial and transverse NEC weights per unit proper length are respectively $2CR^2(b_1-b_2)$ and $CR^2(b_3+p+b_1-b_2)$. We integrate the negative part of each, counting **one** transverse direction. These are proper-volume integrals of the local NEC deficit. An averaged null energy along an affine geodesic uses a different measure. The four-dimensional Kretschmann scalar is $4(p^2+2b_1^2+2b_2^2+b_3^2)$. On the constant-lapse bridge the radial deficit integrates to $Cet\log(z_{\rm out}/z_{\rm in})$ in dimensionless radii and the curvature peaks at $6/(et)^4$. The exact vacuum exterior has $K=12(H/C)^2/R^6$.

### Certified enclosures

The numerical inputs are $I=50$ m, $e=10^{-12}$ m, $\epsilon=1/1024$, and $t=e/2$ for the variational family. The classical family's throat is determined by its polynomial. The balls below use nominal $G=6.67430\times10^{-11}$ SI and exact $c=299792458$ m/s. They enclose numerical error for these inputs. Parentheses denote an outward-rounded radius in the final displayed digits, e.g. $3.9458158(1)\,10^{14}$ means $(3.9458158\pm0.0000001)10^{14}$.

| Profile | $H$ (kg) | $M_-$ (kg) | $M_+$ (kg) | Radial NEC deficit (kg) | Transverse NEC deficit (kg) | $K_{\max}$ (m$^{-4}$) |
|---|---:|---:|---:|---:|---:|---:|
| Classical | $10^6$ | $6.9010112(1)\,10^{29}$ | $2.4327703(1)\,10^{30}$ | $2.1985553(1)\,10^{17}$ | $9.9784028(1)\,10^{29}$ | $5.450(3)\,10^{57}$ |
| Classical | $10^9$ | $6.9010112(1)\,10^{29}$ | $2.4327703(1)\,10^{30}$ | $2.1985538(1)\,10^{17}$ | $9.9784028(1)\,10^{29}$ | $5.450(3)\,10^{57}$ |
| Classical | $10^{12}$ | $6.9010112(1)\,10^{29}$ | $2.4327703(1)\,10^{30}$ | $2.1969693(1)\,10^{17}$ | $9.9784028(1)\,10^{29}$ | $5.465(1)\,10^{57}$ |
| Variational | $10^6$ | $3.9458158(1)\,10^{14}$ | $1.3475688(1)\,10^{29}$ | $1.2306025(1)\,10^{16}$ | $1.9711909(1)\,10^{14}$ | $4.103(1)\,10^{53}$ |
| Variational | $10^9$ | $3.9458258(1)\,10^{14}$ | $1.3475688(1)\,10^{29}$ | $1.2306026(1)\,10^{16}$ | $1.9712051(1)\,10^{14}$ | $4.103(1)\,10^{53}$ |
| Variational | $10^{12}$ | $3.9558140(1)\,10^{14}$ | $1.3475688(1)\,10^{29}$ | $1.2306172(1)\,10^{16}$ | $5.8466389(1)\,10^{14}$ | $5.292(1)\,10^{54}$ |

For $H=10^9$ kg the sharp infimum at $t=0.5$ pm is $3.9440835(1)\,10^{14}$ kg. The smooth example is 0.0442% above it. The classical example has a different throat, $0.3543573(1)$ pm. Even fixing *that* throat gives an infimum of only $2.6458059(1)\,10^{14}$ kg. For the classical profile the first zero of $v$ encountered going inward is isolated on $0\le w\le0.9$, where $d(Bv)/dw$ has the sign of $-156+238w-81w^2$. The areal radius at larger $w$ is bounded below by $d B(0.9)>1$ in units of $e$.

The exact mass on the matching sphere is $-H$ for every row. Evaluation of $Ce(1-v_e^2)$ encloses it in $[-H\pm3\times10^{-18}H]$ at the CLI's 14-digit display precision. Exterior isotropic radii in pm are $1.0000000007426(1)$, $1.0000007426159(1)$ and $1.0007424782596(1)$ in increasing hull-mass order. All six charts have $\psi>0.8528$. The exterior alone has $\psi>0.9996$. The coordinate transformation everywhere is the inverse of $\ell=e\int_0^z B(u)du$, or $r_{\rm iso}(\ell)=ez_e\exp[-\int_{\ell}^{\ell_e}d\lambda/R(\lambda)]$ for $\ell>0$. The classical profiles have $\ell_e=51.2345721(1)$ m and the variational profiles $100.0977422(1)$ m. At $\ell=50.5$ m and $H=10^9$ kg, the inverse gives $r_{\rm iso}=2.5272716(1)\,10^{-13}$ m for the classical neck and $4.3276153(1)\,10^{-28}$ m for the variational neck. This distinguishes the proper radial coordinate from the areal radius in a region with several turning spheres.

Python-FLINT 0.9.0 exposes certified quadrature as `acb.integral`. The code takes the real ball on real segments. The analytic callbacks use only polynomial and rational continuations. Real Arb subdivision proves the sign before integrating a clipped integrand, and bounds the entire contribution of any unresolved sign box by interval multiplication. A separate interval branch-and-bound encloses the continuous maximum of $K$ on each layer, with analytic bounds on all intervening vacuum-density regions. The fallback uses independent real quadrature and scalar maximization. [Python-FLINT quadrature API](https://python-flint.readthedocs.io/en/latest/acb.html#flint.acb.integral)

For $H=10^9$ kg the variational example has $\inf M_+=1.346590921500105469(1)\,10^{29}$ kg and $\inf(M_++M_-)=1.346590921500109413(1)\,10^{29}$ kg. The rounded cap and shell together exceed the latter by $0.072615556486524(1)\%$. The classical profile exceeds its own fixed-throat total infimum by $2219.0943819413(1)\%$. Even as $t\downarrow0$, the positive infimum approaches $4CI$ for fixed $I$.

### Affine radial null integral between the two turning spheres

Take $ds^2=-A^2c^2dt^2+d\ell^2+R^2d\Omega^2$ and the future null ray moving toward increasing $\ell$. With $k^t(\infty)=1/c$, the Killing energy fixes $dt/d\lambda=1/(cA^2)$ and $d\lambda=A\,d\ell$ in meters. The cross section is $4\pi R^2$, so $\theta=2v/(AR)$. Spherical symmetry kills the shear and the radial null hypersurfaces have zero twist. Both endpoint expansions vanish. Integrating the affine null Raychaudhuri equation and using Einstein's equation gives the exact signed segment integral
$$
\mathcal I_{bt}=\int_b^t T_{ab}k^ak^b\,d\lambda
=-\frac{c^4}{4\pi G}\int_b^t \left(\frac{d\log R}{d\lambda}\right)^2 d\lambda
\ \le\ -\frac{c^4}{4\pi G}\frac{\log^2(R_b/R_t)}{\Delta\lambda}.
$$
Cauchy–Schwarz gives the last step. Equality would require constant logarithmic slope, incompatible with the two zero endpoint slopes and $R_b>R_t$. This finite segment contributes to the ANEC integral on a complete geodesic. The sign of a complete integral also depends on the rest of the ray. [Visser, Kar & Dadhich on radial null averaging](https://arxiv.org/abs/gr-qc/0301003)

| Four-metric, $H=10^9$ kg | $R_b$ (m) | $\Delta\lambda$ (m) | $\mathcal I_{bt}$ (J/m²) | Cauchy–Schwarz upper bound (J/m²) |
|---|---:|---:|---:|---:|
| Classical | $50.009122935341(1)$ | $1.2216682362418(1)$ | $-2.2727886960451(1)\,10^{57}$ | $-8.3682400213977(1)\,10^{45}$ |
| Variational | $50.030549088145(1)$ | $50.048865118451(1)$ | $-1.2841210364593(1)\,10^{55}$ | $-1.9997554825305(1)\,10^{44}$ |

Arb isolates the turning points in the rounded cap and classical polynomial by enclosing $v$ or its derivative on each subinterval. The variational throat is analytic. The code integrates both the optical square and the stress contraction $(vA'/A-R'')/(AR)$ against $d\ell$, including the intervening bridge. Their signed enclosures agree. The classical and variational segments both lie entirely within the unit-lapse region for these examples.

The coefficient in the bound is sharp if the positive lapse is free. On a smooth monotone contraction put $g=-d\log R/d\ell\ge0$ and choose $A_\epsilon$ proportional to $g+\epsilon$, normalized to the specified $\Delta\lambda$. Each positive lapse extends smoothly beyond the two endpoints to the asymptotically normalized exterior. The product $\Delta\lambda\int (d\log R/d\lambda)^2d\lambda$ then equals $(\int(g+\epsilon)d\ell)(\int g^2/(g+\epsilon)d\ell)$ and tends to $(\int g\,d\ell)^2=\log^2(R_b/R_t)$.

## 3. Two regular bodies on one constraint slice

Use $K_{ij}=0$, $\gamma_{ij}=\psi^4\delta_{ij}$, $\psi\to1$, $k=G/(2c^2)$, centers at $z_\pm=\pm L/2$, and isotropic separation $L$. Here $\rho$ denotes total local **mass-equivalent** energy density. The momentum constraint and ADM momentum vanish. The remaining nonlinear equation and its monopole integral are
$$
\Delta\psi=-4\pi k\rho\psi^5,\qquad
M_{\rm ADM}=\int\rho\psi^5 d^3x .
$$
Proper mass uses $\psi^6$ in this same coordinate volume. Two isolated monopoles and a separation do not specify a physical density in the binary. Holding $\rho\psi^5$ fixed under addition, for example, superposes the monopoles exactly while changing the individual proper energies. We specify below what stays fixed. The monopole matching is related to the local mass normalization in Brill–Lindquist data. A negative puncture in the physical domain would introduce a zero of $\psi$ and is unnecessary. [Brill & Lindquist, *Interaction Energy in Geometrostatics*](https://ntrs.nasa.gov/citations/19630022813)

### An exact nonlinear solution for a specified density

Let $P_i(r)$ and $\rho_i^0(r)$ be regular spherical solutions in isolation, $P_i=1+km_i/r$ outside compact disjoint supports. For the core use the variational profile of §2, including both signed layers. For the positive hull choose isotropic radius $S=1$ m and $P_+=1+(kH/S)(15-10y^2+3y^4)/8$ for $y=r/S\le1$, matched to $1+kH/r$. Its density is positive. Its proper energy divided by $c^2$ exceeds its isolated ADM mass by $10kH^2/(7S)$. Assign baryonic rest mass $H$ by making the corresponding fixed fraction of this density rest energy and the remainder internal energy. This explicit assignment makes both the stated rest mass and the isolated ADM mass equal $H$. A cold hull with given baryonic mass would require a separate self-binding correction.

Write $r_i=|\mathbf{x}-\mathbf{x}_i|$. Choose numbers $b_i,A_i$ on the weak-interaction branch by
$$
A_i=1+\sum_{j\ne i} kb_j/L_{ij},\qquad b_i A_i=m_i.
$$
The profiles have supports scaled by $1/A_i^2$. On support $i$ prescribe the physical density
$$
\rho_i(\mathbf{x})=\rho_i^0(A_i^2r_i)
 \left[1+\frac{\sum_{j\ne i} kb_j(1/r_j-1/L_{ij})}{A_i P_i(A_i^2r_i)}\right]^{-5}.
$$
Set it to zero off the supports. This specifies an axisymmetric function of position *before* solving for $\psi$. It lets the matter distribution respond to the nonconstant part of the companion's potential in a particular way. The exact positive solution is
$$
\psi=1+\sum_i A_i[P_i(A_i^2r_i)-1].
$$
Indeed on support $i$ the other terms are harmonic, so $\Delta\psi=A_i^5(\Delta P_i)(A_i^2r_i)$, precisely $-4\pi k\psi^5\rho_i$. In the exterior the sum is harmonic with ADM mass $\sum b_i$. For the examples the positive hull adds a nonnegative potential everywhere, and $1+A_-(\inf P_--1)>0.85$. This also proves positivity in the core. The sign of each density is preserved. In $\int\rho_i\psi^6d^3x$ the only tidal contribution is linear in the bracket's harmonic numerator. Its angular average on every sphere inside the support is zero by the mean-value theorem. The proper energy of each signed layer and the chosen baryon mass are therefore preserved *exactly*. The solution provides existence for this density prescription. Other tidal responses or additional free initial data can change higher orders.

### Binding, tuning and electromagnetic energy

For two bodies put $\lambda=k/L$. Subtracting the normalization equations gives $b_+-b_-=m_+-m_-$. The isolated branch root is implemented without subtractive cancellation. Expansion gives
$$
M_{\rm ADM}=m_++m_- -\frac{Gm_+m_-}{c^2L}+O(\lambda^2 m_*^3),\qquad
m_*=\max |m_i|.
$$
For $m_+=H$, $m_-=-H$, the leading defect is **positive**. To neutralize the binary exactly in this model set $b_+=B$, $b_-=-B$. Then
$$
B=\frac{2H}{1+\sqrt{1-4\lambda H}},\qquad
m_-^{\rm iso}=-B(1+\lambda B)=H-2B
=-H-\frac{GH^2}{c^2L}+O(\lambda^2 H^3).
$$
The square root and positive factors select the branch connected to two widely separated regular bodies. At $L=100$ m the PDE volume integral and the leading analytic defect for the untuned data agree to the digits below. The neutral volume integral is computed separately. Both checks use high-precision real arithmetic. The certificate table in §2 uses Arb.

| $H$ (kg) | Untuned $M_{\rm ADM}$ (kg) | Additional isolated core mass (kg) | $\lvert M_{\rm ADM}\rvert$ after tuning (kg, numerical) |
|---:|---:|---:|---:|
| $10^6$ | $7.42616027\,10^{-18}$ | $-7.42616027\,10^{-18}$ | $<10^{-70}$ |
| $10^9$ | $7.42616027\,10^{-12}$ | $-7.42616027\,10^{-12}$ | $<10^{-70}$ |
| $10^{12}$ | $7.42616027\,10^{-6}$ | $-7.42616027\,10^{-6}$ | $<10^{-70}$ |

The verification differentiates $\psi$ in cylindrical coordinates, including $s^{-1}\partial_s\psi$, inside each core shell, inside the hull and at an exterior off-axis point. It also integrates both volume monopoles using the compact profiles. The angular integration of $\psi^5\rho_i$ is exact by the prescribed source law. There is no outer-box boundary or grid spanning the ratio of the hull size to the contracted core scale.

If $E_{\rm EM}$ is a small *additional* isolated field and support energy, the leading rest-mass correction includes $-E_{\rm EM}/c^2$, with interactions of that energy to be included at the appropriate order. There is no exact offset for an arbitrary extended Maxwell field specified by a single energy. Its constitutive data, currents, energy profile and possible field momentum matter. The exact condition for zero mass is $\int\psi^5(\rho_++\rho_-+\rho_{\rm field}+\rho_{\rm support})d^3x=0$ with the constraint solved for those sources. Time symmetry also requires vanishing total momentum density. As one explicit finite-separation energy model, assign $Q=E_{\rm EM}/c^2$ to a disjoint smooth spherical source at the midpoint with the same density law. Then
$$
b_0=\frac{2Q}{1+\sqrt{1-8\lambda Q}},\quad
b_+=\frac{2H}{1+\lambda b_0+\sqrt{(1+\lambda b_0)^2-4\lambda H}},\quad
b_-=-b_+-b_0,\quad m_-^{\rm iso}=b_-[1+\lambda(b_++2b_0)] .
$$
This is an exact three-source energy example on the weak branch. A distributed coil field needs its own stress-energy solution.

### Undressed binary on all of space

Now freeze **coordinate** density profiles, $\rho=\rho_+^0(r_+)+\rho_-^0(r_-)$. Use the same two isolated fields, including the thin positive inner pocket cap, and keep $I,t,e,S$ fixed while tuning the isolated core mass. There is no tidal multiplier or rescaling of either support. The proper volume element changes with $\psi$ so this experiment allows the individual proper energies and integrated baryon content to change. The interaction energy below means $(M_{\rm ADM}-m_+^{\rm iso}-m_-^{\rm iso})c^2$ under that prescription.

**Free-space elliptic solve.** On each support let $q_i=-\Delta P_i$, $d=kH/L$, and solve for $f_i=(\psi-P_i)/d$ as a function of radius and polar angle. The isolated field of the companion supplies the incident term. The remaining sources for the Poisson equation, divided by $d$, are exactly
$$
s_i=\frac{q_i}{P_i}f_i(5+10y_i+10y_i^2+5y_i^3+y_i^4),\qquad y_i=d f_i/P_i .
$$
This subtraction keeps the interaction measurable even where $d$ is smaller than floating-point roundoff in $\psi$. Expand each source about its own center in Legendre polynomials. Mode $j$ acts through the free-space radial kernel $r_<^j/[(2j+1)r_>^{j+1}]$ against $s_j(r')r'^2dr'$. Translate its exterior multipoles to every point on the other support using the actual distance and polar angle to that center. The two integral equations are the regular-at-center, decaying-at-infinity inverse of the axisymmetric Laplacian. They include the intervening vacuum exactly at the retained angular order. Newton–GMRES iterates the full fifth power on the two-dimensional grids. The Newton solve follows the branch near the specified isolated fields. Whether other branches exist remains open.

Each grid uses $n$ radial midpoint cells **on each** of the hull, inner cap and outer shell, and $a$ Gauss–Legendre latitudes per radius. The far-field coefficient gives the exact continuum tuning equation on this branch,
$$
0=M_{\rm ADM}(\delta)=\delta+\frac{d}{k}\sum_i\int r^2\langle s_i\rangle_\Omega\,dr,
\qquad m_-^{\rm iso}(L)=-H+\delta.
$$
For each trial $\delta$ the code builds the isolated pocket join coefficients in 65-digit arithmetic, solves the subtracted nonlinear elliptic response equation around the exact analytic isolated baseline $m_-^{\rm iso}=-H+\delta$, and brackets the zero of $M_{\rm ADM}(\delta)$. Reporting $\delta$ separately avoids subtracting two printed masses near $10^9$ kg; the machine-zero Newton residual measures convergence of the discretized subtracted operator on each grid, while continuum accuracy is set by radial-angular refinement.

| $L$ (m), $H=10^9$ kg | Grid $n\times a$ | Untuned $M_{\rm ADM}$ (kg) | Neutral $\delta$ (kg) | $f_-$ at outer shell middle, equatorial latitude |
|---:|---:|---:|---:|---:|
| 100 | $16\times6$ | $-4.229747\,10^{-6}$ | $+4.229747\,10^{-6}$ | 0.57627944 |
| 100 | $32\times10$ | $-4.226181\,10^{-6}$ | $+4.226181\,10^{-6}$ | 0.57663634 |
| 100 | $64\times16$ | $-4.225289\,10^{-6}$ | $+4.225289\,10^{-6}$ | 0.57672563 |
| 5 | $16\times6$ | $-8.459494\,10^{-5}$ | $+8.459494\,10^{-5}$ | 0.57627944 |
| 5 | $32\times10$ | $-8.452362\,10^{-5}$ | $+8.452362\,10^{-5}$ | 0.57663634 |
| 5 | $64\times16$ | $-8.450577\,10^{-5}$ | $+8.450577\,10^{-5}$ | 0.57672563 |

For both $S/L=0.01$ and $0.2$, successive differences fall by a factor of four for the ADM mass, tuning offset and maximum field change on a common $17\times17$ meridional mesh on each of the three matter panels (867 evaluations). The latter falls from $3.57\,10^{-4}d$ to $8.94\,10^{-5}d$ in $\psi$. Second-order extrapolation gives $\delta\simeq4.2250\,10^{-6}$ and $8.4500\,10^{-5}$ kg. The dressed offsets at the same separations are $-7.42616\,10^{-12}$ and $-1.48523\,10^{-10}$ kg. Even the **sign** changes. At 5 m the undressed interaction energy is about $7.59\,10^{12}$ J below the dressed value. The pocket's signed layers respond individually to the companion field even when their isolated monopoles nearly cancel. Finite-separation tuning depends on what physical source data are held fixed.

At 5 m the induced hull dipole in $\rho\psi^5$ is $1.0613\,10^{-11}$ kg m, compared with $2.6531\,10^{-14}$ kg m at 100 m. To measure nonlinear angular mixing itself, evaluate $\int_{+}\rho_+^0(\langle\psi^5\rangle-\langle\psi\rangle^5)d^3x$ by expanding about the angular mean. It contributes only $3.20\,10^{-31}$ kg at 5 m. Moderate angular size by itself produces very little nonlinear feedback for this weak external field.

**Finite-compactness check.** To resolve this effect at macroscopic amplitude, the CLI also uses $kH/S=0.02$, $S=1$ m, $e=0.25$ m, $t=e/2$, $I=50$ m and $L=5$ m with the same cap and hull laws. The untuned ADM masses on the three grids are $(-2.840217,-2.836591,-2.835684)\,10^{24}$ kg. The neutral offsets are $(2.757593,2.754197,2.753348)\,10^{24}$ kg. The reference field probe takes the values $0.460786,0.461164,0.461258$ in units of $d$ above its isolated value. On the finest grid $M_{\rm ADM}/H=-0.052646$ and $\delta/H=+0.051117$, with a tuned monopole residual below $3\,10^{-16}H$. The angular mixing on the hull contributes $5.2563\,10^{19}$ kg. The dressed solution gives $+4.3090\,10^{23}$ kg untuned and $-4.3439\,10^{23}$ kg for its offset. Successive grid differences estimate the discretization error of the binary calculation.

## 4. What the signed masses predict in motion

### Throttle and worldlines

Assume equal signed active, passive and inertial masses in a weak mutual field, small bodies at fixed instantaneous proper separation $L$, and a comoving longitudinal control force $F$ on the hull. Gravity pushes the hull away from the core. Its opposite force on the negative inertia accelerates the core in the same direction. To leading order in $GH/(c^2L)$ and $|a|L/c^2$ the center's proper acceleration is $a=GH/L^2+F/H$. Cancellation, thrust reversal and turn-off of the control have distinct consequences. At $H=10^9$ kg, $L=100$ m, gravity supplies $6.6743\times10^{-6}$ m/s². Cruise requires $F=-6674.3$ N. The $+1g$ and $-1g$ settings require $+9.8066433\times10^9$ N and $-9.8066567\times10^9$ N. The instantaneous rest-frame force equals the longitudinal laboratory three-force on a point particle. Coordinate acceleration for collinear motion is $a/\gamma^3$. [Bondi, *Negative Mass in General Relativity*](https://doi.org/10.1103/RevModPhys.29.423)

Exact special-relativistic midpoint kinematics obey $\eta'=a/c$, $t'=\cosh\eta$, $z'=c\sinh\eta$ in proper time $\tau$. A point at rest coordinate $X$ in the Born-rigid rod has
$$
ct_X=ct(\tau)+X\sinh\eta,\qquad z_X=z(\tau)+X\cosh\eta,\qquad
d\tau_X=N\,d\tau,\quad N=1+aX/c^2,\quad a_X=a/N .
$$
Thus the ends require different proper accelerations. Exactly equal lab accelerations would hold the **lab** separation fixed. The leading force law cannot impose exact rigidity by itself.

For a reference trip take half-cosine ramps of one proper day from zero to $g$ and back to zero, enclosing a constant-$g$ interval of $c\,\mathrm{atanh}(0.84)/g-1$ day. Coast for one proper day at $0.84c$ and reverse the acceleration schedule to brake. The code integrates $t,z$ through all seven legs. The final rapidity is zero, the cruise Lorentz factor is 1.84302445, elapsed midpoint proper time is $7.49225\times10^7$ s, elapsed inertial time is $9.50592\times10^7$ s, and distance covered is $1.55324\times10^{16}$ m. The prescribed stresses in the next section give this kinematic calculation a conserved linear radiation source. A dynamical Einstein–Maxwell material solution for the §3 pocket and hull would additionally have to supply those forces and remain stable.

### Cargo changes the problem before it sets a speed

For a closed assembly with timelike rest four-momentum $(\delta M c,0)$, uniform common speed $v$ requires momentum $\gamma\delta M v$ and kinetic energy $(\gamma-1)\delta M c^2$. If it starts in its rest frame with zero momentum, internal forces alone cannot put the entire system into that boosted state with every internal degree of freedom restored and no outgoing momentum. For $\delta M>0$, available *external* kinetic energy $W$ bounds $\gamma\le1+W/(\delta Mc^2)$, with $v\le c\sqrt{1-\gamma_{\max}^{-2}}$. The required energy diverges as $v\to c$. A body already moving can coast at any constant velocity. There is no universal nontrivial maximum ship speed depending only on the cargo fraction.

For an explicit unequal-mass worldline model, apply instantaneous equal and opposite longitudinal forces to two initially resting signed points $+m,-b$. Let $p(t)=\int_0^t F_{\rm tot}(s)ds$. Their exact signed relativistic momentum law gives
$$
\dot z_+=\frac{pc}{\sqrt{m^2c^2+p^2}},\qquad
\dot z_-=\frac{pc}{\sqrt{b^2c^2+p^2}} .
$$
For constant $F_{\rm tot}$ their displacements are $pt/[m_i(1+\sqrt{1+(p/m_ic)^2})]$ with $m_i=m,b$. The larger positive body lags for $m>b$. The two velocities can approach $c$ with **zero summed particle momentum** and changing separation. The signed particle energy is $\sqrt{m^2c^4+p^2c^2}-\sqrt{b^2c^4+p^2c^2}$. It decreases from $(m-b)c^2$ toward zero for $m>b$ and the actuator must account for the work. This model and the fixed-composition co-moving energy law describe different experiments. A fixed-length comoving total tensor with constant internal state cannot acquire the missing momentum.

For unforced Newtonian monopoles the relative separation obeys $\ddot{\mathbf L}=-G(m-b)\mathbf L/L^3$. For $m>b$ head-on bodies approach one another, while circular data have negative reduced mass and radiation can produce an anti-chirp. For $m<b$ initially stationary bodies disperse. For $m=b$ the initial relative acceleration vanishes and both accelerate. The mass parameter in this equation is the signed Newtonian sum. The binary ADM mass includes §3's binding. A constitutive law for the tether and evolving matter is needed to extend these three regimes to a relativistic self-gravitating system. [Trivedi & Loeb, Eqs. 19–50](https://arxiv.org/abs/2605.10976)

### Dipole, quadrupole, octupole and retarded tensor flux

For the positions in the question, with instantaneous lab separation $d=L/\gamma$, the signed **rest-mass** moments are exactly $D_z=Md$ and $Q_{zz}=4Mzd/3$ in the symmetric trace-free (STF) convention. Thus $\dddot Q_{zz}=(4ML/3)(z/\gamma)^{(3)}$. A derivative of $1/\gamma$ survives even when the coordinate jerk vanishes. A conserved relativistic energy dipole instead weights the full $T^{00}/c^2$, including the actuator, and obeys $\dot D^i=P^i$. Ordinary GR has no tensor dipole radiation. Nonuniversal charge-to-mass ratios can matter in theories with an additional propagating dipole degree of freedom. [Trivedi & Loeb, Eqs. 1–9](https://arxiv.org/abs/2605.10976)

In the slow-motion, compact-source approximation, $Q_{ij}=2MLz\,n_{\langle i}n_{j\rangle}$, where $\mathbf n$ is the fixed axis. Its STF basis has squared norm $2/3$. Then
$$
P_2=\frac{8GM^2L^2}{15c^5}\,\dot a^2 .
$$
This is the jerk identity in its domain of validity. The leading mass octupole is $I_{ijk}=M(3Lz^2+L^3/4)n_{\langle i}n_j n_{k\rangle}$. The rank-three STF norm is $2/5$, and $P_3=G I_{ijk}^{(4)} I_{ijk}^{(4)}/(189c^7)$. Even $z=at^2/2$ gives $P_3=24GM^2L^2 a^4/(35c^7)$. A truncated slow-motion multipole series is inadequate at $0.84c$. The boost-rotation symmetric Bonnor–Swaminarayan solutions also illustrate radiation from uniformly accelerated sources, with different global boundary and source conditions. [Thorne, STF multipole expansion](https://doi.org/10.1103/RevModPhys.52.299) · [Bičák's radiation analysis](https://utf.mff.cuni.cz/publications/index.php?action=detail&id=265)

**A conserved source through the relativistic boost.** In flat Fermi coordinates of the reference worldline, let $E(X)=Mc^2[\delta(X-L/2)-\delta(X+L/2)]$ be line energy. Take zero comoving flux and axial pressure integrated over the cross section $p(X,\tau)=Ma(\tau)/N$ between the endpoints, zero outside. The rod has zero comoving bulk energy. This exotic stress is a choice of source for linearized gravity. In these coordinates energy conservation holds since the flow is Born-rigid and $E$ is stationary. Momentum conservation is $\partial_X(Np)=-E\,a/c^2$ including both endpoint jumps. The pressure is compressive at positive acceleration. Retaining only the two accelerated point sources would violate conservation.

For observer direction cosine $u$ to the axis, write $D=\cosh\eta-u\sinh\eta$, $J=\sinh\eta-u\cosh\eta$, and retarded time $U=t_X-u z_X/c$. Each $X$ is evaluated on the past light cone, $dU/d\tau=ND$. The far-zone retarded $zz$ source amplitude before transverse-traceless projection is
$$
\mathcal A(U,u)=M\int_{-L/2}^{L/2}\frac{a}{ND^3}dX .
$$
To derive it, the endpoint contribution is $Mc^2[\sinh^2\eta/D]_-^+$ and the bulk contributes $\int p\cosh^2\eta/D\,dX$. Integrate the endpoint difference along the same light cone using $\partial_X\tau|_U=-J/(cND)$. The identity $D\cosh\eta-J\sinh\eta=1$ gives the expression above. Differentiation and both tensor polarizations' TT projection give
$$
\mathcal A_{,U}=M\int\left[\frac{da/d\tau}{N^3D^4}
              -\frac{3a^2J}{cN^2D^5}\right]dX,\qquad
\frac{dE}{dU\,du}=\frac{G}{2c^5}(1-u^2)^2\mathcal A_{,U}^2 .
$$
This retarded tensor calculation includes all powers of the bulk velocity at leading order in radiative $G$. Its compact, instantaneous rest-frame limit recovers both the quadrupole jerk term and the uniform-acceleration octupole coefficient above after angular integration. Constant proper acceleration can radiate here. The brake ramp radiates even though the final velocity is zero.

For the §4 trip with $L=100$ m and $M=10^9$ kg, the first slow ramp's leading quadrupole energy is $2.01854\times10^{-34}$ J. The retarded energy during spin-up to $0.84c$, including its light-crossing tail into coast, is $5.74491\times10^{-34}$ J. The compact-source octupole contribution to this boost is $9.19361\times10^{-37}$ J in the lab. To isolate it, transform the radiation on cones centered on the midpoint worldline to its instantaneous rest frame. There the angular amplitude is proportional to $(1-u'^2)[da/d\tau+3u'a^2/c]$ to leading order in source size. The pure octupole intensity is even in $u'$, so its lab energy integrates as $\int\cosh\eta\,[24G(ML)^2a^4/(35c^7)]\,d\tau$. Interference contributes to the momentum flux when both multipoles are present. The **whole trip**, using the finite-rod retarded expression, emits $1.14898\times10^{-33}$ J, or $1.27841\times10^{-59}Mc^2$. The calculation solves the light-cone delay across the finite rod and integrates angle, proper time and source position. Orders 32 and 48 in angle and time agree to $2\times10^{-10}$ relative. Energy scales as $M^2$ at fixed schedule and $L$. This estimate models the conserved axial stress just specified. The initial slice alone fixes neither a waveform nor a radiated energy for a magnetic pocket. Radiation reaction and any field or actuator energy changes would enter a self-consistent flight ledger at higher order.

### Retarded linear momentum and recoil

On a common inertial retarded-time cut $U$, each observer direction receives radiation from a different midpoint time. Weight the exact finite-rod TT intensity by $u/c$ to obtain the outward flux
$$
\frac{dP^z_{\rm GW}}{dU}=\frac{G}{2c^6}\int_{-1}^{1}u(1-u^2)^2\,\mathcal A_{,U}(U,u)^2\,du .
$$
The CLI inverts $U=t(\tau)-uz(\tau)/c$ separately at each angle, then solves the delay across the rod. It splits the angular integral at images of throttle boundaries. For $M=10^9$ kg, $L=100$ m, at $U=43{,}200$ s after turn-on at the origin the result is $+1.0582681\,10^{-50}$ N. For the **time integral** one can change variables independently at each angle, $dU=D\,d\tau$, and accumulate the momentum by the leg of the midpoint worldline. A cut of fixed $U$ and a cone through a fixed moving midpoint event generally sample different legs.

In the instantaneous rest frame and compact-source limit, $D=1$, $J=-u$, and $\mathcal A_{,U}=ML(\dot a+3ua^2/c)$ to leading order in source size. The angularly odd cross term alone survives the axial weight. Since $\int_{-1}^1 u^2(1-u^2)^2du=16/105$,
$$
\frac{dP'^z_{\rm GW}}{d\tau}=\frac{16G(ML)^2}{35c^7}a^2\dot a,
\qquad
\Delta P'^z_{\rm leg}=\frac{16G(ML)^2}{105c^7}[a^3]_{\rm start}^{\rm end}.
$$
The force has **seven** inverse powers of $c$ when $a$ is SI proper acceleration and the dot is per second. Six come from the momentum flux prefactor and one from the octupole amplitude. For the first ramp the analytic impulse is $4.40710617\,10^{-46}$ kg m/s. Transforming the finite-rod lab four-flux on each midpoint cone, $dP'^z=\cosh\eta\,dP^z-\sinh\eta\,dE/c$, reproduces the compact formula on all seven legs to within $5\,10^{-13}$ of that first impulse (orders 48 in angle and time, 10 along the rod).

| Midpoint emission phase | Outgoing lab $\Delta P^z_{\rm GW}$ (kg m/s) |
|---|---:|
| Spin-up through $0.84c$ | $+1.04349918\,10^{-42}$ |
| Coast | $<10^{-77}$ in magnitude |
| Braking to rest | $+1.04349918\,10^{-42}$ |
| Whole cycle | **$+2.08699835\,10^{-42}$** |

Coast receives only the finite light-crossing spill at its boundaries. The integrated lab momentum changes by $2.6\,10^{-10}$ relative between orders $(32,32,6)$ and $(48,48,10)$. The rest-frame interference changes sign with jerk and integrates to zero over the compact cycle. Boosting the emitted positive energy into the lab adds forward momentum while the rod is moving, during braking as well as spin-up. The source recoil impulse is **$-2.08699835\,10^{-42}$ kg m/s**. Converting recoil to a center-of-mass velocity would require an inertial mass and a dynamical source model.

### Finite-cycle shutdown and payload delivery

Orion's Arm says that on shutdown “the momentum is left with the mass that was inside them.” Its *Void Ships* article describes another endpoint in which an outer bubble persists and inner bubbles eject their cargo. In an isolated asymptotically flat model the outgoing radiation, surviving bubbles and target recoil all enter the asymptotic ledger. [Reactionless Drives](https://www.orionsarm.com/eg-article/493f29cc472f0) · [Void Ships](https://www.orionsarm.com/eg-article/493e974094949)

Choose the initial zero-momentum frame and write $P^\mu=(E/c,\mathbf p)$. At asymptotic separation let the delivered payload have rest mass $H>0$ and velocity $\boldsymbol\beta c$. Conservation, including all flux to infinity, gives
$$
 P^\mu_{\rm rem}=(M_i c,\mathbf0)-(\gamma H c,\gamma H c\boldsymbol\beta).
$$
Future-causal remnants and radiation have a future-causal sum, $E_{\rm rem}\ge c|\mathbf p_{\rm rem}|$. Thus
$$
 \boxed{M_i\ \ge\ \gamma H(1+|\beta|)=H\sqrt{\frac{1+|\beta|}{1-|\beta|}}.}
$$
The bound is kinematically sharp. A backward null pulse with momentum $-\gamma H c\boldsymbol\beta$ saturates it, with zero remainder allowed at rest. At $0.84c$ the minimum is $\sqrt{11.5}\,H=3.391165H$. Even delivery at rest requires $M_i\ge H$.

For an initially neutral isolated ship the required remainder is exactly $-p^\mu_{\rm payload}$, a past-timelike four-vector. A closed shutdown into a positive-mass payload and exclusively causal, positive-energy debris or radiation is impossible. At rest an external supply must provide at least $Hc^2$. For a moving payload the bound above applies to a supply with zero net incoming momentum. For a directed external supply, its incoming momentum enters the conservation equation as well. If the rest payload is deposited and there is a single stationary leftover object with no other ejecta, its asymptotic mass is exactly $-H$. Additional positive-energy radiation increases the magnitude of the energy deficit carried by the exotic sector. Parking a negative-mass pocket at the destination is one way of retaining that liability. Conservation allows it to leave, or to be compensated by a later external input. It cannot disappear in a later isolated cycle ending with only future-causal products. A finite-separation configuration with residual binding requires counting that binding before applying the separated-products argument.

### Tides and magnetic standoff

The negative monopole pushes the hull outward, with radial field gradient $-2GH/L^3$ and transverse eigenvalues $+GH/L^3$. Across a short radial length $d_s$ the magnitude of the differential acceleration is $2GHd_s/L^3$. Two small on-axis coaxial loops of radii $s_1,s_2$ and central fields $B_1,B_2$ have moments $2\pi s_i^3B_i/\mu_0$. Their largest axial force at dipole order has magnitude $6\pi |B_1B_2|s_1^3s_2^3/(\mu_0 L^4)$. Reversing a moment reverses the force. Both approximations require the source sizes to be small relative to $L$.

Given a tidal tolerance $a_{\rm tide}$ and a requested acceleration range $[-g,g]$, the conditional window is the intersection of
$$
L^3\ge 2GHd_s/a_{\rm tide},\qquad
H(gL^4+GH L^2)\le 6\pi |B_1 B_2|s_1^3s_2^3/\mu_0
$$
with the geometric clearance and dipole regime. The gravity term uses the worst setting, braking. At 100 m the gradient magnitudes are $1.335\times10^{-10},1.335\times10^{-7},1.335\times10^{-4}$ s$^{-2}$ for the three hull masses. Two 1 m loops would require equal fields of $8.09\times10^3$, $2.56\times10^5$, and $8.09\times10^6$ T. As a geometric example, allow two **10 m exterior** loops and 20 T per loop, $d_s=20$ m, $a_{\rm tide}=0.01g$, and impose $L\ge100$ m for the dipole estimate. The $10^6$ kg example has a window roughly $100$–$157$ m. The other two masses have no window with those inputs. A 1 pm core containing its own 1 pm source loop in place of one 1 m loop increases the equal-field requirement by $10^{18}$. Coupling to a macroscopic exterior coil requires accounting for its support, energy, currents and inertia in the binary. The field and tidal inequalities alone cannot establish hardware feasibility or neck stability.

## Reproduction

From the repository root run

```sh
python src/bondi_pocket_drive.py --backend arb
python src/bondi_pocket_drive.py --backend preview
python src/bondi_pocket_drive.py --verify --binary --flight
```

The first command produces six real-ball enclosures per observable using python-flint 0.9.0. The second runs the noncertified SciPy/mpmath comparison, and the third solves both binary source prescriptions, checks the three-grid field and mass refinements, and verifies the worldline, linear-momentum flux on a common retarded-time cut, and integrated recoil. Use `--flight --retarded-time 43200` to sample a common inertial cut in seconds. Use `--mass 1000000000 --profile optimal` to select one spherical example. With no explicit backend, the CLI uses Arb when installed and the real-valued fallback otherwise.
