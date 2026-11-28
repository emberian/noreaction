> **Archived Cross-Family Adversarial Review (`Devin`, Wave 2).**
> Independent mathematical and source-code audit by **Devin** of `docs/negative-mass-pocket-drive.md`, `src/bondi_pocket_drive.py`, `docs/kugelblitz-greybody-and-trapping.md`, and `src/kugelblitz_greybody.py`. Following this review, items `N1` (65-digit `mpmath` isolated pocket join construction in `undressed_binary`), `C1` (explicit global-throat-minimum and endpoint slope hypotheses in §1 plus `positive_infimum` domain validation), `S2` (`matched_threshold` bracketing above massive `mu` and subextremal RN temperature), and `S3` (`emission_moments` Bose near-threshold guard when `chem <= mu`) were resolved directly in `dev`.

# Independent adversarial audit: negative-ADM pockets and black-hole absorption/confinement

## Verdict and scope

All four requested files were read in full:

- **PD**: `docs/negative-mass-pocket-drive.md`, lines 1–335.
- **PC**: `src/bondi_pocket_drive.py`, lines 1–1224.
- **KD**: `docs/kugelblitz-greybody-and-trapping.md`, lines 1–235.
- **KC**: `src/kugelblitz_greybody.py`, lines 1–974.

References below use these abbreviations and exact line ranges. No source files were changed. Only small, single-threaded, in-memory numerical checks were run; no full spectrum, certificate, binary-refinement, or flight jobs were run. NumPy 2.5.4 and SciPy 1.18.1 were available. Python-FLINT and mpmath were unavailable in the interpreter used; no packages were installed. Consequently this is a mathematical/source audit with selected independent numerical reproduction, **not a rerun of the Arb certificates or a validation of every digit in the tables**.

**Main conclusion:** I found no counterexample to either variational infimum under the intended global-throat boundary conditions; no missing negative-mass saving from multiple reversals or superunit slopes; no sign/prefactor error in the listed GW identities; and no missing factor in the aperture, Gaussian-center, Fisher, mass-slope, or stopped-energy identities. The massive vector implementation passes substantially stronger structural checks than merely reproducing a neutral transmission: its horizon flux normalization, gyromagnetic term, propagated constraint, and superradiant sign are mutually consistent.

The most consequential qualification is numerical: the undressed binary solve accurately solves a *subtracted discretized response problem*, but its tiny tuning residual is not an independently established error bound for the continuum ADM mass. In particular, literal binary64 join coefficients have isolated-profile matching defects much larger than the microkilogram correction being reported. This does not disprove the continuum response sign or the analytic source prescription. It does prevent treating the displayed residual as a physical neutrality certificate without an additional precision/continuum validation.

### Findings ranked by consequence

| ID | Assessment | Finding |
|---|---|---|
| N1 | Significant numerical validation gap | Binary64 isolated joins do not satisfy the exact analytic matching identities at the scale of the undressed tuning offset. The monopole baseline is inserted analytically rather than independently recovered from those float-built densities. |
| N2 | Moderate numerical validation gap | Simultaneous radial/angular refinement and a Newton residual do not independently bound angular truncation, continuum error, branch uniqueness, or the tuned continuum monopole. |
| S1 | Moderate domain/accuracy caveat | Neutral massless threshold checks do not validate charged, massive, near-threshold, or near-extremal scattering uniformly. The vector constraint residual and its spurious mode are not reported. |
| A1 | Certification not independently rerun | The interval algorithms are structurally capable of enclosing sign changes and narrow peaks; the present audit could not execute them. Preview output is not certified. |
| C1 | Required theorem hypothesis | The prescribed throat must be the minimum radius of the neck, not merely one designated local minimum. Flat interior and exterior slope/mass conditions also belong explicitly in the admissible class. |
| S2 | Small public-helper robustness bug | `matched_threshold` accepts massive settings but its fixed lower trial can lie outside the continuum and fail before it brackets a root. |
| S3 | Small numerical edge-case bug | The Bose removable-singularity fallback can choose a nonpositive finite-difference step if invoked at or below the continuum edge. |
| M1 | Model limitations, mostly already disclosed | Poisson emission noise, independent free charged fields, a quasistatic RN background, prescribed rod stresses, and prescribed binary density responses are not a demonstrated self-consistent propulsion or trapping material model. |

These findings do **not** justify replacing the principal correct derivations with blanket rejection. Conversely, matching several quoted numbers is not a certification of all the numerical tables.

## 1. Spherical constraint and the negative proper-mass infimum

### 1.1 Conventions and domain

For the time-symmetric spatial metric

\[
\gamma=d\ell^2+R(\ell)^2d\Omega^2,\qquad v=R',\quad C=c^2/(2G),
\]

its scalar curvature is

\[
{}^{(3)}\!\mathcal R=2(1-v^2-2Rv')/R^2.
\]

The Hamiltonian constraint with mass-equivalent density gives

\[
4\pi R^2\mu=C(1-v^2-2Rv'),\qquad m=CR(1-v^2),\qquad m'=4\pi R^2v\mu.
\]

All three equations in PD 11–14 are correct, including at a turning sphere: the undivided constraint is the valid equation there. Negative ADM mass means the final increasing vacuum branch has \(m=-H\), hence \(v_e=\sqrt{1+h/e}>1\), not its negative.

**C1 — make the admissible class explicit.** PD 9, 29, and 56 rely on a flat ball ending at radius \(I\) with slope \(+1\), a neck whose minimum is \(t\), and a positive final slope at radius \(e\). PD 56 calls \(t\) the “prescribed minimum,” which is the interpretation used here. If “throat” instead meant an arbitrarily designated local minimum, an additional later throat \(s<t\) would invalidate the step \(s\ge t\) in PD 29 and allow the smaller bound \(F(s,e,H)\). This is not a counterexample to the intended global-minimum theorem; it is a necessary hypothesis that should be collected in the theorem statement.

No curvature bound or uniform neck-length bound is being imposed. Each member must still have a finite matching coordinate and be regular. An infinite proper-distance end cannot simultaneously be an ordinary finite matching sphere without additional endpoint assumptions.

### 1.2 Repeated turn-arounds do not defeat the lower bound

PD 29–35 is sound. The zero set of continuous \(v\) before a finite endpoint is closed. The positive endpoint slope excludes zeros in a final neighborhood. There is therefore a last zero, even if infinitely many other zeros accumulate earlier. On the last branch \(v>0\), and its starting radius is \(s\ge t\).

For downward mass variation on that branch,

\[
dM_-={[-dm]_+\over\sqrt{1-m/(CR)}}.
\]

Let \(y\) be the first zero-mass crossing. Before that crossing \(R\le y\). At positive mass levels \(0<m<Ct\), increasing the radius decreases the weight, so replacement by \(R=y\) gives a lower bound. After that crossing \(R\ge y\). At negative mass levels the radius dependence reverses, and replacement by \(R=y\) again gives a lower bound. Every required level must be crossed downward at least once. Additional upward crossings, negative excursions, and repeated returns through zero cannot cancel a positive-part measure.

The resulting two elementary integrals are

\[
\int_0^{Ct}{dm\over\sqrt{1-m/(Cy)}}=2Cy(1-\sqrt{1-t/y}),
\]
\[
\int_{-H}^{0}{dm\over\sqrt{1-m/(Cy)}}=2Cy(\sqrt{1+h/y}-1).
\]

Their sum is the stated bound. The rationalized expression is

\[
{2C(t+h)\over\sqrt{1+h/y}+\sqrt{1-t/y}}.
\]

Maximizing the denominator in \(u=1/y\in[1/e,1/t]\) gives the endpoint condition \(h(e-t)\le et\), or the interior point \(y=ht/(h-t)\). Substitution at the latter gives \(2C\sqrt{ht}\). PC 13–25 implements this correctly.

**Strictness:** dropping a nonzero interval of positive mass levels entirely at one radius would require a singular shell. It is unavailable on a smooth strictly increasing branch. A stationary interval cannot perform the missing mass drop because \(m=CR\) is constant there. Thus allowing stationary plateaus does not produce a smooth minimizer.

**Superunit slopes:** \(|v|>1\) means \(m<0\), not an escape from the constraint. The negative-level part of the argument already uses precisely the corresponding increased speed. On earlier branches such excursions add a nonnegative contribution to \(M_-\) and cannot undo the final-branch lower bound.

The endpoint \(t=e\) is indeed inadmissible with a global neck minimum and \(v_e>0\): immediately inside the endpoint the radius is smaller than \(e\). PD 9 is correct.

### 1.3 Marginal and mass-only statements

PD 39–46 is correct with its stated distinction between differentiating the optimized infimum and differentiating arbitrary families. The derivatives are \((1+h/e)^{-1/2}\) and \(\sqrt{t/h}\), with agreement at the transition. For fixed \(H>0\), sufficiently small \(t\) lies on the interior branch and \(F\to0\).

The affine-region bump example correctly shows why a lower bound on \(\partial_H M_-\) for *all* families cannot be inferred from a lower envelope: an independently adjustable positive cost can have arbitrarily negative parameter derivative locally. The positive-mass theorem supplies no replacement proper-negative-mass inequality.

## 2. Positive proper mass and joint sharpness

PD 48–68 withstands the nonmonotone-profile objection.

Let \(B\) be the largest radius attained between the flat ball and the chosen global throat. The initial slope \(+1\) implies \(B>I\). At a maximizing stationary sphere, \(m=CB\). For

\[
g'(m)=\mathbf1_{0<m<CB}(1-m/(CB))^{-1/2},
\]

one has \(|v|g'(m)\le1\) because \(R\le B\) and \(v^2=1-m/(CR)\). If \(|v|>1\), then \(m<0\), so the weight vanishes rather than changing sign.

On an expanding component, \((g\circ m)'\le[w]_+\); on a contracting one, \(-(g\circ m)'\le[w]_+\), where \(w=4\pi R^2\mu\). Between stationary endpoints of a contracting component, \(m=CR\) decreases, so its net primitive change is nonpositive. The complementary expanding components therefore cover the required initial increase in \(g\). The signs reverse appropriately after the maximum. The finite-height truncation makes the composition Lipschitz on the compact path; its derivative vanishes almost everywhere on the zero set of \(v\). This supplies the needed justification for countably many components, not just finitely many turns.

The costs are

\[
g(CB)=2CB,\qquad g(CB)-g(Ct)=2CB\sqrt{1-t/B},
\]

so

\[
M_+\ge2CB(1+\sqrt{1-t/B})>2CI(1+\sqrt{1-t/I}).
\]

The right-hand side increases with \(B>t\). A stationary interval has \(w=C>0\) and cannot improve it. PC 28–30 matches the formula.

The two-shell construction supplies *one common sequence* approaching both lower bounds, not two incompatible sequences. Consequently the claimed infimum of a nonnegative weighted sum and the single lower Pareto corner of the closure follow. Strict lower bounds and joint convergence also imply that every actual smooth pair is eventually strictly dominated. The budget statement needs \(N>F\), as PD 54 correctly says.

**Minor API issue:** unlike `shell_radius`, `positive_infimum` does not validate its input range (PC 28–30). Invalid values can produce complex numbers rather than a domain-specific error. This is not a problem for the supplied examples.

## 3. Isotropic geometry, stress, curvature, and affine averaging

### 3.1 Coordinate identities and joins

With \(R/e=f^2/z\), \(B=f^2/z^2\), and \(d\ell=eBdz\), direct differentiation gives

\[
v=2zf'/f-1,\qquad 4\pi R^2\mu\,d\ell=-4Ce\,f f''dz.
\]

PD 72 and PC 47–61 are consistent. In particular, `density` in PC 61 is the dimensionless *proper-length density weight*, not the ADM-volume integrand. Multiplication by `B * layer.width` in PC 196–203 supplies the correct proper measure.

The rounding polynomial has

\[
f'=a_-+\Delta a(3U^2-2U^3),\qquad f''={6\Delta a\over w}U(1-U).
\]

It has the claimed sign and joins both affine lines in value, first derivative, and second derivative in exact arithmetic. The exterior formulas \(f=z-q\), \(A=(z+q)/(z-q)\), and \(z_e=(1+\sqrt{1+h})^2/4\) have the negative-Schwarzschild sign. The singular isotropic sphere is below the exterior domain, not an exterior horizon.

The optimal bridge satisfies \(4ab=t\) and its two branches have \(R''=t/(2R^2)\), including the throat by smooth continuation. Its spatial scalar curvature and mass density vanish. This does **not** make its four-dimensional Einstein tensor vacuum when its lapse is constant.

For the classical easing, differentiating the reparameterization gives \(dy/dw=(1-U)(1+U+4U^2)\) and \(d^2y/dw^2=6U(1-2U)/\delta\), matching PC 85–96. The orientation reversal is handled with positive layer widths for integral measures.

### 3.2 NEC weights and Kretschmann scalar

For the static metric, put \(p=A''/A\), \(b_1=vA'/(RA)\), \(b_2=R''/R\), and \(b_3=(1-v^2)/R^2\). In an orthonormal frame, the independent curvature components have these magnitudes and spherical multiplicities. Therefore

\[
K=4(p^2+2b_1^2+2b_2^2+b_3^2).
\]

The radial Einstein sum is proportional to \(2(b_1-b_2)\), and the transverse sum to \(p+b_1-b_2+b_3\). Multiplication by the sphere area and conversion to mass units gives exactly PD 86 and PC 195–201. The transverse column counts one transverse null direction, not two.

On the constant-lapse bridge, \(b_2=t_{\rm physical}/(2R^3)\), \(b_3=t_{\rm physical}/R^3\). Thus \(K=6t_{\rm physical}^2/R^6\), whose maximum is \(6/t_{\rm physical}^4\). The negative-Schwarzschild exterior gives \(K=12h_{\rm physical}^2/R^6\). The bridge radial deficit reduces to \(Cet\log(z_{\rm out}/z_{\rm in})\). The dimensional restoration in PC 492 is correct.

### 3.3 Affine null integral

PD 111–126 and PC 363–444 are consistent. With the stated normalization,

\[
{dt\over d\lambda}={1\over cA^2},\quad {d\ell\over d\lambda}=1/A,
\quad \theta={2v\over AR}.
\]

The normalization makes \(\lambda\) a length. Shear and twist vanish. Integration of

\[
\theta'=-\tfrac12\theta^2-{8\pi G\over c^4}T_{ab}k^ak^b
\]

between two zero-expansion spheres yields

\[
\mathcal I_{bt}=-{c^4\over4\pi G}\int(v/(AR))^2d\lambda.
\]

Cauchy–Schwarz gives the stated negative upper bound, with strictness for a smooth nonconstant radius having zero endpoint slopes. It is a **signed segment integral**, not an integral of the negative part and not automatically the complete-geodesic ANEC.

The independent stress integrand is \((vA'/A-R'')/(AR)\,d\ell\), with the same coefficient. The bridge primitives in PC 407–417 differentiate to the required optical and stress integrands. The inverse factor of physical \(e\) in PC 430 is correct. The lapse-variation sharpness argument is also valid for each positive regulator, though the limiting lapse need not remain bounded away from zero uniformly.

## 4. Are the Arb routines genuine enclosures?

### 4.1 `certified_parts`

PC 206–232 does **not** infer a sign from a sampling grid. It evaluates the whole interval box. A definite nonnegative box is safely discarded for a negative-part integral; a definite nonpositive box is integrated with sign reversal. A box of unknown sign is subdivided or contributes an interval bound for its entire possible negative part times its width. Coalescing adjacent sign-definite boxes cannot bridge an unresolved box because the endpoint test requires adjacency.

The unresolved-box threshold `abs(v).upper() < 1e-13` is not an unaccounted omission: the unresolved contribution remains in `uncertain`. Likewise, depth 42 changes sharpness of the enclosure, not coverage. For these depths the dyadic floating endpoints and midpoints are exactly representable. Nonfinite unresolved boxes eventually raise an exception rather than silently disappear.

**Conclusion:** assuming the FLINT interval operations have their documented inclusion semantics and the quadrature callback is used correctly, this logic can enclose sign changes narrower than its final boxes. It may produce a wider interval; it does not silently miss them.

### 4.2 `certified_peak`

PC 235–251 bounds the whole continuous interval on every visited box. Midpoint evaluations provide lower bounds only. A box is discarded only after its interval upper bound is below the current threshold; that upper bound is retained in the final maximum. No assumption of unimodality or grid-resolved peaks is used.

The seed can come from another region (PC 460, 471). Then the routine is bounding the maximum of that already-established global lower bound and the current layer, not necessarily returning the local maximum alone. This is appropriate for its actual caller. Interpreting it as an isolated local-max function with an arbitrary seed would be incorrect.

The tolerance is roughly \(1/4096\) relative, not a claim of arbitrary high relative accuracy for curvature. The analytic bridge and exterior bounds cover the omitted nonmatter intervals; the flat constant-lapse pieces have zero curvature. A narrow finite spike will either be enclosed or force subdivision/failure.

### 4.3 Quadrature and qualification of “certified”

`arb_integral` (PC 254–263) uses `acb.integral` and takes the real part only when the imaginary ball contains zero. For the supplied layers the continuations consist of polynomials and rational functions. Interval division must reject complex boxes containing a denominator zero. No absolute-value clipping is put inside a supposedly holomorphic callback; clipping is handled separately by real sign subdivision. This is the right architecture.

The argument is conditional on correctly enclosed inputs and on the exact profiles defined by those inputs, not on experimental uncertainty in Newton's constant. PD 90 explicitly fixes nominal constants. PC 450 sets 160-bit precision before building the certified profiles. That avoids the binary64 construction issue discussed below for the separate elliptic solver.

**A1:** I did not execute FLINT. Thus I cannot certify the printed table radii, successful termination, or the actual library's behavior from this audit. The source structure gives no sign-grid or narrow-spike counterexample. PC 505–554 deliberately uses sample-root detection and scalar optimization in the preview branch; that branch can miss paired roots or unresolved spikes and must remain labeled noncertified. The document already makes that distinction.

## 5. Binary constraint data and the undressed elliptic solver

### 5.1 Analytic dressed solution

PD 130–185 is algebraically consistent. With \(k=G/(2c^2)\), the constraint is \(\Delta\psi=-4\pi k\rho\psi^5\), the ADM-volume weight is \(\psi^5\), and proper energy uses \(\psi^6\). Confusing those last two would change the result; the implementation does not.

On support \(i\), the proposed field is \(A_iP_i+\delta_i\). Its Laplacian is \(A_i^5\Delta P_i\) after coordinate rescaling, and the density multiplier exactly cancels \((1+\delta_i/(A_iP_i))^5\). The ADM monopole is therefore \(b_i=m_i/A_i\). In a proper-mass integral the surviving tidal correction is linear in \(\delta_i\); its spherical mean is zero because the companion is harmonic over the disjoint support. This verifies the asserted exact preservation of each signed-layer proper mass for this deliberately chosen density law.

The two-body normalization produces the stated leading binding term \(-Gm_+m_-/(c^2L)\). Opposite isolated masses therefore have a **positive**, not negative, dressed defect. The cancellation-safe roots in PC 575–589 agree with PD 163–183, including the midpoint third-source distances. The hull's extra proper energy is a self-energy/internal-energy assignment, not evidence that an ordinary cold hull automatically has baryonic mass equal to ADM mass.

### 5.2 Undressed integral equation

For fixed coordinate density, subtraction about an isolated solution gives

\[
-\Delta(\psi-P_i)/d={q_i\over P_i}f_i(5+10y_i+10y_i^2+5y_i^3+y_i^4),
\quad y_i=df_i/P_i.
\]

This is the full fifth power, not a first-order Born replacement. The free-space Green sign is positive for the source \(-\Delta u\). The Legendre projection and radial Green factor cancel \(2j+1\), as PC 735–737 says. The kernel in PC 739–742 has the right powers and radial units. Translation uses the actual other-center distance and a common axial orientation. The companion's isolated field is monopolar on a disjoint support, so the incident term is exact for the intended isolated profiles.

The dimensionless source weights in PC 724–730 reproduce \(r^2dr\,q_i/P_i\). The Newton derivative \(5(1+df/P)^4\) is correct. The monopole defect in PC 808 has the right factor \(d/k\), and the cancellation-free angular-mixing expansion in PC 814–817 starts at the quadratic fluctuation term with coefficients 10, 10, 5, 1 as required.

A small reproduction at \(H=10^9\), \(L=100\), grid \(16\times6\) returned

\[
M_{\rm ADM}=-4.229746895814414\times10^{-6}\ {
m kg},\quad
\|\text{scaled residual}\|_\infty=1.39777\times10^{-13},
\]

matching PD 206. This is evidence for correct implementation of the subtracted discrete equation, not a separate continuum solve.

### 5.3 N1 — baseline precision versus tiny neutralization offset

The isolated profiles in `undressed_binary` are built using binary64 (`float`, PC 714–730). The analytic derivation requires exact joins to the bridge and exterior. Catastrophic cancellation in the inner slope and small intercept errors in the outer join mean those identities are not exact for the literal stored coefficients.

I reconstructed the outgoing affine coefficients using 60-digit Decimal arithmetic applied to the **exact stored binary64 values**, without rerunning a large solve. At the standard \(H=10^9\) optimal pocket:

- The inner rounded cap's outgoing slope `left + jump` is exactly **0.875** for its stored coefficients, rather than the intended bridge slope computed separately by `make_pocket`.
- For the outer shell, the outgoing slope is exactly 1, but its outgoing affine intercept differs from the separately stored exterior intercept \(-q\) by
  \[
  \Delta b=-8.79625454388226\times10^{-18}.
  \]
- A Schwarzschild affine intercept has mass scale \(4Ce\,\Delta b=(e/k)\Delta b\). This particular mismatch corresponds to approximately **\(-0.0236899\) kg**, whereas the sought undressed correction is about \(4.225\times10^{-6}\) kg.

This comparison does not claim that the entire composite source has exactly that net ADM error: there are multiple join discrepancies, and a discontinuity is not itself a smooth profile. It demonstrates concretely that the float-built pieces do not define the exactly matched isolated background to microkilogram accuracy. A literal piecewise interpretation would introduce unmodeled junction defects. The stored value/derivative formulas also undergo their own floating evaluation errors.

The subtraction scheme can nevertheless be a good numerical discretization of the **intended exact analytic family**. It analytically inserts the known isolated monopoles and only numerically computes the response. Errors in the response coefficients can be tiny relative to that response even when direct baseline cancellation is hopeless. This is an important merit of the method, not a reason to discard it.

However, PC 808 and 837 set the baseline monopole to the symbolic `offset`; they do not independently integrate the literal float-defined isolated density and recover that baseline. Moreover, `m_core = offset - H` (PC 717) loses sub-ULP information in small offsets while the final formula continues to add the separate offset. Thus the very small root residual certifies the subtracted discrete equation with an analytically prescribed baseline, not literal neutrality of every density produced by those float expressions.

**Required validation:** build and check the isolated joins and monopoles in high precision; retain the offset independently through all small-parameter formulas; then validate the interaction response against that background, or explicitly define the code as a discretization of exact analytic data and provide an error budget for that discretization. Do not present a tiny algebraic root residual as a full ADM error bound. The Arb spherical routine already demonstrates the appropriate high-precision construction strategy, but it is not used by this binary solver.

### 5.4 N2 — continuum and branch verification

The stated second-order trend is useful but not a certified error bound. PC 852 changes radial and angular resolution together. PC 873–875 tests a ratio below 0.4, not exact asymptotic second-order behavior or independent angular convergence. The common probe mesh is useful for comparing fields, but it is not an independent PDE residual evaluation, and a monopole can converge differently from selected point values.

Recommended independent checks are: fixed-radial angular refinement; fixed-angular radial refinement; an off-grid differential or independent integral residual; positivity beyond the collocation nodes; and high-precision control of the isolated baseline. None requires claiming uniqueness. The nonlinear signed-density equation has no automatic monotone positive-source uniqueness theorem. PD 195 correctly leaves other branches open.

For the finite-compactness example, PD 217 already describes grid differences as discretization estimates. Preserve that qualification. A residual below a fraction of \(H\) is not the same as an error bound on a much smaller tuned ADM mass.

## 6. Signed-rod dynamics and gravitational radiation

### 6.1 Kinematics and conservation

PD 223–245 distinguishes a weak-field signed-inertia force assumption from exact Born rigidity. The Fermi lapse \(N=1+aX/c^2\), endpoint proper acceleration \(a/N\), and longitudinal coordinate acceleration \(a/\gamma^3\) are correct. The domain must have \(N>0\), enforced for the specified acceleration schedule in PC 938–939.

For equal opposite lab forces, the signed negative mass indeed moves in the same velocity direction as the positive mass when their signed momenta cancel. The unequal-mass displacement expression rationalizes the usual relativistic constant-force result. Particle energy is not conserved alone; the actuator work must be included, as the text says.

The specified line energy and pressure obey

\[
\partial_X(Np)=-aE/c^2.
\]

The endpoint jumps of \(Np=Ma\) have exactly the required signs. The zero-comoving-flux energy equation is consistent with Born-rigid flow and stationary endpoint energies. This is a distributional, exotic but conserved flat-background source; it is not an equation of state or a solved accelerating pocket geometry.

### 6.2 All requested prefactors

For the rank-two STF basis, \(n_{\langle i}n_{j\rangle}n_{\langle i}n_{j\rangle}=2/3\). With \(Q_{ij}=2MLz\,n_{\langle i}n_{j\rangle}\), the quadrupole law gives

\[
P_2={8G(ML)^2\over15c^5}\dot a^2.
\]

For the rank-three basis the norm is \(2/5\). Uniform coordinate acceleration gives \(I_{ijk}^{(4)}=18MLa^2n_{\langle i}n_jn_{k\rangle}\), hence

\[
P_3={G\over189c^7}{2\over5}(18MLa^2)^2
={24G(ML)^2\over35c^7}a^4.
\]

Thus **8/15 and 24/35 are correct** in the stated slow-motion/compact-source setting.

On a light cone, \(\partial_X\tau=-J/(cND)\) and \(D\cosh\eta-J\sinh\eta=1\). These identities reduce the endpoint plus pressure source to

\[
\mathcal A=M\int{a\over ND^3}dX.
\]

At fixed \(X\), \(\partial_U=(ND)^{-1}\partial_\tau\); differentiating the integrand gives precisely

\[
\mathcal A_{,U}=M\int\left({\dot a\over N^3D^4}
-{3a^2J\over cN^2D^5}\right)dX.
\]

The pressure term is essential. Using just two accelerated point masses would not produce a conserved source or justify the same radiation formula.

The TT norm and azimuthal integration give

\[
{dE\over dUdu}={G\over2c^5}(1-u^2)^2\mathcal A_{,U}^2.
\]

In the compact instantaneous rest frame, \(\mathcal A_{,U}=ML(\dot a+3ua^2/c)\). The integrals

\[
\int_{-1}^1(1-u^2)^2du={16\over15},\qquad
\int_{-1}^1u^2(1-u^2)^2du={16\over105}
\]

recover both powers above. Weighting by \(u/c\) leaves the interference term:

\[
{dP'^z\over d\tau}={16G(ML)^2\over35c^7}a^2\dot a,\qquad
\Delta P'^z={16G(ML)^2\over105c^7}\Delta(a^3).
\]

Thus **16/35 and 16/105 are correct**, including the seven inverse powers of \(c\). Their dimensions are force and impulse respectively.

PC 977–981 implements the differentiated amplitude and TT weight; PC 1051–1057 includes \(dU=Dd\tau\) and the Lorentz transform of the flux. A fixed inertial retarded-time cut and an instantaneous midpoint cone are different integrations, as PD 275–287 correctly explains.

### 6.3 Numerical and physical qualifications

The retarded integral is exact as a leading-order-in-\(G\) source formula. Its implementation is numerical: Simpson approximation of the tiny delay integral, three Newton delay updates, finite source/angle/time quadrature, and a separate fixed-cut inversion (PC 970–1027). The specified 100 m rod has a light-crossing time negligible relative to its one-day ramps, making these approximations plausible. I did not independently reproduce the many-digit whole-trip energy or recoil. Changing quadrature order tests the dominant numerical integrations, not every approximation uniformly in arbitrary rod length or ramp duration.

The leading Minkowski source returns to its original zero total four-momentum, yet radiates positive energy at higher order in \(G\). A self-consistent source must acquire the corresponding reaction/energy corrections. PD 271 and 296 acknowledge this. One cannot infer a recoil velocity by dividing the impulse by the zero signed rest mass.

### 6.4 Finite-cycle delivery bound

PD 302–312 is correct. For future-causal positive-energy remnants,

\[
E_{\rm rem}=(M_i-\gamma H)c^2\ge c|\mathbf p_{\rm rem}|
=\gamma Hc^2|\beta|,
\]

so \(M_i\ge\gamma H(1+|\beta|)\). A backward null pulse saturates the bound; at zero speed, zero remainder saturates it. At \(\beta=0.84\) the ratio is \(\sqrt{11.5}\). Exotic negative-energy remnants are explicitly outside the future-causal assumption and are exactly the liability discussed in PD 312. There is no conservation-law loophole that removes that liability in an isolated cycle ending only in positive-energy products.

## 7. Schwarzschild/RN scattering: equations and fluxes

### 7.1 Integer-spin and Dirac equations

KD 9–25 and KC 141–182 are consistent with the \(e^{-iwt}\) convention. The Schwarzschild Regge–Wheeler potential is

\[
f[\ell(\ell+1)/r^2+2(1-s^2)/r^3].
\]

The massive scalar on RN has \(f[u^2+L/r^2+f'/r]\), whose RN correction is \(-2b^2/r^4\) inside the potential bracket. KC 155–163 and 73–77 contain that correction. The axial massive vector has \(f(L/r^2+u^2)\) and no scalar \(f'/r\) term. Spin two is correctly rejected outside neutral Schwarzschild vacuum (KC 108–109); RN gravitational perturbations cannot be obtained by simply inserting the RN lapse in the neutral spin-two equation.

The first-order Dirac matrix in KD 21–23 preserves \(|P|^2-|S|^2\). At the horizon the ingoing column \((1,0)\) has inward current 1 irrespective of the sign of \(p_+\). At infinity, writing \(m=u/(w+k)\), the columns proportional to \((1,m)\) and \((m,1)\) are eigenvectors with eigenvalues \(-ik,+ik\). The normalization in KC 57–59 makes their currents \(+1,-1\). Thus the fermion transmission is \(1/|A_{\rm in}|^2\), not \((p_+/k)/|A_{\rm in}|^2\).

For bosonic second-order waves the radial current gives horizon/infinity flux ratio \(p_+/k\), exactly KC 181. Consequently boson absorption is negative in the open superradiant band, while Dirac number absorption remains nonnegative. This is the correct distinction, not a missing sign.

The Doran et al. paper uses Painlevé–Gullstrand variables rather than literally the same two radial components. The audited system is the standard static-tetrad current-normalized form. Its asymptotic phase and conserved current, rather than a superficial component-by-component match between different tetrads, are the appropriate comparison.

### 7.2 Long-range matching

The first two far eigenvalue orders give the radial phase

\[
kr+{2w^2-u^2-wg\over k}\log r,
\]

including the gravitational massive-particle contribution and the electric term with the negative sign. KC 123 and the inverse-radius recurrences retain it. Replacing this by a finite-radius plane wave would fail near threshold. The switch from a horizon-regular carrier to the physical wave at \(r=5\) changes an irrelevant constant unit phase, not the flux.

The massless Dirac partner argument is valid because its superpotential tends to zero at both ends; it is not being incorrectly applied to a massive Dirac potential with nonzero asymptotic superpotential. Averaging the two signed-\(\kappa\) transmissions for a massive unpolarized state is correctly implemented in KC 215–220.

### 7.3 Reproduced checks

Using the current implementation with no modified files:

| Check | Result |
|---|---|
| Photon \(x=6.3681361591\), \(\ell=1\) | \(\Gamma=0.5000000000146922\), \(\mathcal R=0.4999999999853236\) |
| Dipole log slope at that frequency | 4.340822463365424 |
| Dipole log slope at \(x=8.0377506531\) | 1.0257365041704394 |
| Vector polar monopole, \(w=.2,u=.1,g=.5\) | \(\Gamma=-0.0519883083525966\), \(\mathcal R=1.0519883083389618\) |
| Neutral \(\ell=1\) polar sum, \(w=.25,u=.01\) | 0.6433447214619534 |

The last polar reflection sum is 1.3566552787088346: its absorption-plus-reflection sum is **2**, not 1, because two polar channels were summed. That is correct and should be remembered when interpreting this API.

## 8. Charged massive vector: gyromagnetism, constraint, and Jost normalization

The source paper inspected was Wang, Sampaio and Herdeiro, arXiv:1212.2197, especially its Lagrangian and radial equations (1), (3)–(5). Its nonminimal electromagnetic term is the same gyromagnetic-ratio-two term specified in KD 93. The decoupled axial equation agrees directly with KC's massive spin-one equation.

For the polar implementation, denote its state by \((t,X,U,h,H)\), with the code's `u` meaning \(U=rfW_r\), **not particle mass**. Let \(z=1/r\), \(\omega_r=w-gz\), and \(L=\ell(\ell+1)\). The algebraic physical constraint is

\[
\mathcal C=i\omega_r X-igz^2t-LzH+u_{\rm mass}^2U=0.
\]

Substituting KC 317–322 and using \(\partial_*z=-fz^2\) gives

\[
\partial_*\mathcal C=-fz\mathcal C.
\]

Thus its zero surface propagates. The term \(-igz^2U\) in the \(X\) equation is essential to this cancellation: dropping it is not the same charged vector theory. In electrovac the gyromagnetic-ratio-two equations permit the propagated Lorenz constraint used here.

Differentiating

\[
j_{\rm in}=\Im(t^*X-Lh^*H)
\]

with the implemented equations gives zero on the physical constraint surface. The horizon columns in KC 327–334 satisfy that constraint and have current Gram matrix \(p_+I\). For example, the first column has \(t=U=p_+/u_{\rm mass}\), \(X=iu_{\rm mass}+g/(u_{\rm mass}r_+^2)\), \(h=i/(u_{\rm mass}r_+)\), \(H=0\); its current is \(p_+\), including when negative. The second column is current-orthogonal and also has current \(p_+\).

At infinity the first physical column has \(t=\mp ik/u_{\rm mass}\), \(X=u_{\rm mass}\), \(U=-iw/u_{\rm mass}\). The angular column has \(h=1/\sqrt L\), \(H=\mp ik/\sqrt L\). Their current magnitudes are \(k\), with the intended incoming/outgoing signs. It follows that

\[
\sum\Gamma={p_+\over k}\|A^{-1}\|_F^2,
\qquad \sum\mathcal R=\|BA^{-1}\|_F^2,
\]

which is exactly KC 396–400. No missing factor of two occurs. KC 229–236 combines axial, polar, and monopole channels and divides by three to report a per-physical-polarization result; multiplying by the physical state count restores the full massive vector flux.

A further lightweight check of the massless limit at \(w=.25\) gave:

| Coupling | Scalar + axial massless | Polar sum at mass .01 | at .003 | at .001 |
|---|---:|---:|---:|---:|
| 0 | .6437827402896138 | .6433447214619534 | .6437432513308083 | .6437783519686413 |
| .1 | .2968859077600912 | .2968060366710911 | .2968787147100819 | .2968851084859939 |

This independently supports the charged as well as neutral longitudinal/scalar limit in this regime.

**S1:** the enlarged system includes a constraint mode. Its Jost matching column is not recursively dressed like the physical columns (KC 356–395). That is harmless in exact arithmetic on the physical solution if the constraint remains zero, but numerical leakage and the conditioning of the incoming matrix should be monitored. Report \(\mathcal C\), physical current conservation, matching-radius/order sensitivity, and matrix conditioning for difficult massive/charged modes. A neutral scalar-partner check does not test this sector. Starting the vector at finite log offset −38 rather than a controlled horizon series is also a numerical truncation, albeit extremely small for the reproduced examples.

## 9. Hawking rates and charge relaxation

KD 81–114 uses the correct RN horizon radii, temperature and chemical potential. On the weak-metric-charge branch,

\[
(g/r_+)/T_*\to4\pi q\alpha Z.
\]

The occupation denominator and superradiant transmission have the same negative sign in the open bosonic band. The stabilized Bose expression in KC 265–266 is algebraically correct on both sides. Fermion use of `expit(-x)` is correct. The zero-temperature open-band emission is not an independent channel to which an additional flat-space Schwinger rate may simply be added.

The charge drift \(-J/t_g\), jump variance \(B_Z/t_g\), linear time \(t_g/J'(0)\), and OU variance \(B_Z(0)/(2J'(0))\) follow. The jump generator uses the pre-jump charge and displacement \(Z\mapsto Z-q\), with column sums zero before replacing one normalization row (KC 664–677). The free-quark lattice has spacing 1/3 as required. Reflecting/removing outward jumps at a finite window changes the model; the reported outer-window mass and window tests are therefore necessary diagnostics, not optional decorations.

At fixed absorbed feed energy, the drift is \(A/w_f-J\). At a zero its derivative has the sign of \(x'(Z)\) because \(J>0\). Thus negative-slope branches are attracting, as KD 106 says. A stationary noisy mean need not equal the deterministic zero.

The hot and finite-mass state counts are internally consistent: charged longitudinal weak modes are counted as scalar modes in the high-energy approximation and as part of the three-polarization massive vector elsewhere. No extra division by three is missing. The neutral quark charges can be grouped by magnitude because both signs of each pair are included.

**S3 — removable-singularity edge case:** KC 267–271 uses `dw = min(temp*1e-6, (chem-mu)/2)`. This is valid only when `chem > mu`. If the near-zero-exponent branch is reached at `chem <= mu`, the step is zero or negative and the trial frequencies can violate the continuum condition. Standard finite-node cases generally do not trigger this; the helper nevertheless needs a domain-safe one-sided limit or explicit guard. This is not evidence that the quoted tables hit the bug.

**S2 — massive threshold helper:** KC 185–198 starts from `lo=min(.05, hi/2)` regardless of the supplied mass. For example, a setting with `mu=.1` causes the lower residual call at .05 to violate `w > mu`. The documented neutral threshold calculation is unaffected. A massive helper must bracket entirely above its continuum edge.

No tail bound or interval remainder is attached to the spectrum quadratures. The source honestly exposes angular/energy/tail settings and disclaims uniform validity near extremality (KD 235). The many-digit neutral roots should not be read as certified charged-spectrum accuracy. The charge stationary tables, free-QCD extrapolation, Poisson noise and independent Abelian fields are model outputs, not precision Standard Model predictions; KD 104 states substantial parts of this limitation explicitly.

## 10. Aperture, uncertain center, and launched-power instability

### 10.1 Finite-aperture trace bound

For a fixed helicity, neutral spherical absorption is a positive diagonal operator with eigenvalues \(\Gamma_j\). Restriction to a cap gives an operator whose norm is at most both its full-space norm and its trace. The helicity addition theorem yields

\[
\operatorname{tr}K_{\Omega}=h_\Omega\sum_j(2j+1)\Gamma_j.
\]

With the per-helicity cross-section convention \(\sigma=\pi\sum_j(2j+1)\Gamma_j/k^2\), KD 55–57 follows. There is no missing polarization factor. Mixtures are convex combinations. Neutrality/positivity matters: the same positive-operator proof must not be applied unchanged to a charged bosonic superradiant absorption operator.

The pupil normalization in KC 415–430 is also consistent. With \(t=(1-\cos\theta)/2\), its projected incident fractions are \((2j+1)|\int a d^j_{ss}dt|^2/\int|a|^2dt\). The residual incident norm bounds omitted absorption only by the general neutral ceiling 1. These are floating-point numerical estimates and tail inequalities, not Arb certificates; comparing 8 and 12 modes is an empirical check, not itself a proof that all omitted transmission vanishes.

### 10.2 Gaussian-center Schur bound

A Gaussian translation gives attenuation \(e^{-b(1-\mathbf n\cdot\mathbf n')}\), with \(b=k^2\sigma^2\). Cauchy–Schwarz on the positive centered kernel bounds its modulus by \(S/(4\pi)\). The full-sphere normalized row integral is

\[
\tfrac12\int_{-1}^{1}e^{-b(1-v)}dv={1-e^{-2b}\over2b}.
\]

The Schur bound in KD 195–200 is therefore correct, including the factor **2b**. It is 1 at zero displacement and behaves as \(1/(2b)\) for large uncertainty. Taking the minimum with the cap trace and full-space eigenvalue bounds is valid. KC 436–447 substitutes 1 for \(\sup\Gamma_j\); this is weaker but still valid, not an implementation of the tightest displayed ceiling.

The theorem requires a complete mode sum or a justified upper tail, not a truncated sum passed as though exact. KC 439–441 warns of this. It also requires the wave choice not to know the future random displacement. A sensor/feedback architecture that changes that conditional information needs a new residual covariance, not blind substitution of the same \(\sigma\).

### 10.3 Launched-power mass slope

Write \(\dot M=P_{\rm launch}\Gamma(M)/c^2-L(M)\). Holding launched power and photon energy fixed at trim gives

\[
\lambda=-L'(M)+{L(M)\over M}{d\log\Gamma\over d\log w},
\]

because \(w\propto M\). This verifies KD 178–182 and KC 696–717. The reproduced slopes 4.34082246 and 1.02573650 agree with the document. The positive term is physically destabilizing on a rising greybody curve; it is not an accidental sign reversal. An actuator controlling absorbed rather than launched power has a different open-loop slope.

The proportional-delay boundary remains conditional on that controller class and its linearization. It is not an impossibility theorem for every predictive, nonlinear, local, or multivariable controller.

## 11. Recoil, information, and confinement

### 11.1 Recoil and unit conversions

For independent isotropic emissions, the natural moments give

\[
\dot N=N/t_g,\quad P=\hbar A/t_g^2,\quad
D=\hbar^2B/(c^2t_g^3).
\]

Here \(D\) is the sum over three axes. Integrating the acceleration Wiener process gives \(\langle|\delta x|^2\rangle=D\tau^3/(3M^2)\), not the same expression with a second division by three. KC 739 and the recoil ceiling in KC 747 use the correct convention. The corrected 423 TeV energy conversion in KD 130 is correct.

Poisson statistics are an assumption for these values. Thermal counting correlations and charged/feed correlations can alter the noise spectrum; KD 104 and 146 acknowledge them. Their smallness for every listed observable has not been proved by this implementation.

### 11.2 Fisher bound

For the projected-wall likelihood in KD 134–137, differentiation at the center gives the score \(2\mathbf n/d\). Since \(\langle n_in_j\rangle=\delta_{ij}/3\),

\[
F={4K\over3d^2}I,\qquad \sigma_{x_i}\ge{\sqrt3d\over2\sqrt K}.
\]

The factor is correct and is **one-axis**, not three-axis RMS. Conditional track directions with independent transverse angular noise add \(2KI/(3d^2\sigma_\theta^2)\) at the center. The result assumes a stationary point, the stated likelihood, unbiased/local estimation and independent data. It is not the causal prediction error of a moving, randomly kicked source. Perfect directional precision makes the point-source likelihood singular in the familiar intersecting-ray limit; it does not grant knowledge of future emissions.

### 11.3 Itô energy hitting time

For constant \(M\), constant isotropic momentum diffusion, and time-independent conservative forces,

\[
dH={\mathbf p\over M}\cdot\sqrt{D/3}\,d\mathbf W+{D\over2M}dt.
\]

The Lorentz magnetic force does no work. A conservative electric potential cancels the deterministic kinetic-work term. For the **first continuous crossing of the energy surface** \(H=U\), stop at \(t\wedge T_U\). If the interior is bounded and the potential is bounded below, the stopped energy and momentum are bounded. The expectation identity first gives a uniform bound on \(E[t\wedge T_U]\), hence integrability and almost-sure finiteness; dominated convergence then yields

\[
E[T_U]={2M(U-H_0)\over D}.
\]

Thus the coefficient in KD 150 is correct under the stated assumptions; optional stopping is not being invoked without any integrability route. It is not a physical wall escape time. Jump noise can overshoot the surface, charge changes can change the potential energy, and damping changes the drift; each invalidates this exact formula without modification. KC 755 hardcodes the favorable \(H_0=0\) energy-work example, consistent with its output label, not a general first-passage solver.

The stationary oscillator moments, free viscous innovation variance, and overdamped radial backward equation in KD 152–164 are consistent with the same three-axis convention. The nested radial integral differentiates to \(K(T''+2T'/r)-arT'=-1\), and at zero stiffness gives \(R^2/(6K)\).

### 11.4 Force limits and their scope

The Penning condition \(\omega_c^2>2\omega_z^2\), small-parameter Paul frequency, electric impulse, and charge-averaging scaling have the correct factors. A rapidly fluctuating zero-mean charge is not a permanent signed restoring charge. A magnetic field gives no force at zero relative velocity.

The electric acceleration bound follows from the RN charge-to-mass inequality, but “architecture-independent” should be understood **within the adopted quasistatic RN mass/charge model**. Strong external fields, nonspherical horizon distortions, external support energy and alternative definitions of the central mass require a new Einstein–Maxwell analysis; RN extremality should not be asserted without those assumptions as a theorem about every externally supported electromagnetic geometry.

The direct-beam comparison is a correct momentum/total-energy budget at steady trim. It is not a comparison at equal massive-exhaust kinetic energy unless rest-mass expenditure is included, as KD 210 correctly notes.

## 12. Recommended disposition

1. **Accept the spherical variational formulas as mathematically supported**, subject to stating the global-minimum and endpoint hypotheses together. The infinite-turn and superunit-slope objections are addressed rather than evaded.
2. **Accept the geometric, affine, GW and statistical identities audited here.** In particular the requested GW fractions and seven-power momentum-flux denominator are correct.
3. **Do not label the spherical numerical values independently audited certificates on the strength of this review.** The algorithms have the right inclusion structure, but their execution and printed enclosures were not rerun.
4. **Treat undressed binary neutrality as a convergence-based numerical result for exact intended source data, not a continuum certificate.** Resolve the binary64 baseline mismatch and supply an independent error budget before attaching physical significance to its tiny tuned residual.
5. **Retain and strengthen the difficult-scattering caveats.** Add direct constraint/current diagnostics for the polar vector system and separate massive/charged/near-extremal convergence checks. The selected vector reproduction is successful, not a uniform validation.
6. **Fix the two small threshold-edge helper issues.** Neither was shown to contaminate the reported neutral examples.
7. **Keep material dynamics and propulsion conclusions conditional.** A regular constraint slice, an exotic prescribed conserved rod, and conditional information/force bounds are different mathematical objects. The current documents usually distinguish them correctly.

No worktree changes, cleanup, package installations, or remote jobs were performed for this audit.
