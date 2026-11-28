> *Archived Wave-1 independent primary-source audit produced by **Kimi** (given the raw Orion's Arm forum/article HTML saves and McCulloch 2016 / Guéron–Maia–Matsas 2006 text files, without our conclusions).*

# Independent primary-source audit: OA propellantless-drive threads and articles

## Scope, source control, and headline findings

I read every requested saved HTML file to its end, and read both supplied paper text files to their ends. Forum citations below give the thread and post ID (`pid`), the displayed date/time, and the saved filename. Dates and times are reproduced in the forum's displayed `MM-DD-YYYY` format; the saves do not establish a timezone, so I do not convert them. Article quotations are identified by article section and saved filename. The two papers are cited by equation number and page where useful.

The most important findings are:

1. **The threads did not establish an anomalous propulsion effect.** They record a recurring contest between replication/source-counting and criticism based on controls, noise, and conservation laws. The strongest control observation in the saves is Rynn's 08-05-2014 point that the Cannae article intended not to thrust also produced a reading. The strongest conservation argument is stevebowers's quotation of Greg Egan on momentum conservation, also on 08-05-2014.
2. **Attribution matters.** stevebowers reported an experiment in a vacuum chamber *without evacuating it*; he did not use the words “thermal buoyancy.” Tachyon supplied White's citation counts and later mentioned generic procedural/calculational error; he did not present an interferometer thermal-noise analysis. No requested forum save mentions DC-power-lead Lorentz forces, center-of-energy conservation, “Eagleworks,” thermal buoyancy, or thermal noise by those names. Those mechanisms are analyzed below as independent checks, not falsely attributed to posters.
3. **A closed RF cavity, a Woodward stack, or MiHsC cannot obtain sustained net thrust from internal cyclic stresses in Poincaré-invariant physics.** It must either be open to an external momentum sink or break the translation symmetry/local conservation law from which momentum conservation follows. No negative-energy condition is required merely to make an ordinary thruster work.
4. **White/Alcubierre-type warp metrics additionally require negative energy, specifically violation of the null energy condition (and hence the weak energy condition).** That is separate from, and does not override, ADM momentum conservation for an isolated asymptotically flat system.
5. **Photon, gravitational-wave, and kugelblitz drives are reaction drives:** they emit directed energy and momentum. Curved-spacetime swimming is also not a counterexample to conservation: it changes a body's motion relative to an external curved background through tidal coupling and internal work.
6. **Numerical verdicts:** McCulloch's Eq. (14) reproduces his table arithmetically; the `228 tonnes` last-second Schwarzschild black-hole figure is correct; the `1.49e15 kg` void-pocket limit is too high by a factor `2.213` for a `1 pm` radius. The `0.84c` and `0.99c` values are kinematically allowed, but OA gives no fuel-to-energy or field solution that validates their range/lifetime claims. Magnetic-coupling thrust and node lifetimes are not numerically checkable from the articles because the required fields, geometry, fuel masses, efficiencies, and loss rates are absent.

---

## 1. Chronological reconstruction of the argument

### 1.1 `tid=146`, “Harold White's warp drive and OA” (04-20-2013 through 12-19-2016)

**Opening: energy reduction versus infrastructure.** Sim Koning opened on **04-20-2013, 09:09 AM** (`pid=478`, `oa_white_tid146.html`) by asking whether White's torus should force an update to OA's void-bubble energy requirements:

> “The paper linked above suggests that a toroidal configuration would reduce the energy requirement down to a few tons. If valid, doesn't this mean that some of the information regarding void bubbles should be updated?”

Sim immediately limited the claim, noting that FTL problems other than energy remained. stevebowers answered at **12:26 PM** (`pid=480`):

> “A few tonnes-equivalent of negative mass/energy would still be very tricky to produce, even if that quantity were enough to produce a usable warp bubble. At present the amount of negative mass-energy that can be produced is vanishingly small.”

Drashner1 at **01:00 PM** (`pid=483`) quoted OA's requirement for “massive external generation facilities and multi-solar mass instrumentalities” and distinguished the energy in a bubble from the infrastructure needed to create it. His evidential position was:

> “White type warp drive doesn't seem to have enough experimental or other backing to indicate that it is clearly the way that a warp drive would be done or that such would require significantly less mass, energy, and infrastructure than what we describe…”

**The “killer downside” subthread.** On **04-21-2013, 01:37 AM** (`pid=485`), Sim asked whether radiation accumulated by a warp bubble would affect subluminal void ships. Drashner1 answered at **02:23 AM** (`pid=486`) that the discussed effect was explicitly FTL, that OA's external bubbles are picometric and never switch off, and that the popular article lacked “hard numbers nor formulae.” Sim supplied the actual paper at **02:44 AM** (`pid=488`). After reading it, Drashner1 at **08:50 AM** (`pid=497`) again said the flash was a superluminal issue and emphasized the tiny external cross-section. This is a thread participant's interpretation, not an independent validation: cross-section changes fluence, but the assertion that captured particles cannot receive large energy merely because a warp drive does not accelerate the ship conventionally is not a derivation from the metric.

**White's velocity-multiplier interpretation.** On **05-08-2013, 12:05 PM** (`pid=717`, `oa_white_tid146_p2.html`), Sim quoted White's proposed operational concept, including the exact relation and example:

> “When active, the field’s boost acts on the initial velocity as a scalar multiplier resulting in a much higher apparent speed, `<veff>= γ vi`…”

and:

> “assume the spacecraft heads out towards Alpha Centauri and has a conventional propulsion system capable of reaching 0.1c. The spacecraft initiates a boost field with a value of 100 which acts on the initial velocity resulting in an apparent speed of 10c.”

On **05-10-2013** Drashner1 (`pid=748`) corrected Sim's wording from “2 times” to `.2c` becoming `20c`; Sim (`pid=757`) acknowledged the error. These are quotations of a proposed interpretation of a metric, not experimental demonstrations of a multiplier.

**Citation counting and missing replication.** Tachyon's **06-06-2013, 04:12 PM** post (`pid=1018`) is the requested White citation-count source. He listed four distinct points: dependence on the Chung–Freese metric, citation count, absence of reported replication, and unresolved causality/non-unitarity. Exact quotations:

> “2. The article is cited only once in INSPIRE-HEP, by a publication from the same institute, indicating it's not well read/accepted”

> “3. The experiment described in the paper should be fairly simple to do. There are no reports of the experiment being successfully replicated.”

> “Alcubierre's original paper, by contrast, was cited 136 times and there have been numerous follow-on papers. This implies that most people in the field don't take White's idea seriously.”

> “BTW, the Van Den Broeck paper/metric on which OAUP's current warp drives are based have been cited 32 times.”

Thus the historical counts are **1 (same-institute citation), 136, and 32**, as reported by Tachyon on that date—not independent current bibliometric measurements. He also said:

> “None of these items completely rules out this model…”

That qualification is important. Citation counts measure attention/acceptance, not metric correctness or experimental noise. The substantive objections are the model dependence, lack of replication, and unresolved pathologies.

**On/off interferometer reading and error suspicion.** Dalex reported on **12-30-2013, 09:13 AM** (`pid=4611`, `oa_white_tid146_p3.html`):

> “So first results are in and well, there is a difference between field turned on and off but it's extremely small.”

Tachyon replied on **02-07-2014, 08:08 PM** (`pid=5264`):

> “As with the recent superluminal neutrinos report, this is much more likely to be a procedural or calculational error than an actual effect.”

No noise budget, fringe data, temperature spectrum, or control calculation is given in either post. The saved record therefore supports “tiny reading plus suspicion of error,” not a demonstrated thermal-noise explanation.

**2016 distinction between EmDrive and interferometry.** On **12-18-2016** AmrlKJaneway asked whether popular reporting had conflated two different things (`pid=28320`). stevebowers at **10:20 PM** (`pid=28328`) said White had tested a warp-field interferometer on microwave cavities and “reported some minor effects,” while apparently avoiding use on the EmDrive itself. This does not turn an optical phase reading into a thrust measurement. AmrlKJaneway closed the substantive exchange on **12-19-2016** (`pid=28344`) by accepting that they were different subjects.

Other posts in the full thread provide source links rather than new controls: Sim Koning supplied interviews and papers (`pid=619`, `924`, `1091`, `1545`), Tachyon discussed analogue metamaterial metrics (`pid=621`), stevebowers mentioned relativistic beaming and Unruh temperature (`pid=517`), and iancampbell asked about Jupiter-scale positive and negative energies (`pid=1173`). An analogue metamaterial can reproduce an optical metric without supplying the Einstein-equation stress tensor of a real warp spacetime.

### 1.2 `tid=1075`, “The Emthruster: Thrust without reaction?” (08-03-2014 through 05-06-2015)

**Initial advocacy and the replication argument.** radtech497 opened on **08-03-2014, 10:16 AM** (`pid=8864`, `oa_emdrive_tid1075.html`), describing an eight-day NASA/JSC test of “a very small” microwave-cavity thrust and citing a Chinese experiment. stevebowers at **05:58 PM** (`pid=8865`) said most commentators expected experimental error, while allowing that it could be important. radtech497 at **06:39 PM** (`pid=8867`) called success a “big if” but thought “the two independent papers” strengthened the case.

kch49er at **06:42 PM** (`pid=8868`) asked whether emitted microwaves would merely make a photon drive. radtech497 at **07:17 PM** (`pid=8870`) gave the operational definition later repeated in the discussion:

> “Perhaps it is not a ‘true’ reactionless drive, since it seems to act on the quantum vacuum (I think). However, the engine is a sealed unit with no exhaust ports… Since its thrust is created and exerted within the device itself, rather than through interactions with the surrounding medium, I think it might qualify as a reaction-less drive for all practical purposes.”

That is a statement about a sealed housing, not a demonstration that cavity + field + power system is an isolated momentum-conserving system. Dalex at **07:40 PM** (`pid=8871`) bet on experimental error but allowed for independent institutional replication. radtech497 on **08-04-2014, 06:30 AM** (`pid=8887`) interpreted the Chinese paper, Shawyer's tests, and NASA's apparatus as replication. Drashner1 (`pid=8890`) considered small-thrust uses; iancampbell (`pid=8897`) distinguished propellantless operation from literal reactionlessness.

**The Cannae null-article control.** Rynn's **08-05-2014, 12:20 AM** post (`pid=8902`) is the crucial control quotation:

> “My money is on experimental error given that they report that their negative control also produced thrust:”

Rynn then quoted the conference report:

> “Thrust was observed on both test articles, even though one of the test articles was designed with the expectation that it would not produce thrust. Specifically, one test article contained internal physical modifications that were designed to produce thrust, while the other did not (with the latter being referred to as the ‘null’ test article)”

The supplied HTML does not itself use the phrase “null-slot.” The supplied McCulloch paper identifies row C1 as the Cannae drive and says Fetta attributed the effect to grooves while a later NASA test found that “the grooves made no difference to the thrust.” Together these sources support identifying this as the **Cannae null-slot/groove control issue**. Logically, it directly refutes grooves/slots as the necessary cause of that reading; it is also a warning that a common experimental systematic can mimic the intended effect. It is not, by itself, a control disproving every conceivable cavity mechanism.

**Momentum versus sealed-box terminology.** stevebowers at **02:14 AM** (`pid=8904`, `oa_emdrive_tid1075_p2.html`) stated:

> “Photon drives aren't reactionless drives, since photons carry momentum, if not mass.”

He noted that the Cannae/EmDrive/Shawyer devices were supposed to have no net directional photon emission and quoted Greg Egan's objection that Shawyer's explanation evaded:

> “a fatal objection to Shawyer's proposed space drive, namely that it violates the conservation of momentum.”

This is the thread's clearest conservation-law argument. It is stronger than radtech497's sealed-housing definition because it includes the electromagnetic field and asks where opposite momentum goes.

The thread then detoured into antimatter propulsion. iancampbell (`pid=8913`) called photon drives functionally propellantless and noted neutrino losses; Drashner1 at **09:09 AM** (`pid=8915`) said a photon drive needs “something like 300+ MW of energy needed to generate a single pound of thrust IIRC.” That recollection is numerically wrong by about `4.45` if “pound” means pound-force: `P = Fc` gives **1.3335 GW per lbf**, while **299.79 MW per newton** is the correct mnemonic. stevebowers (`pid=8918`) cited a beamed-core effective exhaust speed of `0.69c`; subsequent posts (`pid=8922` through `8958`) concerned OA setting history, not EmDrive evidence.

**Air versus vacuum.** stevebowers on **08-07-2014, 11:55 AM** (`pid=8959`, `oa_emdrive_tid1075_p3.html`) reported:

> “the experiment was conducted in a vacuum chamber, but without evacuating the air. This appears to be due to the fact that they couldn't get their instrumentation to work in a vacuum.”

That permits air-mediated artifacts, including convection and thermally driven buoyant flow, but the post neither names nor quantifies thermal buoyancy. stevebowers linked another skeptical article on **08-11-2014** (`pid=9068`).

**Late revival.** wesleybruce on **05-02-2015, 04:31 PM** (`pid=13793`) argued that quantum mechanics/relativity incompatibility was a loophole, cited Casimir technology, and said a correct theory was not necessary for a device to work. That last general statement is true, but neither an incomplete quantum-gravity theory nor the existence of Casimir forces supplies the missing momentum flux. ai_vin added a popular-analysis link on **05-06-2015** (`pid=13847`).

### 1.3 `tid=1493`, “Warp and Reactionless drive topic” (04-28-2015 through 05-03-2015)

This thread began before the late posts in `tid=1075`, so the discussions overlap in real time.

viperzerofsx opened on **04-28-2015, 02:21 AM** (`pid=13721`, `oa_emdrive_tid1493.html`):

> “it seems Reactionless drives keep passing tests their put under. I was under the impression that there where serious control issues in early tests but I don't know if that has been resolved.”

Rynn at **02:48 AM** (`pid=13722`) dismissed the web story's provenance and wanted a direct NASA announcement. Drashner1 at **03:51 AM** (`pid=13723`) argued that an apparent FTL phenomenon need not be a usable warp drive, and at **04:46 AM** (`pid=13727`) asked what experiments had actually been done and why an effect inside a device implied transportation of a ship. stevebowers at **04:59 AM** (`pid=13728`) stated OA's setting assumption but said neither White nor Shawyer had achieved it. Tachyon on **04-29-2015** (`pid=13751`) invoked extraordinary evidence and the OPERA neutrino precedent.

On **05-01-2015, 07:17 AM** (`pid=13778`), four made the strongest replication-counting claim:

> “Notably, NASA has confirmed the findings of reactionless thrust in a vacuum…”

and:

> “I think there's a strong chance the findings are true- it's not like the OPERA FtL neutrino anomaly, in which it was only measured by one team.”

four also repeated `130`-year stopping and `92`-year flyby mission estimates. Those mission numbers are not reconstructable from the saved post because thrust, vehicle mass, power history, and acceleration profile are absent.

stevebowers at **08:04 AM** (`pid=13780`) replied:

> “The effects observed are so small that they fall roughly within the error bars of the equipment…”

radtech497 at **08:44 AM** (`pid=13781`) said a real effect would have implications over OA's long future, but explicitly conditioned this on it not being “just noise.” Drashner1 (`pid=13783`) recommended waiting; stevebowers (`pid=13786`) compared a possible long development time to monopoles and wormholes. Tachyon on **05-02-2015** (`pid=13792`, page 2) challenged nasaspaceflight.com's reputation and linked other commentary. This is source-quality criticism, not an additional experimental control.

Finally, viperzerofsx on **05-03-2015, 05:19 AM** (`pid=13801`) supplied the thread's entire substantive Woodward discussion:

> “anyway I kinda always thought that if any reaction less drive turned out to be real it would have been Woodward's since at least that one didn't come from a shady source. (not endorsing reaction less drives FYI)”

That is provenance-based relative confidence, not a Mach-effect derivation or measurement audit.

### 1.4 `tid=2513`, “EmDrive Space Engine Passes Peer Review” (11-23-2016 through 11-28-2016)

Stardust opened on **11-23-2016, 12:32 PM** (`pid=27811`, `oa_emdrive_tid2513.html`) with links to the peer-reviewed paper and popular coverage. Drashner1 at **01:32 PM** (`pid=27813`) retained “wait and see” and separated the existence of an effect from whether it could propel a spacecraft, reach significant velocity, or outperform conventional propulsion. stevebowers at **02:41 PM** (`pid=27815`) called the thrust tiny and compared its power demand to a photon drive.

iancampbell on **11-27-2016, 10:41 AM** (`pid=27857`) reasoned conditionally that a real unknown principle might be improved empirically and emphasized power-supply mass. Rynn at **10:34 PM** (`pid=27864`) gave the most extensive late error list, reporting the opinion of physics friends:

> “It mentions possible variables like out-gassing, wind and seismic activity but doesn't do much to measure and characterise them. The measurements are more sensitive than the machine is capable of, the statistics are apparently problematic, they only have three hours of data despite months of testing and the journal has an impact factor of 1.2!”

The experimental points are outgassing, wind, seismic coupling, sensitivity, statistics, and limited data. Impact factor and speculation about prior rejection are publication-quality heuristics, not physical controls. selden on **11-28-2016, 09:52 PM** (`pid=27881`) summarized the signal-to-background problem:

> “If it exists, it's so tiny that it's going to be extremely difficult to separate it from all the background effects.”

### 1.5 `tid=2644`, “Schwarzschild Kugelblitz Drive; any reason it's not in OA?” (01-19-2017 through 01-20-2017)

AmrlKJaneway opened on **01-19-2017, 09:17 PM** (`pid=29134`, `oa_kugelblitz_tid2644.html`) by asking why an OA civilization able to make black holes did not use this drive. Rynn at **10:09 PM** (`pid=29135`) linked an earlier discussion and said the speculative engineering would enable better OA systems anyway.

Drashner1 on **01-20-2017, 04:06 AM** (`pid=29140`) identified four engineering gaps: the forward Dyson cap's force direction; capturing and accelerating a proton-scale object with the mass of “two Empire State Buildings” from `20 mi`; waste heat and cooling mass; rising Hawking output and final evaporation; and the need either for reaction mass or a photon drive. These are mostly engineering objections, not conservation-law prohibitions. A mirror/cap can in principle produce net momentum by making radiation anisotropic. Also, a `40–60%` heat-engine figure is not a fundamental thermodynamic maximum: the Carnot bound is `1 - T_c/T_h`, although practical absorption, cooling, and reflector losses can be severe.

stevebowers on **01-20-2017, 06:15 AM** (`pid=29142`) supplied the requested number:

> “Jim Wisniewski's Hawking Radiation calculator says that a black hole with one second left to live still contains 228 tonnes of mass energy; this will be radiated away over the course of that second, getting brighter all the time.”

He interpreted the cap as a possible Shkadov-like radiation-pressure thruster. The numerical check below confirms `228` metric tonnes under the standard semiclassical Schwarzschild formula.

### 1.6 Controls/errors versus momentum and bibliometrics: exact allocation

The requested categories do **not** all appear as poster arguments in these saves. The accurate allocation is:

- **Cannae null-slot/null article:** Rynn, 08-05-2014 (`1075/8902`), quoted both articles producing thrust. McCulloch's paper separately says grooves made no difference.
- **Vacuum versus air:** stevebowers, 08-07-2014 (`1075/8959`), said the chamber was not evacuated. Thermal convection/buoyancy is a physically reasonable inference, not a quoted poster calculation.
- **Outgassing, wind, seismic noise, statistics, data quantity:** Rynn, 11-27-2016 (`2513/27864`); generic background separation by selden (`2513/27881`).
- **Tiny on/off White reading:** Dalex, 12-30-2013 (`146/4611`); procedural/calculational suspicion by Tachyon (`146/5264`). Neither supplies thermal-noise evidence.
- **White citation counting:** Tachyon, 06-06-2013 (`146/1018`): `1`, `136`, and `32`, with the explicit caveat that these do not rule out the model.
- **Replication/source counting:** radtech497 (`1075/8867`, `8887`), four (`1493/13778`), source-provenance arguments by Rynn and Tachyon, and journal impact factor by Rynn.
- **Momentum conservation:** stevebowers quoting Egan (`1075/8904`). McCulloch's paper repeatedly invokes momentum, but its implementation is independently criticized below. OA's Reactionless Drives article has its own momentum claim.
- **DC-lead Lorentz force, thermal buoyancy by name, interferometer thermal noise by name, and center-of-energy conservation:** **absent from all requested forum saves**. They must not be back-attributed to any handle.

---

## 2. Conservation laws: the common first-principles test

For an isolated Poincaré-invariant system, spatial translation symmetry gives conserved momentum. Equivalently, define the center of energy

\[
X_E^i=\frac{\int x^iT^{00}\,d^3x}{\int T^{00}\,d^3x},\qquad
\frac{dX_E^i}{dt}=\frac{c^2P^i}{E}.
\]

An initially stationary isolated device with `P=0` cannot move its center of energy by cycling internal parts. Internal oscillations and transients are possible; sustained center-of-energy acceleration without a momentum/energy flux is not. **No forum poster used this center-of-energy formulation; it is an independent restatement of the same conservation issue.**

In GR the local equation is

\[
\nabla_\mu T^{\mu\nu}=0.
\]

If `ξν` is a Killing vector, then `Jμ = Tμν ξν` obeys `∇μJμ=0`. Arbitrary curved spacetimes need not have a global time or space translation Killing vector, so global totals are not always definable. But OA's blanket inference—

> “mass-energy and momentum are not globally conserved in GR (since it's impossible to unambiguously define their totals)”

—does **not** apply to an isolated spacecraft in an asymptotically flat spacetime. There ADM energy-momentum is well-defined, and with no flux through the sphere at infinity, schematically,

\[
\frac{dP^i_{\rm ADM}}{dt}=0,
\qquad
P^i_{\rm ADM}=P^i_{\rm ship}+P^i_{\rm fields}+P^i_{\rm bubble}+P^i_{\rm external}.
\]

Radiation, gravitational waves, fields, supports, power leads, air, or another external body can carry the balancing flux. Violating an energy condition does not suspend this accounting.

The relevant energy conditions are

\[
\text{WEC: }T_{\mu\nu}u^\mu u^\nu\ge0
\quad\text{for every timelike }u,
\]

\[
\text{NEC: }T_{\mu\nu}k^\mu k^\nu\ge0
\quad\text{for every null }k.
\]

NEC violation implies WEC violation by continuity. Ordinary rockets, photon rockets, RF cavities, piezoelectric stacks, and spacetime swimmers do not need such a violation. Standard warp metrics do.

---

## 3. Scheme-by-scheme field-theory and GR audit

### (a) Shawyer / Eagleworks RF-cavity EmDrive

**What must break.** For a genuinely isolated cavity + electromagnetic field + power source in flat spacetime, sustained net thrust requires at least one of the following:

1. **Failure of isolation:** opposite momentum goes to air, supports, DC leads, thermal radiation, outgassing, emitted RF, or another external body.
2. **Failure of Maxwell/Einstein local energy-momentum conservation** as applied to the complete system.
3. **Failure of spatial translation invariance**, for example a physically specified external medium or preferred-frame field that absorbs momentum.

No energy-condition violation is necessary or helpful by itself. The quantum vacuum of standard flat-spacetime QFT is homogeneous and Lorentz invariant; naming it does not specify a momentum sink. Casimir forces between cavity parts are internal and their sum, including field momentum, cannot accelerate the isolated center of energy.

A time-averaged closed resonant mode can exert different local Maxwell stresses on different walls while the net force remains zero after transients. Different group velocities or radiation-pressure slogans do not evade the stress-tensor integral. If there is net directional radiation, the device is an ordinary photon rocket with `F ≤ P/c` for radiated power `P`.

**Independent control physics not quantified in the threads.** Thermal air effects can be modeled only with geometry and temperature data. A density-change buoyancy scale is

\[
\Delta F_b\sim \rho_{\rm air}gV\beta\Delta T,
\]

while convective forces and thermal expansion of the pendulum are geometry dependent. A real vacuum removes air currents but not outgassing, thermal drift, radiation pressure, electromagnetic forces, or seismic coupling.

For an unshielded lead,

\[
\mathbf F=I\,\mathbf L\times\mathbf B.
\]

For scale only—not as a reconstruction of the NASA wiring—`I=1 A`, `L=0.1 m`, and Earth's-field-scale `B=50 μT` give `5 μN`; `10 A` gives `50 μN`, comparable to the reported tens of micro-newtons. Closely paired return conductors can cancel most of this, but asymmetry, gradients, and AC fields require controls. **No requested poster made this calculation.**

**Energy-growth diagnostic.** If a claimed constant ratio `F/P` exceeds `1/c`, then at `v>P/F` the mechanical power `Fv` exceeds the input power `P`. This is not a stand-alone proof when stored rest energy is being consumed, but a model must then specify the changing mass-energy and all radiation. McCulloch's Shawyer S1 row gives

\[
F/P=0.016/850=1.882\times10^{-5}\ {\rm N/W},
\]

or `5643` times the ideal photon ratio, with `P/F=53.1 km/s`. A constant-mass, constant-input-power reactionless drive sustaining that ratio past this speed would have an unexplained energy source.

### (b) Woodward Mach-effect piezoelectric mass-fluctuation thruster

The only requested OA thread evidence is viperzerofsx's provenance-based remark on 05-03-2015; no waveform, thrust, power, mass fluctuation, or control data are supplied.

In standard GR a piezoelectric stack is an open electromagnetic/mechanical system while powered, but that does not make its total momentum nonconserved. Energy entering the stack, elastic stresses, electromagnetic field momentum, thermal radiation, and any gravitational radiation must all be included. A variable effective inertial mass does not create momentum: for an open body, the general balance is

\[
\frac{d\mathbf p}{dt}=\mathbf F_{\rm ext},
\qquad
dP^\mu_{\rm total}=\text{flux through the boundary}.
\]

A genuine Machian coupling to distant matter could make the external universe part of the system, but then a complete covariant action must show the reciprocal momentum flux and reproduce GR in tested limits. For sustained free-space thrust with no exhaust, the proposal must therefore either **break asymptotic isolation/translation invariance by coupling to a specified external field or matter distribution**, or **break ADM/local momentum conservation**. No WEC/NEC violation is specifically required. A thrust-stand reading alone can be a conventional oscillatory or thermal force rectified by the apparatus.

### (c) McCulloch Quantised Inertia / MiHsC

**Primary-source claims and equations.** The supplied text is arXiv `1604.03449v1`, marked **6 Apr 2016**, with manuscript date **April 13, 2016**. McCulloch explicitly recognizes the standard problem:

> “There is no explanation for this behaviour in standard physics because it violates the conservation of momentum…”

His modified inertia, Eq. (1), is

\[
m_i=m\left(1-\frac{2c^2}{|a|\Theta}\right)
   =m\left(1-\frac{\lambda}{4\Theta}\right),
\]

where `Θ` is twice the Hubble distance. The earlier cavity force, Eq. (2), is

\[
F=-\frac{PQL}{c}\left(\frac1{w_s}-\frac1{w_b}\right).
\]

The paper then assumes `p=mv` for cavity photons, Eq. (3):

\[
\frac{\partial(mv)}{\partial t}=0
=m\frac{\partial v}{\partial t}+v\frac{\partial m}{\partial t},
\]

and derives Eq. (5), `F=-c² ∂m/∂x`. A six-direction average over cavity dimensions leads to Eq. (14):

\[
\boxed{
F=-\frac{6PQL}{c}
\left(\frac1{L+4w_s}-\frac1{L+4w_b}\right)
}
\]

with thrust toward the narrow end for `w_s<w_b`.

The paper is unusually explicit about its controversial assumptions:

> “This proposal predicts the observations quite well, but makes two controversial assumptions. For example that the inertial mass of photons is finite (in defence of this, they do carry momentum) and varies in line with MiHsC, and that the speed of the light is changing in the cavity.”

It also claims:

> “More than eight tests in four independent labs have shown that when microwaves resonate within an asymmetric cavity an anomalous thrust is generated…”

**What must break.** A mirrored box's total energy contributes `U/c²` to the box's inertia, but individual photons remain massless with `E=pc`; carrying momentum does not imply finite rest mass. Equation (3)'s `p=mv`, position-dependent photon inertia, and variable local light speed are not consequences of standard electrodynamics. More decisively, McCulloch's discussion says a mass change “violated the conservation of momentum” and then applies a force to restore it, but does not include the equal-and-opposite momentum of whatever exerts that force. An internal force cannot be the net thrust of the complete isolated system.

A viable MiHsC completion would need a covariant action with a **physically specified horizon/Unruh/cosmological field that breaks exact flat-spacetime translation symmetry and accepts the opposite momentum**, together with the modified local Lorentz/photon kinematics. Otherwise it violates total momentum conservation. Merely saying “to conserve momentum the cavity must move” transfers the problem rather than solving it. No particular WEC/NEC violation is the essential requirement.

**Arithmetic check.** Substituting the paper's tabulated `P,Q,L,w_b,w_s` into Eq. (14) gives:

| Experiment | Recomputed Eq. (14) | Paper's rounded prediction | Paper's observed value |
|---|---:|---:|---:|
| S1 | 3.8396 mN | 3.8 mN | 16 mN |
| S2 | 148.952 mN | 149 mN | 80–214 mN |
| C1 | 7.3452 mN | 7.3 mN | 9 mN |
| B1 | 0.23480 mN | 0.23 mN | 0.091 mN |
| B2 | 0.57370 mN | 0.57 mN | 0.05 mN |
| B3 | 0.10856 mN | 0.11 mN | 0.055 mN |
| B4v | 0.63867 mN | 0.64 mN | 0.03 mN |
| T1 | 0.016732 mN | 0.02 mN | 0.02–0.11 mN |

So the table is arithmetically faithful. It is not independent confirmation: B2 and B4v are high by factors `11.5` and `21.3`, respectively; S1 is low by `4.2`; experimental error bars are not supplied; and the acknowledgment says cavity proportions were estimated from photographs. Also, physical `Q=ωU/P_loss` is not literally just “the number of trips,” so multiplying a one-way expression by `Q` is a model approximation, not an exact cavity derivation. The absence of fitted numerical parameters does not validate the six-direction averaging or the premises about photon mass.

### (d) White's warp-field interferometer and warp metric

**Interferometry is not propulsion.** An interferometer measures optical phase, for example

\[
\Delta\phi=\frac{2\pi}{\lambda}\Delta({\rm OPL}).
\]

A genuine gravitational length change, air refractive-index change, vibration, thermal expansion, or electronics drift can all produce a phase difference. Even an uncontested phase shift would not by itself demonstrate net thrust, a self-supporting warp bubble, or the stress tensor required by Einstein's equation.

The requested thermal-noise issue is absent from the posts, but the necessary control equation is straightforward. For a Michelson arm of length `L` and expansion coefficient `α`,

\[
\Delta\phi_{\rm thermal}\simeq\frac{4\pi L\alpha\Delta T}{\lambda}.
\]

For scale only, `L=0.1 m`, `α=23×10⁻⁶ K⁻¹` (aluminium), and `λ=633 nm` mean a `2π` fringe-scale shift for `ΔT≈0.138 K`. This is not a reconstruction of White's apparatus; it shows why a temperature spectrum and common-mode rejection data are indispensable. Tachyon's citation counts cannot substitute for those data, and neither can Dalex's “extremely small” on/off statement identify the cause.

**Warp energy condition.** For the Alcubierre form

\[
ds^2=-c^2dt^2+[dx-v_s f(r_s)dt]^2+dy^2+dz^2,
\]

the Einstein tensor implies negative energy for Eulerian observers. Writing `β_s=v_s/c`, the standard expression is

\[
T_{\mu\nu}u^\mu u^\nu
=-\frac{c^4\beta_s^2}{32\pi G}
\left[\left(\frac{\partial f}{\partial y}\right)^2+
      \left(\frac{\partial f}{\partial z}\right)^2\right]<0.
\]

Thus a physically realized standard warp bubble must **violate WEC and NEC** (and evade or satisfy a consistent generalization of quantum inequalities). White's claimed positive-energy/Chung–Freese route must supply an explicit covariant stress-energy tensor and show how it avoids this result and the causality/non-unitarity concerns Tachyon listed.

For a *subluminal* bubble used as a drive, NEC violation alone is still insufficient: the complete asymptotically flat solution must also conserve ADM momentum or show the external momentum flux. A metric ansatz with a prescribed `v_s(t)` is not yet a dynamical propulsion solution.

### (e) Photon rocket, gravitational-wave rocket, and Schwarzschild kugelblitz drive

These schemes need **no broken conservation assumption and no energy-condition violation**. They work precisely because radiation carries momentum:

\[
E_\gamma=pc,\qquad F_{\rm photon}=\frac{P_{\rm directed}}c.
\]

For gravitational waves, the weak-field quadrupole power is

\[
P_{\rm GW}=\frac{G}{5c^5}
\left\langle\dddot Q_{ij}\dddot Q^{ij}\right\rangle,
\]

and an anisotropic directed emission pattern gives momentum flux of order `P_GW/c`. The ship loses mass-energy; these are propellantless only in the limited sense that no stored material exhaust particle is required.

For an uncharged, nonrotating Schwarzschild black hole, using the standard semiclassical evaporation relations,

\[
t_{\rm ev}=\frac{5120\pi G^2M^3}{\hbar c^4},
\qquad
P_H=\frac{\hbar c^6}{15360\pi G^2M^2},
\qquad
\frac{dM}{dt}=-\frac{P_H}{c^2}.
\]

At `t_ev=1 s`, inversion gives

\[
M(1{\rm \ s})=228{,}231.7\ {\rm kg}=228.232\ {\rm tonnes}.
\]

Therefore stevebowers's **228 tonnes is correct** under this model. Additional checks are:

- total remaining energy: `Mc² = 2.051×10²² J`;
- average power over that last second: `2.051×10²² W`;
- instantaneous power at the one-second mark: `6.837×10²¹ W` (the average is three times this because power rises as `t⁻²ᐟ³`);
- Schwarzschild radius: `3.390×10⁻²² m`;
- Hawking temperature: `5.376×10¹⁷ K`;
- last-second energy in TNT units: about `4.90 million megatons`.

These values confirm Drashner1's concern that output rises steeply. The exact final second is semiclassically uncertain near the Planck scale and particle-species coefficients can alter constants, but not the `M³` lifetime scaling over the macroscopic part of the evaporation.

A Dyson cap/Shkadov-like reflector can generate thrust by making emission anisotropic, with ideal radiation-pressure scale `F∼ηP_H/c`; absorption and re-emission, reflector survival, cooling, capture, and the gravitational containment system determine `η`. The OA thread does not provide those quantities. No reactionless miracle is needed.

### (f) Wisdom / Guéron–Maia–Matsas curved-spacetime swimming

The supplied Guéron–Maia–Matsas text is arXiv `gr-qc/0510054v2`, **10 Jan 2006**, discussing Wisdom's 2003 effect. It distinguishes slow “space swinging” in a Newtonian tidal field from fast relativistic “spacetime swimming.” In Schwarzschild coordinates,

\[
ds^2=f(r)c^2dt^2-f(r)^{-1}dr^2-r^2d\Omega^2,
\qquad f(r)=1-\frac{2GM}{c^2r}.
\]

The high-frequency deformation relation is `dr₀≈Xdl+Ydα`, and a cycle gives their Eq. (9):

\[
\Delta^Rr_0\approx
\oint_{\partial S}
\left(\frac{\partial Y}{\partial l}-\frac{\partial X}{\partial\alpha}\right)
dl\wedge d\alpha.
\]

The displacement is a geometric phase, leading at order `G/c²`; it vanishes in flat spacetime. In the weak-field, small-tripod regime its scale is

\[
\Delta r\sim \frac{GM}{c^2r}\left(\frac lr\right)^2
\times(\text{mass/angular factors})\,\Delta\alpha\,\Delta l.
\]

The paper finds `Δλ ≪ Δl` for the proper displacement and gives the work estimate, Eq. (11),

\[
W\approx\frac{(m_0+3m_1)GM\,\Delta^Rr_0}{f_0r_0^2}.
\]

Most importantly for a propulsion interpretation, it says:

> “even far away from it, we do not expect the tripod to be able to climb upwards the space.”

**No conservation law or energy condition must break.** The central mass and curved field are external to the swimmer and break spatial translation symmetry. Tidal forces do work during noncommuting strokes; the complete system includes the central body's recoil and field energy-momentum. A nonzero displacement *relative to a reference geodesic* is not the same as creating total momentum or translating an isolated center of energy in flat spacetime. To turn this into sustained net thrust in asymptotically flat empty space without external coupling, one would have to omit backreaction or violate ADM momentum conservation—the paper does neither.

### (g) OA Displacement Drive / Halo Drive / Void Ship / Void Bubble

The articles openly assume exotic metric engineering. Reactionless Drives says:

> “Like wormholes, warp drives require negative stress energy tensor fields to maintain the warp drive.”

It quotes

\[
E=-\frac1{12}v^2\left(\frac R\delta+\frac\delta{12}\right)
\]

and a lapse-dependent thickness bound

\[
\delta\lesssim10^2(v/c)\,l\,A_0.
\]

As printed, the energy equation omits the units/conversion factors and definitions needed for an SI numerical calculation; no complete metric stress tensor, `R`, `δ`, lapse, or generation efficiency is supplied. The required fundamental break is **WEC/NEC violation**, with an additional quantum-stability/backreaction solution. For sustained thrust, the complete system must also satisfy ADM momentum balance.

OA attempts that balance as follows:

> “In fact the momentum gained by the spacecraft with displacement, halo, and void drives is stored in the void bubbles, and when the void bubbles are turned off the momentum is left with the mass that was inside them.”

That is a possible bookkeeping assertion only if a defined bubble momentum is included in the total; it is not a derivation. If the bubble carries `-p` while the ship carries `+p`, the total can remain zero, but the metric must actually supply the corresponding stress-energy and flux. Saying that velocities are set “between metrics” does not remove this requirement.

**Magnetic coupling.** The articles say displacement nodes are “magnetically linked to the vessel” and Halo Class I/II nodes use magnetic fields, with Class II adding gravity. Electromagnetism does not provide an exemption from momentum conservation:

\[
\mathbf f=\rho\mathbf E+\mathbf J\times\mathbf B,
\qquad
\mathbf g_{\rm EM}=\epsilon_0\mathbf E\times\mathbf B
=\frac{\mathbf S}{c^2}.
\]

Mechanical and field momentum obey a single continuity equation involving the Maxwell stress tensor. A magnetic link can transmit force between node and hull, but internal node + hull + field forces cannot accelerate their common center of energy. No magnetic moments, field strengths, currents, distances, node masses, or thrust per node are given, so **magnetic-coupling thrust is numerically unverifiable**. Similarly, Halo Class II gravitational free-fall compensation can be exact only locally; an extended hull generally has residual tides. A point-estimate scaling would be `M_node∼a d²/G`, but the article supplies neither `d` nor an external ADM mass for the nodes.

---

## 4. Numerical audit of the OA article claims

### 4.1 `0.84c`, `0.98c`, and `0.99c`

Displacement Drive says routine craft rarely exceed `0.84c`, while theoretical performance reaches at least `0.98c`. Halo Drive repeats routine `0.84c` and says fast trips reach `0.99c`. These velocities are below `c`, so they do not themselves violate relativity. Their ordinary special-relativistic scales are:

| Speed | Lorentz factor `γ` | Conventional kinetic energy `(γ−1)c²` per kg |
|---|---:|---:|
| `0.84c` | 1.843024 | `7.577×10¹⁶ J/kg` |
| `0.98c` | 5.025189 | `3.618×10¹⁷ J/kg` |
| `0.99c` | 7.088812 | `5.472×10¹⁷ J/kg` |

These are conventional kinetic-energy comparisons, not a claim that a warp bubble's ADM energy must equal `γMc²`. They show the scale that OA must replace with an explicit warp-stress calculation. A locally flat bubble interior can remove felt acceleration and relative time dilation without erasing exterior energy-momentum.

For range context, ignoring acceleration and deceleration:

- `1000 ly` at `0.84c` takes `1190.48` exterior years; a conventional ship's proper cruise time would be `645.94 yr`.
- `1000 ly` at `0.98c` takes `1020.41` exterior years; conventional proper time `203.06 yr`.
- `5000 ly` at `0.99c` takes `5050.51` exterior years; conventional proper time `712.46 yr`.

Void Ships says velocities can come “within meters per second of c.” At exactly `1 m/s` below `c`, `γ≈12,243` and the conventional kinetic scale is `1.100×10²¹ J/kg`. This is kinematically approachable only asymptotically for ordinary inertial propulsion; an actual warp model is required to claim seconds-long acceleration.

### 4.2 Node lifetimes and ranges

The articles provide qualitative statements, not a lifetime calculation:

- Displacement/S4 bubbles are “one-use only,” have fixed enclosed fuel, and have range “1000 or more lightyears.”
- Halo/S5 bubbles are “mostly ‘single use’,” carry more fuel, and have ranges “at least 5000 light years.”
- Void Ships have “operational lifetimes and ranges … measured in thousands of years and light-years.”

A lifetime requires at least usable fuel mass, conversion efficiency, metric energy as a function of `v,R,δ`, node/hull mass, acceleration profile, losses, and reserve policy. None is supplied. Consequently **the lifetime and range numbers cannot be independently checked**, and the travel times above must not be mistaken for fuel-lifetime derivations.

The statement that matter inside a bubble is “not subject to relativistic mass increase” is also imprecise: rest mass is invariant in ordinary relativity. A local flat interior avoids exterior Lorentz effects locally, but global ADM energy and momentum still require a solution.

### 4.3 `1.49e15 kg` void-pocket limit

Void Pocket explicitly assumes a **1 picometer (`10⁻¹² m`) radius** outer bubble and gives `1.49×10¹⁵ kg`. For an ordinary Schwarzschild exterior,

\[
r_s=\frac{2GM}{c^2}
\quad\Longrightarrow\quad
M=\frac{c^2R}{2G}.
\]

With `R=10⁻¹² m`,

\[
\boxed{M=6.73295\times10^{14}\ {\rm kg}}.
\]

The article's value is therefore

\[
\frac{1.49\times10^{15}}{6.73295\times10^{14}}=2.212996
\]

times too high. Conversely, `1.49×10¹⁵ kg` corresponds to Schwarzschild radius `2.213 pm`, not `1 pm`. If “1 pm” were a diameter rather than the expressly stated radius, the limit would instead be `3.366×10¹⁴ kg`.

Using `M_Halley≈2.2×10¹⁴ kg` for comparison, the corrected `1 pm`-radius value is about `3.06` Halley masses rather than “almost seven.” A non-Schwarzschild exotic exterior could alter the criterion, but then OA must specify that exterior and its ADM mass; the printed number does not follow from the stated Schwarzschild argument.

### 4.4 `228 tonnes` kugelblitz

As derived in section 3(e), **the value is correct**: `228.232` metric tonnes at one remaining second in the standard Schwarzschild Hawking formula. It describes mass-energy, not an invariant rest mass of ordinary material, and the final-second prediction carries semiclassical/model uncertainty. The rising power and enormous thermal load are real engineering obstacles; they do not make directed radiation thrust conceptually impossible.

### 4.5 Compact verdict list

- **`0.84c`, `0.98c`, `0.99c`:** valid subluminal values; performance claims not derived.
- **Node lifetimes/ranges:** underdetermined; no numerical energy/lifetime model.
- **Magnetic/gravitomagnetic coupling:** field-momentum accounting required; no numerical field or geometry data, so no thrust verification possible.
- **`1.49e15 kg`:** inconsistent with a `1 pm` Schwarzschild radius; correct value `6.733e14 kg`.
- **`228 tonnes`:** correct to rounding under the standard last-second Schwarzschild formula.
- **McCulloch table:** Eq. (14) arithmetic confirmed; physical premises and total-system momentum accounting not validated.
- **White citation counts:** accurately reported as Tachyon's historical claims (`1`, `136`, `32`), but not a physical test.

---

## 5. Bottom line by requested scheme

- **RF cavity EmDrive:** preserve standard field theory and the answer is no sustained isolated net thrust. A real result would require an identified external momentum flux or new non-translation-invariant dynamics; the null article and environmental/systematic controls are evidentially central.
- **Woodward Mach effect:** a varying effective mass is not enough. It needs a covariant external cosmic coupling with reciprocal momentum flow, or it violates ADM/local momentum conservation. No special energy-condition violation is required.
- **MiHsC:** McCulloch's force equation is numerically reproducible but derives from nonstandard photon inertia and incomplete force/momentum bookkeeping. A viable version must specify the external horizon field and its backreaction, or violate local/Poincaré conservation.
- **White warp/interferometer:** interferometer phase is not thrust. A standard real warp metric violates WEC/NEC; a propulsion solution must also handle ADM momentum and backreaction. Citation counts and unsupported thermal-noise suspicions are not substitutes for either calculation or controls.
- **Photon/GW/kugelblitz:** legitimate reaction propulsion with directed radiation; no new conservation exception. The `228 tonne` figure checks out, while practical cap/containment efficiency remains unspecified.
- **Curved-spacetime swimming:** real tidal/geometric-phase trajectory modification, not flat-space self-propulsion and not a counterexample to momentum conservation. The supplied paper explicitly does not expect free upward climbing.
- **OA Displacement/Halo/Void drives:** explicitly exotic WEC/NEC-violating metric engineering. Their subluminal speeds are not forbidden, but the articles do not supply a complete dynamical metric or enough numbers to validate thrust, lifetime, or coupling. The void-pocket mass contains a definite factor-`2.213` error.

The clean distinction running through the entire record is therefore: **“no material exhaust” is not “no reaction”; an instrument reading is not a controlled momentum flux; and a metric ansatz is not a conserved, dynamically realizable propulsion system.**

---

## Sources read in full

### Saved OA forum HTML

- `oa_white_tid146.html`, `oa_white_tid146_p2.html`, `oa_white_tid146_p3.html`
- `oa_emdrive_tid1075.html`, `oa_emdrive_tid1075_p2.html`, `oa_emdrive_tid1075_p3.html`
- `oa_emdrive_tid1493.html`, `oa_emdrive_tid1493_p2.html`
- `oa_emdrive_tid2513.html`
- `oa_kugelblitz_tid2644.html`

### Saved OA article HTML

- `oa_reactionless_drives.html` (initially published 19 January 2007)
- `oa_displacement_drive.html` (09 December 2008)
- `oa_halo_drive.html` (09 December 2008)
- `oa_void_ships.html` (09 December 2008)
- `oa_void_bubble.html` (17 January 2010)
- `oa_void_pocket.html` (18 October 2015)

### Supplied paper texts

- M. E. McCulloch, “Testing quantised inertia on the emdrive,” arXiv:1604.03449v1, `mcculloch2016-testing-quantised-inertia-emdrive-1604.03449.txt`.
- Eduardo Guéron, Clóvis A. S. Maia, and George E. A. Matsas, “‘Swimming’ versus ‘swinging’ effects in spacetime,” arXiv:gr-qc/0510054v2, `gueron-maia-matsas2005-swimming-versus-swinging-spacetime-0510054.txt`.
