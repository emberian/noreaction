# From `47-claude-orions-arm`

Collected 2026-11-27. See the note in README.md on what is reliable here.

### 13. Reactionless drives: the ESAA metric, and why the same contributors forbid FTL
The setting has warp bubbles and no faster-than-light travel. The article works the negative-energy requirement,
cites two reduction tricks, and gives the reason bubbles stay subluminal.
- Source: "Reactionless Drives", https://www.orionsarm.com/eg-article/493f29cc472f0 (Drashner and Getchell, additions
  by Luke Campbell and Steve Bowers; 2007-01-19). "It is thought that such faster-than-light travel is impossible with
  void bubbles, because of dynamical instability of the warp metric at speeds greater than light and a suspected high
  flux of Hawking radiation that would turn anything inside a faster-than-light void bubble into a plasma of
  fundamental particles." And: "Due to metric engineering constraints, each node must contain its entire fuel supply;
  when the node runs out of energy, it will be unable to maintain the metric. Nor can a node activate a metric by itself".
- How far: equations for exotic energy as a function of bubble velocity, wall thickness and lapse (the "Ex Somnium Ad
  Astra" metric of Loup and others; Van Den Broeck's small-outside, large-inside bubble becomes the "void bubble").
  They stop at momentum conservation: the drive node "reacts against" the ship magnetically, and where the momentum
  goes is never booked. The Kugelblitz thread (under Drives, below) shows the same people demanding exactly that bookkeeping of others.
- Building it: an exact stress-energy audit of a Natario bubble accelerating from rest, with ADM momentum tracked,
  in a numerical relativity code or symbolically. First hard problem: there is no known solution for an accelerating
  warp bubble; the published ones move at constant velocity. At the end: either the momentum ledger for a
  Displacement Drive or a proof that its magnetic coupling cannot transmit net thrust.
- Opens: this is the question the 2021 "physical warp drive" papers (Bobrick and Martire; Lentz) reopened; a mechanised
  check of those claims is wanted by people outside science fiction.

---

### 14. The Void Factory: making warp bubbles between orbiting black holes
- Source: "Void Factory", https://www.orionsarm.com/eg-article/56a75bc63a599. "As each smaller black hole achieves the
  periapsis of its orbit around the larger, space-time between the two becomes highly distorted, verging on collapse.
  At this point the stabilization and control system of the void bubble is injected directly into the center of the
  zone of greatest distortion. At the same moment, arrays of scalar field generators ... activate and force a shaped
  implosion of the distorted region into a warp bubble."
- How far: a production line with rates (an S4 factory yields one Displacement core "every few years"; first built 2669
  AT), feedstock via mass streams, a plasma computronium array in the larger hole's accretion disc for process
  control. The "scalar field generators" are the unexplained part.
- Building it: the factory's real content is a control problem in a strong-field binary: place a payload at the saddle
  point between two holes on an eccentric orbit at periapsis. First hard problem: geodesics and tidal survival near
  the saddle of a binary black hole metric. At the end: a trajectory planner in a numerical binary spacetime.
- Opens: a trajectory design tool for strong-field binaries has no user today and would be the only one.

---

### 20. The kugelblitz drive, and the four reasons it was turned down
A newcomer asks why a black-hole starship is not in the setting. The answer is the best short example of how the
project refuses things.
- Source: https://www.orionsarm.com/forum/showthread.php?tid=2644 (2017-01-19 to 01-20). Rynn: "it requires a bunch of
  speculative engineering to make work which if you can do you can make better systems anyway with OA tech." Drashner:
  "BHs do not radiate energy at a constant rate. Instead, they get 'hotter' as they lose mass ... the shell is going to
  likely melt/vaporize long before the ship has finished its boost phase." Bowers: "a black hole with one second left
  to live still contains 228 tonnes of mass energy".
- How far: four objections (no account of how thrust reaches the ship, holding a proton-sized mass from 20 miles,
  heat-engine efficiency, the runaway) and no numbers on the fix everyone knows: feed the hole to hold its mass steady.
- Building it: a controller. A fed Hawking source is an unstable plant (lower mass, more power, lower mass); find the
  feeding law and actuator bandwidth that hold it, given that feeding a femtometre target through its own gamma output
  is the actual difficulty. At the end: a stability region in (mass, feed
  rate, delay), or a demonstration that no feed beam can couple in.
- Opens: the same analysis decides "Hawking's Knot" and the black-hole power plants elsewhere in the encyclopedia.

---

### 21. How they handled EmDrive, Mach effects and White's warp interferometer
Three anomalous-thrust claims reached the forum while they were live. The record of who said what, when, is a small
case study in refusing something politely before the null results came in.
- Sources: https://www.orionsarm.com/forum/showthread.php?tid=1075 (2014-08), tid=1493 (2015-04), tid=2513 (2016-11),
  tid=146 (2013). Rynn, 2014-08-05: "My money is on experimental error given that they report that their negative
  control also produced thrust". Tachyon on White, 2013-06-06: "The article is cited only once in INSPIRE-HEP, by a
  publication from the same institute ... There are no reports of the experiment being successfully replicated."
- The stated policy when a member urged adoption: "we already have the theory for monopoles, but monopole technology
  does not become mature until the First Federation era in OA ... The effects observed by NASA at this time could take
  a similar length of time, or longer, to become usable for thrust, if indeed they ever are."
- How far: they were right, and by citation counting and control-reading rather than by physics. Nobody wrote down the
  momentum argument.
- Building it: the momentum argument as a checked theorem: in any Poincare-invariant theory a closed device with no
  exhaust has constant centre-of-energy velocity; then state exactly which assumption each scheme (EmDrive, Woodward,
  quantised inertia, the void mote) has to break. First hard problem: stating "closed device" for field theories.
  At the end: a one-page classifier for propellantless-thrust claims with a proof behind each row.
- Opens: the void mote itself is on the list. The setting's own drive has to pass the test its authors applied to NASA's.

---

### 16. Void pockets: storage that is larger inside, with a stated black-hole limit
- Source: "Void Pocket", https://www.orionsarm.com/eg-article/5624484e9ce65 (Todd Drashner, 2015-10-18). "The ultimate
  limit of this process is when the total combined mass contained within the system of nested void pockets ... equals
  or exceeds the mass of a black hole with an event horizon larger than the diameter of its outermost void bubble. For
  a 1 picometer (1e-12m) radius void bubble this limit is reached when the interior mass reaches approximately 1.49e15kg".
- How far: one limit, computed (it is roughly the Schwarzschild mass for that size, within a factor of two). Whether a
  Van Den Broeck pocket's exterior mass is the interior mass at all is the open question: in the original metric the
  outside sees only the small throat.
- Building it: compute the ADM mass of a Van Den Broeck bubble with matter inside, numerically. First hard problem:
  constructing initial data with the exotic wall. At the end: the real capacity law for a bag of holding.
- Opens: the nested case (bubbles within bubbles) is the "void ship" hull; the same computation tells you if it can exist.

---

### 62. "Why are certain things excluded?": the rule against new physics
- Source: https://www.orionsarm.com/xcms.php?r=oa-faq&topic=Why%20are%20certain%20things%20excluded? "we would rather
  err on the side of caution, and only incorporate into the setting that which is known to exist, is not logically
  impossible, and does not break the laws of physics as we currently understand them." On gravity: "the only way to
  generate gravity is to use mass. You can compact the mass into a very small space with OA tech, but you can't simply
  dispense with it."
- How far: this is why every gravity effect in the setting is a swarm of tiny heavy things (void motes, the Black
  Angel's 10,000 km halo of them "arrayed to produce a variety of gravitational field effects and enormous tidal forces").
- Building it: gravitational field synthesis: given N movable point masses of mass m within radius R, what tidal
  fields can you make at a target, and how fast can you change them? An inverse problem with a clean answer.
- Opens: the honest version of the tractor beam, and a limit on it.

---

### 59. The canon page: what physics is allowed, as a list of axioms
- Source: "Canon", https://www.orionsarm.com/xcms.php?r=oa-page&page=gen_canon. "Relativity holds. Causality Holds.
  Faster-than-light (FTL) travel is impossible due to the existence of both Relativity and Causality ... The Bekenstein
  Bound holds, but can be circumvented by expensive wormhole buses. Bremmerman's Limit holds only for nano and larger
  scales, and given advanced clarketech is bypassed".
- How far: about thirty bullet axioms across physics, astronomy, biology, information theory and technology. Two are
  doubtful as physics: a wormhole does not obviously let a region hold more entropy than its area allows (the mouths
  have area too), and Bremermann's limit is a consequence of quantum mechanics at every scale.
- Building it: treat the page as an axiom set and check it. Formalise the bullets, derive consequences, find the
  contradictions (wormholes plus Bekenstein; "no device is 100% efficient" plus reversible computing; "causality
  holds" plus time-shifted mouths needs the foliation of find 9). At the end: a consistent core, a list of
  bullets that must be weakened, and for each encyclopedia technology the axioms it depends on.
- Opens: a dependency graph from 12,000 articles to thirty axioms; change one axiom and see what falls.

---

### 61. The FTL FAQ: an ansible is a time machine, with the construction
- Source: "FTL in OA", https://www.orionsarm.com/xcms.php?r=oa-faq&topic=FTL%20in%20OA. "you cannot have FTL,
  relativity, and causality in the same universe." And the worked case with Alice, Bob and Carol: "Notice that you
  have to use the ansible twice to make a causality violation. You might think that things would be okay if your system
  only worked once in the entire history of the universe, but this won't work - in general there is no way in which to
  decide which use of the system was the first."
- How far: the standard tachyonic antitelephone argument, done carefully (the Quantum Ansible article links an essay on it by
  former contributor Richard Baker), plus the entanglement and imaginary-mass rebuttals. The preferred-frame escape is
  begun where my extract ends.
- Building it: the trilemma as a machine-checked theorem in Minkowski space, with each escape (preferred frame,
  chronology protection, consistent histories) as an explicit extra axiom and its price. It is small enough to finish.
- Opens: once formal, find 8's wormhole rule becomes a corollary instead of a separate story.
