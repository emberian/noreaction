module

public import NoReaction.Basic

@[expose] public section

/-! Exact orthochronous boosts `SO⁺(1,1; ℚ)` and the FTL–Relativity–Causality trilemma (`c = 1`). -/
namespace NoReaction.FTLTrilemma

@[ext] structure Event where
  t : Rat
  x : Rat
  deriving DecidableEq

def Event.add (u v : Event) : Event := ⟨u.t + v.t, u.x + v.x⟩
def Event.scale (a : Rat) (u : Event) : Event := ⟨a * u.t, a * u.x⟩
def Event.mirror (u : Event) : Event := ⟨u.t, -u.x⟩
def interval (u : Event) := u.t ^ 2 - u.x ^ 2

def Admissible (q : Rat) : Prop := q.abs < 1
def cosh_q (q : Rat) := (1 + q ^ 2) / (1 - q ^ 2)
def sinh_q (q : Rat) := 2 * q / (1 - q ^ 2)
def beta (q : Rat) := 2 * q / (1 + q ^ 2)
def compose (p q : Rat) := (p + q) / (1 + p * q)

def lorentzBoost (q : Rat) (u : Event) : Event :=
  ⟨cosh_q q * u.t + sinh_q q * u.x, sinh_q q * u.t + cosh_q q * u.x⟩

private theorem factors {q : Rat} (hq : Admissible q) : 0 < 1 + q ∧ 0 < 1 - q := by
  have := abs_lt_iff.mp hq
  grind

private theorem denominator_pos {q : Rat} (hq : Admissible q) : 0 < 1 - q ^ 2 := by
  have := Rat.mul_pos (factors hq).1 (factors hq).2
  grind

private theorem cancel_right {a b d : Rat} (hd : d ≠ 0) (h : a * d = b * d) : a = b := by
  have hz : (a - b) * d = 0 := by grind
  rw [Rat.mul_eq_zero] at hz
  grind

private theorem coefficient_equations {q : Rat} (hq : Admissible q) :
    cosh_q q * (1 - q ^ 2) = 1 + q ^ 2 ∧ sinh_q q * (1 - q ^ 2) = 2 * q := by
  have hn := Rat.ne_of_gt (denominator_pos hq)
  exact ⟨Rat.div_mul_cancel hn, Rat.div_mul_cancel hn⟩

theorem hyperbolic_identity {q : Rat} (hq : Admissible q) : (cosh_q q) ^ 2 - (sinh_q q) ^ 2 = 1 := by
  have hd := denominator_pos hq
  apply cancel_right (Rat.ne_of_gt (Rat.mul_pos hd hd))
  obtain ⟨hc, hs⟩ := coefficient_equations hq
  calc
    _ = (cosh_q q * (1 - q ^ 2)) ^ 2 - (sinh_q q * (1 - q ^ 2)) ^ 2 := by grobner
    _ = _ := by rw [hc, hs]; grobner

theorem beta_subluminal {q : Rat} (hq : Admissible q) : (beta q).abs < 1 := by
  have h₁ := factors hq
  have hp := Rat.mul_pos h₁.1 h₁.1
  have hm := Rat.mul_pos h₁.2 h₁.2
  have sq := square_nonneg q
  have hd : 0 < 1 + q ^ 2 := by grind
  exact abs_lt_iff.mpr ⟨(Rat.lt_div_iff hd).mpr (by grind), (Rat.div_lt_iff hd).mpr (by grind)⟩

theorem boost_velocity {q : Rat} (hq : Admissible q) : sinh_q q = beta q * cosh_q q := by
  have sq := square_nonneg q
  have hb : beta q * (1 + q ^ 2) = 2 * q := Rat.div_mul_cancel (by grind)
  obtain ⟨hc, hs⟩ := coefficient_equations hq
  apply cancel_right (Rat.ne_of_gt (denominator_pos hq))
  calc
    _ = 2 * q := hs
    _ = beta q * (cosh_q q * (1 - q ^ 2)) := by rw [hc, hb]
    _ = _ := by grobner

theorem boost_interval {q : Rat} (hq : Admissible q) (u : Event) :
    interval (lorentzBoost q u) = interval u := by
  calc
    _ = ((cosh_q q) ^ 2 - (sinh_q q) ^ 2) * interval u := by
      unfold interval lorentzBoost; grobner
    _ = _ := by rw [hyperbolic_identity hq, Rat.one_mul]

def plus (u : Event) := u.t + u.x
def minus (u : Event) := u.t - u.x
def doppler (q : Rat) := (1 + q) / (1 - q)

private theorem neg_admissible {q : Rat} (hq : Admissible q) : Admissible (-q) := by
  unfold Admissible at *
  rwa [Rat.abs_neg]

private theorem doppler_equation {q : Rat} (hq : Admissible q) : doppler q * (1 - q) = 1 + q :=
  Rat.div_mul_cancel (Rat.ne_of_gt (factors hq).2)

private theorem doppler_pos {q : Rat} (hq : Admissible q) : 0 < doppler q :=
  (Rat.lt_div_iff (factors hq).2).mpr (by have := (factors hq).1; grind)

private theorem boost_factors {q : Rat} (hq : Admissible q) :
    cosh_q q + sinh_q q = doppler q ∧ cosh_q q - sinh_q q = doppler (-q) := by
  obtain ⟨hc, hs⟩ := coefficient_equations hq
  have hp := doppler_equation hq
  have hm := doppler_equation (neg_admissible hq)
  constructor
  · apply cancel_right (Rat.ne_of_gt (denominator_pos hq))
    calc
      _ = (1 + q) * (1 + q) := by grind
      _ = (doppler q * (1 - q)) * (1 + q) := by rw [hp]
      _ = _ := by grobner
  · apply cancel_right (Rat.ne_of_gt (denominator_pos hq))
    calc
      _ = (1 - q) * (1 - q) := by grind
      _ = (doppler (-q) * (1- -q)) * (1 - q) := by rw [hm]; grobner
      _ = _ := by grobner

theorem boost_light_coordinates {q : Rat} (hq : Admissible q) (u : Event) :
    plus (lorentzBoost q u) = doppler q * plus u ∧
    minus (lorentzBoost q u) = doppler (-q) * minus u := by
  obtain ⟨hp, hm⟩ := boost_factors hq
  rw [← hp, ← hm]
  unfold plus minus lorentzBoost
  constructor <;> grobner

private theorem light_ext {u v : Event} (hp : plus u = plus v) (hm : minus u = minus v) : u = v := by
  unfold plus minus at *
  ext <;> grind

private theorem compose_bounds {p q : Rat} (hp : Admissible p) (hq : Admissible q) :
    0 < 1 + p * q ∧ -(1 + p * q) < p + q ∧ p + q < 1 + p * q := by
  have h₁ := Rat.mul_pos (factors hp).1 (factors hq).1
  have h₂ := Rat.mul_pos (factors hp).2 (factors hq).2
  grind

theorem compose_admissible {p q : Rat} (hp : Admissible p) (hq : Admissible q) :
    Admissible (compose p q) := by
  obtain ⟨hd, _, _⟩ := compose_bounds hp hq
  have := compose_bounds hp hq
  exact abs_lt_iff.mpr ⟨(Rat.lt_div_iff hd).mpr (by grind), (Rat.div_lt_iff hd).mpr (by grind)⟩

private theorem doppler_compose {p q : Rat} (hp : Admissible p) (hq : Admissible q) :
    doppler (compose p q) = doppler p * doppler q := by
  let r := compose p q
  have hr : Admissible r := compose_admissible hp hq
  have hd := (compose_bounds hp hq).1
  have he : r * (1 + p * q) = p + q := Rat.div_mul_cancel (Rat.ne_of_gt hd)
  have h₁ : (1 - r) * (1 + p * q) = (1 - p) * (1 - q) := by grind
  have h₂ : (1 + r) * (1 + p * q) = (1 + p) * (1 + q) := by grind
  apply cancel_right (Rat.ne_of_gt (Rat.mul_pos (factors hp).2 (factors hq).2))
  calc
    _ = (doppler r * (1 - r)) * (1 + p * q) := by rw [← h₁]; grobner
    _ = (1 + p) * (1 + q) := by rw [doppler_equation hr, h₂]
    _ = (doppler p * (1 - p)) * (doppler q * (1 - q)) := by rw [doppler_equation hp, doppler_equation hq]
    _ = _ := by grobner

private theorem compose_neg (p q : Rat) : compose (-p) (-q) = -compose p q := by
  unfold compose
  rw [show -p * -q = p * q by grobner, Rat.div_def, Rat.div_def]
  grobner

theorem boost_zero (u : Event) : lorentzBoost 0 u = u := by
  have hc : cosh_q 0 = 1 := by decide +kernel
  have hs : sinh_q 0 = 0 := by decide +kernel
  ext <;> dsimp only [lorentzBoost] <;> rw [hc, hs] <;> grind

theorem boost_comp {p q : Rat} (hp : Admissible p) (hq : Admissible q) (u : Event) :
    lorentzBoost p (lorentzBoost q u) = lorentzBoost (compose p q) u := by
  have hr := compose_admissible hp hq
  apply light_ext
  · rw [(boost_light_coordinates hp _).1, (boost_light_coordinates hq _).1,
      (boost_light_coordinates hr _).1, doppler_compose hp hq]
    grobner
  · rw [(boost_light_coordinates hp _).2, (boost_light_coordinates hq _).2,
      (boost_light_coordinates hr _).2, ← compose_neg, doppler_compose (neg_admissible hp) (neg_admissible hq)]
    grobner

theorem compose_identity (q : Rat) : compose 0 q = q ∧ compose q 0 = q := by
  unfold compose
  simp only [Rat.zero_add, Rat.add_zero, Rat.zero_mul, Rat.mul_zero, Rat.div_def, show (1 : Rat)⁻¹ = 1 by decide +kernel,
    Rat.mul_one]
  trivial

theorem compose_inverse (q : Rat) : compose (-q) q = 0 ∧ compose q (-q) = 0 := by
  unfold compose
  rw [Rat.neg_add_cancel, Rat.add_neg_cancel, Rat.div_def, Rat.div_def, Rat.zero_mul, Rat.zero_mul]
  exact ⟨rfl, rfl⟩

private theorem doppler_injective {p q : Rat} (hp : Admissible p) (hq : Admissible q)
    (he : doppler p = doppler q) : p = q := by
  have cross : (1 + p) * (1 - q) = (1 + q) * (1 - p) := by
    calc
      _ = (doppler p * (1 - p)) * (1 - q) := by rw [doppler_equation hp]
      _ = (doppler q * (1 - q)) * (1 - p) := by rw [he]; grobner
      _ = _ := by rw [doppler_equation hq]
  grind

theorem compose_assoc {p q r : Rat} (hp : Admissible p) (hq : Admissible q) (hr : Admissible r) :
    compose (compose p q) r = compose p (compose q r) := by
  have hpq := compose_admissible hp hq
  have hqr := compose_admissible hq hr
  apply doppler_injective (compose_admissible hpq hr) (compose_admissible hp hqr)
  rw [doppler_compose hpq hr, doppler_compose hp hqr, doppler_compose hp hq, doppler_compose hq hr]
  grobner

theorem boost_inverse {q : Rat} (hq : Admissible q) (u : Event) :
    lorentzBoost (-q) (lorentzBoost q u) = u ∧ lorentzBoost q (lorentzBoost (-q) u) = u := by
  rw [boost_comp (neg_admissible hq) hq, boost_comp hq (neg_admissible hq)]
  rw [(compose_inverse q).1, (compose_inverse q).2, boost_zero]
  exact ⟨rfl, rfl⟩

def FutureCausal (u : Event) := 0 ≤ u.t ∧ 0 ≤ interval u
def Subluminal (u : Event) := 0 ≤ u.t ∧ u.x.abs ≤ u.t

theorem causal_iff_light (u : Event) : FutureCausal u ↔ 0 ≤ plus u ∧ 0 ≤ minus u := by
  unfold FutureCausal plus minus interval
  constructor
  · intro ⟨ht, hi⟩
    constructor
    · apply Classical.byContradiction; intro hn
      have hl := Rat.not_le.mp hn
      have := Rat.mul_pos (show 0 < -(u.t + u.x) by grind) (show 0 < u.t - u.x by grind)
      grind
    · apply Classical.byContradiction; intro hn
      have hl := Rat.not_le.mp hn
      have := Rat.mul_pos (show 0 < -(u.t - u.x) by grind) (show 0 < u.t + u.x by grind)
      grind
  · intro ⟨hp, hm⟩
    have := Rat.mul_nonneg hp hm
    grind

theorem causal_iff_subluminal (u : Event) : FutureCausal u ↔ Subluminal u := by
  rw [causal_iff_light]
  unfold Subluminal plus minus
  rw [abs_le_iff]
  grind

theorem boost_future_causal {q : Rat} (hq : Admissible q) {u : Event} (hu : FutureCausal u) :
    FutureCausal (lorentzBoost q u) := by
  obtain ⟨hp, hm⟩ := (causal_iff_light _).mp hu
  apply (causal_iff_light _).mpr
  rw [(boost_light_coordinates hq _).1, (boost_light_coordinates hq _).2]
  exact ⟨Rat.mul_nonneg (Rat.le_of_lt (doppler_pos hq)) hp,
    Rat.mul_nonneg (Rat.le_of_lt (doppler_pos (neg_admissible hq))) hm⟩

theorem boost_strict_future {q : Rat} (hq : Admissible q) {u : Event}
    (hu : FutureCausal u) (ht : 0 < u.t) : 0 < (lorentzBoost q u).t := by
  have hf := boost_future_causal hq hu
  have hl := (causal_iff_light _).mp hf
  obtain ⟨hp, hm⟩ := boost_light_coordinates hq u
  have hd := doppler_pos hq
  have hd' := doppler_pos (neg_admissible hq)
  apply Classical.byContradiction
  intro hn
  have zero : (lorentzBoost q u).t = 0 := by have := hf.1; grind
  have both : plus (lorentzBoost q u) = 0 ∧ minus (lorentzBoost q u) = 0 := by
    unfold plus minus at *; grind
  have pz : doppler q * plus u = 0 := hp.symm.trans both.1
  have mz : doppler (-q) * minus u = 0 := hm.symm.trans both.2
  rw [Rat.mul_eq_zero] at pz mz
  unfold plus at pz
  unfold minus at mz
  grind

theorem subluminal_invariant {q : Rat} (hq : Admissible q) (u : Event) :
    Subluminal (lorentzBoost q u) ↔ Subluminal u := by
  simp only [← causal_iff_subluminal]
  constructor
  · intro h
    have inv := boost_future_causal (neg_admissible hq) h
    rwa [(boost_inverse hq u).1] at inv
  · exact boost_future_causal hq

theorem subluminal_add {u v : Event} (hu : Subluminal u) (hv : Subluminal v) :
    Subluminal (u.add v) := by
  unfold Subluminal at *
  simp only [abs_le_iff, Event.add] at *
  grind

def sumLegs : List Event → Event
  | [] => ⟨0, 0⟩
  | u :: us => u.add (sumLegs us)

theorem subluminal_sum (legs : List Event) (h : ∀ u ∈ legs, Subluminal u) :
    Subluminal (sumLegs legs) ∧ 0 ≤ (sumLegs legs).t := by
  suffices hs : Subluminal (sumLegs legs) from ⟨hs, hs.1⟩
  induction legs with
  | nil => exact ⟨by decide +kernel, by decide +kernel⟩
  | cons u us ih =>
    exact subluminal_add (h u (by simp)) (ih (fun v hv => h v (List.mem_cons_of_mem _ hv)))

def PreferredBefore (a b : Event) := a.t < b.t

theorem preferred_trans {a b c : Event} (hab : PreferredBefore a b) (hbc : PreferredBefore b c) :
    PreferredBefore a c := by unfold PreferredBefore at *; grind

theorem preferred_no_return {a b c : Event} (hab : PreferredBefore a b) (hbc : PreferredBefore b c) :
    0 < c.t - a.t ∧ ¬ PreferredBefore c a := by
  have := preferred_trans hab hbc
  unfold PreferredBefore at *
  grind

def roundTrip (q a b : Rat) (u : Event) :=
  (u.scale a).add (lorentzBoost q (u.mirror.scale b))

def telephoneParameter (u : Event) := (u.t + u.x) / (2 * u.x)

theorem tachyonic_antitelephone (u : Event) (ht : 0 < u.t) (ftl : u.t < u.x) :
    let q := telephoneParameter u
    let a := cosh_q q * u.x - sinh_q q * u.t
    let b := u.x
    Admissible q ∧ (beta q).abs < 1 ∧ 0 < a ∧ 0 < b ∧
      (roundTrip q a b u).x = 0 ∧ (roundTrip q a b u).t < 0 := by
  let q := telephoneParameter u
  let a := cosh_q q * u.x - sinh_q q * u.t
  change Admissible q ∧ (beta q).abs < 1 ∧ 0 < a ∧ 0 < u.x ∧
    (roundTrip q a u.x u).x = 0 ∧ (roundTrip q a u.x u).t < 0
  have hx : 0 < u.x := by grind
  have h2 : 0 < 2 * u.x := by grind
  have hq0 : 0 < q := (Rat.lt_div_iff h2).mpr (by grind)
  have hq1 : q < 1 := (Rat.div_lt_iff h2).mpr (by grind)
  have hq : Admissible q := abs_lt_iff.mpr ⟨by grind, hq1⟩
  have eq : q * (2 * u.x) = u.t + u.x := Rat.div_mul_cancel (Rat.ne_of_gt h2)
  have first : 0 < q * u.x - u.t := by grind
  have second : 0 < u.x - q * u.t := by
    have := Rat.mul_lt_mul_of_pos_right hq1 ht
    grind
  have hd := denominator_pos hq
  obtain ⟨hc, hs⟩ := coefficient_equations hq
  have ha : 0 < a := by
    apply (Rat.mul_pos_iff_of_pos_right hd).mp
    have haeq : a * (1 - q ^ 2) = (u.x - q * u.t) + q * (q * u.x - u.t) := by
      calc
        _ = (cosh_q q * (1 - q ^ 2)) * u.x - (sinh_q q * (1 - q ^ 2)) * u.t := by dsimp [a]; grobner
        _ = _ := by rw [hc, hs]; grobner
    rw [haeq]
    have := Rat.mul_pos hq0 first
    grind
  refine ⟨hq, beta_subluminal hq, ha, hx, ?_, ?_⟩
  · dsimp [roundTrip, lorentzBoost, Event.scale, Event.mirror, Event.add, a]
    grobner
  · have rt : (roundTrip q a u.x u).t * (1 - q ^ 2) = -2 * (q * u.x - u.t) * (u.x - q * u.t) := by
      calc
        _ = 2 * (cosh_q q * (1 - q ^ 2)) * u.x * u.t - (sinh_q q * (1 - q ^ 2)) * (u.x ^ 2 + u.t ^ 2) := by
          dsimp [roundTrip, lorentzBoost, Event.scale, Event.mirror, Event.add, a]
          grobner
        _ = _ := by rw [hc, hs]; grobner
    have prod := Rat.mul_pos first second
    apply (Rat.mul_neg_iff_of_pos_right hd).mp
    rw [rt]; grind

theorem tachyonic_closed_loop (u : Event) (ht : 0 < u.t) (ftl : u.t < u.x) :
    ∃ q a b : Rat, Admissible q ∧ 0 < a ∧ 0 < b ∧
      ∃ wait : Event, 0 < wait.t ∧ wait.x = 0 ∧ Subluminal wait ∧
        (roundTrip q a b u).add wait = ⟨0, 0⟩ := by
  let q := telephoneParameter u
  let a := cosh_q q * u.x - sinh_q q * u.t
  let trip := roundTrip q a u.x u
  obtain ⟨hq, _, ha, hx, hx₀, ht₀⟩ := tachyonic_antitelephone u ht ftl
  change trip.x = 0 at hx₀
  change trip.t < 0 at ht₀
  refine ⟨q, a, u.x, hq, ha, hx, ⟨-trip.t, 0⟩, ?_, rfl, ?_, ?_⟩
  · change 0 < -trip.t; grind
  · change 0 ≤ -trip.t ∧ (0 : Rat).abs ≤ -trip.t
    rw [Rat.abs_zero]; grind
  · change trip.add ⟨-trip.t, 0⟩ = ⟨0, 0⟩
    ext <;> dsimp [Event.add] <;> grind

end NoReaction.FTLTrilemma
