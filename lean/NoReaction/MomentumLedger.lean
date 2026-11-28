module

public import NoReaction.Basic

@[expose] public section

/-! Integrated Poincaré / ADM Landau–Lifshitz charges along one spatial axis, in units with `c = 1`. -/
namespace NoReaction.MomentumLedger

structure State where
  positive : Rat
  negative : Rat
  positive_nonneg : 0 ≤ positive
  negative_nonneg : 0 ≤ negative
  momentum : Rat
  moment : Rat  -- signed first energy moment ∫ x τ⁰⁰ d³x

def State.energy (s : State) := s.positive - s.negative
def State.boost (s : State) (t : Rat) := t * s.momentum - s.moment

/-- Integrated outward flux of each Noether charge across `∂Ω × [t₀, t₁]`.
For the boost charge, `boostMoment` is `∫ (t dP_out − x dE_out)`. -/
structure Flux where
  energy : Rat
  momentum : Rat
  boostMoment : Rat
  deriving DecidableEq

def Flux.zero : Flux := ⟨0, 0, 0⟩

/-- A point boundary crossing of signed outward energy and momentum at `(t, x)`. -/
def Flux.crossing (t x energy momentum : Rat) : Flux :=
  ⟨energy, momentum, t * momentum - x * energy⟩

def Flux.add (a b : Flux) : Flux :=
  ⟨a.energy + b.energy, a.momentum + b.momentum, a.boostMoment + b.boostMoment⟩

structure Balance (s₀ s₁ : State) (t₀ t₁ : Rat) (outflow : Flux) : Prop where
  energy : s₁.energy + outflow.energy = s₀.energy
  momentum : s₁.momentum + outflow.momentum = s₀.momentum
  boost : s₁.boost t₁ + outflow.boostMoment = s₀.boost t₀

abbrev Closed (s₀ s₁ : State) (t₀ t₁ : Rat) := Balance s₀ s₁ t₀ t₁ Flux.zero

theorem balance_comp {a b c : State} {t₀ t₁ t₂ : Rat} {f g : Flux}
    (ab : Balance a b t₀ t₁ f) (bc : Balance b c t₁ t₂ g) : Balance a c t₀ t₂ (f.add g) := by
  obtain ⟨e₁, p₁, k₁⟩ := ab
  obtain ⟨e₂, p₂, k₂⟩ := bc
  constructor <;> dsimp [Flux.add] <;> grind

theorem open_center_of_energy {s₀ s₁ : State} {t₀ t₁ : Rat} {f : Flux}
    (h : Balance s₀ s₁ t₀ t₁ f) :
    s₁.moment - s₀.moment = (t₁ - t₀) * s₀.momentum - t₁ * f.momentum + f.boostMoment := by
  have hk := h.boost
  unfold State.boost at hk
  have hp : s₁.momentum = s₀.momentum - f.momentum := by have := h.momentum; grind
  rw [hp] at hk
  grind

theorem closed_center_of_energy {s₀ s₁ : State} {t₀ t₁ : Rat}
    (h : Closed s₀ s₁ t₀ t₁) :
    s₁.energy = s₀.energy ∧ s₁.momentum = s₀.momentum ∧
    s₁.boost t₁ = s₀.boost t₀ ∧ s₁.moment - s₀.moment = (t₁ - t₀) * s₀.momentum := by
  have hc := open_center_of_energy h
  obtain ⟨he, hp, hk⟩ := h
  simp only [Flux.zero, Rat.add_zero] at he hp hk
  exact ⟨he, hp, hk, by dsimp only [Flux.zero] at hc; grind⟩

/-- Non-negative-energy device split into ship hull and internal sloshing sector. -/
structure ShipLayout (s : State) (ship internal radius : Rat) where
  x : Rat
  internalMoment : Rat
  noNegative : s.negative = 0
  energySplit : s.positive = ship + internal
  momentSplit : s.moment = ship * x + internalMoment
  ship_pos : 0 < ship
  internal_nonneg : 0 ≤ internal
  radius_nonneg : 0 ≤ radius
  confined : (internalMoment - internal * x).abs ≤ internal * radius

theorem ShipLayout.total_energy {s : State} {ship internal radius : Rat}
    (a : ShipLayout s ship internal radius) : s.energy = ship + internal := by
  unfold State.energy
  rw [a.energySplit, a.noNegative]
  grind

private theorem offset_identity {s₀ s₁ : State} {t₀ t₁ ship internal radius : Rat}
    (h : Closed s₀ s₁ t₀ t₁) (rest : s₀.momentum = 0)
    (a : ShipLayout s₀ ship internal radius) (b : ShipLayout s₁ ship internal radius) :
    (b.x - a.x) * (ship + internal) =
      (a.internalMoment - internal * a.x) - (b.internalMoment - internal * b.x) := by
  have hc := (closed_center_of_energy h).2.2.2
  rw [rest, a.momentSplit, b.momentSplit] at hc
  grind

theorem bounded_internal_sloshing {s₀ s₁ : State} {t₀ t₁ ship internal radius : Rat}
    (h : Closed s₀ s₁ t₀ t₁) (rest : s₀.momentum = 0)
    (a : ShipLayout s₀ ship internal radius) (b : ShipLayout s₁ ship internal radius) :
    ((b.x - a.x) * (ship + internal)).abs ≤ 2 * internal * radius := by
  rw [offset_identity h rest a b]
  have := abs_sub_le_sum a.confined b.confined
  grind

theorem initially_centered_sloshing {s₀ s₁ : State} {t₀ t₁ ship internal radius : Rat}
    (h : Closed s₀ s₁ t₀ t₁) (rest : s₀.momentum = 0)
    (a : ShipLayout s₀ ship internal radius) (b : ShipLayout s₁ ship internal radius)
    (centered : a.internalMoment = internal * a.x) :
    ((b.x - a.x) * (ship + internal)).abs ≤ internal * radius := by
  rw [offset_identity h rest a b, centered]
  rw [Rat.sub_self, show (0 : Rat) - (b.internalMoment - internal * b.x) =
      -(b.internalMoment - internal * b.x) by grind, Rat.abs_neg]
  exact b.confined

/-- Signed first-moment bound for energy density supported in `[x − R, x + R]`. -/
def Supported (s : State) (x R : Rat) : Prop :=
  0 ≤ R ∧ (s.moment - x * s.energy).abs ≤ R * (s.positive + s.negative)

structure Component where
  x : Rat
  positive : Rat
  negative : Rat
  momentum : Rat
  positive_nonneg : 0 ≤ positive
  negative_nonneg : 0 ≤ negative

def ofComponents : List Component → State
  | [] => ⟨0, 0, by decide, by decide, 0, 0⟩
  | c :: cs =>
    let s := ofComponents cs
    ⟨c.positive + s.positive, c.negative + s.negative,
      Rat.add_nonneg c.positive_nonneg s.positive_nonneg,
      Rat.add_nonneg c.negative_nonneg s.negative_nonneg,
      c.momentum + s.momentum, c.x * (c.positive - c.negative) + s.moment⟩

theorem components_supported (cs : List Component) {x R : Rat} (hr : 0 ≤ R)
    (inside : ∀ c ∈ cs, (c.x - x).abs ≤ R) : Supported (ofComponents cs) x R := by
  refine ⟨hr, abs_le_iff.mpr ?_⟩
  induction cs with
  | nil => dsimp [ofComponents, State.energy]; grind
  | cons c cs ih =>
    have hc := abs_le_iff.mp (inside c (by simp))
    have ht := ih (fun p hp => inside p (List.mem_cons_of_mem _ hp))
    have hp₁ := Rat.mul_le_mul_of_nonneg_right hc.1 c.positive_nonneg
    have hp₂ := Rat.mul_le_mul_of_nonneg_right hc.2 c.positive_nonneg
    have hn₁ := Rat.mul_le_mul_of_nonneg_right hc.1 c.negative_nonneg
    have hn₂ := Rat.mul_le_mul_of_nonneg_right hc.2 c.negative_nonneg
    dsimp only [ofComponents, State.energy] at ht ⊢
    grind

theorem compact_displacement {s₀ s₁ : State} {t₀ t₁ x₀ x₁ R : Rat}
    (h : Closed s₀ s₁ t₀ t₁) (rest : s₀.momentum = 0) (mass : 0 ≤ s₀.energy)
    (a : Supported s₀ x₀ R) (b : Supported s₁ x₁ R) :
    (x₁ - x₀).abs * s₀.energy ≤ 2 * R * (s₀.energy + s₀.negative + s₁.negative) := by
  obtain ⟨he, _, _, hc⟩ := closed_center_of_energy h
  rw [rest] at hc
  have hdiff : (x₁ - x₀) * s₀.energy =
      (s₀.moment - x₀ * s₀.energy) - (s₁.moment - x₁ * s₁.energy) := by rw [he]; grind
  rw [← abs_mul_nonneg _ mass, hdiff]
  have hb := abs_sub_le_sum a.2 b.2
  have hs (s : State) : s.positive + s.negative = s.energy + 2 * s.negative := by
    unfold State.energy; grind
  rw [hs s₀, hs s₁, he] at hb
  grind

theorem positive_energy_diameter {s₀ s₁ : State} {t₀ t₁ x₀ x₁ R : Rat}
    (h : Closed s₀ s₁ t₀ t₁) (rest : s₀.momentum = 0) (mass : 0 < s₀.energy)
    (a : Supported s₀ x₀ R) (b : Supported s₁ x₁ R)
    (ha : s₀.negative = 0) (hb : s₁.negative = 0) : (x₁ - x₀).abs ≤ 2 * R := by
  have bound := compact_displacement h rest (Rat.le_of_lt mass) a b
  rw [ha, hb] at bound
  exact Rat.le_of_mul_le_mul_right (by simpa only [Rat.add_zero] using bound) mass

theorem zero_adm_mass_steady_cruise (s : Rat → State) (x : Rat → Rat) {x₀ v R cap : Rat}
    (closed : ∀ t, 0 ≤ t → Closed (s 0) (s t) 0 t)
    (rest : (s 0).momentum = 0) (mass : 0 ≤ (s 0).energy) (moving : v ≠ 0)
    (cruise : ∀ t, 0 ≤ t → x t = x₀ + v * t)
    (support : ∀ t, 0 ≤ t → Supported (s t) (x t) R)
    (bounded : ∀ t, 0 ≤ t → (s t).negative ≤ cap) :
    (∀ t, 0 ≤ t → (s t).energy = 0) ∧ (s 0).negative = (s 0).positive := by
  have h0 : (0 : Rat) ≤ 0 := by decide
  let E := (s 0).energy
  have zero : E = 0 := by
    apply Classical.byContradiction
    intro hn
    have he : 0 < E := Rat.lt_of_le_of_ne mass (Ne.symm hn)
    have speed := Rat.abs_pos_iff.mpr moving
    have slope := Rat.mul_pos speed he
    let B := 2 * R * (E + 2 * cap)
    have hr := (support 0 h0).1
    have hcap := bounded 0 h0
    have hn0 := (s 0).negative_nonneg
    have hR : 0 ≤ 2 * R := by grind
    have hB : 0 ≤ B := Rat.mul_nonneg hR (by grind)
    let t := (B + 1) / (v.abs * E)
    have ht : 0 < t := (Rat.lt_div_iff slope).mpr (by grind)
    have ht' := Rat.le_of_lt ht
    have htime : t * (v.abs * E) = B + 1 := Rat.div_mul_cancel (Rat.ne_of_gt slope)
    have bound := compact_displacement (closed t ht') rest mass (support 0 h0) (support t ht')
    have dx : x t - x 0 = v * t := by rw [cruise t ht', cruise 0 h0]; grind
    rw [dx, abs_mul_nonneg v ht'] at bound
    have hsum : E + (s 0).negative + (s t).negative ≤ E + 2 * cap := by
      have := bounded t ht'; grind
    have upper := Rat.mul_le_mul_of_nonneg_left hsum hR
    change v.abs * t * E ≤ _ at bound
    change _ ≤ B at upper
    grind
  refine ⟨fun t ht => (closed_center_of_energy (closed t ht)).1.trans zero, ?_⟩
  change (s 0).positive - (s 0).negative = 0 at zero
  grind

theorem negative_energy_covers_ship {s : State} {shipRest : Rat}
    (zero : s.energy = 0) (included : shipRest ≤ s.positive) : shipRest ≤ s.negative := by
  unfold State.energy at zero
  grind

theorem photon_rocket {ship radiation energy : Rat} (causal : radiation.abs ≤ energy)
    (balance : ship + radiation = 0) : ship.abs ≤ energy := by
  rw [show ship = -radiation by grind, Rat.abs_neg]
  exact causal

end NoReaction.MomentumLedger
