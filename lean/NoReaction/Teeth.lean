module

public meta import Lean.Elab.Command
public import NoReaction.MomentumLedger
public import NoReaction.FTLTrilemma
public import NoReaction.TractorGeometry
public import NoReaction.FieldTails
public import NoReaction.PayloadDelivery

@[expose] public section
namespace NoReaction.Teeth
open MomentumLedger

/-- Radius-one ledger, initial mass one, zero momentum and boost at every time. -/
def deepening (t : Rat) : State :=
  ⟨1+t.abs, t.abs, by have := Rat.abs_nonneg (x := t); grind, Rat.abs_nonneg, 0, 0⟩

private theorem deepening_energy (t : Rat) : (deepening t).energy = 1 := by
  dsimp [State.energy, deepening]; grind

private theorem deepening_closed (t : Rat) : Closed (deepening 0) (deepening t) 0 t := by
  constructor <;> simp [Flux.zero, State.boost, deepening, State.energy]

private theorem deepening_supported (t : Rat) (ht : 0 ≤ t) : Supported (deepening t) (t/2) 1 := by
  refine ⟨by decide, ?_⟩
  rw [deepening_energy]
  change (0 - t / 2 * 1).abs ≤ 1 * (1 + t.abs + t.abs)
  rw [Rat.abs_of_nonneg ht, Rat.abs_of_nonpos (by linarith)]
  linarith

theorem bounded_energy_tooth :
    ¬ (∀ (s : Rat → State), (∀ t, 0 ≤ t → Closed (s 0) (s t) 0 t) →
      (s 0).momentum = 0 → 0 ≤ (s 0).energy →
      (∀ t, 0 ≤ t → Supported (s t) (t/2) 1) → (s 0).energy = 0) := by
  intro h
  have e := h deepening (fun t _ => deepening_closed t) rfl (by rw [deepening_energy]; decide)
    deepening_supported
  rw [deepening_energy] at e
  exact (by decide : (1:Rat) ≠ 0) e

theorem unbounded_deepening (cap : Rat) : ∃ t, 0 ≤ t ∧ cap < (deepening t).negative := by
  refine ⟨cap.abs+1, by have := Rat.abs_nonneg (x := cap); grind, ?_⟩
  change cap < (cap.abs+1).abs
  have h := (NoReaction.abs_le_iff (x := cap)).mp (Rat.le_refl (a := cap.abs))
  rw [Rat.abs_of_nonneg (by have := Rat.abs_nonneg (x := cap); grind)]
  grind

/-- Keep strict positive mass while dropping only nonnegative density. -/
theorem negative_energy_tooth :
    ¬ (∀ (a b : State) (x y : Rat), Closed a b 0 8 → a.momentum = 0 →
      0 < a.energy → Supported a x 1 → Supported b y 1 → (y-x).abs ≤ 2*1) := by
  intro h
  exact (by decide +kernel : ¬ ((8:Rat)/2 - 0/2).abs ≤ 2*1)
    (h (deepening 0) (deepening 8) _ _ (deepening_closed 8) rfl
      (by rw [deepening_energy]; decide) (deepening_supported 0 (by decide))
      (deepening_supported 8 (by decide)))

/-- Two separated equal and opposite point energies have constant signed moment. -/
def bondiPair (x : Rat) := ofComponents
  [⟨x+1, 1, 0, 0, by decide, by decide⟩, ⟨x-1, 0, 1, 0, by decide, by decide⟩]

theorem bondi_pair_displacement (D : Rat) :
    ∃ x, D < x ∧ 2 < x ∧ (bondiPair 0).energy = 0 ∧ (bondiPair 0).momentum = 0 ∧
      Closed (bondiPair 0) (bondiPair x) 0 x ∧ Supported (bondiPair x) x 1 := by
  let x := D.abs + 3
  have h := (NoReaction.abs_le_iff (x := D)).mp (Rat.le_refl (a := D.abs))
  have hn := Rat.abs_nonneg (x := D)
  refine ⟨x, by dsimp [x]; grind, by dsimp [x]; grind, by norm_num [bondiPair, ofComponents, State.energy],
    by norm_num [bondiPair, ofComponents], ?_, ?_⟩
  · constructor <;> dsimp [bondiPair, ofComponents, State.energy, State.boost, Flux.zero] <;> ring
  · refine ⟨by decide, ?_⟩
    norm_num [bondiPair, ofComponents, State.energy, Rat.abs]
    split_ifs <;> linarith

def rocketStart : State := ⟨5, 0, by decide, by decide, 0, 0⟩
def rocketEnd : State := ⟨3, 0, by decide, by decide, 2, 12⟩

theorem photon_rocket_crossing : Balance rocketStart rocketEnd 0 6 (Flux.crossing 0 0 2 (-2)) := by
  constructor <;> decide +kernel

theorem closed_tooth :
    ¬ (∀ (a b : State) (x y : Rat), a.momentum = 0 → 0 < a.energy →
      Supported a x 1 → Supported b y 1 → a.negative = 0 → b.negative = 0 →
      (y-x).abs ≤ 2*1) := by
  intro h
  exact (by decide +kernel : ¬ ((4:Rat)-0).abs ≤ 2*1)
    (h rocketStart rocketEnd 0 4 rfl (by norm_num [rocketStart, State.energy])
      (by unfold Supported; decide +kernel) (by unfold Supported; decide +kernel) rfl rfl)

theorem admissible_tooth :
    ¬ ∀ q u, FTLTrilemma.Subluminal (FTLTrilemma.lorentzBoost q u) ↔ FTLTrilemma.Subluminal u := by
  intro h
  exact (by unfold FTLTrilemma.Subluminal; decide +kernel : ¬ FTLTrilemma.Subluminal (FTLTrilemma.lorentzBoost 2 ⟨1, 0⟩))
    ((h 2 ⟨1, 0⟩).mpr (by unfold FTLTrilemma.Subluminal; decide +kernel))

theorem coulomb_tooth :
    ¬ ∀ p : ℝ, 3 < p → MeasureTheory.Integrable
      (fun x : FieldLedger.E3 => x 0 * FieldLedger.halfTail p x) :=
  fun h => FieldLedger.coulomb_obstruction.2.1 (h 4 (by norm_num))

open TractorGeometry

def collinear : MoteConfig 3 := ⟨1, 1, 1, fun _ => 1, fun _ i => if i = 0 then 1 else 0⟩

theorem zero_tide_tooth :
    ¬ ∀ c : MoteConfig 3, c.Valid →
      3 * (∑ i, (gravField c i)^2) ≤ (c.G * 3 * c.m / c.R_min^2)^2 := by
  intro h
  have v : collinear.Valid := ⟨by norm_num [collinear], by norm_num [collinear], by norm_num [collinear],
    fun _ => le_rfl, fun _ => by simp [collinear, ite_pow]⟩
  have := h collinear v
  norm_num [collinear, gravField, strength, Fin.sum_univ_three] at this

theorem minimum_radius_tooth :
    ¬ ∀ c : MoteConfig 3, 0 < c.G → 0 < c.m → 0 < c.R_min →
      (∀ a, 0 < c.r a) → (∀ a, ∑ i, (c.n a i)^2 = 1) → tidalTensor c = 0 →
      3 * (∑ i, (gravField c i)^2) ≤ (c.G * 3 * c.m / c.R_min^2)^2 := by
  intro h
  let t := orthogonalTripod 1 1 1
  let c := {t with R_min := 2}
  obtain ⟨valid, tide, eq⟩ := tripod_achieves_zero_tide_and_bound (G := 1) (m := 1) (R := 1)
    (by norm_num) (by norm_num) (by norm_num)
  have bad := h c valid.gravity valid.mass (by norm_num [c]) (fun _ => valid.radius) valid.unit tide
  change 3 * (∑ i, (gravField t i)^2) ≤ (1 * 3 * 1 / (2:ℝ)^2)^2 at bad
  rw [show 3 * (∑ i, (gravField t i)^2) = _ from eq] at bad
  norm_num at bad

open PayloadDelivery in
theorem causal_remnant_tooth :
    ¬ ∀ (M_i m E_rem : ℝ) (v P_rem : E3),
      0 < m → ‖v‖ < 1 →
      M_i = lorentzFactor v * m + E_rem →
      (0 : E3) = (lorentzFactor v * m) • v + P_rem →
      lorentzFactor v * m * (1 + ‖v‖) ≤ M_i := by
  intro h
  let v : E3 := WithLp.toLp 2 fun i : Fin 3 => if i = 0 then (3 / 5 : ℝ) else 0
  have hv_norm : ‖v‖ = 3 / 5 := by
    rw [PiLp.norm_eq_of_L2]
    simp [v, Fin.sum_univ_three]
    norm_num
  have hv : ‖v‖ < 1 := by rw [hv_norm]; norm_num
  let γ := lorentzFactor v
  have hγ : 0 < γ := lorentzFactor_pos hv
  have bad := h 0 1 (-γ) v (-((γ * 1) • v)) (by norm_num) hv (by ring)
    (add_neg_cancel ((γ * 1) • v)).symm
  rw [hv_norm] at bad
  linarith

theorem shell_positivity_tooth :
    ¬ ∀ (σ₀ b : ℝ), 0 < σ₀ →
      |(∫ u in (-1:ℝ)..1, σ₀ * (1 + b * u) * u) /
        (∫ u in (-1:ℝ)..1, σ₀ * (1 + b * u))| ≤ 1 / 3 := by
  intro h
  have bad := h 1 2 (by norm_num)
  rw [shell_axial_ratio (by norm_num) 2] at bad
  norm_num at bad

-- Register a theorem only if its kernel type is the negation of a universal claim.
open Lean Elab Command in
elab "#tooth " n:ident : command => do
  let name ← liftCoreM (realizeGlobalConstNoOverloadWithInfo n)
  let .thmInfo info ← getConstInfo name | throwErrorAt n "expected a theorem"
  unless info.type.isAppOfArity ``Not 1 && info.type.appArg!.isForall do
    throwErrorAt n "expected a negated universal statement"

#tooth bounded_energy_tooth
#tooth negative_energy_tooth
#tooth closed_tooth
#tooth admissible_tooth
#tooth coulomb_tooth
#tooth zero_tide_tooth
#tooth minimum_radius_tooth
#tooth causal_remnant_tooth
#tooth shell_positivity_tooth

end NoReaction.Teeth
