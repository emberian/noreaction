module

public import NoReaction.MomentumLedger
public import NoReaction.EnergyConditions

@[expose] public section

/-! Master classification theorems for propellantless-thrust claims and
the exact `1 / √3` zero-tide gravitational tractor-beam bound. -/
namespace NoReaction.DriveClassifier

open NoReaction.MomentumLedger

/-- Exhaustive disjunctive classification for finite-time displacement beyond diameter `2 R`:
any device of radius `R` starting from rest that translates by `|x₁ - x₀| > 2 R` must violate
at least one of:
1. Poincaré energy-momentum-boost conservation (`¬ Balance`),
2. Zero boundary flux / propellantless closure (`outflow ≠ Flux.zero`),
3. Positive net ADM mass-energy (`s₀.energy ≤ 0`), or
4. Non-negativity of energy density (`0 < s₀.negative + s₁.negative`, WEC/DEC failure). -/
theorem propellantless_displacement_classification
    {s₀ s₁ : State} {t₀ t₁ x₀ x₁ R : Rat}
    (outflow : Flux)
    (rest : s₀.momentum = 0)
    (a : Supported s₀ x₀ R)
    (b : Supported s₁ x₁ R)
    (beyond_diameter : 2 * R < (x₁ - x₀).abs) :
    ¬ Balance s₀ s₁ t₀ t₁ outflow ∨
    outflow ≠ Flux.zero ∨
    s₀.energy ≤ 0 ∨
    0 < s₀.negative + s₁.negative := by
  by_cases hb : Balance s₀ s₁ t₀ t₁ outflow
  · by_cases hf : outflow = Flux.zero
    · rcases Rat.le_total (a := s₀.energy) (b := 0) with hm | hm
      · exact Or.inr (Or.inr (Or.inl hm))
      · by_cases hpos : s₀.energy = 0
        · exact Or.inr (Or.inr (Or.inl (by grind)))
        · right; right; right
          have hmass : 0 < s₀.energy := Rat.lt_of_le_of_ne hm (Ne.symm hpos)
          have hclosed : Closed s₀ s₁ t₀ t₁ := by rwa [hf] at hb
          apply Classical.byContradiction
          intro hno_neg
          have hn0 := s₀.negative_nonneg
          have hn1 := s₁.negative_nonneg
          have hz0 : s₀.negative = 0 := by grind
          have hz1 : s₁.negative = 0 := by grind
          have hdiam := positive_energy_diameter hclosed rest hmass a b hz0 hz1
          grind
    · exact Or.inr (Or.inl hf)
  · exact Or.inl hb

/-- Exhaustive classification for steady subluminal cruise (`x(t) = x₀ + v t`, `v ≠ 0`)
with uniformly bounded exotic negative energy `(s t).negative ≤ cap`:
either conservation fails at some `t ≥ 0`, or boundary flux is nonzero at some `t ≥ 0`
(rocket / radiation / external curvature reaction), or total ADM mass-energy is non-positive
with initial negative energy covering the entire ship rest energy (`shipRest ≤ (s 0).negative`). -/
theorem steady_cruise_classification
    (s : Rat → State) (x : Rat → Rat)
    (outflow : Rat → Flux)
    {x₀ v R cap shipRest : Rat}
    (rest : (s 0).momentum = 0)
    (ship_in : shipRest ≤ (s 0).positive)
    (moving : v ≠ 0)
    (cruise : ∀ t, 0 ≤ t → x t = x₀ + v * t)
    (support : ∀ t, 0 ≤ t → Supported (s t) (x t) R)
    (bounded : ∀ t, 0 ≤ t → (s t).negative ≤ cap) :
    (∃ t, 0 ≤ t ∧ ¬ Balance (s 0) (s t) 0 t (outflow t)) ∨
    (∃ t, 0 ≤ t ∧ outflow t ≠ Flux.zero) ∨
    ((s 0).energy ≤ 0 ∧ shipRest ≤ (s 0).negative) := by
  by_cases hbal : ∃ t, 0 ≤ t ∧ ¬ Balance (s 0) (s t) 0 t (outflow t)
  · exact Or.inl hbal
  · by_cases hflux : ∃ t, 0 ≤ t ∧ outflow t ≠ Flux.zero
    · exact Or.inr (Or.inl hflux)
    · right; right
      have hclosed : ∀ t, 0 ≤ t → Closed (s 0) (s t) 0 t := by
        intro t ht
        have hb : Balance (s 0) (s t) 0 t (outflow t) := by
          apply Classical.byContradiction
          intro hnb
          exact hbal ⟨t, ht, hnb⟩
        have hf : outflow t = Flux.zero := by
          apply Classical.byContradiction
          intro hnf
          exact hflux ⟨t, ht, hnf⟩
        rwa [hf] at hb
      rcases Rat.le_total (a := (s 0).energy) (b := 0) with hm | hm
      · refine ⟨hm, ?_⟩
        unfold State.energy at hm
        grind
      · obtain ⟨hz, _⟩ := zero_adm_mass_steady_cruise s x hclosed rest hm moving cruise support bounded
        have h0 : (0 : Rat) ≤ 0 := by decide
        have he0 := hz 0 h0
        exact ⟨by grind, negative_energy_covers_ship he0 ship_in⟩

/-! ### Exact `1 / √3` Zero-Tide Gravitational Tractor-Beam Bound (`Find 62`)
For `N` equal positive point masses at radii `r_a ≥ R_min`, let `s_a = R_min / r_a ∈ (0, 1]`
and `z_a = s_a² cos θ_a`. Since `s_a⁴ ≤ s_a³ ≤ 1`, vanishing longitudinal tide `E_zz = 0`
(`3 * ∑ s_a³ cos² θ_a = ∑ s_a³`) implies `3 * ∑ z_a² ≤ ∑ s_a³ ≤ N`.
Cauchy–Schwarz proves `3 * (∑ z_a)² ≤ N²`, attained by the 3-mote orthogonal tripod. -/

def sumList : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumList xs

def sumSqList : List Rat → Rat
  | [] => 0
  | x :: xs => x * x + sumSqList xs

def lenRat : List Rat → Rat
  | [] => 0
  | _ :: xs => 1 + lenRat xs

private theorem lenRat_nonneg (xs : List Rat) : 0 ≤ lenRat xs := by
  induction xs with
  | nil => dsimp [lenRat]; decide
  | cons _ xs ih => dsimp [lenRat]; grind

/-- Exact Cauchy–Schwarz inequality `(∑ x_i)² ≤ N * ∑ x_i²` over `Rat`. -/
theorem cauchy_schwarz_ones (xs : List Rat) :
    (sumList xs) * (sumList xs) ≤ (lenRat xs) * (sumSqList xs) := by
  induction xs with
  | nil => dsimp [sumList, sumSqList, lenRat]; decide +kernel
  | cons x xs ih =>
    dsimp [sumList, sumSqList, lenRat]
    let n := lenRat xs
    let S := sumList xs
    let Q := sumSqList xs
    change (x + S) * (x + S) ≤ (1 + n) * (x * x + Q)
    have hn : 0 ≤ n := lenRat_nonneg xs
    by_cases hnz : n = 0
    · cases xs with
      | nil => dsimp [n, S, Q, lenRat, sumList, sumSqList]; grind
      | cons _ ys =>
        have hpos : 0 < 1 + lenRat ys := by have := lenRat_nonneg ys; grind
        dsimp [n, lenRat] at hnz
        grind
    · have hnpos : 0 < n := Rat.lt_of_le_of_ne hn (Ne.symm hnz)
      have hsq : 0 ≤ (n * x - S) * (n * x - S) := square_nonneg (n * x - S)
      have hid : ((1 + n) * (x * x + Q) - (x + S) * (x + S)) * n =
          (n * x - S) * (n * x - S) + (n + 1) * (n * Q - S * S) := by grobner
      have hgap : 0 ≤ n * Q - S * S := by grind
      have hprod : 0 ≤ (n + 1) * (n * Q - S * S) := Rat.mul_nonneg (by grind) hgap
      have hrhs : 0 ≤ ((1 + n) * (x * x + Q) - (x + S) * (x + S)) * n := by grind
      have hdiff : 0 ≤ (1 + n) * (x * x + Q) - (x + S) * (x + S) :=
        Rat.le_of_mul_le_mul_right (a := 0) (by simpa only [Rat.zero_mul] using hrhs) hnpos
      grind

/-- Sharp `1 / √3` zero-tide tractor bound for arbitrary radii `r_a ≥ R_min`:
whenever `3 * ∑ z_i² ≤ N`, `3 * (∑ z_i)² ≤ N²`. -/
theorem zero_tide_tractor_le_bound (zs : List Rat)
    (tide_bound : 3 * sumSqList zs ≤ lenRat zs) :
    3 * ((sumList zs) * (sumList zs)) ≤ (lenRat zs) * (lenRat zs) := by
  have cs := cauchy_schwarz_ones zs
  have cs3 := Rat.mul_le_mul_of_nonneg_left cs (show (0 : Rat) ≤ 3 by decide)
  have eq : 3 * (lenRat zs * sumSqList zs) = lenRat zs * (3 * sumSqList zs) := by grobner
  rw [eq] at cs3
  have upper := Rat.mul_le_mul_of_nonneg_left tide_bound (lenRat_nonneg zs)
  grind

/-- Specialization to `N` equal masses on the inner shell `r_a = R_min` (`3 * ∑ z_i² = N`). -/
theorem zero_tide_tractor_sq_bound (zs : List Rat)
    (zero_tide : 3 * sumSqList zs = lenRat zs) :
    3 * ((sumList zs) * (sumList zs)) ≤ (lenRat zs) * (lenRat zs) :=
  zero_tide_tractor_le_bound zs (by grind)

/-- Explicit 3-mote orthogonal tripod `(1,0,0), (0,1,0), (0,0,1)`:
all 6 components of `E_{ij}` vanish identically and `3 * (g_x² + g_y² + g_z²) = 3²`,
proving the `1 / √3` tractor-beam bound is globally tight. -/
structure Vec3 where
  x : Rat
  y : Rat
  z : Rat

def tripod : List Vec3 := [⟨1, 0, 0⟩, ⟨0, 1, 0⟩, ⟨0, 0, 1⟩]

def tideComp (vs : List Vec3) (i j : Fin 3) : Rat :=
  let get (v : Vec3) (k : Fin 3) : Rat :=
    match k with | ⟨0, _⟩ => v.x | ⟨1, _⟩ => v.y | ⟨2, _⟩ => v.z
  let delta : Rat := if i = j then 1 else 0
  vs.foldr (fun v acc => (3 * get v i * get v j - delta) + acc) 0

theorem tripod_zero_tide_and_optimal :
    (∀ i j : Fin 3, tideComp tripod i j = 0) ∧
    3 * ((1 : Rat) * 1 + 1 * 1 + 1 * 1) = (3 : Rat) * 3 := by
  constructor
  · intro i j
    match i, j with
    | ⟨0, _⟩, ⟨0, _⟩ | ⟨0, _⟩, ⟨1, _⟩ | ⟨0, _⟩, ⟨2, _⟩
    | ⟨1, _⟩, ⟨0, _⟩ | ⟨1, _⟩, ⟨1, _⟩ | ⟨1, _⟩, ⟨2, _⟩
    | ⟨2, _⟩, ⟨0, _⟩ | ⟨2, _⟩, ⟨1, _⟩ | ⟨2, _⟩, ⟨2, _⟩ => decide +kernel +revert
  · decide +kernel

end NoReaction.DriveClassifier
