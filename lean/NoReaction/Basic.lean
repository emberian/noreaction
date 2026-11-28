module

public import Std

@[expose] public section

/-! Exact ordered-field estimates over `Rat` shared across the momentum ledger,
pointwise energy conditions, FTL trilemma, and propellantless-drive classifier. -/
namespace NoReaction

theorem abs_le_iff {x b : Rat} : x.abs ≤ b ↔ -b ≤ x ∧ x ≤ b := by
  unfold Rat.abs
  split <;> grind

theorem abs_lt_iff {x b : Rat} : x.abs < b ↔ -b < x ∧ x < b := by
  unfold Rat.abs
  split <;> grind

theorem abs_mul_nonneg (x : Rat) {y : Rat} (hy : 0 ≤ y) :
    (x * y).abs = x.abs * y := by
  rcases Rat.le_total (a := 0) (b := x) with hx | hx
  · rw [Rat.abs_of_nonneg hx, Rat.abs_of_nonneg (Rat.mul_nonneg hx hy)]
  · have h := Rat.mul_le_mul_of_nonneg_right hx hy
    rw [Rat.abs_of_nonpos hx, Rat.abs_of_nonpos (by grind)]
    grind

theorem square_nonneg (x : Rat) : 0 ≤ x * x := by
  rcases Rat.le_total (a := 0) (b := x) with hx | hx
  · exact Rat.mul_nonneg hx hx
  · have := Rat.mul_nonneg (a := -x) (b := -x) (by grind) (by grind)
    grind

theorem abs_sub_le_sum {x y a b : Rat} (hx : x.abs ≤ a) (hy : y.abs ≤ b) :
    (x - y).abs ≤ a + b := by
  rw [abs_le_iff] at *
  grind

/-- A rational quadratic nonnegative on `(0, 1)` has nonnegative constant term. -/
theorem quadratic_at_zero {a b c : Rat}
    (h : ∀ d : Rat, 0 < d → d < 1 → 0 ≤ a * d * d + b * d + c) : 0 ≤ c := by
  apply Classical.byContradiction
  intro hc
  have hc' : c < 0 := Rat.not_le.mp hc
  let den := 1 + a.abs + b.abs - c
  have ha := (abs_le_iff (x := a) (b := a.abs)).mp Rat.le_refl
  have hb := (abs_le_iff (x := b) (b := b.abs)).mp Rat.le_refl
  have ha0 := Rat.abs_nonneg (x := a)
  have hb0 := Rat.abs_nonneg (x := b)
  have hd : 0 < den := by dsimp [den]; grind
  let d := -c / den
  have hd0 : 0 < d := (Rat.lt_div_iff hd).mpr (by grind)
  have hd1 : d < 1 := (Rat.div_lt_iff hd).mpr (by dsimp [den]; grind)
  have heq : d * den = -c := Rat.div_mul_cancel (Rat.ne_of_gt hd)
  have h₁ := Rat.mul_le_mul_of_nonneg_right ha.2 (Rat.le_of_lt hd0)
  have h₂ := Rat.mul_le_mul_of_nonneg_left (Rat.le_of_lt hd1) ha0
  have h₃ := Rat.mul_le_mul_of_nonneg_right (show a * d ≤ a.abs by grind) (Rat.le_of_lt hd0)
  have h₄ := Rat.mul_le_mul_of_nonneg_right hb.2 (Rat.le_of_lt hd0)
  have h₅ := Rat.mul_pos (show 0 < 1 - c by grind) hd0
  have h₆ := h d hd0 hd1
  dsimp only [den] at heq
  grind

end NoReaction
