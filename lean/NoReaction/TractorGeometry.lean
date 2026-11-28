module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.Order.Chebyshev
public import Mathlib.LinearAlgebra.Matrix.Rank
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

@[expose] public section

namespace NoReaction.TractorGeometry

open Finset
noncomputable section

structure MoteConfig (N : ℕ) where
  G : ℝ
  m : ℝ
  R_min : ℝ
  r : Fin N → ℝ
  n : Fin N → Fin 3 → ℝ

structure MoteConfig.Valid {N : ℕ} (c : MoteConfig N) : Prop where
  gravity : 0 < c.G
  mass : 0 < c.m
  radius : 0 < c.R_min
  outside : ∀ a, c.R_min ≤ c.r a
  unit : ∀ a, ∑ i, (c.n a i)^2 = 1

variable {N : ℕ} (c : MoteConfig N)

def strength (a : Fin N) := c.G * c.m / c.r a ^ 2
def weight (a : Fin N) := c.G * c.m / c.r a ^ 3

def gravField (i : Fin 3) := ∑ a, strength c a * c.n a i

def tidalTensor : Matrix (Fin 3) (Fin 3) ℝ := fun i j =>
  ∑ a, weight c a * (3 * c.n a i * c.n a j - if i = j then 1 else 0)

private theorem gram (h : tidalTensor c = 0) (i j : Fin 3) :
    ∑ a, 3 * weight c a * c.n a i * c.n a j =
      if i = j then ∑ a, weight c a else 0 := by
  have e := congrFun (congrFun h i) j
  change ∑ a, weight c a * (3 * c.n a i * c.n a j - if i = j then 1 else 0) = 0 at e
  simp only [mul_sub, sum_sub_distrib, sub_eq_zero] at e
  split_ifs at * <;> simpa [mul_left_comm, mul_comm, mul_assoc] using e

private theorem three_le_count [Nonempty (Fin N)] (v : c.Valid) (h : tidalTensor c = 0) : 3 ≤ N := by
  let A : Matrix (Fin 3) (Fin N) ℝ := fun i a => 3 * weight c a * c.n a i
  let B : Matrix (Fin N) (Fin 3) ℝ := c.n
  let w := ∑ a, weight c a
  have hw : 0 < w := Finset.sum_pos (fun a _ => div_pos (mul_pos v.gravity v.mass)
    (pow_pos (v.radius.trans_le (v.outside a)) _)) univ_nonempty
  have eq : A * B = w • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
    ext i j
    rw [Matrix.mul_apply]
    simpa [A, B, w, Matrix.one_apply, Matrix.smul_apply] using gram c h i j
  have rank := (Matrix.rank_mul_le_left A B).trans A.rank_le_card_width
  rw [eq, Matrix.rank_smul_of_mem_nonZeroDivisors _ (mem_nonZeroDivisors_iff_ne_zero.mpr hw.ne'),
    Matrix.rank_one] at rank
  simpa using rank

theorem one_mote_no_zero_tide (c : MoteConfig 1) (v : c.Valid) : tidalTensor c ≠ 0 :=
  fun h => (by decide : ¬ 3 ≤ 1) (three_le_count c v h)

theorem two_motes_no_zero_tide (c : MoteConfig 2) (v : c.Valid) : tidalTensor c ≠ 0 :=
  fun h => (by decide : ¬ 3 ≤ 2) (three_le_count c v h)

private theorem isotropic (h : tidalTensor c = 0) (u : Fin 3 → ℝ) :
    ∑ a, 3 * weight c a * (∑ i, c.n a i * u i)^2 = (∑ a, weight c a) * ∑ i, (u i)^2 := by
  calc
    _ = ∑ a, ∑ i, ∑ j, (3 * weight c a * c.n a i * c.n a j) * (u i * u j) := by
      apply sum_congr rfl
      intro a _
      simp only [sq, sum_mul, mul_sum]
      apply sum_congr rfl
      intro i _
      apply sum_congr rfl
      intro j _
      ring
    _ = ∑ i, ∑ j, (∑ a, 3 * weight c a * c.n a i * c.n a j) * (u i * u j) := by
      rw [sum_comm]
      apply sum_congr rfl
      intro i _
      rw [sum_comm]
      simp only [sum_mul]
    _ = _ := by simp_rw [gram c h]; simp [mul_sum, sq]

theorem zero_tide_tractor_bound_3d (v : c.Valid) (h : tidalTensor c = 0) :
    3 * (∑ i, (gravField c i)^2) ≤ (c.G * (N : ℝ) * c.m / c.R_min^2)^2 := by
  let u := gravField c
  let S := ∑ i, (u i)^2
  let d := fun a => ∑ i, c.n a i * u i
  have hs : 0 ≤ S := sum_nonneg fun _ _ => sq_nonneg _
  have hr a := v.radius.trans_le (v.outside a)
  have gm := mul_pos v.gravity v.mass
  have coef a : (strength c a)^2 ≤ c.G * c.m / c.R_min * weight c a := by
    dsimp [strength, weight]
    field_simp [hr a, v.radius]
    nlinarith [mul_nonneg (sub_nonneg.mpr (v.outside a)) (sq_nonneg (c.G * c.m))]
  have top : ∑ a, weight c a ≤ N * (c.G * c.m / c.R_min^3) := by
    calc
      _ ≤ ∑ _a : Fin N, c.G * c.m / c.R_min^3 := sum_le_sum fun a _ =>
        div_le_div_of_nonneg_left gm.le (pow_pos v.radius _) (pow_le_pow_left₀ v.radius.le (v.outside a) _)
      _ = _ := by simp
  have component : ∑ a, strength c a * d a = S := by
    dsimp [d, S]
    simp only [mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro i _
    simp only [← mul_assoc, ← sum_mul]
    change u i * u i = (u i)^2
    ring
  have cs := sq_sum_le_card_mul_sum_sq (s := univ) (f := fun a => strength c a * d a)
  rw [component] at cs
  simp only [card_univ, Fintype.card_fin] at cs
  have bound : ∑ a, (strength c a * d a)^2 ≤
      (c.G*c.m/c.R_min) * ∑ a, weight c a * (d a)^2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro a _
    rw [mul_pow, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (coef a) (sq_nonneg _)
  have iso := isotropic c h u
  change (∑ a, 3 * weight c a * (d a)^2) = (∑ a, weight c a) * S at iso
  simp only [mul_assoc, ← mul_sum] at iso
  have chain := cs.trans (mul_le_mul_of_nonneg_left bound (Nat.cast_nonneg N))
  have cap := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right top hs)
    (show 0 ≤ (N:ℝ) * (c.G*c.m/c.R_min) by exact mul_nonneg (Nat.cast_nonneg _) (div_nonneg gm.le v.radius.le))
  have large : 3 * S^2 ≤ (c.G * N * c.m / c.R_min^2)^2 * S := by
    calc
      _ ≤ (N:ℝ) * (c.G*c.m/c.R_min) * (3 * ∑ a, weight c a * (d a)^2) := by linarith only [chain]
      _ ≤ _ := by
        rw [iso]
        convert cap using 1; ring
  by_cases zero : S = 0
  · change 3 * S ≤ _
    rw [zero, mul_zero]
    exact sq_nonneg _
  · exact le_of_mul_le_mul_right (by nlinarith only [large] : (3*S)*S ≤ _)
      (lt_of_le_of_ne hs (Ne.symm zero))

def orthogonalTripod (G m R : ℝ) : MoteConfig 3 :=
  ⟨G, m, R, fun _ => R, fun a i => if a = i then 1 else 0⟩

theorem tripod_achieves_zero_tide_and_bound {G m R : ℝ} (hg : 0 < G) (hm : 0 < m) (hr : 0 < R) :
    let c := orthogonalTripod G m R
    c.Valid ∧ tidalTensor c = 0 ∧ 3 * (∑ i, (gravField c i)^2) = (G * 3 * m / R^2)^2 := by
  refine ⟨⟨hg, hm, hr, fun _ => le_rfl, fun a => by simp [orthogonalTripod, ite_pow]⟩, ?_, ?_⟩
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [tidalTensor, weight, orthogonalTripod, Fin.sum_univ_three] <;> ring
  · simp [gravField, strength, orthogonalTripod]
    ring

end
end NoReaction.TractorGeometry
