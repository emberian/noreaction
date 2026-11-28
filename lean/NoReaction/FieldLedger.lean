module

public import NoReaction.FieldTails

public import Mathlib.MeasureTheory.Integral.DivergenceTheorem
public import Mathlib.Analysis.Calculus.ContDiff.Operations
public import Mathlib.Analysis.Calculus.FDeriv.Mul
public import Mathlib.MeasureTheory.Integral.IntegralEqImproper
public import Mathlib.Order.Fin.Tuple
public import Mathlib.MeasureTheory.Integral.Bochner.Set
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.FunProp
public import Mathlib.Tactic.GCongr
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

@[expose] public section
noncomputable section

namespace NoReaction.FieldLedger
open MeasureTheory Set Filter
open scoped Topology

abbrev Space (d : ℕ) := Fin d → ℝ
abbrev Current (d : ℕ) := Fin (d+1) → Space (d+1) → ℝ

variable {d : ℕ}

def divergence (J : Current d) (z : Space (d+1)) :=
  ∑ k, fderiv ℝ (J k) z (Pi.single k 1)

structure StressEnergy (d : ℕ) where
  column : Fin (d+1) → Current d
  smooth : ∀ j k, ContDiff ℝ 1 (column j k)
  conserved : ∀ j z, divergence (column j) z = 0
  symmetric : ∀ j z, column j 0 z = column 0 j z

def boost (T : StressEnergy d) (j : Fin d) : Current d :=
  fun k z => z 0 * T.column j.succ k z - z j.succ * T.column 0 k z

private theorem weighted_divergence (J : Current d) (hJ : ∀ k, Differentiable ℝ (J k))
    (i : Fin (d+1)) (z : Space (d+1)) :
    divergence (fun k x => x i * J k x) z = J i z + z i * divergence J z := by
  unfold divergence
  have hd k := ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (d+1) => ℝ) i).hasFDerivAt
    (x := z)).mul ((hJ k z).hasFDerivAt)
  calc
    _ = ∑ k, (J k z * ((Pi.single k 1 : Space (d+1)) i) + z i * fderiv ℝ (J k) z (Pi.single k 1)) := by
      apply Finset.sum_congr rfl
      intro k _
      exact (congrArg (fun L : Space (d+1) →L[ℝ] ℝ => L (Pi.single k 1)) (hd k).fderiv).trans
        (by simp [add_comm])
    _ = _ := by simp [Finset.sum_add_distrib, Pi.single_apply, ← Finset.mul_sum]

theorem local_boost_identity (T : StressEnergy d) (j : Fin d) (z : Space (d+1)) :
    divergence (boost T j) z = T.column j.succ 0 z - T.column 0 j.succ z := by
  have hd i k := (T.smooth i k).differentiable (by decide)
  have h (i l : Fin (d+1)) (k) : Differentiable ℝ (fun x : Space (d+1) => x i * T.column l k x) :=
    (differentiable_apply i).mul (hd l k)
  have sub : divergence (boost T j) z =
      divergence (fun k x => x 0 * T.column j.succ k x) z -
      divergence (fun k x => x j.succ * T.column 0 k x) z := by
    simp only [divergence, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro k _
    unfold boost
    rw [fderiv_fun_sub ((h 0 j.succ k) z) ((h j.succ 0 k) z)]
    rfl
  rw [sub, weighted_divergence _ (hd _) , weighted_divergence _ (hd _)]
  simp [T.conserved]

theorem boost_conserved (T : StressEnergy d) (j : Fin d) (z : Space (d+1)) :
    divergence (boost T j) z = 0 := by rw [local_boost_identity, T.symmetric, sub_self]

def corner (t R : ℝ) : Space (d+1) := Fin.cons t fun _ => R

def charge (J : Current d) (t R : ℝ) :=
  ∫ x in Icc (fun _ : Fin d => -R) (fun _ => R), J 0 (Fin.cons t x)

def faceIntegral (J : Current d) (a b : Space (d+1)) (i : Fin (d+1)) (u : ℝ) :=
  ∫ x in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), J i (i.insertNth u x)

def flux (J : Current d) (s t R : ℝ) :=
  ∑ i : Fin d, (faceIntegral J (corner s (-R)) (corner t R) i.succ R -
    faceIntegral J (corner s (-R)) (corner t R) i.succ (-R))

/-- The time faces are the endpoint charges. All other faces contribute outward flux. -/
theorem box_balance (J : Current d) (smooth : ∀ k, Differentiable ℝ (J k))
    (localLaw : ∀ x, divergence J x = 0) {s t R : ℝ} (ht : s ≤ t) (hr : 0 ≤ R) :
    charge J t R + flux J s t R = charge J s R := by
  let a : Space (d+1) := corner s (-R)
  let b : Space (d+1) := corner t R
  have hab : a ≤ b := Fin.forall_fin_succ.mpr ⟨ht, fun _ => neg_le_self hr⟩
  have hz : divergence J = 0 := funext localLaw
  have hi : IntegrableOn (divergence J) (Icc a b) := by rw [hz]; exact integrable_zero _ _ _
  have gauss := integral_divergence_of_hasFDerivAt_off_countable' a b hab J
    (fun k => fderiv ℝ (J k)) ∅ countable_empty (fun k => (smooth k).continuous.continuousOn)
    (fun x _ k => (smooth k x).hasFDerivAt) hi
  change (∫ x in Icc a b, divergence J x) =
    ∑ i, (faceIntegral J a b i (b i) - faceIntegral J a b i (a i)) at gauss
  rw [hz, Fin.sum_univ_succ] at gauss
  simp only [Pi.zero_apply, integral_zero] at gauss
  have timeFace u : faceIntegral J a b 0 u = charge J u R := by
    simp [faceIntegral, charge, a, b, corner, Function.comp_def, Fin.insertNth_zero']
  rw [timeFace, timeFace] at gauss
  change 0 = charge J t R - charge J s R + flux J s t R at gauss
  linarith only [gauss]

def moment (T : StressEnergy d) (j : Fin d) (t R : ℝ) :=
  ∫ x in Icc (fun _ : Fin d => -R) (fun _ => R), x j * T.column 0 0 (Fin.cons t x)

theorem boost_charge (T : StressEnergy d) (j : Fin d) (t R : ℝ) :
    charge (boost T j) t R = t * charge (T.column j.succ) t R - moment T j t R := by
  have hcont (i) : Continuous (fun x : Space d => T.column i 0 (Fin.cons t x)) :=
    (T.smooth i 0).continuous.comp (by fun_prop)
  simp only [charge, boost, Fin.cons_zero, Fin.cons_succ, moment]
  rw [integral_sub, integral_const_mul]
  · exact (continuous_const.mul (hcont _)).continuousOn.integrableOn_Icc
  · exact ((continuous_apply j).mul (hcont _)).continuousOn.integrableOn_Icc

theorem open_control_volume (T : StressEnergy d) (j : Fin d) {s t R : ℝ}
    (ht : s ≤ t) (hr : 0 ≤ R) :
    let E := T.column 0
    let P := T.column j.succ
    let K := boost T j
    charge E t R + flux E s t R = charge E s R ∧
    charge P t R + flux P s t R = charge P s R ∧
    charge K t R + flux K s t R = charge K s R ∧
    moment T j t R - moment T j s R =
      (t-s)*charge P s R - t*flux P s t R + flux K s t R := by
  have col i := box_balance (T.column i) (fun k => (T.smooth i k).differentiable (by decide))
    (T.conserved i) ht hr
  have hk := box_balance (boost T j) (fun k =>
    ((differentiable_apply 0).mul ((T.smooth j.succ k).differentiable (by decide))).sub
      ((differentiable_apply j.succ).mul ((T.smooth 0 k).differentiable (by decide))))
    (boost_conserved T j) ht hr
  refine ⟨col 0, col j.succ, hk, ?_⟩
  rw [boost_charge, boost_charge] at hk
  linear_combination -hk + t * col j.succ


/-- The same face ledger works with conditionally defined moments when both
endpoint moments use this common exhaustion. -/
theorem limiting_center_of_energy (T : StressEnergy d) (j : Fin d) {s t P M₀ M₁ : ℝ}
    (ht : s ≤ t)
    (momentum : Tendsto (charge (T.column j.succ) s) atTop (𝓝 P))
    (first : Tendsto (moment T j s) atTop (𝓝 M₀))
    (last : Tendsto (moment T j t) atTop (𝓝 M₁))
    (noMomentum : Tendsto (flux (T.column j.succ) s t) atTop (𝓝 0))
    (noBoost : Tendsto (flux (boost T j) s t) atTop (𝓝 0)) :
    M₁ - M₀ = (t-s)*P := by
  have eq := (eventually_ge_atTop (0:ℝ)).mono fun R hR =>
    (open_control_volume T j ht hR).2.2.2
  simpa using tendsto_nhds_unique_of_eventuallyEq (last.sub first)
    (((momentum.const_mul (t-s)).sub (noMomentum.const_mul t)).add noBoost) eq

/-- A uniform bound on the normal component on both spatial faces in each direction. -/
def BoundaryBound (J : Current 3) (s t R B : ℝ) :=
  ∀ (i : Fin 3) (z : Space 4), z ∈ Icc (corner s (-R)) (corner t R) →
    (z i.succ = -R ∨ z i.succ = R) → |J i.succ z| ≤ B

theorem flux_bound {J : Current 3} {s t R B : ℝ} (ht : s ≤ t) (hr : 0 ≤ R)
    (bound : BoundaryBound J s t R B) : ‖flux J s t R‖ ≤ 24 * (t-s) * (R^2 * B) := by
  let a : Space 4 := corner s (-R)
  let b : Space 4 := corner t R
  have hab : a ≤ b := Fin.forall_fin_succ.mpr ⟨ht, fun _ => neg_le_self hr⟩
  have face (i : Fin 3) (u : ℝ) (hu : u = -R ∨ u = R) :
      ‖faceIntegral J a b i.succ u‖ ≤ B * ((t-s)*(2*R)^2) := by
    let S := Icc (a ∘ i.succ.succAbove) (b ∘ i.succ.succAbove)
    have vol : volume.real S = (t-s)*(2*R)^2 := by
      unfold S
      rw [Measure.real, Real.volume_Icc_pi_toReal (a := a ∘ i.succ.succAbove)
        (b := b ∘ i.succ.succAbove) (fun k => hab (i.succ.succAbove k))]
      rw [Fin.prod_univ_succ]
      simp [a, b, corner, two_mul]
    rw [← vol]
    apply norm_setIntegral_le_of_norm_le_const isCompact_Icc.measure_lt_top
    intro x hx
    apply bound i
    · apply Fin.insertNth_mem_Icc.mpr
      refine ⟨?_, hx⟩
      change -R ≤ u ∧ u ≤ R
      rcases hu with h | h <;> rw [h] <;> exact ⟨by linarith, by linarith⟩
    · simpa using hu
  unfold flux
  calc
    _ ≤ ∑ i : Fin 3, ‖faceIntegral J a b i.succ R - faceIntegral J a b i.succ (-R)‖ :=
      norm_sum_le _ _
    _ ≤ ∑ _ : Fin 3, (B * ((t-s)*(2*R)^2) + B * ((t-s)*(2*R)^2)) :=
      Finset.sum_le_sum fun i _ => (norm_sub_le _ _).trans
        (add_le_add (face i R (Or.inr rfl)) (face i (-R) (Or.inl rfl)))
    _ = _ := by simp; ring

theorem flux_vanishes {J : Current 3} {s t : ℝ} (ht : s ≤ t) (B : ℝ → ℝ)
    (bound : ∀ᶠ R in atTop, BoundaryBound J s t R (B R))
    (decay : Tendsto (fun R => R^2 * B R) atTop (𝓝 0)) :
    Tendsto (flux J s t) atTop (𝓝 0) := by
  apply squeeze_zero_norm' _ (by simpa using decay.const_mul (24*(t-s)))
  filter_upwards [bound, eventually_ge_atTop (0:ℝ)] with R hb hr
  exact flux_bound ht hr hb

theorem boost_boundary_bound {T : StressEnergy 3} (j : Fin 3) {s t R B : ℝ}
    (energy : BoundaryBound (T.column 0) s t R B)
    (momentum : BoundaryBound (T.column j.succ) s t R B) :
    BoundaryBound (boost T j) s t R ((|s|+|t|+R)*B) := by
  intro i z hz hw
  have he := energy i z hz hw
  have hp := momentum i z hz hw
  have lo : s ≤ z 0 := hz.1 0
  have up : z 0 ≤ t := hz.2 0
  have ht : |z 0| ≤ |s|+|t| := abs_le.mpr
    ⟨by linarith [neg_abs_le s, abs_nonneg t], by linarith [le_abs_self t, abs_nonneg s]⟩
  have hx : |z j.succ| ≤ R := abs_le.mpr ⟨hz.1 j.succ, hz.2 j.succ⟩
  calc
    _ ≤ |z 0 * T.column j.succ i.succ z| + |z j.succ * T.column 0 i.succ z| := abs_sub _ _
    _ ≤ (|s|+|t|)*B + R*B := by
      rw [abs_mul, abs_mul]
      exact add_le_add (mul_le_mul ht hp (abs_nonneg _) (by positivity))
        (mul_le_mul hx he (abs_nonneg _) ((abs_nonneg _).trans hx))
    _ = _ := by ring

/-- Both time slices use the same spatial exhaustion. Finiteness of charges is
independent of boundary decay (a static uniform density has zero flux). -/
theorem charge_conserved_at_infinity {J : Current 3} {s t : ℝ} (ht : s ≤ t)
    (smooth : ∀ k, Differentiable ℝ (J k)) (law : ∀ z, divergence J z = 0)
    (finite_s : Integrable (fun x : Space 3 => J 0 (Fin.cons s x)))
    (finite_t : Integrable (fun x : Space 3 => J 0 (Fin.cons t x)))
    (vanishes : Tendsto (flux J s t) atTop (𝓝 0)) :
    (∫ x : Space 3, J 0 (Fin.cons t x)) = ∫ x : Space 3, J 0 (Fin.cons s x) := by
  have cover : AECover (volume : Measure (Space 3)) atTop
      (fun R : ℝ => Icc (fun _ => -R) (fun _ => R)) := by
    refine ⟨.of_forall fun x => ?_, fun _ => measurableSet_Icc⟩
    filter_upwards [eventually_ge_atTop ‖x‖] with R hr
    have h i := abs_le.mp (show |x i| ≤ R from (norm_le_pi_norm x i).trans hr)
    exact ⟨fun i => (h i).1, fun i => (h i).2⟩
  have hs := cover.integral_tendsto_of_countably_generated finite_s
  have ht' := cover.integral_tendsto_of_countably_generated finite_t
  have eq : (fun R => charge J t R + flux J s t R) =ᶠ[atTop] charge J s := by
    filter_upwards [eventually_ge_atTop (0:ℝ)] with R hR using box_balance J smooth law ht hR
  simpa using tendsto_nhds_unique_of_eventuallyEq (ht'.add vanishes) hs eq

theorem closed_field_charges (T : StressEnergy 3) (j : Fin 3) {s t : ℝ} (ht : s ≤ t)
    (B : ℝ → ℝ) (bound : ∀ᶠ R in atTop, ∀ k, BoundaryBound (T.column k) s t R (B R))
    (surface : Tendsto (fun R => R^2 * B R) atTop (𝓝 0))
    (boostDecay : Tendsto (fun R => R^3 * B R) atTop (𝓝 0)) :
    ∀ J ∈ [T.column 0, T.column j.succ, boost T j],
      Integrable (fun x : Space 3 => J 0 (Fin.cons s x)) →
      Integrable (fun x : Space 3 => J 0 (Fin.cons t x)) →
      (∫ x : Space 3, J 0 (Fin.cons t x)) = ∫ x : Space 3, J 0 (Fin.cons s x) := by
  have hd k l := (T.smooth k l).differentiable (by decide)
  have col k := charge_conserved_at_infinity ht (hd k) (T.conserved k)
  have v k := flux_vanishes ht B (bound.mono fun _ h => h k) surface
  intro J h fs ft
  simp only [List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with rfl | rfl | rfl
  · exact col 0 fs ft (v 0)
  · exact col j.succ fs ft (v j.succ)
  apply charge_conserved_at_infinity ht (fun k =>
    ((differentiable_apply 0).mul (hd j.succ k)).sub ((differentiable_apply j.succ).mul (hd 0 k)))
    (boost_conserved T j) fs ft
  apply flux_vanishes ht (fun R => (|s|+|t|+R)*B R)
    (bound.mono fun _ h => boost_boundary_bound j (h 0) (h j.succ))
  have lim := (surface.const_mul (|s|+|t|)).add boostDecay
  simp only [mul_zero, add_zero] at lim
  apply lim.congr
  intro R
  ring

end NoReaction.FieldLedger
