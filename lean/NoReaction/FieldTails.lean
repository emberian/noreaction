module

public import Mathlib.Analysis.SpecialFunctions.JapaneseBracket
public import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
public import Mathlib.MeasureTheory.Constructions.HaarToSphere
public import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
public import Mathlib.MeasureTheory.SpecificCodomains.WithLp
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.Tactic.Abel
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.FunProp
public import Mathlib.Tactic.GCongr
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

@[expose] public section
noncomputable section
namespace NoReaction.FieldLedger

open MeasureTheory Set Filter Metric
open scoped Topology

abbrev E3 := EuclideanSpace ℝ (Fin 3)

def tail (p : ℝ) (x : E3) := (1 + ‖x‖) ^ (-p)

private theorem tail_nonneg (p : ℝ) (x : E3) : 0 ≤ tail p x := Real.rpow_nonneg (by positivity) _

private theorem radial_necessity (k : ℕ) (p : ℝ)
    (h : Integrable (fun x : E3 => ‖x‖ ^ k * tail p x)) : 3 + (k : ℝ) < p := by
  by_contra! hp
  have polar := (integrable_fun_norm_addHaar (volume : Measure E3)
    (f := fun r => r ^ k * (1 + r) ^ (-p))).mp h
  simp only [finrank_euclideanSpace_fin, Nat.reduceSub, smul_eq_mul] at polar
  have far := (polar.mono_set (Ioi_subset_Ioi (by norm_num : (0:ℝ) ≤ 1))).const_mul
    ((2:ℝ)^(3+k))
  have singular : IntegrableOn (fun r : ℝ => r ^ (-1:ℝ)) (Ioi 1) := by
    refine far.mono' (by fun_prop) ((ae_restrict_iff' measurableSet_Ioi).mpr (.of_forall ?_))
    intro r (hr : 1 < r)
    have hr0 : 0 < r := by linarith
    have b0 : 0 < 1+r := by positivity
    have comp := Real.rpow_le_rpow_of_exponent_le (by linarith : 1 ≤ 1+r)
      (show -((3+k : ℕ):ℝ) ≤ -p by push_cast; linarith)
    rw [Real.rpow_neg b0.le, Real.rpow_natCast] at comp
    rw [Real.rpow_neg_one, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr hr0)]
    calc
      r⁻¹ = 2^(3+k) * (r^2 * (r^k * ((2*r)^(3+k))⁻¹)) := by
        rw [mul_pow, pow_add]; field_simp; ring
      _ ≤ 2^(3+k) * (r^2 * (r^k * ((1+r)^(3+k))⁻¹)) := by
        gcongr
        linarith
      _ ≤ _ := by gcongr
  have := (integrableOn_Ioi_rpow_iff (by norm_num : 0 < (1:ℝ))).mp singular
  linarith

theorem energy_integrable_iff (p : ℝ) : Integrable (tail p) ↔ 3 < p := by
  constructor
  · intro h
    simpa using radial_necessity 0 p (by simpa using h)
  · intro hp
    exact integrable_one_add_norm (by simpa using hp)

theorem first_moment_integrable_iff (p : ℝ) :
    Integrable (fun x : E3 => ‖x‖ * tail p x) ↔ 4 < p := by
  constructor
  · intro h
    have := radial_necessity 1 p (by simpa using h)
    norm_num at this
    exact this
  · intro hp
    refine ((energy_integrable_iff (p-1)).mpr (by linarith)).mono' (by unfold tail; fun_prop) ?_
    refine .of_forall fun x => ?_
    rw [Real.norm_eq_abs, abs_of_nonneg (mul_nonneg (norm_nonneg _) (tail_nonneg _ _))]
    unfold tail
    rw [show -(p-1) = 1 + -p by ring, Real.rpow_add (by positivity), Real.rpow_one]
    gcongr
    linarith

theorem coordinate_moment_integrable_iff (i : Fin 3) (p : ℝ) :
    Integrable (fun x : E3 => x i * tail p x) ↔ 4 < p := by
  have measurable (j : Fin 3) : Measurable (fun x : E3 => x j * tail p x) := by unfold tail; fun_prop
  constructor
  · intro h
    have allCoords (j : Fin 3) : Integrable (fun x : E3 => x j * tail p x) := by
      let e := LinearIsometryEquiv.piLpCongrLeft 2 ℝ ℝ (Equiv.swap i j)
      have he := e.measurePreserving.integrable_comp_of_integrable h
      convert he using 1
      ext x
      change x j * tail p x = (e x) i * tail p (e x)
      rw [tail, tail, e.norm_map]
      congr 1
      change _ = x ((Equiv.swap i j).symm i)
      simp
    apply (first_moment_integrable_iff p).mp
    have v : Integrable (fun x : E3 => WithLp.toLp 2 (fun j => tail p x * x j) : E3 → E3) := by
      apply integrable_piLp_iff.mpr
      intro j
      simpa [mul_comm] using allCoords j
    convert v.norm using 1
    ext x
    change ‖x‖ * tail p x = ‖tail p x • x‖
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (tail_nonneg _ _), mul_comm]
  · intro hp
    refine ((first_moment_integrable_iff p).mpr hp).mono' (measurable i).aestronglyMeasurable ?_
    refine .of_forall fun x => ?_
    rw [norm_mul, Real.norm_eq_abs (tail p x), abs_of_nonneg (tail_nonneg _ _)]
    exact mul_le_mul_of_nonneg_right (PiLp.norm_apply_le x i) (tail_nonneg _ _)

def halfTail (p : ℝ) (x : E3) := if 0 ≤ x 0 then tail p x else 0

private theorem half_moment (p : ℝ) (x : E3) :
    x 0 * halfTail p x = max (x 0) 0 * tail p x := by
  unfold halfTail
  split_ifs with h
  · rw [max_eq_left h]
  · rw [max_eq_right (le_of_not_ge h), zero_mul, mul_zero]

private theorem half_cont (p : ℝ) : Continuous (fun x : E3 => x 0 * halfTail p x) := by
  simp_rw [half_moment]
  unfold tail
  apply Continuous.mul (by fun_prop)
  exact (continuous_const.add continuous_norm).rpow_const (fun x => Or.inl (show (1:ℝ)+‖x‖ ≠ 0 by positivity))

theorem half_moment_not_integrable {p : ℝ} (hp : p ≤ 4) :
    ¬ Integrable (fun x : E3 => x 0 * halfTail p x) := by
  intro h
  have neg := (Measure.measurePreserving_neg (volume : Measure E3)).integrable_comp_of_integrable h
  apply hp.not_gt ((coordinate_moment_integrable_iff 0 p).mp ?_)
  convert h.sub neg using 1
  ext x
  simp only [Function.comp_apply, Pi.sub_apply, half_moment, PiLp.neg_apply, tail, norm_neg]
  rcases le_total 0 (x 0) with hx | hx
  · simp [max_eq_left hx, max_eq_right (neg_nonpos.mpr hx)]
  · simp [max_eq_right hx, max_eq_left (neg_nonneg.mpr hx)]

theorem half_moment_diverges {p : ℝ} (hp : p ≤ 4) :
    Tendsto (fun R : ℝ => ∫ x in ball (0:E3) R, x 0 * halfTail p x) atTop atTop := by
  let f := fun x : E3 => x 0 * halfTail p x
  have hpos x : 0 ≤ f x := by dsimp [f]; rw [half_moment]; positivity [tail_nonneg p x]
  have hi R : IntegrableOn f (ball 0 R) := ((half_cont p).continuousOn.integrableOn_compact
    (isCompact_closedBall 0 R)).mono_set ball_subset_closedBall
  apply Monotone.tendsto_atTop_atTop
  · intro r R hr
    exact setIntegral_mono_set (hi R) (.of_forall hpos) (Filter.Eventually.of_forall (ball_subset_ball hr))
  · intro b
    by_contra! hb
    exact half_moment_not_integrable hp (by
      have cover := aecover_ball (μ := (volume : Measure E3)) (x := 0) (r := id) tendsto_id
      exact cover.integrable_of_integral_bounded_of_nonneg_ae b hi (.of_forall hpos)
        (.of_forall fun R => (hb R).le))

theorem coulomb_obstruction :
    Integrable (halfTail 4) ∧ ¬ Integrable (fun x : E3 => x 0 * halfTail 4 x) ∧
    Tendsto (fun R : ℝ => ∫ x in ball (0:E3) R, x 0 * halfTail 4 x) atTop atTop := by
  refine ⟨?_, half_moment_not_integrable le_rfl, half_moment_diverges le_rfl⟩
  exact ((energy_integrable_iff 4).mpr (by norm_num)).indicator
    (s := {x : E3 | 0 ≤ x 0}) (by measurability)


theorem coulomb_shell_logarithm {R : ℝ} (hR : 1 ≤ R) :
    Real.log R / 16 ≤ (∫ r in (1:ℝ)..R, r^3 / (1+r)^4) ∧
    (∫ r in (1:ℝ)..R, r^3 / (1+r)^4) ≤ Real.log R := by
  have hint : IntervalIntegrable (fun r : ℝ => (1/16:ℝ) * r⁻¹) volume 1 R := by
    apply ContinuousOn.intervalIntegrable_of_Icc hR
    exact continuousOn_const.mul (continuousOn_id.inv₀ (fun r hr => by
      change r ≠ 0; linarith [hr.1]))
  have hright : IntervalIntegrable (fun r : ℝ => r^3 / (1+r)^4) volume 1 R := by
    apply ContinuousOn.intervalIntegrable_of_Icc hR
    apply (continuous_id.pow 3).continuousOn.div ((continuous_const.add continuous_id).pow 4).continuousOn
    intro r hr
    exact pow_ne_zero _ (by change 1+r ≠ 0; linarith [hr.1])
  have le := intervalIntegral.integral_mono_on hR hint hright (fun r hr => by
    have h := hr.1
    change 1 ≤ r at h
    have p : 0 < r := by linarith
    have pow_le := pow_le_pow_left₀ (by linarith : 0 ≤ 1+r) (by linarith : 1+r ≤ 2*r) 4
    change (1/16:ℝ) * r⁻¹ ≤ r^3 / (1+r)^4
    field_simp [p, show 0 < 1+r by linarith]
    nlinarith only [pow_le])
  have log_id : (∫ r in (1:ℝ)..R, r⁻¹) = Real.log R := by
    rw [integral_inv_of_pos (by norm_num) (by linarith), div_one]
  rw [intervalIntegral.integral_const_mul, log_id] at le
  refine ⟨by linarith, ?_⟩
  rw [← log_id]
  apply intervalIntegral.integral_mono_on hR hright
  · apply ContinuousOn.intervalIntegrable_of_Icc hR
    exact continuousOn_id.inv₀ (fun r hr => by change r ≠ 0; linarith [hr.1])
  · intro r hr
    have p : 0 < r := by linarith [hr.1]
    have q := pow_le_pow_left₀ p.le (by linarith : r ≤ 1+r) 4
    change r^3 / (1+r)^4 ≤ r⁻¹
    field_simp [p, show 0 < 1+r by linarith]
    nlinarith only [q]

/-- Static monopole–dipole interference in units with Coulomb constant one. -/
theorem monopole_dipole_cross_term (q r : ℝ) (n d : Fin 3 → ℝ)
    (unit : ∑ i, (n i)^2 = 1) :
    let a := ∑ i, d i * n i
    (∑ i, 2 * (q * n i / r^2) * ((3 * a * n i - d i) / r^3)) = 4*q*a/r^5 := by
  dsimp only
  simp only [Fin.sum_univ_three] at unit ⊢
  by_cases hr : r = 0
  · simp [hr]
  · field_simp
    linear_combination 6 * q * (d 0*n 0 + d 1*n 1 + d 2*n 2) * unit

/-- Centred principal value. The cutoff ball is in the relative coordinate ξ = x − s. -/
theorem even_ball_moment (f : E3 → ℝ) (even : ∀ x, f (-x) = f x) (R : ℝ) :
    (∫ x in ball (0:E3) R, f x • x) = 0 := by
  let g := (ball (0:E3) R).indicator (fun x => f x • x)
  have odd (x : E3) : g (-x) = -g x := by
    by_cases hx : ‖x‖ < R <;> simp [g, mem_ball, dist_zero_right, hx, even]
  have reflection := integral_neg_eq_self g volume
  simp_rw [odd, integral_neg] at reflection
  have twice : (2:ℝ) • (∫ x, g x) = 0 := by
    rw [two_smul]
    exact neg_eq_iff_add_eq_zero.mp reflection
  rw [← integral_indicator measurableSet_ball]
  exact (smul_eq_zero.mp twice).resolve_left (by norm_num)

def tailBudget (C p : ℝ) := C * ∫ x : E3, ‖x‖ * tail p x

structure TailSlice (C p : ℝ) where
  center : E3
  monopole : E3 → ℝ
  remainder : E3 → ℝ
  even : ∀ x, monopole (-x) = monopole x
  finite : Integrable monopole
  measurable : Measurable remainder
  decay : ∀ x, |remainder x| ≤ C * tail p x

variable {C p : ℝ} (S : TailSlice C p)

def TailSlice.energy := ∫ x, S.monopole x + S.remainder x
def TailSlice.offset := ∫ x, S.remainder x • x
def TailSlice.principalMoment := S.energy • S.center + S.offset

private theorem remainder_moment_integrable (hp : 4 < p) :
    Integrable (fun x => S.remainder x • x) := by
  refine (((first_moment_integrable_iff p).mpr hp).const_mul C).mono'
    (S.measurable.smul measurable_id).aestronglyMeasurable (.of_forall fun x => ?_)
  rw [norm_smul, Real.norm_eq_abs]
  calc
    _ ≤ (C * tail p x) * ‖x‖ := mul_le_mul_of_nonneg_right (S.decay x) (norm_nonneg _)
    _ = _ := by ring

theorem tail_offset_bound (hp : 4 < p) : ‖S.offset‖ ≤ tailBudget C p := by
  apply (norm_integral_le_integral_norm _).trans
  rw [tailBudget, ← integral_const_mul]
  apply integral_mono (remainder_moment_integrable S hp).norm
    (((first_moment_integrable_iff p).mpr hp).const_mul C)
  intro x
  change ‖S.remainder x • x‖ ≤ C * (‖x‖ * tail p x)
  rw [norm_smul, Real.norm_eq_abs]
  calc
    _ ≤ (C * tail p x) * ‖x‖ := mul_le_mul_of_nonneg_right (S.decay x) (norm_nonneg _)
    _ = _ := by ring

theorem parity_principal_value (hp : 4 < p) :
    Tendsto (fun R : ℝ => ∫ x in ball (0:E3) R, (S.monopole x + S.remainder x) • (S.center+x))
      atTop (𝓝 S.principalMoment) := by
  have remE : Integrable S.remainder :=
    (((energy_integrable_iff p).mpr (by linarith)).const_mul C).mono' S.measurable.aestronglyMeasurable
      (.of_forall S.decay)
  have total := S.finite.add remE
  have cover := aecover_ball (μ := (volume : Measure E3)) (x := 0) (r := id) tendsto_id
  have eLim := cover.integral_tendsto_of_countably_generated total
  have rInt := remainder_moment_integrable S hp
  have rLim := cover.integral_tendsto_of_countably_generated rInt
  refine ((eLim.smul tendsto_const_nhds).add rLim).congr' ?_
  filter_upwards [eventually_ge_atTop (0:ℝ)] with R hR
  have eInt : IntegrableOn (fun x => S.monopole x • x) (ball 0 R) := by
    refine (S.finite.norm.integrableOn.const_mul R).mono'
      (S.finite.aestronglyMeasurable.smul aestronglyMeasurable_id).restrict ?_
    filter_upwards [ae_restrict_mem measurableSet_ball] with x hx
    rw [norm_smul, mul_comm]
    exact mul_le_mul_of_nonneg_right (mem_ball_zero_iff.mp hx).le (norm_nonneg _)
  have expand (x : E3) : (S.monopole x + S.remainder x) • (S.center + x) =
      ((S.monopole x + S.remainder x) • S.center + S.monopole x • x) + S.remainder x • x := by
    rw [smul_add, add_smul (S.monopole x) (S.remainder x) x, add_assoc]
  simp_rw [expand]
  have centerInt : IntegrableOn (fun x => (S.monopole x + S.remainder x) • S.center)
      (ball 0 R) := (total.smul_const S.center).integrableOn
  have pairInt : IntegrableOn (fun x => (S.monopole x + S.remainder x) • S.center +
      S.monopole x • x) (ball 0 R) := centerInt.add eInt
  rw [integral_add pairInt rInt.integrableOn, integral_add centerInt eInt, integral_smul_const,
    even_ball_moment _ S.even, add_zero]
  simp only [id_eq, Pi.add_apply]


/-- The open moment drift may include recoil and boost flux. For a closed system at rest
it is zero when the conserved moment uses this principal-value prescription. -/
theorem noncompact_displacement (A B : TailSlice C p) (hp : 4 < p) (mass : 0 ≤ A.energy)
    (conserve : B.energy = A.energy) :
    ‖B.center - A.center‖ * A.energy ≤
      2 * tailBudget C p + ‖B.principalMoment - A.principalMoment‖ := by
  have id : A.energy • (B.center - A.center) =
      (B.principalMoment - A.principalMoment) + (A.offset - B.offset) := by
    simp only [TailSlice.principalMoment, conserve, smul_sub]
    abel
  rw [mul_comm, ← Real.norm_of_nonneg mass, ← norm_smul, id]
  have h := norm_add_le (B.principalMoment - A.principalMoment) (A.offset - B.offset)
  linarith [norm_sub_le A.offset B.offset, tail_offset_bound A hp, tail_offset_bound B hp]

end NoReaction.FieldLedger
