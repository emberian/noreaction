module

public import NoReaction.RationalClassifier
public import NoReaction.FieldLedger
public import NoReaction.TractorGeometry

@[expose] public section
noncomputable section
namespace NoReaction.DriveClassifier

open FieldLedger MeasureTheory Set

variable {d : ℕ} (T : StressEnergy d) (j : Fin d)

/-- Pointwise localization inside the observation box; the centre and device radius
are independent of the box radius. -/
def localized (t R X L : ℝ) :=
  ∀ x ∈ Icc (fun _ : Fin d => -R) (fun _ => R),
    T.column 0 0 (Fin.cons t x) ≠ 0 → |x j - X| ≤ L

def nonnegativeSlice (t R : ℝ) :=
  ∀ x ∈ Icc (fun _ : Fin d => -R) (fun _ => R), 0 ≤ T.column 0 0 (Fin.cons t x)

theorem field_offset {t R X L : ℝ} (loc : localized T j t R X L) (pos : nonnegativeSlice T t R) :
    |moment T j t R - X * charge (T.column 0) t R| ≤ L * charge (T.column 0) t R := by
  let S := Icc (fun _ : Fin d => -R) (fun _ => R)
  let ρ := fun x : Space d => T.column 0 0 (Fin.cons t x)
  have hc : Continuous ρ := (T.smooth 0 0).continuous.comp (by fun_prop)
  have hi : IntegrableOn ρ S := hc.continuousOn.integrableOn_Icc
  have hx : IntegrableOn (fun x : Space d => x j * ρ x) S :=
    ((continuous_apply j).mul hc).continuousOn.integrableOn_Icc
  change |(∫ x in S, x j * ρ x) - X * ∫ x in S, ρ x| ≤ L * ∫ x in S, ρ x
  rw [← integral_const_mul, ← integral_sub hx (hi.const_mul X), ← integral_const_mul,
    ← Real.norm_eq_abs]
  apply (norm_integral_le_integral_norm _).trans
  apply integral_mono_ae (hx.sub (hi.const_mul X)).norm (hi.const_mul L)
  filter_upwards [ae_restrict_mem (s := S) measurableSet_Icc] with x h
  rw [Real.norm_eq_abs]
  rw [← sub_mul, abs_mul, abs_of_nonneg (pos x h)]
  by_cases z : ρ x = 0
  · simp [z]
  · exact mul_le_mul_of_nonneg_right (loc x h z) (pos x h)

theorem continuum_displacement_classification {s t R X Y L : ℝ} (ht : s ≤ t) (hr : 0 ≤ R)
    (rest : charge (T.column j.succ) s R = 0)
    (start : localized T j s R X L) (finish : localized T j t R Y L)
    (travel : 2*L < |Y-X|) :
    flux (T.column 0) s t R ≠ 0 ∨ flux (T.column j.succ) s t R ≠ 0 ∨
    flux (boost T j) s t R ≠ 0 ∨ charge (T.column 0) s R ≤ 0 ∨
    ¬ nonnegativeSlice T s R ∨ ¬ nonnegativeSlice T t R := by
  by_contra! h
  obtain ⟨fe, fp, fk, mass, p, q⟩ := h
  obtain ⟨he, _, _, hm⟩ := open_control_volume T j ht hr
  simp only [fe, add_zero] at he
  simp only [rest, fp, fk, mul_zero, sub_zero, add_zero, sub_eq_zero] at hm
  have a := field_offset T j start p
  have b := field_offset T j finish q
  rw [he, hm] at b
  have id : (Y-X)*charge (T.column 0) s R =
      (moment T j s R - X*charge (T.column 0) s R) -
      (moment T j s R - Y*charge (T.column 0) s R) := by ring
  have gap : (2*L) * charge (T.column 0) s R < |(Y-X)*charge (T.column 0) s R| := by
    rw [abs_mul, abs_of_pos mass]
    exact mul_lt_mul_of_pos_right travel mass
  rw [id] at gap
  linarith [abs_sub (moment T j s R - X*charge (T.column 0) s R)
    (moment T j s R - Y*charge (T.column 0) s R)]

open Filter
open scoped Topology

/-- Closed rest case with endpoint charges identified in one common exhaustion.
The centred ball limits of the two tail slices are given by `parity_principal_value`. -/
theorem closed_tail_displacement {C p s t : ℝ} (F : StressEnergy 3) (A B : TailSlice C p)
    (ht : s ≤ t) (hp : 4 < p) (mass : 0 ≤ A.energy)
    (initialE : Tendsto (charge (F.column 0) s) atTop (𝓝 A.energy))
    (finalE : Tendsto (charge (F.column 0) t) atTop (𝓝 B.energy))
    (initialM : ∀ i, Tendsto (moment F i s) atTop (𝓝 (A.principalMoment i)))
    (finalM : ∀ i, Tendsto (moment F i t) atTop (𝓝 (B.principalMoment i)))
    (rest : ∀ i : Fin 3, Tendsto (charge (F.column i.succ) s) atTop (𝓝 0))
    (noFlux : ∀ k, Tendsto (flux (F.column k) s t) atTop (𝓝 0))
    (noBoost : ∀ i, Tendsto (flux (boost F i) s t) atTop (𝓝 0)) :
    ‖B.center-A.center‖ * A.energy ≤ 2 * tailBudget C p := by
  have energy : B.energy = A.energy := by
    have eq := (eventually_ge_atTop (0:ℝ)).mono fun R hR => (open_control_volume F 0 ht hR).1
    simpa using tendsto_nhds_unique_of_eventuallyEq (finalE.add (noFlux 0)) initialE eq
  have same : B.principalMoment = A.principalMoment := by
    ext i
    have eq := limiting_center_of_energy F i ht (rest i) (initialM i) (finalM i)
      (noFlux i.succ) (noBoost i)
    exact sub_eq_zero.mp (by simpa only [mul_zero] using eq)
  simpa [same] using noncompact_displacement A B hp mass energy

/-- Origin-centered cube parity cancellation: any even density `f(-x) = f(x)` has zero
first coordinate moment over every cube `[-R, R]^d`. -/
theorem even_cube_moment {d : ℕ} (f : Space d → ℝ) (even : ∀ x, f (-x) = f x)
    (j : Fin d) (R : ℝ) :
    (∫ x in Icc (fun _ : Fin d => -R) (fun _ => R), x j * f x) = 0 := by
  let S := Icc (fun _ : Fin d => -R) (fun _ => R)
  let g : Space d → ℝ := S.indicator (fun x => x j * f x)
  have mem_neg (x : Space d) : -x ∈ S ↔ x ∈ S := by
    simp only [S, mem_Icc, Pi.neg_apply]
    exact ⟨fun ⟨h1, h2⟩ => ⟨fun i => by linarith [h2 i], fun i => by linarith [h1 i]⟩,
           fun ⟨h1, h2⟩ => ⟨fun i => by linarith [h2 i], fun i => by linarith [h1 i]⟩⟩
  have odd (x : Space d) : g (-x) = -g x := by
    by_cases hx : x ∈ S
    · have hnx : -x ∈ S := (mem_neg x).mpr hx
      simp [g, hx, hnx, even x]
    · have hnx : -x ∉ S := fun h => hx ((mem_neg x).mp h)
      simp [g, hx, hnx]
  have reflection := integral_neg_eq_self g volume
  simp_rw [odd, integral_neg] at reflection
  have twice : (2 : ℝ) * (∫ x, g x) = 0 := by linarith
  rw [← integral_indicator measurableSet_Icc]
  exact (mul_eq_zero.mp twice).resolve_left (by norm_num)

/-- Cube-exhaustion bridge from an `O(r⁻⁴)` monopole centered at `c : Space 3` to the
origin-centered box moment `∫_{[-R, R]³} x_j f(x - c) dx`:
the symmetric difference between `[-R, R]³` and `c + [-R, R]³` has volume `O(R² ‖c‖)`
while `|(x_j - c_j) f(x - c)| = O(R⁻³)`, so the shifted-cube discrepancy vanishes as `O(R⁻¹)`. -/
theorem origin_cube_monopole_moment_tendsto {f : Space 3 → ℝ} {c : Space 3} {M : ℝ}
    (hf_int : Integrable f) (hf_even : ∀ ξ, f (-ξ) = f ξ)
    (hf_decay : ∀ ξ, |f ξ| ≤ M / (1 + ‖ξ‖) ^ 4) (j : Fin 3) :
    Tendsto (fun R : ℝ => ∫ x in Icc (fun _ : Fin 3 => -R) (fun _ => R), x j * f (x - c))
      atTop (𝓝 (c j * ∫ ξ : Space 3, f ξ)) := by
  let cube (r : ℝ) : Set (Space 3) := Icc (fun _ => -r) (fun _ => r)
  have mp := Measure.measurePreserving_sub_right (volume : Measure (Space 3)) c
  have hf_shift : Integrable (fun x : Space 3 => f (x - c)) :=
    mp.integrable_comp_of_integrable hf_int
  have cover : AECover (volume : Measure (Space 3)) atTop cube := by
    refine ⟨.of_forall fun x => ?_, fun _ => measurableSet_Icc⟩
    filter_upwards [eventually_ge_atTop ‖x‖] with R hr
    have h i := abs_le.mp (show |x i| ≤ R from (norm_le_pi_norm x i).trans hr)
    exact ⟨fun i => (h i).1, fun i => (h i).2⟩
  have hcenter : Tendsto (fun R : ℝ => ∫ x in cube R, c j * f (x - c))
      atTop (𝓝 (c j * ∫ ξ : Space 3, f ξ)) := by
    have hlim := cover.integral_tendsto_of_countably_generated (hf_shift.const_mul (c j))
    have heq : (∫ x : Space 3, c j * f (x - c)) = c j * ∫ ξ : Space 3, f ξ := by
      rw [integral_const_mul, integral_sub_right_eq_self f c]
    rwa [heq] at hlim
  let h : Space 3 → ℝ := fun x => (x j - c j) * f (x - c)
  have hrel : Tendsto (fun R : ℝ => ∫ x in cube R, h x) atTop (𝓝 0) := by
    let M' := max M 0
    have hM' : 0 ≤ M' := le_max_right M 0
    let K := 512 * (‖c‖ + 1) * M'
    have hzero : Tendsto (fun R : ℝ => K * R⁻¹) atTop (𝓝 0) := by
      simpa using tendsto_inv_atTop_zero.const_mul K
    apply squeeze_zero_norm' _ hzero
    filter_upwards [eventually_ge_atTop (4 * (‖c‖ + 1))] with R hR
    have hc_nn : 0 ≤ ‖c‖ := norm_nonneg c
    have hR_pos : 0 < R := by linarith
    let shifted : Set (Space 3) := (fun x : Space 3 => x - c) ⁻¹' cube R
    have h_int_bdd {r : ℝ} : IntegrableOn h (cube r) := by
      refine (hf_shift.norm.const_mul (|r| + ‖c‖)).integrableOn.mono'
        (((continuous_apply j).sub continuous_const).aestronglyMeasurable.mul
          hf_shift.aestronglyMeasurable).restrict ?_
      filter_upwards [ae_restrict_mem measurableSet_Icc] with x hx
      rw [Real.norm_eq_abs, abs_mul, Real.norm_eq_abs, abs_of_nonneg (abs_nonneg _)]
      have hxi : |x j| ≤ |r| := abs_le.mpr
        ⟨by linarith [hx.1 j, neg_le_abs r], by linarith [hx.2 j, le_abs_self r]⟩
      have hci : |c j| ≤ ‖c‖ := norm_le_pi_norm c j
      have hdiff : |x j - c j| ≤ |r| + ‖c‖ := (abs_sub _ _).trans (add_le_add hxi hci)
      exact mul_le_mul_of_nonneg_right hdiff (abs_nonneg _)
    let outer := cube (R + ‖c‖)
    let inner := cube (R - ‖c‖ - 1)
    let shell := outer \ inner
    have hsub_cube : cube R ⊆ outer := fun x hx =>
      ⟨fun i => by linarith [hx.1 i], fun i => by linarith [hx.2 i]⟩
    have hsub_shift : shifted ⊆ outer := fun x hx => by
      refine ⟨fun i => ?_, fun i => ?_⟩
      · have hci := (abs_le.mp (norm_le_pi_norm c i)).1
        linarith [hx.1 i]
      · have hci := (abs_le.mp (norm_le_pi_norm c i)).2
        linarith [hx.2 i]
    have hinner_cube : inner ⊆ cube R := fun x hx =>
      ⟨fun i => by linarith [hx.1 i], fun i => by linarith [hx.2 i]⟩
    have hinner_shift : inner ⊆ shifted := fun x hx => by
      refine ⟨fun i => ?_, fun i => ?_⟩
      · have hci := (abs_le.mp (norm_le_pi_norm c i)).2
        linarith [hx.1 i]
      · have hci := (abs_le.mp (norm_le_pi_norm c i)).1
        linarith [hx.2 i]
    have h_int_cube : Integrable ((cube R).indicator h) :=
      (integrable_indicator_iff measurableSet_Icc).mpr (h_int_bdd.mono_set Subset.rfl)
    have h_ms_shift : MeasurableSet shifted :=
      measurableSet_Icc.preimage (continuous_id.sub continuous_const).measurable
    have h_int_shift : Integrable (shifted.indicator h) :=
      (integrable_indicator_iff h_ms_shift).mpr (h_int_bdd.mono_set hsub_shift)
    have hshift_zero : (∫ x in shifted, h x) = 0 := by
      have hemb := (MeasurableEquiv.subRight c).measurableEmbedding
      have hchg := mp.setIntegral_preimage_emb hemb (fun ξ : Space 3 => ξ j * f ξ) (cube R)
      dsimp only [shifted, h, Pi.sub_apply]
      exact hchg.trans (even_cube_moment f hf_even j R)
    have hdiff_eq : (∫ x in cube R, h x) =
        ∫ x, ((cube R).indicator h x - shifted.indicator h x) := by
      rw [integral_sub h_int_cube h_int_shift, integral_indicator measurableSet_Icc,
        integral_indicator h_ms_shift, hshift_zero, sub_zero]
    rw [hdiff_eq]
    let B := M' / (R - 2 * ‖c‖) ^ 3
    have hR2 : R / 2 ≤ R - 2 * ‖c‖ := by linarith
    have hden_pos : 0 < R - 2 * ‖c‖ := by linarith
    have hB_nn : 0 ≤ B := div_nonneg hM' (pow_nonneg hden_pos.le 3)
    have h_ms_shell : MeasurableSet shell := measurableSet_Icc.diff measurableSet_Icc
    have hshell_fin : volume shell < ⊤ :=
      (measure_mono diff_subset).trans_lt isCompact_Icc.measure_lt_top
    have h_int_shell : Integrable (shell.indicator fun _ : Space 3 => B) :=
      (integrableOn_const hshell_fin.ne).integrable_indicator h_ms_shell
    calc
      ‖∫ x, ((cube R).indicator h x - shifted.indicator h x)‖
          ≤ ∫ x, ‖(cube R).indicator h x - shifted.indicator h x‖ :=
        norm_integral_le_integral_norm _
      _ ≤ ∫ x, shell.indicator (fun _ => B) x := by
        apply integral_mono (h_int_cube.sub h_int_shift).norm h_int_shell
        intro x
        rw [Real.norm_eq_abs]
        by_cases hin : x ∈ inner
        · simp [hinner_cube hin, hinner_shift hin, shell, hin]
        · by_cases hout : x ∈ outer
          · have hxs : x ∈ shell := ⟨hout, hin⟩
            rw [indicator_of_mem hxs]
            have hind_le : |(cube R).indicator h x - shifted.indicator h x| ≤ |h x| := by
              by_cases hc1 : x ∈ cube R <;> by_cases hc2 : x ∈ shifted <;>
                simp [hc1, hc2, abs_nonneg]
            refine hind_le.trans ?_
            have hex : ∃ i : Fin 3, R - ‖c‖ - 1 < |x i| := by
              by_contra! hall
              exact hin ⟨fun i => (abs_le.mp (hall i)).1, fun i => (abs_le.mp (hall i)).2⟩
            obtain ⟨i, hi_big⟩ := hex
            have hci : |c i| ≤ ‖c‖ := norm_le_pi_norm c i
            have hnorm_ge : R - 2 * ‖c‖ ≤ 1 + ‖x - c‖ := by
              have h1 : |x i| - |c i| ≤ |x i - c i| := abs_sub_abs_le_abs_sub (x i) (c i)
              have h2 : |x i - c i| ≤ ‖x - c‖ := norm_le_pi_norm (x - c) i
              linarith
            have h1pos : 0 < 1 + ‖x - c‖ := by linarith
            have hxjc : |x j - c j| ≤ 1 + ‖x - c‖ := by
              have := norm_le_pi_norm (x - c) j
              linarith
            dsimp only [h]
            rw [abs_mul]
            have hf_le : |f (x - c)| ≤ M' / (1 + ‖x - c‖) ^ 4 :=
              (hf_decay (x - c)).trans (div_le_div_of_nonneg_right (le_max_left M 0) (by positivity))
            calc
              |x j - c j| * |f (x - c)|
                  ≤ (1 + ‖x - c‖) * (M' / (1 + ‖x - c‖) ^ 4) :=
                mul_le_mul hxjc hf_le (abs_nonneg _) h1pos.le
              _ = M' / (1 + ‖x - c‖) ^ 3 := by field_simp [h1pos.ne']; ring
              _ ≤ B := div_le_div_of_nonneg_left hM' (pow_pos hden_pos 3)
                (pow_le_pow_left₀ hden_pos.le hnorm_ge 3)
          · have hnc1 : x ∉ cube R := fun h1 => hout (hsub_cube h1)
            have hnc2 : x ∉ shifted := fun h2 => hout (hsub_shift h2)
            have hns : x ∉ shell := fun hs => hout hs.1
            simp [hnc1, hnc2, hns]
      _ = B * volume.real shell := by
        rw [integral_indicator h_ms_shell, setIntegral_const, smul_eq_mul, mul_comm]
      _ ≤ K * R⁻¹ := by
        have hinner_outer : inner ⊆ outer := fun x hx =>
          ⟨fun i => by linarith [hx.1 i], fun i => by linarith [hx.2 i]⟩
        have hvol_diff : volume.real shell = volume.real outer - volume.real inner :=
          measureReal_diff hinner_outer measurableSet_Icc isCompact_Icc.measure_lt_top.ne
        have hvol_out : volume.real outer = (2 * (R + ‖c‖)) ^ 3 := by
          rw [Measure.real, Real.volume_Icc_pi_toReal
            (fun _ => show -(R + ‖c‖) ≤ R + ‖c‖ by linarith)]
          simp [Fin.prod_univ_three, two_mul]
          ring
        have hvol_in : volume.real inner = (2 * (R - ‖c‖ - 1)) ^ 3 := by
          rw [Measure.real, Real.volume_Icc_pi_toReal
            (fun _ => show -(R - ‖c‖ - 1) ≤ R - ‖c‖ - 1 by linarith)]
          simp [Fin.prod_univ_three, two_mul]
          ring
        have hvol_le : volume.real shell ≤ 64 * (‖c‖ + 1) * R ^ 2 := by
          rw [hvol_diff, hvol_out, hvol_in]
          have hsq : (‖c‖ + 1) ^ 2 ≤ R ^ 2 := by nlinarith
          nlinarith
        have hB_le : B ≤ 8 * M' / R ^ 3 := by
          dsimp only [B]
          have hpow : (R / 2) ^ 3 ≤ (R - 2 * ‖c‖) ^ 3 :=
            pow_le_pow_left₀ (by positivity) hR2 3
          have hpow_pos : 0 < (R / 2) ^ 3 := by positivity
          calc
            M' / (R - 2 * ‖c‖) ^ 3 ≤ M' / (R / 2) ^ 3 :=
              div_le_div_of_nonneg_left hM' hpow_pos hpow
            _ = 8 * M' / R ^ 3 := by field_simp [hR_pos.ne']; ring
        calc
          B * volume.real shell ≤ (8 * M' / R ^ 3) * (64 * (‖c‖ + 1) * R ^ 2) :=
            mul_le_mul hB_le hvol_le measureReal_nonneg (div_nonneg (by positivity) (by positivity))
          _ = K * R⁻¹ := by
            dsimp only [K]
            field_simp [hR_pos.ne']
            ring
  have hsum := hcenter.add hrel
  rw [add_zero] at hsum
  refine hsum.congr' ?_
  filter_upwards [eventually_ge_atTop (0:ℝ)] with R _
  have hc_int : IntegrableOn (fun x : Space 3 => c j * f (x - c)) (cube R) :=
    (hf_shift.const_mul (c j)).integrableOn
  have hh_int : IntegrableOn h (cube R) := by
    refine (hf_shift.norm.const_mul (|R| + ‖c‖)).integrableOn.mono'
      (((continuous_apply j).sub continuous_const).aestronglyMeasurable.mul
        hf_shift.aestronglyMeasurable).restrict ?_
    filter_upwards [ae_restrict_mem measurableSet_Icc] with x hx
    rw [Real.norm_eq_abs, abs_mul, Real.norm_eq_abs, abs_of_nonneg (abs_nonneg _)]
    have hxi : |x j| ≤ |R| := abs_le.mpr
      ⟨by linarith [hx.1 j, neg_le_abs R], by linarith [hx.2 j, le_abs_self R]⟩
    have hci : |c j| ≤ ‖c‖ := norm_le_pi_norm c j
    exact mul_le_mul_of_nonneg_right ((abs_sub _ _).trans (add_le_add hxi hci)) (abs_nonneg _)
  rw [← integral_add hc_int hh_int]
  apply setIntegral_congr_fun measurableSet_Icc
  intro x _
  dsimp only [h]
  ring

end NoReaction.DriveClassifier
