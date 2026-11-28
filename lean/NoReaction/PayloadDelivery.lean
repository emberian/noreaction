module

public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Analysis.Calculus.FDeriv.Add
public import Mathlib.Analysis.Calculus.FDeriv.Mul
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

@[expose] public section
noncomputable section

/-! Finite-cycle asymptotic 4-momentum conservation for relativistic payload delivery,
plus the flat-spacetime time-reparameterization control showing strictly negative
Landau–Lifshitz pseudotensor density `16π τ⁰⁰ = ‖Hess f‖_F² − (Δf)² = −6 ε² < 0` in Minkowski vacuum. -/
namespace NoReaction.PayloadDelivery

abbrev E3 := EuclideanSpace ℝ (Fin 3)

/-- Relativistic Lorentz factor `γ(v) = 1 / √(1 − ‖v‖²)` in units with `c = 1`. -/
def lorentzFactor (v : E3) : ℝ := 1 / Real.sqrt (1 - ‖v‖ ^ 2)

theorem lorentzFactor_pos {v : E3} (hv : ‖v‖ < 1) : 0 < lorentzFactor v := by
  unfold lorentzFactor
  have hs : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  exact div_pos zero_lt_one (Real.sqrt_pos.mpr hs)

theorem one_le_lorentzFactor {v : E3} (hv : ‖v‖ < 1) : 1 ≤ lorentzFactor v := by
  unfold lorentzFactor
  have hs : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  have hsqrt : 0 < Real.sqrt (1 - ‖v‖ ^ 2) := Real.sqrt_pos.mpr hs
  rw [one_le_div hsqrt]
  exact Real.sqrt_le_one.mpr (by nlinarith [sq_nonneg ‖v‖])

theorem lorentzFactor_mass_shell {m : ℝ} {v : E3} (hv : ‖v‖ < 1) :
    (lorentzFactor v * m) ^ 2 - ‖(lorentzFactor v * m) • v‖ ^ 2 = m ^ 2 := by
  have hs : 0 < 1 - ‖v‖ ^ 2 := by nlinarith [norm_nonneg v]
  have hsqrt : 0 < Real.sqrt (1 - ‖v‖ ^ 2) := Real.sqrt_pos.mpr hs
  rw [norm_smul, Real.norm_eq_abs, mul_pow, sq_abs]
  unfold lorentzFactor
  field_simp [hsqrt.ne']
  rw [Real.sq_sqrt hs.le]
  ring

/-- Finite-cycle asymptotic 4-momentum bound for payload delivery:
an isolated system initially at rest with ADM 4-momentum `(M_i, 0)` that delivers
an asymptotic payload of rest mass `0 < m` at velocity `v` (`‖v‖ < 1`) alongside any
future-causal radiation/remnant 4-momentum `(E_rem, P_rem)` (`‖P_rem‖ ≤ E_rem`) must
have initial ADM mass-energy at least `γ(v) * m * (1 + ‖v‖)`. -/
theorem payload_delivery_mass_bound {M_i m E_rem : ℝ} {v P_rem : E3}
    (hm : 0 < m) (hv : ‖v‖ < 1)
    (energy_conserved : M_i = lorentzFactor v * m + E_rem)
    (momentum_conserved : (0 : E3) = (lorentzFactor v * m) • v + P_rem)
    (causal : ‖P_rem‖ ≤ E_rem) :
    lorentzFactor v * m * (1 + ‖v‖) ≤ M_i := by
  have hγm : 0 < lorentzFactor v * m := mul_pos (lorentzFactor_pos hv) hm
  have hP : P_rem = -((lorentzFactor v * m) • v) :=
    eq_neg_of_add_eq_zero_right momentum_conserved.symm
  have hnorm : ‖P_rem‖ = lorentzFactor v * m * ‖v‖ := by
    rw [hP, norm_neg, norm_smul, Real.norm_eq_abs, abs_of_pos hγm]
  linarith

/-- Backward null-radiation exhaust `P_rem = −(γ m) • v`, `E_rem = ‖P_rem‖` conserves
total 4-momentum, is future-causal (`‖P_rem‖ ≤ E_rem`), and saturates the initial-mass
bound `M_i = γ(v) * m * (1 + ‖v‖)` with exact equality. -/
theorem null_exhaust_saturates_delivery {m : ℝ} {v : E3} (hm : 0 < m) (hv : ‖v‖ < 1) :
    let γ := lorentzFactor v
    let P_rem : E3 := -((γ * m) • v)
    let E_rem : ℝ := ‖P_rem‖
    let M_i : ℝ := γ * m + E_rem
    M_i = γ * m + E_rem ∧
    (0 : E3) = (γ * m) • v + P_rem ∧
    ‖P_rem‖ ≤ E_rem ∧
    M_i = γ * m * (1 + ‖v‖) := by
  dsimp only
  have hγm : 0 < lorentzFactor v * m := mul_pos (lorentzFactor_pos hv) hm
  refine ⟨rfl, (add_neg_cancel ((lorentzFactor v * m) • v)).symm, le_rfl, ?_⟩
  rw [norm_neg, norm_smul, Real.norm_eq_abs, abs_of_pos hγm]
  ring

/-- Gauge-invariant refutation of zero-ADM payload release:
a system with `M_i ≤ 0` (in particular `M_i = 0` for a gravitationally screened Void Ship
or neutral Bondi pair) at initial rest cannot release a positive-rest-mass payload (`0 < m`,
`‖v‖ < 1`, including `v = 0` at rest) into an otherwise future-causal final state (`‖P_rem‖ ≤ E_rem`). -/
theorem zero_adm_cannot_deliver_causal_payload {M_i m E_rem : ℝ} {v P_rem : E3}
    (hM : M_i ≤ 0) (hm : 0 < m) (hv : ‖v‖ < 1)
    (energy_conserved : M_i = lorentzFactor v * m + E_rem)
    (momentum_conserved : (0 : E3) = (lorentzFactor v * m) • v + P_rem) :
    ¬ (‖P_rem‖ ≤ E_rem) := by
  intro causal
  have bound := payload_delivery_mass_bound hm hv energy_conserved momentum_conserved causal
  have hγm : 0 < lorentzFactor v * m := mul_pos (lorentzFactor_pos hv) hm
  have hv1 : 0 < 1 + ‖v‖ := by linarith [norm_nonneg v]
  have hpos : 0 < lorentzFactor v * m * (1 + ‖v‖) := mul_pos hγm hv1
  linarith

/-- Quadratic spatial time-reparameterization profile `f(x) = (ε / 2) ∑ᵢ xᵢ²` near the origin
of flat Minkowski space (`T = t + f(x)`). -/
def timeShiftQuadratic (ε : ℝ) (x : Fin 3 → ℝ) : ℝ :=
  (ε / 2) * ∑ i : Fin 3, (x i) ^ 2

/-- Hessian matrix `H_{ij} = ∂ᵢ ∂ⱼ f(x) = ε δ_{ij}` of `timeShiftQuadratic ε`. -/
def timeShiftHessian (ε : ℝ) (i j : Fin 3) : ℝ :=
  if i = j then ε else 0

/-- Exact Fréchet second-derivative check confirming `timeShiftHessian ε` is the Hessian
of `timeShiftQuadratic ε` at every spatial point `x : Fin 3 → ℝ`. -/
theorem timeShiftQuadratic_hessian (ε : ℝ) (x : Fin 3 → ℝ) (i j : Fin 3) :
    fderiv ℝ (fun y : Fin 3 → ℝ => fderiv ℝ (timeShiftQuadratic ε) y (Pi.single j 1))
      x (Pi.single i 1) = timeShiftHessian ε i j := by
  have hfirst (y : Fin 3 → ℝ) :
      fderiv ℝ (timeShiftQuadratic ε) y (Pi.single j 1) = ε * y j := by
    have hfun : timeShiftQuadratic ε =
        fun z : Fin 3 → ℝ => (ε / 2) * (z 0 * z 0 + z 1 * z 1 + z 2 * z 2) := by
      ext z
      simp [timeShiftQuadratic, Fin.sum_univ_three, sq]
    rw [hfun]
    let p (k : Fin 3) : (Fin 3 → ℝ) →L[ℝ] ℝ := ContinuousLinearMap.proj k
    have hp (k : Fin 3) := ((p k).hasFDerivAt (x := y)).mul ((p k).hasFDerivAt (x := y))
    have hsum := ((hp 0).add (hp 1)).add (hp 2)
    have hscaled := hsum.const_mul (ε / 2)
    change (fderiv ℝ (fun z : Fin 3 → ℝ => (ε / 2) * ((z 0 * z 0 + z 1 * z 1) + z 2 * z 2)) y)
      (Pi.single j 1) = ε * y j
    rw [hscaled.fderiv]
    fin_cases j <;> simp [p, Pi.single_apply] <;> ring
  simp_rw [hfirst]
  have hout := (((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j).hasFDerivAt
    (x := x)).const_mul ε).fderiv
  change (fderiv ℝ (fun y : Fin 3 → ℝ => ε * y j) x) (Pi.single i 1) = timeShiftHessian ε i j
  rw [hout]
  fin_cases i <;> fin_cases j <;> simp [timeShiftHessian, Pi.single_apply]

/-- Flat-spacetime Landau–Lifshitz pseudotensor control:
in empty Minkowski space (`T_{μν} = 0`, `R^α_{βγδ} = 0`), the time-reparameterized chart
`T = t + (ε / 2) |x|²` has `16π τ⁰⁰ = ‖Hess f‖_F² − (Δf)² = −6 ε²`, which is strictly negative
whenever `ε ≠ 0`, proving that `E_- > 0` in the pseudotensor split does not witness exotic matter. -/
theorem flat_space_ll_negative_density (ε : ℝ) :
    let H : Fin 3 → Fin 3 → ℝ := timeShiftHessian ε
    (∑ i : Fin 3, ∑ j : Fin 3, (H i j) ^ 2 - (∑ i : Fin 3, H i i) ^ 2 = -6 * ε ^ 2) ∧
    (ε ≠ 0 → ∑ i : Fin 3, ∑ j : Fin 3, (H i j) ^ 2 - (∑ i : Fin 3, H i i) ^ 2 < 0) := by
  dsimp only [timeShiftHessian]
  refine ⟨?_, ?_⟩
  · simp [Fin.sum_univ_three]
    ring
  · intro hε
    simp [Fin.sum_univ_three]
    have hsq : 0 < ε ^ 2 := sq_pos_of_ne_zero hε
    linarith

end NoReaction.PayloadDelivery
