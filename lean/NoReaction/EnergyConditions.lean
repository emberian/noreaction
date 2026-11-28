module

public import NoReaction.Basic

@[expose] public section

/-! Pointwise energy conditions in an orthonormal frame with signature `(−,+,+,+)`.
The off-diagonal entry `flux` is the covariant component `T₀ₓ = Tₓ₀`. -/
namespace NoReaction.EnergyConditions

structure Vector where
  t : Rat
  x : Rat
  y : Rat
  z : Rat
  deriving DecidableEq

structure Stress where
  rho : Rat
  flux : Rat
  px : Rat
  py : Rat
  pz : Rat

def spatialSq (x y z : Rat) := x * x + y * y + z * z
def normSq (u : Vector) := spatialSq u.x u.y u.z - u.t * u.t
def Timelike (u : Vector) : Prop := 0 < u.t ∧ normSq u < 0
def Null (k : Vector) : Prop := 0 < k.t ∧ normSq k = 0

instance (u : Vector) : Decidable (Timelike u) := by unfold Timelike; infer_instance
instance (k : Vector) : Decidable (Null k) := by unfold Null; infer_instance

def contract (s : Stress) (u v : Vector) :=
  s.rho * u.t * v.t + s.flux * (u.t * v.x + u.x * v.t) +
    s.px * u.x * v.x + s.py * u.y * v.y + s.pz * u.z * v.z

def WEC (s : Stress) := ∀ u, Timelike u → 0 ≤ contract s u u
def NEC (s : Stress) := ∀ k, Null k → 0 ≤ contract s k k

/-- Dual-cone form of the DEC, pairing the energy current with every observer. -/
def DEC (s : Stress) := ∀ u v, Timelike u → Timelike v → 0 ≤ contract s u v

def trace (s : Stress) := -s.rho + s.px + s.py + s.pz

/-- Twice `(T_ab − g_ab T / 2) uᵃ uᵇ`, clearing the denominator `2`. -/
def SEC (s : Stress) :=
  ∀ u, Timelike u → 0 ≤ 2 * contract s u u - trace s * normSq u

theorem dec_implies_wec {s : Stress} (h : DEC s) : WEC s :=
  fun u hu => h u u hu hu

/-- Components of `Jᵃ = −Tᵃ_b uᵇ` and its pairing `−g(J, v)`. -/
def current (s : Stress) (u : Vector) : Vector :=
  ⟨s.rho * u.t + s.flux * u.x, -(s.flux * u.t + s.px * u.x), -s.py * u.y, -s.pz * u.z⟩

def pairing (j v : Vector) := j.t * v.t - (j.x * v.x + j.y * v.y + j.z * v.z)
def FutureCausal (j : Vector) : Prop := 0 ≤ j.t ∧ normSq j ≤ 0

theorem current_contract (s : Stress) (u v : Vector) : pairing (current s u) v = contract s u v := by
  unfold pairing current contract
  grobner

private theorem spatial_nonneg (u : Vector) : 0 ≤ spatialSq u.x u.y u.z := by
  unfold spatialSq
  have := square_nonneg u.x
  have := square_nonneg u.y
  have := square_nonneg u.z
  grind

/-- Lagrange's identity bounds the spatial dot product without square roots. -/
private theorem causal_pair_nonneg {j u : Vector} (hj : FutureCausal j) (hu : Timelike u) :
    0 ≤ pairing j u := by
  let dot := j.x * u.x + j.y * u.y + j.z * u.z
  have cs : dot * dot ≤ spatialSq j.x j.y j.z * spatialSq u.x u.y u.z := by
    have h₁ := square_nonneg (j.x * u.y - j.y * u.x)
    have h₂ := square_nonneg (j.x * u.z - j.z * u.x)
    have h₃ := square_nonneg (j.y * u.z - j.z * u.y)
    dsimp [dot, spatialSq]; grind
  have jbound : spatialSq j.x j.y j.z ≤ j.t * j.t := by
    have := hj.2; unfold normSq at this; grind
  have ubound : spatialSq u.x u.y u.z ≤ u.t * u.t := by
    have := hu.2; unfold normSq at this; grind
  have h₁ := Rat.mul_le_mul_of_nonneg_right jbound (spatial_nonneg u)
  have h₂ := Rat.mul_le_mul_of_nonneg_left ubound (square_nonneg j.t)
  have h₃ := Rat.mul_nonneg hj.1 (Rat.le_of_lt hu.1)
  change 0 ≤ j.t * u.t - dot
  apply Classical.byContradiction
  intro hn
  have := Rat.mul_pos (show 0 < dot - j.t * u.t by grind) (show 0 < dot + j.t * u.t by grind)
  grind

/-- Self-duality of the rational future cone: a spacelike vector is separated by
an explicit rational timelike observer. -/
theorem causal_iff_observer_pairings (j : Vector) :
    FutureCausal j ↔ ∀ v, Timelike v → 0 ≤ pairing j v := by
  constructor
  · intro hj v hv
    exact causal_pair_nonneg hj hv
  · intro h
    let S := spatialSq j.x j.y j.z
    have hS : 0 ≤ S := spatial_nonneg j
    have ht : 0 ≤ j.t := by
      have hrest := h ⟨1, 0, 0, 0⟩ (by decide +kernel)
      dsimp [pairing] at hrest; grind
    refine ⟨ht, ?_⟩
    change S - j.t * j.t ≤ 0
    apply Classical.byContradiction
    intro hn
    have hgap : 0 < S - j.t * j.t := by grind
    by_cases hz : j.t = 0
    · let v : Vector := ⟨1 + S, j.x, j.y, j.z⟩
      have hv : Timelike v := by
        have := square_nonneg S
        change 0 < 1 + S ∧ S - (1 + S) * (1 + S) < 0
        grind
      have hp := h v hv
      change 0 ≤ j.t * (1 + S) - S at hp
      rw [hz] at hp hgap
      grind
    · let v : Vector := ⟨S + j.t * j.t, 2 * j.t * j.x, 2 * j.t * j.y, 2 * j.t * j.z⟩
      have hscale : spatialSq v.x v.y v.z = 4 * j.t * j.t * S := by
        dsimp [v, S, spatialSq]; grobner
      have hv : Timelike v := by
        have := Rat.mul_pos hgap hgap
        have := square_nonneg j.t
        unfold Timelike normSq
        rw [hscale]
        dsimp only [v]; grind
      have hp := h v hv
      have eq : pairing j v = -j.t * (S - j.t * j.t) := by
        dsimp [pairing, v, S, spatialSq]; grobner
      rw [eq] at hp
      have := Rat.mul_pos (Rat.lt_of_le_of_ne ht (Ne.symm hz)) hgap
      grind

theorem dec_iff_causal_current (s : Stress) :
    DEC s ↔ ∀ u, Timelike u → FutureCausal (current s u) := by
  constructor
  · intro h u hu
    apply (causal_iff_observer_pairings _).mpr
    intro v hv
    rw [current_contract]
    exact h u v hu hv
  · intro h u v hu hv
    rw [← current_contract]
    exact causal_pair_nonneg (h u hu) hv

theorem dec_implies_wec_algebraic {s : Stress} (h : DEC s) : WEC s := by
  intro u hu
  rw [← current_contract]
  exact causal_pair_nonneg ((dec_iff_causal_current s).mp h u hu) hu

/-- Approach an arbitrary future null vector through timelike vectors `k.t + d`. -/
theorem wec_implies_nec {s : Stress} (h : WEC s) : NEC s := by
  intro k hk
  obtain ⟨ht, hn⟩ := hk
  apply quadratic_at_zero (a := s.rho) (b := 2 * (s.rho * k.t + s.flux * k.x))
  intro d hd _
  let u : Vector := {k with t := k.t + d}
  have cross := Rat.mul_pos ht hd
  have sq := square_nonneg d
  have hu : Timelike u := by
    unfold Timelike normSq at *
    dsimp only [u]
    exact ⟨by grind, by grind⟩
  have hv := h u hu
  dsimp only [u, contract] at hv ⊢
  grind

theorem sec_iff_trace_bound (s : Stress) :
    SEC s ↔ ∀ u, Timelike u →
      (1 / 2 : Rat) * (s.rho - s.px - s.py - s.pz) * (-normSq u) ≤ contract s u u := by
  have half : 2 * (1 / 2 : Rat) = 1 := by decide +kernel
  have twice (u : Vector) :
      2 * ((1 / 2 : Rat) * (s.rho - s.px - s.py - s.pz) * (-normSq u)) = trace s * normSq u := by
    calc
      _ = (2 * (1 / 2 : Rat)) * (s.rho - s.px - s.py - s.pz) * (-normSq u) := by grobner
      _ = _ := by rw [half]; unfold trace; grobner
  constructor <;> intro h u hu <;> have bound := h u hu <;> have eq := twice u <;> grind

def traceReversed₂ (s : Stress) : Stress :=
  ⟨2 * s.rho + trace s, 2 * s.flux, 2 * s.px - trace s, 2 * s.py - trace s, 2 * s.pz - trace s⟩

theorem trace_reversed_contraction (s : Stress) (u : Vector) :
    contract (traceReversed₂ s) u u = 2 * contract s u u - trace s * normSq u := by
  unfold contract traceReversed₂ normSq spatialSq
  grind

theorem sec_implies_nec {s : Stress} (h : SEC s) : NEC s := by
  have hw : WEC (traceReversed₂ s) := by
    intro u hu
    rw [trace_reversed_contraction]
    exact h u hu
  intro k hk
  have hn := wec_implies_nec hw k hk
  rw [trace_reversed_contraction, hk.2] at hn
  grind

def pressure (s : Stress) (x y z : Rat) := s.px * x * x + s.py * y * y + s.pz * z * z
def velocityEnergy (s : Stress) (x y z : Rat) := s.rho + 2 * s.flux * x + pressure s x y z

private theorem unit_contraction (s : Stress) (x y z : Rat) :
    contract s ⟨1, x, y, z⟩ ⟨1, x, y, z⟩ = velocityEnergy s x y z := by
  unfold contract velocityEnergy pressure
  grind

private theorem normalize_observer (s : Stress) (u : Vector) (ht : 0 < u.t) :
    ∃ x y z : Rat, normSq u = (spatialSq x y z - 1) * (u.t * u.t) ∧
      contract s u u = velocityEnergy s x y z * (u.t * u.t) := by
  let x := u.x / u.t
  let y := u.y / u.t
  let z := u.z / u.t
  have reconstruct (v : Rat) : v / u.t * u.t = v := Rat.div_mul_cancel (Rat.ne_of_gt ht)
  have hx : x * u.t = u.x := reconstruct _
  have hy : y * u.t = u.y := reconstruct _
  have hz : z * u.t = u.z := reconstruct _
  refine ⟨x, y, z, ?_, ?_⟩
  · unfold normSq spatialSq
    rw [← hx, ← hy, ← hz]
    grobner
  · unfold contract velocityEnergy pressure
    rw [← hx, ← hy, ← hz]
    grobner

theorem wec_iff_ball (s : Stress) :
    WEC s ↔ ∀ x y z, spatialSq x y z < 1 → 0 ≤ velocityEnergy s x y z := by
  constructor
  · intro h x y z hb
    rw [← unit_contraction]
    exact h _ ⟨show (0 : Rat) < 1 by decide, by dsimp [normSq]; grind⟩
  · intro h u hu
    obtain ⟨x, y, z, hn, he⟩ := normalize_observer s u hu.1
    have ht := Rat.mul_pos hu.1 hu.1
    have hneg := hu.2
    rw [hn] at hneg
    have hb : spatialSq x y z - 1 < 0 := Rat.lt_of_mul_lt_mul_right
      (b := 0) (by simpa only [Rat.zero_mul] using hneg) (Rat.le_of_lt ht)
    rw [he]
    exact Rat.mul_nonneg (h x y z (by grind)) (Rat.le_of_lt ht)

theorem nec_iff_sphere (s : Stress) :
    NEC s ↔ ∀ x y z, spatialSq x y z = 1 → 0 ≤ velocityEnergy s x y z := by
  constructor
  · intro h x y z hb
    rw [← unit_contraction]
    exact h _ ⟨show (0 : Rat) < 1 by decide, by dsimp [normSq]; grind⟩
  · intro h k hk
    obtain ⟨x, y, z, hn, he⟩ := normalize_observer s k hk.1
    have ht := Rat.mul_pos hk.1 hk.1
    have hzero := hk.2
    rw [hn, Rat.mul_eq_zero] at hzero
    rw [he]
    exact Rat.mul_nonneg (h x y z (by grind)) (Rat.le_of_lt ht)

theorem ball_implies_sphere (s : Stress)
    (h : ∀ x y z, spatialSq x y z < 1 → 0 ≤ velocityEnergy s x y z) :
    ∀ x y z, spatialSq x y z = 1 → 0 ≤ velocityEnergy s x y z := by
  intro x y z hs
  apply quadratic_at_zero (a := pressure s x y z) (b := -2 * (s.flux * x + pressure s x y z))
  intro d hd _
  let r := 1 - d
  have scaled : spatialSq (r * x) (r * y) (r * z) = r * r * spatialSq x y z := by
    unfold spatialSq; grobner
  have hb : spatialSq (r * x) (r * y) (r * z) < 1 := by
    rw [scaled, hs]
    have := Rat.mul_pos hd (show 0 < 2 - d by grind)
    dsimp [r]; grind
  have hv := h _ _ _ hb
  dsimp only [velocityEnergy, pressure, r] at hv ⊢
  grind

theorem wec_implies_nec_algebraic {s : Stress} (h : WEC s) : NEC s :=
  (nec_iff_sphere s).mpr (ball_implies_sphere s ((wec_iff_ball s).mp h))

def pythagorean (m n : Rat) : Vector := ⟨m * m + n * n, m * m - n * n, 2 * m * n, 0⟩

/-- Three-parameter Pythagorean construction covering the rational light cone up to positive scale. -/
def pythagorean3 (m n p : Rat) : Vector :=
  ⟨m * m + n * n + p * p, m * m - n * n - p * p, 2 * m * n, 2 * m * p⟩

def Vector.scale (a : Rat) (u : Vector) : Vector := ⟨a * u.t, a * u.x, a * u.y, a * u.z⟩

theorem pythagorean3_null {m n p : Rat} (hne : m ≠ 0 ∨ n ≠ 0 ∨ p ≠ 0) :
    Null (pythagorean3 m n p) := by
  have hm₂ := square_nonneg m
  have hn₂ := square_nonneg n
  have hp₂ := square_nonneg p
  have hpos : 0 < m * m + n * n + p * p := by
    have := Rat.mul_eq_zero (a := m) (b := m)
    have := Rat.mul_eq_zero (a := n) (b := n)
    have := Rat.mul_eq_zero (a := p) (b := p)
    grind
  exact ⟨hpos, by unfold normSq spatialSq pythagorean3; grobner⟩

theorem pythagorean_planar (m n : Rat) : pythagorean3 m n 0 = pythagorean m n := by
  unfold pythagorean3 pythagorean
  congr 1 <;> grobner

theorem pythagorean_null {m n : Rat} (hn : m ≠ 0 ∨ n ≠ 0) : Null (pythagorean m n) := by
  rw [← pythagorean_planar]
  exact pythagorean3_null (hn.elim Or.inl (fun h => Or.inr (Or.inl h)))

theorem wec_pythagorean_null {s : Stress} (h : WEC s) {m n : Rat} (hn : m ≠ 0 ∨ n ≠ 0) :
    0 ≤ contract s (pythagorean m n) (pythagorean m n) :=
  wec_implies_nec h _ (pythagorean_null hn)

theorem null_parametrized {k : Vector} (hk : Null k) :
    ∃ m n p a : Rat, (m ≠ 0 ∨ n ≠ 0 ∨ p ≠ 0) ∧ 0 < a ∧ pythagorean3 m n p = k.scale a := by
  have hn := hk.2
  have ht := hk.1
  unfold normSq spatialSq at hn
  have hy := square_nonneg k.y
  have hz := square_nonneg k.z
  by_cases h : k.t + k.x = 0
  · have hx : k.x = -k.t := by grind
    rw [hx] at hn
    have yz : k.y = 0 ∧ k.z = 0 := by
      have := Rat.mul_eq_zero (a := k.y) (b := k.y)
      have := Rat.mul_eq_zero (a := k.z) (b := k.z)
      grind
    refine ⟨0, k.t, 0, k.t, Or.inr (Or.inl (Rat.ne_of_gt ht)), ht, ?_⟩
    unfold pythagorean3 Vector.scale
    rw [hx, yz.1, yz.2]
    congr 1 <;> grobner
  · let m := k.t + k.x
    have hm : 0 < m * m := by
      apply Rat.lt_of_le_of_ne (square_nonneg m)
      exact Ne.symm (fun hz => h ((Rat.mul_eq_zero.mp hz).elim id id))
    have ha : 0 < 2 * m := by
      apply (Rat.mul_pos_iff_of_pos_right ht).mp
      dsimp [m] at hm ⊢
      grind
    refine ⟨m, k.y, k.z, 2 * m, Or.inl h, ha, ?_⟩
    dsimp [pythagorean3, Vector.scale, m]
    congr 1 <;> grind

theorem nec_iff_pythagorean (s : Stress) :
    NEC s ↔ ∀ m n p : Rat, m ≠ 0 ∨ n ≠ 0 ∨ p ≠ 0 →
      0 ≤ contract s (pythagorean3 m n p) (pythagorean3 m n p) := by
  constructor
  · intro h m n p hne
    exact h _ (pythagorean3_null hne)
  · intro h k hk
    obtain ⟨m, n, p, a, hne, ha, he⟩ := null_parametrized hk
    have hp := h m n p hne
    rw [he] at hp
    have eq : contract s (k.scale a) (k.scale a) = contract s k k * (a * a) := by
      unfold contract Vector.scale
      grobner
    rw [eq] at hp
    exact Rat.le_of_mul_le_mul_right (a := 0) (by simpa only [Rat.zero_mul] using hp) (Rat.mul_pos ha ha)

def stiff : Stress := ⟨1, 0, 2, 0, 0⟩
def metric : Stress := ⟨-1, 0, 1, 1, 1⟩
def vacuum : Stress := ⟨1, 0, -1, -1, -1⟩
def eulerianPositive : Stress := ⟨1, 2, 1, 0, 0⟩

theorem wec_without_dec : WEC stiff ∧ ¬ DEC stiff := by
  constructor
  · intro u _
    have := square_nonneg u.t
    have := square_nonneg u.x
    dsimp [contract, stiff]; grind
  · intro h
    have hv := h ⟨4, 3, 0, 0⟩ ⟨4, -3, 0, 0⟩ (by decide +kernel) (by decide +kernel)
    exact (by decide +kernel : ¬ 0 ≤ contract stiff ⟨4, 3, 0, 0⟩ ⟨4, -3, 0, 0⟩) hv

theorem nec_without_wec : NEC metric ∧ ¬ WEC metric := by
  constructor
  · intro k hk
    have hn := hk.2
    dsimp [normSq, spatialSq] at hn
    dsimp [contract, metric]; grind
  · intro h
    exact (by decide +kernel : ¬ 0 ≤ contract metric ⟨1, 0, 0, 0⟩ ⟨1, 0, 0, 0⟩)
      (h ⟨1, 0, 0, 0⟩ (by decide +kernel))

theorem nec_without_sec : NEC vacuum ∧ ¬ SEC vacuum := by
  constructor
  · intro k hk
    have hn := hk.2
    dsimp [normSq, spatialSq] at hn
    dsimp [contract, vacuum]; grind
  · intro h
    let u : Vector := ⟨1, 0, 0, 0⟩
    exact (by decide +kernel +revert : ¬ 0 ≤ 2 * contract vacuum u u - trace vacuum * normSq u)
      (h u (by decide +kernel +revert))

/-- Discriminant of the mixed-index `(t, x)` block, negative for Hawking–Ellis Type IV. -/
def discriminant (s : Stress) := (s.rho + s.px) ^ 2 - 4 * s.flux ^ 2

def longitudinalCharacteristic (s : Stress) (eigenvalue : Rat) :=
  (eigenvalue + s.rho) * (eigenvalue - s.px) + s.flux ^ 2

theorem type_iv_no_longitudinal_eigenvalue {s : Stress} (h : discriminant s < 0) (eigenvalue : Rat) :
    longitudinalCharacteristic s eigenvalue ≠ 0 := by
  intro root
  have hs := square_nonneg (2 * eigenvalue + s.rho - s.px)
  unfold discriminant at h
  unfold longitudinalCharacteristic at root
  grind

theorem type_iv_witness :
    0 < eulerianPositive.rho ∧ (eulerianPositive.rho + eulerianPositive.px) / 2 < eulerianPositive.flux.abs ∧
    discriminant eulerianPositive < 0 ∧
    Null ⟨1, -1, 0, 0⟩ ∧ contract eulerianPositive ⟨1, -1, 0, 0⟩ ⟨1, -1, 0, 0⟩ = -2 ∧
    Timelike ⟨2, -1, 0, 0⟩ ∧ contract eulerianPositive ⟨2, -1, 0, 0⟩ ⟨2, -1, 0, 0⟩ = -3 ∧
    ¬ NEC eulerianPositive ∧ ¬ WEC eulerianPositive := by
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel, ?_, ?_⟩
  · intro h
    exact (by decide +kernel : ¬ 0 ≤ contract eulerianPositive ⟨1, -1, 0, 0⟩ ⟨1, -1, 0, 0⟩)
      (h ⟨1, -1, 0, 0⟩ (by decide +kernel))
  · intro h
    exact (by decide +kernel : ¬ 0 ≤ contract eulerianPositive ⟨2, -1, 0, 0⟩ ⟨2, -1, 0, 0⟩)
      (h ⟨2, -1, 0, 0⟩ (by decide +kernel))

end NoReaction.EnergyConditions
