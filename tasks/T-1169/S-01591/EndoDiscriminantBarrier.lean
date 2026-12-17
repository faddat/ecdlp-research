import Mathlib

/-!
# Imaginary-Quadratic Endomorphism Discriminant Barrier, Unit-Group Rigidity, and Non-Unit Orbit-Order Lower Bound

Standalone Lean 4 formalization proving four structural barriers for ECDLP on ordinary
prime-field elliptic curves `E / F_p` with endomorphism ring `O = ℤ[φ] / (φ^2 - s*φ + d)`
of negative discriminant `Δ = s^2 - 4*d < 0` (`|Δ| = 4*d - s^2 > 0`):

1. **Quadratic order norm & minimal non-scalar endomorphism degree**:
   For `α = a + b*φ ∈ O`, `N(α) = a^2 + s*a*b + d*b^2` satisfies `4*N(α) = Tr(α)^2 + |Δ|*b^2`,
   is multiplicative, positive-definite, and obeys `4 * deg(α) ≥ |Δ|` for every non-scalar
   `α ∈ O \ ℤ` (`b ≠ 0`).
2. **Exact unit-group rigidity**:
   - `|Δ| > 4` (`j ≠ 0, 1728`): `N(α) = 1 ↔ α = ±1` (exactly 2 units).
   - `Δ = -4` (`s = 0, d = 1`, `j = 1728`): exact 4 units `{±1, ±i}`.
   - `Δ = -3` (`s = -1, d = 1`, `j = 0`): exact 6 units `{±1, ±ω, ±(1 + ω)}`.
3. **Non-unit endomorphism orbit-order lower bound**:
   For `φ^k = A_k + B_k*φ`, `N(φ^k) = d^k`, `Tr(φ^k)^2 ≤ 4*d^k`, and via the evaluation
   homomorphism `qEval : ℤ[φ] → ZMod r` (`φ ↦ λ`, `λ^2 - s*λ + d = 0` in `ZMod r`),
   `λ^k = 1` in `ZMod r` implies `(r : ℤ) ∣ N(φ^k - 1)`. For every non-unit endomorphism
   (`d ≥ 2`, `k ≥ 1`), `1 ≤ N(φ^k - 1) ≤ 2*d^k + 2`, forcing `r ≤ 2*d^k + 2` (and for even
   `k = 2m`, the sharper bound `r ≤ (d^m + 1)^2`), i.e., `k = Ω(log r / log d)`.
4. **Quotient-walk net-work penalty & 2D GLV-MITM `Ω(√r)` barrier**:
   Canonicalizing a size-`k` orbit at cost `≥ k*c` ops per step yields total work `W` with
   `W^2 ≥ r * k * c^2`, strictly losing whenever `k ≥ 2`; and 2D GLV-MITM covering `r` scalars
   obeys `r ≤ (m + k)^2` (or `r ≤ 2 * (m + k)^2` with `G_2` negation).
-/

namespace EndoDiscriminantBarrier

/-- Element `a + b*φ` of the quadratic integer order `ℤ[φ] / (φ^2 - s*φ + d)`. -/
@[ext]
structure QuadInt where
  a : ℤ
  b : ℤ
  deriving DecidableEq

def qZero : QuadInt := ⟨0, 0⟩
def qOne : QuadInt := ⟨1, 0⟩
def qPhi : QuadInt := ⟨0, 1⟩

def qAdd (z w : QuadInt) : QuadInt := ⟨z.a + w.a, z.b + w.b⟩
def qSub (z w : QuadInt) : QuadInt := ⟨z.a - w.a, z.b - w.b⟩
def qNeg (z : QuadInt) : QuadInt := ⟨-z.a, -z.b⟩

/-- Galois conjugation `(a + b*φ)̄ = (a + s*b) - b*φ` (since `φ + φ̄ = s`). -/
def qConj (s : ℤ) (z : QuadInt) : QuadInt := ⟨z.a + s * z.b, -z.b⟩

/-- Multiplication `(a1 + b1*φ)(a2 + b2*φ)` modulo `φ^2 = s*φ - d`. -/
def qMul (s d : ℤ) (z w : QuadInt) : QuadInt :=
  ⟨z.a * w.a - d * z.b * w.b, z.a * w.b + z.b * w.a + s * z.b * w.b⟩

/-- Reduced trace `Tr(a + b*φ) = 2a + s*b`. -/
def qTrace (s : ℤ) (z : QuadInt) : ℤ := 2 * z.a + s * z.b

/-- Reduced norm `N(a + b*φ) = a^2 + s*a*b + d*b^2`. -/
def qNorm (s d : ℤ) (z : QuadInt) : ℤ := z.a ^ 2 + s * z.a * z.b + d * z.b ^ 2

/-- Positive discriminant magnitude `|Δ| = 4d - s^2`. -/
def absDisc (s d : ℤ) : ℤ := 4 * d - s ^ 2

/-! ### Section 1: Basic Ring, Norm, and Trace Identities -/

theorem qCharPoly (s d : ℤ) :
    qAdd (qSub (qMul s d qPhi qPhi) ⟨0, s⟩) ⟨d, 0⟩ = qZero := by
  ext <;> simp [qAdd, qSub, qMul, qPhi, qZero]

theorem qMul_conj_eq_norm (s d : ℤ) (z : QuadInt) :
    qMul s d z (qConj s z) = ⟨qNorm s d z, 0⟩ := by
  ext <;> simp [qMul, qConj, qNorm] <;> ring

theorem qAdd_conj_eq_trace (s : ℤ) (z : QuadInt) :
    qAdd z (qConj s z) = ⟨qTrace s z, 0⟩ := by
  ext <;> simp [qAdd, qConj, qTrace] <;> ring

theorem qNorm_conj (s d : ℤ) (z : QuadInt) :
    qNorm s d (qConj s z) = qNorm s d z := by
  simp [qNorm, qConj]
  ring

theorem qNorm_neg (s d : ℤ) (z : QuadInt) :
    qNorm s d (qNeg z) = qNorm s d z := by
  simp [qNorm, qNeg]

theorem qNorm_one (s d : ℤ) : qNorm s d qOne = 1 := by
  simp [qNorm, qOne]

theorem qNorm_phi (s d : ℤ) : qNorm s d qPhi = d := by
  simp [qNorm, qPhi]

theorem qNorm_mul (s d : ℤ) (z w : QuadInt) :
    qNorm s d (qMul s d z w) = qNorm s d z * qNorm s d w := by
  simp [qNorm, qMul]
  ring

theorem qNorm_four_mul (s d : ℤ) (z : QuadInt) :
    4 * qNorm s d z = (qTrace s z) ^ 2 + absDisc s d * z.b ^ 2 := by
  simp [qNorm, qTrace, absDisc]
  ring

theorem qNorm_nonneg (s d : ℤ) (z : QuadInt) (hD : 0 < absDisc s d) :
    0 ≤ qNorm s d z := by
  have h := qNorm_four_mul s d z
  nlinarith [sq_nonneg (qTrace s z), sq_nonneg z.b]

theorem qNorm_eq_zero_iff (s d : ℤ) (z : QuadInt) (hD : 0 < absDisc s d) :
    qNorm s d z = 0 ↔ z = qZero := by
  constructor
  · intro hz
    have h4 : (qTrace s z) ^ 2 + absDisc s d * z.b ^ 2 = 0 := by
      linarith [qNorm_four_mul s d z]
    have hb : z.b = 0 := by
      by_contra hne
      have hb2 : 0 < z.b ^ 2 := sq_pos_of_ne_zero hne
      nlinarith [sq_nonneg (qTrace s z)]
    have htr : qTrace s z = 0 := by
      have hsq : (qTrace s z) ^ 2 = 0 := by
        rw [hb] at h4
        linarith
      exact sq_eq_zero_iff.mp hsq
    have ha : z.a = 0 := by
      simp [qTrace, hb] at htr
      omega
    ext <;> simp [qZero, ha, hb]
  · intro hz
    subst hz
    simp [qNorm, qZero]

theorem qNorm_sub_one (s d : ℤ) (z : QuadInt) :
    qNorm s d (qSub z qOne) = qNorm s d z - qTrace s z + 1 := by
  simp [qNorm, qSub, qOne, qTrace]
  ring

/-! ### Section 2: Minimal Non-Scalar Degree & Unit-Group Rigidity -/

/-- Every non-scalar endomorphism `α = a + b*φ` (`b ≠ 0`) has `4 * deg(α) ≥ |Δ|`. -/
theorem min_nonscalar_endo_degree (s d : ℤ) (z : QuadInt)
    (hD : 0 < absDisc s d) (hb : z.b ≠ 0) :
    absDisc s d ≤ 4 * qNorm s d z := by
  rw [qNorm_four_mul]
  have hb2 : 1 ≤ z.b ^ 2 := by
    have hpos : 0 < z.b ^ 2 := sq_pos_of_ne_zero hb
    omega
  nlinarith [sq_nonneg (qTrace s z)]

/-- Unit-group rigidity for `|Δ| > 4`: every unit is `±1` (`|O^*| = 2`, `j ≠ 0, 1728`). -/
theorem unit_group_rigidity_gt4 (s d : ℤ) (z : QuadInt)
    (hD : 4 < absDisc s d) (hunit : qNorm s d z = 1) :
    z = ⟨1, 0⟩ ∨ z = ⟨-1, 0⟩ := by
  have h4 : (qTrace s z) ^ 2 + absDisc s d * z.b ^ 2 = 4 := by
    linarith [qNorm_four_mul s d z]
  have hb0 : z.b = 0 := by
    by_contra hne
    have hb2 : 1 ≤ z.b ^ 2 := by
      have hpos : 0 < z.b ^ 2 := sq_pos_of_ne_zero hne
      omega
    nlinarith [sq_nonneg (qTrace s z)]
  have ha2 : z.a ^ 2 = 1 := by
    unfold qNorm at hunit
    rw [hb0] at hunit
    linarith
  have ha : (z.a - 1) * (z.a + 1) = 0 := by nlinarith
  rcases mul_eq_zero.mp ha with h1 | h2
  · left
    have h1' : z.a = 1 := by omega
    exact QuadInt.ext h1' hb0
  · right
    have h2' : z.a = -1 := by omega
    exact QuadInt.ext h2' hb0

/-- Exact unit set for `Δ = -4` (`s = 0, d = 1`, `ℤ[i]`, `j = 1728`). -/
def unitsDNeg4 : Finset QuadInt := {⟨1, 0⟩, ⟨-1, 0⟩, ⟨0, 1⟩, ⟨0, -1⟩}

theorem unitsDNeg4_card : unitsDNeg4.card = 4 := by decide

theorem unit_group_D_neg4_iff (z : QuadInt) :
    qNorm 0 1 z = 1 ↔ z ∈ unitsDNeg4 := by
  constructor
  · intro h
    have hab : z.a ^ 2 + z.b ^ 2 = 1 := by
      simp [qNorm] at h
      linarith
    have ha2 : z.a ^ 2 ≤ 1 := by nlinarith [sq_nonneg z.b]
    have hb2 : z.b ^ 2 ≤ 1 := by nlinarith [sq_nonneg z.a]
    have ha_le : -1 ≤ z.a ∧ z.a ≤ 1 := ⟨by nlinarith, by nlinarith⟩
    have hb_le : -1 ≤ z.b ∧ z.b ≤ 1 := ⟨by nlinarith, by nlinarith⟩
    simp only [unitsDNeg4, Finset.mem_insert, Finset.mem_singleton]
    have hcases : (z.a = 1 ∧ z.b = 0) ∨ (z.a = -1 ∧ z.b = 0) ∨
        (z.a = 0 ∧ z.b = 1) ∨ (z.a = 0 ∧ z.b = -1) := by
      rcases (by omega : z.a = -1 ∨ z.a = 0 ∨ z.a = 1) with ha | ha | ha <;>
      rcases (by omega : z.b = -1 ∨ z.b = 0 ∨ z.b = 1) with hb | hb | hb <;>
      simp_all
    rcases hcases with ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩
    · left; ext <;> assumption
    · right; left; ext <;> assumption
    · right; right; left; ext <;> assumption
    · right; right; right; ext <;> assumption
  · intro h
    simp only [unitsDNeg4, Finset.mem_insert, Finset.mem_singleton] at h
    rcases h with rfl | rfl | rfl | rfl <;> norm_num [qNorm]

/-- Exact unit set for `Δ = -3` (`s = -1, d = 1`, `ℤ[ω]`, `j = 0`). -/
def unitsDNeg3 : Finset QuadInt :=
  {⟨1, 0⟩, ⟨-1, 0⟩, ⟨0, 1⟩, ⟨0, -1⟩, ⟨1, 1⟩, ⟨-1, -1⟩}

theorem unitsDNeg3_card : unitsDNeg3.card = 6 := by decide

theorem unit_group_D_neg3_iff (z : QuadInt) :
    qNorm (-1) 1 z = 1 ↔ z ∈ unitsDNeg3 := by
  constructor
  · intro h
    have hab : z.a ^ 2 - z.a * z.b + z.b ^ 2 = 1 := by
      simp [qNorm] at h
      linarith
    have hb2 : z.b ^ 2 ≤ 1 := by
      have h4 : (2 * z.a - z.b) ^ 2 + 3 * z.b ^ 2 = 4 := by linarith
      nlinarith [sq_nonneg (2 * z.a - z.b)]
    have ha2 : z.a ^ 2 ≤ 1 := by
      have h4 : (2 * z.b - z.a) ^ 2 + 3 * z.a ^ 2 = 4 := by linarith
      nlinarith [sq_nonneg (2 * z.b - z.a)]
    have hb_le : -1 ≤ z.b ∧ z.b ≤ 1 := ⟨by nlinarith, by nlinarith⟩
    have ha_le : -1 ≤ z.a ∧ z.a ≤ 1 := ⟨by nlinarith, by nlinarith⟩
    simp only [unitsDNeg3, Finset.mem_insert, Finset.mem_singleton]
    have hcases : (z.a = 1 ∧ z.b = 0) ∨ (z.a = -1 ∧ z.b = 0) ∨
        (z.a = 0 ∧ z.b = 1) ∨ (z.a = 0 ∧ z.b = -1) ∨
        (z.a = 1 ∧ z.b = 1) ∨ (z.a = -1 ∧ z.b = -1) := by
      rcases (by omega : z.a = -1 ∨ z.a = 0 ∨ z.a = 1) with ha | ha | ha <;>
      rcases (by omega : z.b = -1 ∨ z.b = 0 ∨ z.b = 1) with hb | hb | hb <;>
      simp_all
    rcases hcases with ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩ | ⟨ha, hb⟩
    · left; ext <;> assumption
    · right; left; ext <;> assumption
    · right; right; left; ext <;> assumption
    · right; right; right; left; ext <;> assumption
    · right; right; right; right; left; ext <;> assumption
    · right; right; right; right; right; ext <;> assumption
  · intro h
    simp only [unitsDNeg3, Finset.mem_insert, Finset.mem_singleton] at h
    rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> norm_num [qNorm]

/-! ### Section 3: Powers `φ^k`, Trace Bounds, and Non-Unit Orbit-Order Lower Bound -/

/-- Powers `φ^k` in `ℤ[φ] / (φ^2 - s*φ + d)`. -/
def qPowPhi (s d : ℤ) : ℕ → QuadInt
  | 0 => qOne
  | k + 1 => qMul s d (qPowPhi s d k) qPhi

theorem qNorm_powPhi (s d : ℤ) (k : ℕ) :
    qNorm s d (qPowPhi s d k) = d ^ k := by
  induction k with
  | zero => simp [qPowPhi, qNorm_one]
  | succ k ih =>
    simp [qPowPhi, qNorm_mul, ih, qNorm_phi, pow_succ]

theorem qTrace_powPhi_sq_le (s d : ℤ) (k : ℕ) (hD : 0 < absDisc s d) :
    (qTrace s (qPowPhi s d k)) ^ 2 ≤ 4 * d ^ k := by
  have h4 := qNorm_four_mul s d (qPowPhi s d k)
  rw [qNorm_powPhi] at h4
  nlinarith [sq_nonneg (qPowPhi s d k).b]

theorem qNorm_powPhi_sub_one (s d : ℤ) (k : ℕ) :
    qNorm s d (qSub (qPowPhi s d k) qOne) =
      d ^ k - qTrace s (qPowPhi s d k) + 1 := by
  rw [qNorm_sub_one, qNorm_powPhi]

/-- Evaluation map `ℤ[φ] → ZMod r` sending `a + b*φ ↦ a + b*λ`. -/
def qEval {r : ℕ} (lam : ZMod r) (z : QuadInt) : ZMod r :=
  (z.a : ZMod r) + (z.b : ZMod r) * lam

theorem qEval_one {r : ℕ} (lam : ZMod r) : qEval lam qOne = 1 := by
  simp [qEval, qOne]

theorem qEval_phi {r : ℕ} (lam : ZMod r) : qEval lam qPhi = lam := by
  simp [qEval, qPhi]

theorem qEval_sub {r : ℕ} (lam : ZMod r) (z w : QuadInt) :
    qEval lam (qSub z w) = qEval lam z - qEval lam w := by
  simp [qEval, qSub]
  ring

theorem qEval_mul {r : ℕ} {s d : ℤ} {lam : ZMod r}
    (hchar : lam ^ 2 - (s : ZMod r) * lam + (d : ZMod r) = 0)
    (z w : QuadInt) :
    qEval lam (qMul s d z w) = qEval lam z * qEval lam w := by
  have hlam2 : lam ^ 2 = (s : ZMod r) * lam - (d : ZMod r) := by
    linear_combination hchar
  simp only [qEval, qMul, Int.cast_sub, Int.cast_add, Int.cast_mul]
  calc
    (z.a : ZMod r) * (w.a : ZMod r) - (d : ZMod r) * (z.b : ZMod r) * (w.b : ZMod r) +
        ((z.a : ZMod r) * (w.b : ZMod r) + (z.b : ZMod r) * (w.a : ZMod r) +
          (s : ZMod r) * (z.b : ZMod r) * (w.b : ZMod r)) * lam
      = (z.a : ZMod r) * (w.a : ZMod r) +
        ((z.a : ZMod r) * (w.b : ZMod r) + (z.b : ZMod r) * (w.a : ZMod r)) * lam +
        (z.b : ZMod r) * (w.b : ZMod r) * ((s : ZMod r) * lam - (d : ZMod r)) := by ring
    _ = (z.a : ZMod r) * (w.a : ZMod r) +
        ((z.a : ZMod r) * (w.b : ZMod r) + (z.b : ZMod r) * (w.a : ZMod r)) * lam +
        (z.b : ZMod r) * (w.b : ZMod r) * lam ^ 2 := by rw [← hlam2]
    _ = ((z.a : ZMod r) + (z.b : ZMod r) * lam) * ((w.a : ZMod r) + (w.b : ZMod r) * lam) := by ring

theorem qEval_powPhi {r : ℕ} {s d : ℤ} {lam : ZMod r}
    (hchar : lam ^ 2 - (s : ZMod r) * lam + (d : ZMod r) = 0) (k : ℕ) :
    qEval lam (qPowPhi s d k) = lam ^ k := by
  induction k with
  | zero => simp [qPowPhi, qEval_one]
  | succ k ih =>
    rw [qPowPhi, qEval_mul hchar, ih, qEval_phi, pow_succ]

/-- Ring-homomorphism divisibility theorem:
    if `λ^2 - s*λ + d = 0` and `λ^k = 1` in `ZMod r`, then `(r : ℤ) ∣ N(φ^k - 1)`. -/
theorem dvd_norm_powPhi_sub_one {r : ℕ} {s d : ℤ} {lam : ZMod r}
    (hchar : lam ^ 2 - (s : ZMod r) * lam + (d : ZMod r) = 0)
    {k : ℕ} (hord : lam ^ k = 1) :
    (r : ℤ) ∣ qNorm s d (qSub (qPowPhi s d k) qOne) := by
  rw [← ZMod.intCast_zmod_eq_zero_iff_dvd]
  set u := qSub (qPowPhi s d k) qOne
  have hnorm_eval : ((qNorm s d u : ℤ) : ZMod r) = qEval lam (qMul s d u (qConj s u)) := by
    rw [qMul_conj_eq_norm]
    simp [qEval]
  rw [hnorm_eval, qEval_mul hchar, qEval_sub, qEval_powPhi hchar, qEval_one, hord]
  ring

/-- Strict positivity and upper bound on `N(φ^k - 1)` for any non-unit endomorphism (`d ≥ 2`, `k ≥ 1`). -/
theorem norm_powPhi_sub_one_bounds (s : ℤ) (d k : ℕ)
    (hD : 0 < absDisc s (d : ℤ)) (hd : 2 ≤ d) (hk : 1 ≤ k) :
    1 ≤ qNorm s (d : ℤ) (qSub (qPowPhi s (d : ℤ) k) qOne) ∧
      qNorm s (d : ℤ) (qSub (qPowPhi s (d : ℤ) k) qOne) ≤ 2 * (d : ℤ) ^ k + 2 := by
  rw [qNorm_powPhi_sub_one]
  set V := qTrace s (qPowPhi s (d : ℤ) k)
  have hV : V ^ 2 ≤ 4 * (d : ℤ) ^ k := qTrace_powPhi_sq_le s (d : ℤ) k hD
  have hdk : (2 : ℤ) ≤ (d : ℤ) ^ k := by
    have h1 : 2 ≤ d ^ k := calc
      2 ≤ d := hd
      _ = d ^ 1 := (pow_one d).symm
      _ ≤ d ^ k := Nat.pow_le_pow_right (by omega) hk
    exact_mod_cast h1
  have hsq1 : V ^ 2 < ((d : ℤ) ^ k + 1) ^ 2 := by nlinarith
  have hlt1 : V < (d : ℤ) ^ k + 1 := by nlinarith
  have hgt1 : -((d : ℤ) ^ k + 1) < V := by nlinarith
  constructor <;> omega

/-- Exact squared deviation identity `(N(φ^k - 1) - d^k - 1)^2 ≤ 4 * d^k`. -/
theorem norm_powPhi_sub_one_sq_deviation (s : ℤ) (d k : ℕ)
    (hD : 0 < absDisc s (d : ℤ)) :
    (qNorm s (d : ℤ) (qSub (qPowPhi s (d : ℤ) k) qOne) - (d : ℤ) ^ k - 1) ^ 2 ≤
      4 * (d : ℤ) ^ k := by
  rw [qNorm_powPhi_sub_one]
  have hV := qTrace_powPhi_sq_le s (d : ℤ) k hD
  have hring :
      ((d : ℤ) ^ k - qTrace s (qPowPhi s (d : ℤ) k) + 1 - (d : ℤ) ^ k - 1) ^ 2 =
        (qTrace s (qPowPhi s (d : ℤ) k)) ^ 2 := by ring
  rw [hring]
  exact hV

/-- **Main Non-Unit Orbit-Order Lower Bound**:
    for any modulus `r ≥ 1` and non-unit endomorphism `φ` of degree `d ≥ 2` (`s^2 < 4d`)
    acting as `λ` on `E[r]` (`λ^2 - s*λ + d = 0`), if `λ^k = 1` (`k ≥ 1`) then
    `r ≤ 2 * d^k + 2` (unconditionally forcing `k = Ω(log r / log d)`). -/
theorem nonunit_orbit_order_lower_bound {r : ℕ} {s : ℤ} {d k : ℕ} {lam : ZMod r}
    (hD : 0 < absDisc s (d : ℤ)) (hd : 2 ≤ d) (hk : 1 ≤ k)
    (hchar : lam ^ 2 - (s : ZMod r) * lam + ((d : ℤ) : ZMod r) = 0)
    (hord : lam ^ k = 1) :
    (r : ℤ) ≤ 2 * (d : ℤ) ^ k + 2 := by
  have hdvd := dvd_norm_powPhi_sub_one hchar hord
  have ⟨hpos, hub⟩ := norm_powPhi_sub_one_bounds s d k hD hd hk
  have hle : (r : ℤ) ≤ qNorm s (d : ℤ) (qSub (qPowPhi s (d : ℤ) k) qOne) :=
    Int.le_of_dvd (by omega) hdvd
  omega

/-- Sharper even-power bound (`k = 2m`): `r ≤ (d^m + 1)^2`. -/
theorem nonunit_orbit_order_even_bound {r : ℕ} {s : ℤ} {d m : ℕ} {lam : ZMod r}
    (hD : 0 < absDisc s (d : ℤ)) (hd : 2 ≤ d) (hm : 1 ≤ m)
    (hchar : lam ^ 2 - (s : ZMod r) * lam + ((d : ℤ) : ZMod r) = 0)
    (hord : lam ^ (2 * m) = 1) :
    (r : ℤ) ≤ ((d : ℤ) ^ m + 1) ^ 2 := by
  have hdvd := dvd_norm_powPhi_sub_one hchar hord
  have ⟨hpos, _⟩ := norm_powPhi_sub_one_bounds s d (2 * m) hD hd (by omega)
  have hle : (r : ℤ) ≤ qNorm s (d : ℤ) (qSub (qPowPhi s (d : ℤ) (2 * m)) qOne) :=
    Int.le_of_dvd (by omega) hdvd
  rw [qNorm_powPhi_sub_one] at hle
  set V := qTrace s (qPowPhi s (d : ℤ) (2 * m))
  have hV : V ^ 2 ≤ 4 * (d : ℤ) ^ (2 * m) := qTrace_powPhi_sq_le s (d : ℤ) (2 * m) hD
  have hpow : (d : ℤ) ^ (2 * m) = ((d : ℤ) ^ m) ^ 2 := by
    rw [mul_comm, pow_mul]
  have hVsq : V ^ 2 ≤ (2 * (d : ℤ) ^ m) ^ 2 := by
    rw [hpow] at hV
    nlinarith
  have hdm_nonneg : (0 : ℤ) ≤ (d : ℤ) ^ m := by positivity
  have hVge : -(2 * (d : ℤ) ^ m) ≤ V := by nlinarith
  have hbound : (d : ℤ) ^ (2 * m) - V + 1 ≤ ((d : ℤ) ^ m + 1) ^ 2 := by
    rw [hpow]
    nlinarith
  omega

/-! ### Section 4: Quotient-Walk Net-Work Penalty & 2D GLV-MITM `Ω(√r)` Barrier -/

/-- Quotient-walk net-work penalty:
    if a size-`k` orbit walk requires `T` steps with `k * T^2 ≥ r` and each step spends
    `≥ k * c` operations canonicalizing the orbit (`c ≥ 1`), then total work `W ≥ k * c * T`
    satisfies `W^2 ≥ r * k * c^2`, strictly worse than plain `r` for all `k ≥ 2`. -/
theorem quotient_walk_work_penalty (r k c T W : ℕ)
    (hsteps : r ≤ k * T ^ 2) (hwork : k * c * T ≤ W) :
    r * k * c ^ 2 ≤ W ^ 2 := by
  have h1 : (k * c * T) ^ 2 ≤ W ^ 2 := Nat.pow_le_pow_left hwork 2
  have h2 : r * k * c ^ 2 ≤ (k * T ^ 2) * k * c ^ 2 := by
    have hmul := Nat.mul_le_mul_right (k * c ^ 2) hsteps
    linarith [show r * (k * c ^ 2) = r * k * c ^ 2 by ring,
              show k * T ^ 2 * (k * c ^ 2) = k * T ^ 2 * k * c ^ 2 by ring]
  have h3 : (k * T ^ 2) * k * c ^ 2 = (k * c * T) ^ 2 := by ring
  omega

/-- Plain 2D GLV-MITM barrier: covering `r ≤ 4 * m * k` scalars obeys `r ≤ (m + k)^2`. -/
theorem glv_2d_mitm_barrier (r m k : ℕ) (hcov : r ≤ 4 * m * k) :
    r ≤ (m + k) ^ 2 := by
  have h : 4 * (m * k) ≤ (m + k) ^ 2 := by
    zify
    nlinarith [sq_nonneg ((m : ℤ) - (k : ℤ))]
  linarith

/-- `G_2`-negation 2D GLV-MITM barrier: covering `r ≤ 8 * m * k` scalars obeys `r ≤ 2 * (m + k)^2`. -/
theorem glv_2d_g2_mitm_barrier (r m k : ℕ) (hcov : r ≤ 8 * m * k) :
    r ≤ 2 * (m + k) ^ 2 := by
  have h : 4 * (m * k) ≤ (m + k) ^ 2 := by
    zify
    nlinarith [sq_nonneg ((m : ℤ) - (k : ℤ))]
  linarith

/-- Exact lattice-box cardinality `# ([-B, B]^2 ∩ ℤ^2) = (2B + 1)^2`. -/
theorem glv_lattice_box_card (B : ℕ) :
    ((Finset.Icc (-(B : ℤ)) (B : ℤ)) ×ˢ (Finset.Icc (-(B : ℤ)) (B : ℤ))).card =
      (2 * B + 1) ^ 2 := by
  rw [Finset.card_product, Int.card_Icc]
  have h : ((B : ℤ) + 1 - -(B : ℤ)).toNat = 2 * B + 1 := by omega
  rw [h, sq]

end EndoDiscriminantBarrier
