import Mathlib

/-!
# T-1235 (R19.1): Eisenstein `ℤ[ω]` Split-Prime Endomorphisms, Adaptive Unit-Group GGM Barrier,
and Descending-Volcano Automorphism Collapse

Standalone Lean 4 + Mathlib formalization (zero `sorry`, standard axioms only):

1. **Eisenstein Ring & Split Primes:** `EisensteinInt` (`a + b*ω`, `ω^2 + ω + 1 = 0`),
   norm `N(a, b) = a^2 - a*b + b^2`, norm multiplicativity, exact classification of the 6 units
   `{z | z.norm = 1}`, explicit split-prime factorizations for `ℓ ∈ {7, 13, 19}` (and general
   family `k^2 + k + 1`), and exact unit-group collapse to `{±1}` (size 2) in every non-maximal
   suborder `𝒪_ℓ = ℤ + ℓ·ℤ[ω]` for `ℓ ≥ 2`.
2. **Adaptive `ℤ[ω]`-Endomorphism-Oracle GGM Barrier:** Over prime `ZMod r` with `λ^2 + λ + 1 = 0`,
   the eigenvalue map `evalEigen λ : EisensteinInt → ZMod r` is a multiplicative homomorphism, and
   adjoining arbitrary known-eigenvalue `ℤ[ω]` endomorphism gates preserves affine-form closure.
   Strong induction on the truncated `μ_6`-orbit equality transcript proves that any adaptive
   generic-group algorithm solves at most `6 * C(T + 2, 2) + 1` secrets, hence
   `Pr[solve] ≤ (6 * C(T + 2, 2) + 1) / r`.
3. **Descending-Volcano Penalty (`k = 6 → k = 2`):** Proves the exact `3×` collision-probability
   loss at fixed budget `T` and exact `√3×` query-count penalty on both the sharp Las Vegas
   leading constant `2√2 / (3√k)` and the Pollard rho leading constant `√(π / (2k))`.

This is strictly a complexity-barrier formalization; no `o(√r)` algorithm is claimed.
-/

open Finset

namespace EisensteinEndoBarrier

/-! ## Section 1: Eisenstein Integers, Norm Multiplicativity, Units, Split Primes, and Suborders -/

/-- Element `a + b * ω` of `ℤ[ω]` where `ω^2 + ω + 1 = 0`. -/
@[ext]
structure EisensteinInt where
  a : ℤ
  b : ℤ
  deriving DecidableEq

namespace EisensteinInt

/-- Multiplication in `ℤ[ω]` using `ω^2 = -1 - ω`. -/
def mul (x y : EisensteinInt) : EisensteinInt :=
  ⟨x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a - x.b * y.b⟩

/-- Complex / Galois conjugation `a + b*ω ↦ (a - b) - b*ω`. -/
def conj (x : EisensteinInt) : EisensteinInt :=
  ⟨x.a - x.b, -x.b⟩

/-- Integer norm `N(a + b*ω) = a^2 - a*b + b^2`. -/
def norm (x : EisensteinInt) : ℤ :=
  x.a ^ 2 - x.a * x.b + x.b ^ 2

/-- Real embedding of `k ∈ ℤ` into `ℤ[ω]`. -/
def ofInt (k : ℤ) : EisensteinInt := ⟨k, 0⟩

/-- `x * conj x = N(x)` in `ℤ[ω]`. -/
theorem mul_conj (x : EisensteinInt) : mul x (conj x) = ofInt (norm x) := by
  ext <;> dsimp [mul, conj, norm, ofInt] <;> ring

/-- Exact norm multiplicativity `N(x * y) = N(x) * N(y)`. -/
theorem norm_mul (x y : EisensteinInt) : norm (mul x y) = norm x * norm y := by
  dsimp [norm, mul]
  ring

/-- Non-negativity of the Eisenstein norm (`4 * N(a, b) = (2a - b)^2 + 3b^2 ≥ 0`). -/
theorem norm_nonneg (x : EisensteinInt) : 0 ≤ norm x := by
  dsimp [norm]
  have h : 4 * (x.a ^ 2 - x.a * x.b + x.b ^ 2) = (2 * x.a - x.b) ^ 2 + 3 * x.b ^ 2 := by ring
  nlinarith [sq_nonneg (2 * x.a - x.b), sq_nonneg x.b]

/-- The six units `{±1, ±ω, ±ω^2}` of `ℤ[ω]`. -/
def sixUnits : Finset EisensteinInt :=
  {⟨1, 0⟩, ⟨-1, 0⟩, ⟨0, 1⟩, ⟨0, -1⟩, ⟨-1, -1⟩, ⟨1, 1⟩}

/-- Cardinality of the Eisenstein unit group is exactly 6. -/
theorem sixUnits_card : sixUnits.card = 6 := by decide

/-- Exact classification of Eisenstein units: `N(z) = 1 ↔ z ∈ sixUnits`. -/
theorem norm_eq_one_iff (z : EisensteinInt) : norm z = 1 ↔ z ∈ sixUnits := by
  constructor
  · intro h
    have h4 : (2 * z.a - z.b) ^ 2 + 3 * z.b ^ 2 = 4 := by
      dsimp [norm] at h
      linarith
    have hb2 : z.b ^ 2 ≤ 1 := by nlinarith [sq_nonneg (2 * z.a - z.b)]
    have hb_lo : -1 ≤ z.b := by nlinarith
    have hb_hi : z.b ≤ 1 := by nlinarith
    have hb_cases : z.b = -1 ∨ z.b = 0 ∨ z.b = 1 := by omega
    rcases hb_cases with hb | hb | hb
    · have ha : (2 * z.a + 1) ^ 2 = 1 := by rw [hb] at h4; linarith
      have ha_lo : -1 ≤ z.a := by nlinarith
      have ha_hi : z.a ≤ 0 := by nlinarith
      have ha_cases : z.a = 0 ∨ z.a = -1 := by omega
      rcases ha_cases with ha0 | ha1
      · have hz : z = ⟨0, -1⟩ := by ext <;> assumption
        rw [hz]; decide
      · have hz : z = ⟨-1, -1⟩ := by ext <;> assumption
        rw [hz]; decide
    · have ha : z.a ^ 2 = 1 := by rw [hb] at h4; linarith
      have ha_lo : -1 ≤ z.a := by nlinarith
      have ha_hi : z.a ≤ 1 := by nlinarith
      have ha_ne0 : z.a ≠ 0 := by intro h0; rw [h0] at ha; norm_num at ha
      have ha_cases : z.a = 1 ∨ z.a = -1 := by omega
      rcases ha_cases with ha0 | ha1
      · have hz : z = ⟨1, 0⟩ := by ext <;> assumption
        rw [hz]; decide
      · have hz : z = ⟨-1, 0⟩ := by ext <;> assumption
        rw [hz]; decide
    · have ha : (2 * z.a - 1) ^ 2 = 1 := by rw [hb] at h4; linarith
      have ha_lo : 0 ≤ z.a := by nlinarith
      have ha_hi : z.a ≤ 1 := by nlinarith
      have ha_cases : z.a = 0 ∨ z.a = 1 := by omega
      rcases ha_cases with ha0 | ha1
      · have hz : z = ⟨0, 1⟩ := by ext <;> assumption
        rw [hz]; decide
      · have hz : z = ⟨1, 1⟩ := by ext <;> assumption
        rw [hz]; decide
  · intro h
    simp only [sixUnits, Finset.mem_insert, Finset.mem_singleton] at h
    rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

/-- General Eisenstein split-prime factorization family:
    `(k + 1 + ω) * (k - ω) = k^2 + k + 1` with norm `k^2 + k + 1`. -/
theorem split_family (k : ℤ) :
    mul ⟨k + 1, 1⟩ ⟨k, -1⟩ = ofInt (k ^ 2 + k + 1) ∧
    norm ⟨k + 1, 1⟩ = k ^ 2 + k + 1 ∧
    norm ⟨k, -1⟩ = k ^ 2 + k + 1 := by
  refine ⟨?_, ?_, ?_⟩
  · ext <;> dsimp [mul, ofInt] <;> ring
  · dsimp [norm]; ring
  · dsimp [norm]; ring

/-- Explicit split-prime factorizations for `ℓ ∈ {7, 13, 19}` in `ℤ[ω]`. -/
theorem split_primes_7_13_19 :
    (mul ⟨3, 1⟩ ⟨2, -1⟩ = ofInt 7 ∧ norm ⟨3, 1⟩ = 7 ∧ norm ⟨2, -1⟩ = 7) ∧
    (mul ⟨4, 1⟩ ⟨3, -1⟩ = ofInt 13 ∧ norm ⟨4, 1⟩ = 13 ∧ norm ⟨3, -1⟩ = 13) ∧
    (mul ⟨5, 2⟩ ⟨3, -2⟩ = ofInt 19 ∧ norm ⟨5, 2⟩ = 19 ∧ norm ⟨3, -2⟩ = 19) := by
  refine ⟨?_, ?_, ?_⟩ <;> decide

/-- The two units `{1, -1}` of every non-maximal suborder `𝒪_ℓ = ℤ + ℓ·ℤ[ω]` (`ℓ ≥ 2`). -/
def twoUnits : Finset EisensteinInt := {⟨1, 0⟩, ⟨-1, 0⟩}

theorem twoUnits_card : twoUnits.card = 2 := by decide

/-- **Descending-Volcano Unit Collapse:** For every integer conductor `ℓ ≥ 2`, the suborder
    `𝒪_ℓ = ℤ + ℓ·ℤ[ω]` (`ℓ ∣ z.b`) has unit group strictly `{1, -1}` of size 2 (down from 6). -/
theorem nonMaximal_unit_iff (ℓ : ℤ) (hℓ : 2 ≤ ℓ) (z : EisensteinInt) (hsub : ℓ ∣ z.b) :
    norm z = 1 ↔ z ∈ twoUnits := by
  constructor
  · intro h
    rcases hsub with ⟨m, hm⟩
    have h4 : (2 * z.a - z.b) ^ 2 + 3 * z.b ^ 2 = 4 := by
      dsimp [norm] at h; linarith
    have hm0 : m = 0 := by
      have hℓ2 : 4 ≤ ℓ ^ 2 := by nlinarith
      have hzb2 : 4 * m ^ 2 ≤ z.b ^ 2 := by rw [hm]; nlinarith [sq_nonneg m]
      have h12 : 12 * m ^ 2 ≤ 4 := by nlinarith [sq_nonneg (2 * z.a - z.b)]
      nlinarith
    have hb0 : z.b = 0 := by rw [hm, hm0]; ring
    have ha2 : z.a ^ 2 = 1 := by rw [hb0] at h4; linarith
    have ha_lo : -1 ≤ z.a := by nlinarith
    have ha_hi : z.a ≤ 1 := by nlinarith
    have ha_ne0 : z.a ≠ 0 := by intro h0; rw [h0] at ha2; norm_num at ha2
    have ha_cases : z.a = 1 ∨ z.a = -1 := by omega
    rcases ha_cases with ha1 | ham1
    · have hz : z = ⟨1, 0⟩ := by ext <;> assumption
      rw [hz]; decide
    · have hz : z = ⟨-1, 0⟩ := by ext <;> assumption
      rw [hz]; decide
  · intro h
    simp only [twoUnits, Finset.mem_insert, Finset.mem_singleton] at h
    rcases h with rfl | rfl <;> decide

end EisensteinInt

/-! ## Section 2: Adaptive `ℤ[ω]`-Endomorphism-Oracle GGM Barrier over Prime `ZMod r` -/

section EndoGGM

variable {r : ℕ} [hr : Fact r.Prime]

private instance : NeZero r := ⟨hr.out.ne_zero⟩

/-- Eigenvalue ring map `ℤ[ω] → ZMod r` sending `a + b*ω ↦ a + b*λ` where `λ^2 + λ + 1 = 0`. -/
def evalEigen (lam : ZMod r) (z : EisensteinInt) : ZMod r :=
  (z.a : ZMod r) + (z.b : ZMod r) * lam

/-- `evalEigen lam` is multiplicative when `lam^2 + lam + 1 = 0`. -/
theorem evalEigen_mul (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (x y : EisensteinInt) :
    evalEigen lam (EisensteinInt.mul x y) = evalEigen lam x * evalEigen lam y := by
  unfold evalEigen EisensteinInt.mul
  push_cast
  have hsq : lam ^ 2 = -1 - lam := by linear_combination hlam
  calc ((x.a : ZMod r) * (y.a : ZMod r) - (x.b : ZMod r) * (y.b : ZMod r)) +
        ((x.a : ZMod r) * (y.b : ZMod r) + (x.b : ZMod r) * (y.a : ZMod r) -
          (x.b : ZMod r) * (y.b : ZMod r)) * lam
      = (x.a : ZMod r) * (y.a : ZMod r) +
        ((x.a : ZMod r) * (y.b : ZMod r) + (x.b : ZMod r) * (y.a : ZMod r)) * lam +
        (x.b : ZMod r) * (y.b : ZMod r) * (-1 - lam) := by ring
    _ = (x.a : ZMod r) * (y.a : ZMod r) +
        ((x.a : ZMod r) * (y.b : ZMod r) + (x.b : ZMod r) * (y.a : ZMod r)) * lam +
        (x.b : ZMod r) * (y.b : ZMod r) * lam ^ 2 := by rw [← hsq]
    _ = ((x.a : ZMod r) + (x.b : ZMod r) * lam) * ((y.a : ZMod r) + (y.b : ZMod r) * lam) := by ring

/-- Evaluation of an affine form `(a, b)` at secret `n ∈ ZMod r`: `a + b * n`. -/
def ev (f : ZMod r × ZMod r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

/-- Applying an Eisenstein endomorphism `z ∈ ℤ[ω]` (with eigenvalue `evalEigen lam z`) to a
    held affine form `f` yields another affine form `applyEndo lam z f`. -/
def applyEndo (lam : ZMod r) (z : EisensteinInt) (f : ZMod r × ZMod r) : ZMod r × ZMod r :=
  (evalEigen lam z * f.1, evalEigen lam z * f.2)

/-- **Affine-Form Closure under Arbitrary `ℤ[ω]` Endomorphism Gates:**
    Evaluating `applyEndo lam z f` at `n` equals `(evalEigen lam z) * ev f n`. -/
theorem applyEndo_eval (lam : ZMod r) (z : EisensteinInt) (f : ZMod r × ZMod r) (n : ZMod r) :
    ev (applyEndo lam z f) n = evalEigen lam z * ev f n := by
  unfold ev applyEndo
  ring

/-- **Split-Prime Composition Identity:** Applying `π_7` then `π̄_7` multiplies by `7` in `ZMod r`. -/
theorem applyEndo_split7 (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (f : ZMod r × ZMod r) (n : ZMod r) :
    ev (applyEndo lam ⟨2, -1⟩ (applyEndo lam ⟨3, 1⟩ f)) n = 7 * ev f n := by
  rw [applyEndo_eval, applyEndo_eval, ← mul_assoc, ← evalEigen_mul lam hlam]
  have h7 : EisensteinInt.mul ⟨2, -1⟩ ⟨3, 1⟩ = EisensteinInt.ofInt 7 := by decide
  rw [h7]
  unfold evalEigen EisensteinInt.ofInt
  simp

/-- The unit-group scalar set `U6 lam = {±1, ±lam, ±lam^2} ⊆ ZMod r` (image of `sixUnits`). -/
def U6 (lam : ZMod r) : Finset (ZMod r) :=
  {1, -1, lam, -lam, lam ^ 2, -lam ^ 2}

theorem U6_card_le_six (lam : ZMod r) : (U6 lam).card ≤ 6 := by
  unfold U6
  calc ({1, -1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card
      ≤ ({-1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card + 1 := Finset.card_insert_le _ _
    _ ≤ ({lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card + 1 + 1 := by
        gcongr; exact Finset.card_insert_le _ _
    _ ≤ ({-lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card + 1 + 1 + 1 := by
        gcongr; exact Finset.card_insert_le _ _
    _ ≤ ({lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card + 1 + 1 + 1 + 1 := by
        gcongr; exact Finset.card_insert_le _ _
    _ ≤ ({-lam ^ 2} : Finset (ZMod r)).card + 1 + 1 + 1 + 1 + 1 := by
        gcongr; exact Finset.card_insert_le _ _
    _ = 6 := by simp

/-- Two distinct affine forms over prime `ZMod r` agree on at most 1 secret. -/
lemma agree_card_le_one (f g : ZMod r × ZMod r) (hne : f ≠ g) :
    (Finset.univ.filter fun n : ZMod r => ev f n = ev g n).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n1 h1 n2 h2
  rw [Finset.mem_filter] at h1 h2
  have e1 : f.1 + f.2 * n1 = g.1 + g.2 * n1 := h1.2
  have e2 : f.1 + f.2 * n2 = g.1 + g.2 * n2 := h2.2
  by_cases hb : f.2 = g.2
  · exfalso
    apply hne
    exact Prod.ext (add_right_cancel (hb ▸ e1)) hb
  · have hb' : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have hmul : (f.2 - g.2) * n1 = (f.2 - g.2) * n2 := by linear_combination e1 - e2
    exact mul_left_cancel₀ hb' hmul

open scoped Classical in
/-- Secrets where two of the first `m` forms collide modulo an orbit multiplier set `U`. -/
def collSetOrb (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter fun n => ∃ i < m, ∃ j < i, ∃ u ∈ U, ev (f i) n = u * ev (f j) n

/-- Orbit collision counting bound: at most `|U| * C(m, 2)` secrets collide among `m`
    orbit-distinct affine forms. -/
theorem collSetOrb_card_le (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, ∀ u ∈ U, f i ≠ (u * (f j).1, u * (f j).2)) :
    (collSetOrb U m f).card ≤ U.card * m.choose 2 := by
  classical
  have hkey : ∀ (g : ZMod r × ZMod r) (u n : ZMod r), ev (u * g.1, u * g.2) n = u * ev g n := by
    intro g u n; unfold ev; ring
  have hsub : collSetOrb U m f ⊆ (Finset.range m).biUnion fun i =>
      (Finset.range i).biUnion fun j =>
      U.biUnion fun u =>
      Finset.univ.filter fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n := by
    intro n hn
    unfold collSetOrb at hn
    rw [Finset.mem_filter] at hn
    rcases hn.2 with ⟨i, hi, j, hj, u, hu, he⟩
    simp only [Finset.mem_biUnion, Finset.mem_range, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨i, hi, j, hj, u, hu, by rw [hkey]; exact he⟩
  calc (collSetOrb U m f).card
      ≤ ((Finset.range m).biUnion fun i => (Finset.range i).biUnion fun j =>
          U.biUnion fun u => Finset.univ.filter fun n : ZMod r =>
            ev (f i) n = ev (u * (f j).1, u * (f j).2) n).card := Finset.card_le_card hsub
    _ ≤ ∑ i ∈ Finset.range m, ((Finset.range i).biUnion fun j =>
          U.biUnion fun u => Finset.univ.filter fun n : ZMod r =>
            ev (f i) n = ev (u * (f j).1, u * (f j).2) n).card := Finset.card_biUnion_le
    _ ≤ ∑ i ∈ Finset.range m, i * U.card := by
        refine Finset.sum_le_sum fun i hi => ?_
        rw [Finset.mem_range] at hi
        calc ((Finset.range i).biUnion fun j => U.biUnion fun u => Finset.univ.filter fun n : ZMod r =>
                ev (f i) n = ev (u * (f j).1, u * (f j).2) n).card
            ≤ ∑ j ∈ Finset.range i, (U.biUnion fun u => Finset.univ.filter fun n : ZMod r =>
                ev (f i) n = ev (u * (f j).1, u * (f j).2) n).card := Finset.card_biUnion_le
          _ ≤ ∑ j ∈ Finset.range i, U.card := by
              refine Finset.sum_le_sum fun j hj => ?_
              rw [Finset.mem_range] at hj
              calc (U.biUnion fun u => Finset.univ.filter fun n : ZMod r =>
                      ev (f i) n = ev (u * (f j).1, u * (f j).2) n).card
                  ≤ ∑ u ∈ U, (Finset.univ.filter fun n : ZMod r =>
                      ev (f i) n = ev (u * (f j).1, u * (f j).2) n).card := Finset.card_biUnion_le
                _ ≤ ∑ _u ∈ U, 1 := Finset.sum_le_sum fun u hu => agree_card_le_one _ _ (hd i hi j hj u hu)
                _ = U.card := by simp
          _ = i * U.card := by simp
    _ = U.card * m.choose 2 := by
        rw [← Finset.sum_mul, Finset.sum_range_id, Nat.choose_two_right, mul_comm]

open scoped Classical in
/-- Full `U`-orbit equality transcript on `m` held forms. -/
def patternOrb (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r) (n : ZMod r) :
    ℕ → ℕ → Bool :=
  fun i j => decide (i < m ∧ j < i ∧ ∃ u ∈ U, ev (f i) n = u * ev (f j) n)

/-- Truncated transcript available before step `t`. -/
def truncPat (t : ℕ) (p : ℕ → ℕ → Bool) : ℕ → ℕ → Bool :=
  fun i j => if i < t then p i j else false

/-- **Adaptive `U`-Orbit GGM Barrier (covers arbitrary adaptive group + `ℤ[ω]` endomorphism gates):**
    Any deterministic adaptive algorithm making `T` additional queries (`m = T + 2` held affine
    forms, where each step may apply arbitrary linear combinations or `ℤ[ω]` endomorphisms
    `applyEndo lam z`) whose reference all-false run produces `U`-orbit-distinct forms solves at
    most `|U| * C(m, 2) + 1` secrets. -/
theorem adaptive_orbit_solved_card_le (U : Finset (ZMod r)) (m : ℕ)
    (form : ℕ → (ℕ → ℕ → Bool) → ZMod r × ZMod r)
    (guess : (ℕ → ℕ → Bool) → ZMod r)
    (run : ZMod r → ℕ → ZMod r × ZMod r)
    (hrun : ∀ n t, run n t = form t (truncPat t (patternOrb U m (run n) n)))
    (hd : ∀ i < m, ∀ j < i, ∀ u ∈ U,
      form i (fun _ _ => false) ≠ (u * (form j (fun _ _ => false)).1, u * (form j (fun _ _ => false)).2)) :
    (Finset.univ.filter fun n : ZMod r => guess (patternOrb U m (run n) n) = n).card ≤
      U.card * m.choose 2 + 1 := by
  classical
  set ref : ℕ → ZMod r × ZMod r := fun t => form t (fun _ _ => false)
  have hclaimA : ∀ n, n ∉ collSetOrb U m ref → ∀ t, t < m → run n t = ref t := by
    intro n hn t
    induction t using Nat.strong_induction_on with
    | _ t ih =>
      intro ht
      rw [hrun n t]
      have htr : truncPat t (patternOrb U m (run n) n) = fun _ _ => false := by
        funext i j
        unfold truncPat patternOrb
        by_cases hi : i < t
        · simp only [hi, ite_true, decide_eq_false_iff_not]
          rintro ⟨hi', hj, u, hu, he⟩
          have e1 : run n i = ref i := ih i hi (by omega)
          have e2 : run n j = ref j := ih j (by omega) (by omega)
          rw [e1, e2] at he
          apply hn
          unfold collSetOrb
          rw [Finset.mem_filter]
          exact ⟨Finset.mem_univ _, i, hi', j, hj, u, hu, he⟩
        · simp [hi]
      rw [htr]
  have hclaimB : ∀ n, n ∉ collSetOrb U m ref → patternOrb U m (run n) n = fun _ _ => false := by
    intro n hn
    funext i j
    unfold patternOrb
    simp only [decide_eq_false_iff_not]
    rintro ⟨hi, hj, u, hu, he⟩
    have e1 : run n i = ref i := hclaimA n hn i hi
    have e2 : run n j = ref j := hclaimA n hn j (by omega)
    rw [e1, e2] at he
    apply hn
    unfold collSetOrb
    rw [Finset.mem_filter]
    exact ⟨Finset.mem_univ _, i, hi, j, hj, u, hu, he⟩
  have hsub : (Finset.univ.filter fun n : ZMod r => guess (patternOrb U m (run n) n) = n) ⊆
      collSetOrb U m ref ∪ {guess (fun _ _ => false)} := by
    intro n hn
    rw [Finset.mem_filter] at hn
    by_cases hc : n ∈ collSetOrb U m ref
    · exact Finset.mem_union_left _ hc
    · apply Finset.mem_union_right
      rw [hclaimB n hc] at hn
      rw [Finset.mem_singleton]
      exact hn.2.symm
  have hcoll := collSetOrb_card_le U m ref hd
  calc (Finset.univ.filter fun n : ZMod r => guess (patternOrb U m (run n) n) = n).card
      ≤ (collSetOrb U m ref ∪ {guess (fun _ _ => false)}).card := Finset.card_le_card hsub
    _ ≤ (collSetOrb U m ref).card + ({guess (fun _ _ => false)} : Finset (ZMod r)).card :=
        Finset.card_union_le _ _
    _ ≤ U.card * m.choose 2 + 1 := by simp only [Finset.card_singleton]; omega

/-- **Main Adaptive `ℤ[ω]`-Endomorphism GGM Barrier (`k = 6` cap):**
    Even with arbitrary known-eigenvalue `ℤ[ω]` endomorphism gates (including `π_7, π_13, π_19, ...`),
    an adaptive GGM adversary making `T` queries under `μ_6`-orbit equality succeeds with probability
    at most `(6 * C(T + 2, 2) + 1) / r`. -/
theorem adaptive_endo_mu6_prob_le (lam : ZMod r) (T : ℕ)
    (form : ℕ → (ℕ → ℕ → Bool) → ZMod r × ZMod r)
    (guess : (ℕ → ℕ → Bool) → ZMod r)
    (run : ZMod r → ℕ → ZMod r × ZMod r)
    (hrun : ∀ n t, run n t = form t (truncPat t (patternOrb (U6 lam) (T + 2) (run n) n)))
    (hd : ∀ i < T + 2, ∀ j < i, ∀ u ∈ U6 lam,
      form i (fun _ _ => false) ≠
        (u * (form j (fun _ _ => false)).1, u * (form j (fun _ _ => false)).2)) :
    (((Finset.univ.filter fun n : ZMod r =>
        guess (patternOrb (U6 lam) (T + 2) (run n) n) = n).card : ℝ) / (r : ℝ)) ≤
      ((6 * (T + 2).choose 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr.out.pos
  rw [div_le_div_iff_of_pos_right hr_pos]
  have h1 := adaptive_orbit_solved_card_le (U6 lam) (T + 2) form guess run hrun hd
  have h2 : (U6 lam).card * (T + 2).choose 2 + 1 ≤ 6 * (T + 2).choose 2 + 1 := by
    have h6 := U6_card_le_six lam
    nlinarith
  exact_mod_cast le_trans h1 h2

/-- **Non-Maximal Volcano Floor GGM Barrier (`k = 2`):**
    On a descending `ℓ`-isogenous curve `E'` with `End(E') = 𝒪_ℓ` (`|𝒪_ℓˣ| = 2`, `U = {1, -1}`),
    the adaptive negation-orbit success probability is capped at `(2 * C(T + 2, 2) + 1) / r`. -/
theorem adaptive_floor_neg_prob_le (T : ℕ)
    (form : ℕ → (ℕ → ℕ → Bool) → ZMod r × ZMod r)
    (guess : (ℕ → ℕ → Bool) → ZMod r)
    (run : ZMod r → ℕ → ZMod r × ZMod r)
    (hrun : ∀ n t, run n t = form t (truncPat t (patternOrb ({1, -1} : Finset (ZMod r)) (T + 2) (run n) n)))
    (hd : ∀ i < T + 2, ∀ j < i, ∀ u ∈ ({1, -1} : Finset (ZMod r)),
      form i (fun _ _ => false) ≠
        (u * (form j (fun _ _ => false)).1, u * (form j (fun _ _ => false)).2)) :
    (((Finset.univ.filter fun n : ZMod r =>
        guess (patternOrb ({1, -1} : Finset (ZMod r)) (T + 2) (run n) n) = n).card : ℝ) / (r : ℝ)) ≤
      ((2 * (T + 2).choose 2 + 1 : ℕ) : ℝ) / (r : ℝ) := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := Nat.cast_pos.mpr hr.out.pos
  rw [div_le_div_iff_of_pos_right hr_pos]
  have h1 := adaptive_orbit_solved_card_le ({1, -1} : Finset (ZMod r)) (T + 2) form guess run hrun hd
  have hcard : ({1, -1} : Finset (ZMod r)).card ≤ 2 := by
    calc ({1, -1} : Finset (ZMod r)).card ≤ ({-1} : Finset (ZMod r)).card + 1 := Finset.card_insert_le _ _
      _ = 2 := by simp
  have h2 : ({1, -1} : Finset (ZMod r)).card * (T + 2).choose 2 + 1 ≤ 2 * (T + 2).choose 2 + 1 := by
    nlinarith
  exact_mod_cast le_trans h1 h2

end EndoGGM

/-! ## Section 3: Exact `√3×` Descending-Volcano Penalty (`k = 6` Surface vs `k = 2` Floor) -/

/-- Sharp Las Vegas generic-group leading constant `2 * √2 / (3 * √k)` for orbit size `k`. -/
noncomputable def lvLeadConst (k : ℕ) : ℝ :=
  2 * Real.sqrt 2 / (3 * Real.sqrt (k : ℝ))

/-- Pollard rho heuristic leading constant `√(π / (2k))` for orbit size `k`. -/
noncomputable def rhoLeadConst (k : ℕ) : ℝ :=
  Real.sqrt (Real.pi / (2 * (k : ℝ)))

/-- **Exact `√3×` Descending-Volcano Las Vegas Penalty:**
    Descending from `j = 0` (`k = 6`) to a non-maximal order `𝒪_ℓ` (`k = 2`) multiplies the
    sharp Las Vegas lower-bound leading constant by exactly `√3`. -/
theorem volcano_las_vegas_sqrt3 : lvLeadConst 2 = Real.sqrt 3 * lvLeadConst 6 := by
  unfold lvLeadConst
  have h6 : Real.sqrt ((6 : ℕ) : ℝ) = Real.sqrt 3 * Real.sqrt 2 := by
    rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 3)]
    norm_num
  have h2 : Real.sqrt ((2 : ℕ) : ℝ) = Real.sqrt 2 := by norm_num
  have h2ne : Real.sqrt 2 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  have h3ne : Real.sqrt 3 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by norm_num))
  rw [h6, h2]
  field_simp [h2ne, h3ne]

/-- **Exact `√3×` Descending-Volcano Pollard Rho Penalty:**
    `√(π / 4) = √3 * √(π / 12)`. -/
theorem volcano_rho_sqrt3 : rhoLeadConst 2 = Real.sqrt 3 * rhoLeadConst 6 := by
  unfold rhoLeadConst
  have hpi : 0 ≤ Real.pi := le_of_lt Real.pi_pos
  rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 3)]
  congr 1
  push_cast
  ring

/-- **Exact `3×` Fixed-Budget Collision Ratio:**
    At any query budget `T`, the collision-pair term drops by an exact factor of `3` when
    descending from `k = 6` to `k = 2`. -/
theorem volcano_collision_ratio (T r : ℕ) (hr : 0 < r) :
    ((6 * (T + 2).choose 2 : ℕ) : ℝ) / (r : ℝ) =
      3 * (((2 * (T + 2).choose 2 : ℕ) : ℝ) / (r : ℝ)) := by
  have hr_ne : (r : ℝ) ≠ 0 := ne_of_gt (Nat.cast_pos.mpr hr)
  push_cast
  field_simp [hr_ne]
  ring

end EisensteinEndoBarrier
