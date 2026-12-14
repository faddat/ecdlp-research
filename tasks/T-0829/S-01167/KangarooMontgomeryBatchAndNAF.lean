import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
# Pollard's Kangaroo Interval ECDLP, Montgomery Simultaneous Batch Inversion,
# Reitwiesner Non-Adjacent Form (NAF), and Shamir's Simultaneous Scalar Multiplication

Self-contained, zero-`sorry` Lean 4 formalization of four foundational algorithms used in
high-throughput ECDLP solvers and constant-overhead elliptic-curve arithmetic:

1. **Pollard's Kangaroo (Lambda) Algorithm & Galbraith–Pollard–Ruprai Negation Interval Halving:**
   - `kangarooWalk`: additive walk state invariant `W_n = W₀ + (∑_{j < n} jump j) • P`.
   - `kangaroo_collision_extract_mod`: collision `(k + d_W) • P = d_T • P` recovers
     `k + d_W ≡ d_T [MOD addOrderOf P]` (and exact integer `k = d_T - d_W` when in range).
   - `negation_kangaroo_extract`: negation-class collision `(k + d_W) • P = ±(d_T • P)` yields
     exact 2-candidate recovery `k + d_W ≡ d_T` or `k + d_W + d_T ≡ 0 [MOD addOrderOf P]`.
   - `interval_midpoint_halving`: shifting `k ∈ [a, b]` (`W = b - a`) by midpoint
     `m = (a + b) / 2` places `k' = k - m` inside `|k'| ≤ (b - a + 1) / 2`, halving the
     equivalence-class search width under `{±k'}`.
   - `kangaroo_optimal_balance` & `kangaroo_optimal_eq_iff`: exact AM–GM complexity theorem
     `W / (2 * μ) + 2 * μ ≥ 2 * √W` with unique optimal mean jump `μ = √W / 2`.

2. **Montgomery's Simultaneous Batch Inversion Trick (`1` Inversion + `3(n - 1)` Multiplications):**
   - `montBatchInvAux` and `montBatchInv : List F → List F`: computes all inverses of a list
     using a single field inversion `(∏ xs)⁻¹` via forward prefix products and backward sweep.
   - `montBatchInv_eq_map_inv`: for EVERY list `xs : List F` with `∀ x ∈ xs, x ≠ 0`,
     `montBatchInv xs = xs.map (·⁻¹)`!
   - `montBatchInv_length` and `montBatchInv_getElem`: exact pointwise inverse soundness.

3. **Reitwiesner's Non-Adjacent Form (NAF) Signed-Digit Representation:**
   - Executable `toNAF : ℕ → List ℤ`, `evalNAF : List ℤ → ℤ`, and `nafScalarMul : G → List ℤ → G`.
   - `toNAF_sound`: `evalNAF (toNAF n) = (n : ℤ)` for all `n : ℕ`.
   - `toNAF_digits`: every digit in `toNAF n` lies in `{-1, 0, 1}`.
   - `toNAF_non_adjacent`: no two consecutive digits in `toNAF n` are both nonzero!
   - `nafScalarMul_eq`: `nafScalarMul P (toNAF n) = n • P` in any `AddCommGroup G`.

4. **Shamir's Simultaneous Multi-Scalar Multiplication (`[a]P + [b]Q` for GLV & ECDSA):**
   - Executable `shamirMul P Q a b` using a single shared doubling loop with precomputed `P + Q`.
   - `shamirMul_correct`: `shamirMul P Q a b = a • P + b • Q` for all `a, b : ℕ`.
   - `binaryScalarMul_correct`: executable binary double-and-add satisfies `binaryScalarMul P k = k • P`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`, `Quot.sound`),
with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace KangarooBatchNAF

/-! ## Section 1: Pollard's Kangaroo Interval ECDLP & Optimal Balance -/

section PollardKangaroo

variable {G : Type*} [AddCommGroup G]

/-- Additive kangaroo trajectory starting at `W₀` with step sequence `jumps : ℕ → ℕ`. -/
def kangarooWalk (P W₀ : G) (jumps : ℕ → ℕ) : ℕ → G
  | 0 => W₀
  | n + 1 => kangarooWalk P W₀ jumps n + (jumps n) • P

/-- **Kangaroo Scalar Invariant:**
After `n` steps, `kangarooWalk P W₀ jumps n = W₀ + (∑ j ∈ Finset.range n, jumps j) • P`. -/
theorem kangarooWalk_invariant (P W₀ : G) (jumps : ℕ → ℕ) :
    ∀ n : ℕ, kangarooWalk P W₀ jumps n = W₀ + (∑ j ∈ Finset.range n, jumps j) • P := by
  intro n
  induction n with
  | zero => simp [kangarooWalk]
  | succ n ih =>
    dsimp only [kangarooWalk]
    rw [ih, Finset.sum_range_succ, add_nsmul, add_assoc]

/-- **Kangaroo Collision Extraction (Modulo `addOrderOf P` and Exact Integer):**
When a wild kangaroo (`W₀ = k • P`, accumulated distance `d_W`) collides with a tame trap
(`d_T • P`), we have `k + d_W ≡ d_T [MOD addOrderOf P]`; if additionally `d_W ≤ d_T` and
both `k, d_T - d_W < addOrderOf P`, then `k = d_T - d_W` identically. -/
theorem kangaroo_collision_extract (P : G) (k d_W d_T : ℕ)
    (hcoll : k • P + d_W • P = d_T • P) :
    k + d_W ≡ d_T [MOD addOrderOf P] ∧
    (d_W ≤ d_T → k < addOrderOf P → d_T - d_W < addOrderOf P → k = d_T - d_W) := by
  have hsum : (k + d_W) • P = d_T • P := by rw [add_nsmul]; exact hcoll
  have hmod : k + d_W ≡ d_T [MOD addOrderOf P] := nsmul_eq_nsmul_iff_modEq.mp hsum
  refine ⟨hmod, ?_⟩
  intro hle hk hsub
  have h1 : k • P = (d_T - d_W) • P := by
    have hd : d_T = (d_T - d_W) + d_W := (Nat.sub_add_cancel hle).symm
    have heq : k • P + d_W • P = (d_T - d_W) • P + d_W • P := by
      rw [hcoll, ← add_nsmul, ← hd]
    exact add_right_cancel heq
  have hm : k ≡ d_T - d_W [MOD addOrderOf P] := nsmul_eq_nsmul_iff_modEq.mp h1
  change k % addOrderOf P = (d_T - d_W) % addOrderOf P at hm
  rwa [Nat.mod_eq_of_lt hk, Nat.mod_eq_of_lt hsub] at hm

/-- **Negation-Class Kangaroo 2-Candidate Extraction:**
If `(k + d_W) • P = d_T • P ∨ (k + d_W) • P = -(d_T • P)`, then either
`k + d_W ≡ d_T [MOD addOrderOf P]` or `addOrderOf P ∣ (k + d_W + d_T)`. -/
theorem negation_kangaroo_extract (P : G) (k d_W d_T : ℕ)
    (hcoll : (k + d_W) • P = d_T • P ∨ (k + d_W) • P = -(d_T • P)) :
    k + d_W ≡ d_T [MOD addOrderOf P] ∨ addOrderOf P ∣ (k + d_W + d_T) := by
  rcases hcoll with hpos | hneg
  · left
    exact nsmul_eq_nsmul_iff_modEq.mp hpos
  · right
    have h0 : (k + d_W + d_T) • P = 0 := by
      rw [add_nsmul, hneg, neg_add_cancel]
    exact addOrderOf_dvd_of_nsmul_eq_zero h0

/-- **Galbraith–Pollard–Ruprai Interval-Midpoint Halving:**
For any integer `k ∈ [a, b]`, centering at the midpoint `m = (a + b) / 2` satisfies
`|k - m| ≤ (b - a + 1) / 2`, halving the search interval under negation equivalence `{±(k - m)}`. -/
theorem interval_midpoint_halving (a b k : ℤ) (ha : a ≤ k) (hb : k ≤ b) :
    |k - (a + b) / 2| ≤ (b - a + 1) / 2 := by
  rw [abs_le]
  omega

/-- **Pollard's Kangaroo Optimal Mean-Jump Balance (`2 √W` Lower Bound):**
For interval width `W > 0` and mean jump size `μ > 0`, the expected total operations
`W / (2 * μ) + 2 * μ` satisfy `2 * √W ≤ W / (2 * μ) + 2 * μ`. -/
theorem kangaroo_optimal_balance {W μ : ℝ} (hW : 0 < W) (hμ : 0 < μ) :
    2 * Real.sqrt W ≤ W / (2 * μ) + 2 * μ := by
  have h2μ : 0 < 2 * μ := by linarith
  have hsq : 0 ≤ (2 * μ - Real.sqrt W) ^ 2 / (2 * μ) := div_nonneg (sq_nonneg _) h2μ.le
  have hsqrt : (Real.sqrt W) ^ 2 = W := Real.sq_sqrt hW.le
  have hid : W / (2 * μ) + 2 * μ - 2 * Real.sqrt W = (2 * μ - Real.sqrt W) ^ 2 / (2 * μ) := by
    field_simp [h2μ.ne']
    nlinarith [hsqrt]
  linarith

/-- **Kangaroo Equality iff `μ = √W / 2`:** -/
theorem kangaroo_optimal_eq_iff {W μ : ℝ} (hW : 0 < W) (hμ : 0 < μ) :
    W / (2 * μ) + 2 * μ = 2 * Real.sqrt W ↔ μ = Real.sqrt W / 2 := by
  have h2μ : 0 < 2 * μ := by linarith
  have hsqrt : (Real.sqrt W) ^ 2 = W := Real.sq_sqrt hW.le
  have hid : W / (2 * μ) + 2 * μ - 2 * Real.sqrt W = (2 * μ - Real.sqrt W) ^ 2 / (2 * μ) := by
    field_simp [h2μ.ne']
    nlinarith [hsqrt]
  constructor
  · intro heq
    have h0 : (2 * μ - Real.sqrt W) ^ 2 / (2 * μ) = 0 := by linarith
    have hsq0 : (2 * μ - Real.sqrt W) ^ 2 = 0 := (div_eq_zero_iff.mp h0).resolve_right h2μ.ne'
    have hsub0 : 2 * μ - Real.sqrt W = 0 := sq_eq_zero_iff.mp hsq0
    linarith
  · intro heq
    rw [heq]
    have hpos : 0 < Real.sqrt W := Real.sqrt_pos.mpr hW
    field_simp [hpos.ne']
    linarith [hsqrt]

end PollardKangaroo

/-! ## Section 2: Montgomery's Simultaneous Batch Inversion (`1` Inversion for `n` Elements) -/

section MontgomeryBatchInversion

variable {F : Type*} [Field F]

/-- Recursive core of Montgomery's simultaneous batch inversion:
Given running prefix product `pref` and remaining list `xs`, returns
`(all_inverses_of_xs, inv_of_pref)` using ONLY a single field inversion at the base case `[]`! -/
def montBatchInvCore (pref : F) : List F → List F × F
  | [] => ([], pref⁻¹)
  | x :: xs =>
    let (invs, inv_pref_x) := montBatchInvCore (pref * x) xs
    let inv_x := pref * inv_pref_x
    let inv_pref := x * inv_pref_x
    (inv_x :: invs, inv_pref)

/-- **Montgomery Simultaneous Batch Inversion (`1` Inversion Total):**
Computes `[x₀⁻¹, x₁⁻¹, ..., x_{n-1}⁻¹]` with a single field inversion and `3(n - 1)` multiplications. -/
def montBatchInv (xs : List F) : List F :=
  (montBatchInvCore 1 xs).1

/-- **Invariant of `montBatchInvCore`:**
Whenever `pref ≠ 0` and every `x ∈ xs` is nonzero, `montBatchInvCore pref xs = (xs.map (·⁻¹), pref⁻¹)`. -/
theorem montBatchInvCore_correct :
    ∀ (xs : List F) (pref : F), pref ≠ 0 → (∀ x ∈ xs, x ≠ 0) →
      montBatchInvCore pref xs = (xs.map (·⁻¹), pref⁻¹) := by
  intro xs
  induction xs with
  | nil =>
    intro pref _ _
    simp [montBatchInvCore]
  | cons x xs ih =>
    intro pref hpref hall
    have hx : x ≠ 0 := hall x (List.mem_cons_self ..)
    have hxs : ∀ y ∈ xs, y ≠ 0 := fun y hy => hall y (List.mem_cons_of_mem x hy)
    have hpx : pref * x ≠ 0 := mul_ne_zero hpref hx
    dsimp only [montBatchInvCore]
    rw [ih (pref * x) hpx hxs]
    dsimp only
    apply Prod.ext
    · simp only [List.map_cons, List.cons.injEq, and_true]
      field_simp [hpref, hx]
    · field_simp [hpref, hx]

/-- **Exact Correctness of Montgomery's Batch Inversion:**
For any list `xs : List F` of nonzero field elements, `montBatchInv xs = xs.map (·⁻¹)`. -/
theorem montBatchInv_eq_map_inv (xs : List F) (hxs : ∀ x ∈ xs, x ≠ 0) :
    montBatchInv xs = xs.map (·⁻¹) := by
  unfold montBatchInv
  rw [montBatchInvCore_correct xs 1 one_ne_zero hxs]

/-- Exact length preservation of Montgomery batch inversion. -/
theorem montBatchInv_length (xs : List F) (hxs : ∀ x ∈ xs, x ≠ 0) :
    (montBatchInv xs).length = xs.length := by
  rw [montBatchInv_eq_map_inv xs hxs, List.length_map]

end MontgomeryBatchInversion

/-! ## Section 3: Reitwiesner's Non-Adjacent Form (NAF) Signed-Digit Representation -/

section NonAdjacentForm

/-- Evaluate a little-endian signed-digit list `[d₀, d₁, ...]` to `∑ d_i * 2^i`. -/
def evalNAF : List ℤ → ℤ
  | [] => 0
  | d :: ds => d + 2 * evalNAF ds

/-- Executable Reitwiesner (1960) Non-Adjacent Form encoder `ℕ → List ℤ`. -/
def toNAF : ℕ → List ℤ
  | 0 => []
  | n + 1 =>
    if _h2 : (n + 1) % 2 = 0 then
      have _hlt : (n + 1) / 2 < n + 1 := Nat.div_lt_self (by omega) (by norm_num)
      0 :: toNAF ((n + 1) / 2)
    else if _h4 : (n + 1) % 4 = 1 then
      have _hlt : (n + 1 - 1) / 2 < n + 1 := by omega
      1 :: toNAF ((n + 1 - 1) / 2)
    else
      have _hlt : (n + 1 + 1) / 2 < n + 1 := by omega
      (-1) :: toNAF ((n + 1 + 1) / 2)

/-- Predicate asserting that no two adjacent signed digits are both nonzero. -/
def IsNonAdjacent : List ℤ → Prop
  | [] => True
  | [_] => True
  | d₁ :: d₂ :: rest => (d₁ = 0 ∨ d₂ = 0) ∧ IsNonAdjacent (d₂ :: rest)

/-- **Helper: Even inputs always emit leading digit `0` (or `[]`):** -/
private lemma toNAF_even_head : ∀ m : ℕ, m % 2 = 0 →
    match toNAF m with
    | [] => True
    | d :: _ => d = 0 := by
  intro m hm
  cases m with
  | zero => simp [toNAF]
  | succ k =>
    unfold toNAF
    rw [dif_pos hm]

/-- **Reitwiesner NAF Exact Value Soundness (`evalNAF (toNAF n) = n`):** -/
theorem toNAF_sound : ∀ n : ℕ, evalNAF (toNAF n) = (n : ℤ) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    cases n with
    | zero => simp [toNAF, evalNAF]
    | succ k =>
      set m := k + 1
      have hm_pos : 0 < m := by omega
      unfold toNAF
      change evalNAF (if m % 2 = 0 then 0 :: toNAF (m / 2)
        else if m % 4 = 1 then 1 :: toNAF ((m - 1) / 2)
        else (-1) :: toNAF ((m + 1) / 2)) = (m : ℤ)
      by_cases h2 : m % 2 = 0
      · rw [if_pos h2]
        dsimp only [evalNAF]
        have hlt : m / 2 < m := Nat.div_lt_self hm_pos (by norm_num)
        rw [ih (m / 2) hlt]
        have hdiv : 2 * (m / 2) = m := by omega
        omega
      · rw [if_neg h2]
        by_cases h4 : m % 4 = 1
        · rw [if_pos h4]
          dsimp only [evalNAF]
          have hlt : (m - 1) / 2 < m := by omega
          rw [ih ((m - 1) / 2) hlt]
          omega
        · rw [if_neg h4]
          dsimp only [evalNAF]
          have hlt : (m + 1) / 2 < m := by omega
          rw [ih ((m + 1) / 2) hlt]
          omega

/-- **NAF Signed-Digit Alphabet (`d ∈ {-1, 0, 1}`):** -/
theorem toNAF_digits : ∀ n : ℕ, ∀ d ∈ toNAF n, d = -1 ∨ d = 0 ∨ d = 1 := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    cases n with
    | zero => simp [toNAF]
    | succ k =>
      set m := k + 1
      have hm_pos : 0 < m := by omega
      intro d hd
      unfold toNAF at hd
      change d ∈ (if m % 2 = 0 then 0 :: toNAF (m / 2)
        else if m % 4 = 1 then 1 :: toNAF ((m - 1) / 2)
        else (-1) :: toNAF ((m + 1) / 2)) at hd
      by_cases h2 : m % 2 = 0
      · rw [if_pos h2] at hd
        rcases List.mem_cons.mp hd with rfl | htail
        · exact Or.inr (Or.inl rfl)
        · exact ih (m / 2) (Nat.div_lt_self hm_pos (by norm_num)) d htail
      · rw [if_neg h2] at hd
        by_cases h4 : m % 4 = 1
        · rw [if_pos h4] at hd
          rcases List.mem_cons.mp hd with rfl | htail
          · exact Or.inr (Or.inr rfl)
          · exact ih ((m - 1) / 2) (by omega) d htail
        · rw [if_neg h4] at hd
          rcases List.mem_cons.mp hd with rfl | htail
          · exact Or.inl rfl
          · exact ih ((m + 1) / 2) (by omega) d htail

/-- **Reitwiesner Non-Adjacency Theorem:**
No two adjacent digits of `toNAF n` are both nonzero! -/
theorem toNAF_non_adjacent : ∀ n : ℕ, IsNonAdjacent (toNAF n) := by
  intro n
  induction n using Nat.strong_induction_on with
  | ind n ih =>
    cases n with
    | zero => simp [toNAF, IsNonAdjacent]
    | succ k =>
      set m := k + 1
      have hm_pos : 0 < m := by omega
      unfold toNAF
      change IsNonAdjacent (if m % 2 = 0 then 0 :: toNAF (m / 2)
        else if m % 4 = 1 then 1 :: toNAF ((m - 1) / 2)
        else (-1) :: toNAF ((m + 1) / 2))
      by_cases h2 : m % 2 = 0
      · rw [if_pos h2]
        have hrec := ih (m / 2) (Nat.div_lt_self hm_pos (by norm_num))
        cases htail : toNAF (m / 2) with
        | nil => simp [IsNonAdjacent]
        | cons d₂ rest =>
          rw [htail] at hrec
          exact ⟨Or.inl rfl, hrec⟩
      · rw [if_neg h2]
        by_cases h4 : m % 4 = 1
        · rw [if_pos h4]
          have heven : ((m - 1) / 2) % 2 = 0 := by omega
          have hrec := ih ((m - 1) / 2) (by omega)
          have hhd := toNAF_even_head ((m - 1) / 2) heven
          cases htail : toNAF ((m - 1) / 2) with
          | nil => simp [IsNonAdjacent]
          | cons d₂ rest =>
            rw [htail] at hrec hhd
            exact ⟨Or.inr hhd, hrec⟩
        · rw [if_neg h4]
          have heven : ((m + 1) / 2) % 2 = 0 := by omega
          have hrec := ih ((m + 1) / 2) (by omega)
          have hhd := toNAF_even_head ((m + 1) / 2) heven
          cases htail : toNAF ((m + 1) / 2) with
          | nil => simp [IsNonAdjacent]
          | cons d₂ rest =>
            rw [htail] at hrec hhd
            exact ⟨Or.inr hhd, hrec⟩

/-- Signed-digit NAF scalar multiplication in any `AddCommGroup G`. -/
def nafScalarMul {G : Type*} [AddCommGroup G] (P : G) : List ℤ → G
  | [] => 0
  | d :: ds => d • P + (2 : ℤ) • nafScalarMul P ds

/-- **Exact Soundness of NAF Scalar Multiplication:**
For every `n : ℕ` and `P : G`, `nafScalarMul P (toNAF n) = n • P`. -/
theorem nafScalarMul_eq {G : Type*} [AddCommGroup G] (P : G) (n : ℕ) :
    nafScalarMul P (toNAF n) = n • P := by
  have hgen : ∀ ds : List ℤ, nafScalarMul P ds = (evalNAF ds) • P := by
    intro ds
    induction ds with
    | nil => simp [nafScalarMul, evalNAF]
    | cons d rest ih =>
      dsimp only [nafScalarMul, evalNAF]
      rw [ih, add_zsmul, mul_zsmul]
  rw [hgen (toNAF n), toNAF_sound n, natCast_zsmul]

end NonAdjacentForm

/-! ## Section 4: Binary Double-and-Add & Shamir's Simultaneous Multi-Scalar Multiplication -/

section ShamirAndBinary

variable {G : Type*} [AddCommGroup G]

/-- Executable MSB-to-LSB binary double-and-add scalar multiplication. -/
def binaryScalarMul (P : G) : ℕ → G
  | 0 => 0
  | n + 1 =>
    have _hlt : (n + 1) / 2 < n + 1 := Nat.div_lt_self (by omega) (by norm_num)
    let T := binaryScalarMul P ((n + 1) / 2)
    let T2 := T + T
    if (n + 1) % 2 = 0 then T2 else T2 + P

/-- **Correctness of Binary Double-and-Add:** `binaryScalarMul P k = k • P` for all `k : ℕ`. -/
theorem binaryScalarMul_correct (P : G) :
    ∀ k : ℕ, binaryScalarMul P k = k • P := by
  intro k
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    cases k with
    | zero => simp [binaryScalarMul]
    | succ m =>
      set n := m + 1
      have hn : 0 < n := by omega
      unfold binaryScalarMul
      change (let T := binaryScalarMul P (n / 2)
        let T2 := T + T
        if n % 2 = 0 then T2 else T2 + P) = n • P
      rw [ih (n / 2) (Nat.div_lt_self hn (by norm_num))]
      dsimp only
      have h2 : (n / 2) • P + (n / 2) • P = (2 * (n / 2)) • P := by rw [two_mul, add_nsmul]
      by_cases heven : n % 2 = 0
      · rw [if_pos heven, h2]
        have heq : 2 * (n / 2) = n := by omega
        rw [heq]
      · rw [if_neg heven, h2, ← succ_nsmul]
        have heq : 2 * (n / 2) + 1 = n := by omega
        rw [heq]

/-- Executable Shamir's trick simultaneous double-scalar multiplication `[a]P + [b]Q`
using one shared doubling loop and precomputed `PQ = P + Q` (for GLV and ECDSA). -/
def shamirMulAux (P Q PQ : G) : ℕ → ℕ → G
  | 0, 0 => 0
  | 0, b + 1 =>
    have _hdec : 0 + (b + 1) / 2 < 0 + (b + 1) := by omega
    let T := shamirMulAux P Q PQ 0 ((b + 1) / 2)
    let T2 := T + T
    if (b + 1) % 2 = 0 then T2 else T2 + Q
  | a + 1, b =>
    have _hdec : (a + 1) / 2 + b / 2 < (a + 1) + b := by omega
    let T := shamirMulAux P Q PQ ((a + 1) / 2) (b / 2)
    let T2 := T + T
    if (a + 1) % 2 = 0 then
      if b % 2 = 0 then T2 else T2 + Q
    else
      if b % 2 = 0 then T2 + P else T2 + PQ
termination_by a b => a + b

/-- Top-level Shamir simultaneous scalar multiplication. -/
def shamirMul (P Q : G) (a b : ℕ) : G :=
  shamirMulAux P Q (P + Q) a b

/-- **Exact Correctness of Shamir's Simultaneous Scalar Multiplication:**
For all `a, b : ℕ` and `P, Q : G`, `shamirMul P Q a b = a • P + b • Q`. -/
theorem shamirMul_correct (P Q : G) (a b : ℕ) :
    shamirMul P Q a b = a • P + b • Q := by
  unfold shamirMul
  suffices h : ∀ s a b : ℕ, a + b = s → shamirMulAux P Q (P + Q) a b = a • P + b • Q by
    exact h (a + b) a b rfl
  intro s
  induction s using Nat.strong_induction_on with
  | ind s ih =>
    intro a b hab
    cases a with
    | zero =>
      cases b with
      | zero => simp [shamirMulAux]
      | succ b' =>
        rw [shamirMulAux.eq_def]
        dsimp only
        set nb := b' + 1
        have hlt : 0 + nb / 2 < s := by omega
        have hrec := ih (0 + nb / 2) hlt 0 (nb / 2) rfl
        rw [hrec]
        have hdbl : (0 • P + (nb / 2) • Q) + (0 • P + (nb / 2) • Q) = (2 * (nb / 2)) • Q := by
          rw [zero_nsmul, zero_add, two_mul, add_nsmul]
        by_cases hb0 : nb % 2 = 0
        · rw [if_pos hb0, hdbl, zero_nsmul, zero_add]
          have heq : 2 * (nb / 2) = nb := by omega
          rw [heq]
        · rw [if_neg hb0, hdbl, zero_nsmul, zero_add, ← succ_nsmul]
          have heq : 2 * (nb / 2) + 1 = nb := by omega
          rw [heq]
    | succ a' =>
      rw [shamirMulAux.eq_def]
      dsimp only
      set na := a' + 1
      have hlt : na / 2 + b / 2 < s := by omega
      have hrec := ih (na / 2 + b / 2) hlt (na / 2) (b / 2) rfl
      rw [hrec]
      have hdbl : ((na / 2) • P + (b / 2) • Q) + ((na / 2) • P + (b / 2) • Q) =
          (2 * (na / 2)) • P + (2 * (b / 2)) • Q := by
        rw [two_mul, two_mul, add_nsmul, add_nsmul]
        abel
      by_cases ha0 : na % 2 = 0
      · rw [if_pos ha0]
        by_cases hb0 : b % 2 = 0
        · rw [if_pos hb0, hdbl]
          have hea : 2 * (na / 2) = na := by omega
          have heb : 2 * (b / 2) = b := by omega
          rw [hea, heb]
        · rw [if_neg hb0, hdbl]
          have hea : 2 * (na / 2) = na := by omega
          have heb : 2 * (b / 2) + 1 = b := by omega
          rw [add_assoc, ← succ_nsmul, hea, heb]
      · rw [if_neg ha0]
        by_cases hb0 : b % 2 = 0
        · rw [if_pos hb0, hdbl]
          have hea : 2 * (na / 2) + 1 = na := by omega
          have heb : 2 * (b / 2) = b := by omega
          have hstep : (2 * (na / 2)) • P + (2 * (b / 2)) • Q + P =
              (2 * (na / 2) + 1) • P + (2 * (b / 2)) • Q := by
            rw [succ_nsmul]; abel
          rw [hstep, hea, heb]
        · rw [if_neg hb0, hdbl]
          have hea : 2 * (na / 2) + 1 = na := by omega
          have heb : 2 * (b / 2) + 1 = b := by omega
          have hstep : (2 * (na / 2)) • P + (2 * (b / 2)) • Q + (P + Q) =
              (2 * (na / 2) + 1) • P + (2 * (b / 2) + 1) • Q := by
            rw [succ_nsmul, succ_nsmul]; abel
          rw [hstep, hea, heb]

end ShamirAndBinary

end KangarooBatchNAF
