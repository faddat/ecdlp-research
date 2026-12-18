import Mathlib

/-! T-1598: lag-2 fruitless-cycle condition for the negation-canonical walk.

Assumptions: `G` is an additive commutative group (the elliptic-curve group,
negation is inversion).  `SameClass x y` means `x = y ∨ x = -y`, i.e. equality
of the classes `{x,-x}`.  A canonical sign choice sends `x` to `canon x` with
`canon x = x ∨ canon x = -x` and `canon (-x) = canon x`; the walkers below
always use such a canonical representative, and an arbitrary (state-dependent)
jump function `jump : G → G` reselects the same jump when the same state is
visited.  No asymptotic or probabilistic claim is made.

For two steps with `W1 = a • (W + J1)` and `W2 = b • (W1 + J2)` where
`a,b ∈ {1,-1}` are the two sign choices, the signed-jump-sum condition is
exactly `SignedJumpSum W J1 J2 a b c`,
`(a*b - c) • W + (a*b) • J1 + b • J2 = 0`
for the final sign `c ∈ {1,-1}` (the coefficient of W is zero exactly when the
final sign is the product `a*b`, reducing it to the signed jump sum).
The theorem `lag2_sameClass_iff` proves `SameClass W2 W` iff one of these
conditions holds; `lag2_when_aligned` gives the pure jump-sum special case.
`negWalk_period_two_of_sameClass_two` proves that once a canonical walk
returns to its starting class two steps later, the deterministic jump selection
repeats with period 2 until an escape rule changes the jump.
-/

namespace T1598

variable {G : Type*} [AddCommGroup G]

/-- Equality of negation classes `{x,-x}`. -/
def SameClass (x y : G) : Prop := x = y ∨ x = -y

theorem sameClass_symm {x y : G} (h : SameClass x y) : SameClass y x := by
  rcases h with h | h
  · exact Or.inl h.symm
  · exact Or.inr (by rw [h]; simp)

/-- Signed jump-sum condition after two canonically signed steps. -/
def SignedJumpSum (W J1 J2 : G) (a b c : ℤ) : Prop :=
  (a * b - c) • W + (a * b) • J1 + b • J2 = 0

/-- Two signed steps: `W1 = a•(W+J1)`, `W2 = b•(W1+J2)` with unit signs.
The final class equals the initial class iff the signed jump sum condition holds. -/
theorem lag2_signed_sum_iff (W W1 W2 J1 J2 : G) (a b c : ℤ)
    (ha : a = 1 ∨ a = -1) (hb : b = 1 ∨ b = -1) (hc : c = 1 ∨ c = -1)
    (h1 : W1 = a • (W + J1)) (h2 : W2 = b • (W1 + J2)) :
    W2 = c • W ↔ SignedJumpSum W J1 J2 a b c := by
  have hW2 : W2 = (a * b) • W + (a * b) • J1 + b • J2 := by
    rw [h2, h1]
    simp only [smul_add, smul_smul]
    rw [mul_comm b a]
  constructor
  · intro h
    rw [SignedJumpSum, sub_smul]
    have hW2c : (a * b) • W + (a * b) • J1 + b • J2 = c • W := by
      rw [← hW2]; exact h
    calc
      (a * b) • W - c • W + (a * b) • J1 + b • J2
          = ((a * b) • W + (a * b) • J1 + b • J2) - c • W := by abel
      _ = 0 := by rw [hW2c, sub_self]
  · intro h
    rw [SignedJumpSum, sub_smul] at h
    rw [hW2]
    calc
      (a * b) • W + (a * b) • J1 + b • J2
          = ((a * b) • W - c • W + (a * b) • J1 + b • J2) + c • W := by abel
      _ = c • W := by rw [h, zero_add]

/-- The lag-2 criterion in terms of `SameClass`: the class after two signed
steps equals the initial class iff there are unit signs `c=±1` satisfying the
signed jump-sum condition. -/
theorem lag2_sameClass_iff (W W1 W2 J1 J2 : G) (a b : ℤ)
    (ha : a = 1 ∨ a = -1) (hb : b = 1 ∨ b = -1)
    (h1 : W1 = a • (W + J1)) (h2 : W2 = b • (W1 + J2)) :
    SameClass W2 W ↔ ∃ c : ℤ, (c = 1 ∨ c = -1) ∧ SignedJumpSum W J1 J2 a b c := by
  constructor
  · intro h
    rcases h with h | h
    · refine ⟨1, Or.inl rfl, ?_⟩
      exact (lag2_signed_sum_iff W W1 W2 J1 J2 a b 1 ha hb (Or.inl rfl) h1 h2).mp
        (by simpa using h)
    · refine ⟨-1, Or.inr rfl, ?_⟩
      exact (lag2_signed_sum_iff W W1 W2 J1 J2 a b (-1) ha hb (Or.inr rfl) h1 h2).mp
        (by simpa using h)
  · rintro ⟨c, hc, hsum⟩
    have hw : W2 = c • W :=
      (lag2_signed_sum_iff W W1 W2 J1 J2 a b c ha hb hc h1 h2).mpr hsum
    rcases hc with hc | hc
    · rw [hc] at hw
      exact Or.inl (by simpa using hw)
    · rw [hc] at hw
      exact Or.inr (by simpa [neg_one_smul] using hw)

/-- When the final sign is the product of the two canonicalization signs, the
W-term vanishes and the criterion is the pure signed jump sum. -/
theorem lag2_when_aligned (W J1 J2 : G) (a b c : ℤ) (h : c = a * b) :
    SignedJumpSum W J1 J2 a b c ↔ (a * b) • J1 + b • J2 = 0 := by
  unfold SignedJumpSum
  rw [h]
  simp

/-- The one-step deterministic map of a state-dependent jump walk. -/
def step (canon jump : G → G) (x : G) : G := canon (x + jump x)

/-- The negation-canonical walk starting at `W0` with `step`. -/
def negWalk (canon jump : G → G) (W0 : G) : ℕ → G
  | 0 => W0
  | n + 1 => step canon jump (negWalk canon jump W0 n)

/-- A sign choice composed with itself is idempotent. -/
theorem canon_canon_of_choice (canon : G → G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x) :
    ∀ x : G, canon (canon x) = canon x := by
  intro x
  rcases hchoice x with hx | hx
  · simpa [hx] using hx
  · simpa [hx, hneg x] using hx

/-- Every canonical walk state is fixed by the sign choice. -/
theorem canon_negWalk_succ (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x) (n : ℕ) :
    canon (negWalk canon jump W0 (n + 1)) = negWalk canon jump W0 (n + 1) := by
  change canon (canon (negWalk canon jump W0 n + jump (negWalk canon jump W0 n))) = _
  exact canon_canon_of_choice canon hchoice hneg _

/-- If a canonical walk returns to its initial class after two steps, then it
has period 2 forever under the same deterministic jump selection. -/
theorem negWalk_period_two_of_sameClass_two (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x)
    (hW0 : canon W0 = W0)
    (hcyc : SameClass (negWalk canon jump W0 2) W0) :
    ∀ n : ℕ, negWalk canon jump W0 (n + 2) = negWalk canon jump W0 n := by
  have hcanon2 : canon (negWalk canon jump W0 2) = negWalk canon jump W0 2 := by
    simpa using canon_negWalk_succ canon jump W0 hchoice hneg 1
  have h2eq : negWalk canon jump W0 2 = W0 := by
    rcases hcyc with h | h
    · exact h
    · have hh := hcanon2
      rw [h, hneg W0, hW0] at hh
      exact h.trans hh.symm
  intro n
  induction n with
  | zero => simpa only [Nat.zero_add, negWalk] using h2eq
  | succ n ih =>
      calc
        negWalk canon jump W0 (n + 1 + 2)
            = step canon jump (negWalk canon jump W0 (n + 2)) := by
                rw [show n + 1 + 2 = (n + 2) + 1 by omega]; rfl
        _ = step canon jump (negWalk canon jump W0 n) := by rw [ih]
        _ = negWalk canon jump W0 (n + 1) := rfl

/-- The same period-2 persistence, packaged in class language. -/
theorem negWalk_period_two_classes (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x)
    (hW0 : canon W0 = W0)
    (hcyc : SameClass (negWalk canon jump W0 2) W0) :
    ∀ n : ℕ, SameClass (negWalk canon jump W0 (n + 2)) (negWalk canon jump W0 n) := by
  intro n
  exact Or.inl (negWalk_period_two_of_sameClass_two canon jump W0 hchoice hneg hW0 hcyc n)

/-- The lag-2 criterion specialized to the actual canonical walk: the class at
step n+2 equals the class at n iff there exist unit signs a,b,c for which the
two canonicalisation equations and the signed jump-sum condition hold, with
`J1 = jump(walk n)`, `J2 = jump(walk (n+1))`. -/
theorem negWalk_lag2_iff (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x) (n : ℕ) :
    SameClass (negWalk canon jump W0 (n + 2)) (negWalk canon jump W0 n) ↔
      ∃ a b c : ℤ, (a = 1 ∨ a = -1) ∧ (b = 1 ∨ b = -1) ∧ (c = 1 ∨ c = -1) ∧
        negWalk canon jump W0 (n + 1) =
          a • (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) ∧
        negWalk canon jump W0 (n + 2) =
          b • (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) ∧
        SignedJumpSum (negWalk canon jump W0 n) (jump (negWalk canon jump W0 n))
          (jump (negWalk canon jump W0 (n + 1))) a b c := by
  constructor
  · intro hcyc
    rcases hchoice (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) with ha | ha
    · rcases hchoice (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) with hb | hb
      · let a : ℤ := 1
        let b : ℤ := 1
        have h1 : negWalk canon jump W0 (n + 1) =
            a • (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) := by
          change canon (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) = a • _
          rw [ha]; simp [a] <;> abel
        have h2 : negWalk canon jump W0 (n + 2) =
            b • (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) := by
          change canon (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) = b • _
          rw [hb]; simp [b] <;> abel
        rcases (lag2_sameClass_iff (negWalk canon jump W0 n) (negWalk canon jump W0 (n + 1))
          (negWalk canon jump W0 (n + 2)) (jump (negWalk canon jump W0 n))
          (jump (negWalk canon jump W0 (n + 1))) a b (Or.inl rfl) (Or.inl rfl) h1 h2).mp hcyc with ⟨c, hc, hs⟩
        exact ⟨a, b, c, Or.inl rfl, Or.inl rfl, hc, h1, h2, hs⟩
      · let a : ℤ := 1
        let b : ℤ := -1
        have h1 : negWalk canon jump W0 (n + 1) =
            a • (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) := by
          change canon (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) = a • _
          rw [ha]; simp [a] <;> abel
        have h2 : negWalk canon jump W0 (n + 2) =
            b • (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) := by
          change canon (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) = b • _
          rw [hb]; simp [b] <;> abel
        rcases (lag2_sameClass_iff (negWalk canon jump W0 n) (negWalk canon jump W0 (n + 1))
          (negWalk canon jump W0 (n + 2)) (jump (negWalk canon jump W0 n))
          (jump (negWalk canon jump W0 (n + 1))) a b (Or.inl rfl) (Or.inr rfl) h1 h2).mp hcyc with ⟨c, hc, hs⟩
        exact ⟨a, b, c, Or.inl rfl, Or.inr rfl, hc, h1, h2, hs⟩
    · rcases hchoice (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) with hb | hb
      · let a : ℤ := -1
        let b : ℤ := 1
        have h1 : negWalk canon jump W0 (n + 1) =
            a • (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) := by
          change canon (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) = a • _
          rw [ha]; simp [a] <;> abel
        have h2 : negWalk canon jump W0 (n + 2) =
            b • (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) := by
          change canon (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) = b • _
          rw [hb]; simp [b] <;> abel
        rcases (lag2_sameClass_iff (negWalk canon jump W0 n) (negWalk canon jump W0 (n + 1))
          (negWalk canon jump W0 (n + 2)) (jump (negWalk canon jump W0 n))
          (jump (negWalk canon jump W0 (n + 1))) a b (Or.inr rfl) (Or.inl rfl) h1 h2).mp hcyc with ⟨c, hc, hs⟩
        exact ⟨a, b, c, Or.inr rfl, Or.inl rfl, hc, h1, h2, hs⟩
      · let a : ℤ := -1
        let b : ℤ := -1
        have h1 : negWalk canon jump W0 (n + 1) =
            a • (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) := by
          change canon (negWalk canon jump W0 n + jump (negWalk canon jump W0 n)) = a • _
          rw [ha]; simp [a] <;> abel
        have h2 : negWalk canon jump W0 (n + 2) =
            b • (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) := by
          change canon (negWalk canon jump W0 (n + 1) + jump (negWalk canon jump W0 (n + 1))) = b • _
          rw [hb]; simp [b] <;> abel
        rcases (lag2_sameClass_iff (negWalk canon jump W0 n) (negWalk canon jump W0 (n + 1))
          (negWalk canon jump W0 (n + 2)) (jump (negWalk canon jump W0 n))
          (jump (negWalk canon jump W0 (n + 1))) a b (Or.inr rfl) (Or.inr rfl) h1 h2).mp hcyc with ⟨c, hc, hs⟩
        exact ⟨a, b, c, Or.inr rfl, Or.inr rfl, hc, h1, h2, hs⟩
  · rintro ⟨a, b, c, ha, hb, hc, h1, h2, hs⟩
    exact (lag2_sameClass_iff (negWalk canon jump W0 n) (negWalk canon jump W0 (n + 1))
      (negWalk canon jump W0 (n + 2)) (jump (negWalk canon jump W0 n))
      (jump (negWalk canon jump W0 (n + 1))) a b ha hb h1 h2).mpr ⟨c, hc, hs⟩

end T1598

namespace T1604
open scoped BigOperators
open T1598
variable {G : Type*} [AddCommGroup G]

/-- Suffix product ∏_{j=i}^{k-1} a_j (an empty product is 1). -/
noncomputable def suffixProd (a : ℕ → ℤ) (i k : ℕ) : ℤ :=
  ∏ j ∈ Finset.Ico i k, a j

lemma suffixProd_succ_right (a : ℕ → ℤ) {i n : ℕ} (hin : i ≤ n) :
    suffixProd a i (n + 1) = suffixProd a i n * a n := by
  classical
  unfold suffixProd
  rw [show Finset.Ico i (n + 1) = insert n (Finset.Ico i n) by
    ext j; simp only [Finset.mem_Ico, Finset.mem_insert]; omega]
  have hn : n ∉ Finset.Ico i n := by simp
  rw [Finset.prod_insert hn]
  ring

/-- Expansion of the signed walk after k steps:
W_k = (∏_{j<k} a_j)•W_0 + ∑_{i<k} (∏_{j=i}^{k-1} a_j)•J_i. -/
theorem lagk_expansion (a : ℕ → ℤ) (J : ℕ → G) (W : ℕ → G) :
    ∀ {k : ℕ}, (∀ i < k, W (i + 1) = a i • (W i + J i)) →
      W k = suffixProd a 0 k • W 0
        + ∑ i ∈ Finset.range k, suffixProd a i k • J i := by
  intro k
  induction k with
  | zero =>
      intro hstep
      simp [suffixProd]
  | succ n ih =>
      intro hstep
      have hstepn : W (n + 1) = a n • (W n + J n) := hstep n (Nat.lt_succ_self n)
      have ih' : W n = suffixProd a 0 n • W 0
          + ∑ i ∈ Finset.range n, suffixProd a i n • J i :=
        ih (fun i hi => hstep i (Nat.lt_succ_of_lt hi))
      rw [hstepn, ih']
      simp_rw [smul_add]
      rw [Finset.smul_sum, Finset.sum_range_succ]
      have h0 : a n • (suffixProd a 0 n • W 0) = suffixProd a 0 (n + 1) • W 0 := by
        rw [← mul_smul, mul_comm, suffixProd_succ_right a (Nat.zero_le n)]
      have hsum : (∑ i ∈ Finset.range n, a n • (suffixProd a i n • J i))
          = ∑ i ∈ Finset.range n, suffixProd a i (n + 1) • J i := by
        apply Finset.sum_congr rfl
        intro i hi
        have hin : i ≤ n := by have hlt := Finset.mem_range.mp hi; omega
        rw [← mul_smul, mul_comm, suffixProd_succ_right a hin]
      have hn : suffixProd a n (n + 1) • J n = a n • J n := by
        norm_num [suffixProd, Finset.Ico_self]
      rw [h0, hsum, hn, add_assoc]

/-- General lag-k signed jump-sum criterion: W_k is in the class of W_0 iff
for some c=±1, (suffix product - c)•W_0 + the signed suffix sum is zero. -/
theorem lagk_signed_sum_iff (a : ℕ → ℤ) (J : ℕ → G) (W : ℕ → G) (c : ℤ) {k : ℕ}
    (hstep : ∀ i < k, W (i + 1) = a i • (W i + J i)) :
    W k = c • W 0 ↔
      (suffixProd a 0 k - c) • W 0
        + ∑ i ∈ Finset.range k, suffixProd a i k • J i = 0 := by
  have hexp := lagk_expansion a J W hstep
  constructor
  · intro h
    have h' : suffixProd a 0 k • W 0
        + ∑ i ∈ Finset.range k, suffixProd a i k • J i = c • W 0 := by
      rw [← hexp]; exact h
    rw [sub_smul, show suffixProd a 0 k • W 0 - c • W 0
        + ∑ i ∈ Finset.range k, suffixProd a i k • J i
        = suffixProd a 0 k • W 0
          + ∑ i ∈ Finset.range k, suffixProd a i k • J i - c • W 0 by abel, h']
    abel
  · intro h
    have hsub : suffixProd a 0 k • W 0 - c • W 0
        + ∑ i ∈ Finset.range k, suffixProd a i k • J i = 0 := by
      simpa [sub_smul] using h
    have h' : suffixProd a 0 k • W 0
        + ∑ i ∈ Finset.range k, suffixProd a i k • J i = c • W 0 := by
      have hh : suffixProd a 0 k • W 0
          + ∑ i ∈ Finset.range k, suffixProd a i k • J i - c • W 0 = 0 := by
        rw [show suffixProd a 0 k • W 0
            + ∑ i ∈ Finset.range k, suffixProd a i k • J i - c • W 0
            = suffixProd a 0 k • W 0 - c • W 0
              + ∑ i ∈ Finset.range k, suffixProd a i k • J i by abel]
        exact hsub
      rwa [sub_eq_zero] at hh
    rw [hexp, h']

theorem lagk_sameClass_iff (a : ℕ → ℤ) (J : ℕ → G) (W : ℕ → G) {k : ℕ}
    (hstep : ∀ i < k, W (i + 1) = a i • (W i + J i)) :
    SameClass (W k) (W 0) ↔
      ∃ c : ℤ, (c = 1 ∨ c = -1) ∧
        (suffixProd a 0 k - c) • W 0
          + ∑ i ∈ Finset.range k, suffixProd a i k • J i = 0 := by
  constructor
  · rintro (h | h)
    · exact ⟨1, Or.inl rfl, (lagk_signed_sum_iff a J W 1 hstep).mp (by simpa using h)⟩
    · exact ⟨-1, Or.inr rfl, (lagk_signed_sum_iff a J W (-1) hstep).mp (by simpa using h)⟩
  · rintro ⟨c, hc, hs⟩
    have h := (lagk_signed_sum_iff a J W c hstep).mpr hs
    rcases hc with rfl | rfl
    · left; simpa using h
    · right; simpa using h

/-- Aligned case c=∏ a_i: the W_0 term disappears and the criterion is the
pure signed jump sum. -/
theorem lagk_when_aligned (a : ℕ → ℤ) (J : ℕ → G) (W : ℕ → G) {k : ℕ}
    (hstep : ∀ i < k, W (i + 1) = a i • (W i + J i)) (c : ℤ)
    (hc : c = suffixProd a 0 k) :
    (suffixProd a 0 k - c) • W 0
      + ∑ i ∈ Finset.range k, suffixProd a i k • J i = 0
      ↔ ∑ i ∈ Finset.range k, suffixProd a i k • J i = 0 := by
  subst c
  simp

/-- k=3 signed specialization (coefficients a0 a1 a2, jumps J0 J1 J2). -/
theorem lag3_signed_sum_iff (W W1 W2 W3 J0 J1 J2 : G) (a0 a1 a2 c : ℤ)
    (h1 : W1 = a0 • (W + J0)) (h2 : W2 = a1 • (W1 + J1))
    (h3 : W3 = a2 • (W2 + J2)) :
    W3 = c • W ↔
      (a0 * a1 * a2 - c) • W
        + (a0 * a1 * a2) • J0 + (a1 * a2) • J1 + a2 • J2 = 0 := by
  let a : ℕ → ℤ := fun i => match i with | 0 => a0 | 1 => a1 | _ => a2
  let J : ℕ → G := fun i => match i with | 0 => J0 | 1 => J1 | _ => J2
  let Wf : ℕ → G := fun i => match i with | 0 => W | 1 => W1 | 2 => W2 | _ => W3
  have hstep : ∀ i < 3, Wf (i + 1) = a i • (Wf i + J i) := by
    intro i hi
    interval_cases i <;> simp [Wf, a, J, h1, h2, h3]
  have h := lagk_signed_sum_iff a J Wf c (k := 3) hstep
  have h01 : suffixProd a 0 2 = a0 * a1 := by
    rw [suffixProd_succ_right a (i := 0) (n := 1) (by norm_num)]
    simp [suffixProd, a]
  have hp0 : suffixProd a 0 3 = a0 * a1 * a2 := by
    rw [suffixProd_succ_right a (i := 0) (n := 2) (by norm_num), h01]
    simp [a]
  have hp1 : suffixProd a 1 3 = a1 * a2 := by
    have h12 : suffixProd a 1 2 = a1 := by
      rw [suffixProd_succ_right a (i := 1) (n := 1) (by norm_num)]
      simp [suffixProd, a]
    rw [suffixProd_succ_right a (i := 1) (n := 2) (by norm_num), h12]
    simp [a]
  have hp2 : suffixProd a 2 3 = a2 := by
    rw [suffixProd_succ_right a (i := 2) (n := 2) (by norm_num)]
    simp [suffixProd, a]
  have hsum : (∑ i ∈ Finset.range 3, suffixProd a i 3 • J i)
      = (a0 * a1 * a2) • J0 + (a1 * a2) • J1 + a2 • J2 := by
    simp [Finset.sum_range_succ, hp0, hp1, hp2, J]
  have h' : W3 = c • W ↔
      (suffixProd a 0 3 - c) • W
        + ∑ i ∈ Finset.range 3, suffixProd a i 3 • J i = 0 := by
    simpa [Wf] using h
  rw [h', hp0, hsum]
  congr 1
  abel


/-- Every state of a deterministic canonical negation walk is canonical. -/
theorem negWalk_canonical (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x)
    (hW0 : canon W0 = W0) :
    ∀ n : ℕ, canon (negWalk canon jump W0 n) = negWalk canon jump W0 n := by
  intro n
  cases n with
  | zero =>
      change canon W0 = W0
      exact hW0
  | succ n => exact canon_negWalk_succ canon jump W0 hchoice hneg n

/-- Once a canonical walk returns to the initial class after k steps, it has
period k forever (same deterministic jump function; no escape change). -/
theorem negWalk_period_k_of_sameClass (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x)
    (hW0 : canon W0 = W0) {k : ℕ} (hk : 1 ≤ k)
    (hcyc : SameClass (negWalk canon jump W0 k) W0) :
    ∀ n : ℕ, negWalk canon jump W0 (n + k) = negWalk canon jump W0 n := by
  have hcank : canon (negWalk canon jump W0 k) = negWalk canon jump W0 k :=
    negWalk_canonical canon jump W0 hchoice hneg hW0 k
  have hkeq : negWalk canon jump W0 k = W0 := by
    rcases hcyc with h | h
    · exact h
    · have hh := hcank
      rw [h, hneg W0, hW0] at hh
      exact h.trans hh.symm
  intro n
  induction n with
  | zero => simpa [negWalk] using hkeq
  | succ n ih =>
      calc
        negWalk canon jump W0 (n + 1 + k)
            = step canon jump (negWalk canon jump W0 (n + k)) := by
                rw [show n + 1 + k = (n + k) + 1 by omega]; rfl
        _ = step canon jump (negWalk canon jump W0 n) := by rw [ih]
        _ = negWalk canon jump W0 (n + 1) := rfl

/-- Arbitrary-start version: a class return after k steps at index n gives
state period k from that point onward, hence on every residue class. -/
theorem negWalk_period_k_from_return (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x)
    (hW0 : canon W0 = W0) (n k : ℕ)
    (hcyc : SameClass (negWalk canon jump W0 (n + k))
      (negWalk canon jump W0 n)) :
    ∀ m : ℕ, negWalk canon jump W0 (m + n + k) = negWalk canon jump W0 (m + n) := by
  have hcann : canon (negWalk canon jump W0 n) = negWalk canon jump W0 n :=
    negWalk_canonical canon jump W0 hchoice hneg hW0 n
  have hcank : canon (negWalk canon jump W0 (n + k)) =
      negWalk canon jump W0 (n + k) :=
    negWalk_canonical canon jump W0 hchoice hneg hW0 (n + k)
  have hkeq : negWalk canon jump W0 (n + k) = negWalk canon jump W0 n := by
    rcases hcyc with h | h
    · exact h
    · have hh := hcank
      rw [h, hneg (negWalk canon jump W0 n), hcann] at hh
      exact h.trans hh.symm
  intro m
  induction m with
  | zero => simpa [negWalk] using hkeq
  | succ m ihm =>
      calc
        negWalk canon jump W0 (m + 1 + n + k)
            = step canon jump (negWalk canon jump W0 (m + n + k)) := by
                rw [show m + 1 + n + k = (m + n + k) + 1 by omega]; rfl
        _ = step canon jump (negWalk canon jump W0 (m + n)) := by rw [ihm]
        _ = negWalk canon jump W0 (m + 1 + n) := by
                rw [show m + 1 + n = (m + n) + 1 by omega]; rfl

/-- Finite k=2 example in ZMod 7: a0=1,a1=-1,W0=J0=1,J1=4 returns to W0
with c=1 and the signed jump sum is 0. -/
theorem finite_k2_example :
    (2 : ZMod 7) = (1 : ℤ) • ((1 : ZMod 7) + 1) ∧
    (1 : ZMod 7) = (-1 : ℤ) • ((2 : ZMod 7) + 4) ∧
    (1 : ZMod 7) = (1 : ℤ) • (1 : ZMod 7) ∧
    ((1 : ℤ) * (-1) - 1) • (1 : ZMod 7)
      + ((1 : ℤ) * (-1)) • (1 : ZMod 7)
      + (-1 : ℤ) • (4 : ZMod 7) = 0 := by
  decide

/-- Finite k=3 example in ZMod 11: a0=1,a1=a2=-1, W0=1,
J0=2,J1=3,J2=5 returns to W0 with c=1 and the signed jump sum is 0. -/
theorem finite_k3_example :
    (3 : ZMod 11) = (1 : ℤ) • ((1 : ZMod 11) + 2) ∧
    (5 : ZMod 11) = (-1 : ℤ) • ((3 : ZMod 11) + 3) ∧
    (1 : ZMod 11) = (-1 : ℤ) • ((5 : ZMod 11) + 5) ∧
    (1 : ZMod 11) = (1 : ℤ) • (1 : ZMod 11) ∧
    ((1 : ℤ) * (-1) * (-1) - 1) • (1 : ZMod 11)
      + ((1 : ℤ) * (-1) * (-1)) • (2 : ZMod 11)
      + ((-1 : ℤ) * (-1)) • (3 : ZMod 11)
      + (-1 : ℤ) • (5 : ZMod 11) = 0 := by
  decide

/-- Class-language corollary of period-k persistence. -/
theorem negWalk_period_k_classes (canon jump : G → G) (W0 : G)
    (hchoice : ∀ x : G, canon x = x ∨ canon x = -x)
    (hneg : ∀ x : G, canon (-x) = canon x)
    (hW0 : canon W0 = W0) {k : ℕ} (hk : 1 ≤ k)
    (hcyc : SameClass (negWalk canon jump W0 k) W0) :
    ∀ n : ℕ, SameClass (negWalk canon jump W0 (n + k)) (negWalk canon jump W0 n) := by
  intro n
  exact Or.inl (negWalk_period_k_of_sameClass canon jump W0 hchoice hneg hW0 hk hcyc n)


end T1604
