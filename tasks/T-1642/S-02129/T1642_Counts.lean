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

namespace T1642
open scoped BigOperators
open T1604 T1598

variable {G : Type*} [AddCommGroup G]

/-- The signed-jump sum with the minus convention used in the closure statement:
if `a i` are unit signs and `s = ∏ a i`, then `W m = s • W 0 - jumpS`. -/
noncomputable def jumpS (a : ℕ → ℤ) (J : ℕ → G) (m : ℕ) : G :=
  -∑ i ∈ Finset.range m, suffixProd a i m • J i

/-- A product of signs is ±1. -/
theorem suffixProd_unit (a : ℕ → ℤ) (ha : ∀ i, a i = 1 ∨ a i = -1) :
    ∀ m, suffixProd a 0 m = 1 ∨ suffixProd a 0 m = -1 := by
  intro m
  induction m with
  | zero => simp [suffixProd]
  | succ n ih =>
      rw [suffixProd_succ_right a (Nat.zero_le n)]
      rcases ha n with h | h <;> rcases ih with hh | hh <;> simp [h, hh]

/-- The s=1 closure forces S=0: after m signed steps with total sign s=1,
W_m = W_0 iff S=0, where W_m = s•W_0 - S. -/
theorem closure_same_when_total_eq_one
    (a : ℕ → ℤ) (J : ℕ → G) (W : ℕ → G) {m : ℕ}
    (hstep : ∀ i < m, W (i + 1) = a i • (W i + J i))
    (hs : suffixProd a 0 m = 1) :
    W m = W 0 ↔ jumpS a J m = 0 := by
  have h := lagk_expansion a J W hstep
  rw [h, hs]
  unfold jumpS
  constructor
  · intro hW
    have h2 : (1 : ℤ) • W 0 + ∑ i ∈ Finset.range m, suffixProd a i m • J i = W 0 := by
      simpa using hW
    have : (∑ i ∈ Finset.range m, suffixProd a i m • J i) = 0 := by
      rw [one_smul] at h2
      exact (add_eq_left.mp h2)
    rw [this, neg_zero]
  · intro hS
    have h2 : ∑ i ∈ Finset.range m, suffixProd a i m • J i = 0 := by
      simpa using congrArg Neg.neg hS
    rw [h2, one_smul, add_zero]

/-- The s=-1 closure forces 2W=-S: after m signed steps with total sign -1,
W_m = W_0 iff 2•W_0 = -S. -/
theorem closure_same_when_total_eq_neg_one
    (a : ℕ → ℤ) (J : ℕ → G) (W : ℕ → G) {m : ℕ}
    (hstep : ∀ i < m, W (i + 1) = a i • (W i + J i))
    (hs : suffixProd a 0 m = -1) :
    W m = W 0 ↔ (2 : ℤ) • W 0 = -jumpS a J m := by
  have h := lagk_expansion a J W hstep
  rw [h, hs]
  unfold jumpS
  simp only [neg_one_smul, neg_neg]
  constructor
  · intro hW
    have h2 : -W 0 + ∑ i ∈ Finset.range m, suffixProd a i m • J i = W 0 := by
      simpa using hW
    have h3 : (2 : ℤ) • W 0 = ∑ i ∈ Finset.range m, suffixProd a i m • J i := by
      rw [two_smul]
      calc W 0 + W 0 = (-W 0 + ∑ i ∈ Finset.range m, suffixProd a i m • J i) + W 0 := by
              rw [h2]
        _ = ∑ i ∈ Finset.range m, suffixProd a i m • J i := by abel
    exact h3
  · intro h3
    rw [← h3]
    rw [two_smul]
    abel

end T1642

namespace T1642

/-- Signs are indexed by `Fin 2` (0 means +1, 1 means -1). -/
def sval (b : Fin 2) : ℤ := if b = 0 then 1 else -1

lemma sval_cases (b : Fin 2) : sval b = 1 ∨ sval b = -1 := by
  fin_cases b <;> simp [sval]

/-- A sign-index pattern of length m over a jump table of size M. -/
abbrev Pat (M m : ℕ) := (Fin m → Fin M) × (Fin m → Fin 2)

/-- Suffix coefficient multiplying jump i in the m-step signed sum. -/
noncomputable def coeff {m : ℕ} (a : Fin m → Fin 2) (i : Fin m) : ℤ :=
  ∏ j ∈ Finset.univ.filter (fun j : Fin m => i ≤ j), sval (a j)

/-- Coefficient-zero ("free jump values") s=1 closure predicate. -/
def freeClosed (M m : ℕ) (p : Pat M m) : Prop :=
  (∏ i, sval (p.2 i)) = 1 ∧
    ∀ j : Fin M, (∑ i, if p.1 i = j then coeff p.2 i else 0) = 0

noncomputable def closedSet (M m : ℕ) : Finset (Pat M m) := by
  classical
  exact Finset.univ.filter (freeClosed M m)

-- Quick test that decide can enumerate sign words of length 2.
lemma sign2_class_test (a : Fin 2 → Fin 2)
    (hp : (∏ i, sval (a i)) = 1) :
    a = (fun _ => 0) ∨ a = (fun _ => 1) := by
  revert a
  decide

-- The three s=1 sign words of length 4 with coefficient sum 0, written as
-- (+, -, +, -), (-, +, -, +), and (-, -, -, -).
def sigA : Fin 4 → Fin 2 := fun i => if i = 0 then 0 else if i = 1 then 1 else if i = 2 then 0 else 1
def sigB : Fin 4 → Fin 2 := fun i => if i = 0 then 1 else if i = 1 then 0 else if i = 2 then 1 else 0
def sigC : Fin 4 → Fin 2 := fun _ => 1

lemma sign4_class_test (a : Fin 4 → Fin 2)
    (hp : (∏ i, sval (a i)) = 1)
    (hs : (∑ i : Fin 4, coeff a i) = 0) :
    a = sigA ∨ a = sigB ∨ a = sigC := by
  revert a
  decide

end T1642

namespace T1642

lemma coeff_sigA (i : Fin 4) :
    coeff sigA i = (if i = 0 then (1:ℤ) else if i = 1 then 1 else if i = 2 then -1 else -1) := by
  revert i
  decide

lemma coeff_sigB (i : Fin 4) :
    coeff sigB i = (if i = 0 then (1:ℤ) else if i = 1 then -1 else if i = 2 then -1 else 1) := by
  revert i
  decide

lemma coeff_sigC (i : Fin 4) :
    coeff sigC i = (if i = 0 then (1:ℤ) else if i = 1 then -1 else if i = 2 then 1 else -1) := by
  revert i
  decide

lemma prod_sigA : (∏ i, sval (sigA i)) = 1 := by decide
lemma prod_sigB : (∏ i, sval (sigB i)) = 1 := by decide
lemma prod_sigC : (∏ i, sval (sigC i)) = 1 := by decide

-- The four-index zero-coefficient condition for sigA.
lemma zeroSum_sigA_iff (M : ℕ) (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (∑ i, if idx i = j then coeff sigA i else 0) = 0) ↔
      (idx 0 = idx 2 ∧ idx 1 = idx 3) ∨
      (idx 0 = idx 3 ∧ idx 1 = idx 2) := by
  simp only [coeff_sigA, Fin.sum_univ_four]
  constructor
  · intro h
    -- try deciding the four membership equations from the sum at each used value
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h02, h13⟩ | ⟨h03, h12⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j1 : idx 1 = j
      all_goals simp_all only [ite_true, ite_false, h02, h13] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j1 : idx 1 = j
      all_goals simp_all only [ite_true, ite_false, h03, h12] <;> omega

end T1642

namespace T1642

/-- Four-tuple from four entries of `Fin M`. -/
def quad {M : ℕ} (a b c d : Fin M) : Fin 4 → Fin M :=
  fun i => if i = 0 then a else if i = 1 then b else if i = 2 then c else d

def pairA (M : ℕ) (p : Fin 4 → Fin M) : Prop :=
  (p 0 = p 2 ∧ p 1 = p 3) ∨ (p 0 = p 3 ∧ p 1 = p 2)

noncomputable def pairAset (M : ℕ) : Finset (Fin 4 → Fin M) := by
  classical exact Finset.univ.filter (pairA M)

-- The two matching conditions union to 2*M^2 - M.
lemma card_pairAset (M : ℕ) : (pairAset M).card = 2 * M ^ 2 - M := by
  classical
  let S1 : Finset (Fin 4 → Fin M) := Finset.univ.filter (fun p => p 0 = p 2 ∧ p 1 = p 3)
  let S2 : Finset (Fin 4 → Fin M) := Finset.univ.filter (fun p => p 0 = p 3 ∧ p 1 = p 2)
  have hU : pairAset M = S1 ∪ S2 := by
    ext p; simp [pairAset, pairA, S1, S2]
  have hcard1 : S1.card = M ^ 2 := by
    let e1 : {p : Fin 4 → Fin M // p 0 = p 2 ∧ p 1 = p 3} ≃ (Fin M × Fin M) :=
      { toFun := fun p => (p.1 0, p.1 1)
        invFun := fun q => ⟨quad q.1 q.2 q.1 q.2, by simp [quad]⟩
        left_inv := by
          intro p
          apply Subtype.ext
          funext i
          fin_cases i <;> simp [quad, p.2.1, p.2.2]
        right_inv := by
          rintro ⟨a, b⟩
          simp [quad] }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 2 ∧ p 1 = p 3} = M ^ 2 := by
      rw [Fintype.card_congr e1]
      simp [pow_two]
    rw [← Fintype.card_subtype]
    exact hc
  have hcard2 : S2.card = M ^ 2 := by
    let e2 : {p : Fin 4 → Fin M // p 0 = p 3 ∧ p 1 = p 2} ≃ (Fin M × Fin M) :=
      { toFun := fun p => (p.1 0, p.1 1)
        invFun := fun q => ⟨quad q.1 q.2 q.2 q.1, by simp [quad]⟩
        left_inv := by
          intro p
          apply Subtype.ext
          funext i
          fin_cases i <;> simp [quad, p.2.1, p.2.2]
        right_inv := by
          rintro ⟨a, b⟩
          simp [quad] }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 3 ∧ p 1 = p 2} = M ^ 2 := by
      rw [Fintype.card_congr e2]
      simp [pow_two]
    rw [← Fintype.card_subtype]
    exact hc
  have hcardI : (S1 ∩ S2).card = M := by
    let eI : {p : Fin 4 → Fin M // p 0 = p 2 ∧ p 1 = p 3 ∧ (p 0 = p 3 ∧ p 1 = p 2)} ≃ Fin M :=
      { toFun := fun p => p.1 0
        invFun := fun a => ⟨fun _ => a, by simp⟩
        left_inv := by
          intro p
          apply Subtype.ext
          funext i
          fin_cases i <;> simp_all
          all_goals omega
        right_inv := by intro a; simp }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 2 ∧ p 1 = p 3 ∧ (p 0 = p 3 ∧ p 1 = p 2)} = M := by
      rw [Fintype.card_congr eI]
      simp
    have hI : S1 ∩ S2 = Finset.univ.filter (fun p : Fin 4 → Fin M => p 0 = p 2 ∧ p 1 = p 3 ∧ (p 0 = p 3 ∧ p 1 = p 2)) := by
      ext p; simp [S1, S2, and_assoc]
    rw [hI, ← Fintype.card_subtype]
    exact hc
  rw [hU]
  have h := Finset.card_union_add_card_inter S1 S2
  rw [hcard1, hcard2, hcardI] at h
  omega

end T1642

namespace T1642

lemma zeroSum_sigB_iff (M : ℕ) (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (∑ i, if idx i = j then coeff sigB i else 0) = 0) ↔
      (idx 0 = idx 1 ∧ idx 3 = idx 2) ∨
      (idx 0 = idx 2 ∧ idx 3 = idx 1) := by
  simp only [coeff_sigB, Fin.sum_univ_four]
  constructor
  · intro h
    have h0 := h (idx 0); have h1 := h (idx 1); have h2 := h (idx 2); have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h01, h32⟩ | ⟨h02, h31⟩)
    · intro j
      rw [← h01, ← h32]
      by_cases e0 : idx 0 = j <;> by_cases e2 : idx 2 = j <;> simp [e0, e2] <;> omega
    · intro j
      rw [← h02, ← h31]
      by_cases e0 : idx 0 = j <;> by_cases e1 : idx 1 = j <;> simp [e0, e1] <;> omega

lemma zeroSum_sigC_iff (M : ℕ) (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (∑ i, if idx i = j then coeff sigC i else 0) = 0) ↔
      (idx 0 = idx 1 ∧ idx 2 = idx 3) ∨
      (idx 0 = idx 3 ∧ idx 2 = idx 1) := by
  simp only [coeff_sigC, Fin.sum_univ_four]
  constructor
  · intro h
    have h0 := h (idx 0); have h1 := h (idx 1); have h2 := h (idx 2); have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h01, h23⟩ | ⟨h03, h21⟩)
    · intro j
      rw [← h01, ← h23]
      by_cases e0 : idx 0 = j <;> by_cases e2 : idx 2 = j <;> simp [e0, e2] <;> omega
    · intro j
      rw [← h03, ← h21]
      by_cases e0 : idx 0 = j <;> by_cases e1 : idx 1 = j <;> simp [e0, e1] <;> omega

/-- The full index zero-sum condition implies the coefficient sum is zero. -/
lemma sum_coeff_eq_zero_of_zeroSum {M m : ℕ} (a : Fin m → Fin 2) (idx : Fin m → Fin M)
    (h : ∀ j : Fin M, (∑ i, if idx i = j then coeff a i else 0) = 0) :
    (∑ i, coeff a i) = 0 := by
  classical
  have h2 : (∑ j : Fin M, ∑ i, if idx i = j then coeff a i else 0) = 0 := by
    apply Finset.sum_eq_zero
    intro j _
    exact h j
  have h3 : (∑ j : Fin M, ∑ i, if idx i = j then coeff a i else 0) = ∑ i, coeff a i := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    simp
  rw [← h3]
  exact h2
end T1642

namespace T1642

def pairB (M : ℕ) (p : Fin 4 → Fin M) : Prop :=
  (p 0 = p 1 ∧ p 3 = p 2) ∨ (p 0 = p 2 ∧ p 3 = p 1)

noncomputable def pairBset (M : ℕ) : Finset (Fin 4 → Fin M) := by
  classical exact Finset.univ.filter (pairB M)

lemma card_pairBset (M : ℕ) : (pairBset M).card = 2 * M ^ 2 - M := by
  classical
  let S1 : Finset (Fin 4 → Fin M) := Finset.univ.filter (fun p => p 0 = p 1 ∧ p 3 = p 2)
  let S2 : Finset (Fin 4 → Fin M) := Finset.univ.filter (fun p => p 0 = p 2 ∧ p 3 = p 1)
  have hU : pairBset M = S1 ∪ S2 := by ext p; simp [pairBset, pairB, S1, S2]
  have hcard1 : S1.card = M ^ 2 := by
    let e1 : {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 3 = p 2} ≃ (Fin M × Fin M) :=
      { toFun := fun p => (p.1 0, p.1 3)
        invFun := fun q => ⟨quad q.1 q.1 q.2 q.2, by simp [quad]⟩
        left_inv := by
          intro p; apply Subtype.ext; funext i; fin_cases i <;> simp_all [quad] <;> omega
        right_inv := by rintro ⟨a,b⟩; simp [quad] }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 3 = p 2} = M ^ 2 := by
      rw [Fintype.card_congr e1]; simp [pow_two]
    rw [← Fintype.card_subtype]; exact hc
  have hcard2 : S2.card = M ^ 2 := by
    let e2 : {p : Fin 4 → Fin M // p 0 = p 2 ∧ p 3 = p 1} ≃ (Fin M × Fin M) :=
      { toFun := fun p => (p.1 0, p.1 3)
        invFun := fun q => ⟨quad q.1 q.2 q.1 q.2, by simp [quad]⟩
        left_inv := by
          intro p; apply Subtype.ext; funext i; fin_cases i <;> simp_all [quad] <;> omega
        right_inv := by rintro ⟨a,b⟩; simp [quad] }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 2 ∧ p 3 = p 1} = M ^ 2 := by
      rw [Fintype.card_congr e2]; simp [pow_two]
    rw [← Fintype.card_subtype]; exact hc
  have hcardI : (S1 ∩ S2).card = M := by
    let eI : {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 3 = p 2 ∧ (p 0 = p 2 ∧ p 3 = p 1)} ≃ Fin M :=
      { toFun := fun p => p.1 0
        invFun := fun a => ⟨fun _ => a, by simp⟩
        left_inv := by intro p; apply Subtype.ext; funext i; fin_cases i <;> simp_all; all_goals omega
        right_inv := by intro a; simp }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 3 = p 2 ∧ (p 0 = p 2 ∧ p 3 = p 1)} = M := by
      rw [Fintype.card_congr eI]; simp
    have hI : S1 ∩ S2 = Finset.univ.filter (fun p : Fin 4 → Fin M => p 0 = p 1 ∧ p 3 = p 2 ∧ (p 0 = p 2 ∧ p 3 = p 1)) := by
      ext p; simp [S1, S2, and_assoc]
    rw [hI, ← Fintype.card_subtype]; exact hc
  rw [hU]
  have h := Finset.card_union_add_card_inter S1 S2
  rw [hcard1, hcard2, hcardI] at h
  omega

def pairC (M : ℕ) (p : Fin 4 → Fin M) : Prop :=
  (p 0 = p 1 ∧ p 2 = p 3) ∨ (p 0 = p 3 ∧ p 2 = p 1)

noncomputable def pairCset (M : ℕ) : Finset (Fin 4 → Fin M) := by
  classical exact Finset.univ.filter (pairC M)

lemma card_pairCset (M : ℕ) : (pairCset M).card = 2 * M ^ 2 - M := by
  classical
  let S1 : Finset (Fin 4 → Fin M) := Finset.univ.filter (fun p => p 0 = p 1 ∧ p 2 = p 3)
  let S2 : Finset (Fin 4 → Fin M) := Finset.univ.filter (fun p => p 0 = p 3 ∧ p 2 = p 1)
  have hU : pairCset M = S1 ∪ S2 := by ext p; simp [pairCset, pairC, S1, S2]
  have hcard1 : S1.card = M ^ 2 := by
    let e1 : {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 2 = p 3} ≃ (Fin M × Fin M) :=
      { toFun := fun p => (p.1 0, p.1 2)
        invFun := fun q => ⟨quad q.1 q.1 q.2 q.2, by simp [quad]⟩
        left_inv := by
          intro p; apply Subtype.ext; funext i; fin_cases i <;> simp_all [quad] <;> omega
        right_inv := by rintro ⟨a,b⟩; simp [quad] }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 2 = p 3} = M ^ 2 := by
      rw [Fintype.card_congr e1]; simp [pow_two]
    rw [← Fintype.card_subtype]; exact hc
  have hcard2 : S2.card = M ^ 2 := by
    let e2 : {p : Fin 4 → Fin M // p 0 = p 3 ∧ p 2 = p 1} ≃ (Fin M × Fin M) :=
      { toFun := fun p => (p.1 0, p.1 2)
        invFun := fun q => ⟨quad q.1 q.2 q.2 q.1, by simp [quad]⟩
        left_inv := by
          intro p; apply Subtype.ext; funext i; fin_cases i <;> simp_all [quad] <;> omega
        right_inv := by rintro ⟨a,b⟩; simp [quad] }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 3 ∧ p 2 = p 1} = M ^ 2 := by
      rw [Fintype.card_congr e2]; simp [pow_two]
    rw [← Fintype.card_subtype]; exact hc
  have hcardI : (S1 ∩ S2).card = M := by
    let eI : {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 2 = p 3 ∧ (p 0 = p 3 ∧ p 2 = p 1)} ≃ Fin M :=
      { toFun := fun p => p.1 0
        invFun := fun a => ⟨fun _ => a, by simp⟩
        left_inv := by intro p; apply Subtype.ext; funext i; fin_cases i <;> simp_all; all_goals omega
        right_inv := by intro a; simp }
    have hc : Fintype.card {p : Fin 4 → Fin M // p 0 = p 1 ∧ p 2 = p 3 ∧ (p 0 = p 3 ∧ p 2 = p 1)} = M := by
      rw [Fintype.card_congr eI]; simp
    have hI : S1 ∩ S2 = Finset.univ.filter (fun p : Fin 4 → Fin M => p 0 = p 1 ∧ p 2 = p 3 ∧ (p 0 = p 3 ∧ p 2 = p 1)) := by
      ext p; simp [S1, S2, and_assoc]
    rw [hI, ← Fintype.card_subtype]; exact hc
  rw [hU]
  have h := Finset.card_union_add_card_inter S1 S2
  rw [hcard1, hcard2, hcardI] at h
  omega

end T1642

namespace T1642

noncomputable def SA (M : ℕ) : Finset (Pat M 4) := by
  classical
  exact Finset.univ.filter (fun p => p.2 = sigA ∧
    ∀ j : Fin M, (∑ i, if p.1 i = j then coeff sigA i else 0) = 0)

noncomputable def SB (M : ℕ) : Finset (Pat M 4) := by
  classical
  exact Finset.univ.filter (fun p => p.2 = sigB ∧
    ∀ j : Fin M, (∑ i, if p.1 i = j then coeff sigB i else 0) = 0)

noncomputable def SC (M : ℕ) : Finset (Pat M 4) := by
  classical
  exact Finset.univ.filter (fun p => p.2 = sigC ∧
    ∀ j : Fin M, (∑ i, if p.1 i = j then coeff sigC i else 0) = 0)

lemma SA_eq_image (M : ℕ) :
    SA M = (pairAset M).image (fun idx : Fin 4 → Fin M => (idx, sigA)) := by
  classical
  ext p
  constructor
  · intro hp
    simp only [SA, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    rcases hp with ⟨hs, hz⟩
    refine Finset.mem_image.mpr ⟨p.1, ?_, ?_⟩
    · simp only [pairAset, Finset.mem_filter, Finset.mem_univ, true_and]
      exact (zeroSum_sigA_iff M p.1).mp (by simpa [hs] using hz)
    · ext <;> simp [hs]
  · intro hp
    rcases Finset.mem_image.mp hp with ⟨idx, hidx, rfl⟩
    simp only [SA, Finset.mem_filter, Finset.mem_univ, true_and]
    exact (zeroSum_sigA_iff M idx).mpr (by simpa [pairAset, pairA] using hidx)

lemma SB_eq_image (M : ℕ) :
    SB M = (pairBset M).image (fun idx : Fin 4 → Fin M => (idx, sigB)) := by
  classical
  ext p
  constructor
  · intro hp
    simp only [SB, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    rcases hp with ⟨hs, hz⟩
    refine Finset.mem_image.mpr ⟨p.1, ?_, ?_⟩
    · simp only [pairBset, Finset.mem_filter, Finset.mem_univ, true_and]
      exact (zeroSum_sigB_iff M p.1).mp (by simpa [hs] using hz)
    · ext <;> simp [hs]
  · intro hp
    rcases Finset.mem_image.mp hp with ⟨idx, hidx, rfl⟩
    simp only [SB, Finset.mem_filter, Finset.mem_univ, true_and]
    exact (zeroSum_sigB_iff M idx).mpr (by simpa [pairBset, pairB] using hidx)

lemma SC_eq_image (M : ℕ) :
    SC M = (pairCset M).image (fun idx : Fin 4 → Fin M => (idx, sigC)) := by
  classical
  ext p
  constructor
  · intro hp
    simp only [SC, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    rcases hp with ⟨hs, hz⟩
    refine Finset.mem_image.mpr ⟨p.1, ?_, ?_⟩
    · simp only [pairCset, Finset.mem_filter, Finset.mem_univ, true_and]
      exact (zeroSum_sigC_iff M p.1).mp (by simpa [hs] using hz)
    · ext <;> simp [hs]
  · intro hp
    rcases Finset.mem_image.mp hp with ⟨idx, hidx, rfl⟩
    simp only [SC, Finset.mem_filter, Finset.mem_univ, true_and]
    exact (zeroSum_sigC_iff M idx).mpr (by simpa [pairCset, pairC] using hidx)

lemma card_SA (M : ℕ) : (SA M).card = 2 * M ^ 2 - M := by
  rw [SA_eq_image, Finset.card_image_of_injective _ (by intro a b h; exact congrArg Prod.fst h)]
  exact card_pairAset M

lemma card_SB (M : ℕ) : (SB M).card = 2 * M ^ 2 - M := by
  rw [SB_eq_image, Finset.card_image_of_injective _ (by intro a b h; exact congrArg Prod.fst h)]
  exact card_pairBset M

lemma card_SC (M : ℕ) : (SC M).card = 2 * M ^ 2 - M := by
  rw [SC_eq_image, Finset.card_image_of_injective _ (by intro a b h; exact congrArg Prod.fst h)]
  exact card_pairCset M

end T1642

namespace T1642

lemma sigA_ne_sigB : sigA ≠ sigB := by decide
lemma sigA_ne_sigC : sigA ≠ sigC := by decide
lemma sigB_ne_sigC : sigB ≠ sigC := by decide

lemma closedSet4_eq (M : ℕ) :
    closedSet M 4 = (SA M ∪ SB M) ∪ SC M := by
  classical
  ext p
  constructor
  · intro hp
    simp only [closedSet, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    rcases hp with ⟨hprod, hzero⟩
    have hsum := sum_coeff_eq_zero_of_zeroSum p.2 p.1 hzero
    rcases sign4_class_test p.2 hprod hsum with hs | hs | hs
    · have hz : ∀ j : Fin M, (∑ i, if p.1 i = j then coeff sigA i else 0) = 0 := by
        simpa [hs] using hzero
      simp [SA, hs, hz]
    · have hz : ∀ j : Fin M, (∑ i, if p.1 i = j then coeff sigB i else 0) = 0 := by
        simpa [hs] using hzero
      simp [SB, hs, hz]
    · have hz : ∀ j : Fin M, (∑ i, if p.1 i = j then coeff sigC i else 0) = 0 := by
        simpa [hs] using hzero
      simp [SC, hs, hz]
  · intro hp
    rcases (by simpa using hp : p ∈ SA M ∨ p ∈ SB M ∨ p ∈ SC M) with hp | hp | hp
    · have hA := (Finset.mem_filter.mp hp).2
      rcases hA with ⟨hs, hz⟩
      simp only [closedSet, Finset.mem_filter, Finset.mem_univ, true_and, freeClosed]
      constructor
      · rw [hs]; exact prod_sigA
      · simpa [hs] using hz
    · have hB := (Finset.mem_filter.mp hp).2
      rcases hB with ⟨hs, hz⟩
      simp only [closedSet, Finset.mem_filter, Finset.mem_univ, true_and, freeClosed]
      constructor
      · rw [hs]; exact prod_sigB
      · simpa [hs] using hz
    · have hC := (Finset.mem_filter.mp hp).2
      rcases hC with ⟨hs, hz⟩
      simp only [closedSet, Finset.mem_filter, Finset.mem_univ, true_and, freeClosed]
      constructor
      · rw [hs]; exact prod_sigC
      · simpa [hs] using hz

lemma disjoint_SA_SB (M : ℕ) : Disjoint (SA M) (SB M) := by
  rw [Finset.disjoint_left]
  intro p hpA hpB
  have hA := (Finset.mem_filter.mp hpA).2.1
  have hB := (Finset.mem_filter.mp hpB).2.1
  exact sigA_ne_sigB (hA.symm.trans hB)

lemma disjoint_SA_SC (M : ℕ) : Disjoint (SA M) (SC M) := by
  rw [Finset.disjoint_left]
  intro p hpA hpC
  have hA := (Finset.mem_filter.mp hpA).2.1
  have hC := (Finset.mem_filter.mp hpC).2.1
  exact sigA_ne_sigC (hA.symm.trans hC)

lemma disjoint_SB_SC (M : ℕ) : Disjoint (SB M) (SC M) := by
  rw [Finset.disjoint_left]
  intro p hpB hpC
  have hB := (Finset.mem_filter.mp hpB).2.1
  have hC := (Finset.mem_filter.mp hpC).2.1
  exact sigB_ne_sigC (hB.symm.trans hC)

theorem closedSet4_card (M : ℕ) :
    (closedSet M 4).card = 6 * M ^ 2 - 3 * M := by
  classical
  have hAB : Disjoint (SA M) (SB M) := disjoint_SA_SB M
  have hABC : Disjoint (SA M ∪ SB M) (SC M) := by
    rw [Finset.disjoint_left]
    intro p hp hpC
    rcases Finset.mem_union.mp hp with hpA | hpB
    · exact (Finset.disjoint_left.mp (disjoint_SA_SC M)) hpA hpC
    · exact (Finset.disjoint_left.mp (disjoint_SB_SC M)) hpB hpC
  rw [closedSet4_eq, Finset.card_union_of_disjoint hABC, Finset.card_union_of_disjoint hAB,
      card_SA, card_SB, card_SC]
  omega

end T1642

namespace T1642

def sPlus2 : Fin 2 → Fin 2 := fun _ => 0
def sMinus2 : Fin 2 → Fin 2 := fun _ => 1

lemma coeff2_plus (i : Fin 2) : coeff (m := 2) sPlus2 i = 1 := by
  revert i; decide
lemma coeff2_minus0 : coeff (m := 2) sMinus2 0 = 1 := by decide
lemma coeff2_minus1 : coeff (m := 2) sMinus2 1 = -1 := by decide
lemma prod2_plus : (∏ i : Fin 2, sval (sPlus2 i)) = 1 := by decide
lemma prod2_minus : (∏ i : Fin 2, sval (sMinus2 i)) = 1 := by decide

lemma zeroSum_plus2_false (M : ℕ) (idx : Fin 2 → Fin M) :
    ¬ (∀ j : Fin M, (∑ i, if idx i = j then coeff sPlus2 i else 0) = 0) := by
  intro h
  have h0 := h (idx 0)
  simp only [coeff2_plus, Fin.sum_univ_two, ↓reduceIte] at h0
  split at h0 <;> omega

lemma zeroSum_minus2_iff (M : ℕ) (idx : Fin 2 → Fin M) :
    (∀ j : Fin M, (∑ i, if idx i = j then coeff sMinus2 i else 0) = 0) ↔ idx 0 = idx 1 := by
  simp only [coeff2_minus0, coeff2_minus1, Fin.sum_univ_two]
  constructor
  · intro h
    have h0 := h (idx 0)
    simp only [↓reduceIte] at h0
    omega
  · intro h j
    by_cases e0 : idx 0 = j
    · have e1 : idx 1 = j := by simpa [h] using e0
      simp [e0, e1]
    · have e1 : idx 1 ≠ j := by simpa [h] using e0
      simp [e0, e1]

lemma pairEq2_card (M : ℕ) :
    (Finset.univ.filter (fun idx : Fin 2 → Fin M => idx 0 = idx 1)).card = M := by
  classical
  let e : {p : Fin 2 → Fin M // p 0 = p 1} ≃ Fin M :=
    { toFun := fun p => p.1 0
      invFun := fun a => ⟨fun _ => a, rfl⟩
      left_inv := by intro p; apply Subtype.ext; funext i; fin_cases i <;> simp [p.2]
      right_inv := by intro a; rfl }
  have hc : Fintype.card {p : Fin 2 → Fin M // p 0 = p 1} = M := by
    rw [Fintype.card_congr e]; simp
  rw [← Fintype.card_subtype]; exact hc

lemma zeroSum_two_coeffs_one (M : ℕ) (a : Fin 2 → Fin 2)
    (ha : ∀ i, coeff (m := 2) a i = 1) (idx : Fin 2 → Fin M) :
    ¬ (∀ j : Fin M, (∑ i, if idx i = j then coeff a i else 0) = 0) := by
  intro h
  have h0 := h (idx 0)
  simp only [ha, Fin.sum_univ_two, ↓reduceIte] at h0
  split at h0 <;> omega

lemma zeroSum_two_coeffs_sign (M : ℕ) (a : Fin 2 → Fin 2)
    (h0c : coeff (m := 2) a 0 = 1) (h1c : coeff (m := 2) a 1 = -1)
    (idx : Fin 2 → Fin M) :
    (∀ j : Fin M, (∑ i, if idx i = j then coeff a i else 0) = 0) ↔ idx 0 = idx 1 := by
  simp only [h0c, h1c, Fin.sum_univ_two]
  constructor
  · intro h
    have h0 := h (idx 0)
    simp only [↓reduceIte] at h0
    omega
  · intro h j
    by_cases e0 : idx 0 = j
    · have e1 : idx 1 = j := by simpa [h] using e0
      simp [e0, e1]
    · have e1 : idx 1 ≠ j := by simpa [h] using e0
      simp [e0, e1]

lemma closedSet2_eq (M : ℕ) :
    closedSet M 2 = (Finset.univ.filter (fun idx : Fin 2 → Fin M => idx 0 = idx 1)).image
      (fun idx => (idx, sMinus2)) := by
  classical
  ext p
  constructor
  · intro hp
    simp only [closedSet, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    rcases hp with ⟨hprod, hzero⟩
    rcases sign2_class_test p.2 hprod with hs | hs
    · have hz := hzero
      rw [hs] at hz
      have hc : ∀ i, coeff (m := 2) (fun _ : Fin 2 => (0 : Fin 2)) i = 1 := by
        intro i; revert i; decide
      exact False.elim (zeroSum_two_coeffs_one M (fun _ : Fin 2 => 0) hc p.1 hz)
    · have hz := hzero
      rw [hs] at hz
      have h0c : coeff (m := 2) (fun _ : Fin 2 => (1 : Fin 2)) 0 = 1 := by decide
      have h1c : coeff (m := 2) (fun _ : Fin 2 => (1 : Fin 2)) 1 = -1 := by decide
      have hidx : p.1 0 = p.1 1 :=
        (zeroSum_two_coeffs_sign M (fun _ : Fin 2 => 1) h0c h1c p.1).mp hz
      refine Finset.mem_image.mpr ⟨p.1, ?_, ?_⟩
      · simp only [Finset.mem_filter, Finset.mem_univ, true_and]; exact hidx
      · ext <;> simp [hs, sMinus2]
  · intro hp
    rcases Finset.mem_image.mp hp with ⟨idx, hidx, rfl⟩
    simp only [closedSet, Finset.mem_filter, Finset.mem_univ, true_and, freeClosed]
    constructor
    · exact prod2_minus
    · exact (zeroSum_minus2_iff M idx).mpr (by simpa using hidx)

theorem closedSet2_card (M : ℕ) : (closedSet M 2).card = M := by
  rw [closedSet2_eq]
  rw [Finset.card_image_of_injective _ (by intro a b h; exact congrArg Prod.fst h)]
  exact pairEq2_card M

/-- The normalized pattern-count constants c₁ and c₂ from the task (both 1):
the exact cardinalities are M·c₁ and (6M²−3M)·c₂. -/
def c1 : ℕ := 1
def c2 : ℕ := 1
lemma c1_eq_one : c1 = 1 := rfl
lemma c2_eq_one : c2 = 1 := rfl
lemma closedSet2_card_c1 (M : ℕ) : (closedSet M 2).card = M * c1 := by
  rw [closedSet2_card, c1, mul_one]
lemma closedSet4_card_c2 (M : ℕ) :
    (closedSet M 4).card = (6 * M ^ 2 - 3 * M) * c2 := by
  rw [closedSet4_card, c2, mul_one]

end T1642

namespace T1642
open T1604 T1598
variable {G : Type*} [AddCommGroup G]

/-- Explicit form of Z-linear independence for a finite jump table. -/
def ZLinearIndependent {M : ℕ} (J : Fin M → G) : Prop :=
  ∀ c : Fin M → ℤ, (∑ j : Fin M, c j • J j) = 0 → ∀ j : Fin M, c j = 0

/-- W is Z-linearly independent from all jump values (no nonzero multiple of W
lies in the Z-span of the jump table). -/
def ZIndependentWithW {M : ℕ} (J : Fin M → G) (W : G) : Prop :=
  ∀ (c : Fin M → ℤ) (z : ℤ), z ≠ 0 → z • W + ∑ j : Fin M, c j • J j ≠ 0

lemma signed_sum_by_index (M : ℕ) (idx : ℕ → Fin M) (v : ℕ → ℤ) (J : Fin M → G)
    (m : ℕ) :
    (∑ i ∈ Finset.range m, v i • J (idx i)) =
      ∑ j : Fin M, (∑ i ∈ Finset.range m, if idx i = j then v i else 0) • J j := by
  have hpt : ∀ i, v i • J (idx i) =
      ∑ j : Fin M, (if idx i = j then v i else 0) • J j := by
    intro i
    rw [Finset.sum_eq_single (idx i)]
    · simp
    · intro j _ hj; simp [Ne.symm hj]
    · simp
  calc
    (∑ i ∈ Finset.range m, v i • J (idx i))
        = ∑ i ∈ Finset.range m, ∑ j : Fin M, (if idx i = j then v i else 0) • J j := by
            apply Finset.sum_congr rfl; intro i _; exact hpt i
    _ = ∑ j : Fin M, ∑ i ∈ Finset.range m, (if idx i = j then v i else 0) • J j := Finset.sum_comm
    _ = ∑ j : Fin M, (∑ i ∈ Finset.range m, if idx i = j then v i else 0) • J j := by
            apply Finset.sum_congr rfl; intro j _
            rw [Finset.sum_smul]

lemma suffixProd_cast_zmod2 (a : ℕ → ℤ) (ha : ∀ i, a i = 1 ∨ a i = -1)
    (i k : ℕ) : ((suffixProd a i k : ℤ) : ZMod 2) = 1 := by
  classical
  rw [suffixProd]
  push_cast
  apply Finset.prod_eq_one
  intro j hj
  rcases ha j with h | h <;> simp [h]

lemma odd_signed_sum_ne_zero {M : ℕ} (J : Fin M → G) (hJ : ZLinearIndependent J)
    {m : ℕ} (hm : Odd m) (a : ℕ → ℤ) (ha : ∀ i, a i = 1 ∨ a i = -1)
    (idx : ℕ → Fin M) :
    (∑ i ∈ Finset.range m, suffixProd a i m • J (idx i)) ≠ 0 := by
  classical
  intro hT
  let c : Fin M → ℤ := fun j => ∑ i ∈ Finset.range m, if idx i = j then suffixProd a i m else 0
  have hsum : (∑ j : Fin M, c j • J j) = 0 := by
    rw [← hT]
    exact (signed_sum_by_index M idx (fun i => suffixProd a i m) J m).symm
  have hc0 : ∀ j : Fin M, c j = 0 := hJ c hsum
  have hs1 : (∑ j : Fin M, c j) = 0 := by simp [hc0]
  have hs2 : (∑ j : Fin M, c j) = ∑ i ∈ Finset.range m, suffixProd a i m := by
    unfold c
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.sum_eq_single (idx i)]
    · simp
    · intro j _ hj; simp [Ne.symm hj]
    · simp
  have hsumv : (∑ i ∈ Finset.range m, suffixProd a i m) = 0 := by
    rw [← hs2]; exact hs1
  have hcast : ((∑ i ∈ Finset.range m, suffixProd a i m : ℤ) : ZMod 2) = (m : ZMod 2) := by
    push_cast
    calc (∑ i ∈ Finset.range m, ((suffixProd a i m : ℤ) : ZMod 2))
        = ∑ i ∈ Finset.range m, (1 : ZMod 2) := by
            apply Finset.sum_congr rfl
            intro i _
            exact suffixProd_cast_zmod2 a ha i m
      _ = (m : ZMod 2) := by simp
  have hmz : (m : ZMod 2) = 1 := by
    rcases hm with ⟨k, hk⟩
    rw [hk]
    push_cast
    have h2 : (2 : ZMod 2) = 0 := by decide
    rw [h2, zero_mul, zero_add]
  have hbad : ((0 : ℤ) : ZMod 2) = 1 := by
    calc ((0 : ℤ) : ZMod 2) = ((∑ i ∈ Finset.range m, suffixProd a i m : ℤ) : ZMod 2) := by
            rw [hsumv]
      _ = (m : ZMod 2) := hcast
      _ = 1 := hmz
  norm_num at hbad

end T1642

namespace T1642
open T1604 T1598
variable {G : Type*} [AddCommGroup G]

/-- No odd class-return: odd number of signed jump steps cannot return to the
starting class when the jump values are Z-linearly independent and W is
Z-linearly independent from the jump span (the sign-flipped branch of the
closure condition is excluded by the latter hypothesis). -/
theorem no_odd_class_return {M : ℕ} (J : Fin M → G) (hJ : ZLinearIndependent J)
    {m : ℕ} (hm : Odd m) (a : ℕ → ℤ) (ha : ∀ i, a i = 1 ∨ a i = -1)
    (idx : ℕ → Fin M) (W : ℕ → G)
    (hstep : ∀ i < m, W (i + 1) = a i • (W i + J (idx i)))
    (hW : ZIndependentWithW J (W 0)) :
    ¬ SameClass (W m) (W 0) := by
  classical
  intro hsame
  let T : G := ∑ i ∈ Finset.range m, suffixProd a i m • J (idx i)
  let cvec : Fin M → ℤ := fun j => ∑ i ∈ Finset.range m,
    if idx i = j then suffixProd a i m else 0
  have hTrep : T = ∑ j : Fin M, cvec j • J j := by
    unfold T cvec
    exact signed_sum_by_index M idx (fun i => suffixProd a i m) J m
  have hOddT : T ≠ 0 := by
    unfold T
    exact odd_signed_sum_ne_zero J hJ hm a ha idx
  have hs := suffixProd_unit a ha m
  rcases (lagk_sameClass_iff a (fun i => J (idx i)) W hstep).mp hsame with ⟨c, hc, hzero⟩
  change (suffixProd a 0 m - c) • W 0 + T = 0 at hzero
  rcases hc with hc | hc <;> rcases hs with hs | hs
  · -- c=1, s=1
    rw [hc, hs] at hzero
    apply hOddT
    simpa using hzero
  · -- c=1, s=-1: -2W + T = 0; negate and use hW with -cvec
    rw [hc, hs] at hzero
    have hneg : (2 : ℤ) • W 0 + ∑ j : Fin M, (-cvec j) • J j = 0 := by
      have h' := congrArg Neg.neg hzero
      rw [hTrep] at h'
      rw [neg_add, ← Finset.sum_neg_distrib] at h'
      norm_num at h'
      simpa [neg_smul] using h'
    exact hW (fun j => -cvec j) 2 (by norm_num) hneg
  · -- c=-1, s=1: 2W + T = 0
    rw [hc, hs] at hzero
    exact hW cvec 2 (by norm_num) (by simpa [hTrep] using hzero)
  · -- c=-1, s=-1
    rw [hc, hs] at hzero
    apply hOddT
    simpa using hzero

end T1642
