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
