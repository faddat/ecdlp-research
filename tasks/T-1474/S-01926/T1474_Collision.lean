import Mathlib

/-!
# T-1450: Pollard rho collision-recovery algebra

Scalar model: let P have order r in a cyclic group.  The map x ↦ xP is a
bijection from the additive group `ZMod r` to <P>; write P=1 and Q=n for
Q=nP.  Thus aP+bQ = a+b*n in `ZMod r`.  All theorems below explicitly state
the collision equality and the nondegenerate denominator hypothesis; no
group structure beyond this scalar isomorphism is assumed.
-/

namespace T1474

section
variable {r : ℕ} [Fact r.Prime]

/-- P is the scalar 1 in the ZMod r scalar model. -/
def Pscal : ZMod r := 1
/-- Q(n) = nP is n in the scalar model. -/
def Qscal (n : ZMod r) : ZMod r := n

theorem recover_unique {a b n a' b' : ZMod r}
    (hcoll : a + b * n = a' + b' * n) (hb : b ≠ b') :
    n = (a - a') / (b' - b) ∧
      ∀ m : ZMod r, a + b * m = a' + b' * m → m = n := by
  have hden : b' - b ≠ 0 := sub_ne_zero.mpr (Ne.symm hb)
  have key : (b' - b) * n = a - a' := by linear_combination -hcoll
  constructor
  · rw [eq_div_iff hden]
    simpa [mul_comm] using key
  · intro m hm
    have keym : (b' - b) * m = a - a' := by linear_combination -hm
    have hEq : (b' - b) * m = (b' - b) * n := by rw [keym, key]
    exact mul_left_cancel₀ hden hEq

theorem degenerate_all_iff {a b a' b' : ZMod r} (hbb : b = b') :
    (∀ m : ZMod r, a + b * m = a' + b' * m) ↔ a = a' := by
  subst b'
  constructor
  · intro h
    simpa using h 0
  · intro ha m
    rw [ha]

theorem degenerate_collision_iff {a b n a' b' : ZMod r} (hbb : b = b') :
    (a + b * n = a' + b' * n) ↔ a = a' := by
  subst b'
  constructor
  · intro h
    linear_combination h
  · intro ha
    rw [ha]

theorem sign_collision {ε a b n a' b' : ZMod r}
    (hcoll : a + b * n = ε * (a' + b' * n)) (hb : b ≠ ε * b') :
    n = (ε * a' - a) / (b - ε * b') := by
  have hden : b - ε * b' ≠ 0 := sub_ne_zero.mpr hb
  have key : (b - ε * b') * n = ε * a' - a := by linear_combination hcoll
  rw [eq_div_iff hden]
  simpa [mul_comm] using key

theorem negation_collision {a b n a' b' : ZMod r}
    (hcoll : a + b * n = -(a' + b' * n)) (hb : b ≠ -b') :
    n = (-(a + a')) / (b + b') := by
  have hcoll' : a + b * n = (-1 : ZMod r) * (a' + b' * n) := by simpa using hcoll
  have hb' : b ≠ (-1 : ZMod r) * b' := by simpa using hb
  have h := sign_collision (ε := (-1 : ZMod r)) hcoll' hb'
  convert h using 2 <;> ring

end

instance : Fact (Nat.Prime 101) := ⟨by decide⟩

-- numeric nondegenerate example in ZMod 101
theorem numeric_recover :
    (5 + 11 * 37 : ZMod 101) = 99 + 3 * 37 ∧
    (37 : ZMod 101) = ((5 : ZMod 101) - 99) / ((3 : ZMod 101) - 11) := by
  have hden : ((3 : ZMod 101) - 11) ≠ 0 := by decide
  constructor
  · decide
  · rw [eq_div_iff hden]
    decide

theorem numeric_negation :
    ((5 : ZMod 101) + 11 * 37 = -((9 : ZMod 101) + 5 * 37)) ∧
    (37 : ZMod 101) = (-(5 + 9)) / ((11 : ZMod 101) + 5) := by
  have hden : ((11 : ZMod 101) + 5) ≠ 0 := by decide
  constructor
  · decide
  · rw [eq_div_iff hden]
    decide

theorem numeric_degenerate :
    ((5 : ZMod 101) + 7 * 37 ≠ 99 + 7 * 37) := by decide


section GroupLevel
variable {r : ℕ} [Fact r.Prime]
variable {G : Type*} [AddCommGroup G] [Module (ZMod r) G]

/-- Explicit scalar-action hypothesis: the cyclic map a↦a•P is injective. -/
theorem group_recover (P Q : G) (a1 b1 a2 b2 n : ZMod r)
    (hQ : Q = n • P)
    (hcoll : a1 • P + b1 • Q = a2 • P + b2 • Q)
    (hfree : ∀ a b : ZMod r, a • P = b • P → a = b)
    (hb : b1 ≠ b2) :
    n = (a1 - a2) / (b2 - b1) ∧
      ∀ m : ZMod r, Q = m • P →
        a1 • P + b1 • Q = a2 • P + b2 • Q → m = n := by
  have hs : a1 + b1 * n = a2 + b2 * n := by
    apply hfree
    have h := hcoll
    rw [hQ] at h
    rw [add_smul, add_smul, ← smul_smul, ← smul_smul]
    exact h
  constructor
  · exact (recover_unique hs hb).1
  · intro m hQm hcollm
    have hm : a1 + b1 * m = a2 + b2 * m := by
      apply hfree
      have h := hcollm
      rw [hQm] at h
      rw [add_smul, add_smul, ← smul_smul, ← smul_smul]
      exact h
    exact ((recover_unique hm hb).2 n hs).symm

/-- Group-side degenerate case: b1=b2 and a1≠a2 has no solution. -/
theorem group_degenerate_none (P Q : G) (a1 b1 a2 b2 n : ZMod r)
    (hQ : Q = n • P)
    (hcoll : a1 • P + b1 • Q = a2 • P + b2 • Q)
    (hfree : ∀ a b : ZMod r, a • P = b • P → a = b)
    (hbb : b1 = b2) (ha : a1 ≠ a2) : False := by
  have hs : a1 + b1 * n = a2 + b2 * n := by
    apply hfree
    have h := hcoll
    rw [hQ] at h
    rw [add_smul, add_smul, ← smul_smul, ← smul_smul]
    exact h
  rw [hbb] at hs
  have : a1 = a2 := by
    linear_combination hs
  exact ha this

/-- Group-side degenerate case: if b1=b2 and a1=a2 the collision holds for all n. -/
theorem group_degenerate_all (P Q : G) (a1 b1 a2 b2 n : ZMod r)
    (_hQ : Q = n • P) (hbb : b1 = b2) (ha : a1 = a2) :
    a1 • P + b1 • Q = a2 • P + b2 • Q := by
  rw [hbb, ha]

end GroupLevel

end T1474
