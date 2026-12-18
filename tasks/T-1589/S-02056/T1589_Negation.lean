import Mathlib

/-!
# T-1450: Pollard rho collision-recovery algebra

Scalar model: let P have order r in a cyclic group.  The map x ↦ xP is a
bijection from the additive group `ZMod r` to <P>; write P=1 and Q=n for
Q=nP.  Thus aP+bQ = a+b*n in `ZMod r`.  All theorems below explicitly state
the collision equality and the nondegenerate denominator hypothesis; no
group structure beyond this scalar isomorphism is assumed.
-/

namespace T1589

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


/-- Sign-degenerate case: if b=s*b' then the sign collision reduces to a=s*a'. -/
theorem sign_degenerate_iff {s a b k a' b' : ZMod r} (hbb : b = s * b') :
    (a + b * k = s * (a' + b' * k)) ↔ a = s * a' := by
  subst b
  constructor
  · intro h
    linear_combination h
  · intro ha
    rw [ha]; ring

/-- With s=1 this reduces to the ordinary b=b' degenerate case. -/
theorem degenerate_from_sign {a b k a' b' : ZMod r} (hbb : b = b') :
    (a + b * k = a' + b' * k) ↔ a = a' := by
  simpa using sign_degenerate_iff (s := (1 : ZMod r)) (a := a) (b := b) (k := k) (a' := a') (b' := b') (by simpa using hbb)

end T1589
