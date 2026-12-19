import Mathlib.FieldTheory.Finite.Basic
import Mathlib.GroupTheory.OrderOfElement
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
# Negation-Map Pollard Rho: Sign-Case Collision-Recovery Algebra

Standalone Lean 4 + Mathlib formalization of the discrete-logarithm collision
recovery algebra used by negation-map Pollard rho walks in an abstract additive
abelian group `G` containing a point `P` of odd prime order `r` (`r ≠ 2`).

Given `Q = [n]P` and a signed collision `[a]P + [b]Q = s • ([c]P + [d]Q)` with
`s ∈ {+1, -1}`:
1. Over `ZMod r` with `Nat.Prime r` and `r ≠ 2`, `(2 : ZMod r) ≠ 0` and `(1 : ZMod r) ≠ -1`,
   so the negation sign action is nontrivial.
2. When `b - s * d ≠ 0` in `ZMod r`, `n` is uniquely determined by
   `n = (c * s - a) / (b - s * d)`, and conversely this `n` satisfies the collision.
3. When `b = s * d`:
   - if `c * s = a`, the collision holds identically for every `n : ZMod r` (zero information;
     at least two distinct scalars satisfy it);
   - if `c * s ≠ a`, no `n : ZMod r` satisfies the collision (inconsistent).
4. Both signs (`+1` and `-1`), both degenerate sub-cases, a complete trichotomy,
   a determinant separation lemma for ambiguous-sign collisions, and concrete numeric
   examples are proved in-file with no `sorry`, `axiom`, or `native_decide`.
-/

namespace NegationRecovery

/-! ## 1. Sign type and odd-prime characteristic lemmas -/

/-- Sign `s ∈ {+1, -1}` in a negation-map collision `[a]P + [b]Q = ±([c]P + [d]Q)`. -/
inductive Sign where
  | pos : Sign
  | neg : Sign
  deriving DecidableEq, Repr

namespace Sign

/-- Embed a sign into `ZMod r` (`pos ↦ 1`, `neg ↦ -1`). -/
def toZMod {r : ℕ} : Sign → ZMod r
  | pos => 1
  | neg => -1

/-- Action of a sign on an additive group `G` (`pos ↦ id`, `neg ↦ Neg.neg`). -/
def act {G : Type*} [Neg G] : Sign → G → G
  | pos, x => x
  | neg, x => -x

@[simp] lemma toZMod_pos {r : ℕ} : (Sign.pos.toZMod : ZMod r) = 1 := rfl
@[simp] lemma toZMod_neg {r : ℕ} : (Sign.neg.toZMod : ZMod r) = -1 := rfl
@[simp] lemma act_pos {G : Type*} [Neg G] (x : G) : Sign.pos.act x = x := rfl
@[simp] lemma act_neg {G : Type*} [Neg G] (x : G) : Sign.neg.act x = -x := rfl

lemma toZMod_sq {r : ℕ} (s : Sign) : (s.toZMod : ZMod r) ^ 2 = 1 := by
  cases s <;> simp

lemma toZMod_eq_one_or_neg_one {r : ℕ} (s : Sign) :
    (s.toZMod : ZMod r) = 1 ∨ (s.toZMod : ZMod r) = -1 := by
  cases s
  · exact Or.inl rfl
  · exact Or.inr rfl

end Sign

section OddPrime

variable {r : ℕ} [Fact (Nat.Prime r)]

/-- For a prime `r ≠ 2`, `2 ≠ 0` in `ZMod r` (characteristic is not 2). -/
lemma two_ne_zero_zmod (hr2 : r ≠ 2) : (2 : ZMod r) ≠ 0 := by
  intro h
  have hdvd : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp h
  have hp : Nat.Prime r := Fact.out
  rcases (Nat.dvd_prime Nat.prime_two).mp hdvd with h1 | h2
  · exact hp.ne_one h1
  · exact hr2 h2

/-- For a prime `r ≠ 2`, `1 ≠ -1` in `ZMod r`, so the negation map acts nontrivially. -/
lemma one_ne_neg_one_zmod (hr2 : r ≠ 2) : (1 : ZMod r) ≠ -1 := by
  intro h
  have h2 : (2 : ZMod r) = 0 := by
    calc
      (2 : ZMod r) = 1 + 1 := by norm_num
      _ = 1 + (-1) := by rw [← h]
      _ = 0 := by ring
  exact two_ne_zero_zmod hr2 h2

/-- `Sign.toZMod` is injective whenever `r ≠ 2` is prime. -/
lemma sign_toZMod_injective (hr2 : r ≠ 2) : Function.Injective (Sign.toZMod (r := r)) := by
  intro s₁ s₂ h
  cases s₁ <;> cases s₂
  · rfl
  · exact absurd h (one_ne_neg_one_zmod hr2)
  · exact absurd h.symm (one_ne_neg_one_zmod hr2)
  · rfl

/-- Over the field `ZMod r`, the square roots of `1` are precisely `+1` and `-1`. -/
lemma sq_eq_one_iff_zmod (s : ZMod r) : s ^ 2 = 1 ↔ s = 1 ∨ s = -1 := by
  constructor
  · intro h
    have hfac : (s - 1) * (s + 1) = 0 := by
      calc
        (s - 1) * (s + 1) = s ^ 2 - 1 := by ring
        _ = 0 := sub_eq_zero.mpr h
    rcases mul_eq_zero.mp hfac with h1 | h2
    · exact Or.inl (sub_eq_zero.mp h1)
    · exact Or.inr (eq_neg_of_add_eq_zero_left h2)
  · intro h
    rcases h with rfl | rfl <;> ring

/-- Every prime `r ≠ 2` satisfies `r ≥ 3`, giving at least two distinct elements in `ZMod r`. -/
lemma prime_ne_two_ge_three (hr2 : r ≠ 2) : 3 ≤ r := by
  have hge2 : 2 ≤ r := (Fact.out : Nat.Prime r).two_le
  omega

end OddPrime

/-! ## 2. Abstract additive group bridge (`addOrderOf P = r`) -/

section GroupBridge

variable {G : Type*} [AddCommGroup G]
variable {r : ℕ} [Fact (Nat.Prime r)]

/-- Scalar multiplication by `k : ZMod r` on an element `P : G` (via its canonical `ℕ` lift). -/
def zmodSmul (k : ZMod r) (P : G) : G := k.val • P

lemma zsmul_eq_zero_iff_zmod_eq_zero {P : G} (hP : addOrderOf P = r) (k : ℤ) :
    k • P = 0 ↔ (k : ZMod r) = 0 := by
  rw [← addOrderOf_dvd_iff_zsmul_eq_zero, hP, ZMod.intCast_zmod_eq_zero_iff_dvd]

lemma zsmul_eq_iff_zmod_eq {P : G} (hP : addOrderOf P = r) (k₁ k₂ : ℤ) :
    k₁ • P = k₂ • P ↔ (k₁ : ZMod r) = (k₂ : ZMod r) := by
  rw [← sub_eq_zero, sub_eq_add_neg, ← neg_zsmul, ← add_zsmul, ← sub_eq_add_neg,
      zsmul_eq_zero_iff_zmod_eq_zero hP, Int.cast_sub, sub_eq_zero]

lemma zmodSmul_eq_zsmul {P : G} (hP : addOrderOf P = r) (k : ℤ) :
    zmodSmul (r := r) (k : ZMod r) P = k • P := by
  unfold zmodSmul
  rw [← natCast_zsmul, zsmul_eq_iff_zmod_eq hP]
  simp

lemma zmodSmul_inj {P : G} (hP : addOrderOf P = r) {x y : ZMod r} :
    zmodSmul x P = zmodSmul y P ↔ x = y := by
  unfold zmodSmul
  rw [← natCast_zsmul, ← natCast_zsmul, zsmul_eq_iff_zmod_eq hP]
  simp

lemma zmodSmul_add {P : G} (hP : addOrderOf P = r) (x y : ZMod r) :
    zmodSmul (x + y) P = zmodSmul x P + zmodSmul y P := by
  have hx : zmodSmul x P = (x.val : ℤ) • P := (natCast_zsmul P x.val).symm
  have hy : zmodSmul y P = (y.val : ℤ) • P := (natCast_zsmul P y.val).symm
  rw [hx, hy, ← add_zsmul, ← zmodSmul_eq_zsmul hP]
  simp

lemma zmodSmul_neg {P : G} (hP : addOrderOf P = r) (x : ZMod r) :
    zmodSmul (-x) P = -(zmodSmul x P) := by
  have hx : zmodSmul x P = (x.val : ℤ) • P := (natCast_zsmul P x.val).symm
  rw [hx, ← neg_zsmul, ← zmodSmul_eq_zsmul hP]
  simp

lemma zmodSmul_mul {P : G} (hP : addOrderOf P = r) (x y : ZMod r) :
    zmodSmul (x * y) P = zmodSmul x (zmodSmul y P) := by
  unfold zmodSmul
  rw [← mul_nsmul', ← natCast_zsmul, ← natCast_zsmul, zsmul_eq_iff_zmod_eq hP]
  simp

lemma sign_act_zmodSmul {P : G} (hP : addOrderOf P = r) (s : Sign) (x : ZMod r) :
    s.act (zmodSmul x P) = zmodSmul (s.toZMod * x) P := by
  cases s
  · simp
  · simp [zmodSmul_neg hP]

/-- Exact equivalence between a signed group collision `[a]P + [b]Q = s • ([c]P + [d]Q)`
with `Q = [n]P` and the linear congruence `a + b * n = s * (c + d * n)` in `ZMod r`. -/
theorem group_collision_iff_zmod {P Q : G} (hP : addOrderOf P = r) {n : ZMod r}
    (hQ : Q = zmodSmul n P) (a b c d : ZMod r) (s : Sign) :
    zmodSmul a P + zmodSmul b Q = s.act (zmodSmul c P + zmodSmul d Q) ↔
      a + b * n = s.toZMod * (c + d * n) := by
  rw [hQ, ← zmodSmul_mul hP, ← zmodSmul_mul hP,
      ← zmodSmul_add hP, ← zmodSmul_add hP,
      sign_act_zmodSmul hP, zmodSmul_inj hP]

/-- Same equivalence stated directly with integer scalar multiples `k • P`. -/
theorem group_collision_zsmul_iff {P Q : G} (hP : addOrderOf P = r) {n : ℤ}
    (hQ : Q = n • P) (a b c d : ℤ) (s : Sign) :
    a • P + b • Q = s.act (c • P + d • Q) ↔
      (a : ZMod r) + (b : ZMod r) * (n : ZMod r) =
        s.toZMod * ((c : ZMod r) + (d : ZMod r) * (n : ZMod r)) := by
  have hQ' : Q = zmodSmul (n : ZMod r) P := by rw [hQ, zmodSmul_eq_zsmul hP]
  have ha : a • P = zmodSmul (a : ZMod r) P := (zmodSmul_eq_zsmul hP a).symm
  have hc : c • P = zmodSmul (c : ZMod r) P := (zmodSmul_eq_zsmul hP c).symm
  have hbQ : b • Q = zmodSmul (b : ZMod r) Q := by
    rw [hQ, ← mul_zsmul, ← zmodSmul_eq_zsmul hP, Int.cast_mul, zmodSmul_mul hP,
        zmodSmul_eq_zsmul hP]
  have hdQ : d • Q = zmodSmul (d : ZMod r) Q := by
    rw [hQ, ← mul_zsmul, ← zmodSmul_eq_zsmul hP, Int.cast_mul, zmodSmul_mul hP,
        zmodSmul_eq_zsmul hP]
  rw [ha, hbQ, hc, hdQ]
  exact group_collision_iff_zmod hP hQ' (a : ZMod r) (b : ZMod r) (c : ZMod r) (d : ZMod r) s

end GroupBridge

/-! ## 3. Core algebraic recovery, uniqueness, and degenerate-case classification -/

section RecoveryAlgebra

variable {r : ℕ} [Fact (Nat.Prime r)]

/-- Algebraic collision equation in `ZMod r`: `a + b * n = s * (c + d * n)`. -/
def CollisionEq (a b c d s n : ZMod r) : Prop :=
  a + b * n = s * (c + d * n)

/-- Rearrangement of the collision equation into `(b - s * d) * n = c * s - a`. -/
lemma collision_linear_iff (a b c d s n : ZMod r) :
    CollisionEq a b c d s n ↔ (b - s * d) * n = c * s - a := by
  unfold CollisionEq
  constructor
  · intro h
    calc
      (b - s * d) * n = (a + b * n) - s * (c + d * n) + (c * s - a) := by ring
      _ = s * (c + d * n) - s * (c + d * n) + (c * s - a) := by rw [h]
      _ = c * s - a := by ring
  · intro h
    calc
      a + b * n = (b - s * d) * n + a + s * d * n := by ring
      _ = (c * s - a) + a + s * d * n := by rw [h]
      _ = s * (c + d * n) := by ring

/-- Non-degenerate recovery formula over `ZMod r`:
if `a + b * n = s * (c + d * n)` and `b - s * d ≠ 0`, then `n = (c * s - a) / (b - s * d)`. -/
theorem recover_zmod {a b c d s n : ZMod r}
    (hcol : CollisionEq a b c d s n) (hden : b - s * d ≠ 0) :
    n = (c * s - a) / (b - s * d) := by
  have hlin : (b - s * d) * n = c * s - a := (collision_linear_iff a b c d s n).mp hcol
  exact eq_div_of_mul_eq hden (by rw [mul_comm]; exact hlin)

/-- Soundness (converse): when `b - s * d ≠ 0`, `n = (c * s - a) / (b - s * d)` solves the collision. -/
theorem recover_zmod_sound {a b c d s : ZMod r} (hden : b - s * d ≠ 0) :
    CollisionEq a b c d s ((c * s - a) / (b - s * d)) := by
  rw [collision_linear_iff]
  exact mul_div_cancel₀ (c * s - a) hden

/-- Existence and uniqueness of `n mod r` whenever the denominator `b - s * d` is nonzero. -/
theorem recover_zmod_unique {a b c d s : ZMod r} (hden : b - s * d ≠ 0) :
    ∃! n : ZMod r, CollisionEq a b c d s n := by
  refine ⟨(c * s - a) / (b - s * d), recover_zmod_sound hden, ?_⟩
  intro n' hn'
  exact recover_zmod hn' hden

/-- Degenerate sub-case 1 (zero denominator AND zero numerator):
the collision holds identically for EVERY `n : ZMod r` (zero information). -/
theorem degenerate_zero_info_zmod {a b c d s : ZMod r}
    (hden : b = s * d) (hnum : c * s = a) :
    ∀ n : ZMod r, CollisionEq a b c d s n := by
  intro n
  rw [collision_linear_iff, hden, hnum]
  ring

/-- The zero-information degenerate sub-case admits distinct solutions `n₁ ≠ n₂`
(explicitly `0` and `1`), proving `n` is not uniquely determined. -/
theorem degenerate_zero_info_not_unique {a b c d s : ZMod r}
    (hden : b = s * d) (hnum : c * s = a) :
    ∃ n₁ n₂ : ZMod r, n₁ ≠ n₂ ∧ CollisionEq a b c d s n₁ ∧ CollisionEq a b c d s n₂ := by
  refine ⟨0, 1, zero_ne_one, degenerate_zero_info_zmod hden hnum 0,
          degenerate_zero_info_zmod hden hnum 1⟩

/-- Degenerate sub-case 2 (zero denominator AND nonzero numerator):
no `n : ZMod r` satisfies the collision (inconsistent). -/
theorem degenerate_inconsistent_zmod {a b c d s : ZMod r}
    (hden : b = s * d) (hnum : c * s ≠ a) :
    ∀ n : ZMod r, ¬ CollisionEq a b c d s n := by
  intro n hcol
  have hlin : (b - s * d) * n = c * s - a := (collision_linear_iff a b c d s n).mp hcol
  rw [hden, sub_self, zero_mul] at hlin
  exact hnum (sub_eq_zero.mp hlin.symm)

/-- Contrapositive: if a valid collision occurs with `b = s * d`, the numerator must vanish. -/
theorem degenerate_collision_forces_num_zero {a b c d s n : ZMod r}
    (hcol : CollisionEq a b c d s n) (hden : b = s * d) :
    c * s = a := by
  by_contra hne
  exact degenerate_inconsistent_zmod hden hne n hcol

/-- Complete 3-way trichotomy for any collision parameters `(a, b, c, d, s)` in `ZMod r`. -/
theorem collision_trichotomy (a b c d s : ZMod r) :
    (b - s * d ≠ 0 ∧ ∃! n : ZMod r, CollisionEq a b c d s n) ∨
    (b = s * d ∧ c * s = a ∧ ∀ n : ZMod r, CollisionEq a b c d s n) ∨
    (b = s * d ∧ c * s ≠ a ∧ ∀ n : ZMod r, ¬ CollisionEq a b c d s n) := by
  by_cases hden : b - s * d = 0
  · have hbd : b = s * d := sub_eq_zero.mp hden
    by_cases hnum : c * s = a
    · exact Or.inr (Or.inl ⟨hbd, hnum, degenerate_zero_info_zmod hbd hnum⟩)
    · exact Or.inr (Or.inr ⟨hbd, hnum, degenerate_inconsistent_zmod hbd hnum⟩)
  · exact Or.inl ⟨hden, recover_zmod_unique hden⟩

/-- Determinant separation lemma for x-only / sign-ambiguous collisions:
when `r ≠ 2` is prime and both denominators `b - d` and `b + d` are nonzero,
the `s = +1` and `s = -1` candidate scalars coincide iff `a * d = b * c`. -/
theorem sign_candidates_eq_iff (hr2 : r ≠ 2) {a b c d : ZMod r}
    (hpos : b - d ≠ 0) (hneg : b + d ≠ 0) :
    (c - a) / (b - d) = (-(c + a)) / (b + d) ↔ a * d = b * c := by
  rw [div_eq_div_iff hpos hneg]
  have h2 : (2 : ZMod r) ≠ 0 := two_ne_zero_zmod hr2
  constructor
  · intro h
    have hdiff : 2 * (b * c - a * d) = 0 := by
      calc
        2 * (b * c - a * d) = (c - a) * (b + d) - (-(c + a)) * (b - d) := by ring
        _ = 0 := sub_eq_zero.mpr h
    rcases mul_eq_zero.mp hdiff with h2z | hdet
    · exact absurd h2z h2
    · exact (sub_eq_zero.mp hdet).symm
  · intro hdet
    have h0 : 2 * (b * c - a * d) = 0 := by rw [hdet, sub_self, mul_zero]
    calc
      (c - a) * (b + d) = (-(c + a)) * (b - d) + 2 * (b * c - a * d) := by ring
      _ = (-(c + a)) * (b - d) := by rw [h0, add_zero]

end RecoveryAlgebra

/-! ## 4. Group-level theorems specialized to both signs (`s = +1` and `s = -1`) -/

section GroupRecovery

variable {G : Type*} [AddCommGroup G]
variable {r : ℕ} [Fact (Nat.Prime r)]

/-- General group-level recovery theorem for any sign `s : Sign`. -/
theorem group_recover {P Q : G} (hP : addOrderOf P = r) {n : ZMod r}
    (hQ : Q = zmodSmul n P) {a b c d : ZMod r} {s : Sign}
    (hcol : zmodSmul a P + zmodSmul b Q = s.act (zmodSmul c P + zmodSmul d Q))
    (hden : b - s.toZMod * d ≠ 0) :
    n = (c * s.toZMod - a) / (b - s.toZMod * d) := by
  have hz : CollisionEq a b c d s.toZMod n :=
    (group_collision_iff_zmod hP hQ a b c d s).mp hcol
  exact recover_zmod hz hden

/-- Positive-sign (`s = +1`) group recovery: `[a]P + [b]Q = [c]P + [d]Q`, `b ≠ d`. -/
theorem group_recover_pos {P Q : G} (hP : addOrderOf P = r) {n : ZMod r}
    (hQ : Q = zmodSmul n P) {a b c d : ZMod r}
    (hcol : zmodSmul a P + zmodSmul b Q = zmodSmul c P + zmodSmul d Q)
    (hden : b - d ≠ 0) :
    n = (c - a) / (b - d) := by
  have h := group_recover hP hQ (s := Sign.pos) hcol (by simpa using hden)
  simpa using h

/-- Negative-sign (`s = -1`) group recovery: `[a]P + [b]Q = -([c]P + [d]Q)`, `b + d ≠ 0`. -/
theorem group_recover_neg {P Q : G} (hP : addOrderOf P = r) {n : ZMod r}
    (hQ : Q = zmodSmul n P) {a b c d : ZMod r}
    (hcol : zmodSmul a P + zmodSmul b Q = -(zmodSmul c P + zmodSmul d Q))
    (hden : b + d ≠ 0) :
    n = (c * (-1) - a) / (b - (-1) * d) := by
  have hden' : b - (-1 : ZMod r) * d ≠ 0 := by
    have heq : b - (-1 : ZMod r) * d = b + d := by ring
    rw [heq]; exact hden
  exact group_recover hP hQ (s := Sign.neg) hcol hden'

/-- Simplified form of negative-sign recovery: `n = -(c + a) / (b + d)`. -/
theorem group_recover_neg_simplified {P Q : G} (hP : addOrderOf P = r) {n : ZMod r}
    (hQ : Q = zmodSmul n P) {a b c d : ZMod r}
    (hcol : zmodSmul a P + zmodSmul b Q = -(zmodSmul c P + zmodSmul d Q))
    (hden : b + d ≠ 0) :
    n = -(c + a) / (b + d) := by
  rw [group_recover_neg hP hQ hcol hden]
  have hnum : c * (-1 : ZMod r) - a = -(c + a) := by ring
  have hden' : b - (-1 : ZMod r) * d = b + d := by ring
  rw [hnum, hden']

/-- Group-level uniqueness: when `b - s * d ≠ 0`, `n : ZMod r` is uniquely determined. -/
theorem group_recover_unique {P : G} (hP : addOrderOf P = r)
    {a b c d : ZMod r} {s : Sign} (hden : b - s.toZMod * d ≠ 0) :
    ∃! n : ZMod r,
      zmodSmul a P + zmodSmul b (zmodSmul n P) =
        s.act (zmodSmul c P + zmodSmul d (zmodSmul n P)) := by
  convert recover_zmod_unique hden using 1
  ext n
  exact group_collision_iff_zmod hP rfl a b c d s

omit [Fact (Nat.Prime r)] in
/-- Positive-sign degenerate sub-case 1 (`b = d` and `a = c`): holds for all `n : ZMod r`. -/
theorem group_degenerate_pos_zero_info {P : G}
    {a b c d : ZMod r} (hbd : b = d) (hac : a = c) :
    ∀ n : ZMod r,
      zmodSmul a P + zmodSmul b (zmodSmul n P) =
        zmodSmul c P + zmodSmul d (zmodSmul n P) := by
  intro n
  rw [hbd, hac]

/-- Positive-sign degenerate sub-case 2 (`b = d` and `a ≠ c`): inconsistent for every `n`. -/
theorem group_degenerate_pos_inconsistent {P : G} (hP : addOrderOf P = r)
    {a b c d : ZMod r} (hbd : b = d) (hac : a ≠ c) :
    ∀ n : ZMod r,
      zmodSmul a P + zmodSmul b (zmodSmul n P) ≠
        zmodSmul c P + zmodSmul d (zmodSmul n P) := by
  intro n hcol
  have hz := (group_collision_iff_zmod hP rfl a b c d Sign.pos).mp hcol
  exact degenerate_inconsistent_zmod (by simpa using hbd) (by simpa using hac.symm) n hz

/-- Negative-sign degenerate sub-case 1 (`b = -d` and `a = -c`): holds for all `n : ZMod r`. -/
theorem group_degenerate_neg_zero_info {P : G} (hP : addOrderOf P = r)
    {a b c d : ZMod r} (hbd : b = -d) (hac : a = -c) :
    ∀ n : ZMod r,
      zmodSmul a P + zmodSmul b (zmodSmul n P) =
        -(zmodSmul c P + zmodSmul d (zmodSmul n P)) := by
  intro n
  have hz : CollisionEq a b c d Sign.neg.toZMod n :=
    degenerate_zero_info_zmod (by simpa using hbd) (by rw [Sign.toZMod_neg, hac]; ring) n
  exact (group_collision_iff_zmod hP rfl a b c d Sign.neg).mpr hz

/-- Negative-sign degenerate sub-case 2 (`b = -d` and `a ≠ -c`): inconsistent for every `n`. -/
theorem group_degenerate_neg_inconsistent {P : G} (hP : addOrderOf P = r)
    {a b c d : ZMod r} (hbd : b = -d) (hac : a ≠ -c) :
    ∀ n : ZMod r,
      zmodSmul a P + zmodSmul b (zmodSmul n P) ≠
        -(zmodSmul c P + zmodSmul d (zmodSmul n P)) := by
  intro n hcol
  have hz := (group_collision_iff_zmod hP rfl a b c d Sign.neg).mp hcol
  have hnum : c * (-1 : ZMod r) ≠ a := by
    intro h
    apply hac
    calc
      a = c * (-1) := h.symm
      _ = -c := by ring
  exact degenerate_inconsistent_zmod (by simpa using hbd) hnum n hz

/-- Group-level 3-way classification for any `P` of prime order `r` and sign `s : Sign`. -/
theorem group_collision_trichotomy {P : G} (hP : addOrderOf P = r)
    (a b c d : ZMod r) (s : Sign) :
    (b - s.toZMod * d ≠ 0 ∧
      ∃! n : ZMod r, zmodSmul a P + zmodSmul b (zmodSmul n P) =
        s.act (zmodSmul c P + zmodSmul d (zmodSmul n P))) ∨
    (b = s.toZMod * d ∧ c * s.toZMod = a ∧
      ∀ n : ZMod r, zmodSmul a P + zmodSmul b (zmodSmul n P) =
        s.act (zmodSmul c P + zmodSmul d (zmodSmul n P))) ∨
    (b = s.toZMod * d ∧ c * s.toZMod ≠ a ∧
      ∀ n : ZMod r, zmodSmul a P + zmodSmul b (zmodSmul n P) ≠
        s.act (zmodSmul c P + zmodSmul d (zmodSmul n P))) := by
  rcases collision_trichotomy a b c d s.toZMod with h1 | h2 | h3
  · refine Or.inl ⟨h1.1, group_recover_unique hP h1.1⟩
  · refine Or.inr (Or.inl ⟨h2.1, h2.2.1, fun n => ?_⟩)
    exact (group_collision_iff_zmod hP rfl a b c d s).mpr (h2.2.2 n)
  · refine Or.inr (Or.inr ⟨h3.1, h3.2.1, fun n hcol => ?_⟩)
    exact h3.2.2 n ((group_collision_iff_zmod hP rfl a b c d s).mp hcol)

end GroupRecovery

/-! ## 5. Machine-checked numeric examples (no `native_decide`) -/

section Examples

private lemma prime_101 : Nat.Prime 101 := by decide
private lemma prime_11 : Nat.Prime 11 := by decide

local instance : Fact (Nat.Prime 101) := ⟨prime_101⟩
local instance : Fact (Nat.Prime 11) := ⟨prime_11⟩

private lemma addOrderOf_one_101 : addOrderOf (1 : ZMod 101) = 101 := by
  rw [ZMod.addOrderOf_one]

private lemma addOrderOf_one_11 : addOrderOf (1 : ZMod 11) = 11 := by
  rw [ZMod.addOrderOf_one]

/-- Example 1 (`r = 101`, `s = +1`): non-degenerate positive-sign collision recovers `n = 37`.
With `a = 5, b = 12, c = 79, d = 10`, `n = 37`:
`5 + 12*37 = 449 ≡ 45 (mod 101)`, `79 + 10*37 = 449 ≡ 45`, `(79 - 5)/(12 - 10) = 74/2 = 37`. -/
theorem example_pos_recovery_101 :
    let P : ZMod 101 := 1
    let Q : ZMod 101 := zmodSmul (37 : ZMod 101) P
    zmodSmul (5 : ZMod 101) P + zmodSmul (12 : ZMod 101) Q =
      zmodSmul (79 : ZMod 101) P + zmodSmul (10 : ZMod 101) Q ∧
    ((79 : ZMod 101) - 5) / ((12 : ZMod 101) - 10) = 37 := by
  have hcol : zmodSmul (5 : ZMod 101) (1 : ZMod 101) +
        zmodSmul (12 : ZMod 101) (zmodSmul (37 : ZMod 101) (1 : ZMod 101)) =
      zmodSmul (79 : ZMod 101) (1 : ZMod 101) +
        zmodSmul (10 : ZMod 101) (zmodSmul (37 : ZMod 101) (1 : ZMod 101)) :=
    (group_collision_iff_zmod addOrderOf_one_101 rfl 5 12 79 10 Sign.pos).mpr (by decide)
  exact ⟨hcol, (group_recover_pos addOrderOf_one_101 rfl hcol (by decide)).symm⟩

/-- Example 2 (`r = 101`, `s = -1`): non-degenerate negation collision recovers `n = 37`.
With `a = 14, b = 7, c = 20, d = 3`, `n = 37`:
`14 + 7*37 = 273 ≡ 71 (mod 101)`, `-(20 + 3*37) = -131 ≡ 71 (mod 101)`,
`((20)*(-1) - 14) / (7 - (-1)*3) = -34 / 10 = 37 (mod 101)`. -/
theorem example_neg_recovery_101 :
    let P : ZMod 101 := 1
    let Q : ZMod 101 := zmodSmul (37 : ZMod 101) P
    zmodSmul (14 : ZMod 101) P + zmodSmul (7 : ZMod 101) Q =
      -(zmodSmul (20 : ZMod 101) P + zmodSmul (3 : ZMod 101) Q) ∧
    ((20 : ZMod 101) * (-1) - 14) / ((7 : ZMod 101) - (-1) * 3) = 37 := by
  have hcol : zmodSmul (14 : ZMod 101) (1 : ZMod 101) +
        zmodSmul (7 : ZMod 101) (zmodSmul (37 : ZMod 101) (1 : ZMod 101)) =
      -(zmodSmul (20 : ZMod 101) (1 : ZMod 101) +
        zmodSmul (3 : ZMod 101) (zmodSmul (37 : ZMod 101) (1 : ZMod 101))) :=
    (group_collision_iff_zmod addOrderOf_one_101 rfl 14 7 20 3 Sign.neg).mpr (by decide)
  exact ⟨hcol, (group_recover_neg addOrderOf_one_101 rfl hcol (by decide)).symm⟩

/-- Example 3 (`r = 11`, `s = +1`, degenerate zero-information):
`a = c = 4`, `b = d = 6` holds for distinct scalars `n = 2` and `n = 9` (and all `n`). -/
theorem example_pos_degenerate_zero_info_11 :
    (2 : ZMod 11) ≠ 9 ∧
    CollisionEq (4 : ZMod 11) 6 4 6 1 2 ∧
    CollisionEq (4 : ZMod 11) 6 4 6 1 9 := by
  refine ⟨by decide, ?_, ?_⟩
  · exact degenerate_zero_info_zmod (r := 11) (by decide) (by decide) 2
  · exact degenerate_zero_info_zmod (r := 11) (by decide) (by decide) 9

/-- Example 4 (`r = 11`, `s = -1`, degenerate zero-information — negation 2-cycle):
`a = 4, b = 6, c = 7 = -4, d = 5 = -6` holds for distinct `n = 2` and `n = 9` (and all `n`). -/
theorem example_neg_degenerate_zero_info_11 :
    (2 : ZMod 11) ≠ 9 ∧
    CollisionEq (4 : ZMod 11) 6 7 5 (-1) 2 ∧
    CollisionEq (4 : ZMod 11) 6 7 5 (-1) 9 := by
  refine ⟨by decide, ?_, ?_⟩
  · exact degenerate_zero_info_zmod (r := 11) (by decide) (by decide) 2
  · exact degenerate_zero_info_zmod (r := 11) (by decide) (by decide) 9

/-- Example 5 (`r = 11`, `s = +1`, degenerate inconsistent):
`a = 4, b = 6, c = 5, d = 6` (`b = d`, `a ≠ c`) admits no solution `n : ZMod 11`. -/
theorem example_pos_degenerate_inconsistent_11 :
    ∀ n : ZMod 11, ¬ CollisionEq (4 : ZMod 11) 6 5 6 1 n :=
  degenerate_inconsistent_zmod (r := 11) (by decide) (by decide)

/-- Example 6 (`r = 11`, `s = -1`, degenerate inconsistent):
`a = 4, b = 6, c = 3, d = 5` (`b = -d`, `c * (-1) = 8 ≠ 4 = a`) admits no solution `n : ZMod 11`. -/
theorem example_neg_degenerate_inconsistent_11 :
    ∀ n : ZMod 11, ¬ CollisionEq (4 : ZMod 11) 6 3 5 (-1) n :=
  degenerate_inconsistent_zmod (r := 11) (by decide) (by decide)

/-- Example 7 (`r = 101`, characteristic ≠ 2): `1 ≠ -1` and sign-ambiguous collision
with `a = 14, b = 7, c = 20, d = 3` yields distinct candidates `s = +1 ↦ 6/4 = 52` vs
`s = -1 ↦ 37` because `a * d = 42 ≠ 140 ≡ 39 = b * c (mod 101)`. -/
theorem example_sign_disambiguation_101 :
    (1 : ZMod 101) ≠ -1 ∧
    ((20 : ZMod 101) - 14) / ((7 : ZMod 101) - 3) ≠ (-((20 : ZMod 101) + 14)) / ((7 : ZMod 101) + 3) := by
  refine ⟨one_ne_neg_one_zmod (r := 101) (by decide), ?_⟩
  intro h
  have hdet := (sign_candidates_eq_iff (r := 101) (by decide) (by decide) (by decide)).mp h
  revert hdet
  decide

end Examples

end NegationRecovery
