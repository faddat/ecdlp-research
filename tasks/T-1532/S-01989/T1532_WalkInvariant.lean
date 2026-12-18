import Mathlib

/-! T-1532: coefficient-tracking invariant of an r-adding walk.

## Assumptions (all explicit)

* `r : ℕ` is prime (`[Fact r.Prime]`).
* `G` is an additive commutative group with a `Module (ZMod r) G` structure
  (so coefficients lie in the field `ZMod r`); scalar multiplication is `a • P`.
* `P Q : G` are points.  `aj bj : ι → ZMod r` is an arbitrary jump table in
  coefficient form; `R : ι → G` satisfies
  `hR : ∀ j, R j = aj j • P + bj j • Q`.
* `hash : G → ι` is an arbitrary hash/selection function (no properties assumed).
* Initial coefficients `a0 b0 : ZMod r`: `walk ... 0 = a0 • P + b0 • Q`;
  each step is `walk (n+1) = walk n + R (hash (walk n))`, with tracked updates
  `coefA (n+1) = coefA n + aj (hash (walk n))`,
  `coefB (n+1) = coefB n + bj (hash (walk n))`.

`walk_invariant` proves by induction that for every `n`,
`walk n = coefA n • P + coefB n • Q`.  The collision theorem assumes in addition
`P ≠ 0`, `Q = nlog • P`, and unequal tracked b-coefficients (`b ≠ b'`); it
concludes `nlog = (a' - a)/(b - b')` in the field `ZMod r`.
No security, probability or asymptotic claim is made. -/

namespace T1532

section

variable {r : ℕ} [Fact r.Prime] {G : Type*} [AddCommGroup G] [Module (ZMod r) G]
variable {ι : Type*}

/-- Point-state sequence of the r-adding walk. -/
def walk (P Q : G) (R : ι → G) (hash : G → ι) (a0 b0 : ZMod r) : ℕ → G
  | 0 => a0 • P + b0 • Q
  | n + 1 => walk P Q R hash a0 b0 n + R (hash (walk P Q R hash a0 b0 n))

/-- Tracked coefficient of `P` along the walk. -/
def coefA (P Q : G) (aj : ι → ZMod r) (R : ι → G) (hash : G → ι)
    (a0 b0 : ZMod r) : ℕ → ZMod r
  | 0 => a0
  | n + 1 => coefA P Q aj R hash a0 b0 n + aj (hash (walk P Q R hash a0 b0 n))

/-- Tracked coefficient of `Q` along the walk. -/
def coefB (P Q : G) (bj : ι → ZMod r) (R : ι → G) (hash : G → ι)
    (a0 b0 : ZMod r) : ℕ → ZMod r
  | 0 => b0
  | n + 1 => coefB P Q bj R hash a0 b0 n + bj (hash (walk P Q R hash a0 b0 n))

/-- Induction invariant for an arbitrary jump table and arbitrary hash function. -/
theorem walk_invariant (P Q : G) (aj bj : ι → ZMod r) (R : ι → G)
    (hR : ∀ j, R j = aj j • P + bj j • Q) (hash : G → ι)
    (a0 b0 : ZMod r) :
    ∀ n : ℕ, walk P Q R hash a0 b0 n
      = coefA P Q aj R hash a0 b0 n • P
        + coefB P Q bj R hash a0 b0 n • Q := by
  intro n
  induction n with
  | zero => simp [walk, coefA, coefB]
  | succ n ih =>
      simp only [walk, coefA, coefB]
      rw [hR, ih, add_smul, add_smul]
      abel

/-- General collision extraction from two coefficient descriptions of one state. -/
theorem collision_extract (P Q : G) {nlog : ZMod r} {x : G} {a b a' b' : ZMod r}
    (hP : P ≠ 0) (hQ : Q = nlog • P) (hb : b ≠ b')
    (hx : x = a • P + b • Q) (hx' : x = a' • P + b' • Q) :
    nlog = (a' - a) / (b - b') := by
  have heq : a • P + b • Q = a' • P + b' • Q := by rw [← hx, hx']
  have heq2 : a • P + b • (nlog • P) = a' • P + b' • (nlog • P) := by
    simpa [hQ] using heq
  have hc : ((a - a') + (b - b') * nlog) • P = 0 := by
    calc
      ((a - a') + (b - b') * nlog) • P
          = (a - a') • P + ((b - b') * nlog) • P := by rw [add_smul]
      _ = (a - a') • P + (b - b') • (nlog • P) := by rw [mul_smul]
      _ = (a • P - a' • P) + (b • (nlog • P) - b' • (nlog • P)) := by
            rw [sub_smul, sub_smul]
      _ = (a • P + b • (nlog • P)) - (a' • P + b' • (nlog • P)) := by abel
      _ = 0 := by rw [heq2, sub_self]
  have hc0 : (a - a') + (b - b') * nlog = 0 :=
    (smul_eq_zero.mp hc).resolve_right hP
  have hprod : (b - b') * nlog = a' - a := by
    calc (b - b') * nlog = (a - a') + (b - b') * nlog - (a - a') := by ring
      _ = 0 - (a - a') := by rw [hc0]
      _ = a' - a := by ring
  have hden : b - b' ≠ 0 := sub_ne_zero.mpr hb
  have hn : nlog = (b - b')⁻¹ * (a' - a) := by
    calc nlog = (b - b')⁻¹ * ((b - b') * nlog) := by
            rw [← mul_assoc, inv_mul_cancel₀ hden, one_mul]
      _ = (b - b')⁻¹ * (a' - a) := by rw [hprod]
  rw [div_eq_mul_inv, mul_comm]
  exact hn

/-- Collision corollary for two states of the actual walk with different tracked
b-coefficients. -/
theorem walk_collision_extract (P Q : G) (aj bj : ι → ZMod r) (R : ι → G)
    (hR : ∀ j, R j = aj j • P + bj j • Q) (hash : G → ι)
    (a0 b0 : ZMod r) {nlog : ZMod r} (hP : P ≠ 0) (hQ : Q = nlog • P)
    (m n : ℕ)
    (hcoll : walk P Q R hash a0 b0 n = walk P Q R hash a0 b0 m)
    (hb : coefB P Q bj R hash a0 b0 n ≠
      coefB P Q bj R hash a0 b0 m) :
    nlog = (coefA P Q aj R hash a0 b0 m - coefA P Q aj R hash a0 b0 n)
            / (coefB P Q bj R hash a0 b0 n - coefB P Q bj R hash a0 b0 m) := by
  have hx := walk_invariant P Q aj bj R hR hash a0 b0 n
  have hx' := walk_invariant P Q aj bj R hR hash a0 b0 m
  rw [← hcoll] at hx'
  exact collision_extract P Q hP hQ hb hx hx'

end

end T1532
