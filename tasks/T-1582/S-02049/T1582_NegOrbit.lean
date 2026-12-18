import Mathlib

/-! T-1582 module docstring: negation orbits and canonical sign representatives.

Assumptions: G is a finite additive abelian group (the elliptic-curve group
E(F_p) in additive notation), whose cardinality is odd.  On a prime-order
elliptic curve at p>3 the curve group has odd prime order r.  For x:G the
negation orbit is `negOrbit x = {x,-x}`.  Proved below: `-x=x` iff x=0
(`neg_eq_self_iff`), every nonzero orbit has exactly 2 elements
(`negOrbit_card`), and for any Boolean sign `sign : G → Bool` that flips on
a nonzero negation pair, exactly one element of each nonzero orbit has
sign=true (`existsUnique_sign_true`).  Thus it is a transversal/half-set.
The exceptional case x=-x is precisely x=0.  No asymptotic claim. -/

namespace T1582

variable {G : Type*} [AddCommGroup G] [Fintype G]

/-- The negation orbit {x, -x}. -/
noncomputable def negOrbit (x : G) : Finset G := by
  classical
  exact {x, -x}

/-- In a finite group of odd order the only element fixed by negation is 0. -/
theorem neg_eq_self_iff (hodd : Odd (Fintype.card G)) (x : G) :
    -x = x ↔ x = 0 := by
  constructor
  · intro h
    have h2 : (2 : ℕ) • x = 0 := by
      rw [two_nsmul]
      calc x + x = -x + x := by rw [h]
        _ = 0 := neg_add_cancel x
    have hdiv2 : addOrderOf x ∣ 2 := (addOrderOf_dvd_iff_nsmul_eq_zero).mpr h2
    have hdivcard : addOrderOf x ∣ Fintype.card G := addOrderOf_dvd_card
    have hgcd : Nat.gcd 2 (Fintype.card G) = 1 := by
      rcases hodd with ⟨k, hk⟩
      have hgcddvd : Nat.gcd 2 (Fintype.card G) ∣ 2 := Nat.gcd_dvd_left _ _
      have hgcdeq : Nat.gcd 2 (Fintype.card G) = 1 ∨ Nat.gcd 2 (Fintype.card G) = 2 :=
        (Nat.dvd_prime (by norm_num : Nat.Prime 2)).mp hgcddvd
      rcases hgcdeq with hg | hg
      · exact hg
      · exfalso
        have h2dvd : 2 ∣ Fintype.card G := by
          rw [← hg]; exact Nat.gcd_dvd_right _ _
        rw [hk] at h2dvd
        omega
    have hdvd1 : addOrderOf x ∣ 1 := by
      have h := Nat.dvd_gcd hdiv2 hdivcard
      rwa [hgcd] at h
    exact AddMonoid.addOrderOf_eq_one_iff.mp (Nat.dvd_one.mp hdvd1)
  · intro hx
    subst hx
    simp


theorem mem_negOrbit {x y : G} : y ∈ negOrbit x ↔ y = x ∨ y = -x := by
  classical
  simp [negOrbit]

theorem negOrbit_zero : negOrbit (0 : G) = {0} := by
  classical
  simp [negOrbit]

theorem negOrbit_card_eq_two (hodd : Odd (Fintype.card G)) {x : G} (hx : x ≠ 0) :
    (negOrbit x).card = 2 := by
  classical
  have hne : x ≠ -x := by
    intro h
    apply hx
    exact (neg_eq_self_iff hodd x).mp h.symm
  simpa [negOrbit] using Finset.card_pair hne

/-- A Boolean sign that flips under negation on nonzero elements selects
exactly one element from every nonzero negation orbit. -/
theorem existsUnique_sign_true (hodd : Odd (Fintype.card G)) (sign : G → Bool)
    (hsign : ∀ x : G, x ≠ 0 → sign (-x) ≠ sign x) {x : G} (hx : x ≠ 0) :
    ∃! y, y ∈ negOrbit x ∧ sign y = true := by
  classical
  by_cases hxtrue : sign x = true
  · refine ⟨x, ⟨mem_negOrbit.mpr (Or.inl rfl), hxtrue⟩, ?_⟩
    intro y hy
    rcases mem_negOrbit.mp hy.1 with rfl | rfl
    · rfl
    · exfalso
      have hne := hsign x hx
      rw [hxtrue] at hne
      exact hne hy.2
  · have hxfalse : sign x = false := by
      cases hxval : sign x <;> simp_all
    have hnegtrue : sign (-x) = true := by
      cases hv : sign (-x) with
      | true => rfl
      | false =>
          exfalso
          have hne := hsign x hx
          rw [hv, hxfalse] at hne
          simp at hne
    refine ⟨-x, ⟨mem_negOrbit.mpr (Or.inr rfl), hnegtrue⟩, ?_⟩
    intro y hy
    rcases mem_negOrbit.mp hy.1 with rfl | rfl
    · exfalso
      have h : (false : Bool) = true := by simpa [hxfalse] using hy.2
      simp at h
    · rfl


-- Finite example: in the additive group ZMod 7 (order 7) the orbit of 1 is {1,6}.
example : (negOrbit (1 : ZMod 7)).card = 2 := by
  apply negOrbit_card_eq_two
  · have hcard : Fintype.card (ZMod 7) = 7 := by rw [ZMod.card]
    rw [hcard]
    decide
  · decide

end T1582
