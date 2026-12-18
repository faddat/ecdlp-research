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


namespace T1603
variable {r : ℕ} [Fact r.Prime] {lam : ZMod r}

theorem three_ne_zero (hr : 3 < r) : (3 : ZMod r) ≠ 0 := by
  intro h; change ((3 : ℕ) : ZMod r)=0 at h; rw [ZMod.natCast_eq_zero_iff] at h; exact Nat.not_dvd_of_pos_of_lt (by decide) (by omega : 3<r) h
theorem two_ne_zero (hr : 3 < r) : (2 : ZMod r) ≠ 0 := by
  intro h; change ((2 : ℕ) : ZMod r)=0 at h; rw [ZMod.natCast_eq_zero_iff] at h; exact Nat.not_dvd_of_pos_of_lt (by decide) (by omega : 2<r) h
theorem lam_ne_one (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ≠ 1 := by
  intro h; rw [h] at hlam; norm_num at hlam; exact three_ne_zero hr hlam
theorem lam_ne_neg_one (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ≠ -1 := by
  intro h; rw [h] at hlam; norm_num at hlam
theorem lam_ne_zero (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ≠ 0 := by
  intro h; rw [h] at hlam; norm_num at hlam
theorem lam_sq_ne_one (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ^ 2 ≠ 1 := by
  intro h
  have h3 : lam^3=1 := by linear_combination (lam-1)*hlam
  have : lam=1 := by calc lam = lam*lam^2 := by rw[h]; ring
    _=lam^3 := by ring
    _=1 := h3
  rw [this] at hlam; norm_num at hlam; exact three_ne_zero hr hlam
theorem lam_sq_ne_neg_one (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ^ 2 ≠ -1 := by
  intro h
  have hl : lam = 0 := by linear_combination hlam - h
  rw [hl] at hlam; norm_num at hlam
theorem lam_ne_neg_lam (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ≠ -lam := by
  intro h
  have h2 : (2 : ZMod r) * lam = 0 := by linear_combination h
  rcases mul_eq_zero.mp h2 with h2|h2
  · exact two_ne_zero hr h2
  · exact (show lam ≠ 0 from by intro h0; rw[h0] at hlam; norm_num at hlam) h2
theorem lam_sq_ne_lam (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ^ 2 ≠ lam := by
  intro h
  have hm : lam * (lam - 1) = 0 := by linear_combination h
  rcases mul_eq_zero.mp hm with h0 | h1
  · exact lam_ne_zero hr hlam h0
  · exact lam_ne_one hr hlam (sub_eq_zero.mp h1)
theorem lam_sq_ne_neg_lam (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ^ 2 ≠ -lam := by
  intro h
  have h1 : (1 : ZMod r) = 0 := by linear_combination hlam - h
  exact one_ne_zero h1
theorem lam_sq_ne_neg_sq (hr : 3 < r) (hlam : lam^2+lam+1=0) : lam ^ 2 ≠ -(lam^2) := by
  intro h
  have h2 : (2 : ZMod r) * lam^2 = 0 := by linear_combination h
  rcases mul_eq_zero.mp h2 with h2 | h2
  · exact two_ne_zero hr h2
  · exact (pow_ne_zero 2 (lam_ne_zero hr hlam)) h2
theorem one_ne_neg_one (hr : 3 < r) : (1 : ZMod r) ≠ -1 := by
  intro h
  exact two_ne_zero hr (by linear_combination h)

/-- The six G6 multipliers {±1, ±λ, ±λ²}, kept as a list-based Finset
so its cardinality is explicit. -/
def G6Units : Finset (ZMod r) :=
  ([1, -1, lam, -lam, lam ^ 2, -(lam ^ 2)] : List (ZMod r)).toFinset

/-- A unit u in the G6 multiplier set recovers k from a collision
a+b*k = u*(a'+b'*k); uniform over all six units. -/
theorem g6_collision (_hr : 3 < r) (_hlam : lam ^ 2 + lam + 1 = 0)
    (u a b k a' b' : ZMod r) (_hu : u ∈ G6Units (lam := lam))
    (hcoll : a + b * k = u * (a' + b' * k)) (hb : b - u * b' ≠ 0) :
    k = (u * a' - a) / (b - u * b') := by
  exact T1589.sign_collision hcoll (sub_ne_zero.mp hb)

/-- If the denominator degenerates (b=u*b'), the collision contains no
information about k: it holds for every k exactly when a=u*a', and never otherwise. -/
theorem g6_degenerate_iff (_hr : 3 < r) (_hlam : lam ^ 2 + lam + 1 = 0)
    (u a b k a' b' : ZMod r) (_hu : u ∈ G6Units (lam := lam))
    (hbb : b = u * b') :
    (a + b * k = u * (a' + b' * k)) ↔ a = u * a' := by
  subst b
  constructor
  · intro h
    linear_combination h
  · intro ha
    rw [ha]
    ring

/-- The G6 multiplier Finset has six distinct elements. -/
theorem g6_units_card (hr : 3 < r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (G6Units (lam := lam)).card = 6 := by
  have hA : (1 : ZMod r) ≠ -lam := by
    intro h; exact lam_ne_neg_one hr hlam (by linear_combination h)
  have hB : (1 : ZMod r) ≠ -(lam^2) := by
    intro h; exact lam_sq_ne_neg_one hr hlam (by linear_combination h)
  have hC : (-1 : ZMod r) ≠ lam := (lam_ne_neg_one hr hlam).symm
  have hD : (lam : ZMod r) ≠ -(lam^2) := by
    intro h; exact lam_sq_ne_neg_lam hr hlam (by linear_combination h)
  have hE : (-lam : ZMod r) ≠ lam^2 := by
    intro h; exact lam_sq_ne_neg_lam hr hlam h.symm
  have hF : (-1 : ZMod r) ≠ lam^2 := by
    intro h; exact lam_sq_ne_neg_one hr hlam h.symm
  have hnod : ([1, -1, lam, -lam, lam^2, -(lam^2)] : List (ZMod r)).Nodup := by
    simp [lam_ne_one hr hlam, (lam_ne_one hr hlam).symm, lam_ne_neg_one hr hlam,
      (lam_ne_neg_one hr hlam).symm, lam_ne_zero hr hlam, (lam_ne_zero hr hlam).symm,
      lam_sq_ne_one hr hlam, (lam_sq_ne_one hr hlam).symm, lam_sq_ne_neg_one hr hlam,
      (lam_sq_ne_neg_one hr hlam).symm, lam_ne_neg_lam hr hlam,
      (lam_ne_neg_lam hr hlam).symm, lam_sq_ne_lam hr hlam,
      (lam_sq_ne_lam hr hlam).symm, lam_sq_ne_neg_lam hr hlam,
      (lam_sq_ne_neg_lam hr hlam).symm, lam_sq_ne_neg_sq hr hlam,
      (lam_sq_ne_neg_sq hr hlam).symm, one_ne_neg_one hr, (one_ne_neg_one hr).symm,
      pow_ne_zero 2 (lam_ne_zero hr hlam), hA, hB, hC, hD, hE, hF]
  rw [G6Units]
  simpa using List.toFinset_card_of_nodup hnod

/-- Membership characterization: the six G6 units are exactly ±1, ±λ, ±λ². -/
theorem mem_G6Units_iff (u : ZMod r) :
    u ∈ G6Units (lam := lam) ↔
      u = 1 ∨ u = -1 ∨ u = lam ∨ u = -lam ∨ u = lam ^ 2 ∨ u = -(lam ^ 2) := by
  simp [G6Units]

/-- Every element of the six-unit G6 multiplier set is a unit of the field. -/
theorem g6_isUnit (hr : 3 < r) (hlam : lam ^ 2 + lam + 1 = 0) {u : ZMod r}
    (hu : u ∈ G6Units (lam := lam)) : IsUnit u := by
  have huz : u ≠ 0 := by
    rw [mem_G6Units_iff] at hu
    rcases hu with rfl | rfl | rfl | rfl | rfl | rfl
    · exact one_ne_zero
    · exact neg_ne_zero.mpr one_ne_zero
    · exact lam_ne_zero hr hlam
    · exact neg_ne_zero.mpr (lam_ne_zero hr hlam)
    · exact pow_ne_zero 2 (lam_ne_zero hr hlam)
    · exact neg_ne_zero.mpr (pow_ne_zero 2 (lam_ne_zero hr hlam))
  exact isUnit_iff_ne_zero.mpr huz


end T1603
