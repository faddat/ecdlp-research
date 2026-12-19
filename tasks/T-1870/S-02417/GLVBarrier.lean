import Mathlib

namespace GLVBarrier

/-- orbit of a nonzero scalar `a` under multiplication by the powers of `lam` -/
def orb {r : ℕ} (lam : (ZMod r)ˣ) (a : (ZMod r)ˣ) : Set (ZMod r)ˣ :=
  Set.range (fun i : ℤ => a * lam ^ i)

lemma orb_eq_image {r : ℕ} (lam a : (ZMod r)ˣ) :
    orb lam a = (fun g => a * g) '' (Subgroup.zpowers lam : Set (ZMod r)ˣ) := by
  ext b
  constructor
  · rintro ⟨i, rfl⟩
    exact ⟨lam ^ i, Subgroup.zpow_mem _ (Subgroup.mem_zpowers lam) i, rfl⟩
  · rintro ⟨g, hg, rfl⟩
    obtain ⟨i, rfl⟩ := (Subgroup.mem_zpowers_iff.mp hg)
    exact ⟨i, rfl⟩

/-- every orbit has exactly `orderOf lam` elements (free action) -/
theorem orb_ncard {r : ℕ} [NeZero r] (lam a : (ZMod r)ˣ) :
    (orb lam a).ncard = orderOf lam := by
  rw [orb_eq_image, Set.ncard_image_of_injective _ (mul_right_injective a)]
  rw [← Nat.card_coe_set_eq]
  simpa using Nat.card_zpowers lam

lemma mem_orb_self {r : ℕ} (lam a : (ZMod r)ˣ) : a ∈ orb lam a := ⟨0, by simp⟩

lemma orb_trans {r : ℕ} (lam a b : (ZMod r)ˣ) (h : b ∈ orb lam a) : orb lam b = orb lam a := by
  obtain ⟨j, rfl⟩ := h
  ext c
  constructor
  · rintro ⟨i, rfl⟩
    exact ⟨j + i, by simp [zpow_add, mul_assoc]⟩
  · rintro ⟨i, rfl⟩
    exact ⟨i - j, by simp [zpow_sub, mul_assoc]⟩

/-- orbits are either equal or disjoint: they partition the nonzero scalars -/
theorem orb_eq_or_disjoint {r : ℕ} (lam a b : (ZMod r)ˣ) :
    orb lam a = orb lam b ∨ Disjoint (orb lam a) (orb lam b) := by
  by_cases h : ∃ c, c ∈ orb lam a ∧ c ∈ orb lam b
  · left
    obtain ⟨c, hca, hcb⟩ := h
    rw [← orb_trans lam a c hca, ← orb_trans lam b c hcb]
  · right
    rw [Set.disjoint_left]
    intro c hca hcb
    exact h ⟨c, hca, hcb⟩

/-- the orbit count: `(r-1)/m` classes, `m * index = r - 1` -/
theorem orbit_count {r : ℕ} [Fact r.Prime] (lam : (ZMod r)ˣ) :
    orderOf lam * (Subgroup.zpowers lam).index = r - 1 := by
  have h := Subgroup.card_mul_index (Subgroup.zpowers lam)
  rw [Nat.card_zpowers, Nat.card_units] at h
  simpa [ZMod.card] using h

theorem order_dvd {r : ℕ} [Fact r.Prime] (lam : (ZMod r)ˣ) : orderOf lam ∣ r - 1 :=
  ⟨_, (orbit_count lam).symm⟩

section CM
variable {K : Type*} [Field K]
open scoped Classical

/-- j = 0: a root of `x^2 + x + 1` is a cube root of unity -/
theorem j0_cube {lam : K} (h : lam ^ 2 + lam + 1 = 0) : lam ^ 3 = 1 := by
  linear_combination (lam - 1) * h

theorem j0_neg_sixth {lam : K} (h : lam ^ 2 + lam + 1 = 0) : (-lam) ^ 6 = 1 := by
  have h3 := j0_cube h
  calc (-lam) ^ 6 = (lam ^ 3) ^ 2 := by ring
    _ = 1 := by rw [h3]; norm_num

theorem j0_ne_one {lam : K} (h3 : (3 : K) ≠ 0) (h : lam ^ 2 + lam + 1 = 0) : lam ≠ 1 := by
  intro e; rw [e] at h; apply h3; linear_combination h

/-- exact order 3 for a nontrivial cube root of unity from `x^2+x+1` -/
theorem j0_order3 {lam : K} (h3 : (3 : K) ≠ 0) (h : lam ^ 2 + lam + 1 = 0) :
    orderOf lam = 3 := by
  apply orderOf_eq_prime (j0_cube h) (j0_ne_one h3 h)

/-- exact order 6 of `-lam` (the generator of `G_6`) -/
theorem j0_order6 {lam : K} (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0)
    (h : lam ^ 2 + lam + 1 = 0) : orderOf (-lam) = 6 := by
  rw [orderOf_eq_iff (by norm_num)]
  refine ⟨j0_neg_sixth h, ?_⟩
  intro m hm hm0
  have c3 := j0_cube h
  interval_cases m
  · intro e
    have e1 : lam = -1 := by linear_combination -e
    rw [e1] at h
    exact one_ne_zero (by linear_combination h)
  · intro e
    have e2 : lam ^ 2 = 1 := by linear_combination e
    apply h3
    linear_combination (lam - 1) * e2 - (lam - 2) * h
  · intro e
    apply h2
    linear_combination -e - c3
  · intro e
    have e1 : lam = 1 := by linear_combination e - lam * c3
    exact j0_ne_one h3 h e1
  · intro e
    have e6 : lam ^ 2 = -1 := by linear_combination -e - lam ^ 2 * c3
    have e0 : lam = 0 := by linear_combination h - e6
    rw [e0] at c3
    exact one_ne_zero (by linear_combination -c3)

/-- j = 1728: a root of `x^2 + 1` has fourth power one -/
theorem j1728_fourth {i : K} (h : i ^ 2 + 1 = 0) : i ^ 4 = 1 := by
  linear_combination (i ^ 2 - 1) * h

theorem j1728_order4 {i : K} (h2 : (2 : K) ≠ 0) (h : i ^ 2 + 1 = 0) : orderOf i = 4 := by
  rw [orderOf_eq_iff (by norm_num)]
  refine ⟨j1728_fourth h, ?_⟩
  intro m hm hm0
  interval_cases m
  · intro e
    have e1 : i = 1 := by linear_combination e
    rw [e1] at h; apply h2; linear_combination h
  · intro e
    have e1 : i ^ 2 = 1 := by linear_combination e
    apply h2; linear_combination h - e1
  · intro e
    have e3 : i ^ 3 = -i := by linear_combination i * h
    have e1 : i = -1 := by linear_combination e3 - e
    rw [e1] at h; apply h2; linear_combination h

/-- the six-element group `G_6 = <-lam>` as an explicit finite set of the field -/
noncomputable def G6 (lam : K) : Finset K := (Finset.range 6).image (fun k => (-lam) ^ k)
noncomputable def G4 (i : K) : Finset K := (Finset.range 4).image (fun k => i ^ k)

theorem G6_card {lam : K} (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0) (h : lam ^ 2 + lam + 1 = 0) :
    (G6 lam).card = 6 := by
  have ho := j0_order6 h2 h3 h
  unfold G6
  rw [Finset.card_image_of_injOn, Finset.card_range]
  intro a ha b hb hab
  have := pow_injOn_Iio_orderOf (x := -lam)
  rw [ho] at this
  exact this (by simpa using ha) (by simpa using hb) hab

theorem G4_card {i : K} (h2 : (2 : K) ≠ 0) (h : i ^ 2 + 1 = 0) : (G4 i).card = 4 := by
  have ho := j1728_order4 h2 h
  unfold G4
  rw [Finset.card_image_of_injOn, Finset.card_range]
  intro a ha b hb hab
  have := pow_injOn_Iio_orderOf (x := i)
  rw [ho] at this
  exact this (by simpa using ha) (by simpa using hb) hab

theorem G6_sixth {lam : K} (h : lam ^ 2 + lam + 1 = 0) : ∀ x ∈ G6 lam, x ^ 6 = 1 := by
  intro x hx
  unfold G6 at hx
  obtain ⟨k, -, rfl⟩ := Finset.mem_image.mp hx
  rw [← pow_mul, mul_comm, pow_mul, j0_neg_sixth h, one_pow]

theorem G4_fourth {i : K} (h : i ^ 2 + 1 = 0) : ∀ x ∈ G4 i, x ^ 4 = 1 := by
  intro x hx
  unfold G4 at hx
  obtain ⟨k, -, rfl⟩ := Finset.mem_image.mp hx
  rw [← pow_mul, mul_comm, pow_mul, j1728_fourth h, one_pow]
end CM

/-! ### GLV kernel lattice -/

/-- `L = {(a,b) : a + b*lam = 0 (mod r)}` -/
def kerL (r : ℕ) (lam : ZMod r) : AddSubgroup (ℤ × ℤ) where
  carrier := {v | (v.1 : ZMod r) + (v.2 : ZMod r) * lam = 0}
  zero_mem' := by simp
  add_mem' := by
    intro u v hu hv
    simp only [Set.mem_setOf_eq, Prod.fst_add, Prod.snd_add, Int.cast_add] at *
    linear_combination hu + hv
  neg_mem' := by
    intro u hu
    simp only [Set.mem_setOf_eq, Prod.fst_neg, Prod.snd_neg, Int.cast_neg] at *
    linear_combination -hu

theorem mem_kerL {r : ℕ} {lam : ZMod r} {v : ℤ × ℤ} :
    v ∈ kerL r lam ↔ (v.1 : ZMod r) + (v.2 : ZMod r) * lam = 0 := Iff.rfl

/-- `(r, 0)` lies in the kernel lattice -/
theorem r_mem_kerL (r : ℕ) (lam : ZMod r) : ((r : ℤ), (0 : ℤ)) ∈ kerL r lam := by
  rw [mem_kerL]; simp

/-- `(-lam, 1)` lies in the kernel lattice for the lift `l` of `lam` -/
theorem lam_mem_kerL (r : ℕ) (l : ℤ) : (-l, (1 : ℤ)) ∈ kerL r (l : ZMod r) := by
  rw [mem_kerL]; simp

/-- closure: two decompositions of the same scalar differ by a lattice vector, and conversely -/
theorem same_scalar_iff {r : ℕ} {lam : ZMod r} (a b a' b' : ℤ) :
    ((a : ZMod r) + b * lam = a' + b' * lam) ↔ (a - a', b - b') ∈ kerL r lam := by
  rw [mem_kerL]
  push_cast
  constructor
  · intro h; linear_combination h
  · intro h; linear_combination h

/-! ### Exact Babai nearest plane (2D, over the rationals) -/

def dot (u v : ℚ × ℚ) : ℚ := u.1 * v.1 + u.2 * v.2
def vsm (c : ℚ) (u : ℚ × ℚ) : ℚ × ℚ := (c * u.1, c * u.2)
def vsub (u v : ℚ × ℚ) : ℚ × ℚ := (u.1 - v.1, u.2 - v.2)
def vadd (u v : ℚ × ℚ) : ℚ × ℚ := (u.1 + v.1, u.2 + v.2)

/-- Gram-Schmidt vector `b2* = b2 - (<b2,b1>/<b1,b1>) b1` -/
def gs (b1 b2 : ℚ × ℚ) : ℚ × ℚ := vsub b2 (vsm (dot b2 b1 / dot b1 b1) b1)

def npC2 (b1 b2 t : ℚ × ℚ) : ℤ := round (dot t (gs b1 b2) / dot (gs b1 b2) (gs b1 b2))
def npT1 (b1 b2 t : ℚ × ℚ) : ℚ × ℚ := vsub t (vsm (npC2 b1 b2 t) b2)
def npC1 (b1 b2 t : ℚ × ℚ) : ℤ := round (dot (npT1 b1 b2 t) b1 / dot b1 b1)
def npRes (b1 b2 t : ℚ × ℚ) : ℚ × ℚ := vsub (npT1 b1 b2 t) (vsm (npC1 b1 b2 t) b1)

section
variable {b1 b2 : ℚ × ℚ}

lemma dot_comm (u v : ℚ × ℚ) : dot u v = dot v u := by simp [dot]; ring

lemma b1_ne (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) : dot b1 b1 ≠ 0 := by
  intro e
  unfold dot at e
  have h1 : b1.1 = 0 := by nlinarith [sq_nonneg b1.1, sq_nonneg b1.2]
  have h2 : b1.2 = 0 := by nlinarith [sq_nonneg b1.1, sq_nonneg b1.2]
  apply h; rw [h1, h2]; ring

lemma mu_spec (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) :
    (dot b2 b1 / dot b1 b1) * dot b1 b1 = dot b2 b1 := div_mul_cancel₀ _ (b1_ne h)

lemma gs_orth (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) : dot b1 (gs b1 b2) = 0 := by
  have aux : ∀ μ : ℚ, dot b1 (vsub b2 (vsm μ b1)) = dot b1 b2 - μ * dot b1 b1 := by
    intro μ; simp only [dot, vsub, vsm]; ring
  unfold gs
  rw [aux, dot_comm b1 b2, mu_spec h]; ring

lemma gs_self (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) : dot b2 (gs b1 b2) = dot (gs b1 b2) (gs b1 b2) := by
  have h0 := gs_orth h
  have aux : ∀ μ : ℚ, dot b2 (vsub b2 (vsm μ b1)) - dot (vsub b2 (vsm μ b1)) (vsub b2 (vsm μ b1))
      = μ * dot b1 (vsub b2 (vsm μ b1)) := by
    intro μ; simp only [dot, vsub, vsm]; ring
  unfold gs at *
  have := aux (dot b2 b1 / dot b1 b1)
  rw [h0] at this
  linarith

lemma gs_ne (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) : dot (gs b1 b2) (gs b1 b2) ≠ 0 := by
  have aux : ∀ μ : ℚ, dot (vsub b2 (vsm μ b1)) (vsub b2 (vsm μ b1)) = 0 →
      b1.1 * b2.2 - b1.2 * b2.1 = 0 := by
    intro μ e
    simp only [dot, vsub, vsm] at e
    have h1 : b2.1 - μ * b1.1 = 0 := by nlinarith [sq_nonneg (b2.1 - μ * b1.1), sq_nonneg (b2.2 - μ * b1.2)]
    have h2 : b2.2 - μ * b1.2 = 0 := by nlinarith [sq_nonneg (b2.1 - μ * b1.1), sq_nonneg (b2.2 - μ * b1.2)]
    linear_combination b1.1 * h2 - b1.2 * h1
  intro e
  exact h (aux _ e)


/-- shifting the target by a lattice vector `z1 b1 + z2 b2` shifts the second coefficient by `z2` -/
theorem npC2_shift (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) (t : ℚ × ℚ) (z1 z2 : ℤ) :
    npC2 b1 b2 (vadd t (vadd (vsm z1 b1) (vsm z2 b2))) = npC2 b1 b2 t + z2 := by
  have hs := gs_ne h
  have h0 := gs_orth h
  have h2 := gs_self h
  have e : dot (vadd t (vadd (vsm z1 b1) (vsm z2 b2))) (gs b1 b2) =
      dot t (gs b1 b2) + z1 * dot b1 (gs b1 b2) + z2 * dot b2 (gs b1 b2) := by
    simp only [dot, vadd, vsm]; ring
  unfold npC2
  rw [e, h0, h2]
  have : (dot t (gs b1 b2) + z1 * 0 + z2 * dot (gs b1 b2) (gs b1 b2)) / dot (gs b1 b2) (gs b1 b2)
      = dot t (gs b1 b2) / dot (gs b1 b2) (gs b1 b2) + z2 := by
    field_simp; ring
  rw [this, round_add_intCast]

theorem npT1_shift (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) (t : ℚ × ℚ) (z1 z2 : ℤ) :
    npT1 b1 b2 (vadd t (vadd (vsm z1 b1) (vsm z2 b2))) = vadd (npT1 b1 b2 t) (vsm z1 b1) := by
  unfold npT1
  rw [npC2_shift h]
  ext <;> simp only [vsub, vadd, vsm] <;> push_cast <;> ring

theorem npC1_shift (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) (t : ℚ × ℚ) (z1 z2 : ℤ) :
    npC1 b1 b2 (vadd t (vadd (vsm z1 b1) (vsm z2 b2))) = npC1 b1 b2 t + z1 := by
  have hb := b1_ne h
  unfold npC1
  rw [npT1_shift h]
  have e : dot (vadd (npT1 b1 b2 t) (vsm z1 b1)) b1 = dot (npT1 b1 b2 t) b1 + z1 * dot b1 b1 := by
    simp only [dot, vadd, vsm]; ring
  rw [e]
  have : (dot (npT1 b1 b2 t) b1 + z1 * dot b1 b1) / dot b1 b1 = dot (npT1 b1 b2 t) b1 / dot b1 b1 + z1 := by
    field_simp
  rw [this, round_add_intCast]

/-- exact shift invariance: the residual of the nearest-plane reduction does not change
when the target moves by any lattice vector `z1 b1 + z2 b2`. -/
theorem npRes_shift (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) (t : ℚ × ℚ) (z1 z2 : ℤ) :
    npRes b1 b2 (vadd t (vadd (vsm z1 b1) (vsm z2 b2))) = npRes b1 b2 t := by
  unfold npRes
  rw [npT1_shift h, npC1_shift h]
  ext <;> simp only [vsub, vadd, vsm] <;> push_cast <;> ring

/-- residual is the target minus the integer combination `c1 b1 + c2 b2` of the basis -/
theorem npRes_eq (t : ℚ × ℚ) :
    npRes b1 b2 t = vsub t (vadd (vsm (npC1 b1 b2 t) b1) (vsm (npC2 b1 b2 t) b2)) := by
  unfold npRes npT1
  ext <;> simp only [vsub, vadd, vsm] <;> ring

/-- nearest-plane bounds: both Gram-Schmidt coordinates of the residual are at most 1/2 -/
theorem np_bound1 (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) (t : ℚ × ℚ) :
    |dot (npRes b1 b2 t) b1 / dot b1 b1| ≤ 1 / 2 := by
  have hb := b1_ne h
  have e : dot (npRes b1 b2 t) b1 / dot b1 b1 =
      dot (npT1 b1 b2 t) b1 / dot b1 b1 - npC1 b1 b2 t := by
    unfold npRes
    have : dot (vsub (npT1 b1 b2 t) (vsm (npC1 b1 b2 t) b1)) b1 =
        dot (npT1 b1 b2 t) b1 - npC1 b1 b2 t * dot b1 b1 := by
      simp only [dot, vsub, vsm]; ring
    rw [this]; field_simp
  rw [e]
  exact abs_sub_round _

theorem np_bound2 (h : b1.1 * b2.2 - b1.2 * b2.1 ≠ 0) (t : ℚ × ℚ) :
    |dot (npRes b1 b2 t) (gs b1 b2) / dot (gs b1 b2) (gs b1 b2)| ≤ 1 / 2 := by
  have hs := gs_ne h
  have h0 := gs_orth h
  have h2 := gs_self h
  have e : dot (npRes b1 b2 t) (gs b1 b2) / dot (gs b1 b2) (gs b1 b2) =
      dot t (gs b1 b2) / dot (gs b1 b2) (gs b1 b2) - npC2 b1 b2 t := by
    rw [npRes_eq]
    have : dot (vsub t (vadd (vsm (npC1 b1 b2 t) b1) (vsm (npC2 b1 b2 t) b2))) (gs b1 b2) =
        dot t (gs b1 b2) - npC1 b1 b2 t * dot b1 (gs b1 b2) - npC2 b1 b2 t * dot b2 (gs b1 b2) := by
      simp only [dot, vsub, vadd, vsm]; ring
    rw [this, h0, h2]; field_simp; ring
  rw [e]
  exact abs_sub_round _

end

/-! ### Integer form: the GLV decomposition produced by nearest plane -/

def q (v : ℤ × ℤ) : ℚ × ℚ := ((v.1 : ℚ), (v.2 : ℚ))

/-- integer residual of the nearest-plane reduction of the integer target `T` by the basis `B1, B2` -/
def npResZ (B1 B2 T : ℤ × ℤ) : ℤ × ℤ :=
  (T.1 - npC1 (q B1) (q B2) (q T) * B1.1 - npC2 (q B1) (q B2) (q T) * B2.1,
   T.2 - npC1 (q B1) (q B2) (q T) * B1.2 - npC2 (q B1) (q B2) (q T) * B2.2)

theorem q_shift (B1 B2 T : ℤ × ℤ) (z1 z2 : ℤ) :
    q (T + z1 • B1 + z2 • B2) = vadd (q T) (vadd (vsm z1 (q B1)) (vsm z2 (q B2))) := by
  ext <;> simp [q, vadd, vsm] <;> ring

theorem det_cast {B1 B2 : ℤ × ℤ} (h : B1.1 * B2.2 - B1.2 * B2.1 ≠ 0) :
    (q B1).1 * (q B2).2 - (q B1).2 * (q B2).1 ≠ 0 := by
  simp only [q]
  exact_mod_cast h

/-- the reduced vector is unchanged when the target is moved by any `z1 B1 + z2 B2` -/
theorem npResZ_shift {B1 B2 : ℤ × ℤ} (h : B1.1 * B2.2 - B1.2 * B2.1 ≠ 0) (T : ℤ × ℤ) (z1 z2 : ℤ) :
    npResZ B1 B2 (T + z1 • B1 + z2 • B2) = npResZ B1 B2 T := by
  have hd := det_cast h
  unfold npResZ
  rw [q_shift, npC1_shift hd, npC2_shift hd]
  ext <;> simp <;> ring

/-- the reduced vector is again a decomposition of the same scalar when `B1, B2` lie in the kernel lattice -/
theorem npResZ_valid {r : ℕ} {lam : ZMod r} {B1 B2 : ℤ × ℤ} (h1 : B1 ∈ kerL r lam)
    (h2 : B2 ∈ kerL r lam) (T : ℤ × ℤ) :
    ((T.1 : ZMod r) + T.2 * lam) = (npResZ B1 B2 T).1 + (npResZ B1 B2 T).2 * lam := by
  rw [same_scalar_iff]
  have hm : npC1 (q B1) (q B2) (q T) • B1 + npC2 (q B1) (q B2) (q T) • B2 ∈ kerL r lam :=
    AddSubgroup.add_mem _ (AddSubgroup.zsmul_mem _ h1 _) (AddSubgroup.zsmul_mem _ h2 _)
  convert hm using 1
  ext <;> simp [npResZ] <;> ring

/-- d-dimensional GLV/GLS pigeonhole: if every scalar mod `r` has a decomposition
`k = sum a_i lam_i` with all `|a_i| <= B`, then `r <= (2B+1)^d`. -/
theorem pigeon_d (r B d : ℕ) [NeZero r] (lam : Fin d → ZMod r)
    (h : ∀ k : ZMod r, ∃ a : Fin d → ℤ, (∀ i, |a i| ≤ B) ∧ k = ∑ i, (a i : ZMod r) * lam i) :
    r ≤ (2 * B + 1) ^ d := by
  let S : Finset (Fin d → ℤ) := Fintype.piFinset (fun _ => Finset.Icc (-(B : ℤ)) B)
  have hS : S.card = (2 * B + 1) ^ d := by
    simp only [S, Fintype.card_piFinset, Finset.prod_const, Finset.card_univ, Fintype.card_fin,
      Int.card_Icc]
    congr 1
    omega
  let f : (Fin d → ℤ) → ZMod r := fun a => ∑ i, (a i : ZMod r) * lam i
  have hsurj : Set.SurjOn f (S : Set (Fin d → ℤ)) Set.univ := by
    intro k _
    obtain ⟨a, ha, hk⟩ := h k
    refine ⟨a, ?_, hk.symm⟩
    simp only [S, Finset.mem_coe, Fintype.mem_piFinset, Finset.mem_Icc]
    intro i
    exact abs_le.mp (ha i)
  have := Finset.card_le_card_of_surjOn f (s := S) (t := (Finset.univ : Finset (ZMod r)))
    (by simpa using hsurj)
  rw [hS] at this
  simpa [ZMod.card] using this

/-- the two-dimensional barrier `r <= (2B+1)^2` -/
theorem pigeon_2 (r B : ℕ) [NeZero r] (lam : ZMod r)
    (h : ∀ k : ZMod r, ∃ a b : ℤ, |a| ≤ B ∧ |b| ≤ B ∧ k = a + b * lam) :
    r ≤ (2 * B + 1) ^ 2 := by
  apply pigeon_d r B 2 ![1, lam]
  intro k
  obtain ⟨a, b, ha, hb, hk⟩ := h k
  refine ⟨![a, b], ?_, ?_⟩
  · intro i; fin_cases i <;> simpa
  · simp [Fin.sum_univ_two, hk]

section Quot
variable {r : ℕ} [Fact r.Prime]
open scoped Classical

/-- the subgroup `H` of order `m` as a finset of units -/
noncomputable def Hfin (lam : (ZMod r)ˣ) : Finset (ZMod r)ˣ :=
  Finset.univ.filter (· ∈ Subgroup.zpowers lam)

theorem Hfin_card (lam : (ZMod r)ˣ) : (Hfin lam).card = orderOf lam := by
  unfold Hfin
  rw [← Fintype.card_subtype, ← Nat.card_eq_fintype_card]
  simpa using Nat.card_zpowers lam

theorem card_units' : Fintype.card (ZMod r)ˣ = r - 1 := by
  rw [ZMod.card_units_eq_totient, Nat.totient_prime (Fact.out)]

/-- quotient birthday cap, non-strict form: `k` stored classes whose pairwise ratios times the
`m`-element group cover every nonzero scalar force `r - 1 <= m * k^2`. -/
theorem cover_cap (lam : (ZMod r)ˣ) (X : Finset (ZMod r)ˣ)
    (hcov : ∀ a : (ZMod r)ˣ, ∃ x ∈ X, ∃ y ∈ X, ∃ h ∈ Subgroup.zpowers lam, a = x⁻¹ * y * h) :
    r - 1 ≤ orderOf lam * X.card ^ 2 := by
  let f : ((ZMod r)ˣ × (ZMod r)ˣ) × (ZMod r)ˣ → (ZMod r)ˣ := fun p => p.1.1⁻¹ * p.1.2 * p.2
  have hs : Set.SurjOn f ((X ×ˢ X) ×ˢ Hfin lam : Finset _) (Finset.univ : Finset (ZMod r)ˣ) := by
    intro a _
    obtain ⟨x, hx, y, hy, h, hh, rfl⟩ := hcov a
    exact ⟨((x, y), h), by simp [Hfin, hx, hy, hh], rfl⟩
  have := Finset.card_le_card_of_surjOn f hs
  rw [Finset.card_product, Finset.card_product, Hfin_card, Finset.card_univ, card_units'] at this
  nlinarith

/-- strict form for `k >= 2`: the diagonal pairs only produce the `m` elements of `H`. -/
theorem cover_cap_strict (lam : (ZMod r)ˣ) (X : Finset (ZMod r)ˣ) (hk : 2 ≤ X.card)
    (hcov : ∀ a : (ZMod r)ˣ, ∃ x ∈ X, ∃ y ∈ X, ∃ h ∈ Subgroup.zpowers lam, a = x⁻¹ * y * h) :
    r - 1 < orderOf lam * X.card ^ 2 := by
  let f : ((ZMod r)ˣ × (ZMod r)ˣ) × (ZMod r)ˣ → (ZMod r)ˣ := fun p => p.1.1⁻¹ * p.1.2 * p.2
  let U : Finset (ZMod r)ˣ := (X.offDiag ×ˢ Hfin lam).image f ∪ Hfin lam
  have hs : (Finset.univ : Finset (ZMod r)ˣ) ⊆ U := by
    intro a _
    obtain ⟨x, hx, y, hy, h, hh, rfl⟩ := hcov a
    by_cases hxy : x = y
    · subst hxy
      apply Finset.mem_union_right
      simpa [Hfin] using hh
    · apply Finset.mem_union_left
      exact Finset.mem_image.mpr ⟨((x, y), h), by simp [Hfin, hx, hy, hh, hxy], rfl⟩
  have h1 := Finset.card_le_card hs
  have h2 : U.card ≤ X.offDiag.card * (Hfin lam).card + (Hfin lam).card :=
    (Finset.card_union_le _ _).trans (by
      have := Finset.card_image_le (s := X.offDiag ×ˢ Hfin lam) (f := f)
      rw [Finset.card_product] at this
      omega)
  rw [Finset.card_univ, card_units', Finset.offDiag_card, Hfin_card] at *
  have hm : 0 < orderOf lam := orderOf_pos lam
  obtain ⟨j, hj⟩ : ∃ j, X.card = j + 2 := ⟨X.card - 2, by omega⟩
  rw [hj] at h2 ⊢
  have e : (j + 2) * (j + 2) - (j + 2) = (j + 2) * (j + 1) := by
    rw [Nat.mul_succ]; omega
  rw [e] at h2
  nlinarith

/-- collision-free sets of classes in the quotient `G / H` have `m * k <= r - 1`:
more than `(r-1)/m` samples force a collision. -/
theorem collision_free_card (lam : (ZMod r)ˣ) (X : Finset (ZMod r)ˣ)
    (hinj : ∀ x ∈ X, ∀ y ∈ X, (QuotientGroup.mk x : (ZMod r)ˣ ⧸ Subgroup.zpowers lam) =
      QuotientGroup.mk y → x = y) :
    orderOf lam * X.card ≤ r - 1 := by
  have h1 : X.card ≤ Nat.card ((ZMod r)ˣ ⧸ Subgroup.zpowers lam) := by
    have : (X.image (fun x => (QuotientGroup.mk x : (ZMod r)ˣ ⧸ Subgroup.zpowers lam))).card = X.card :=
      Finset.card_image_of_injOn (fun x hx y hy h => hinj x hx y hy h)
    rw [← this]
    classical
    exact (Finset.card_le_univ _).trans (by rw [Nat.card_eq_fintype_card])
  have h2 := orbit_count lam
  have h3 : Nat.card ((ZMod r)ˣ ⧸ Subgroup.zpowers lam) = (Subgroup.zpowers lam).index := rfl
  rw [h3] at h1
  calc orderOf lam * X.card ≤ orderOf lam * (Subgroup.zpowers lam).index := Nat.mul_le_mul_left _ h1
    _ = r - 1 := h2

end Quot

/-- sqrt(m) speedup cap from `N <= m * k^2` -/
theorem sqrt_cap (N m k : ℕ) (h : N ≤ m * k ^ 2) : Real.sqrt (N : ℝ) ≤ Real.sqrt (m : ℝ) * k := by
  have h' : (N : ℝ) ≤ (m : ℝ) * (k : ℝ) ^ 2 := by exact_mod_cast h
  calc Real.sqrt (N : ℝ) ≤ Real.sqrt ((m : ℝ) * (k : ℝ) ^ 2) := Real.sqrt_le_sqrt h'
    _ = Real.sqrt (m : ℝ) * k := by
      rw [Real.sqrt_mul (Nat.cast_nonneg m), Real.sqrt_sq (Nat.cast_nonneg k)]

theorem cap_G2 (N k : ℕ) (h : N ≤ 2 * k ^ 2) : Real.sqrt (N : ℝ) ≤ Real.sqrt 2 * k := by
  simpa using sqrt_cap N 2 k h

theorem cap_G4 (N k : ℕ) (h : N ≤ 4 * k ^ 2) : Real.sqrt (N : ℝ) ≤ 2 * k := by
  have := sqrt_cap N 4 k h
  have e : Real.sqrt ((4 : ℕ) : ℝ) = 2 := by
    rw [show (((4 : ℕ)) : ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  rwa [e] at this

theorem cap_G6 (N k : ℕ) (h : N ≤ 6 * k ^ 2) : Real.sqrt (N : ℝ) ≤ Real.sqrt 6 * k := by
  simpa using sqrt_cap N 6 k h

/-- the classical barrier survives: for every `m <= 6`, `k >= sqrt N / sqrt 6` -/
theorem theta_sqrt (N m k : ℕ) (hm : m ≤ 6) (h : N ≤ m * k ^ 2) :
    Real.sqrt (N : ℝ) ≤ Real.sqrt 6 * k := by
  apply cap_G6
  nlinarith [Nat.zero_le (k ^ 2)]

section Inst
variable {r : ℕ} [Fact r.Prime]

lemma two_ne : (2 : ZMod r) ≠ 0 ∨ r = 2 := by
  by_cases h : r = 2
  · exact Or.inr h
  · left
    intro e
    have : ((2 : ℕ) : ZMod r) = 0 := by exact_mod_cast e
    rw [ZMod.natCast_eq_zero_iff] at this
    exact h ((Nat.prime_dvd_prime_iff_eq Fact.out Nat.prime_two).mp this)

lemma two_ne' (h : r ≠ 2) : (2 : ZMod r) ≠ 0 := (two_ne).resolve_right h

lemma three_ne' (h : r ≠ 3) : (3 : ZMod r) ≠ 0 := by
  intro e
  have : ((3 : ℕ) : ZMod r) = 0 := by exact_mod_cast e
  rw [ZMod.natCast_eq_zero_iff] at this
  exact h ((Nat.prime_dvd_prime_iff_eq Fact.out Nat.prime_three).mp this)

/-- exact order 6 of the unit `-lam` for a primitive cube root of unity (j = 0) -/
theorem unit_order6 (hr2 : r ≠ 2) (hr3 : r ≠ 3) (lam : (ZMod r)ˣ)
    (h : (lam : ZMod r) ^ 2 + lam + 1 = 0) : orderOf (-lam) = 6 := by
  rw [← orderOf_units]
  have := j0_order6 (two_ne' hr2) (three_ne' hr3) h
  simpa using this

/-- exact order 4 of the unit `i` for j = 1728 -/
theorem unit_order4 (hr2 : r ≠ 2) (i : (ZMod r)ˣ) (h : (i : ZMod r) ^ 2 + 1 = 0) :
    orderOf i = 4 := by
  rw [← orderOf_units]
  exact j1728_order4 (two_ne' hr2) h

theorem unit_order2 (hr2 : r ≠ 2) : orderOf (-1 : (ZMod r)ˣ) = 2 := by
  rw [← orderOf_units]
  have h2 := two_ne' hr2
  apply orderOf_eq_prime
  · simp
  · intro e
    apply h2
    simp at e
    linear_combination -e

/-- G_6 quotient cap: sample sets whose ratios, together with `G_6 = <-lam>`, cover all nonzero
scalars satisfy `r - 1 <= 6 k^2` (strict for `k >= 2`), hence `k >= sqrt(r-1)/sqrt 6`. -/
theorem G6_quotient_cap (hr2 : r ≠ 2) (hr3 : r ≠ 3) (lam : (ZMod r)ˣ)
    (h : (lam : ZMod r) ^ 2 + lam + 1 = 0) (X : Finset (ZMod r)ˣ)
    (hcov : ∀ a : (ZMod r)ˣ, ∃ x ∈ X, ∃ y ∈ X, ∃ g ∈ Subgroup.zpowers (-lam), a = x⁻¹ * y * g) :
    r - 1 ≤ 6 * X.card ^ 2 ∧ Real.sqrt ((r - 1 : ℕ) : ℝ) ≤ Real.sqrt 6 * X.card := by
  have h1 := cover_cap (-lam) X hcov
  rw [unit_order6 hr2 hr3 lam h] at h1
  exact ⟨h1, cap_G6 _ _ h1⟩

theorem G4_quotient_cap (hr2 : r ≠ 2) (i : (ZMod r)ˣ) (h : (i : ZMod r) ^ 2 + 1 = 0)
    (X : Finset (ZMod r)ˣ)
    (hcov : ∀ a : (ZMod r)ˣ, ∃ x ∈ X, ∃ y ∈ X, ∃ g ∈ Subgroup.zpowers i, a = x⁻¹ * y * g) :
    r - 1 ≤ 4 * X.card ^ 2 ∧ Real.sqrt ((r - 1 : ℕ) : ℝ) ≤ 2 * X.card := by
  have h1 := cover_cap i X hcov
  rw [unit_order4 hr2 i h] at h1
  exact ⟨h1, cap_G4 _ _ h1⟩

theorem G2_quotient_cap (hr2 : r ≠ 2) (X : Finset (ZMod r)ˣ)
    (hcov : ∀ a : (ZMod r)ˣ, ∃ x ∈ X, ∃ y ∈ X, ∃ g ∈ Subgroup.zpowers (-1 : (ZMod r)ˣ),
      a = x⁻¹ * y * g) :
    r - 1 ≤ 2 * X.card ^ 2 ∧ Real.sqrt ((r - 1 : ℕ) : ℝ) ≤ Real.sqrt 2 * X.card := by
  have h1 := cover_cap (-1) X hcov
  rw [unit_order2 hr2] at h1
  exact ⟨h1, cap_G2 _ _ h1⟩

end Inst

end GLVBarrier
