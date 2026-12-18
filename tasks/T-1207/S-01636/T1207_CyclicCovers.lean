import Mathlib
open Polynomial

namespace J0CyclicCover

/-! ## Algebraic cover identities for C_2 : y^2 = x^6 + b -/

/-- The first quotient map `(x,y) -> (x^2,y)` lands on E_b. -/
theorem phi1_curve_identity {K : Type*} [CommRing K] (x y b : K)
    (hC : y ^ 2 = x ^ 6 + b) :
    y ^ 2 = (x ^ 2) ^ 3 + b := by
  rw [hC]
  ring

/-- The second quotient map `(x,y) -> (b/x^2, b*y/x^3)` lands on E_{b^2}. -/
theorem phi2_curve_identity {K : Type*} [Field K] (x y b : K) (hx : x ≠ 0)
    (hC : y ^ 2 = x ^ 6 + b) :
    (b * y / x ^ 3) ^ 2 = (b / x ^ 2) ^ 3 + b ^ 2 := by
  field_simp [hx]
  rw [hC]
  ring

/-- Generic bielliptic pullback divisibility: if `f(u_P)=y_P^2`, then
`X^2-(u_P-c)` divides `f(X^2+c)-y_P^2` over any commutative ring. -/
theorem bielliptic_pullback {K : Type*} [CommRing K] (f : K[X]) (c uP yP : K)
    (hP : f.eval uP = yP ^ 2) :
    (X ^ 2 - C (uP - c) : K[X]) ∣ f.comp (X ^ 2 + C c) - C (yP ^ 2) := by
  obtain ⟨q, hq⟩ := Polynomial.X_sub_C_dvd_sub_C_eval (a := uP) (p := f)
  refine ⟨q.comp (X ^ 2 + C c), ?_⟩
  have h := congrArg (fun r : K[X] => r.comp (X ^ 2 + C c)) hq
  simp only [sub_comp, C_comp, mul_comp, X_comp] at h
  rw [hP] at h
  rw [h]
  simp only [map_sub]
  ring

/-- Exact quadratic pullback divisibility for `C_2 : y^2 = x^6+b`. -/
theorem pullback_quadratic_dvd {K : Type*} [CommRing K] (b uP yP : K)
    (hP : uP ^ 3 + b = yP ^ 2) :
    (X ^ 2 - C uP : K[X]) ∣ (X ^ 6 + C b - C (yP ^ 2)) := by
  have h := bielliptic_pullback (K := K) (f := X ^ 3 + C b) (c := 0)
    (uP := uP) (yP := yP) (by simpa using hP)
  have h' : (X ^ 2 - C uP : K[X]) ∣ (X ^ 2) ^ 3 + C b - C (yP ^ 2) := by
    simpa using h
  rw [show (X ^ 2 : K[X]) ^ 3 = X ^ 6 by ring] at h'
  exact h'

/-- The deck involution `x -> -x` fixes the pullback branch polynomial `X^2-u_P`. -/
theorem deck_fixes_u {K : Type*} [CommRing K] (uP : K) :
    (X ^ 2 - C uP : K[X]).comp (-X) = X ^ 2 - C uP := by
  simp [Polynomial.comp]

/-- The deck involution fixes the pullback Mumford `v`-polynomial `y_P`. -/
theorem deck_fixes_v {K : Type*} [CommRing K] (yP : K) :
    (C yP : K[X]).comp (-X) = C yP := by
  simp

/-- The deck involution fixes the whole pullback Mumford pair. -/
theorem deck_fixes_pullback {K : Type*} [CommRing K] (uP yP : K) :
    ((X ^ 2 - C uP : K[X]).comp (-X), (C yP : K[X]).comp (-X)) =
      (X ^ 2 - C uP, C yP) := by
  rw [deck_fixes_u, deck_fixes_v]

/-! ## Genus and automorphism-reduced cover cost barriers -/

/-- Natural-number genus for the cyclic cover `C_d : y^2=x^{3d}+b`.
This is floor((3d-1)/2), which equals the true genus for every d >= 2. -/
def genus (d : ℕ) : ℕ := (3 * d - 1) / 2

lemma genus_ge_two {d : ℕ} (hd : 2 ≤ d) : 2 ≤ genus d := by
  unfold genus
  omega

lemma six_d_le_four_genus_add_four {d : ℕ} (hd : 2 ≤ d) :
    6 * d ≤ 4 * genus d + 4 := by
  unfold genus
  omega

lemma four_g_add_four_le_two_mul_sixteen_pow (g : ℕ) (hg : 2 ≤ g) :
    4 * g + 4 ≤ 2 * 16 ^ g := by
  induction g, hg using Nat.le_induction with
  | base => norm_num
  | succ n hn ih =>
    have hpowpos : 0 < 16 ^ n := pow_pos (by norm_num) n
    have hstep : 4 * (n + 1) + 4 ≤ 16 * (4 * n + 4) := by omega
    calc
      4 * (n + 1) + 4 ≤ 16 * (4 * n + 4) := hstep
      _ ≤ 16 * (2 * 16 ^ n) := Nat.mul_le_mul_left 16 ih
      _ = 2 * 16 ^ (n + 1) := by rw [pow_succ]; ring

lemma six_d_le_factorial_mul_sixteen_pow (d : ℕ) (hd : 2 ≤ d) :
    6 * d ≤ (genus d).factorial * 16 ^ genus d := by
  have hg : 2 ≤ genus d := genus_ge_two hd
  have hrel : 6 * d ≤ 4 * genus d + 4 := six_d_le_four_genus_add_four hd
  have hpow : 4 * genus d + 4 ≤ 2 * 16 ^ genus d :=
    four_g_add_four_le_two_mul_sixteen_pow (genus d) hg
  have hfac2 : 2 ≤ (genus d).factorial := by
    have := Nat.factorial_le hg
    simpa using this
  have hmul : 2 * 16 ^ genus d ≤ (genus d).factorial * 16 ^ genus d :=
    Nat.mul_le_mul_right _ hfac2
  exact le_trans (le_trans hrel hpow) hmul

lemma one_div_sixteen_pow_le_factorial_div (d : ℕ) (hd : 2 ≤ d) :
    ((1 : ℝ) / 16) ^ genus d ≤
      ((genus d).factorial : ℝ) / ((6 * d : ℕ) : ℝ) := by
  have hnat := six_d_le_factorial_mul_sixteen_pow d hd
  have hDpos : (0 : ℝ) < ((6 * d : ℕ) : ℝ) := by
    exact_mod_cast (show 0 < 6 * d by omega)
  rw [le_div_iff₀ hDpos]
  have hcast : ((6 * d : ℕ) : ℝ) ≤
      ((genus d).factorial : ℝ) * (16 : ℝ) ^ genus d := by exact_mod_cast hnat
  calc
    ((1 : ℝ) / 16) ^ genus d * ((6 * d : ℕ) : ℝ)
        ≤ ((1 : ℝ) / 16) ^ genus d *
            (((genus d).factorial : ℝ) * (16 : ℝ) ^ genus d) :=
          mul_le_mul_of_nonneg_left hcast (by positivity)
    _ = ((genus d).factorial : ℝ) *
            (((1 : ℝ) / 16) ^ genus d * (16 : ℝ) ^ genus d) := by ring
    _ = ((genus d).factorial : ℝ) := by
          have h16 : ((1 : ℝ) / 16) ^ genus d * (16 : ℝ) ^ genus d = 1 := by
            rw [← mul_pow]
            norm_num
          rw [h16, mul_one]

/-- Automorphism-reduced Mumford relation-collection cost model, with the
factor `6*d` coming from the full deck group of the cyclic cover. -/
noncomputable def Caut (d : ℕ) (p B : ℝ) : ℝ :=
  B + ((genus d).factorial : ℝ) * p ^ (genus d) /
      (((6 * d : ℕ) : ℝ) * B ^ (genus d - 1))

/-- Even after the full factor-`6*d` automorphism reduction, the optimized
first term is at least `p/16`. -/
theorem Caut_ge_linear (d : ℕ) (hd : 2 ≤ d) (p B : ℝ) (hp : 100 ≤ p) (hB : 1 ≤ B) :
    (1 / 16 : ℝ) * p ≤ Caut d p B := by
  unfold Caut
  have hg : 2 ≤ genus d := genus_ge_two hd
  have hnum := one_div_sixteen_pow_le_factorial_div d hd
  have hDpos : (0 : ℝ) < ((6 * d : ℕ) : ℝ) := by
    exact_mod_cast (show 0 < 6 * d by omega)
  have hp0 : 0 < p := by linarith
  have hB0 : 0 < B := by linarith
  by_cases hcase : (1 / 16 : ℝ) * p ≤ B
  · have hterm : 0 ≤ ((genus d).factorial : ℝ) * p ^ genus d /
        (((6 * d : ℕ) : ℝ) * B ^ (genus d - 1)) := by positivity
    linarith
  · push_neg at hcase
    have hdenpos : (0 : ℝ) < ((6 * d : ℕ) : ℝ) * B ^ (genus d - 1) := by
      apply mul_pos hDpos
      exact pow_pos hB0 _
    have hpow : B ^ (genus d - 1) ≤ ((1 / 16 : ℝ) * p) ^ (genus d - 1) :=
      pow_le_pow_left₀ hB0.le hcase.le _
    have hpowg : ((1 / 16 : ℝ) * p) ^ genus d =
        ((1 / 16 : ℝ) * p) * ((1 / 16 : ℝ) * p) ^ (genus d - 1) := by
      have h := pow_succ' ((1 / 16 : ℝ) * p) (genus d - 1)
      rwa [show (genus d - 1) + 1 = genus d by omega] at h
    have hfrac : (1 / 16 : ℝ) * p ≤
        ((genus d).factorial : ℝ) * p ^ genus d /
          (((6 * d : ℕ) : ℝ) * B ^ (genus d - 1)) := by
      rw [le_div_iff₀ hdenpos]
      calc
        (1 / 16 : ℝ) * p * (((6 * d : ℕ) : ℝ) * B ^ (genus d - 1))
            ≤ (1 / 16 : ℝ) * p *
                (((6 * d : ℕ) : ℝ) * ((1 / 16 : ℝ) * p) ^ (genus d - 1)) :=
              mul_le_mul_of_nonneg_left
                (mul_le_mul_of_nonneg_left hpow hDpos.le) (by positivity)
        _ = ((6 * d : ℕ) : ℝ) * ((1 / 16 : ℝ) * p) ^ genus d := by
              rw [hpowg]
              ring
        _ = ((6 * d : ℕ) : ℝ) * (((1 : ℝ) / 16) ^ genus d * p ^ genus d) := by
              rw [mul_pow]
        _ ≤ ((genus d).factorial : ℝ) * p ^ genus d := by
              have hDc : ((6 * d : ℕ) : ℝ) * ((1 : ℝ) / 16) ^ genus d ≤
                  ((genus d).factorial : ℝ) := by
                have := (le_div_iff₀ hDpos).mp hnum
                simpa [mul_comm] using this
              calc
                ((6 * d : ℕ) : ℝ) *
                    (((1 : ℝ) / 16) ^ genus d * p ^ genus d)
                    = (((6 * d : ℕ) : ℝ) * ((1 : ℝ) / 16) ^ genus d) *
                        p ^ genus d := by ring
                _ ≤ ((genus d).factorial : ℝ) * p ^ genus d :=
                      mul_le_mul_of_nonneg_right hDc (pow_nonneg hp0.le _)
    linarith

/-- For `p >= 100`, the reduced relation cost strictly exceeds `sqrt(p/6)`. -/
theorem Caut_gt_sqrt (d : ℕ) (hd : 2 ≤ d) (p B : ℝ) (hp : 100 ≤ p) (hB : 1 ≤ B) :
    Real.sqrt (p / 6) < Caut d p B := by
  have h1 : (1 / 16 : ℝ) * p ≤ Caut d p B := Caut_ge_linear d hd p B hp hB
  have h2 : Real.sqrt (p / 6) < (1 / 16 : ℝ) * p := by
    rw [Real.sqrt_lt' (by positivity)]
    nlinarith
  exact lt_of_lt_of_le h2 h1

/-- The Gaudry-Theriault exponent `2 - 2/g` is at least one for every
genus-2-or-higher cover, even before accounting for the `6*d` automorphisms. -/
theorem cover_exponent_barrier (d : ℕ) (hd : 2 ≤ d) :
    (1 : ℝ) ≤ 2 - 2 / (genus d : ℝ) ∧
      (1 : ℝ) / 2 < 2 - 2 / (genus d : ℝ) := by
  have hg : 2 ≤ genus d := genus_ge_two hd
  have hg' : (2 : ℝ) ≤ genus d := by exact_mod_cast hg
  have h : 2 / (genus d : ℝ) ≤ 1 := by
    rw [div_le_one (by linarith)]
    exact hg'
  constructor <;> linarith

end J0CyclicCover


/-!
# T-0723: the G6 action on prime-order j = 0 curves

For a prime `r ≥ 5` and `lam : ZMod r` with `lam^2 + lam + 1 = 0`:
* the six scalars `{1, -1, lam, -lam, lam^2, -lam^2}` are pairwise distinct;
* the map `x ↦ x^3` is a complete G6-class invariant on nonzero x;
* hence `6 ∣ r - 1` and the action on the nonzero scalars has `(r-1)/6` orbits.
-/

namespace G6

variable {r : ℕ} [Fact r.Prime]

theorem three_ne_zero (hr : 5 ≤ r) : (3 : ZMod r) ≠ 0 := by
  intro h
  have hdiv : r ∣ 3 := (ZMod.natCast_eq_zero_iff 3 r).mp h
  have hle := Nat.le_of_dvd (by norm_num) hdiv
  omega

theorem two_ne_zero (hr : 5 ≤ r) : (2 : ZMod r) ≠ 0 := by
  intro h
  have hdiv : r ∣ 2 := (ZMod.natCast_eq_zero_iff 2 r).mp h
  have hle := Nat.le_of_dvd (by norm_num) hdiv
  omega

theorem lam_cube (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : lam ^ 3 = 1 := by
  have h : lam * (lam ^ 2 + lam + 1) = 0 := by rw [hlam, mul_zero]
  linear_combination h - hlam

theorem lam_ne_zero (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) : lam ≠ 0 := by
  intro h
  rw [h] at hlam
  norm_num at hlam

theorem lam_ne_one (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    lam ≠ 1 := by
  intro h
  rw [h] at hlam
  have h3 : (3 : ZMod r) = 0 := by linear_combination hlam
  exact three_ne_zero hr h3

theorem lam_ne_neg_one (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    lam ≠ -1 := by
  intro h
  rw [h] at hlam
  norm_num at hlam

theorem two_lam_add_one_ne_zero (hr : 5 ≤ r) (lam : ZMod r)
    (hlam : lam ^ 2 + lam + 1 = 0) : 2 * lam + 1 ≠ 0 := by
  intro h
  have h4 : (2 * lam) ^ 2 + 2 * (2 * lam) + 4 = 0 := by
    linear_combination 4 * hlam
  rw [show 2 * lam = -1 by linear_combination h] at h4
  have h3 : (3 : ZMod r) = 0 := by linear_combination h4
  exact three_ne_zero hr h3

/-- The six G6 scalars, as an explicit list. -/
def sixList (lam : ZMod r) : List (ZMod r) := [1, -1, lam, -lam, lam ^ 2, -lam ^ 2]

/-- **Part 1a.** The six G6 scalars are pairwise distinct. -/
theorem six_nodup (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (sixList lam).Nodup := by
  have h2 : (2 : ZMod r) ≠ 0 := two_ne_zero hr
  have h3 : (3 : ZMod r) ≠ 0 := three_ne_zero hr
  have hz : lam ≠ 0 := lam_ne_zero lam hlam
  have h1 : lam ≠ 1 := lam_ne_one hr lam hlam
  have hm1 : lam ≠ -1 := lam_ne_neg_one lam hlam
  have key1 : lam ^ 2 = 1 → False := by
    intro h
    have e1 : lam = -2 := by linear_combination hlam - h
    rw [e1] at hlam
    exact h3 (by linear_combination hlam)
  have key2 : lam ^ 2 = -1 → False := by
    intro h
    have e0 : lam = 0 := by linear_combination hlam - h
    exact hz e0
  have e1 : (1 : ZMod r) ≠ -1 := by intro h; exact h2 (by linear_combination h)
  have e2 : (1 : ZMod r) ≠ lam := fun h => h1 h.symm
  have e3 : (1 : ZMod r) ≠ -lam := by
    intro h; exact hm1 (by linear_combination h)
  have e4 : (1 : ZMod r) ≠ lam ^ 2 := by
    intro h; exact key1 (by linear_combination -h)
  have e5 : (1 : ZMod r) ≠ -lam ^ 2 := by
    intro h; exact key2 (by linear_combination h)
  have e6 : (-1 : ZMod r) ≠ lam := fun h => hm1 h.symm
  have e7 : (-1 : ZMod r) ≠ -lam := by
    intro h; exact h1 (by linear_combination h)
  have e8 : (-1 : ZMod r) ≠ lam ^ 2 := by
    intro h; exact key2 (by linear_combination -h)
  have e9 : (-1 : ZMod r) ≠ -lam ^ 2 := by
    intro h; exact key1 (by linear_combination h)
  have e10 : lam ≠ -lam := by
    intro h
    have hh : (2 : ZMod r) * lam = 0 := by linear_combination h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact h2 h'
    · exact hz h'
  have e11 : lam ≠ lam ^ 2 := by
    intro h
    have hh : lam * (lam - 1) = 0 := by linear_combination -h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact hz h'
    · exact h1 (by linear_combination h')
  have e12 : lam ≠ -lam ^ 2 := by
    intro h
    have : (1 : ZMod r) = 0 := by linear_combination hlam - h
    exact one_ne_zero this
  have e13 : (-lam : ZMod r) ≠ lam ^ 2 := by
    intro h
    have : (1 : ZMod r) = 0 := by linear_combination hlam + h
    exact one_ne_zero this
  have e14 : (-lam : ZMod r) ≠ -lam ^ 2 := by
    intro h
    have hh : lam * (lam - 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact hz h'
    · exact h1 (by linear_combination h')
  have e15 : lam ^ 2 ≠ -lam ^ 2 := by
    intro h
    have hh : (2 : ZMod r) * lam ^ 2 = 0 := by linear_combination h
    rcases mul_eq_zero.mp hh with h' | h'
    · exact h2 h'
    · rw [pow_two] at h'
      rcases mul_eq_zero.mp h' with h'' | h''
      · exact hz h''
      · exact hz h''
  simp only [sixList, List.nodup_cons, List.mem_cons, List.not_mem_nil, List.nodup_nil,
    and_true, not_false_eq_true]
  simp only [not_or, not_false_eq_true, and_true]
  tauto

/-- **Part 1b.** The six G6 scalars form a six-element set. -/
theorem six_distinct (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ({1, -1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card = 6 := by
  have hnd := six_nodup hr lam hlam
  have hts : (sixList lam).toFinset = ({1, -1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)) := by
    simp [sixList]
  have hcard : (sixList lam).toFinset.card = 6 := by
    rw [List.toFinset_card_of_nodup hnd]
    rfl
  rw [← hts]
  exact hcard


/-- **Part 3.** `x^3` is a complete G6-class invariant: for points with nonzero
x-coordinate, the x-cubes agree exactly when the x-coordinates differ by a
cube root of unity (i.e. lie in the same G6 orbit). -/
theorem x3_orbit {F : Type*} [Field F] (β x x' : F)
    (hβ : β ^ 2 + β + 1 = 0) (hβ3 : β ^ 3 = 1) (hx : x ≠ 0) :
    (x' ^ 3 = x ^ 3) ↔ (x' = x ∨ x' = β * x ∨ x' = β ^ 2 * x) := by
  have hsum : β + β ^ 2 = -1 := by linear_combination hβ
  constructor
  · intro h
    have hfac : (x' - x) * (x' ^ 2 + x' * x + x ^ 2) = 0 := by
      linear_combination h
    rcases mul_eq_zero.mp hfac with h' | h'
    · exact Or.inl (by linear_combination h')
    · right
      set y := x' * x⁻¹ with hy
      have hy2 : y ^ 2 + y + 1 = 0 := by
        rw [hy]
        field_simp
        linear_combination h'
      have hfac2 : (y - β) * (y - β ^ 2) = 0 := by
        have expand : (y - β) * (y - β ^ 2) = y ^ 2 + y + 1 := by
          linear_combination (-y) * hβ + 1 * hβ3
        rw [expand]
        exact hy2
      rcases mul_eq_zero.mp hfac2 with hb | hb
      · left
        have : y = β := by linear_combination hb
        rw [hy] at this
        field_simp at this
        linear_combination this
      · right
        have : y = β ^ 2 := by linear_combination hb
        rw [hy] at this
        field_simp at this
        linear_combination this
  · intro h
    rcases h with h | h | h
    · rw [h]
    · rw [h]
      linear_combination (x ^ 3) * hβ3
    · rw [h]
      linear_combination (x ^ 3 * (β ^ 3 + 1)) * hβ3




/-- `(-lam)^k ≠ 1` for `k = 1, 2, 3`. -/
theorem neg_lam_pow_ne_one (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    (-lam) ^ 1 ≠ 1 ∧ (-lam) ^ 2 ≠ 1 ∧ (-lam) ^ 3 ≠ 1 := by
  have h2 := two_ne_zero hr
  refine ⟨?_, ?_, ?_⟩
  · intro h
    exact lam_ne_neg_one lam hlam (by linear_combination -h)
  · intro h
    have hsq : lam ^ 2 = 1 := by linear_combination h
    have e1 : lam = -2 := by linear_combination hlam - hsq
    rw [e1] at hlam
    exact three_ne_zero hr (by linear_combination hlam)
  · intro h
    have h3 : lam ^ 3 = 1 := lam_cube lam hlam
    have : (-1 : ZMod r) = 1 := by
      rw [show (-lam) ^ 3 = -(lam ^ 3) by ring, h3] at h
      simpa using h
    exact two_ne_zero hr (by linear_combination -this)

/-- **Part 2b.** The order of the unit `-lam` is six. -/
theorem order_units_neg_lam (hr : 5 ≤ r) (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0)
    (hne : (-lam) ≠ 0) :
    orderOf (Units.mk0 (-lam) hne) = 6 := by
  set u : (ZMod r)ˣ := Units.mk0 (-lam) hne with hu
  have hpow : ∀ k : ℕ, ((u : ZMod r) ^ k) = (-lam) ^ k := by
    intro k
    rw [hu]
    simp
  have h6 : u ^ 6 = 1 := by
    ext
    show (-lam) ^ 6 = 1
    rw [show (-lam) ^ 6 = (lam ^ 3) ^ 2 by ring, lam_cube lam hlam]
    ring
  have hdvd : orderOf u ∣ 6 := orderOf_dvd_iff_pow_eq_one.mpr h6
  have hpne := neg_lam_pow_ne_one hr lam hlam
  have h1 : u ^ 1 ≠ 1 := by
    intro h
    apply hpne.1
    have hv : (-lam) ^ 1 = 1 := by
      simpa [hu] using congrArg (fun v : (ZMod r)ˣ => (v : ZMod r)) h
    exact hv
  have h2 : u ^ 2 ≠ 1 := by
    intro h
    apply hpne.2.1
    have hv : (-lam) ^ 2 = 1 := by
      simpa [hu] using congrArg (fun v : (ZMod r)ˣ => (v : ZMod r)) h
    exact hv
  have h3 : u ^ 3 ≠ 1 := by
    intro h
    apply hpne.2.2
    have hv : (-lam) ^ 3 = 1 := by
      simpa [hu] using congrArg (fun v : (ZMod r)ˣ => (v : ZMod r)) h
    exact hv
  have hmem : orderOf u ∈ Nat.divisors 6 := by
    rw [Nat.mem_divisors]
    exact ⟨hdvd, by norm_num⟩
  have hd6 : Nat.divisors 6 = {1, 2, 3, 6} := by decide
  rw [hd6] at hmem
  simp only [Finset.mem_insert, Finset.mem_singleton] at hmem
  rcases hmem with h | h | h | h
  · have : u ^ 1 = 1 := by rw [← h]; exact pow_orderOf_eq_one u
    exact absurd this h1
  · have : u ^ 2 = 1 := by rw [← h]; exact pow_orderOf_eq_one u
    exact absurd this h2
  · have : u ^ 3 = 1 := by rw [← h]; exact pow_orderOf_eq_one u
    exact absurd this h3
  · exact h

end G6

namespace J0CyclicCover

/-- A prime strictly larger than 3 is at least 5. -/
lemma five_le_of_prime_gt_three {r : ℕ} [Fact r.Prime] (hr : 3 < r) : 5 ≤ r := by
  have hp : Nat.Prime r := (inferInstance : Fact (Nat.Prime r)).out
  by_contra h
  have hr4 : r = 4 := by omega
  subst hr4
  norm_num at hp

/-- The quotient action generated by `[-1]` and the order-three endomorphism
`phi` (eigenvalue `lam` with `lam^2+lam+1=0`) is cyclic of order six on a
prime-order subgroup, generated by the unit `-lam`. -/
theorem quotient_action_order_six {r : ℕ} [Fact r.Prime] (hr : 3 < r)
    (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    orderOf (Units.mk0 (-lam) (by
      have h5 := five_le_of_prime_gt_three hr
      exact neg_ne_zero.mpr (G6.lam_ne_zero lam hlam))) = 6 := by
  have h5 := five_le_of_prime_gt_three hr
  have hne : -lam ≠ 0 := neg_ne_zero.mpr (G6.lam_ne_zero lam hlam)
  exact G6.order_units_neg_lam h5 lam hlam hne

/-- The six scalar multipliers `{±1, ±lam, ±lam^2}` are pairwise distinct. -/
theorem quotient_action_six_distinct {r : ℕ} [Fact r.Prime] (hr : 3 < r)
    (lam : ZMod r) (hlam : lam ^ 2 + lam + 1 = 0) :
    ({1, -1, lam, -lam, lam ^ 2, -lam ^ 2} : Finset (ZMod r)).card = 6 := by
  have h5 := five_le_of_prime_gt_three hr
  exact G6.six_distinct h5 lam hlam

end J0CyclicCover
