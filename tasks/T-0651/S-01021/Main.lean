import Mathlib

/-!
# T-0651: assembly of the psi = sqrt(-3) cubic-fiber barrier on j = 0 curves

Components of the parent goal:

* **R1 (proved here):** the cubic-fiber discriminant collapse
  `discr (X^3 + 3 xR X^2 + 4b) = (12 sigma yR)^2 * b = -432 b (xR^3 + b)`
  under `sigma^2 = -3` and `yR^2 = xR^3 + b`.
* **R2 (hypothesis, subtask T-0675):** a separable cubic over a finite field
  with non-square discriminant has exactly one rational root and an irreducible
  monic quadratic cofactor.  It is stated explicitly as `SplittingLemma F` and
  is the only unproved input of the assembly.
* **R3 (proved here, first kernel-checked in S-01013):** the global-invariant
  impossibility and the finite-defect pole-count bound
  `deg I >= |S|/(N+1)` for polynomial self-maps of `P^1` of degree `N >= 2`.

The application theorem combines R1 and R2: for a non-square `b` and `yR != 0`
the cubic fiber has splitting type (1,2).
-/

open Polynomial

namespace T0651

variable {F : Type*} [Field F]

/-! ## R1: the cubic-fiber discriminant collapse -/

/-- **R1.**  `discr (X^3 + 3 xR X^2 + 4b) = (12 sigma yR)^2 * b` under
`sigma^2 = -3` and `yR^2 = xR^3 + b`. -/
theorem discr_collapse (xR yR b sig : F) (hσ : sig ^ 2 = -3) (hy : yR ^ 2 = xR ^ 3 + b) :
    Cubic.discr ⟨1, 3 * xR, 0, 4 * b⟩ = (12 * sig * yR) ^ 2 * b := by
  simp only [Cubic.discr]
  linear_combination (-144 * sig ^ 2 * b) * hy - (144 * b * (xR ^ 3 + b)) * hσ

/-- **R1, second form.**  The same discriminant equals `-432 b (xR^3 + b)`. -/
theorem discr_collapse' (xR yR b sig : F) (_hσ : sig ^ 2 = -3) (_hy : yR ^ 2 = xR ^ 3 + b) :
    Cubic.discr ⟨1, 3 * xR, 0, 4 * b⟩ = -432 * b * (xR ^ 3 + b) := by
  simp only [Cubic.discr]
  ring

/-- The discriminant is nonzero when `b` and `12 sigma yR` are. -/
theorem discr_ne_zero (xR yR b sig : F) (hσ : sig ^ 2 = -3) (hy : yR ^ 2 = xR ^ 3 + b)
    (hb : b ≠ 0) (h12 : (12 : F) * sig * yR ≠ 0) :
    Cubic.discr ⟨1, 3 * xR, 0, 4 * b⟩ ≠ 0 := by
  rw [discr_collapse xR yR b sig hσ hy]
  exact mul_ne_zero (pow_ne_zero 2 h12) hb

/-- A nonzero square factor does not change the square class. -/
theorem not_isSquare_mul_sq {u b : F} (hu : u ≠ 0) (hb : ¬ IsSquare b) :
    ¬ IsSquare (u ^ 2 * b) := by
  rintro ⟨c, hc⟩
  apply hb
  refine ⟨c * u⁻¹, ?_⟩
  have hu2 : u ^ 2 ≠ 0 := pow_ne_zero 2 hu
  have hc' : c * c = u ^ 2 * b := hc.symm
  rw [show c * u⁻¹ * (c * u⁻¹) = (c * c) * (u ^ 2)⁻¹ by field_simp]
  rw [hc']
  field_simp

/-- **Non-square discriminant.**  If `b` is a non-square and `12 sigma yR != 0`,
then the discriminant of the cubic fiber is a non-square. -/
theorem discr_not_isSquare (xR yR b sig : F) (hσ : sig ^ 2 = -3) (hy : yR ^ 2 = xR ^ 3 + b)
    (hb : ¬ IsSquare b) (h12 : (12 : F) * sig * yR ≠ 0) :
    ¬ IsSquare (Cubic.discr ⟨1, 3 * xR, 0, 4 * b⟩) := by
  rw [discr_collapse xR yR b sig hσ hy]
  exact not_isSquare_mul_sq h12 hb

/-! ## R2 (hypothesis): the finite-field splitting lemma of subtask T-0675 -/

/-- **R2 (unproved input).**  A separable monic cubic over a finite field whose
discriminant is not a square has exactly one rational root and an irreducible
monic quadratic cofactor.  This is precisely the statement formalised in the
open subtask T-0675; the assembly below is conditional on it. -/
def SplittingLemma (F : Type*) [Field F] [Fintype F] : Prop :=
  ∀ (f : Cubic F), f.a = 1 → Cubic.discr f ≠ 0 → ¬ IsSquare (Cubic.discr f) →
    ∃ (x : F) (q : F[X]), q.Monic ∧ q.natDegree = 2 ∧ Irreducible q ∧
      f.toPoly = (X - C x) * q

/-- **Application (R1 + R2).**  For a non-square `b`, `yR != 0` and `12 sigma != 0`
the cubic fiber `X^3 + 3 xR X^2 + 4 b` has splitting type (1,2). -/
theorem cubic_fiber_splitting [Fintype F] (h2 : SplittingLemma F)
    (xR yR b sig : F) (hσ : sig ^ 2 = -3) (hy : yR ^ 2 = xR ^ 3 + b)
    (hb : ¬ IsSquare b) (h12 : (12 : F) * sig * yR ≠ 0)
    (hb0 : b ≠ 0) :
    ∃ (x : F) (q : F[X]), q.Monic ∧ q.natDegree = 2 ∧ Irreducible q ∧
      (Cubic.mk 1 (3 * xR) 0 (4 * b)).toPoly = (X - C x) * q := by
  refine h2 ⟨1, 3 * xR, 0, 4 * b⟩ rfl ?_ ?_
  · exact discr_ne_zero xR yR b sig hσ hy hb0 h12
  · exact discr_not_isSquare xR yR b sig hσ hy hb h12

/-! ## R3: the non-unit endomorphism invariant degree barrier

A rational function on `P^1` is a pair `num/den` with a Bezout certificate; the
degree is `max num.natDegree den.natDegree`; `alpha` is a polynomial self-map of
degree `N >= 2`.  First kernel-checked in S-01013. -/

/-- A rational function `F/G` on `P^1` in lowest terms, certified by Bezout. -/
structure RatFun (K : Type*) [Field K] where
  /-- numerator -/
  num : K[X]
  /-- denominator -/
  den : K[X]
  /-- denominator nonzero -/
  den_ne : den ≠ 0
  /-- coprimality certificate -/
  bez : ∃ a b : K[X], a * num + b * den = 1

namespace RatFun

variable {K : Type*} [Field K] [IsAlgClosed K] (I : RatFun K)

/-- Degree of the rational function. -/
def deg : ℕ := max I.num.natDegree I.den.natDegree

/-- Invariance of `I` under the polynomial self-map `alpha`, cross-multiplied. -/
def Invariant (α : K[X]) : Prop := I.num.comp α * I.den = I.den.comp α * I.num

end RatFun

/-- A degree-zero polynomial is constant. -/
theorem eq_C_coeff_zero {K : Type*} [Field K] {p : K[X]} (h : p.natDegree = 0) :
    p = C (p.coeff 0) := by
  ext m
  rcases m with _ | m
  · simp
  · have hm : p.coeff (m + 1) = 0 := by
      apply coeff_eq_zero_of_natDegree_lt
      omega
    simp [hm]

/-- A nonzero polynomial of degree `n` has at most `n` roots. -/
theorem card_roots_le_natDegree {K : Type*} [Field K] {p : K[X]} (hp : p ≠ 0) (S : Finset K)
    (hS : ∀ x ∈ S, p.eval x = 0) : S.card ≤ p.natDegree := by
  classical
  suffices H : ∀ (n : ℕ), ∀ (p : K[X]), p.natDegree ≤ n → p ≠ 0 →
      ∀ S : Finset K, (∀ x ∈ S, p.eval x = 0) → S.card ≤ p.natDegree from
    H p.natDegree p le_rfl hp S hS
  intro n
  induction n with
  | zero =>
      intro p hp0 hp S hS
      have h0 : p.natDegree = 0 := Nat.le_zero.mp hp0
      have hpC : p = C (p.coeff 0) := eq_C_coeff_zero h0
      have hc : p.coeff 0 ≠ 0 := by
        intro hc
        apply hp
        rw [hpC, hc]
        simp
      have hcard0 : S.card = 0 := by
        by_contra hne
        obtain ⟨x, hx⟩ := Finset.card_pos.mp (Nat.pos_of_ne_zero hne)
        have hx0 : p.eval x = 0 := hS x hx
        rw [hpC] at hx0
        simp only [eval_C] at hx0
        exact hc hx0
      rw [hcard0, h0]
  | succ n ih =>
      intro p hpN hp S hS
      rcases S.eq_empty_or_nonempty with h | ⟨a, ha⟩
      · rw [h]
        simp
      · have ha0 : p.eval a = 0 := hS a ha
        obtain ⟨q, hq⟩ := dvd_iff_isRoot.mpr ha0
        have hX : (X - C a : K[X]) ≠ 0 := by
          intro h0
          have h1 : (X - C a : K[X]).natDegree = 1 := natDegree_X_sub_C a
          rw [h0] at h1
          simp at h1
        have hqne : q ≠ 0 := by
          intro hq0
          rw [hq0, mul_zero] at hq
          exact hp hq
        have hdegp : p.natDegree = q.natDegree + 1 := by
          rw [hq, natDegree_mul hX hqne, natDegree_X_sub_C]
          omega
        have hqle : q.natDegree ≤ n := by omega
        have hS' : ∀ x ∈ S.erase a, q.eval x = 0 := by
          intro x hx
          have hxS : x ∈ S := Finset.mem_of_mem_erase hx
          have hxa : x ≠ a := Finset.ne_of_mem_erase hx
          have hpx : p.eval x = 0 := hS x hxS
          rw [hq, eval_mul, eval_sub, eval_X, eval_C] at hpx
          rcases mul_eq_zero.mp hpx with h1 | h2
          · exact absurd (sub_eq_zero.mp h1) hxa
          · exact h2
        have hcard := ih q hqle hqne (S.erase a) hS'
        have hce : (S.erase a).card + 1 = S.card := Finset.card_erase_add_one ha
        omega

/-- **R3a.**  A rational function invariant under a polynomial self-map of
`P^1` of degree `N >= 2` is constant. -/
theorem invariant_constant {K : Type*} [Field K] [IsAlgClosed K] (I : RatFun K) (α : K[X])
    (hN : 2 ≤ α.natDegree) (h : I.Invariant α) : I.deg = 0 := by
  classical
  obtain ⟨a, b, hab⟩ := I.bez
  set Q : K[X] := a * I.num.comp α + b * I.den.comp α with hQ
  have hkey : I.num.comp α * I.den = I.num * I.den.comp α := by
    rw [RatFun.Invariant] at h
    rw [h]
    ring
  have hkey' : I.den.comp α * I.num = I.num.comp α * I.den := by
    rw [mul_comm (I.den.comp α) I.num, ← hkey]
  have hnum : I.num.comp α = I.num * Q := by
    calc I.num.comp α = I.num.comp α * 1 := by ring
      _ = I.num.comp α * (a * I.num + b * I.den) := by rw [hab]
      _ = a * (I.num * I.num.comp α) + b * (I.num.comp α * I.den) := by ring
      _ = a * (I.num * I.num.comp α) + b * (I.num * I.den.comp α) := by rw [hkey]
      _ = I.num * Q := by rw [hQ]; ring
  have hden : I.den.comp α = I.den * Q := by
    calc I.den.comp α = I.den.comp α * 1 := by ring
      _ = I.den.comp α * (a * I.num + b * I.den) := by rw [hab]
      _ = a * (I.den.comp α * I.num) + b * (I.den * I.den.comp α) := by ring
      _ = a * (I.num.comp α * I.den) + b * (I.den * I.den.comp α) := by rw [hkey']
      _ = I.den * Q := by rw [hQ]; ring
  have hcomp_ne : I.den.comp α ≠ 0 := by
    intro h0
    have hd : (I.den.comp α).natDegree = I.den.natDegree * α.natDegree := natDegree_comp
    rw [h0] at hd
    simp only [natDegree_zero] at hd
    have hNpos : 0 < α.natDegree := by omega
    have hden0 : I.den.natDegree = 0 := by
      rcases Nat.eq_zero_or_pos I.den.natDegree with hpos | hpos
      · exact hpos
      · have hle : 0 < I.den.natDegree * α.natDegree := Nat.mul_pos hpos hNpos
        omega
    have hconst : I.den = C (I.den.coeff 0) := eq_C_coeff_zero hden0
    have hcoeff : I.den.coeff 0 ≠ 0 := by
      intro hc
      apply I.den_ne
      rw [hconst, hc]
      simp
    have hCne : (C (I.den.coeff 0) : K[X]) ≠ 0 := by
      simpa using hcoeff
    have hcomp : (C (I.den.coeff 0) : K[X]).comp α = C (I.den.coeff 0) := by simp
    rw [hconst, hcomp] at h0
    exact hCne h0
  have hQne : Q ≠ 0 := by
    intro hQ0
    rw [hQ0, mul_zero] at hden
    exact hcomp_ne hden
  have hQconst : Q.natDegree = 0 := by
    by_contra hQpos
    have hdeg : Q.degree ≠ 0 := by
      rw [degree_eq_natDegree hQne]
      simpa using (by omega : Q.natDegree ≠ 0)
    obtain ⟨x, hx⟩ := IsAlgClosed.exists_root Q hdeg
    have hxe : Q.eval x = 0 := hx
    have hc1 : I.num.eval (α.eval x) = 0 := by
      have h1 : (I.num.comp α).eval x = 0 := by rw [hnum, eval_mul, hxe, mul_zero]
      simpa using h1
    have hc2 : I.den.eval (α.eval x) = 0 := by
      have h1 : (I.den.comp α).eval x = 0 := by rw [hden, eval_mul, hxe, mul_zero]
      simpa using h1
    have hone : (a * I.num + b * I.den).eval (α.eval x) = 1 := by
      rw [hab]
      simp
    rw [eval_add, eval_mul, eval_mul, hc1, hc2] at hone
    simp only [mul_zero, add_zero] at hone
    exact one_ne_zero hone.symm
  have hnumdeg : I.num.natDegree = 0 := by
    by_cases hnum0 : I.num = 0
    · simp [hnum0]
    · have hc : (I.num.comp α).natDegree = I.num.natDegree * α.natDegree := natDegree_comp
      rw [hnum, natDegree_mul hnum0 hQne, hQconst, add_zero] at hc
      have hs : I.num.natDegree * α.natDegree = I.num.natDegree := hc.symm
      have hsplit : I.num.natDegree * α.natDegree
          = I.num.natDegree * (α.natDegree - 2) + I.num.natDegree * 2 := by
        rw [← Nat.mul_add]
        congr 1
        omega
      have htwo : I.num.natDegree * 2 = I.num.natDegree + I.num.natDegree := by ring
      omega
  have hdendeg : I.den.natDegree = 0 := by
    have hc : (I.den.comp α).natDegree = I.den.natDegree * α.natDegree := natDegree_comp
    rw [hden, natDegree_mul I.den_ne hQne, hQconst, add_zero] at hc
    have hs : I.den.natDegree * α.natDegree = I.den.natDegree := hc.symm
    have hsplit : I.den.natDegree * α.natDegree
        = I.den.natDegree * (α.natDegree - 2) + I.den.natDegree * 2 := by
      rw [← Nat.mul_add]
      congr 1
      omega
    have htwo : I.den.natDegree * 2 = I.den.natDegree + I.den.natDegree := by ring
    omega
  rw [RatFun.deg, hnumdeg, hdendeg, max_self]

/-- **R3b.**  Finite-defect pole count: `|S| <= (N+1) deg I`. -/
theorem finite_defect {K : Type*} [Field K] [IsAlgClosed K] (I : RatFun K) {α : K[X]}
    (hN : 2 ≤ α.natDegree) (a : K) (hpos : 1 ≤ I.deg) (S : Finset K)
    (hS : ∀ x ∈ S, I.den.eval x = 0 ∨ (α - C a).eval x = 0) :
    S.card ≤ (α.natDegree + 1) * I.deg := by
  classical
  have hsub_ne : α - C a ≠ 0 := by
    intro h0
    have h1 : α = C a := sub_eq_zero.mp h0
    rw [h1] at hN
    simp at hN
  set S1 : Finset K := S.filter (fun x => I.den.eval x = 0) with hS1
  set S2 : Finset K := S.filter (fun x => (α - C a).eval x = 0) with hS2
  have hcover : S ⊆ S1 ∪ S2 := by
    intro x hx
    rcases hS x hx with h | h
    · exact Finset.mem_union_left _ (Finset.mem_filter.mpr ⟨hx, h⟩)
    · exact Finset.mem_union_right _ (Finset.mem_filter.mpr ⟨hx, h⟩)
  have hcard : S.card ≤ S1.card + S2.card := by
    calc S.card ≤ (S1 ∪ S2).card := Finset.card_le_card hcover
      _ ≤ S1.card + S2.card := Finset.card_union_le _ _
  have h1 : S1.card ≤ I.den.natDegree :=
    card_roots_le_natDegree I.den_ne S1 (fun x hx => (Finset.mem_filter.mp hx).2)
  have h2 : S2.card ≤ (α - C a).natDegree :=
    card_roots_le_natDegree hsub_ne S2 (fun x hx => (Finset.mem_filter.mp hx).2)
  have h3 : (α - C a).natDegree ≤ α.natDegree := by
    have h := natDegree_sub_le (α - C a) (C a : K[X])
    simpa using h
  have hden_le : I.den.natDegree ≤ I.deg := le_max_right _ _
  have hmul : (α.natDegree + 1) * I.deg = I.deg + I.deg * α.natDegree := by ring
  have hle : α.natDegree ≤ I.deg * α.natDegree := by
    rcases Nat.eq_zero_or_pos I.deg with h0 | h0
    · omega
    · calc α.natDegree = 1 * α.natDegree := by ring
        _ ≤ I.deg * α.natDegree := Nat.mul_le_mul_right _ h0
  rw [hmul]
  omega

end T0651
