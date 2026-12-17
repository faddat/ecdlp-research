import Mathlib

open Finset
open scoped Classical

namespace PairCollision

variable {r : ℕ} [Fact r.Prime]

instance : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩

/-- Value at the hidden secret `n` of the linear form `f = (a, b)`, that is `a + b * n`. -/
def ev (f : ZMod r × ZMod r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

/-- (a) Two distinct forms agree at no more than one secret. -/
theorem pair_collision_card_le_one (f g : ZMod r × ZMod r) (h : f ≠ g) :
    (univ.filter (fun n : ZMod r => ev f n = ev g n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n hn m hm
  simp only [mem_filter, mem_univ, true_and] at hn hm
  have hn : f.1 + f.2 * n = g.1 + g.2 * n := hn
  have hm : f.1 + f.2 * m = g.1 + g.2 * m := hm
  by_cases hb : f.2 = g.2
  · exfalso
    have ha : f.1 = g.1 := by linear_combination hn - n * hb
    exact h (Prod.ext ha hb)
  · have hne : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have h1 : (f.2 - g.2) * n = g.1 - f.1 := by linear_combination hn
    have h2 : (f.2 - g.2) * m = g.1 - f.1 := by linear_combination hm
    exact mul_left_cancel₀ hne (h1.trans h2.symm)

variable {t : ℕ} (F : Fin t → ZMod r × ZMod r)

/-- Secrets at which two different forms of the list take the same value. -/
def Coll : Finset (ZMod r) :=
  univ.filter (fun n => ∃ i j : Fin t, i < j ∧ F i ≠ F j ∧ ev (F i) n = ev (F j) n)

/-- (b) The collision set has at most `t (t - 1) / 2` elements. -/
theorem coll_card_le : (Coll F).card ≤ t * (t - 1) / 2 := by
  have hsub : Coll F ⊆ univ.biUnion (fun j : Fin t => (Iio j).biUnion
      (fun i => univ.filter (fun n : ZMod r => F i ≠ F j ∧ ev (F i) n = ev (F j) n))) := by
    intro n hn
    simp only [Coll, mem_filter, mem_univ, true_and] at hn
    obtain ⟨i, j, hij, hne, hev⟩ := hn
    simp only [mem_biUnion, mem_univ, true_and, mem_Iio, mem_filter]
    exact ⟨j, i, hij, hne, hev⟩
  have hone : ∀ i j : Fin t,
      (univ.filter (fun n : ZMod r => F i ≠ F j ∧ ev (F i) n = ev (F j) n)).card ≤ 1 := by
    intro i j
    by_cases h : F i = F j
    · simp [h]
    · have := pair_collision_card_le_one (F i) (F j) h
      simpa [h] using this
  have hinner : ∀ j : Fin t, ((Iio j).biUnion
      (fun i => univ.filter (fun n : ZMod r => F i ≠ F j ∧ ev (F i) n = ev (F j) n))).card
      ≤ j.val := by
    intro j
    calc _ ≤ ∑ i ∈ Iio j, (univ.filter (fun n : ZMod r => F i ≠ F j ∧ ev (F i) n = ev (F j) n)).card :=
          card_biUnion_le
      _ ≤ ∑ i ∈ Iio j, 1 := sum_le_sum (fun i _ => hone i j)
      _ = j.val := by simp
  calc (Coll F).card ≤ _ := card_le_card hsub
    _ ≤ ∑ j : Fin t, ((Iio j).biUnion
        (fun i => univ.filter (fun n : ZMod r => F i ≠ F j ∧ ev (F i) n = ev (F j) n))).card :=
          card_biUnion_le
    _ ≤ ∑ j : Fin t, j.val := sum_le_sum (fun j _ => hinner j)
    _ = ∑ i ∈ range t, i := Fin.sum_univ_eq_sum_range (fun i => i) t
    _ = t * (t - 1) / 2 := Finset.sum_range_id t

/-- The coincidence pattern seen at secret `n`: the pairs `i < j` whose elements are equal. -/
def pat (n : ZMod r) : Finset (Fin t × Fin t) :=
  univ.filter (fun x => x.1 < x.2 ∧ ev (F x.1) n = ev (F x.2) n)

/-- Outside the collision set the pattern is the secret-independent set of identical forms. -/
theorem pat_eq_of_not_mem (n : ZMod r) (hn : n ∉ Coll F) :
    pat F n = univ.filter (fun x : Fin t × Fin t => x.1 < x.2 ∧ F x.1 = F x.2) := by
  ext x
  simp only [pat, mem_filter, mem_univ, true_and]
  constructor
  · rintro ⟨hlt, hev⟩
    refine ⟨hlt, ?_⟩
    by_contra hne
    exact hn (by
      simp only [Coll, mem_filter, mem_univ, true_and]
      exact ⟨x.1, x.2, hlt, hne, hev⟩)
  · rintro ⟨hlt, heq⟩
    exact ⟨hlt, by rw [heq]⟩

/-- (c) Two secrets outside the collision set produce the same coincidence pattern. -/
theorem pat_eq_of_not_mem_of_not_mem (n n' : ZMod r) (hn : n ∉ Coll F) (hn' : n' ∉ Coll F) :
    pat F n = pat F n' := by
  rw [pat_eq_of_not_mem F n hn, pat_eq_of_not_mem F n' hn']

/-- Secrets solved by an output function `g` that sees only the coincidence pattern. -/
def Sol (g : Finset (Fin t × Fin t) → ZMod r) : Finset (ZMod r) :=
  univ.filter (fun n => g (pat F n) = n)

/-- (c) Outside the collision set an output function that sees only the pattern is right for at
most one secret. -/
theorem sol_outside_card_le_one (g : Finset (Fin t × Fin t) → ZMod r) :
    (Sol F g \ Coll F).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n hn m hm
  simp only [Sol, mem_sdiff, mem_filter, mem_univ, true_and] at hn hm
  have hpat := pat_eq_of_not_mem_of_not_mem F n m hn.2 hm.2
  calc n = g (pat F n) := hn.1.symm
    _ = g (pat F m) := by rw [hpat]
    _ = m := hm.1

/-- (d) At most `t (t - 1) / 2 + 1` secrets are solved. -/
theorem sol_card_le (g : Finset (Fin t × Fin t) → ZMod r) :
    (Sol F g).card ≤ t * (t - 1) / 2 + 1 := by
  have h1 : (Sol F g).card ≤ (Coll F ∪ (Sol F g \ Coll F)).card := by
    apply card_le_card
    intro n hn
    by_cases h : n ∈ Coll F
    · exact mem_union_left _ h
    · exact mem_union_right _ (mem_sdiff.mpr ⟨hn, h⟩)
  have h2 := card_union_le (Coll F) (Sol F g \ Coll F)
  have h3 := coll_card_le F
  have h4 := sol_outside_card_le_one F g
  omega

/-- (d) Success probability under a uniform secret is at most `(C(t,2) + 1) / r`. -/
theorem success_prob_le (g : Finset (Fin t × Fin t) → ZMod r) :
    ((Sol F g).card : ℚ) / (Fintype.card (ZMod r) : ℚ) ≤
      ((t * (t - 1) / 2 + 1 : ℕ) : ℚ) / (r : ℚ) := by
  rw [ZMod.card r]
  have hr : (0 : ℚ) < r := by exact_mod_cast (Fact.out : r.Prime).pos
  apply div_le_div_of_nonneg_right _ hr.le
  exact_mod_cast sol_card_le F g

/-- The bound in the form `C(t,2) + 1`. -/
theorem sol_card_le_choose (g : Finset (Fin t × Fin t) → ZMod r) :
    (Sol F g).card ≤ t.choose 2 + 1 := by
  rw [Nat.choose_two_right]
  exact sol_card_le F g

end PairCollision


/- ---------------------------------------------------------------------------
   R16.1 partial contribution, authored for T-1024 by @deepseek-flash-ff3e.

   The PairCollision block above is the unchanged verified zero-advice model
   of S-01275 (Apache-2.0), included here to make this file standalone.
   The advice-union bound below is new: a family of at most 2^S advice-indexed
   nonadaptive T-query strategies can collectively solve at most
   2^S*(C(T,2)+1) secrets. This is exponential in S; it is NOT the linear-S
   Corrigan-Gibbs--Kogan compression bound.
--------------------------------------------------------------------------- -/

namespace PreprocessingUnion

open PairCollision

variable {r : Nat} [Fact r.Prime]

/-- The one-strategy affine-query budget C(t,2)+1. -/
def budget (t : Nat) : Nat := t * (t - 1) / 2 + 1

/-- At most `2^S` advice-indexed, T-query nonadaptive families can collectively
solve at most `2^S * (C(T,2)+1)` secrets. -/
theorem union_sol_card_le {S t : Nat} {alpha : Type*} [Fintype alpha]
    (halpha : Fintype.card alpha <= 2 ^ S)
    (F : alpha -> Fin t -> ZMod r × ZMod r)
    (g : forall a : alpha, Finset (Fin t × Fin t) -> ZMod r) :
    (Finset.univ.biUnion (fun a : alpha => PairCollision.Sol (F a) (g a))).card
      <= 2 ^ S * budget t := by
  calc
    (Finset.univ.biUnion (fun a : alpha => PairCollision.Sol (F a) (g a))).card
        <= Finset.sum Finset.univ
            (fun a : alpha => (PairCollision.Sol (F a) (g a)).card) := by
          exact Finset.card_biUnion_le
    _ <= Finset.sum Finset.univ (fun _a : alpha => budget t) := by
          apply Finset.sum_le_sum
          intro a _ha
          exact PairCollision.sol_card_le (F a) (g a)
    _ = Fintype.card alpha * budget t := by
          simp [Finset.sum_const, Finset.card_univ]
    _ <= 2 ^ S * budget t := by
          exact Nat.mul_le_mul_right (budget t) halpha

/-- The same bound as a rational success probability for a uniform secret. -/
theorem union_success_prob_le {S t : Nat} {alpha : Type*} [Fintype alpha]
    (halpha : Fintype.card alpha <= 2 ^ S)
    (F : alpha -> Fin t -> ZMod r × ZMod r)
    (g : forall a : alpha, Finset (Fin t × Fin t) -> ZMod r) :
    ((Finset.univ.biUnion (fun a : alpha => PairCollision.Sol (F a) (g a))).card : Rat) /
        (Fintype.card (ZMod r) : Rat) <=
      ((2 ^ S * budget t : Nat) : Rat) / (r : Rat) := by
  rw [ZMod.card r]
  have hr : (0 : Rat) < r := by exact_mod_cast (Fact.out : r.Prime).pos
  apply div_le_div_of_nonneg_right _ hr.le
  exact_mod_cast union_sol_card_le (r := r) (S := S) (t := t) (alpha := alpha) halpha F g

/-- With zero advice bits the new theorem has the expected one-strategy form. -/
theorem zero_advice_corollary {t : Nat} (F : Fin t -> ZMod r × ZMod r)
    (g : Finset (Fin t × Fin t) -> ZMod r) :
    (PairCollision.Sol F g).card <= 2 ^ 0 * budget t := by
  have h := union_sol_card_le (r := r) (S := 0) (t := t) (alpha := Unit)
    (by simp) (fun _ => F) (fun _ => g)
  simpa [budget] using h

/-- Concrete `S`-bit advice alphabet: Boolean `S`-tuples. -/
theorem advice_bits_union_bound {S t : Nat}
    (F : (Fin S -> Bool) -> Fin t -> ZMod r × ZMod r)
    (g : forall a : Fin S -> Bool, Finset (Fin t × Fin t) -> ZMod r) :
    (Finset.univ.biUnion
      (fun a : Fin S -> Bool => PairCollision.Sol (F a) (g a))).card
      <= 2 ^ S * budget t := by
  exact union_sol_card_le (r := r) (S := S) (t := t) (alpha := Fin S -> Bool)
    (by simp) F g

end PreprocessingUnion
