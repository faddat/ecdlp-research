import Mathlib

open Finset

namespace SparseGame


theorem pairs_card (t : ℕ) (pairs : Finset (Fin t × Fin t)) (h : ∀ p ∈ pairs, p.1 < p.2) :
    pairs.card ≤ t.choose 2 := by
  classical
  have h1 : pairs.card = ∑ j : Fin t, (pairs.filter (fun p => p.2 = j)).card := by
    rw [Finset.card_eq_sum_card_fiberwise (f := fun p => p.2) (t := Finset.univ) (by simp)]
  have h2 : ∀ j : Fin t, (pairs.filter (fun p => p.2 = j)).card ≤ (j : ℕ) := by
    intro j
    have : (pairs.filter (fun p => p.2 = j)).card ≤ (Finset.univ.filter (fun i : Fin t => i < j)).card := by
      apply Finset.card_le_card_of_injOn (fun p => p.1)
      · intro p hp
        simp only [Finset.coe_filter, Finset.mem_filter, Set.mem_setOf_eq] at hp ⊢
        simpa [hp.2] using h p hp.1
      · intro p hp q hq hpq
        simp only [Finset.coe_filter, Finset.mem_filter, Set.mem_setOf_eq] at hp hq
        exact Prod.ext hpq (hp.2.trans hq.2.symm)
    have e : (Finset.univ.filter (fun i : Fin t => i < j)) = Finset.Iio j := by
      ext i; simp
    rw [e, Fin.card_Iio] at this
    exact this
  calc pairs.card = ∑ j : Fin t, (pairs.filter (fun p => p.2 = j)).card := h1
    _ ≤ ∑ j : Fin t, (j : ℕ) := Finset.sum_le_sum (fun j _ => h2 j)
    _ = ∑ j ∈ Finset.range t, j := Fin.sum_univ_eq_sum_range (fun j => j) t
    _ = t.choose 2 := by
        rw [Nat.choose_two_right, Finset.sum_range_id]

variable {r : ℕ} [Fact r.Prime]

/-- A linear form `(a, b)` labels the secret `n` by `a + b * n` in `ZMod r`. -/
abbrev Form (r : ℕ) := ZMod r × ZMod r

def label (f : Form r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

/-- Two distinct forms give the same label on at most one secret (r prime). -/
theorem collide_le_one (f g : Form r) (hfg : f ≠ g) (W : Finset (ZMod r)) :
    (W.filter (fun n => label f n = label g n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro x hx y hy
  obtain ⟨_, hx2⟩ := Finset.mem_filter.mp hx
  obtain ⟨_, hy2⟩ := Finset.mem_filter.mp hy
  simp only [label] at hx2 hy2
  by_cases hb : f.2 = g.2
  · exfalso
    apply hfg
    have ha : f.1 = g.1 := by
      have := hx2
      rw [hb] at this
      exact add_right_cancel this
    exact Prod.ext ha hb
  · have hb' : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have hx' : (f.2 - g.2) * x = g.1 - f.1 := by linear_combination hx2
    have hy' : (f.2 - g.2) * y = g.1 - f.1 := by linear_combination hy2
    exact mul_left_cancel₀ hb' (hx'.trans hy'.symm)

/-- The set of secrets on which the strategy wins: the guess `g` is right, or two distinct
queried forms collide (the collision hands the adversary the secret; this over-credits it). -/
def winSet (t : ℕ) (f : Fin t → Form r) (g : ZMod r) (W : Finset (ZMod r)) : Finset (ZMod r) :=
  W.filter (fun n => n = g ∨ ∃ i j : Fin t, i < j ∧ f i ≠ f j ∧ label (f i) n = label (f j) n)

/-- Core counting bound: at most `C(t,2)+1` secrets of any finite set `W` are won. -/
theorem win_card_le (t : ℕ) (f : Fin t → Form r) (g : ZMod r) (W : Finset (ZMod r)) :
    (winSet t f g W).card ≤ t.choose 2 + 1 := by
  classical
  let pairs : Finset (Fin t × Fin t) := Finset.univ.filter (fun p => p.1 < p.2 ∧ f p.1 ≠ f p.2)
  have hsub : winSet t f g W ⊆ {g} ∪ pairs.biUnion
      (fun p => W.filter (fun n => label (f p.1) n = label (f p.2) n)) := by
    intro n hn
    simp only [winSet, Finset.mem_filter] at hn
    simp only [Finset.mem_union, Finset.mem_singleton, Finset.mem_biUnion, Finset.mem_filter,
      Finset.mem_univ, true_and, pairs]
    rcases hn.2 with h | ⟨i, j, hij, hne, hl⟩
    · exact Or.inl h
    · exact Or.inr ⟨(i, j), ⟨hij, hne⟩, hn.1, hl⟩
  have hpairs : pairs.card ≤ t.choose 2 :=
    pairs_card t pairs (fun p hp => by
      simp only [pairs, Finset.mem_filter, Finset.mem_univ, true_and] at hp
      exact hp.1)
  calc (winSet t f g W).card
      ≤ ({g} ∪ pairs.biUnion (fun p => W.filter (fun n => label (f p.1) n = label (f p.2) n))).card :=
        Finset.card_le_card hsub
    _ ≤ ({g} : Finset (ZMod r)).card + (pairs.biUnion
          (fun p => W.filter (fun n => label (f p.1) n = label (f p.2) n))).card := Finset.card_union_le _ _
    _ ≤ 1 + pairs.card := by
        refine add_le_add (by simp) ?_
        refine (Finset.card_biUnion_le).trans ?_
        calc ∑ p ∈ pairs, (W.filter (fun n => label (f p.1) n = label (f p.2) n)).card
            ≤ ∑ _p ∈ pairs, 1 := Finset.sum_le_sum (fun p hp => by
              simp only [pairs, Finset.mem_filter, Finset.mem_univ, true_and] at hp
              exact collide_le_one _ _ hp.2 W)
          _ = pairs.card := by simp
    _ ≤ t.choose 2 + 1 := by omega


/-- Success probability bound for a secret uniform on a finite nonempty set `W`. -/
theorem prob_le (t : ℕ) (f : Fin t → Form r) (g : ZMod r) (W : Finset (ZMod r)) (hW : W.Nonempty) :
    ((winSet t f g W).card : ℚ) / W.card ≤ ((t.choose 2 : ℚ) + 1) / W.card := by
  have hpos : (0 : ℚ) < W.card := by exact_mod_cast hW.card_pos
  rw [div_le_div_iff_of_pos_right hpos]
  exact_mod_cast win_card_le t f g W

/-- Uniform secret (`W` = everything): the pair-collision bound `(C(t,2)+1)/r` of R8/R9. -/
theorem uniform_bound (t : ℕ) (f : Fin t → Form r) (g : ZMod r) :
    ((winSet t f g Finset.univ).card : ℚ) / r ≤ ((t.choose 2 : ℚ) + 1) / r := by
  have h := prob_le t f g Finset.univ Finset.univ_nonempty
  simpa [ZMod.card] using h

/-- Secrets whose binary expansion has exactly `w` ones, with positions drawn from `A`. -/
def weightSet (r : ℕ) (A : Finset ℕ) (w : ℕ) : Finset (ZMod r) :=
  (A.powersetCard w).image (fun S => ((∑ i ∈ S, 2 ^ i : ℕ) : ZMod r))

theorem weightSet_card (A : Finset ℕ) (w b : ℕ) (hA : ∀ i ∈ A, i < b) (hr : 2 ^ b ≤ r) :
    (weightSet r A w).card = A.card.choose w := by
  unfold weightSet
  rw [Finset.card_image_of_injOn, Finset.card_powersetCard]
  intro S hS T hT hST
  have hS := Finset.mem_powersetCard.mp (Finset.mem_coe.mp hS)
  have hT := Finset.mem_powersetCard.mp (Finset.mem_coe.mp hT)
  have hSb : ∑ i ∈ S, 2 ^ i < 2 ^ b := Nat.geomSum_lt (le_refl 2) (fun k hk => hA k (hS.1 hk))
  have hTb : ∑ i ∈ T, 2 ^ i < 2 ^ b := Nat.geomSum_lt (le_refl 2) (fun k hk => hA k (hT.1 hk))
  have h1 : (∑ i ∈ S, 2 ^ i) = (∑ i ∈ T, 2 ^ i) := by
    have := (ZMod.natCast_eq_natCast_iff' _ _ r).mp hST
    rwa [Nat.mod_eq_of_lt (lt_of_lt_of_le hSb hr), Nat.mod_eq_of_lt (lt_of_lt_of_le hTb hr)] at this
  have := congrArg Finset.equivBitIndices h1
  simpa using this

/-- Weight-`w` secrets, positions unknown among `b` bit positions, `2^b ≤ r`:
success probability after `t` linear-form queries is at most `(C(t,2)+1)/C(b,w)`. -/
theorem sparse_bound (b w t : ℕ) (hr : 2 ^ b ≤ r) (hw : w ≤ b) (f : Fin t → Form r) (g : ZMod r) :
    (((winSet t f g (weightSet r (Finset.range b) w)).card : ℚ) / (b.choose w : ℚ))
      ≤ ((t.choose 2 : ℚ) + 1) / (b.choose w : ℚ) := by
  have hc := weightSet_card (r := r) (Finset.range b) w b (fun i hi => Finset.mem_range.mp hi) hr
  have hne : (weightSet r (Finset.range b) w).Nonempty := by
    rw [← Finset.card_pos, hc]; simpa using Nat.choose_pos hw
  have := prob_le t f g _ hne
  rw [hc] at this
  simpa using this

/-- Known-position variant: the adversary is told that all ones lie in a set `A` of `s` positions
(`A ⊆ [0,b)`); the bound is `(C(t,2)+1)/C(s,w)`; for `s = w` the secret is determined (`C(s,w) = 1`). -/
theorem known_positions_bound (A : Finset ℕ) (b w t : ℕ) (hA : ∀ i ∈ A, i < b) (hr : 2 ^ b ≤ r)
    (hw : w ≤ A.card) (f : Fin t → Form r) (g : ZMod r) :
    (((winSet t f g (weightSet r A w)).card : ℚ) / (A.card.choose w : ℚ))
      ≤ ((t.choose 2 : ℚ) + 1) / (A.card.choose w : ℚ) := by
  have hc := weightSet_card (r := r) A w b hA hr
  have hne : (weightSet r A w).Nonempty := by
    rw [← Finset.card_pos, hc]; simpa using Nat.choose_pos hw
  have := prob_le t f g _ hne
  rw [hc] at this
  simpa using this

end SparseGame
