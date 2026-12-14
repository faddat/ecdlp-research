import Mathlib

open Finset
open scoped Classical

noncomputable section

namespace AdaptiveBound

variable {r : ℕ} [Fact r.Prime]

instance : NeZero r := ⟨(Fact.out : r.Prime).ne_zero⟩

/-- A linear form `(a, b)`: the queried element is `a + b * n` in the exponent for the hidden secret `n`. -/
abbrev Form (r : ℕ) := ZMod r × ZMod r

def ev (f : Form r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

/-- Two distinct forms agree at no more than one secret. -/
theorem pair_collision_card_le_one (f g : Form r) (h : f ≠ g) :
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

/-- The `i`-th form of a list (default `(0,0)` out of range). -/
def formAt (L : List (Form r)) (i : ℕ) : Form r := L.getD i (0, 0)

/-- Coincidence pattern of the answers `ev (L i) n`: the index pairs `a < b` with equal answers. -/
def patOf (L : List (Form r)) (n : ZMod r) : Finset (ℕ × ℕ) :=
  ((range L.length) ×ˢ (range L.length)).filter
    (fun x => x.1 < x.2 ∧ ev (formAt L x.1) n = ev (formAt L x.2) n)

/-- Secret-independent pattern: the index pairs holding identical forms. -/
def patId (L : List (Form r)) : Finset (ℕ × ℕ) :=
  ((range L.length) ×ˢ (range L.length)).filter
    (fun x => x.1 < x.2 ∧ formAt L x.1 = formAt L x.2)

/-- The real run on secret `n` of the adaptive strategy `next`: the `i`-th form is a function of
the index `i` and the coincidence pattern of the first `i` answers. -/
def hist (next : ℕ → Finset (ℕ × ℕ) → Form r) (n : ZMod r) : ℕ → List (Form r)
  | 0 => []
  | i + 1 => hist next n i ++ [next i (patOf (hist next n i) n)]

/-- The generic run: the same recursion with the secret-independent pattern of identical forms. -/
def gen (next : ℕ → Finset (ℕ × ℕ) → Form r) : ℕ → List (Form r)
  | 0 => []
  | i + 1 => gen next i ++ [next i (patId (gen next i))]

theorem hist_length (next : ℕ → Finset (ℕ × ℕ) → Form r) (n : ZMod r) (i : ℕ) :
    (hist next n i).length = i := by
  induction i with
  | zero => simp [hist]
  | succ i ih => simp [hist, ih]

theorem gen_length (next : ℕ → Finset (ℕ × ℕ) → Form r) (i : ℕ) :
    (gen next i).length = i := by
  induction i with
  | zero => simp [gen]
  | succ i ih => simp [gen, ih]

theorem formAt_append_lt (L : List (Form r)) (x : Form r) (a : ℕ) (h : a < L.length) :
    formAt (L ++ [x]) a = formAt L a := by
  simp [formAt, List.getD_eq_getElem?_getD, List.getElem?_append_left h]

/-- Earlier forms of the generic run never change. -/
theorem gen_formAt (next : ℕ → Finset (ℕ × ℕ) → Form r) (a i j : ℕ) (hai : a < i) (hij : i ≤ j) :
    formAt (gen next j) a = formAt (gen next i) a := by
  induction j, hij using Nat.le_induction with
  | base => rfl
  | succ j hij ih =>
    have hlen : a < (gen next j).length := by rw [gen_length]; omega
    rw [show gen next (j + 1) = gen next j ++ [next j (patId (gen next j))] from rfl,
      formAt_append_lt _ _ _ hlen, ih]

/-- Secrets at which two different forms of the list take the same value. -/
def CollL (L : List (Form r)) : Finset (ZMod r) :=
  univ.filter (fun n => ∃ a b : ℕ, a < b ∧ b < L.length ∧ formAt L a ≠ formAt L b ∧
    ev (formAt L a) n = ev (formAt L b) n)

/-- The collision set of a list of length `t` has at most `t (t - 1) / 2` elements. -/
theorem collL_card_le (L : List (Form r)) : (CollL L).card ≤ L.length * (L.length - 1) / 2 := by
  have hsub : CollL L ⊆ (range L.length).biUnion (fun b => (range b).biUnion
      (fun a => univ.filter (fun n : ZMod r => formAt L a ≠ formAt L b ∧
        ev (formAt L a) n = ev (formAt L b) n))) := by
    intro n hn
    simp only [CollL, mem_filter, mem_univ, true_and] at hn
    obtain ⟨a, b, hab, hb, hne, hev⟩ := hn
    simp only [mem_biUnion, mem_range, mem_filter, mem_univ, true_and]
    exact ⟨b, hb, a, hab, hne, hev⟩
  have hone : ∀ a b : ℕ, (univ.filter (fun n : ZMod r => formAt L a ≠ formAt L b ∧
      ev (formAt L a) n = ev (formAt L b) n)).card ≤ 1 := by
    intro a b
    by_cases h : formAt L a = formAt L b
    · simp [h]
    · have := pair_collision_card_le_one (formAt L a) (formAt L b) h
      simpa [h] using this
  have hinner : ∀ b : ℕ, ((range b).biUnion (fun a => univ.filter (fun n : ZMod r =>
      formAt L a ≠ formAt L b ∧ ev (formAt L a) n = ev (formAt L b) n))).card ≤ b := by
    intro b
    calc _ ≤ ∑ a ∈ range b, (univ.filter (fun n : ZMod r => formAt L a ≠ formAt L b ∧
          ev (formAt L a) n = ev (formAt L b) n)).card := card_biUnion_le
      _ ≤ ∑ a ∈ range b, 1 := sum_le_sum (fun a _ => hone a b)
      _ = b := by simp
  calc (CollL L).card ≤ _ := card_le_card hsub
    _ ≤ ∑ b ∈ range L.length, ((range b).biUnion (fun a => univ.filter (fun n : ZMod r =>
          formAt L a ≠ formAt L b ∧ ev (formAt L a) n = ev (formAt L b) n))).card :=
          card_biUnion_le
    _ ≤ ∑ b ∈ range L.length, b := sum_le_sum (fun b _ => hinner b)
    _ = L.length * (L.length - 1) / 2 := Finset.sum_range_id L.length

/-- Outside the collision set of the generic run, the real pattern of a prefix is the generic one. -/
theorem patOf_gen (next : ℕ → Finset (ℕ × ℕ) → Form r) (t : ℕ) (n : ZMod r)
    (hn : n ∉ CollL (gen next t)) (i : ℕ) (hi : i ≤ t) :
    patOf (gen next i) n = patId (gen next i) := by
  ext x
  simp only [patOf, patId, mem_filter, mem_product, mem_range]
  constructor
  · rintro ⟨hx, hlt, hev⟩
    refine ⟨hx, hlt, ?_⟩
    by_contra hne
    apply hn
    simp only [CollL, mem_filter, mem_univ, true_and]
    have ha : x.1 < i := by rw [gen_length] at hx; exact hx.1
    have hb : x.2 < i := by rw [gen_length] at hx; exact hx.2
    refine ⟨x.1, x.2, hlt, by rw [gen_length]; omega, ?_, ?_⟩
    · rw [gen_formAt next x.1 i t ha hi, gen_formAt next x.2 i t hb hi]; exact hne
    · rw [gen_formAt next x.1 i t ha hi, gen_formAt next x.2 i t hb hi]; exact hev
  · rintro ⟨hx, hlt, heq⟩
    exact ⟨hx, hlt, by rw [heq]⟩

/-- Key step: on secrets outside the collision set of the generic run, the real run is the generic run. -/
theorem hist_eq_gen (next : ℕ → Finset (ℕ × ℕ) → Form r) (t : ℕ) (n : ZMod r)
    (hn : n ∉ CollL (gen next t)) : ∀ i ≤ t, hist next n i = gen next i := by
  intro i
  induction i with
  | zero => intro _; rfl
  | succ i ih =>
    intro hi
    have h1 := ih (by omega)
    have h2 := patOf_gen next t n hn i (by omega)
    show hist next n i ++ [next i (patOf (hist next n i) n)] =
      gen next i ++ [next i (patId (gen next i))]
    rw [h1, h2]

/-- Secrets solved by the adaptive strategy `next` with `t` queries and output map `out`
(which sees only the final coincidence pattern). -/
def Sol (next : ℕ → Finset (ℕ × ℕ) → Form r) (out : Finset (ℕ × ℕ) → ZMod r) (t : ℕ) :
    Finset (ZMod r) :=
  univ.filter (fun n => out (patOf (hist next n t) n) = n)

/-- Outside the collision set the adaptive strategy is right for at most one secret. -/
theorem sol_outside_card_le_one (next : ℕ → Finset (ℕ × ℕ) → Form r)
    (out : Finset (ℕ × ℕ) → ZMod r) (t : ℕ) :
    (Sol next out t \ CollL (gen next t)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n hn m hm
  simp only [Sol, mem_sdiff, mem_filter, mem_univ, true_and] at hn hm
  have hpn : patOf (hist next n t) n = patId (gen next t) := by
    rw [hist_eq_gen next t n hn.2 t le_rfl, patOf_gen next t n hn.2 t le_rfl]
  have hpm : patOf (hist next m t) m = patId (gen next t) := by
    rw [hist_eq_gen next t m hm.2 t le_rfl, patOf_gen next t m hm.2 t le_rfl]
  calc n = out (patOf (hist next n t) n) := hn.1.symm
    _ = out (patOf (hist next m t) m) := by rw [hpn, hpm]
    _ = m := hm.1

/-- Adaptive deterministic algorithms with `t` queries solve at most `t (t - 1) / 2 + 1` secrets. -/
theorem sol_card_le (next : ℕ → Finset (ℕ × ℕ) → Form r) (out : Finset (ℕ × ℕ) → ZMod r)
    (t : ℕ) : (Sol next out t).card ≤ t * (t - 1) / 2 + 1 := by
  have h1 : (Sol next out t).card ≤ (CollL (gen next t) ∪ (Sol next out t \ CollL (gen next t))).card := by
    apply card_le_card
    intro n hn
    by_cases h : n ∈ CollL (gen next t)
    · exact mem_union_left _ h
    · exact mem_union_right _ (mem_sdiff.mpr ⟨hn, h⟩)
  have h2 := card_union_le (CollL (gen next t)) (Sol next out t \ CollL (gen next t))
  have h3 := collL_card_le (gen next t)
  rw [gen_length] at h3
  have h4 := sol_outside_card_le_one next out t
  omega

theorem sol_card_le_choose (next : ℕ → Finset (ℕ × ℕ) → Form r) (out : Finset (ℕ × ℕ) → ZMod r)
    (t : ℕ) : (Sol next out t).card ≤ t.choose 2 + 1 := by
  rw [Nat.choose_two_right]
  exact sol_card_le next out t

/-- Success probability under a uniform secret is at most `(C(t,2) + 1) / r`. -/
theorem success_prob_le (next : ℕ → Finset (ℕ × ℕ) → Form r) (out : Finset (ℕ × ℕ) → ZMod r)
    (t : ℕ) :
    ((Sol next out t).card : ℚ) / (Fintype.card (ZMod r) : ℚ) ≤
      ((t * (t - 1) / 2 + 1 : ℕ) : ℚ) / (r : ℚ) := by
  rw [ZMod.card r]
  have hr : (0 : ℚ) < r := by exact_mod_cast (Fact.out : r.Prime).pos
  apply div_le_div_of_nonneg_right _ hr.le
  exact_mod_cast sol_card_le next out t

end AdaptiveBound

end
