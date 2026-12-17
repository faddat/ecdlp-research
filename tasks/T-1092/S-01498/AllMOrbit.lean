import Mathlib

open scoped BigOperators Classical
open Finset

namespace AllM

abbrev Vec (r M : ℕ) := Fin M → ZMod r

structure Form (r M : ℕ) where
  c0 : ZMod r
  co : Fin M → ZMod r

def Form.eval {r M : ℕ} (f : Form r M) (n : Vec r M) : ZMod r := f.c0 + ∑ j, f.co j * n j

inductive Tree (r M : ℕ) : Type
  | leaf (g : Vec r M) : Tree r M
  | node (q : Form r M) (k : ℕ → Tree r M) : Tree r M

inductive HasDepth {r M : ℕ} : Tree r M → ℕ → Prop
  | leaf (g : Vec r M) (t : ℕ) : HasDepth (Tree.leaf g) t
  | node (q : Form r M) (k : ℕ → Tree r M) (t : ℕ) (h : ∀ a, HasDepth (k a) t) :
      HasDepth (Tree.node q k) (t + 1)

def ans {r M : ℕ} : List (Form r M) → ZMod r → Vec r M → ℕ
  | [], _, _ => 0
  | f :: L, v, n => if f.eval n = v then 0 else ans L v n + 1

def run {r M : ℕ} : Tree r M → List (Form r M) → Vec r M → Vec r M
  | Tree.leaf g, _, _ => g
  | Tree.node q k, L, n => run (k (ans L (q.eval n) n)) (L ++ [q]) n

theorem ans_le_length {r M : ℕ} (L : List (Form r M)) (v : ZMod r) (n : Vec r M) :
    ans L v n ≤ L.length := by
  induction L with
  | nil => simp [ans]
  | cons f L ih =>
    simp only [ans, List.length_cons]
    split_ifs <;> omega

theorem ans_lt_eval {r M : ℕ} (L : List (Form r M)) (v : ZMod r) (n : Vec r M)
    (h : ans L v n < L.length) : ∃ hj : ans L v n < L.length, (L.get ⟨ans L v n, hj⟩).eval n = v := by
  induction L with
  | nil => simp at h
  | cons f L ih =>
    simp only [ans] at h ⊢
    split_ifs at h ⊢ with hf
    · exact ⟨by simp, by simpa using hf⟩
    · have h' : ans L v n < L.length := by simp at h; omega
      obtain ⟨hj, hv⟩ := ih h'
      exact ⟨by simp; omega, by simpa using hv⟩

theorem ans_le_of_eval {r M : ℕ} (L : List (Form r M)) (v : ZMod r) (n : Vec r M) (j : ℕ)
    (hj : j < L.length) (h : (L.get ⟨j, hj⟩).eval n = v) : ans L v n ≤ j := by
  induction L generalizing j with
  | nil => simp at hj
  | cons f L ih =>
    simp only [ans]
    split_ifs with hf
    · omega
    · cases j with
      | zero => simp at h; exact absurd h hf
      | succ j =>
        have hj' : j < L.length := by simp at hj; omega
        have := ih j hj' (by simpa using h)
        omega


def InFlat {r M : ℕ} (d : ℕ) (S : Set (Vec r M)) : Prop :=
  ∃ (v : Vec r M) (B : Fin d → Vec r M), ∀ n ∈ S, ∃ u : Fin d → ZMod r, n = v + ∑ i, u i • B i

theorem InFlat.mono {r M d : ℕ} {S S' : Set (Vec r M)} (h : S' ⊆ S) (hS : InFlat d S) :
    InFlat d S' := by
  obtain ⟨v, B, hB⟩ := hS
  exact ⟨v, B, fun n hn => hB n (h hn)⟩

theorem InFlat.card_le_one {r M : ℕ} {S : Finset (Vec r M)} (h : InFlat 0 (S : Set (Vec r M))) :
    S.card ≤ 1 := by
  obtain ⟨v, B, hB⟩ := h
  rw [Finset.card_le_one]
  intro a ha b hb
  obtain ⟨u, hu⟩ := hB a ha
  obtain ⟨u', hu'⟩ := hB b hb
  simp at hu hu'
  rw [hu, hu']

def Form.sub {r M : ℕ} (f g : Form r M) : Form r M := ⟨f.c0 - g.c0, fun j => f.co j - g.co j⟩

theorem Form.eval_sub {r M : ℕ} (f g : Form r M) (n : Vec r M) :
    (f.sub g).eval n = f.eval n - g.eval n := by
  simp only [Form.eval, Form.sub, sub_mul, Finset.sum_sub_distrib]
  ring

theorem eval_comb {r M d : ℕ} (g : Form r M) (v : Vec r M) (u : Fin d → ZMod r) (B : Fin d → Vec r M) :
    g.eval (v + ∑ i, u i • B i) = g.eval v + ∑ i, u i * (∑ k, g.co k * B i k) := by
  have h1 : ∀ k, (v + ∑ i, u i • B i) k = v k + ∑ i, u i * B i k := by
    intro k; simp [Finset.sum_apply]
  have key : ∑ k, g.co k * ∑ i, u i * B i k = ∑ i, u i * ∑ k, g.co k * B i k := by
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro i _; apply Finset.sum_congr rfl; intro k _; ring
  simp only [Form.eval, h1, mul_add, Finset.sum_add_distrib]
  rw [← add_assoc, key]


theorem flat_cut {r M d : ℕ} [Fact r.Prime] {S : Finset (Vec r M)}
    (hS : InFlat (d + 1) (S : Set (Vec r M))) (g : Form r M) :
    (∃ c, ∀ n ∈ S, g.eval n = c) ∨
      InFlat d ((S.filter (fun n => g.eval n = 0) : Finset (Vec r M)) : Set (Vec r M)) := by
  obtain ⟨v, B, hB⟩ := hS
  by_cases h : ∀ i, ∑ k, g.co k * B i k = 0
  · left
    refine ⟨g.eval v, fun n hn => ?_⟩
    obtain ⟨u, hu⟩ := hB n (Finset.mem_coe.mpr hn)
    rw [hu, eval_comb]
    simp [h]
  · right
    obtain ⟨i0, hi0⟩ := not_forall.mp h
    refine ⟨v - (g.eval v / (∑ k, g.co k * B i0 k)) • B i0,
      fun j => B (i0.succAbove j) -
        ((∑ k, g.co k * B (i0.succAbove j) k) / (∑ k, g.co k * B i0 k)) • B i0, ?_⟩
    intro n hn
    obtain ⟨hnS, hn0⟩ := Finset.mem_filter.mp (Finset.mem_coe.mp hn)
    obtain ⟨u, hu⟩ := hB n (Finset.mem_coe.mpr hnS)
    refine ⟨fun j => u (i0.succAbove j), ?_⟩
    have e0 : g.eval v + ∑ i, u i * (∑ k, g.co k * B i k) = 0 := by
      rw [← eval_comb, ← hu]; exact hn0
    rw [Fin.sum_univ_succAbove _ i0] at e0
    set L0 := ∑ k, g.co k * B i0 k with hL0
    have hu0 : u i0 = -(g.eval v + ∑ j, u (i0.succAbove j) * (∑ k, g.co k * B (i0.succAbove j) k)) / L0 := by
      field_simp
      linear_combination e0
    funext k
    have hs : ∑ j, u (i0.succAbove j) * (B (i0.succAbove j) k -
        ((∑ k', g.co k' * B (i0.succAbove j) k') / L0) * B i0 k) =
        ∑ j, u (i0.succAbove j) * B (i0.succAbove j) k -
        (∑ j, u (i0.succAbove j) * (∑ k', g.co k' * B (i0.succAbove j) k')) / L0 * B i0 k := by
      simp only [mul_sub, Finset.sum_sub_distrib]
      congr 1
      rw [Finset.sum_div, Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro j _
      ring
    rw [hu]
    simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, Finset.sum_apply, smul_eq_mul]
    rw [Fin.sum_univ_succAbove _ i0, hs, hu0]
    field_simp
    ring



/-! ### Orbit-equality oracle -/

def Coll {r : ℕ} (Z : Finset (ZMod r)) (v w : ZMod r) : Prop := ∃ ζ ∈ Z, v = ζ * w

def Form.smul {r M : ℕ} (ζ : ZMod r) (f : Form r M) : Form r M := ⟨ζ * f.c0, fun j => ζ * f.co j⟩

theorem Form.eval_smul {r M : ℕ} (ζ : ZMod r) (f : Form r M) (n : Vec r M) :
    (f.smul ζ).eval n = ζ * f.eval n := by
  simp only [Form.eval, Form.smul, mul_add, Finset.mul_sum]
  congr 1
  apply Finset.sum_congr rfl
  intro j _
  ring

/-- index of the first held handle whose value is in the orbit of `v`; `L.length` if none -/
noncomputable def ansZ {r M : ℕ} (Z : Finset (ZMod r)) : List (Form r M) → ZMod r → Vec r M → ℕ
  | [], _, _ => 0
  | f :: L, v, n => if Coll Z v (f.eval n) then 0 else ansZ Z L v n + 1

noncomputable def runZ {r M : ℕ} (Z : Finset (ZMod r)) : Tree r M → List (Form r M) → Vec r M → Vec r M
  | Tree.leaf g, _, _ => g
  | Tree.node q k, L, n => runZ Z (k (ansZ Z L (q.eval n) n)) (L ++ [q]) n

theorem ansZ_le_length {r M : ℕ} (Z : Finset (ZMod r)) (L : List (Form r M)) (v : ZMod r) (n : Vec r M) :
    ansZ Z L v n ≤ L.length := by
  induction L with
  | nil => simp [ansZ]
  | cons f L ih =>
    simp only [ansZ, List.length_cons]
    split_ifs <;> omega

theorem ansZ_eq_coll {r M : ℕ} (Z : Finset (ZMod r)) (L : List (Form r M)) (v : ZMod r) (n : Vec r M)
    (a : ℕ) (h : ansZ Z L v n = a) (ha : a < L.length) : Coll Z v ((L.get ⟨a, ha⟩).eval n) := by
  induction L generalizing a with
  | nil => simp at ha
  | cons f L ih =>
    simp only [ansZ] at h
    split_ifs at h with hf
    · subst h; simpa using hf
    · cases a with
      | zero => omega
      | succ a =>
        have ha' : a < L.length := by simp at ha; omega
        have := ih a (by omega) ha'
        simpa using this

theorem ansZ_le_of_coll {r M : ℕ} (Z : Finset (ZMod r)) (L : List (Form r M)) (v : ZMod r) (n : Vec r M)
    (j : ℕ) (hj : j < L.length) (h : Coll Z v ((L.get ⟨j, hj⟩).eval n)) : ansZ Z L v n ≤ j := by
  induction L generalizing j with
  | nil => simp at hj
  | cons f L ih =>
    simp only [ansZ]
    split_ifs with hf
    · omega
    · cases j with
      | zero => simp at h; exact absurd h hf
      | succ j =>
        have hj' : j < L.length := by simp at hj; omega
        have := ih j hj' (by simpa using h)
        omega

def U : ℕ → ℕ → ℕ → ℕ
  | 0, _, _ => 1
  | _ + 1, 0, _ => 1
  | t + 1, d + 1, m => U t (d + 1) (m + 1) + m * U t d (m + 1)

def Uk (k : ℕ) : ℕ → ℕ → ℕ → ℕ
  | 0, _, _ => 1
  | _ + 1, 0, _ => 1
  | t + 1, d + 1, m => Uk k t (d + 1) (m + 1) + k * m * Uk k t d (m + 1)

theorem Uk_pos (k : ℕ) : ∀ t d m, 1 ≤ Uk k t d m := by
  intro t
  induction t with
  | zero => intro d m; simp [Uk]
  | succ t ih =>
    intro d m
    cases d with
    | zero => simp [Uk]
    | succ d =>
      simp only [Uk]
      have := ih (d + 1) (m + 1)
      omega

def AgreeZ {r M : ℕ} (Z : Finset (ZMod r)) (L : List (Form r M)) (q : Form r M) (S : Finset (Vec r M))
    (j : ℕ) : Prop :=
  ∃ hj : j < L.length, ∃ ζ ∈ Z, ∀ n ∈ S, q.eval n = ζ * (L.get ⟨j, hj⟩).eval n

theorem leaf_cardZ {r M : ℕ} (Z : Finset (ZMod r)) (g : Vec r M) (L : List (Form r M))
    (S : Finset (Vec r M)) :
    (S.filter (fun n => runZ Z (Tree.leaf g) L n = n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro a ha b hb
  have h1 := (Finset.mem_filter.mp ha).2
  have h2 := (Finset.mem_filter.mp hb).2
  simp only [runZ] at h1 h2
  rw [← h1, ← h2]

theorem mainZ {r M : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (t : ℕ) :
    ∀ (T : Tree r M) (L : List (Form r M)) (d : ℕ) (S : Finset (Vec r M)),
      HasDepth T t → InFlat d (S : Set (Vec r M)) →
      (S.filter (fun n => runZ Z T L n = n)).card ≤ Uk Z.card t d L.length := by
  induction t with
  | zero =>
    intro T L d S hT hS
    cases hT with
    | leaf g => simpa [Uk] using leaf_cardZ Z g L S
  | succ t ih =>
    intro T L d S hT hS
    cases hT with
    | leaf g => exact (leaf_cardZ Z g L S).trans (Uk_pos _ _ _ _)
    | node q k _ hk =>
      cases d with
      | zero =>
        have h1 : (S.filter (fun n => runZ Z (Tree.node q k) L n = n)).card ≤ 1 := by
          apply InFlat.card_le_one
          apply InFlat.mono _ hS
          intro x hx
          exact Finset.mem_coe.mpr (Finset.mem_filter.mp (Finset.mem_coe.mp hx)).1
        exact h1.trans (Uk_pos _ _ _ _)
      | succ d =>
        let Sa : ℕ → Finset (Vec r M) := fun a =>
          S.filter (fun n => ansZ Z L (q.eval n) n = a ∧ runZ Z (k a) (L ++ [q]) n = n)
        obtain ⟨a0, ha0le, hlt, hP⟩ : ∃ a0, a0 ≤ L.length ∧ (∀ a < a0, ¬ AgreeZ Z L q S a) ∧
            (a0 = L.length ∨ AgreeZ Z L q S a0) := by
          by_cases h : ∃ j, AgreeZ Z L q S j
          · refine ⟨Nat.find h, ?_, fun a ha => Nat.find_min h ha, Or.inr (Nat.find_spec h)⟩
            obtain ⟨hj, _⟩ := Nat.find_spec h
            omega
          · exact ⟨L.length, le_rfl, fun a _ hp => h ⟨a, hp⟩, Or.inl rfl⟩
        have hempty : ∀ a, a0 < a → a ≤ L.length → Sa a = ∅ := by
          intro a h1 h2
          rw [Finset.eq_empty_iff_forall_notMem]
          intro n hn
          obtain ⟨hnS, hans, _⟩ := Finset.mem_filter.mp hn
          rcases hP with h0 | ⟨hj, ζ, hζ, hall⟩
          · omega
          · have := ansZ_le_of_coll Z L (q.eval n) n a0 hj ⟨ζ, hζ, hall n hnS⟩
            omega
        have hpiece : ∀ a (ham : a < L.length), a < a0 → ∀ ζ ∈ Z, ((S.filter (fun n =>
            (q.sub (((L.get ⟨a, ham⟩ : Form r M)).smul ζ)).eval n = 0)).filter
            (fun n => runZ Z (k a) (L ++ [q]) n = n)).card ≤ Uk Z.card t d (L.length + 1) := by
          intro a ham ha ζ hζ
          have hnP := hlt a ha
          rcases flat_cut hS (q.sub ((L.get ⟨a, ham⟩).smul ζ)) with ⟨c, hc⟩ | hfl
          · have hc0 : c ≠ 0 := by
              intro h0
              apply hnP
              refine ⟨ham, ζ, hζ, fun n hn => ?_⟩
              have := hc n hn
              rw [Form.eval_sub, Form.eval_smul, h0] at this
              exact sub_eq_zero.mp this
            have : (S.filter (fun n => (q.sub ((L.get ⟨a, ham⟩).smul ζ)).eval n = 0)) = ∅ := by
              rw [Finset.eq_empty_iff_forall_notMem]
              intro n hn
              obtain ⟨hnS, hz⟩ := Finset.mem_filter.mp hn
              have := hc n hnS
              rw [hz] at this
              exact hc0 this.symm
            rw [this]; simp
          · have := ih (k a) (L ++ [q]) d _ (hk a) hfl
            simpa using this
        have hlow : ∀ a < a0, (Sa a).card ≤ Z.card * Uk Z.card t d (L.length + 1) := by
          intro a ha
          have ham : a < L.length := by omega
          have hsub : Sa a ⊆ Z.biUnion (fun ζ => (S.filter (fun n =>
              (q.sub ((L.get ⟨a, ham⟩).smul ζ)).eval n = 0)).filter
              (fun n => runZ Z (k a) (L ++ [q]) n = n)) := by
            intro n hn
            obtain ⟨hnS, hans, hr⟩ := Finset.mem_filter.mp hn
            obtain ⟨ζ, hζ, hv⟩ := ansZ_eq_coll Z L (q.eval n) n a hans ham
            refine Finset.mem_biUnion.mpr ⟨ζ, hζ, Finset.mem_filter.mpr
              ⟨Finset.mem_filter.mpr ⟨hnS, ?_⟩, hr⟩⟩
            rw [Form.eval_sub, Form.eval_smul, hv, sub_self]
          refine (Finset.card_le_card hsub).trans ((Finset.card_biUnion_le).trans ?_)
          have := Finset.sum_le_card_nsmul Z (fun ζ => ((S.filter (fun n =>
              (q.sub ((L.get ⟨a, ham⟩).smul ζ)).eval n = 0)).filter
              (fun n => runZ Z (k a) (L ++ [q]) n = n)).card) (Uk Z.card t d (L.length + 1))
              (fun ζ hζ => hpiece a ham ha ζ hζ)
          simpa using this
        have hat : (Sa a0).card ≤ Uk Z.card t (d + 1) (L.length + 1) := by
          have hsub : Sa a0 ⊆ S.filter (fun n => runZ Z (k a0) (L ++ [q]) n = n) := by
            intro n hn
            obtain ⟨hnS, _, hr⟩ := Finset.mem_filter.mp hn
            exact Finset.mem_filter.mpr ⟨hnS, hr⟩
          have := ih (k a0) (L ++ [q]) (d + 1) S (hk a0) hS
          simp only [List.length_append, List.length_singleton] at this
          exact (Finset.card_le_card hsub).trans this
        have hcover : S.filter (fun n => runZ Z (Tree.node q k) L n = n) ⊆
            Sa a0 ∪ (Finset.range a0).biUnion Sa := by
          intro n hn
          obtain ⟨hnS, hrun⟩ := Finset.mem_filter.mp hn
          simp only [runZ] at hrun
          obtain ⟨a, ha⟩ : ∃ a, ansZ Z L (q.eval n) n = a := ⟨_, rfl⟩
          rw [ha] at hrun
          have hale : a ≤ L.length := ha ▸ ansZ_le_length Z L _ n
          have hmem : n ∈ Sa a := Finset.mem_filter.mpr ⟨hnS, ha, hrun⟩
          rcases lt_trichotomy a a0 with h | h | h
          · exact Finset.mem_union_right _ (Finset.mem_biUnion.mpr ⟨a, Finset.mem_range.mpr h, hmem⟩)
          · subst h; exact Finset.mem_union_left _ hmem
          · rw [hempty a h hale] at hmem; simp at hmem
        have hbi : ((Finset.range a0).biUnion Sa).card ≤ a0 * (Z.card * Uk Z.card t d (L.length + 1)) := by
          refine (Finset.card_biUnion_le).trans ?_
          have := Finset.sum_le_card_nsmul (Finset.range a0) (fun a => (Sa a).card)
            (Z.card * Uk Z.card t d (L.length + 1)) (fun a ha => hlow a (Finset.mem_range.mp ha))
          simpa using this
        calc (S.filter (fun n => runZ Z (Tree.node q k) L n = n)).card
            ≤ (Sa a0 ∪ (Finset.range a0).biUnion Sa).card := Finset.card_le_card hcover
          _ ≤ (Sa a0).card + ((Finset.range a0).biUnion Sa).card := Finset.card_union_le _ _
          _ ≤ Uk Z.card t (d + 1) (L.length + 1) + L.length * (Z.card * Uk Z.card t d (L.length + 1)) :=
              Nat.add_le_add hat (hbi.trans (Nat.mul_le_mul_right _ ha0le))
          _ = Uk Z.card (t + 1) (d + 1) L.length := by simp only [Uk]; ring

/-- Orbit-oracle barrier: depth-T adaptive trees solve at most `Uk |Z| T M 0` of the `r^M` secrets. -/
theorem totalZ {r M : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ) (A : Tree r M) (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : Vec r M => runZ Z A [] n = n)).card ≤ Uk Z.card T M 0 := by
  have hfl : InFlat M ((Finset.univ : Finset (Vec r M)) : Set (Vec r M)) := by
    refine ⟨0, fun i => Pi.single i 1, fun n _ => ⟨n, ?_⟩⟩
    funext k
    simp [Pi.single_apply]
  simpa using mainZ Z T A [] M Finset.univ hA hfl

/-- k = 1 and the multiplier set {1}: the exact-equality oracle of R18.1 -/
theorem Uk_one : ∀ t d m, Uk 1 t d m = U t d m := by
  intro t
  induction t with
  | zero => intro d m; simp [Uk, U]
  | succ t ih =>
    intro d m
    cases d with
    | zero => simp [Uk, U]
    | succ d => simp only [Uk, U, ih]; ring

/-- M = 1 closed form: 2 Uk k T 1 m + k T = 2 + 2 k T m + k T^2. -/
theorem Uk_M1 (k : ℕ) : ∀ T m : ℕ, 2 * Uk k T 1 m + k * T = 2 + 2 * k * T * m + k * T * T := by
  intro T
  induction T with
  | zero => intro m; simp [Uk]
  | succ T ih =>
    intro m
    have h0 : Uk k T 0 (m + 1) = 1 := by
      cases T with
      | zero => simp [Uk]
      | succ T => simp [Uk]
    have h := ih (m + 1)
    have e : Uk k (T + 1) 1 m = Uk k T 1 (m + 1) + k * m * Uk k T 0 (m + 1) := by simp only [Uk]
    rw [e, h0]
    nlinarith [h]

theorem totalZ_M1 {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ) (A : Tree r 1) (hA : HasDepth A T) :
    2 * (Finset.univ.filter (fun n : Vec r 1 => runZ Z A [] n = n)).card + Z.card * T ≤
      2 + Z.card * T * T := by
  have h1 := totalZ Z T A hA
  have h2 := Uk_M1 Z.card T 0
  omega

theorem Uk_le (k : ℕ) : ∀ (T d m : ℕ), Uk k T d m ≤ ∑ R ∈ Finset.range (d + 1), k ^ R * (T.choose R * (m + T) ^ R) := by
  intro T
  induction T with
  | zero =>
    intro d m
    rw [Finset.sum_range_succ']
    simp [Uk]
  | succ T ih =>
    intro d m
    cases d with
    | zero => simp [Uk]
    | succ d =>
      have h1 := ih (d + 1) (m + 1)
      have h2 := ih d (m + 1)
      have e : m + 1 + T = m + (T + 1) := by ring
      rw [e] at h1 h2
      set X := m + (T + 1) with hX
      have hmX : m ≤ X := by omega
      have hA : ∑ R ∈ Finset.range (d + 1 + 1), k ^ R * (T.choose R * X ^ R) =
          ∑ R ∈ Finset.range (d + 1), k ^ (R + 1) * (T.choose (R + 1) * X ^ (R + 1)) + 1 := by
        rw [Finset.sum_range_succ']; simp
      have hT : ∑ R ∈ Finset.range (d + 1 + 1), k ^ R * ((T + 1).choose R * X ^ R) =
          ∑ R ∈ Finset.range (d + 1), k ^ (R + 1) * (T.choose (R + 1) * X ^ (R + 1)) + 1 +
          k * X * ∑ R ∈ Finset.range (d + 1), k ^ R * (T.choose R * X ^ R) := by
        rw [Finset.sum_range_succ']
        simp only [Nat.choose_succ_succ, add_mul, mul_add, Finset.sum_add_distrib, Finset.mul_sum]
        have : ∀ R ∈ Finset.range (d + 1), k ^ (R + 1) * (T.choose R * X ^ (R + 1)) =
            k * X * (k ^ R * (T.choose R * X ^ R)) := by
          intro R _; ring
        rw [Finset.sum_congr rfl this]
        simp
        ring
      have hm : k * m * ∑ R ∈ Finset.range (d + 1), k ^ R * (T.choose R * X ^ R) ≤
          k * X * ∑ R ∈ Finset.range (d + 1), k ^ R * (T.choose R * X ^ R) :=
        Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hmX)
      have hU : Uk k (T + 1) (d + 1) m = Uk k T (d + 1) (m + 1) + k * m * Uk k T d (m + 1) := by
        simp only [Uk]
      rw [hU, hT]
      have := Nat.mul_le_mul_left (k * m) h2
      rw [hA] at h1
      omega

end AllM
