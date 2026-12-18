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

namespace T1284

open scoped BigOperators
open Finset

/-- Eisenstein norm of a + b*omega (omega^2+omega+1=0). -/
def N (a b : ℤ) : ℤ := a ^ 2 - a * b + b ^ 2

/-- Multiplication by -omega in coordinates: (a,b) |-> (b, b-a). -/
def st (p : ℤ × ℤ) : ℤ × ℤ := (p.2, p.2 - p.1)

theorem N_st (p : ℤ × ℤ) : N (st p).1 (st p).2 = N p.1 p.2 := by
  rcases p with ⟨a, b⟩
  simp [st, N]
  ring

theorem st_iter_two (p : ℤ × ℤ) : st^[2] p = (p.2 - p.1, -p.1) := by
  rcases p with ⟨a, b⟩
  simp [Function.iterate_succ, st]

theorem st_iter_six (p : ℤ × ℤ) : st^[6] p = p := by
  rcases p with ⟨a, b⟩
  simp [Function.iterate_succ, st]

theorem st_fixed_iff (a b : ℤ) (h : st (a, b) = (a, b)) : a = 0 ∧ b = 0 := by
  simp [st] at h
  omega

example : st^[6] = (id : ℤ × ℤ → ℤ × ℤ) := by
  funext p
  exact st_iter_six p


open AllM

theorem totalZ_bounded {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) :
    (S.filter (fun n => AllM.runZ Z A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ AllM.Uk Z.card T 1 0 := by
  let e : ZMod r → AllM.Vec r 1 := fun n => fun _ => n
  let F := S.filter (fun n => AllM.runZ Z A [] (e n) = e n)
  have hinj : Function.Injective e := by
    intro x y h
    exact congrFun h 0
  have hci : (F.image e).card = F.card := Finset.card_image_of_injective F hinj
  have hsub : F.image e ⊆ Finset.univ.filter (fun v : AllM.Vec r 1 => AllM.runZ Z A [] v = v) := by
    intro v hv
    rcases Finset.mem_image.mp hv with ⟨n, hn, rfl⟩
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (Finset.mem_filter.mp hn).2⟩
  have h1 : (F.image e).card ≤ AllM.Uk Z.card T 1 0 :=
    le_trans (Finset.card_le_card hsub) (AllM.totalZ Z T A hA)
  rw [hci] at h1
  simpa [F, e] using h1

theorem two_mul_choose_two_pos (m : ℕ) : 2 * (m + 1).choose 2 = (m + 1) * m := by
  induction m with
  | zero => simp
  | succ m ih =>
      rw [Nat.choose_succ_succ]
      simp [Nat.choose_one_right]
      nlinarith [ih]

theorem two_mul_choose_two (T : ℕ) : 2 * T.choose 2 = T * (T - 1) := by
  cases T with
  | zero => simp
  | succ m => simpa using two_mul_choose_two_pos m

theorem Uk10_closed (k T : ℕ) : AllM.Uk k T 1 0 = 1 + k * T.choose 2 := by
  cases T with
  | zero => simp [AllM.Uk]
  | succ m =>
      have h := AllM.Uk_M1 k (m + 1) 0
      have hc := two_mul_choose_two_pos m
      have h2 : 2 * (1 + k * (m + 1).choose 2) + k * (m + 1) = 2 + k * (m + 1) * (m + 1) := by
        nlinarith [hc]
      omega

theorem bounded_bound {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) :
    (S.filter (fun n => AllM.runZ Z A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ 1 + Z.card * T.choose 2 := by
  rw [← Uk10_closed]
  exact totalZ_bounded Z T A hA S

theorem bounded_bound_one {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 1)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) :
    (S.filter (fun n => AllM.runZ Z A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ 1 + T.choose 2 := by
  simpa [hZ] using bounded_bound Z T A hA S

theorem bounded_bound_two {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 2)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) :
    (S.filter (fun n => AllM.runZ Z A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ 1 + 2 * T.choose 2 := by
  simpa [hZ] using bounded_bound Z T A hA S

theorem bounded_bound_six {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 6)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) :
    (S.filter (fun n => AllM.runZ Z A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ 1 + 6 * T.choose 2 := by
  simpa [hZ] using bounded_bound Z T A hA S


theorem st_fixed_two (a b : ℤ) (h : st^[2] (a, b) = (a, b)) : a = 0 ∧ b = 0 := by
  simp [Function.iterate_succ, st] at h
  omega

theorem st_fixed_three (a b : ℤ) (h : st^[3] (a, b) = (a, b)) : a = 0 ∧ b = 0 := by
  simp [Function.iterate_succ, st] at h
  omega

theorem st_fixed_four (a b : ℤ) (h : st^[4] (a, b) = (a, b)) : a = 0 ∧ b = 0 := by
  simp [Function.iterate_succ, st] at h
  omega

theorem st_fixed_five (a b : ℤ) (h : st^[5] (a, b) = (a, b)) : a = 0 ∧ b = 0 := by
  simp [Function.iterate_succ, st] at h
  omega

theorem st_iter_fixed {a b : ℤ} {k : ℕ} (hk1 : 1 ≤ k) (hk : k < 6)
    (h : st^[k] (a, b) = (a, b)) : a = 0 ∧ b = 0 := by
  interval_cases k
  · exact st_fixed_iff a b h
  · exact st_fixed_two a b h
  · exact st_fixed_three a b h
  · exact st_fixed_four a b h
  · exact st_fixed_five a b h

theorem st_ne_id_one : st^[1] ≠ (id : ℤ × ℤ → ℤ × ℤ) := by
  intro h
  have := congrFun h (1,0)
  simp [st] at this

theorem st_ne_id_two : st^[2] ≠ (id : ℤ × ℤ → ℤ × ℤ) := by
  intro h; have := congrFun h (1,0); simp [Function.iterate_succ, st] at this
theorem st_ne_id_three : st^[3] ≠ (id : ℤ × ℤ → ℤ × ℤ) := by
  intro h; have := congrFun h (1,0); simp [Function.iterate_succ, st] at this
theorem st_ne_id_four : st^[4] ≠ (id : ℤ × ℤ → ℤ × ℤ) := by
  intro h; have := congrFun h (1,0); simp [Function.iterate_succ, st] at this
theorem st_ne_id_five : st^[5] ≠ (id : ℤ × ℤ → ℤ × ℤ) := by
  intro h; have := congrFun h (1,0); simp [Function.iterate_succ, st] at this

theorem st_order_six :
    st^[6] = (id : ℤ × ℤ → ℤ × ℤ) ∧
      st^[1] ≠ id ∧ st^[2] ≠ id ∧ st^[3] ≠ id ∧ st^[4] ≠ id ∧ st^[5] ≠ id := by
  refine ⟨?_, st_ne_id_one, st_ne_id_two, st_ne_id_three, st_ne_id_four, st_ne_id_five⟩
  funext p; exact st_iter_six p

/-- finite Eisenstein ball B_R = {(a,b) : N(a,b) <= R} inside a closed box. -/
def ball (R : ℕ) : Finset (ℤ × ℤ) :=
  (Finset.Icc (-(4 * (R : ℤ))) (4 * (R : ℤ)) ×ˢ
    Finset.Icc (-(4 * (R : ℤ))) (4 * (R : ℤ))).filter
      (fun p => N p.1 p.2 ≤ (R : ℤ))

example : ((ball 1).filter (fun p => p ≠ ((0,0) : ℤ × ℤ))).card = 6 := by decide
example : ((ball 3).filter (fun p => p ≠ ((0,0) : ℤ × ℤ))).card = 12 := by decide


theorem st_injective : Function.Injective st := by
  intro x y h
  have h5 := congrArg (fun z => st^[5] z) h
  calc x = st^[6] x := (st_iter_six x).symm
    _ = st^[6] y := h5
    _ = y := st_iter_six y

theorem st_iter_eq_of_lt {p : ℤ × ℤ} {i j : ℕ}
    (hij : st^[i] p = st^[j] p) (hlt : i < j) (hj6 : j < 6) : p = (0,0) := by
  have hinj : Function.Injective (st^[i]) := st_injective.iterate i
  have hfix : st^[j - i] p = p := by
    apply hinj
    rw [← Function.iterate_add_apply, show i + (j - i) = j by omega]
    exact hij.symm
  rcases p with ⟨a,b⟩
  have hz := st_iter_fixed (by omega) (by omega) hfix
  simp [hz.1, hz.2]

def orb (p : ℤ × ℤ) : Finset (ℤ × ℤ) :=
  (Finset.range 6).image (fun k => st^[k] p)

theorem orb_card (p : ℤ × ℤ) (hp : p ≠ (0,0)) : (orb p).card = 6 := by
  rw [orb, Finset.card_image_of_injOn]
  · simp
  · intro i hi j hj hij
    simp only [Finset.mem_coe, Finset.mem_range] at hi hj
    rcases lt_trichotomy i j with hlt | heq | hgt
    · exfalso; exact hp (st_iter_eq_of_lt hij hlt hj)
    · exact heq
    · exfalso; exact hp (st_iter_eq_of_lt hij.symm hgt hi)


theorem st_six_id : st^[6] = (id : ℤ × ℤ → ℤ × ℤ) := by
  funext p; exact st_iter_six p

theorem st_iter_mod (p : ℤ × ℤ) (n : ℕ) : st^[n] p = st^[n % 6] p := by
  have e : n = 6 * (n / 6) + n % 6 := by omega
  conv_lhs => rw [e]
  rw [Function.iterate_add_apply]
  rw [Function.iterate_mul]
  rw [st_six_id]
  simp

theorem mem_orb_self (p : ℤ × ℤ) : p ∈ orb p := by
  simp only [orb, Finset.mem_image, Finset.mem_range]
  exact ⟨0, by omega, by simp⟩

theorem orb_subset_of_mem {p q : ℤ × ℤ} (hq : q ∈ orb p) : orb q ⊆ orb p := by
  have hqk : ∃ k, k < 6 ∧ st^[k] p = q := by simpa [orb] using hq
  obtain ⟨k, hk, hqeq⟩ := hqk
  intro y hy
  rcases (by simpa [orb] using hy : ∃ i, i < 6 ∧ st^[i] q = y) with ⟨i, hi, hyeq⟩
  simp only [orb, Finset.mem_image, Finset.mem_range]
  refine ⟨(i + k) % 6, by omega, ?_⟩
  calc st^[(i + k) % 6] p = st^[i + k] p := (st_iter_mod p (i + k)).symm
    _ = st^[i] (st^[k] p) := by rw [Function.iterate_add_apply]
    _ = st^[i] q := by rw [hqeq]
    _ = y := hyeq

theorem orb_eq_of_mem {p q : ℤ × ℤ} (hp : p ≠ (0,0)) (hq : q ∈ orb p) : orb q = orb p := by
  have hsub := orb_subset_of_mem hq
  have hq0 : q ≠ (0,0) := by
    have hqk : ∃ k, k < 6 ∧ st^[k] p = q := by simpa [orb] using hq
    obtain ⟨k, hk, hqeq⟩ := hqk
    intro h0
    apply hp
    have hinj : Function.Injective (st^[k]) := st_injective.iterate k
    have hz : st^[k] (0,0) = (0,0) := by
      interval_cases k <;> simp [Function.iterate_succ, st]
    have : st^[k] p = st^[k] (0,0) := by rw [hqeq, h0, hz]
    exact hinj this
  have hcards : (orb q).card = (orb p).card := by
    rw [orb_card p hp, orb_card q hq0]
  exact (Finset.eq_of_subset_of_card_le hsub (le_of_eq hcards.symm))


theorem N_nonneg (a b : ℤ) : 0 ≤ N a b := by
  have h : 4 * N a b = (2*a - b)^2 + 3*b^2 := by unfold N; ring
  nlinarith [sq_nonneg (2*a - b), sq_nonneg b]

theorem N_eq_zero_iff (a b : ℤ) : N a b = 0 ↔ a = 0 ∧ b = 0 := by
  constructor
  · intro h
    have key : 4 * N a b = (2*a - b)^2 + 3*b^2 := by unfold N; ring
    rw [h] at key
    have hb2 : b ^ 2 = 0 := by nlinarith [sq_nonneg (2*a - b), sq_nonneg b]
    have hb : b = 0 := by nlinarith [sq_nonneg b, hb2, sq_abs b]
    have ha2 : (2*a - b) ^ 2 = 0 := by nlinarith [sq_nonneg (2*a - b)]
    have ha' : 2*a - b = 0 := by nlinarith [sq_nonneg (2*a - b), ha2]
    constructor
    · omega
    · exact hb
  · rintro ⟨ha, hb⟩; unfold N; subst ha; subst hb; ring

theorem st_mem_orb {p x : ℤ × ℤ} (hx : x ∈ orb p) : st x ∈ orb p := by
  rcases (by simpa [orb] using hx : ∃ k, k < 6 ∧ st^[k] p = x) with ⟨k, hk, hkx⟩
  simp only [orb, Finset.mem_image, Finset.mem_range]
  refine ⟨(k + 1) % 6, by omega, ?_⟩
  calc st^[(k + 1) % 6] p = st^[k + 1] p := (st_iter_mod p (k + 1)).symm
    _ = st (st^[k] p) := by rw [Function.iterate_succ_apply']
    _ = st x := by rw [hkx]

theorem abs_le_two_mul_of_N_le {a b : ℤ} {R : ℕ} (h : N a b ≤ (R : ℤ)) :
    |a| ≤ 2 * R ∧ |b| ≤ 2 * R := by
  cases R with
  | zero =>
      have hN0 : N a b = 0 := by
        apply le_antisymm _ (N_nonneg a b)
        simpa using h
      have hz := (N_eq_zero_iff a b).mp hN0
      simp [hz.1, hz.2]
  | succ R =>
      have e1 : 4 * N a b = 3 * a^2 + (a - 2*b)^2 := by unfold N; ring
      have e2 : 4 * N a b = 3 * b^2 + (b - 2*a)^2 := by unfold N; ring
      have ha : 3 * a^2 ≤ 4 * ((R+1 : ℕ) : ℤ) := by nlinarith [e1, sq_nonneg (a - 2*b)]
      have hb : 3 * b^2 ≤ 4 * ((R+1 : ℕ) : ℤ) := by nlinarith [e2, sq_nonneg (b - 2*a)]
      have ha2 : a^2 ≤ (2 * ((R+1 : ℕ) : ℤ))^2 := by
        have hR : (1:ℤ) ≤ (R+1 : ℕ) := by norm_num
        nlinarith
      have hb2 : b^2 ≤ (2 * ((R+1 : ℕ) : ℤ))^2 := by
        have hR : (1:ℤ) ≤ (R+1 : ℕ) := by norm_num
        nlinarith
      exact ⟨abs_le_of_sq_le_sq ha2 (by positivity), abs_le_of_sq_le_sq hb2 (by positivity)⟩

theorem st_mem_ball {R : ℕ} {p : ℤ × ℤ} (hp : p ∈ ball R) : st p ∈ ball R := by
  rcases p with ⟨a,b⟩
  simp only [ball, Finset.mem_filter, Finset.mem_product, Finset.mem_Icc] at hp ⊢
  obtain ⟨⟨⟨h1,h2⟩,⟨h3,h4⟩⟩,hN⟩ := hp
  have hb := abs_le_two_mul_of_N_le hN
  have ha := hb.1; have hbb := hb.2
  have hcoords : -(4 * (R:ℤ)) ≤ b ∧ b ≤ 4 * (R:ℤ) ∧ -(4 * (R:ℤ)) ≤ b - a ∧ b - a ≤ 4 * (R:ℤ) := by
    rw [abs_le] at ha hbb
    constructor; · linarith
    constructor; · linarith
    constructor <;> linarith
  refine ⟨?_, ?_⟩
  · exact ⟨⟨hcoords.1,hcoords.2.1⟩,⟨hcoords.2.2.1,hcoords.2.2.2⟩⟩
  · rw [N_st (a,b)]
    exact hN


theorem card_ball_filter_dvd (R : ℕ) :
    6 ∣ ((ball R).filter (fun p => p ≠ (0,0))).card := by
  set B := (ball R).filter (fun p => p ≠ (0,0)) with hBdef
  have hstable : ∀ p ∈ B, st p ∈ B := by
    intro p hp
    have hpb : p ∈ ball R := (Finset.mem_filter.mp hp).1
    have hp0 : p ≠ (0,0) := (Finset.mem_filter.mp hp).2
    refine Finset.mem_filter.mpr ⟨st_mem_ball hpb, ?_⟩
    intro h0
    apply hp0
    have hst0 : st (0,0) = (0,0) := by simp [st]
    exact st_injective (by rw [h0, hst0])
  have horb_subset : ∀ p ∈ B, orb p ⊆ B := by
    intro p hp y hy
    rcases (by simpa [orb] using hy : ∃ k, k < 6 ∧ st^[k] p = y) with ⟨k, hk, hky⟩
    subst y
    have hiter : ∀ k : ℕ, st^[k] p ∈ B := by
      intro k
      induction k with
      | zero => simpa using hp
      | succ k ih =>
          rw [Function.iterate_succ_apply']
          exact hstable _ ih
    exact hiter k
  have hmaps : ∀ x ∈ B, orb x ∈ B.image orb := by
    intro x hx; exact Finset.mem_image.mpr ⟨x, hx, rfl⟩
  have hfiber : ∀ a ∈ B.image orb, (B.filter (fun x => orb x = a)).card = 6 := by
    intro a ha
    rcases Finset.mem_image.mp ha with ⟨p, hpB, hpa⟩
    have hp0 : p ≠ (0,0) := by
      have := (Finset.mem_filter.mp hpB).2
      simpa [hBdef] using this
    subst hpa
    have hset : B.filter (fun x => orb x = orb p) = orb p := by
      ext x
      constructor
      · intro hx
        have hxB := (Finset.mem_filter.mp hx).1
        have hxeq := (Finset.mem_filter.mp hx).2
        have := mem_orb_self x
        rw [hxeq] at this
        exact this
      · intro hx
        exact Finset.mem_filter.mpr ⟨horb_subset p hpB hx, orb_eq_of_mem hp0 hx⟩
    rw [hset, orb_card p hp0]
  have hsum : ∑ a ∈ B.image orb, (B.filter (fun x => orb x = a)).card = ∑ a ∈ B.image orb, 6 :=
    Finset.sum_congr rfl (fun a ha => hfiber a ha)
  have hcalc : B.card = 6 * (B.image orb).card := by
    calc B.card = ∑ a ∈ B.image orb, (B.filter (fun x => orb x = a)).card := by
          exact Finset.card_eq_sum_card_fiberwise hmaps
      _ = ∑ a ∈ B.image orb, 6 := hsum
      _ = 6 * (B.image orb).card := by simp [Finset.sum_const, mul_comm]
  exact ⟨(B.image orb).card, by rw [hcalc]⟩


/-- A multiplicative scalar set preserves S if multiplication is closed on S. -/
def Preserves {r : ℕ} (H S : Finset (ZMod r)) : Prop :=
  ∀ h ∈ H, ∀ x ∈ S, h * x ∈ S

abbrev Hz7 : Finset (ZMod 7) := {1, -1, 2, -2, 4, -4}
abbrev G2z7 : Finset (ZMod 7) := {1, -1}
abbrev I1z7 : Finset (ZMod 7) := {0, 1, -1}

theorem G2_preserves_I1z7 : Preserves G2z7 I1z7 := by
  intro h hh x hx
  simp [G2z7] at hh
  simp [I1z7] at hx
  rcases hh with rfl | rfl
  · simpa using hx
  · rcases hx with rfl | rfl | rfl <;> simp [I1z7]

theorem H6_not_preserves_I1z7 : ¬ Preserves Hz7 I1z7 := by
  intro hp
  have h2 : (2 : ZMod 7) ∈ Hz7 := by decide
  have h1 : (1 : ZMod 7) ∈ I1z7 := by decide
  have hmem := hp 2 h2 1 h1
  simp [I1z7] at hmem
  rcases hmem with h | h | h <;> exact absurd h (by decide)

theorem I1z7_stabilizer_is_G2 :
    ∀ h ∈ Hz7, (∀ x ∈ I1z7, h * x ∈ I1z7) → h = 1 ∨ h = -1 := by
  intro h hh hp
  simp [Hz7] at hh
  rcases hh with rfl | rfl | rfl | rfl | rfl | rfl
  · exact Or.inl rfl
  · exact Or.inr rfl
  · exfalso
    have := hp 1 (by decide)
    simp [I1z7] at this
    rcases this with h | h | h <;> exact absurd h (by decide)
  · exfalso
    have := hp 1 (by decide)
    simp [I1z7] at this
    rcases this with h | h | h <;> exact absurd h (by decide)
  · exfalso
    have := hp 1 (by decide)
    simp [I1z7] at this
    rcases this with h | h | h <;> exact absurd h (by decide)
  · exfalso
    have := hp 1 (by decide)
    simp [I1z7] at this
    rcases this with h | h | h <;> exact absurd h (by decide)


theorem N_st_iter (p : ℤ × ℤ) (k : ℕ) :
    N (st^[k] p).1 (st^[k] p).2 = N p.1 p.2 := by
  induction k with
  | zero => simp
  | succ k ih =>
      rw [Function.iterate_succ_apply']
      rw [N_st]
      exact ih

theorem st_pow_mem_ball {R : ℕ} {p : ℤ × ℤ} (hp : p ∈ ball R) (k : ℕ) : st^[k] p ∈ ball R := by
  induction k with
  | zero => simpa using hp
  | succ k ih =>
      rw [Function.iterate_succ_apply']
      exact st_mem_ball ih


example : AllM.Uk 6 2 1 0 = 7 := by norm_num [AllM.Uk]
example : AllM.Uk 2 2 1 0 = 3 := by norm_num [AllM.Uk]
example : AllM.Uk 1 2 1 0 = 2 := by norm_num [AllM.Uk]

end T1284

namespace T1342
open T1284

variable {r : ℕ} [Fact r.Prime]

/-- The six units generated by a primitive cube root λ (all distinct under
the hypotheses of H6_card). -/
def H6 (lam : ZMod r) : Finset (ZMod r) := {1, -1, lam, -lam, lam^2, -(lam^2)}

theorem H6_card (lam : ZMod r) (h : lam^2 + lam + 1 = 0) (hne : lam ≠ 1)
    (h2 : (2 : ZMod r) ≠ 0) (h3 : (3 : ZMod r) ≠ 0) : (H6 lam).card = 6 := by
  simp [H6]
  grind

theorem g6_leak_bound (lam : ZMod r) (h : lam^2 + lam + 1 = 0) (hne : lam ≠ 1)
    (h2 : (2 : ZMod r) ≠ 0) (h3 : (3 : ZMod r) ≠ 0)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) :
    (S.filter (fun n => AllM.runZ (H6 lam) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ min S.card (1 + 6 * T.choose 2) := by
  have hcard := H6_card lam h hne h2 h3
  refine le_min ?_ ?_
  · exact Finset.card_filter_le _ _
  · exact T1284.bounded_bound_six (H6 lam) hcard T A hA S

/-- Leaked set of cardinal W (e.g. an MSB/LSB GLV window or box). -/
theorem g6_leak_bound_W (lam : ZMod r) (h : lam^2 + lam + 1 = 0) (hne : lam ≠ 1)
    (h2 : (2 : ZMod r) ≠ 0) (h3 : (3 : ZMod r) ≠ 0)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) (W : ℕ)
    (hW : S.card = W) :
    (S.filter (fun n => AllM.runZ (H6 lam) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ min W (1 + 6 * T.choose 2) := by
  simpa [hW] using g6_leak_bound (r := r) lam h hne h2 h3 T A hA S

/-- Affine translate of an arbitrary leaked coset. -/
def leakShift (c : ZMod r) (S : Finset (ZMod r)) : Finset (ZMod r) :=
  S.image (fun x => x + c)

theorem leakShift_card (c : ZMod r) (S : Finset (ZMod r)) :
    (leakShift c S).card = S.card := by
  rw [leakShift, Finset.card_image_of_injective]
  intro x y hx
  exact add_right_cancel hx

/-- The G6-factor bound is invariant under translating the leaked coset: the
same `min W (1+6 choose(T,2))` applies to every affine shift. -/
theorem g6_leak_bound_shift (lam : ZMod r) (h : lam^2 + lam + 1 = 0) (hne : lam ≠ 1)
    (h2 : (2 : ZMod r) ≠ 0) (h3 : (3 : ZMod r) ≠ 0)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r)) (c : ZMod r) :
    ((leakShift c S).filter (fun n => AllM.runZ (H6 lam) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ min S.card (1 + 6 * T.choose 2) := by
  have hcard := leakShift_card c S
  have := g6_leak_bound_W (r := r) lam h hne h2 h3 T A hA (leakShift c S) S.card hcard
  simpa using this

/-- Squared epsilon-fraction lower bound: if K >= eps W and eps W >= 2 then
T^2 >= eps W / 6, hence T = Omega(sqrt(eps W/6)). -/
theorem eps_query_lower_sq (lam : ZMod r) (h : lam^2 + lam + 1 = 0) (hne : lam ≠ 1)
    (h2 : (2 : ZMod r) ≠ 0) (h3 : (3 : ZMod r) ≠ 0)
    (T : ℕ) (A : AllM.Tree r 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod r))
    {eps : ℝ} (hK : eps * (S.card : ℝ) ≤
      (((S.filter (fun n => AllM.runZ (H6 lam) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card : ℕ) : ℝ))
    (heps : 2 ≤ eps * (S.card : ℝ)) :
    eps * (S.card : ℝ) / 6 ≤ (T : ℝ)^2 := by
  have hb := g6_leak_bound_W (r := r) lam h hne h2 h3 T A hA S S.card rfl
  have hb' : ((S.filter (fun n => AllM.runZ (H6 lam) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card : ℝ)
      ≤ 1 + 6 * ((T.choose 2 : ℕ) : ℝ) := by
    have hle : ((S.filter (fun n => AllM.runZ (H6 lam) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card : ℕ)
        ≤ 1 + 6 * T.choose 2 := le_trans hb (by simp)
    exact_mod_cast hle
  have hch : ((T.choose 2 : ℕ) : ℝ) ≤ (T : ℝ)^2 / 2 := by
    rcases T with _ | n
    · simp
    · have hchoose := T1284.two_mul_choose_two (n + 1)
      have hcast : 2 * ((n + 1).choose 2 : ℝ) = ((n + 1 : ℕ) : ℝ) * (n : ℝ) := by
        exact_mod_cast hchoose
      have hn0 : (0:ℝ) ≤ (n:ℝ) := by exact_mod_cast Nat.zero_le n
      have hcast2 : ((n + 1 : ℕ) : ℝ) = (n : ℝ) + 1 := by norm_num
      nlinarith
  nlinarith

section r7Sanity
local instance : Fact (Nat.Prime 7) := ⟨by norm_num⟩

/-- Concrete small-r sanity: at r=7 with the primitive cube root 2, the
leaked-set bound is min(W,1+6 C(T,2)) and H6 has 6 elements. -/
example (T : ℕ) (A : AllM.Tree 7 1) (hA : AllM.HasDepth A T) (S : Finset (ZMod 7)) :
    (S.filter (fun n => AllM.runZ (H6 (2 : ZMod 7)) A [] (fun _ : Fin 1 => n) = (fun _ : Fin 1 => n))).card
      ≤ min S.card (1 + 6 * T.choose 2) := by
  apply g6_leak_bound (2 : ZMod 7)
  · decide
  · decide
  · decide
  · decide
  · exact hA
end r7Sanity

end T1342
