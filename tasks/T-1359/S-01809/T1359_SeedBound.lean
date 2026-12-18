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
  | Tree.node q k, L, n => runZ Z (k (ansZ Z L ((q).eval n) n)) (L ++ [q]) n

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
          S.filter (fun n => ansZ Z L ((q).eval n) n = a ∧ runZ Z (k a) (L ++ [q]) n = n)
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
          obtain ⟨a, ha⟩ : ∃ a, ansZ Z L ((q).eval n) n = a := ⟨_, rfl⟩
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

/-! ### R21.1: m-processor parallel comparison-only model with free G6 orbit oracle

A round-parallel strategy has m processors which, in each synchronous round, submit
one form each to the shared list `L` of previously stored forms.  Every processor gets
the orbit-equality answer computed against the *same* pre-round list; after the round
all m forms are appended (this is a synchronisation barrier).  All forms are compared
under `Coll Z`, with `Z` the sixth-root-orbit set of size six in the G6 setting.
The m queries of a round cost m group operations and expose at most m new shared forms
(m block/communication inserts).  A round contributes one synchronisation barrier.
-/

inductive PTree (r M m : ℕ) : ℕ → Type
  | leaf {t : ℕ} (g : Vec r M) : PTree r M m t
  | node {t : ℕ} (q : Fin m → Form r M) (k : (Fin m → ℕ) → PTree r M m t) :
      PTree r M m (t + 1)

/-- Run a round-parallel strategy on secret n.  All m answers within a round are
computed against the pre-round shared table L; then all m queried forms are appended. -/
noncomputable def parRun {r M m : ℕ} (Z : Finset (ZMod r)) :
    ∀ {t : ℕ}, PTree r M m t → List (Form r M) → Vec r M → Vec r M
  | _, .leaf g, _, _ => g
  | _, .node q k, L, n =>
      parRun Z (k (fun i => ansZ Z L ((q i).eval n) n))
        (L ++ List.ofFn q) n

/-- Total number of group queries in a T-round m-processor run. -/
def totalWork (m T : ℕ) : ℕ := m * T

/-- Number of synchronisation barriers in a T-round run. -/
def syncBarriers (T : ℕ) : ℕ := T

theorem totalWork_eq (m T : ℕ) : totalWork m T = m * T := rfl

theorem sync_le_work {m T : ℕ} (hm : 1 ≤ m) : syncBarriers T ≤ totalWork m T := by
  simp [syncBarriers, totalWork]; nlinarith

/-- Every round exposes at most m new shared-table forms; in T rounds this is at most
totalWork m T.  This is the communication/shared-insert accounting lemma. -/
theorem shared_inserts_le_work (m T : ℕ) : m * T ≤ totalWork m T := by
  simp [totalWork]

/-- Extend a partial vector of original answers by a mapped sequential answer. -/
def mapAns (n0 b : ℕ) : ℕ := if b < n0 then b else n0

/-- Sequential simulation of one round: query q0,...,q_{m-1} in order.  The table at
the start of the round has length n0; an answer at or beyond n0 is mapped to n0, which
is exactly the simultaneous pre-round 'no collision' answer. -/
def seqRoundAux {r M : ℕ} (qs : List (Form r M)) (n0 : ℕ)
    (rest : List ℕ → Tree r M) : Tree r M :=
  match qs with
  | [] => rest []
  | q0 :: qs => Tree.node q0 (fun b =>
      seqRoundAux qs n0 (fun as => rest (mapAns n0 b :: as)))

/-- Sequentialisation of a round-parallel strategy.  n0 is the number of forms already
in the shared list when this tree starts; each simulated round appends m forms. -/
def seqTree {r M m : ℕ} : ∀ {T : ℕ}, PTree r M m T → ℕ → Tree r M
  | _, .leaf g, _ => Tree.leaf g
  | _, .node q k, n0 =>
      seqRoundAux (List.ofFn q) n0 (fun as =>
        seqTree (k (fun i => as.getD i.val 0)) (n0 + m))

theorem seqRoundAux_hasDepth {r M : ℕ} (qs : List (Form r M)) (n0 : ℕ)
    (rest : List ℕ → Tree r M) {t : ℕ}
    (h : ∀ as, HasDepth (rest as) t) :
    HasDepth (seqRoundAux qs n0 rest) (t + qs.length) := by
  induction qs generalizing t rest with
  | nil => simpa [seqRoundAux] using h []
  | cons q qs ih =>
    have hcont : ∀ b, HasDepth (seqRoundAux qs n0
        (fun as => rest (mapAns n0 b :: as))) (t + qs.length) := by
      intro b
      apply ih
      intro as
      exact h (mapAns n0 b :: as)
    simpa [seqRoundAux, Nat.add_assoc] using
      (HasDepth.node q (fun b => seqRoundAux qs n0
        (fun as => rest (mapAns n0 b :: as))) (t + qs.length) hcont)

theorem seqTree_hasDepth {r M m : ℕ} :
    ∀ {T : ℕ} (A : PTree r M m T) (n0 : ℕ), HasDepth (seqTree A n0) (m * T)
  | _, .leaf g, _ => HasDepth.leaf g _
  | T + 1, .node q k, n0 => by
      have hcont : ∀ as : List ℕ,
          HasDepth (seqTree (k (fun i => as.getD i.val 0)) (n0 + m)) (m * T) := by
        intro as
        exact seqTree_hasDepth (k (fun i => as.getD i.val 0)) (n0 + m)
      have h := seqRoundAux_hasDepth (List.ofFn q) n0
        (fun as => seqTree (k (fun i => as.getD i.val 0)) (n0 + m)) (t := m * T) hcont
      simpa [seqTree, List.length_ofFn, Nat.mul_add, Nat.mul_comm, Nat.mul_left_comm,
        Nat.mul_assoc] using h

/-- Append-map lemma for ansZ: if the first |L| entries of a larger list already give
answer a < |L|, the answer stays a; otherwise it is at least |L|.  Mapping b to b when
b<|L| and to |L| otherwise therefore recovers the answer against the prefix L. -/
theorem ansZ_append_map {r M : ℕ} (Z : Finset (ZMod r)) :
    ∀ (L U : List (Form r M)) (v : ZMod r) (n : Vec r M),
      mapAns L.length (ansZ Z (L ++ U) v n) = ansZ Z L v n := by
  intro L
  induction L with
  | nil =>
      intro U v n
      simp [mapAns, ansZ]
  | cons f L ih =>
      intro U v n
      have hlen : (f :: L).length = L.length + 1 := by simp
      by_cases hc : Coll Z v (f.eval n)
      · have h1 : ansZ Z ((f :: L) ++ U) v n = 0 := by rw [List.cons_append]; simp [ansZ, hc]
        have h2 : ansZ Z (f :: L) v n = 0 := by simp [ansZ, hc]
        rw [h1, h2]
        simp [mapAns]
      · have h1 : ansZ Z ((f :: L) ++ U) v n = ansZ Z (L ++ U) v n + 1 := by
          rw [List.cons_append]; simp [ansZ, hc]
        have h2 : ansZ Z (f :: L) v n = ansZ Z L v n + 1 := by simp [ansZ, hc]
        rw [h1, h2]
        have key := ih U v n
        have hmap : mapAns (L.length + 1) (ansZ Z (L ++ U) v n + 1)
            = mapAns L.length (ansZ Z (L ++ U) v n) + 1 := by
          unfold mapAns
          by_cases hb : ansZ Z (L ++ U) v n < L.length
          · have hb' : ansZ Z (L ++ U) v n + 1 < L.length + 1 := by omega
            simp [hb, hb']
          · have hb' : ¬ ansZ Z (L ++ U) v n + 1 < L.length + 1 := by omega
            simp [hb, hb']
        rw [hlen, hmap, key]

/-- One simulated round: the sequential answers, mapped against the pre-round prefix
of length n0, equal the simultaneous pre-round orbit answers, and the shared list has
grown by exactly the m queried forms. -/
theorem seqRoundAux_run {r M : ℕ} (Z : Finset (ZMod r)) :
    ∀ (qs : List (Form r M)) (n0 : ℕ) (rest : List ℕ → Tree r M)
      (L extra : List (Form r M)) (hl : L.length = n0) (n : Vec r M),
      runZ Z (seqRoundAux qs n0 rest) (L ++ extra) n =
        runZ Z (rest (qs.map (fun q => ansZ Z L ((q).eval n) n)))
          (L ++ extra ++ qs) n := by
  intro qs
  induction qs with
  | nil =>
      intro n0 rest L extra hl n
      simp [seqRoundAux]
  | cons q qs ih =>
      intro n0 rest L extra hl n
      have hb : mapAns n0 (ansZ Z (L ++ extra) ((q).eval n) n)
          = ansZ Z L ((q).eval n) n := by
        have h := ansZ_append_map Z L extra (q.eval n) n
        simpa [hl] using h
      have step := ih n0 (fun as => rest (mapAns n0
          (ansZ Z (L ++ extra) ((q).eval n) n) :: as)) L (extra ++ [q]) hl n
      have e1 : (L ++ extra) ++ [q] = L ++ (extra ++ [q]) := by simp
      have e2 : (L ++ (extra ++ [q])) ++ qs = L ++ (extra ++ (q :: qs)) := by
        simp [List.append_assoc]
      simpa [seqRoundAux, runZ, e1, List.map_cons, hb, List.append_assoc] using step



/-- The sequentialisation has exactly the same surviving secret set as the
round-parallel strategy. -/
theorem seqTree_run_eq {r M m : ℕ} (Z : Finset (ZMod r)) :
    ∀ {T : ℕ} (A : PTree r M m T) (n0 : ℕ) (L : List (Form r M)) (n : Vec r M),
      L.length = n0 → runZ Z (seqTree A n0) L n = parRun Z A L n := by
  intro T A
  induction A with
  | leaf g => intro n0 L n hl; rfl
  | node q k ih =>
      intro n0 L n hl
      have hrun := seqRoundAux_run Z (List.ofFn q) n0
        (fun as => seqTree (k (fun i => as.getD i.val 0)) (n0 + m))
        L [] hl n
      simp only [List.append_nil] at hrun
      have harg : (List.ofFn q).map (fun q => ansZ Z L (q.eval n) n)
          = List.ofFn (fun i : Fin m => ansZ Z L ((q i).eval n) n) := by
        simp
        funext i
        rfl
      have hlen2 : (L ++ List.ofFn q).length = n0 + m := by simp [hl]
      have hk := ih (fun i : Fin m => ansZ Z L ((q i).eval n) n) (n0 + m)
        (L ++ List.ofFn q) n hlen2
      calc
        runZ Z (seqTree (PTree.node q k) n0) L n
            = runZ Z (seqRoundAux (List.ofFn q) n0
                (fun as => seqTree (k (fun i => as.getD i.val 0)) (n0 + m)))
                L n := rfl
        _ = runZ Z ((fun as => seqTree (k (fun i => as.getD i.val 0)) (n0 + m))
                ((List.ofFn q).map (fun q => ansZ Z L (q.eval n) n)))
                (L ++ List.ofFn q) n := hrun
        _ = runZ Z (seqTree (k (fun i : Fin m => ansZ Z L ((q i).eval n) n))
                (n0 + m)) (L ++ List.ofFn q) n := by
              rw [harg]
              simp
        _ = parRun Z (k (fun i : Fin m => ansZ Z L ((q i).eval n) n))
                (L ++ List.ofFn q) n := hk
        _ = parRun Z (PTree.node q k) L n := rfl

/-- Finite total-work bound for m round-parallel processors with T rounds each. -/
theorem par_totalZ {r M m : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : PTree r M m T) :
    (Finset.univ.filter (fun n : Vec r M => parRun Z A [] n = n)).card
      ≤ Uk Z.card (m * T) M 0 := by
  have hd : HasDepth (seqTree A 0) (m * T) := seqTree_hasDepth A 0
  have ht := totalZ Z (m * T) (seqTree A 0) hd
  have hset : (Finset.univ.filter (fun n : Vec r M => parRun Z A [] n = n))
      = (Finset.univ.filter (fun n : Vec r M => runZ Z (seqTree A 0) [] n = n)) := by
    ext n
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    rw [seqTree_run_eq Z A 0 [] n (by simp)]
  rw [hset]
  exact ht

/-- Work form: the m*T query slots also bound success. -/
theorem par_work_bound {r M m : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : PTree r M m T) :
    (Finset.univ.filter (fun n : Vec r M => parRun Z A [] n = n)).card
      ≤ Uk Z.card (totalWork m T) M 0 := by
  simpa [totalWork] using par_totalZ Z T A

/-- Elapsed-time/query lower bound (M=1 secret domain, closed-form consequence):
if K secrets are solved, then `2K + |Z| m T ≤ 2 + |Z| (m T)^2`. -/
theorem par_time_lower_M1 {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (m T : ℕ)
    (A : PTree r 1 m T) :
    2 * (Finset.univ.filter (fun n : Vec r 1 => parRun Z A [] n = n)).card
        + Z.card * (m * T) ≤ 2 + Z.card * (m * T) * (m * T) := by
  have h := par_totalZ Z T A
  have hu := Uk_M1 Z.card (m * T) 0
  nlinarith [h, hu]

/-- Sequential specialisation (m=1): recovers the S-01498 orbit-equality bound. -/
theorem par_totalZ_one {r M : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : PTree r M 1 T) :
    (Finset.univ.filter (fun n : Vec r M => parRun Z A [] n = n)).card
      ≤ Uk Z.card T M 0 := by
  simpa using par_totalZ Z T A

/-- G6 specialisation: |Z|=6 gives the order-6 orbit bound.  (With T=t+2
queries, `Uk 6 T 1 0 = 1 + 6*choose(T,2)` equals `6*choose(t+2,2)+1`.) -/
theorem par_G6_bound {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 6)
    (m T : ℕ) (A : PTree r 1 m T) :
    (Finset.univ.filter (fun n : Vec r 1 => parRun Z A [] n = n)).card
      ≤ Uk 6 (m * T) 1 0 := by
  have h := par_totalZ Z T A
  simpa [hZ] using h

/-- Small-r arithmetic sanity: with 1 processor and 1 query, Uk 6 1 1 0 = 1;
with total query budget 2, Uk 6 2 1 0 = 7 (the G6 orbit count). -/
example : Uk 6 1 1 0 = 1 := by norm_num [Uk]
example : Uk 6 2 1 0 = 7 := by norm_num [Uk]


/-! ### Non-uniform advice (T-1287/R22.1)

A strategy family for `S` classical advice bits is a function from the
`2^S` advice strings (represented by `Fin (2^S)`) to deterministic depth-`T`
G6-orbit comparison trees.  The secret is uniform in `Vec r M` (`M=1` is the
ECDLP scalar).  The union bound over advice strings gives the finite
K(S,T) bound. This is an upper bound, not a claim that it is tight.
-/

def Strategy (r M S : ℕ) := Fin (2 ^ S) → Tree r M

def AdviceWin {r M S : ℕ} (Z : Finset (ZMod r)) (A : Strategy r M S) (n : Vec r M) : Prop :=
  ∃ a : Fin (2 ^ S), runZ Z (A a) [] n = n

/-- Every fixed advice string is a depth-T adaptive orbit-equality tree; the
union over the 2^S strings contributes at most 2^S * Uk bound many secrets. -/
theorem advice_bound {r M S : ℕ} [Fact r.Prime] (Z : Finset (ZMod r))
    (A : Strategy r M S) (T : ℕ) (hA : ∀ a, HasDepth (A a) T) :
    (Finset.univ.filter (fun n : Vec r M => AdviceWin Z A n)).card
      ≤ 2 ^ S * Uk Z.card T M 0 := by
  classical
  let W : Fin (2 ^ S) → Finset (Vec r M) := fun a =>
    Finset.univ.filter (fun n => runZ Z (A a) [] n = n)
  have hsub :
      (Finset.univ.filter (fun n : Vec r M => AdviceWin Z A n)).card
        ≤ (Finset.univ.biUnion (fun a : Fin (2 ^ S) => W a)).card := by
    apply Finset.card_le_card
    intro n hn
    obtain ⟨_, hwin⟩ := Finset.mem_filter.mp hn
    obtain ⟨a, ha⟩ := hwin
    exact Finset.mem_biUnion.mpr ⟨a, Finset.mem_univ a,
      Finset.mem_filter.mpr ⟨Finset.mem_univ n, ha⟩⟩
  calc
    (Finset.univ.filter (fun n : Vec r M => AdviceWin Z A n)).card
        ≤ (Finset.univ.biUnion (fun a : Fin (2 ^ S) => W a)).card := hsub
    _ ≤ ∑ a : Fin (2 ^ S), (W a).card := Finset.card_biUnion_le
    _ ≤ ∑ a : Fin (2 ^ S), Uk Z.card T M 0 := by
      apply Finset.sum_le_sum
      intro a _
      simpa [W] using totalZ Z T (A a) (hA a)
    _ = 2 ^ S * Uk Z.card T M 0 := by
      simp [Finset.sum_const]

/-- S = 0 specializes exactly to the R21.1 fixed tree bound (M=1). -/
theorem advice_zero_bound {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r))
    (A : Strategy r 1 0) (T : ℕ) (hA : ∀ a, HasDepth (A a) T) :
    (Finset.univ.filter (fun n : Vec r 1 => AdviceWin Z A n)).card
      ≤ Uk Z.card T 1 0 := by
  simpa using (advice_bound Z A T hA)

/-- G6 specialization: |Z|=6 gives the order-6 orbit counting bound with
2^S advice strings. -/
theorem advice_G6_bound {r S : ℕ} [Fact r.Prime] (Z : Finset (ZMod r))
    (hZ : Z.card = 6) (A : Strategy r 1 S) (T : ℕ) (hA : ∀ a, HasDepth (A a) T) :
    (Finset.univ.filter (fun n : Vec r 1 => AdviceWin Z A n)).card
      ≤ 2 ^ S * Uk 6 T 1 0 := by
  simpa [hZ] using (advice_bound Z A T hA)

/-- The finite probability bound for a uniform secret in `Vec r 1`. -/
theorem advice_probability_bound {r S : ℕ} [Fact r.Prime] (Z : Finset (ZMod r))
    (hZ : Z.card = 6) (A : Strategy r 1 S) (T : ℕ) (hA : ∀ a, HasDepth (A a) T) :
    ((Finset.univ.filter (fun n : Vec r 1 => AdviceWin Z A n)).card : ℚ) / r
      ≤ ((2 ^ S * Uk 6 T 1 0 : ℕ) : ℚ) / r := by
  exact div_le_div_of_nonneg_right (by exact_mod_cast advice_G6_bound Z hZ A T hA) (by positivity)

/-- The finite counting coefficient K(S,T)=2^S * Uk 6 T 1 0. -/
def adviceK (S T : ℕ) : ℕ := 2 ^ S * Uk 6 T 1 0

/-- Explicit specialization examples: with one advice bit and one query the
bound is 2/ r; S=0,T=2 gives 7/r (the G6 orbit count of S-01498/R21.1). -/
example : adviceK 1 1 = 2 := by norm_num [adviceK, Uk]
example : adviceK 0 2 = 7 := by norm_num [adviceK, Uk]


end AllM

/-! ## T-1359: s-bit-seeded generic-group strategies (seed counting) -/

namespace AllM

/-- The two initial forms: P has value 1 and Q has value n. -/
def initPQ (r : ℕ) : List (Form r 1) :=
  [⟨1, fun _ : Fin 1 => (0 : ZMod r)⟩,
   ⟨0, fun _ : Fin 1 => (1 : ZMod r)⟩]

/-- The trivial equality-orbit set {1}. -/
def ZOne (r : ℕ) : Finset (ZMod r) := {1}

/-- A constant vector = 1; the scalar secret n=1. -/
def oneSecret (r : ℕ) : Vec r 1 := fun _ : Fin 1 => (1 : ZMod r)

theorem two_mul_choose_two_aux (m : ℕ) : 2 * m.choose 2 + m = m * m := by
  induction m with
  | zero => simp
  | succ m ih =>
      rw [Nat.choose_succ_succ, Nat.choose_one_right]
      nlinarith

/-- Closed form for the initial-list m=2 single-tree count. -/
theorem Uk_one_two (T : ℕ) : Uk 1 T 1 2 = (T + 2).choose 2 := by
  have h := Uk_M1 1 T 2
  have hc := two_mul_choose_two_aux (T + 2)
  nlinarith

/-- Each deterministic depth-T tree with initial labels P,Q solves at most
`C(T+2,2)` secrets (the Shoup collision count for the T queries plus P,Q). -/
theorem tree_success_shoup {r : ℕ} [Fact r.Prime] (A : Tree r 1) (T : ℕ)
    (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : Vec r 1 => runZ (ZOne r) A (initPQ r) n = n)).card
      ≤ (T + 2).choose 2 := by
  classical
  have hfl : InFlat 1 ((Finset.univ : Finset (Vec r 1)) : Set (Vec r 1)) := by
    refine ⟨0, fun i => Pi.single i 1, fun n _ => ⟨n, ?_⟩⟩
    funext k
    fin_cases k <;> simp [Pi.single_apply]
  have h := mainZ (Z := ZOne r) T A (initPQ r) 1 Finset.univ hA hfl
  have hz : (ZOne r).card = 1 := by simp [ZOne]
  have hl : (initPQ r).length = 2 := by simp [initPQ]
  rw [hz, hl, Uk_one_two] at h
  exact h

/-- Success set of an s-bit-seeded family: set n=1 (the free initial P=Q check)
or one of the 2^s depth-T trees solves n through the comparison transcript. -/
def SeedWin {r : ℕ} (S : ℕ) (A : Strategy r 1 S) (n : Vec r 1) : Prop :=
  n = oneSecret r ∨
    ∃ a : Fin (2 ^ S), runZ (ZOne r) (A a) (initPQ r) n = n

/-- The counting step: union over the at most 2^S seeded deterministic trees. -/
theorem seed_success_card_le {r : ℕ} [Fact r.Prime] (S T : ℕ)
    (A : Strategy r 1 S) (hA : ∀ a, HasDepth (A a) T) :
    (Finset.univ.filter (fun n : Vec r 1 => SeedWin S A n)).card
      ≤ 1 + 2 ^ S * (T + 2).choose 2 := by
  classical
  let W : Fin (2 ^ S) → Finset (Vec r 1) := fun a =>
    Finset.univ.filter (fun n => runZ (ZOne r) (A a) (initPQ r) n = n)
  have hsub :
      (Finset.univ.filter (fun n : Vec r 1 => SeedWin S A n)).card
        ≤ (insert (oneSecret r) (Finset.univ.biUnion W)).card := by
    apply Finset.card_le_card
    intro n hn
    have hn' := (Finset.mem_filter.mp hn).2
    rw [Finset.mem_insert]
    rcases hn' with h | ⟨a, ha⟩
    · left; exact h
    · right
      exact Finset.mem_biUnion.mpr ⟨a, Finset.mem_univ _, by
        rw [Finset.mem_filter]
        exact ⟨Finset.mem_univ n, ha⟩⟩
  have hinsert := Finset.card_insert_le (oneSecret r) (Finset.univ.biUnion W)
  have hbi : (Finset.univ.biUnion W).card ≤ ∑ a : Fin (2 ^ S), (W a).card :=
    Finset.card_biUnion_le
  have hsum : (∑ a : Fin (2 ^ S), (W a).card) ≤
      ∑ _a : Fin (2 ^ S), (T + 2).choose 2 := by
    apply Finset.sum_le_sum
    intro a _
    simpa [W] using tree_success_shoup (A a) T (hA a)
  calc
    (Finset.univ.filter (fun n : Vec r 1 => SeedWin S A n)).card
        ≤ (insert (oneSecret r) (Finset.univ.biUnion W)).card := hsub
    _ ≤ (Finset.univ.biUnion W).card + 1 := hinsert
    _ ≤ (∑ a : Fin (2 ^ S), (W a).card) + 1 := Nat.add_le_add_right hbi 1
    _ ≤ (∑ _a : Fin (2 ^ S), (T + 2).choose 2) + 1 := Nat.add_le_add_right hsum 1
    _ = 1 + 2 ^ S * (T + 2).choose 2 := by
      simp [Finset.sum_const]
      omega

/-- The simpler form `2^s * (1 + C(T+2,2))` (valid for every s, including s=0). -/
theorem seed_success_card_le_simple {r : ℕ} [Fact r.Prime] (S T : ℕ)
    (A : Strategy r 1 S) (hA : ∀ a, HasDepth (A a) T) :
    (Finset.univ.filter (fun n : Vec r 1 => SeedWin S A n)).card
      ≤ 2 ^ S * (1 + (T + 2).choose 2) := by
  have h := seed_success_card_le S T A hA
  have hp : (1 : ℕ) ≤ 2 ^ S := Nat.one_le_two_pow
  nlinarith

/-- Success-probability upper bound for a uniform secret in Z/rZ. -/
theorem seed_probability_bound {r : ℕ} [Fact r.Prime] (S T : ℕ)
    (A : Strategy r 1 S) (hA : ∀ a, HasDepth (A a) T) :
    (((Finset.univ.filter (fun n : Vec r 1 => SeedWin S A n)).card : ℕ) : ℚ) / (r : ℚ)
      ≤ ((2 ^ S * (1 + (T + 2).choose 2) : ℕ) : ℚ) / (r : ℚ) := by
  exact div_le_div_of_nonneg_right (by exact_mod_cast seed_success_card_le_simple S T A hA) (by positivity)

/-- The explicit formula used for the small-r table. -/
def seedBound (S T : ℕ) : ℕ := 2 ^ S * (1 + (T + 2).choose 2)

/-- Small-r numeric instances: values of `seedBound S T` and comparisons to r. -/
theorem small_instances :
    seedBound 0 1 = 4 ∧ seedBound 1 1 = 8 ∧ seedBound 1 2 = 14 ∧
    seedBound 2 2 = 28 ∧ seedBound 1 3 = 22 ∧ seedBound 4 4 = 256 ∧
    seedBound 0 2 = 7 := by
  decide

example : seedBound 1 2 ≤ 31 ∧ seedBound 2 2 ≤ 31 ∧
    seedBound 1 3 ≤ 101 ∧ seedBound 4 4 ≤ 1009 := by
  decide
