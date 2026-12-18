import Mathlib

open scoped BigOperators Classical
open Finset Polynomial

/-!
# T-1318 (R26.1): Finite Adaptive Degree-`d` Generic-Group Lower Bound with Free `G_6` Orbit Equality

This standalone Lean 4 + Mathlib file proves the finite adaptive comparison-only generic-group
lower bound for auxiliary-input (Cheon / Brown-Gallant) power-DL on prime-order curves with
an order-`|Z|` automorphism orbit-equality oracle (`|Z| = 6` for `j = 0` CM curves):

1. Queries are univariate polynomials `f ∈ (ZMod r)[X]` of degree `≤ d` (modeling `Z/rZ`-linear
   combinations of auxiliary power points `P, [n]P, ..., [n^d]P`).
2. At each step, the orbit-equality oracle `ansZ Z L (q.eval n) n` returns the index of the
   first prior handle `f ∈ L` such that `∃ ζ ∈ Z, q.eval n = ζ * f.eval n` (or `L.length`
   if no prior handle collides in the `Z`-orbit).
3. Using `Polynomial.card_roots` over the prime field `ZMod r`, every non-identical polynomial
   pair collides on at most `|Z| * d` secrets (`card_orbit_coll_le`).
4. By exact adaptive decision-tree induction (handling both trivial polynomial identities
   `q = ζ * f_j` via minimal-index truncation and non-identical queries uniformly), any
   depth-`T` adaptive strategy recovers at most `|Z| * d * Nat.choose T 2 + 1` secrets
   (`cheon_orbit_bound`).
5. Specializations:
   - `j = 0` CM `G_6` case (`|Z| = 6`): `≤ 6 * d * Nat.choose T 2 + 1` (`cheon_G6_bound`).
   - Exact-equality general-curve case (`|Z| = 1`): `≤ d * Nat.choose T 2 + 1` (`cheon_general_bound`).
   - Linear no-auxiliary-input case (`d = 1`): `≤ |Z| * Nat.choose T 2 + 1` (`linear_orbit_bound`).
   - Classical Shoup case (`|Z| = 1, d = 1`): `≤ Nat.choose T 2 + 1` (`shoup_classical_bound`).
   - Quadratic query lower bound: `2 * K + |Z| * d * T ≤ 2 + |Z| * d * T * T` (`cheon_quadratic_lower`).

Auxiliary-input `Ω(sqrt(r / (6*d)))` barrier only; no `o(sqrt r)` claim for standard ECDLP.
-/

namespace CheonOrbitBarrier

/-- A univariate polynomial query over `ZMod r` of degree at most `d`. -/
structure PolyQuery (r d : ℕ) where
  poly : Polynomial (ZMod r)
  deg_le : poly.natDegree ≤ d

/-- Evaluate a polynomial query at secret scalar `n : ZMod r`. -/
def PolyQuery.eval {r d : ℕ} (q : PolyQuery r d) (n : ZMod r) : ZMod r :=
  q.poly.eval n

/-- Orbit-equality predicate: `v` lies in the `Z`-orbit of `w`. -/
def Coll {r : ℕ} (Z : Finset (ZMod r)) (v w : ZMod r) : Prop :=
  ∃ ζ ∈ Z, v = ζ * w

/-- Index of the first held query in `L` whose evaluation is in the `Z`-orbit of `v`,
or `L.length` if no collision occurs. -/
noncomputable def ansZ {r d : ℕ} (Z : Finset (ZMod r)) :
    List (PolyQuery r d) → ZMod r → ZMod r → ℕ
  | [], _, _ => 0
  | f :: L, v, n => if Coll Z v (f.eval n) then 0 else ansZ Z L v n + 1

/-- Adaptive comparison-only decision tree issuing degree-`≤ d` polynomial queries. -/
inductive PTree (r d : ℕ) : Type
  | leaf (g : ZMod r) : PTree r d
  | node (q : PolyQuery r d) (k : ℕ → PTree r d) : PTree r d

/-- Depth bound predicate: every root-to-leaf path issues at most `t` queries. -/
inductive HasDepth {r d : ℕ} : PTree r d → ℕ → Prop
  | leaf (g : ZMod r) (t : ℕ) : HasDepth (PTree.leaf g) t
  | node (q : PolyQuery r d) (k : ℕ → PTree r d) (t : ℕ)
      (hk : ∀ a, HasDepth (k a) t) : HasDepth (PTree.node q k) (t + 1)

/-- Execute an adaptive tree `A` starting from held query list `L` on secret `n`. -/
noncomputable def runZ {r d : ℕ} (Z : Finset (ZMod r)) :
    PTree r d → List (PolyQuery r d) → ZMod r → ZMod r
  | PTree.leaf g, _, _ => g
  | PTree.node q k, L, n => runZ Z (k (ansZ Z L (q.eval n) n)) (L ++ [q]) n

/-! ### Oracle Index Properties -/

theorem ansZ_le_length {r d : ℕ} (Z : Finset (ZMod r)) (L : List (PolyQuery r d))
    (v n : ZMod r) :
    ansZ Z L v n ≤ L.length := by
  induction L with
  | nil => simp [ansZ]
  | cons f L ih =>
      simp only [ansZ, List.length_cons]
      split_ifs <;> omega

theorem ansZ_eq_coll {r d : ℕ} (Z : Finset (ZMod r)) (L : List (PolyQuery r d))
    (v n : ZMod r) (a : ℕ) (h : ansZ Z L v n = a) (ha : a < L.length) :
    Coll Z v ((L.get ⟨a, ha⟩).eval n) := by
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

theorem ansZ_le_of_coll {r d : ℕ} (Z : Finset (ZMod r)) (L : List (PolyQuery r d))
    (v n : ZMod r) (j : ℕ) (hj : j < L.length) (h : Coll Z v ((L.get ⟨j, hj⟩).eval n)) :
    ansZ Z L v n ≤ j := by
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

/-! ### Degree-`d` Polynomial Root-Counting Lemma over `ZMod r` -/

/-- A nonzero polynomial of degree `≤ d` over the prime field `ZMod r` vanishes on at most `d`
elements of `ZMod r`. -/
theorem card_eval_zero_le {r d : ℕ} [Fact r.Prime] (h : Polynomial (ZMod r))
    (h0 : h ≠ 0) (hdeg : h.natDegree ≤ d) :
    (Finset.univ.filter (fun n : ZMod r => h.eval n = 0)).card ≤ d := by
  have hsub : (Finset.univ.filter (fun n : ZMod r => h.eval n = 0)).val ⊆ h.roots := by
    intro n hn
    rw [Finset.mem_val, Finset.mem_filter] at hn
    exact (Polynomial.mem_roots h0).mpr hn.2
  have hcard : (Finset.univ.filter (fun n : ZMod r => h.eval n = 0)).card ≤ h.roots.card := by
    have hnd : (Finset.univ.filter (fun n : ZMod r => h.eval n = 0)).val.Nodup :=
      (Finset.univ.filter (fun n : ZMod r => h.eval n = 0)).nodup
    exact Multiset.card_le_card ((Multiset.le_iff_subset hnd).mpr hsub)
  exact hcard.trans (Polynomial.card_roots' h |>.trans hdeg)

/-- If `q.poly ≠ C ζ * f.poly`, then `q.eval n = ζ * f.eval n` holds for at most `d` secrets. -/
theorem card_single_unit_coll_le {r d : ℕ} [Fact r.Prime]
    (q f : PolyQuery r d) (ζ : ZMod r) (hne : q.poly ≠ Polynomial.C ζ * f.poly) :
    (Finset.univ.filter (fun n : ZMod r => q.eval n = ζ * f.eval n)).card ≤ d := by
  let h : Polynomial (ZMod r) := q.poly - Polynomial.C ζ * f.poly
  have h0 : h ≠ 0 := sub_ne_zero.mpr hne
  have hdeg_mul : (Polynomial.C ζ * f.poly).natDegree ≤ d :=
    (Polynomial.natDegree_C_mul_le ζ f.poly).trans f.deg_le
  have hdeg : h.natDegree ≤ d :=
    (Polynomial.natDegree_sub_le _ _).trans (max_le q.deg_le hdeg_mul)
  have heq : Finset.univ.filter (fun n : ZMod r => q.eval n = ζ * f.eval n) =
      Finset.univ.filter (fun n : ZMod r => h.eval n = 0) := by
    ext n
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    change q.poly.eval n = ζ * f.poly.eval n ↔ (q.poly - Polynomial.C ζ * f.poly).eval n = 0
    simp [sub_eq_zero]
  rw [heq]
  exact card_eval_zero_le h h0 hdeg

/-- If `q.poly` is not a `Z`-unit multiple of `f.poly`, then `q` and `f` collide in the `Z`-orbit
on at most `|Z| * d` secrets. -/
theorem card_orbit_coll_le {r d : ℕ} [Fact r.Prime] (Z : Finset (ZMod r))
    (q f : PolyQuery r d) (hne : ∀ ζ ∈ Z, q.poly ≠ Polynomial.C ζ * f.poly) :
    (Finset.univ.filter (fun n : ZMod r => Coll Z (q.eval n) (f.eval n))).card ≤ Z.card * d := by
  have hsub : Finset.univ.filter (fun n : ZMod r => Coll Z (q.eval n) (f.eval n)) ⊆
      Z.biUnion (fun ζ => Finset.univ.filter (fun n : ZMod r => q.eval n = ζ * f.eval n)) := by
    intro n hn
    rw [Finset.mem_filter] at hn
    rcases hn.2 with ⟨ζ, hζ, heq⟩
    exact Finset.mem_biUnion.mpr ⟨ζ, hζ, by simp [heq]⟩
  calc
    (Finset.univ.filter (fun n : ZMod r => Coll Z (q.eval n) (f.eval n))).card
        ≤ (Z.biUnion (fun ζ =>
            Finset.univ.filter (fun n : ZMod r => q.eval n = ζ * f.eval n))).card :=
          Finset.card_le_card hsub
    _ ≤ ∑ ζ ∈ Z, (Finset.univ.filter (fun n : ZMod r => q.eval n = ζ * f.eval n)).card :=
          Finset.card_biUnion_le
    _ ≤ ∑ _ζ ∈ Z, d := Finset.sum_le_sum (fun ζ hζ => card_single_unit_coll_le q f ζ (hne ζ hζ))
    _ = Z.card * d := by simp

/-! ### Exact Adaptive Recurrence and Closed Form -/

/-- Exact finite adaptive bound recurrence for orbit size `k`, degree `d`, remaining depth `t`,
and currently held query list length `m`. -/
def B (k d : ℕ) : ℕ → ℕ → ℕ
  | 0, _ => 1
  | t + 1, m => B k d t (m + 1) + k * d * m

private theorem choose_succ_two (t : ℕ) : Nat.choose (t + 1) 2 = Nat.choose t 2 + t := by
  have h : Nat.choose (t + 1) 2 = Nat.choose t 1 + Nat.choose t 2 := Nat.choose_succ_succ t 1
  rw [h, Nat.choose_one_right, Nat.add_comm]

theorem B_closed_form (k d : ℕ) :
    ∀ t m : ℕ, B k d t m = 1 + k * d * (t * m + Nat.choose t 2) := by
  intro t
  induction t with
  | zero => intro m; simp [B]
  | succ t ih =>
      intro m
      simp only [B, ih (m + 1), choose_succ_two]
      ring

theorem B_zero_m (k d T : ℕ) : B k d T 0 = k * d * Nat.choose T 2 + 1 := by
  rw [B_closed_form]
  ring

/-- Main adaptive induction: a depth-`t` tree starting from held list `L` recovers at most
`B |Z| d t L.length` secrets in `ZMod r`. -/
theorem main_cheon_bound {r d : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) :
    ∀ (t : ℕ) (A : PTree r d) (L : List (PolyQuery r d)),
      HasDepth A t →
      (Finset.univ.filter (fun n : ZMod r => runZ Z A L n = n)).card ≤
        B Z.card d t L.length := by
  intro t
  induction t with
  | zero =>
      intro A L hA
      cases hA with
      | leaf g =>
          have hsub : Finset.univ.filter (fun n : ZMod r => runZ Z (PTree.leaf g) L n = n) ⊆ {g} := by
            intro n hn
            rw [Finset.mem_filter] at hn
            have hgn : g = n := hn.2
            exact Finset.mem_singleton.mpr hgn.symm
          calc
            (Finset.univ.filter (fun n : ZMod r => runZ Z (PTree.leaf g) L n = n)).card
                ≤ ({g} : Finset (ZMod r)).card := Finset.card_le_card hsub
            _ = 1 := Finset.card_singleton g
            _ = B Z.card d 0 L.length := rfl
  | succ t ih =>
      intro A L hA
      cases hA with
      | leaf g =>
          have hsub : Finset.univ.filter (fun n : ZMod r => runZ Z (PTree.leaf g) L n = n) ⊆ {g} := by
            intro n hn
            rw [Finset.mem_filter] at hn
            have hgn : g = n := hn.2
            exact Finset.mem_singleton.mpr hgn.symm
          have h1 : 1 ≤ B Z.card d (t + 1) L.length := by
            rw [B_closed_form]; omega
          calc
            (Finset.univ.filter (fun n : ZMod r => runZ Z (PTree.leaf g) L n = n)).card
                ≤ ({g} : Finset (ZMod r)).card := Finset.card_le_card hsub
            _ = 1 := Finset.card_singleton g
            _ ≤ B Z.card d (t + 1) L.length := h1
      | node q k _ hk =>
          let S := Finset.univ.filter (fun n : ZMod r => runZ Z (PTree.node q k) L n = n)
          let branch (a : ℕ) : Finset (ZMod r) :=
            S.filter (fun n => ansZ Z L (q.eval n) n = a)
          -- For any branch `a`, `branch a` is bounded by the inductive hypothesis on `k a`
          have hbranch_ih : ∀ a : ℕ, (branch a).card ≤ B Z.card d t (L.length + 1) := by
            intro a
            have hsub : branch a ⊆
                Finset.univ.filter (fun n : ZMod r => runZ Z (k a) (L ++ [q]) n = n) := by
              intro n hn
              rw [Finset.mem_filter] at hn
              have hS := hn.1
              have ha_eq : ansZ Z L (q.eval n) n = a := hn.2
              rw [Finset.mem_filter] at hS
              have hrun : runZ Z (PTree.node q k) L n = n := hS.2
              simp only [runZ, ha_eq] at hrun
              exact Finset.mem_filter.mpr ⟨Finset.mem_univ n, hrun⟩
            have hlen : (L ++ [q]).length = L.length + 1 := by simp
            calc
              (branch a).card
                  ≤ (Finset.univ.filter (fun n : ZMod r => runZ Z (k a) (L ++ [q]) n = n)).card :=
                    Finset.card_le_card hsub
              _ ≤ B Z.card d t (L ++ [q]).length := ih (k a) (L ++ [q]) (hk a)
              _ = B Z.card d t (L.length + 1) := by rw [hlen]
          -- For any index `a < L.length` where `q` is not a `Z`-unit multiple of `L[a]`,
          -- `branch a` has cardinality at most `|Z| * d`.
          have hbranch_coll : ∀ (a : ℕ) (ha : a < L.length),
              (∀ ζ ∈ Z, q.poly ≠ Polynomial.C ζ * (L.get ⟨a, ha⟩).poly) →
              (branch a).card ≤ Z.card * d := by
            intro a ha hne
            have hsub : branch a ⊆
                Finset.univ.filter (fun n : ZMod r => Coll Z (q.eval n) ((L.get ⟨a, ha⟩).eval n)) := by
              intro n hn
              simp only [branch, Finset.mem_filter, Finset.mem_univ, true_and] at hn ⊢
              exact ansZ_eq_coll Z L (q.eval n) n a hn.2 ha
            exact (Finset.card_le_card hsub).trans (card_orbit_coll_le Z q (L.get ⟨a, ha⟩) hne)
          -- Split on whether `q.poly` matches `C ζ * L[j].poly` for some `j < L.length, ζ ∈ Z`
          by_cases hid : ∃ j : ℕ, ∃ hj : j < L.length, ∃ ζ ∈ Z, q.poly = Polynomial.C ζ * (L.get ⟨j, hj⟩).poly
          · -- Case 1: Let `j₀` be the minimal index with an exact polynomial identity
            let j₀ := Nat.find hid
            have hj₀_spec := Nat.find_spec hid
            rcases hj₀_spec with ⟨hj₀_lt, ζ₀, hζ₀, hpoly₀⟩
            have hj₀_min : ∀ a < j₀, ∀ (ha : a < L.length), ∀ ζ ∈ Z,
                q.poly ≠ Polynomial.C ζ * (L.get ⟨a, ha⟩).poly := by
              intro a ha_lt ha ζ hζ heq
              have : ∃ hj : a < L.length, ∃ ζ ∈ Z, q.poly = Polynomial.C ζ * (L.get ⟨a, hj⟩).poly :=
                ⟨ha, ζ, hζ, heq⟩
              exact Nat.find_min hid ha_lt this
            -- Every `n ∈ S` satisfies `ansZ Z L (q.eval n) n ≤ j₀`
            have hle_j₀ : ∀ n ∈ S, ansZ Z L (q.eval n) n ≤ j₀ := by
              intro n _
              have hcoll : Coll Z (q.eval n) ((L.get ⟨j₀, hj₀_lt⟩).eval n) := by
                refine ⟨ζ₀, hζ₀, ?_⟩
                change q.poly.eval n = ζ₀ * (L.get ⟨j₀, hj₀_lt⟩).poly.eval n
                rw [hpoly₀, Polynomial.eval_mul, Polynomial.eval_C]
              exact ansZ_le_of_coll Z L (q.eval n) n j₀ hj₀_lt hcoll
            have hcov : S ⊆ (Finset.range (j₀ + 1)).biUnion branch := by
              intro n hn
              refine Finset.mem_biUnion.mpr ⟨ansZ Z L (q.eval n) n, ?_, ?_⟩
              · rw [Finset.mem_range]; have := hle_j₀ n hn; omega
              · simp [branch, hn]
            have hsum : ∑ a ∈ Finset.range j₀, (branch a).card ≤ j₀ * (Z.card * d) := by
              calc
                ∑ a ∈ Finset.range j₀, (branch a).card
                    ≤ ∑ _a ∈ Finset.range j₀, (Z.card * d) := by
                      apply Finset.sum_le_sum
                      intro a ha
                      rw [Finset.mem_range] at ha
                      exact hbranch_coll a (lt_trans ha hj₀_lt) (hj₀_min a ha (lt_trans ha hj₀_lt))
                _ = j₀ * (Z.card * d) := by simp
            calc
              S.card ≤ ((Finset.range (j₀ + 1)).biUnion branch).card := Finset.card_le_card hcov
              _ ≤ ∑ a ∈ Finset.range (j₀ + 1), (branch a).card := Finset.card_biUnion_le
              _ = (∑ a ∈ Finset.range j₀, (branch a).card) + (branch j₀).card :=
                    Finset.sum_range_succ _ _
              _ ≤ j₀ * (Z.card * d) + B Z.card d t (L.length + 1) :=
                    Nat.add_le_add hsum (hbranch_ih j₀)
              _ ≤ L.length * (Z.card * d) + B Z.card d t (L.length + 1) :=
                    Nat.add_le_add_right (Nat.mul_le_mul_right _ (le_of_lt hj₀_lt)) _
              _ = B Z.card d (t + 1) L.length := by simp only [B]; ring
          · -- Case 2: No index `j < L.length` has an exact polynomial identity
            have hno_id : ∀ (a : ℕ) (ha : a < L.length), ∀ ζ ∈ Z,
                q.poly ≠ Polynomial.C ζ * (L.get ⟨a, ha⟩).poly := by
              intro a ha ζ hζ heq
              exact hid ⟨a, ha, ζ, hζ, heq⟩
            have hcov : S ⊆ (Finset.range (L.length + 1)).biUnion branch := by
              intro n hn
              refine Finset.mem_biUnion.mpr ⟨ansZ Z L (q.eval n) n, ?_, ?_⟩
              · rw [Finset.mem_range]; have := ansZ_le_length Z L (q.eval n) n; omega
              · simp [branch, hn]
            have hsum : ∑ a ∈ Finset.range L.length, (branch a).card ≤ L.length * (Z.card * d) := by
              calc
                ∑ a ∈ Finset.range L.length, (branch a).card
                    ≤ ∑ _a ∈ Finset.range L.length, (Z.card * d) := by
                      apply Finset.sum_le_sum
                      intro a ha
                      rw [Finset.mem_range] at ha
                      exact hbranch_coll a ha (hno_id a ha)
                _ = L.length * (Z.card * d) := by simp
            calc
              S.card ≤ ((Finset.range (L.length + 1)).biUnion branch).card := Finset.card_le_card hcov
              _ ≤ ∑ a ∈ Finset.range (L.length + 1), (branch a).card := Finset.card_biUnion_le
              _ = (∑ a ∈ Finset.range L.length, (branch a).card) + (branch L.length).card :=
                    Finset.sum_range_succ _ _
              _ ≤ L.length * (Z.card * d) + B Z.card d t (L.length + 1) :=
                    Nat.add_le_add hsum (hbranch_ih L.length)
              _ = B Z.card d (t + 1) L.length := by simp only [B]; ring

/-! ### Main Theorems & Specializations -/

/-- **General Adaptive Degree-`d` Orbit-Equality Bound**: any depth-`T` adaptive solver issuing
degree-`≤ d` polynomial queries with free `Z`-orbit equality solves at most
`|Z| * d * C(T, 2) + 1` secrets in `ZMod r`. -/
theorem cheon_orbit_bound {r d : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : PTree r d) (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card ≤
      Z.card * d * Nat.choose T 2 + 1 := by
  have h := main_cheon_bound Z T A [] hA
  simpa [B_zero_m] using h

/-- **`j = 0` CM `G_6` Specialization (`|Z| = 6`)**: `≤ 6 * d * C(T, 2) + 1`. -/
theorem cheon_G6_bound {r d : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 6)
    (T : ℕ) (A : PTree r d) (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card ≤
      6 * d * Nat.choose T 2 + 1 := by
  have h := cheon_orbit_bound Z T A hA
  simpa [hZ] using h

/-- **General-Curve Exact-Equality Specialization (`|Z| = 1`)**: Cheon / Brown-Gallant
auxiliary-input barrier `≤ d * C(T, 2) + 1`. -/
theorem cheon_general_bound {r d : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 1)
    (T : ℕ) (A : PTree r d) (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card ≤
      d * Nat.choose T 2 + 1 := by
  have h := cheon_orbit_bound Z T A hA
  simpa [hZ] using h

/-- **No-Auxiliary-Input Linear Specialization (`d = 1`)**: recovers the `|Z| * C(T, 2) + 1`
orbit-equality generic-group bound. -/
theorem linear_orbit_bound {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : PTree r 1) (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card ≤
      Z.card * Nat.choose T 2 + 1 := by
  have h := cheon_orbit_bound Z T A hA
  simpa using h

/-- **Classical Shoup Specialization (`|Z| = 1, d = 1`)**: `≤ C(T, 2) + 1`. -/
theorem shoup_classical_bound {r : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (hZ : Z.card = 1)
    (T : ℕ) (A : PTree r 1) (hA : HasDepth A T) :
    (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card ≤
      Nat.choose T 2 + 1 := by
  have h := cheon_orbit_bound Z T A hA
  simpa [hZ] using h

/-- **Quadratic Query Lower Bound Form**: if `K` secrets are recovered, then
`2 * K + |Z| * d * T ≤ 2 + |Z| * d * T^2` (hence `T = Ω(sqrt(K / (|Z| * d)))`). -/
theorem cheon_quadratic_lower {r d : ℕ} [Fact r.Prime] (Z : Finset (ZMod r)) (T : ℕ)
    (A : PTree r d) (hA : HasDepth A T) :
    2 * (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card +
        Z.card * d * T ≤
      2 + Z.card * d * (T * T) := by
  have h := cheon_orbit_bound Z T A hA
  have h2c : ∀ n : ℕ, 2 * Nat.choose n 2 + n = n * n := by
    intro n
    induction n with
    | zero => simp
    | succ t ih =>
        calc
          2 * Nat.choose (t + 1) 2 + (t + 1)
              = 2 * (Nat.choose t 2 + t) + (t + 1) := by rw [choose_succ_two]
          _ = (2 * Nat.choose t 2 + t) + (2 * t + 1) := by ring
          _ = t * t + (2 * t + 1) := by rw [ih]
          _ = (t + 1) * (t + 1) := by ring
  calc
    2 * (Finset.univ.filter (fun n : ZMod r => runZ Z A [] n = n)).card + Z.card * d * T
        ≤ 2 * (Z.card * d * Nat.choose T 2 + 1) + Z.card * d * T :=
          Nat.add_le_add_right (Nat.mul_le_mul_left 2 h) _
    _ = 2 + Z.card * d * (2 * Nat.choose T 2 + T) := by ring
    _ = 2 + Z.card * d * (T * T) := by rw [h2c T]

-- Kernel-checked small-(k, d, T) numeric examples
example : B 6 1 2 0 = 7 := by decide
example : B 6 3 2 0 = 19 := by decide
example : B 6 4 5 0 = 241 := by decide
example : B 1 4 5 0 = 41 := by decide
example : B 1 1 5 0 = 11 := by decide

end CheonOrbitBarrier
