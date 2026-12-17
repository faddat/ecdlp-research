import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Finset.Card
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.LinearAlgebra.Dimension.StrongRankCondition
import Mathlib.LinearAlgebra.FiniteDimensional.Defs
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Data.Rat.Defs
import Mathlib.Tactic

/-!
# Adaptive Multi-Target Exposure Barrier via Rank-Tail Induction

We formalize the unconditional adaptive multi-target ECDLP generic-group exposure bound
with cross-target wild-wild collisions (relations `b · n = c` over `F_r^M`) and optional
`S`-bit advice.

Main results (all proved without `sorry`):
1. `flatSet_card`: Every `d`-dimensional affine flat `x₀ + W ⊆ (Fin M → ZMod r)` has cardinality `r^d`.
2. `flatSet_inter_hyperplane`: Intersecting a `d`-flat with `{n | v · n = c}` yields either
   `∅`, the whole flat, or a `(d - 1)`-flat.
3. `rank_domination_subspace`: If `W` vanishes on coordinates `S`, then `S.card + finrank W ≤ M`.
4. `adaptive_rank_tail_bound`: For any depth-`P` adaptive binary hyperplane tree `t`, any
   subset `C ⊆ (Fin M → ZMod r)`, and any `k ≤ M`:
   `#{n ∈ C | solvedAtTree t n ≥ k} ≤ C(P + M, k) * r^(M - k)`.
5. `adaptive_hamming_tail_bound`: Tightened Hamming-ball leaf version (depth `P` directly):
   `#{n ∈ C | solvedAtTree t n ≥ k} ≤ C(P, k) * r^(M - k) + H_r(M, M - k) * ∑_{j < k} C(P, j)`.
6. `adaptive_advice_expected_bound` & `adaptive_advice_hamming_bound`: With `S`-bit advice
   (`2^S` adaptive trees), exact bounds on `∑ n, solvedAtTree (trees (adv n)) n`.
7. `adaptive_all_M_solved_bound`: `#{n | solved = M} ≤ min(r^M, 2^S * C(P + M, M))`.
8. `adaptive_M1_sharp`: At `M = 1, S = 0`, `∑ n, solvedAtTree t n ≤ min r (P + 1)`.
9. `adaptive_exp_potential_bound`: For all rational `λ ≥ 0`,
   `∑ n, (1 + λ)^(solvedAtTree (trees (adv n)) n) ≤ r^M + 2^S * ∑_{k=1}^M λ (1+λ)^(k-1) C(P+M, k) r^(M - k)`.
-/

open Finset BigOperators
open scoped Classical

namespace RankTailBarrier

section LinearAlgebra

variable {M r : ℕ} [Fact (Nat.Prime r)]

/-- Dot product linear functional `n ↦ ∑ j, v j * n j` on `Fin M → ZMod r`. -/
def dotMap (v : Fin M → ZMod r) : (Fin M → ZMod r) →ₗ[ZMod r] ZMod r where
  toFun n := ∑ j : Fin M, v j * n j
  map_add' x y := by simp [mul_add, Finset.sum_add_distrib]
  map_smul' a x := by
    simp only [Pi.smul_apply, smul_eq_mul, RingHom.id_apply, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    ring

/-- The affine flat `x₀ + W` as a `Finset` in `Fin M → ZMod r`. -/
noncomputable def flatSet (x₀ : Fin M → ZMod r) (W : Submodule (ZMod r) (Fin M → ZMod r)) :
    Finset (Fin M → ZMod r) :=
  Finset.univ.filter (fun n => n - x₀ ∈ W)

lemma mem_flatSet {x₀ : Fin M → ZMod r} {W : Submodule (ZMod r) (Fin M → ZMod r)}
    {n : Fin M → ZMod r} : n ∈ flatSet x₀ W ↔ n - x₀ ∈ W := by
  simp [flatSet]

/-- Cardinality of a `d`-dimensional affine flat is `r^d`. -/
theorem flatSet_card (x₀ : Fin M → ZMod r) (W : Submodule (ZMod r) (Fin M → ZMod r)) :
    (flatSet x₀ W).card = r ^ Module.finrank (ZMod r) W := by
  have hbij : (flatSet x₀ W).card = Fintype.card W := by
    rw [← Finset.card_univ]
    refine Finset.card_bij (fun n hn => ⟨n - x₀, mem_flatSet.mp hn⟩) ?_ ?_ ?_
    · intro _ _; exact Finset.mem_univ _
    · intro a _ b _ h
      have h' : a - x₀ = b - x₀ := congrArg Subtype.val h
      exact sub_left_injective h'
    · intro w _
      refine ⟨w.1 + x₀, mem_flatSet.mpr ?_, ?_⟩
      · simpa using w.2
      · ext; simp
  rw [hbij, Module.card_eq_pow_finrank (K := ZMod r) (V := W), ZMod.card]

/-- Intersecting a flat `x₀ + W` with `{n | dotMap v n = c}` is either empty,
the entire flat, or a flat of strictly smaller dimension `finrank W - 1`. -/
theorem flatSet_inter_hyperplane (x₀ : Fin M → ZMod r)
    (W : Submodule (ZMod r) (Fin M → ZMod r)) (v : Fin M → ZMod r) (c : ZMod r) :
    let H := (flatSet x₀ W).filter (fun n => dotMap v n = c)
    H = ∅ ∨ H = flatSet x₀ W ∨
      ∃ y₀ : Fin M → ZMod r,
        H = flatSet y₀ (W ⊓ LinearMap.ker (dotMap v)) ∧
        Module.finrank (ZMod r) ↥(W ⊓ LinearMap.ker (dotMap v)) + 1 =
          Module.finrank (ZMod r) W := by
  intro H
  by_cases hne : H.Nonempty
  · obtain ⟨y₀, hy₀⟩ := hne
    have hy₀_flat : y₀ ∈ flatSet x₀ W := (Finset.mem_filter.mp hy₀).1
    have hy₀_eq : dotMap v y₀ = c := (Finset.mem_filter.mp hy₀).2
    have hflat_eq : flatSet y₀ W = flatSet x₀ W := by
      ext n
      rw [mem_flatSet, mem_flatSet]
      have hyW : y₀ - x₀ ∈ W := mem_flatSet.mp hy₀_flat
      constructor
      · intro h
        have : n - x₀ = (n - y₀) + (y₀ - x₀) := by abel
        rw [this]; exact W.add_mem h hyW
      · intro h
        have : n - y₀ = (n - x₀) - (y₀ - x₀) := by abel
        rw [this]; exact W.sub_mem h hyW
    have hH_eq : H = flatSet y₀ (W ⊓ LinearMap.ker (dotMap v)) := by
      ext n
      simp only [H, Finset.mem_filter, ← hflat_eq, mem_flatSet, Submodule.mem_inf,
        LinearMap.mem_ker]
      constructor
      · rintro ⟨hnW, hdot⟩
        refine ⟨hnW, ?_⟩
        rw [map_sub, hdot, hy₀_eq, sub_self]
      · rintro ⟨hnW, hdot⟩
        refine ⟨hnW, ?_⟩
        rw [map_sub, sub_eq_zero] at hdot
        rw [hdot, hy₀_eq]
    by_cases hsub : W ≤ LinearMap.ker (dotMap v)
    · right; left
      rw [hH_eq, inf_eq_left.mpr hsub, hflat_eq]
    · right; right
      refine ⟨y₀, hH_eq, ?_⟩
      let f : W →ₗ[ZMod r] ZMod r := (dotMap v).domRestrict W
      have hex : ∃ w : W, f w ≠ 0 := by
        by_contra hall
        push_neg at hall
        apply hsub
        intro w hw
        exact LinearMap.mem_ker.mpr (hall ⟨w, hw⟩)
      obtain ⟨w₀, hw₀⟩ := hex
      have hrange_top : LinearMap.range f = ⊤ := by
        rw [Submodule.eq_top_iff']
        intro z
        refine ⟨(z * (f w₀)⁻¹) • w₀, ?_⟩
        rw [map_smul, smul_eq_mul, mul_assoc, inv_mul_cancel₀ hw₀, mul_one]
      have hrank_range : Module.finrank (ZMod r) (LinearMap.range f) = 1 := by
        rw [hrange_top, finrank_top, Module.finrank_self]
      have hker_iso : LinearMap.ker f ≃ₗ[ZMod r] ↥(W ⊓ LinearMap.ker (dotMap v)) :=
        { toFun := fun x => ⟨x.1.1, x.1.2, LinearMap.mem_ker.mpr (LinearMap.mem_ker.mp x.2)⟩
          map_add' := fun _ _ => rfl
          map_smul' := fun _ _ => rfl
          invFun := fun y => ⟨⟨y.1, y.2.1⟩, LinearMap.mem_ker.mpr (LinearMap.mem_ker.mp y.2.2)⟩
          left_inv := fun _ => rfl
          right_inv := fun _ => rfl }
      have hker_rank : Module.finrank (ZMod r) (LinearMap.ker f) =
          Module.finrank (ZMod r) ↥(W ⊓ LinearMap.ker (dotMap v)) :=
        hker_iso.finrank_eq
      have hnull := LinearMap.finrank_range_add_finrank_ker f
      rw [hrank_range, hker_rank] at hnull
      omega
  · left
    exact Finset.not_nonempty_iff_eq_empty.mp hne

/-- Rank Domination: if every `w ∈ W` vanishes on all coordinates in `S`, then
`S.card + finrank W ≤ M`. -/
theorem rank_domination_subspace (W : Submodule (ZMod r) (Fin M → ZMod r)) (S : Finset (Fin M))
    (hvan : ∀ w ∈ W, ∀ j ∈ S, w j = 0) :
    S.card + Module.finrank (ZMod r) W ≤ M := by
  let proj : (Fin M → ZMod r) →ₗ[ZMod r] ({j : Fin M // j ∈ S} → ZMod r) :=
    { toFun := fun x j => x j.1
      map_add' := fun _ _ => rfl
      map_smul' := fun _ _ => rfl }
  have hsurj : Function.Surjective proj := by
    intro y
    refine ⟨fun j => if hj : j ∈ S then y ⟨j, hj⟩ else 0, ?_⟩
    ext ⟨j, hj⟩
    simp [proj, hj]
  have hrange : LinearMap.range proj = ⊤ := LinearMap.range_eq_top.mpr hsurj
  have hWle : W ≤ LinearMap.ker proj := by
    intro w hw
    rw [LinearMap.mem_ker]
    ext ⟨j, hj⟩
    exact hvan w hw j hj
  have hnull := LinearMap.finrank_range_add_finrank_ker proj
  rw [hrange, finrank_top, Module.finrank_pi, Module.finrank_pi] at hnull
  have hcardS : Fintype.card {j : Fin M // j ∈ S} = S.card := Fintype.card_coe S
  have hcardM : Fintype.card (Fin M) = M := Fintype.card_fin M
  rw [hcardS, hcardM] at hnull
  have hle : Module.finrank (ZMod r) W ≤ Module.finrank (ZMod r) (LinearMap.ker proj) :=
    Submodule.finrank_mono hWle
  omega

end LinearAlgebra

section AdaptiveTrees

/-- Adaptive binary hyperplane query tree of depth `q` over `Fin M → ZMod r`. -/
inductive HPTree (M r : ℕ) : ℕ → Type
  | leaf (g : Fin M → ZMod r) : HPTree M r 0
  | node {q : ℕ} (v : Fin M → ZMod r) (c : ZMod r)
      (yes no : HPTree M r q) : HPTree M r (q + 1)

variable {M r : ℕ} [Fact (Nat.Prime r)]

/-- The guess vector output by tree `t` on secret `n`. -/
noncomputable def evalGuess : {q : ℕ} → HPTree M r q → (Fin M → ZMod r) → (Fin M → ZMod r)
  | 0, HPTree.leaf g, _ => g
  | _ + 1, HPTree.node v c yes no, n =>
      if dotMap v n = c then evalGuess yes n else evalGuess no n

/-- Number of targets solved by guess `g` on secret `n`. -/
noncomputable def solvedCount (g n : Fin M → ZMod r) : ℕ :=
  (Finset.univ.filter (fun j : Fin M => n j = g j)).card

/-- Number of targets solved by tree `t` on secret `n`. -/
noncomputable def solvedAtTree {q : ℕ} (t : HPTree M r q) (n : Fin M → ZMod r) : ℕ :=
  solvedCount (evalGuess t n) n

/-- Track the final subspace reached by `n` starting from `W` along tree `t`. -/
noncomputable def finalSubspace :
    {q : ℕ} → HPTree M r q → Submodule (ZMod r) (Fin M → ZMod r) →
    (Fin M → ZMod r) → Submodule (ZMod r) (Fin M → ZMod r)
  | 0, HPTree.leaf _, W, _ => W
  | _ + 1, HPTree.node v c yes no, W, n =>
      if dotMap v n = c then
        finalSubspace yes (W ⊓ LinearMap.ker (dotMap v)) n
      else
        finalSubspace no W n

@[simp] lemma finalSubspace_leaf (g : Fin M → ZMod r)
    (W : Submodule (ZMod r) (Fin M → ZMod r)) (n : Fin M → ZMod r) :
    finalSubspace (HPTree.leaf g) W n = W := rfl

@[simp] lemma finalSubspace_node {q : ℕ} (v : Fin M → ZMod r) (c : ZMod r)
    (yes no : HPTree M r q) (W : Submodule (ZMod r) (Fin M → ZMod r)) (n : Fin M → ZMod r) :
    finalSubspace (HPTree.node v c yes no) W n =
      if dotMap v n = c then
        finalSubspace yes (W ⊓ LinearMap.ker (dotMap v)) n
      else
        finalSubspace no W n := rfl

lemma finalSubspace_le {q : ℕ} (t : HPTree M r q)
    (W : Submodule (ZMod r) (Fin M → ZMod r)) (n : Fin M → ZMod r) :
    finalSubspace t W n ≤ W := by
  induction t generalizing W with
  | leaf g => exact le_rfl
  | node v c yes no ihy ihn =>
      simp only [finalSubspace]
      split_ifs
      · exact (ihy _).trans inf_le_left
      · exact ihn _

/-- Standard basis vector `e_j` in `Fin M → ZMod r`. -/
def basisVec (j : Fin M) : Fin M → ZMod r :=
  fun i => if i = j then 1 else 0

lemma dotMap_basisVec (j : Fin M) (n : Fin M → ZMod r) :
    dotMap (basisVec j) n = n j := by
  simp [dotMap, basisVec]

/-- Append coordinate verification queries `n_j = g_j` for `j < m` to a leaf guess `g`. -/
def guessTree (g : Fin M → ZMod r) : (m : ℕ) → (m ≤ M) → HPTree M r m
  | 0, _ => HPTree.leaf g
  | m + 1, hm =>
      let j : Fin M := ⟨m, hm⟩
      let sub := guessTree g m (Nat.le_of_succ_le hm)
      HPTree.node (basisVec j) (g j) sub sub

lemma guessTree_vanish (g : Fin M → ZMod r) (m : ℕ) (hm : m ≤ M)
    (W : Submodule (ZMod r) (Fin M → ZMod r)) (n : Fin M → ZMod r) :
    ∀ w ∈ finalSubspace (guessTree g m hm) W n,
      ∀ j : Fin M, j.1 < m → n j = g j → w j = 0 := by
  induction m generalizing W with
  | zero =>
      intro w _ j hj
      omega
  | succ m ih =>
      intro w hw j hj hnj
      simp only [guessTree, finalSubspace, dotMap_basisVec] at hw
      by_cases hjm : j.1 = m
      · have hjeq : j = ⟨m, hm⟩ := Fin.ext hjm
        rw [hjeq] at hnj ⊢
        rw [if_pos hnj] at hw
        have hmem := finalSubspace_le (guessTree g m (Nat.le_of_succ_le hm)) _ n hw
        have hker : w ∈ LinearMap.ker (dotMap (basisVec ⟨m, hm⟩)) := hmem.2
        rw [LinearMap.mem_ker, dotMap_basisVec] at hker
        exact hker
      · have hjlt : j.1 < m := by omega
        split_ifs at hw
        · exact ih (Nat.le_of_succ_le hm) _ w hw j hjlt hnj
        · exact ih (Nat.le_of_succ_le hm) _ w hw j hjlt hnj

/-- Append the `M` coordinate guess queries to every leaf of tree `t`.
Indexed as `M + q` so `M + (q + 1) = (M + q) + 1` definitionally without casts. -/
def appendGuesses : {q : ℕ} → HPTree M r q → HPTree M r (M + q)
  | 0, HPTree.leaf g => guessTree g M le_rfl
  | _ + 1, HPTree.node v c yes no =>
      HPTree.node v c (appendGuesses yes) (appendGuesses no)

/-- Rank Domination for any adaptive tree `t`:
`solvedAtTree t n + finrank (finalSubspace (appendGuesses t) ⊤ n) ≤ M`. -/
theorem solvedAtTree_le_rank_drop {q : ℕ} (t : HPTree M r q) (n : Fin M → ZMod r) :
    solvedAtTree t n + Module.finrank (ZMod r) (finalSubspace (appendGuesses t) ⊤ n) ≤ M := by
  suffices h : ∀ W : Submodule (ZMod r) (Fin M → ZMod r),
      solvedAtTree t n + Module.finrank (ZMod r) (finalSubspace (appendGuesses t) W n) ≤ M from h ⊤
  induction t with
  | leaf g =>
      intro W
      have hvan : ∀ w ∈ finalSubspace (guessTree g M le_rfl) W n,
          ∀ j ∈ Finset.univ.filter (fun j : Fin M => n j = g j), w j = 0 := by
        intro w hw j hj
        exact guessTree_vanish g M le_rfl W n w hw j j.2 (Finset.mem_filter.mp hj).2
      exact rank_domination_subspace (finalSubspace (guessTree g M le_rfl) W n)
        (Finset.univ.filter (fun j : Fin M => n j = g j)) hvan
  | node v c yes no ihy ihn =>
      intro W
      by_cases hdot : dotMap v n = c
      · have h1 : solvedAtTree (HPTree.node v c yes no) n = solvedAtTree yes n := by
          simp [solvedAtTree, evalGuess, hdot]
        have h2 : finalSubspace (appendGuesses (HPTree.node v c yes no)) W n =
            finalSubspace (appendGuesses yes) (W ⊓ LinearMap.ker (dotMap v)) n := by
          change (if dotMap v n = c then
            finalSubspace (appendGuesses yes) (W ⊓ LinearMap.ker (dotMap v)) n
          else finalSubspace (appendGuesses no) W n) = _
          rw [if_pos hdot]
        rw [h1, h2]
        exact ihy _
      · have h1 : solvedAtTree (HPTree.node v c yes no) n = solvedAtTree no n := by
          simp [solvedAtTree, evalGuess, hdot]
        have h2 : finalSubspace (appendGuesses (HPTree.node v c yes no)) W n =
            finalSubspace (appendGuesses no) W n := by
          change (if dotMap v n = c then
            finalSubspace (appendGuesses yes) (W ⊓ LinearMap.ker (dotMap v)) n
          else finalSubspace (appendGuesses no) W n) = _
          rw [if_neg hdot]
        rw [h1, h2]
        exact ihn _

/-- **Core Rank-Tail Induction:**
For any depth-`q` tree `t`, any `d`-dimensional flat `(x₀, W)` (`d = finrank W`),
any subset `C ⊆ flatSet x₀ W`, and any `k ≤ d`, the number of `n ∈ C` whose final
subspace drops dimension by at least `k` (`finrank W - finrank W_final ≥ k`) is at most
`Nat.choose q k * r ^ (d - k)`. -/
theorem core_rank_tail_induction :
    ∀ (q : ℕ) (t : HPTree M r q) (x₀ : Fin M → ZMod r)
      (W : Submodule (ZMod r) (Fin M → ZMod r)) (C : Finset (Fin M → ZMod r))
      (hC : C ⊆ flatSet x₀ W) (k : ℕ) (hk : k ≤ Module.finrank (ZMod r) W),
      (C.filter (fun n => k ≤ Module.finrank (ZMod r) W -
        Module.finrank (ZMod r) (finalSubspace t W n))).card ≤
        Nat.choose q k * r ^ (Module.finrank (ZMod r) W - k) := by
  intro q
  induction q with
  | zero =>
      intro t x₀ W C hC k hk
      cases t with
      | leaf g =>
          cases k with
          | zero =>
              calc (C.filter _).card ≤ C.card := Finset.card_filter_le _ _
                _ ≤ (flatSet x₀ W).card := Finset.card_le_card hC
                _ = r ^ Module.finrank (ZMod r) W := flatSet_card x₀ W
                _ = Nat.choose 0 0 * r ^ (Module.finrank (ZMod r) W - 0) := by simp
          | succ k' =>
              have hemp : C.filter (fun n => k' + 1 ≤ Module.finrank (ZMod r) W -
                  Module.finrank (ZMod r) (finalSubspace (HPTree.leaf g) W n)) = ∅ := by
                ext n
                rw [Finset.mem_filter]
                simp only [Finset.notMem_empty, iff_false]
                rintro ⟨_, h⟩
                have h0 : Module.finrank (ZMod r) W -
                    Module.finrank (ZMod r) (finalSubspace (HPTree.leaf g) W n) = 0 :=
                  Nat.sub_self _
                exact Nat.not_succ_le_zero k' (h.trans_eq h0)
              rw [hemp]
              simp
  | succ q ih =>
      intro t x₀ W C hC k hk
      cases t with
      | node v c yes no =>
          cases k with
          | zero =>
              calc (C.filter _).card ≤ C.card := Finset.card_filter_le _ _
                _ ≤ (flatSet x₀ W).card := Finset.card_le_card hC
                _ = r ^ Module.finrank (ZMod r) W := flatSet_card x₀ W
                _ = Nat.choose (q + 1) 0 * r ^ (Module.finrank (ZMod r) W - 0) := by simp
          | succ k' =>
              let CY := C.filter (fun n => dotMap v n = c)
              let CN := C.filter (fun n => dotMap v n ≠ c)
              have hsplit :
                  (C.filter (fun n => k' + 1 ≤ Module.finrank (ZMod r) W -
                    Module.finrank (ZMod r) (finalSubspace (HPTree.node v c yes no) W n))).card =
                  (CY.filter (fun n => k' + 1 ≤ Module.finrank (ZMod r) W -
                    Module.finrank (ZMod r) (finalSubspace yes (W ⊓ LinearMap.ker (dotMap v)) n))).card +
                  (CN.filter (fun n => k' + 1 ≤ Module.finrank (ZMod r) W -
                    Module.finrank (ZMod r) (finalSubspace no W n))).card := by
                rw [← Finset.card_filter_add_card_filter_not (fun n => dotMap v n = c)]
                congr 1
                · congr 1; ext n
                  dsimp only [CY]
                  rw [Finset.mem_filter, Finset.mem_filter, Finset.mem_filter, Finset.mem_filter]
                  by_cases hdot : dotMap v n = c
                  · have hf : finalSubspace (HPTree.node v c yes no) W n =
                        finalSubspace yes (W ⊓ LinearMap.ker (dotMap v)) n := by
                      rw [finalSubspace_node, ite_eq_left_iff]; intro hc; exact absurd hdot hc
                    rw [hf]; simp [hdot]
                  · simp [hdot]
                · congr 1; ext n
                  dsimp only [CN]
                  rw [Finset.mem_filter, Finset.mem_filter, Finset.mem_filter, Finset.mem_filter]
                  by_cases hdot : dotMap v n = c
                  · simp [hdot]
                  · have hf : finalSubspace (HPTree.node v c yes no) W n =
                        finalSubspace no W n := by
                      rw [finalSubspace_node, ite_eq_right_iff]; intro hc; exact absurd hc hdot
                    rw [hf]; simp [hdot]
              rw [hsplit]
              rcases flatSet_inter_hyperplane x₀ W v c with hEmpty | hAll | ⟨y₀, hProper, hDim⟩
              · have hCY : CY = ∅ := by
                  ext n
                  simp only [CY, Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
                  intro hnC hdot
                  have : n ∈ (flatSet x₀ W).filter (fun n => dotMap v n = c) :=
                    Finset.mem_filter.mpr ⟨hC hnC, hdot⟩
                  rw [hEmpty] at this
                  exact Finset.notMem_empty n this
                rw [hCY, Finset.filter_empty, Finset.card_empty, zero_add]
                have hCN_sub : CN ⊆ flatSet x₀ W := (Finset.filter_subset _ C).trans hC
                calc (CN.filter _).card
                    ≤ Nat.choose q (k' + 1) * r ^ (Module.finrank (ZMod r) W - (k' + 1)) :=
                      ih no x₀ W CN hCN_sub (k' + 1) hk
                  _ ≤ Nat.choose (q + 1) (k' + 1) * r ^ (Module.finrank (ZMod r) W - (k' + 1)) :=
                      Nat.mul_le_mul_right _ (Nat.choose_le_succ q (k' + 1))
              · have hCN : CN = ∅ := by
                  ext n
                  simp only [CN, Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
                  intro hnC hne
                  have hnF : n ∈ flatSet x₀ W := hC hnC
                  rw [← hAll] at hnF
                  exact hne (Finset.mem_filter.mp hnF).2
                have hWle : W ≤ LinearMap.ker (dotMap v) := by
                  intro w hw
                  have hx0 : x₀ ∈ flatSet x₀ W := mem_flatSet.mpr (by simp)
                  have hx0w : x₀ + w ∈ flatSet x₀ W := mem_flatSet.mpr (by simpa using hw)
                  rw [← hAll] at hx0 hx0w
                  have h1 := (Finset.mem_filter.mp hx0).2
                  have h2 := (Finset.mem_filter.mp hx0w).2
                  rw [map_add, h1] at h2
                  exact LinearMap.mem_ker.mpr (add_left_cancel (h2.trans (add_zero c).symm))
                rw [hCN, Finset.filter_empty, Finset.card_empty, add_zero, inf_eq_left.mpr hWle]
                have hCY_sub : CY ⊆ flatSet x₀ W := (Finset.filter_subset _ C).trans hC
                calc (CY.filter _).card
                    ≤ Nat.choose q (k' + 1) * r ^ (Module.finrank (ZMod r) W - (k' + 1)) :=
                      ih yes x₀ W CY hCY_sub (k' + 1) hk
                  _ ≤ Nat.choose (q + 1) (k' + 1) * r ^ (Module.finrank (ZMod r) W - (k' + 1)) :=
                      Nat.mul_le_mul_right _ (Nat.choose_le_succ q (k' + 1))
              · let W' := W ⊓ LinearMap.ker (dotMap v)
                have hDim' : Module.finrank (ZMod r) W' + 1 = Module.finrank (ZMod r) W := hDim
                have hCY_sub : CY ⊆ flatSet y₀ W' := by
                  intro n hn
                  rw [← hProper]
                  exact Finset.mem_filter.mpr ⟨hC (Finset.mem_filter.mp hn).1, (Finset.mem_filter.mp hn).2⟩
                have hCN_sub : CN ⊆ flatSet x₀ W := (Finset.filter_subset _ C).trans hC
                have hCY_pred :
                    CY.filter (fun n => k' + 1 ≤ Module.finrank (ZMod r) W -
                      Module.finrank (ZMod r) (finalSubspace yes W' n)) =
                    CY.filter (fun n => k' ≤ Module.finrank (ZMod r) W' -
                      Module.finrank (ZMod r) (finalSubspace yes W' n)) := by
                  ext n
                  simp only [Finset.mem_filter]
                  have hle : Module.finrank (ZMod r) (finalSubspace yes W' n) ≤
                      Module.finrank (ZMod r) W' :=
                    Submodule.finrank_mono (finalSubspace_le yes W' n)
                  constructor <;> (rintro ⟨hn, h⟩; exact ⟨hn, by omega⟩)
                rw [hCY_pred]
                have hk' : k' ≤ Module.finrank (ZMod r) W' := by omega
                have h1 := ih yes y₀ W' CY hCY_sub k' hk'
                have h2 := ih no x₀ W CN hCN_sub (k' + 1) hk
                have hpow : Module.finrank (ZMod r) W' - k' =
                    Module.finrank (ZMod r) W - (k' + 1) := by omega
                rw [hpow] at h1
                calc (CY.filter _).card + (CN.filter _).card
                    ≤ Nat.choose q k' * r ^ (Module.finrank (ZMod r) W - (k' + 1)) +
                      Nat.choose q (k' + 1) * r ^ (Module.finrank (ZMod r) W - (k' + 1)) :=
                        Nat.add_le_add h1 h2
                  _ = (Nat.choose q k' + Nat.choose q (k' + 1)) *
                        r ^ (Module.finrank (ZMod r) W - (k' + 1)) := by ring
                  _ = Nat.choose (q + 1) (k' + 1) *
                        r ^ (Module.finrank (ZMod r) W - (k' + 1)) := by
                        rw [Nat.choose_succ_succ]

/-- **Theorem 1 (Adaptive Rank-Tail Bound, `Q = P + M`):**
For any depth-`P` adaptive binary hyperplane tree `t`, any subset `C ⊆ (Fin M → ZMod r)`,
and any `k ≤ M`:
`#{n ∈ C | solvedAtTree t n ≥ k} ≤ Nat.choose (P + M) k * r ^ (M - k)`. -/
theorem adaptive_rank_tail_bound {P : ℕ} (t : HPTree M r P)
    (C : Finset (Fin M → ZMod r)) (k : ℕ) (hk : k ≤ M) :
    (C.filter (fun n => k ≤ solvedAtTree t n)).card ≤
      Nat.choose (P + M) k * r ^ (M - k) := by
  have htop : Module.finrank (ZMod r) (⊤ : Submodule (ZMod r) (Fin M → ZMod r)) = M := by
    rw [finrank_top, Module.finrank_pi, Fintype.card_fin]
  have hC : C ⊆ flatSet (0 : Fin M → ZMod r) ⊤ := by
    intro n _
    exact mem_flatSet.mpr trivial
  have hsub : C.filter (fun n => k ≤ solvedAtTree t n) ⊆
      C.filter (fun n => k ≤ Module.finrank (ZMod r) (⊤ : Submodule (ZMod r) (Fin M → ZMod r)) -
        Module.finrank (ZMod r) (finalSubspace (appendGuesses t) ⊤ n)) := by
    intro n hn
    rcases Finset.mem_filter.mp hn with ⟨hnC, hsol⟩
    refine Finset.mem_filter.mpr ⟨hnC, ?_⟩
    have hdom := solvedAtTree_le_rank_drop t n
    rw [htop]
    omega
  have hcore := core_rank_tail_induction (M + P) (appendGuesses t) 0 ⊤ C hC k (by rw [htop]; exact hk)
  rw [htop] at hcore hsub
  rw [Nat.add_comm P M]
  exact (Finset.card_le_card hsub).trans hcore

/-- Exact Hamming ball size `∑_{i=0}^s C(M, i) (r - 1)^i`. -/
def hammingBall (M r s : ℕ) : ℕ :=
  ∑ i ∈ Finset.range (s + 1), Nat.choose M i * (r - 1) ^ i

/-- Cardinality of vectors in `Fin M → ZMod r` disagreeing with `g` on at most `s` coordinates. -/
lemma hamming_ball_card (g : Fin M → ZMod r) (s : ℕ) :
    (Finset.univ.filter (fun n : Fin M → ZMod r =>
      (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card ≤ s)).card =
      hammingBall M r s := by
  have hpart :
      (Finset.univ.filter (fun n : Fin M → ZMod r =>
        (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card ≤ s)).card =
      ∑ i ∈ Finset.range (s + 1),
        (Finset.univ.filter (fun n : Fin M → ZMod r =>
          (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card = i)).card := by
    rw [← Finset.card_biUnion]
    · congr 1; ext n
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_biUnion,
        Finset.mem_range]
      exact ⟨fun h => ⟨_, Nat.lt_succ_of_le h, rfl⟩, fun ⟨_, hi, heq⟩ => heq ▸ Nat.le_of_lt_succ hi⟩
    · intro i _ j _ hij
      exact Finset.disjoint_left.mpr fun n hni hnj =>
        hij ((Finset.mem_filter.mp hni).2.symm.trans (Finset.mem_filter.mp hnj).2)
  rw [hpart, hammingBall]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hD :
      (Finset.univ.filter (fun n : Fin M → ZMod r =>
        (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card = i)).card =
      ∑ D ∈ Finset.powersetCard i (Finset.univ : Finset (Fin M)),
        (Finset.univ.filter (fun n : Fin M → ZMod r =>
          Finset.univ.filter (fun j : Fin M => n j ≠ g j) = D)).card := by
    rw [← Finset.card_biUnion]
    · congr 1; ext n
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_biUnion,
        Finset.mem_powersetCard, Finset.subset_univ]
      exact ⟨fun h => ⟨_, h, rfl⟩, fun ⟨D, hDcard, hDeq⟩ => hDeq.symm ▸ hDcard⟩
    · intro D₁ _ D₂ _ hne
      exact Finset.disjoint_left.mpr fun n h1 h2 =>
        hne ((Finset.mem_filter.mp h1).2.symm.trans (Finset.mem_filter.mp h2).2)
  rw [hD]
  have heach : ∀ D ∈ Finset.powersetCard i (Finset.univ : Finset (Fin M)),
      (Finset.univ.filter (fun n : Fin M → ZMod r =>
        Finset.univ.filter (fun j : Fin M => n j ≠ g j) = D)).card = (r - 1) ^ i := by
    intro D hDmem
    have hDcard : D.card = i := (Finset.mem_powersetCard.mp hDmem).2
    have hbij :
        (Finset.univ.filter (fun n : Fin M → ZMod r =>
          Finset.univ.filter (fun j : Fin M => n j ≠ g j) = D)).card =
        Fintype.card (∀ j : {j : Fin M // j ∈ D}, {x : ZMod r // x ≠ g j.1}) := by
      rw [← Finset.card_univ]
      refine Finset.card_bij
        (fun n hn j => ⟨n j.1, by
          have heq := (Finset.mem_filter.mp hn).2
          have hj : j.1 ∈ Finset.univ.filter (fun k => n k ≠ g k) := heq ▸ j.2
          exact (Finset.mem_filter.mp hj).2⟩) ?_ ?_ ?_
      · intro _ _; exact Finset.mem_univ _
      · intro a ha b hb hab
        ext j
        by_cases hj : j ∈ D
        · exact congrArg Subtype.val (congrFun hab ⟨j, hj⟩)
        · have ha' : a j = g j := by
            by_contra hne
            have : j ∈ D := (Finset.mem_filter.mp ha).2 ▸ Finset.mem_filter.mpr ⟨Finset.mem_univ _, hne⟩
            exact hj this
          have hb' : b j = g j := by
            by_contra hne
            have : j ∈ D := (Finset.mem_filter.mp hb).2 ▸ Finset.mem_filter.mpr ⟨Finset.mem_univ _, hne⟩
            exact hj this
          rw [ha', hb']
      · intro f _
        refine ⟨fun j => if hj : j ∈ D then (f ⟨j, hj⟩).1 else g j, ?_, ?_⟩
        · rw [Finset.mem_filter]
          refine ⟨Finset.mem_univ _, ?_⟩
          ext j
          simp only [Finset.mem_filter, Finset.mem_univ, true_and]
          by_cases hj : j ∈ D
          · simp [hj, (f ⟨j, hj⟩).2]
          · simp [hj]
        · ext ⟨j, hj⟩
          simp [hj]
    rw [hbij, Fintype.card_pi]
    have hsub : ∀ j : {j : Fin M // j ∈ D}, Fintype.card {x : ZMod r // x ≠ g j.1} = r - 1 := by
      intro j
      rw [Fintype.card_subtype_compl, Fintype.card_subtype_eq, ZMod.card]
    simp [hsub, hDcard]
  rw [Finset.sum_congr rfl heach, Finset.sum_const, Finset.card_powersetCard,
    Finset.card_univ, Fintype.card_fin, smul_eq_mul]

/-- Tightened Hamming-ball tail bound function:
`C(q, k) * r^(d - k) + H_r(M, d - k) * ∑_{j < k} C(q, j)`. -/
def hammingTailFn (M r d q k : ℕ) : ℕ :=
  Nat.choose q k * r ^ (d - k) + hammingBall M r (d - k) * ∑ j ∈ Finset.range k, Nat.choose q j

lemma sum_choose_succ_eq (q k : ℕ) :
    (∑ j ∈ Finset.range k, Nat.choose q j) + (∑ j ∈ Finset.range (k + 1), Nat.choose q j) =
      ∑ j ∈ Finset.range (k + 1), Nat.choose (q + 1) j := by
  induction k with
  | zero => simp
  | succ k ih =>
      have h1 := Finset.sum_range_succ (fun j => Nat.choose q j) k
      have h2 := Finset.sum_range_succ (fun j => Nat.choose q j) (k + 1)
      have h3 := Finset.sum_range_succ (fun j => Nat.choose (q + 1) j) (k + 1)
      have hch : Nat.choose (q + 1) (k + 1) = Nat.choose q k + Nat.choose q (k + 1) :=
        Nat.choose_succ_succ q k
      linarith

lemma sum_choose_mono (q k : ℕ) :
    ∑ j ∈ Finset.range k, Nat.choose q j ≤ ∑ j ∈ Finset.range k, Nat.choose (q + 1) j :=
  Finset.sum_le_sum fun j _ => Nat.choose_le_succ q j

/-- **Core Hamming-Ball Leaf Induction (depth `q` directly, without appending `M` queries):**
For any depth-`q` tree `t`, any `d`-dimensional flat `(x₀, W)` (`d = finrank W`),
any subset `C ⊆ flatSet x₀ W`, and any `k ≤ d`:
`#{n ∈ C | M - d + k ≤ solvedAtTree t n} ≤ hammingTailFn M r d q k`. -/
theorem core_hamming_tail_induction :
    ∀ (q : ℕ) (t : HPTree M r q) (x₀ : Fin M → ZMod r)
      (W : Submodule (ZMod r) (Fin M → ZMod r)) (C : Finset (Fin M → ZMod r))
      (hC : C ⊆ flatSet x₀ W) (k : ℕ) (hk : k ≤ Module.finrank (ZMod r) W),
      (C.filter (fun n => M - Module.finrank (ZMod r) W + k ≤ solvedAtTree t n)).card ≤
        hammingTailFn M r (Module.finrank (ZMod r) W) q k := by
  intro q
  induction q with
  | zero =>
      intro t x₀ W C hC k hk
      cases t with
      | leaf g =>
          cases k with
          | zero =>
              calc (C.filter _).card ≤ C.card := Finset.card_filter_le _ _
                _ ≤ (flatSet x₀ W).card := Finset.card_le_card hC
                _ = r ^ Module.finrank (ZMod r) W := flatSet_card x₀ W
                _ = hammingTailFn M r (Module.finrank (ZMod r) W) 0 0 := by
                      simp [hammingTailFn]
          | succ k' =>
              have hdle : Module.finrank (ZMod r) W ≤ M := by
                calc Module.finrank (ZMod r) W
                    ≤ Module.finrank (ZMod r) (Fin M → ZMod r) := Submodule.finrank_le W
                  _ = M := by rw [Module.finrank_pi, Fintype.card_fin]
              have hsub :
                  C.filter (fun n => M - Module.finrank (ZMod r) W + (k' + 1) ≤ solvedAtTree (HPTree.leaf g) n) ⊆
                  Finset.univ.filter (fun n : Fin M → ZMod r =>
                    (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card ≤
                      Module.finrank (ZMod r) W - (k' + 1)) := by
                intro n hn
                have hsol : M - Module.finrank (ZMod r) W + (k' + 1) ≤ solvedCount g n :=
                  (Finset.mem_filter.mp hn).2
                refine Finset.mem_filter.mpr ⟨Finset.mem_univ _, ?_⟩
                have hcomp :
                    (Finset.univ.filter (fun j : Fin M => n j = g j)).card +
                    (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card = M := by
                  have := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (Fin M)))
                    (p := fun j : Fin M => n j = g j)
                  simpa [Fintype.card_fin] using this
                change M - Module.finrank (ZMod r) W + (k' + 1) ≤
                  (Finset.univ.filter (fun j : Fin M => n j = g j)).card at hsol
                omega
              calc (C.filter _).card
                  ≤ (Finset.univ.filter (fun n : Fin M → ZMod r =>
                      (Finset.univ.filter (fun j : Fin M => n j ≠ g j)).card ≤
                        Module.finrank (ZMod r) W - (k' + 1))).card := Finset.card_le_card hsub
                _ = hammingBall M r (Module.finrank (ZMod r) W - (k' + 1)) := hamming_ball_card g _
                _ = hammingTailFn M r (Module.finrank (ZMod r) W) 0 (k' + 1) := by
                      have hsum : ∑ j ∈ Finset.range (k' + 1), Nat.choose 0 j = 1 := by
                        rw [Finset.sum_range_succ']
                        simp
                      simp [hammingTailFn, hsum]
  | succ q ih =>
      intro t x₀ W C hC k hk
      cases t with
      | node v c yes no =>
          cases k with
          | zero =>
              calc (C.filter _).card ≤ C.card := Finset.card_filter_le _ _
                _ ≤ (flatSet x₀ W).card := Finset.card_le_card hC
                _ = r ^ Module.finrank (ZMod r) W := flatSet_card x₀ W
                _ = hammingTailFn M r (Module.finrank (ZMod r) W) (q + 1) 0 := by
                      simp [hammingTailFn]
          | succ k' =>
              let CY := C.filter (fun n => dotMap v n = c)
              let CN := C.filter (fun n => dotMap v n ≠ c)
              have hsplit :
                  (C.filter (fun n => M - Module.finrank (ZMod r) W + (k' + 1) ≤
                    solvedAtTree (HPTree.node v c yes no) n)).card =
                  (CY.filter (fun n => M - Module.finrank (ZMod r) W + (k' + 1) ≤
                    solvedAtTree yes n)).card +
                  (CN.filter (fun n => M - Module.finrank (ZMod r) W + (k' + 1) ≤
                    solvedAtTree no n)).card := by
                rw [← Finset.card_filter_add_card_filter_not (fun n => dotMap v n = c)]
                congr 1
                · congr 1; ext n
                  dsimp only [CY]
                  rw [Finset.mem_filter, Finset.mem_filter, Finset.mem_filter, Finset.mem_filter]
                  by_cases hdot : dotMap v n = c
                  · have hs : solvedAtTree (HPTree.node v c yes no) n = solvedAtTree yes n := by
                      simp [solvedAtTree, evalGuess, hdot]
                    rw [hs]; simp [hdot]
                  · simp [hdot]
                · congr 1; ext n
                  dsimp only [CN]
                  rw [Finset.mem_filter, Finset.mem_filter, Finset.mem_filter, Finset.mem_filter]
                  by_cases hdot : dotMap v n = c
                  · simp [hdot]
                  · have hs : solvedAtTree (HPTree.node v c yes no) n = solvedAtTree no n := by
                      simp [solvedAtTree, evalGuess, hdot]
                    rw [hs]; simp [hdot]
              rw [hsplit]
              have hmono : hammingTailFn M r (Module.finrank (ZMod r) W) q (k' + 1) ≤
                  hammingTailFn M r (Module.finrank (ZMod r) W) (q + 1) (k' + 1) := by
                unfold hammingTailFn
                exact Nat.add_le_add
                  (Nat.mul_le_mul_right _ (Nat.choose_le_succ q (k' + 1)))
                  (Nat.mul_le_mul_left _ (sum_choose_mono q (k' + 1)))
              rcases flatSet_inter_hyperplane x₀ W v c with hEmpty | hAll | ⟨y₀, hProper, hDim⟩
              · have hCY : CY = ∅ := by
                  ext n
                  simp only [CY, Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
                  intro hnC hdot
                  have : n ∈ (flatSet x₀ W).filter (fun n => dotMap v n = c) :=
                    Finset.mem_filter.mpr ⟨hC hnC, hdot⟩
                  rw [hEmpty] at this
                  exact Finset.notMem_empty n this
                rw [hCY, Finset.filter_empty, Finset.card_empty, zero_add]
                exact (ih no x₀ W CN ((Finset.filter_subset _ C).trans hC) (k' + 1) hk).trans hmono
              · have hCN : CN = ∅ := by
                  ext n
                  simp only [CN, Finset.mem_filter, Finset.notMem_empty, iff_false, not_and]
                  intro hnC hne
                  have hnF : n ∈ flatSet x₀ W := hC hnC
                  rw [← hAll] at hnF
                  exact hne (Finset.mem_filter.mp hnF).2
                rw [hCN, Finset.filter_empty, Finset.card_empty, add_zero]
                exact (ih yes x₀ W CY ((Finset.filter_subset _ C).trans hC) (k' + 1) hk).trans hmono
              · let W' := W ⊓ LinearMap.ker (dotMap v)
                have hDim' : Module.finrank (ZMod r) W' + 1 = Module.finrank (ZMod r) W := hDim
                have hCY_sub : CY ⊆ flatSet y₀ W' := by
                  intro n hn
                  rw [← hProper]
                  exact Finset.mem_filter.mpr ⟨hC (Finset.mem_filter.mp hn).1, (Finset.mem_filter.mp hn).2⟩
                have hCN_sub : CN ⊆ flatSet x₀ W := (Finset.filter_subset _ C).trans hC
                have hdle : Module.finrank (ZMod r) W ≤ M := by
                  calc Module.finrank (ZMod r) W
                      ≤ Module.finrank (ZMod r) (Fin M → ZMod r) := Submodule.finrank_le W
                    _ = M := by rw [Module.finrank_pi, Fintype.card_fin]
                have hshift : M - Module.finrank (ZMod r) W + (k' + 1) =
                    M - Module.finrank (ZMod r) W' + k' := by omega
                have h1 := ih yes y₀ W' CY hCY_sub k' (by omega)
                rw [← hshift] at h1
                have h2 := ih no x₀ W CN hCN_sub (k' + 1) hk
                have hdiff : Module.finrank (ZMod r) W' - k' =
                    Module.finrank (ZMod r) W - (k' + 1) := by omega
                calc (CY.filter _).card + (CN.filter _).card
                    ≤ hammingTailFn M r (Module.finrank (ZMod r) W') q k' +
                      hammingTailFn M r (Module.finrank (ZMod r) W) q (k' + 1) :=
                        Nat.add_le_add h1 h2
                  _ = hammingTailFn M r (Module.finrank (ZMod r) W) (q + 1) (k' + 1) := by
                        unfold hammingTailFn
                        rw [hdiff]
                        have hch := Nat.choose_succ_succ q k'
                        have hsum := sum_choose_succ_eq q k'
                        calc (Nat.choose q k' * r ^ (Module.finrank (ZMod r) W - (k' + 1)) +
                              hammingBall M r (Module.finrank (ZMod r) W - (k' + 1)) *
                                ∑ j ∈ Finset.range k', Nat.choose q j) +
                             (Nat.choose q (k' + 1) * r ^ (Module.finrank (ZMod r) W - (k' + 1)) +
                              hammingBall M r (Module.finrank (ZMod r) W - (k' + 1)) *
                                ∑ j ∈ Finset.range (k' + 1), Nat.choose q j)
                            = (Nat.choose q k' + Nat.choose q (k' + 1)) *
                                r ^ (Module.finrank (ZMod r) W - (k' + 1)) +
                              hammingBall M r (Module.finrank (ZMod r) W - (k' + 1)) *
                                ((∑ j ∈ Finset.range k', Nat.choose q j) +
                                 (∑ j ∈ Finset.range (k' + 1), Nat.choose q j)) := by ring
                          _ = Nat.choose (q + 1) (k' + 1) *
                                r ^ (Module.finrank (ZMod r) W - (k' + 1)) +
                              hammingBall M r (Module.finrank (ZMod r) W - (k' + 1)) *
                                ∑ j ∈ Finset.range (k' + 1), Nat.choose (q + 1) j := by
                                rw [hch, hsum]

/-- **Theorem 2 (Tightened Adaptive Hamming-Ball Tail Bound, depth `P`):**
For any depth-`P` adaptive binary hyperplane tree `t`, any subset `C ⊆ (Fin M → ZMod r)`,
and any `k ≤ M`:
`#{n ∈ C | solvedAtTree t n ≥ k} ≤ C(P, k) * r^(M - k) + H_r(M, M - k) * ∑_{j < k} C(P, j)`. -/
theorem adaptive_hamming_tail_bound {P : ℕ} (t : HPTree M r P)
    (C : Finset (Fin M → ZMod r)) (k : ℕ) (hk : k ≤ M) :
    (C.filter (fun n => k ≤ solvedAtTree t n)).card ≤
      hammingTailFn M r M P k := by
  have htop : Module.finrank (ZMod r) (⊤ : Submodule (ZMod r) (Fin M → ZMod r)) = M := by
    rw [finrank_top, Module.finrank_pi, Fintype.card_fin]
  have hC : C ⊆ flatSet (0 : Fin M → ZMod r) ⊤ := fun _ _ => mem_flatSet.mpr trivial
  have h := core_hamming_tail_induction P t 0 ⊤ C hC k (by rw [htop]; exact hk)
  simpa [htop] using h

/-- Layer-cake identity for any `ℕ`-valued function bounded by `M`. -/
lemma sum_eq_sum_card_ge {α : Type*} [Fintype α] (f : α → ℕ) (M : ℕ) (hf : ∀ x, f x ≤ M) :
    ∑ x : α, f x = ∑ k ∈ Finset.Icc 1 M,
      (Finset.univ.filter (fun x : α => k ≤ f x)).card := by
  have hpoint : ∀ x : α, f x = ∑ k ∈ Finset.Icc 1 M, if k ≤ f x then 1 else 0 := by
    intro x
    rw [Finset.sum_boole, Nat.cast_id]
    have hfilt : (Finset.Icc 1 M).filter (fun k => k ≤ f x) = Finset.Icc 1 (f x) := by
      ext k
      simp only [Finset.mem_filter, Finset.mem_Icc]
      have := hf x
      omega
    rw [hfilt, Nat.card_Icc]
    omega
  calc ∑ x : α, f x
      = ∑ x : α, ∑ k ∈ Finset.Icc 1 M, if k ≤ f x then 1 else 0 :=
          Finset.sum_congr rfl fun x _ => hpoint x
    _ = ∑ k ∈ Finset.Icc 1 M, ∑ x : α, if k ≤ f x then 1 else 0 :=
          Finset.sum_comm
    _ = ∑ k ∈ Finset.Icc 1 M, (Finset.univ.filter (fun x : α => k ≤ f x)).card := by
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [Finset.sum_boole, Nat.cast_id]

lemma solvedAtTree_le_M {P : ℕ} (t : HPTree M r P) (n : Fin M → ZMod r) :
    solvedAtTree t n ≤ M := by
  unfold solvedAtTree solvedCount
  calc (Finset.univ.filter (fun j : Fin M => n j = evalGuess t n j)).card
      ≤ (Finset.univ : Finset (Fin M)).card := Finset.card_filter_le _ _
    _ = M := Fintype.card_fin M

/-- Helper: partition `{n | k ≤ solvedAtTree (trees (adv n)) n}` by advice string `a : Fin (2^S)`. -/
lemma card_filter_advice_partition {P S : ℕ}
    (adv : (Fin M → ZMod r) → Fin (2 ^ S))
    (trees : Fin (2 ^ S) → HPTree M r P) (k : ℕ) :
    (Finset.univ.filter (fun n : Fin M → ZMod r => k ≤ solvedAtTree (trees (adv n)) n)).card =
      ∑ a : Fin (2 ^ S),
        ((Finset.univ.filter (fun n => adv n = a)).filter
          (fun n => k ≤ solvedAtTree (trees a) n)).card := by
  rw [← Finset.card_biUnion]
  · congr 1; ext n
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_biUnion]
    constructor
    · intro h; exact ⟨adv n, rfl, h⟩
    · rintro ⟨a, rfl, h⟩; exact h
  · intro a _ b _ hab
    exact Finset.disjoint_left.mpr fun n ha hb =>
      hab ((Finset.mem_filter.mp (Finset.mem_filter.mp ha).1).2.symm.trans
        (Finset.mem_filter.mp (Finset.mem_filter.mp hb).1).2)

/-- **Theorem 3a (Advice-Partitioned Adaptive Expectation Bound, `Q = P + M`):**
With `S`-bit advice selecting a depth-`P` adaptive tree `trees a`:
`∑ n, solvedAtTree (trees (adv n)) n ≤ ∑_{k=1}^M min(r^M, 2^S * C(P + M, k) * r^(M - k))`. -/
theorem adaptive_advice_expected_bound {P S : ℕ}
    (adv : (Fin M → ZMod r) → Fin (2 ^ S))
    (trees : Fin (2 ^ S) → HPTree M r P) :
    ∑ n : Fin M → ZMod r, solvedAtTree (trees (adv n)) n ≤
      ∑ k ∈ Finset.Icc 1 M, min (r ^ M) (2 ^ S * (Nat.choose (P + M) k * r ^ (M - k))) := by
  rw [sum_eq_sum_card_ge (fun n => solvedAtTree (trees (adv n)) n) M
    (fun n => solvedAtTree_le_M (trees (adv n)) n)]
  refine Finset.sum_le_sum fun k hk => ?_
  have hkM : k ≤ M := (Finset.mem_Icc.mp hk).2
  refine le_min ?_ ?_
  · calc (Finset.univ.filter _).card
        ≤ (Finset.univ : Finset (Fin M → ZMod r)).card := Finset.card_filter_le _ _
      _ = r ^ M := by simp [ZMod.card]
  · rw [card_filter_advice_partition]
    calc ∑ a : Fin (2 ^ S),
          ((Finset.univ.filter (fun n => adv n = a)).filter
            (fun n => k ≤ solvedAtTree (trees a) n)).card
        ≤ ∑ _a : Fin (2 ^ S), (Nat.choose (P + M) k * r ^ (M - k)) :=
            Finset.sum_le_sum fun a _ => adaptive_rank_tail_bound (trees a) _ k hkM
      _ = 2 ^ S * (Nat.choose (P + M) k * r ^ (M - k)) := by
            simp [Finset.sum_const, Fintype.card_fin]

/-- **Theorem 3b (Tightened Hamming-Ball Advice-Partitioned Expectation Bound):**
`∑ n, solvedAtTree (trees (adv n)) n ≤ ∑_{k=1}^M min(r^M, 2^S * hammingTailFn M r M P k)`. -/
theorem adaptive_advice_hamming_bound {P S : ℕ}
    (adv : (Fin M → ZMod r) → Fin (2 ^ S))
    (trees : Fin (2 ^ S) → HPTree M r P) :
    ∑ n : Fin M → ZMod r, solvedAtTree (trees (adv n)) n ≤
      ∑ k ∈ Finset.Icc 1 M, min (r ^ M) (2 ^ S * hammingTailFn M r M P k) := by
  rw [sum_eq_sum_card_ge (fun n => solvedAtTree (trees (adv n)) n) M
    (fun n => solvedAtTree_le_M (trees (adv n)) n)]
  refine Finset.sum_le_sum fun k hk => ?_
  have hkM : k ≤ M := (Finset.mem_Icc.mp hk).2
  refine le_min ?_ ?_
  · calc (Finset.univ.filter _).card
        ≤ (Finset.univ : Finset (Fin M → ZMod r)).card := Finset.card_filter_le _ _
      _ = r ^ M := by simp [ZMod.card]
  · rw [card_filter_advice_partition]
    calc ∑ a : Fin (2 ^ S),
          ((Finset.univ.filter (fun n => adv n = a)).filter
            (fun n => k ≤ solvedAtTree (trees a) n)).card
        ≤ ∑ _a : Fin (2 ^ S), hammingTailFn M r M P k :=
            Finset.sum_le_sum fun a _ => adaptive_hamming_tail_bound (trees a) _ k hkM
      _ = 2 ^ S * hammingTailFn M r M P k := by
            simp [Finset.sum_const, Fintype.card_fin]

/-- **Corollary 3c (All-`M` Simultaneous Solve Bound):**
For any `S`-bit advice and depth-`P` adaptive trees, the number of `n ∈ F_r^M` for which
all `M` targets are solved simultaneously is at most `min(r^M, 2^S * C(P + M, M))`. -/
theorem adaptive_all_M_solved_bound {P S : ℕ}
    (adv : (Fin M → ZMod r) → Fin (2 ^ S))
    (trees : Fin (2 ^ S) → HPTree M r P) :
    (Finset.univ.filter (fun n : Fin M → ZMod r => solvedAtTree (trees (adv n)) n = M)).card ≤
      min (r ^ M) (2 ^ S * Nat.choose (P + M) M) := by
  refine le_min ?_ ?_
  · calc (Finset.univ.filter _).card
        ≤ (Finset.univ : Finset (Fin M → ZMod r)).card := Finset.card_filter_le _ _
      _ = r ^ M := by simp [ZMod.card]
  · have hsub :
        Finset.univ.filter (fun n : Fin M → ZMod r => solvedAtTree (trees (adv n)) n = M) ⊆
        Finset.univ.filter (fun n : Fin M → ZMod r => M ≤ solvedAtTree (trees (adv n)) n) := by
      intro n hn
      exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, le_of_eq (Finset.mem_filter.mp hn).2.symm⟩
    calc (Finset.univ.filter (fun n => solvedAtTree (trees (adv n)) n = M)).card
        ≤ (Finset.univ.filter (fun n => M ≤ solvedAtTree (trees (adv n)) n)).card :=
            Finset.card_le_card hsub
      _ = ∑ a : Fin (2 ^ S),
            ((Finset.univ.filter (fun n => adv n = a)).filter
              (fun n => M ≤ solvedAtTree (trees a) n)).card :=
            card_filter_advice_partition adv trees M
      _ ≤ ∑ _a : Fin (2 ^ S), (Nat.choose (P + M) M * r ^ (M - M)) :=
            Finset.sum_le_sum fun a _ => adaptive_rank_tail_bound (trees a) _ M le_rfl
      _ = 2 ^ S * Nat.choose (P + M) M := by
            simp [Finset.sum_const, Fintype.card_fin]

/-- **Corollary 3d (Exact `M = 1, S = 0` Sharpness):**
At `M = 1, S = 0`, `∑ n, solvedAtTree t n ≤ min r (P + 1)`, recovering the sharp
single-target adaptive bound `(P + 1) / r`. -/
theorem adaptive_M1_sharp {P : ℕ} (t : HPTree 1 r P) :
    ∑ n : Fin 1 → ZMod r, solvedAtTree t n ≤ min r (P + 1) := by
  have h := adaptive_advice_expected_bound (M := 1) (r := r) (P := P) (S := 0)
    (fun _ => ⟨0, by norm_num⟩) (fun _ => t)
  simpa using h

/-- **Theorem 4 (Exponential-Potential Adaptive Bound over `ℚ`):**
For every rational `λ ≥ 0`, `S`-bit advice, and depth-`P` adaptive trees:
`∑ n, (1 + λ)^(solvedAtTree (trees (adv n)) n) ≤ r^M + 2^S * ∑_{k=1}^M λ (1+λ)^(k-1) C(P+M, k) r^(M - k)`. -/
theorem adaptive_exp_potential_bound {P S : ℕ} (lam : ℚ) (hlam : 0 ≤ lam)
    (adv : (Fin M → ZMod r) → Fin (2 ^ S))
    (trees : Fin (2 ^ S) → HPTree M r P) :
    ∑ n : Fin M → ZMod r, (1 + lam) ^ (solvedAtTree (trees (adv n)) n) ≤
      (r : ℚ) ^ M + (2 : ℚ) ^ S *
        ∑ k ∈ Finset.Icc 1 M,
          lam * (1 + lam) ^ (k - 1) * (Nat.choose (P + M) k : ℚ) * (r : ℚ) ^ (M - k) := by
  have htel : ∀ m : ℕ, m ≤ M →
      (1 + lam) ^ m = 1 + ∑ k ∈ Finset.Icc 1 M,
        if k ≤ m then lam * (1 + lam) ^ (k - 1) else 0 := by
    intro m hm
    induction m with
    | zero =>
        simp
    | succ m ih =>
        have hstep :
            (∑ k ∈ Finset.Icc 1 M, if k ≤ m + 1 then lam * (1 + lam) ^ (k - 1) else 0) =
            (∑ k ∈ Finset.Icc 1 M, if k ≤ m then lam * (1 + lam) ^ (k - 1) else 0) +
              lam * (1 + lam) ^ m := by
          have hmem : m + 1 ∈ Finset.Icc 1 M := Finset.mem_Icc.mpr ⟨Nat.succ_pos m, hm⟩
          rw [← Finset.add_sum_erase _ _ hmem, ← Finset.add_sum_erase _ _ hmem]
          have h1 : (if m + 1 ≤ m + 1 then lam * (1 + lam) ^ (m + 1 - 1) else 0) = lam * (1 + lam) ^ m := by
            simp
          have h2 : (if m + 1 ≤ m then lam * (1 + lam) ^ (m + 1 - 1) else 0) = 0 := by
            simp
          have hrest :
              ∑ k ∈ (Finset.Icc 1 M).erase (m + 1),
                (if k ≤ m + 1 then lam * (1 + lam) ^ (k - 1) else 0) =
              ∑ k ∈ (Finset.Icc 1 M).erase (m + 1),
                (if k ≤ m then lam * (1 + lam) ^ (k - 1) else 0) := by
            refine Finset.sum_congr rfl fun k hk => ?_
            have hne : k ≠ m + 1 := (Finset.mem_erase.mp hk).1
            have hiff : k ≤ m + 1 ↔ k ≤ m := by omega
            simp [hiff]
          rw [h1, h2, zero_add, hrest, add_comm]
        calc (1 + lam) ^ (m + 1)
            = (1 + lam) ^ m + lam * (1 + lam) ^ m := by rw [pow_succ]; ring
          _ = (1 + ∑ k ∈ Finset.Icc 1 M, if k ≤ m then lam * (1 + lam) ^ (k - 1) else 0) +
              lam * (1 + lam) ^ m := by rw [ih (Nat.le_of_succ_le hm)]
          _ = 1 + ∑ k ∈ Finset.Icc 1 M, if k ≤ m + 1 then lam * (1 + lam) ^ (k - 1) else 0 := by
              rw [hstep]; ring
  have hrewrite :
      ∑ n : Fin M → ZMod r, (1 + lam) ^ (solvedAtTree (trees (adv n)) n) =
      (r : ℚ) ^ M + ∑ k ∈ Finset.Icc 1 M,
        lam * (1 + lam) ^ (k - 1) *
          ((Finset.univ.filter (fun n : Fin M → ZMod r => k ≤ solvedAtTree (trees (adv n)) n)).card : ℚ) := by
    calc ∑ n : Fin M → ZMod r, (1 + lam) ^ (solvedAtTree (trees (adv n)) n)
        = ∑ n : Fin M → ZMod r, (1 + ∑ k ∈ Finset.Icc 1 M,
            if k ≤ solvedAtTree (trees (adv n)) n then lam * (1 + lam) ^ (k - 1) else 0) :=
              Finset.sum_congr rfl fun n _ => htel _ (solvedAtTree_le_M (trees (adv n)) n)
      _ = (∑ _n : Fin M → ZMod r, (1 : ℚ)) +
          ∑ n : Fin M → ZMod r, ∑ k ∈ Finset.Icc 1 M,
            if k ≤ solvedAtTree (trees (adv n)) n then lam * (1 + lam) ^ (k - 1) else 0 :=
              Finset.sum_add_distrib
      _ = (r : ℚ) ^ M + ∑ k ∈ Finset.Icc 1 M, ∑ n : Fin M → ZMod r,
            if k ≤ solvedAtTree (trees (adv n)) n then lam * (1 + lam) ^ (k - 1) else 0 := by
              rw [Finset.sum_comm]
              simp [ZMod.card]
      _ = (r : ℚ) ^ M + ∑ k ∈ Finset.Icc 1 M,
            lam * (1 + lam) ^ (k - 1) *
              ((Finset.univ.filter (fun n : Fin M → ZMod r => k ≤ solvedAtTree (trees (adv n)) n)).card : ℚ) := by
              congr 1
              refine Finset.sum_congr rfl fun k _ => ?_
              rw [← Finset.sum_filter, Finset.sum_const, nsmul_eq_mul, mul_comm]
  rw [hrewrite, Finset.mul_sum]
  refine add_le_add le_rfl (Finset.sum_le_sum fun k hk => ?_)
  have hkM : k ≤ M := (Finset.mem_Icc.mp hk).2
  have hpart :
      (Finset.univ.filter (fun n : Fin M → ZMod r => k ≤ solvedAtTree (trees (adv n)) n)).card ≤
      2 ^ S * (Nat.choose (P + M) k * r ^ (M - k)) := by
    rw [card_filter_advice_partition]
    calc ∑ a : Fin (2 ^ S),
          ((Finset.univ.filter (fun n => adv n = a)).filter
            (fun n => k ≤ solvedAtTree (trees a) n)).card
        ≤ ∑ _a : Fin (2 ^ S), (Nat.choose (P + M) k * r ^ (M - k)) :=
            Finset.sum_le_sum fun a _ => adaptive_rank_tail_bound (trees a) _ k hkM
      _ = 2 ^ S * (Nat.choose (P + M) k * r ^ (M - k)) := by
            simp [Finset.sum_const, Fintype.card_fin]
  have hpartQ :
      ((Finset.univ.filter (fun n : Fin M → ZMod r => k ≤ solvedAtTree (trees (adv n)) n)).card : ℚ) ≤
      (2 : ℚ) ^ S * ((Nat.choose (P + M) k : ℚ) * (r : ℚ) ^ (M - k)) := by
    exact_mod_cast hpart
  have hcoeff : 0 ≤ lam * (1 + lam) ^ (k - 1) := by positivity
  calc lam * (1 + lam) ^ (k - 1) *
        ((Finset.univ.filter (fun n : Fin M → ZMod r => k ≤ solvedAtTree (trees (adv n)) n)).card : ℚ)
      ≤ lam * (1 + lam) ^ (k - 1) * ((2 : ℚ) ^ S * ((Nat.choose (P + M) k : ℚ) * (r : ℚ) ^ (M - k))) :=
          mul_le_mul_of_nonneg_left hpartQ hcoeff
    _ = (2 : ℚ) ^ S * (lam * (1 + lam) ^ (k - 1) * (Nat.choose (P + M) k : ℚ) * (r : ℚ) ^ (M - k)) := by
          ring

end AdaptiveTrees

end RankTailBarrier
