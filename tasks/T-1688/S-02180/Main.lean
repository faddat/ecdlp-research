import Mathlib

/-! T-1688: class-closure counts for the negation-map walk.

Patterns are `(Fin m -> Fin M) × (Fin m -> Fin 2)` (jump indices and sign
choices, 0 = +1, 1 = -1), the same pattern space as S-02129.  The suffix
coefficient of step `i` is the product of the signs from `i` to the end.
A pattern is *class-closed* when every per-index coefficient sum vanishes,
with no condition on the total sign: in the quotient by `{1,-1}` a total
sign of `-1` lands on `-W₀`, the same class as `W₀`.  This counts returns
to the same class, whereas the free-closed condition of S-02129 (total
sign `+1` plus vanishing per-index sums) counts returns to the same point.

Results: `2*M` class closures at `m = 2`; `12*M^2 - 6*M` at `m = 4`, with
each total-sign class contributing `6*M^2 - 3*M` (the `+1` part is the
free-closed count); `4*M*(M-1)` length-4 class closures with no lag-2
class closure at state pair `(0,2)` (steps `0,1`) and none at `(1,3)`
(steps `1,2`); hazards `1/(2*M)` and `(M-1)/(4*M^3)` for the idealised
free-jump walk.  Combinatorial constant-factor statements only; no
`o(sqrt r)` claim. -/

namespace T1688

/-- Sign value: `0` means `+1`, `1` means `-1`. -/
def sval (b : Fin 2) : ℤ := if b = 0 then 1 else -1

lemma sval_cases (b : Fin 2) : sval b = 1 ∨ sval b = -1 := by
  fin_cases b <;> simp [sval]

/-- A sign-index pattern of length `m` over a jump table of size `M`. -/
abbrev Pat (M m : ℕ) := (Fin m → Fin M) × (Fin m → Fin 2)

/-- Suffix coefficient multiplying jump `i` in the signed sum. -/
def coeff {m : ℕ} (a : Fin m → Fin 2) (i : Fin m) : ℤ :=
  ∏ j ∈ Finset.univ.filter (fun j : Fin m => i ≤ j), sval (a j)

/-- Total sign of a pattern. -/
def totalSign {M m : ℕ} (p : Pat M m) : ℤ := ∏ i, sval (p.2 i)

/-- Class closure: every per-index coefficient sum vanishes, with no
condition on the total sign. -/
def classClosed (M m : ℕ) (p : Pat M m) : Prop :=
  ∀ j : Fin M, (∑ i, if p.1 i = j then coeff p.2 i else 0) = 0

instance decidableClassClosed (M m : ℕ) (p : Pat M m) :
    Decidable (classClosed M m p) := by
  unfold classClosed
  infer_instance

/-- The finset of class-closed patterns. -/
noncomputable def classSet (M m : ℕ) : Finset (Pat M m) := by
  classical
  exact Finset.univ.filter (classClosed M m)

/-- Class-closed patterns with a prescribed total sign. -/
noncomputable def classSetSign (M m : ℕ) (t : ℤ) : Finset (Pat M m) := by
  classical
  exact Finset.univ.filter (fun p => classClosed M m p ∧ totalSign p = t)

/-- Length-4 class closures with no lag-2 class closure at state pair
`(0,2)` (steps `0,1`: equal indices and first sign `-1`) and none at
`(1,3)` (steps `1,2`). -/
noncomputable def noLagSet (M : ℕ) : Finset (Pat M 4) := by
  classical
  exact Finset.univ.filter (fun p =>
    classClosed M 4 p ∧
    ¬ (p.1 0 = p.1 1 ∧ sval (p.2 0) = -1) ∧
    ¬ (p.1 1 = p.1 2 ∧ sval (p.2 1) = -1))

lemma coeff_two_zero (a : Fin 2 → Fin 2) :
    coeff a 0 = sval (a 0) * sval (a 1) := by
  have h : Finset.univ.filter (fun j : Fin 2 => (0 : Fin 2) ≤ j) = {0, 1} := by
    decide
  simp [coeff, h, Finset.prod_pair (by norm_num : (0 : Fin 2) ≠ 1)]

lemma coeff_two_one (a : Fin 2 → Fin 2) :
    coeff a 1 = sval (a 1) := by
  have h : Finset.univ.filter (fun j : Fin 2 => (1 : Fin 2) ≤ j) = {1} := by
    decide
  simp [coeff, h]

lemma coeff_four (a : Fin 4 → Fin 2) :
    coeff a 0 = sval (a 0) * sval (a 1) * sval (a 2) * sval (a 3) ∧
    coeff a 1 = sval (a 1) * sval (a 2) * sval (a 3) ∧
    coeff a 2 = sval (a 2) * sval (a 3) ∧
    coeff a 3 = sval (a 3) := by
  have h0 : Finset.univ.filter (fun j : Fin 4 => (0 : Fin 4) ≤ j) = {0, 1, 2, 3} := by
    decide
  have h1 : Finset.univ.filter (fun j : Fin 4 => (1 : Fin 4) ≤ j) = {1, 2, 3} := by
    decide
  have h2 : Finset.univ.filter (fun j : Fin 4 => (2 : Fin 4) ≤ j) = {2, 3} := by
    decide
  have h3 : Finset.univ.filter (fun j : Fin 4 => (3 : Fin 4) ≤ j) = {3} := by
    decide
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [coeff, h0, h1, h2, h3, Fin.prod_univ_four] <;> ring

/-- Index assignments constant on two pairs: `M * M` of them. -/
lemma card_pair_eq {M : ℕ} {a b c d : Fin 4}
    (hac : a ≠ c) (had : a ≠ d) (hbc : b ≠ c) (hbd : b ≠ d)
    (hex : ∀ t : Fin 4, t = a ∨ t = b ∨ t = c ∨ t = d) :
    Fintype.card {idx : Fin 4 → Fin M // idx a = idx b ∧ idx c = idx d} = M * M := by
  have e : {idx : Fin 4 → Fin M // idx a = idx b ∧ idx c = idx d} ≃ (Fin M × Fin M) :=
    { toFun := fun p => (p.1 a, p.1 c)
      invFun := fun q => ⟨fun t => if t = a ∨ t = b then q.1 else q.2, by
        constructor
        · simp
        · simp [show ¬ (c = a ∨ c = b) from fun h => h.elim (fun h => hac h.symm) (fun h => hbc h.symm), show ¬ (d = a ∨ d = b) from fun h => h.elim (fun h => had h.symm) (fun h => hbd h.symm)]⟩
      left_inv := by
        intro p
        apply Subtype.ext
        funext t
        by_cases ht : t = a ∨ t = b
        · simp only [ht, if_true]
          rcases ht with rfl | rfl
          · rfl
          · exact p.2.1
        · have htc : t = c ∨ t = d := by
            rcases hex t with h | h | h | h
            · exact absurd (Or.inl h) ht
            · exact absurd (Or.inr h) ht
            · exact Or.inl h
            · exact Or.inr h
          have hne : ¬ (t = a ∨ t = b) := ht
          simp only [hne, if_false]
          rcases htc with rfl | rfl
          · rfl
          · exact p.2.2
      right_inv := by
        intro q
        apply Prod.ext
        · simp
        · simp [show ¬ (c = a ∨ c = b) from fun h => h.elim (fun h => hac h.symm) (fun h => hbc h.symm)] }
  rw [Fintype.card_congr e, Fintype.card_prod, Fintype.card_fin]

/-- Index assignments constant on two pairs with distinct pair values:
`M * (M - 1)` of them. -/
lemma card_pair_eq_ne {M : ℕ} {a b c d : Fin 4}
    (hac : a ≠ c) (had : a ≠ d) (hbc : b ≠ c) (hbd : b ≠ d)
    (hex : ∀ t : Fin 4, t = a ∨ t = b ∨ t = c ∨ t = d) :
    Fintype.card {idx : Fin 4 → Fin M //
      idx a = idx b ∧ idx c = idx d ∧ idx a ≠ idx c} = M * (M - 1) := by
  have e : {idx : Fin 4 → Fin M // idx a = idx b ∧ idx c = idx d ∧ idx a ≠ idx c}
      ≃ {q : Fin M × Fin M // q.1 ≠ q.2} :=
    { toFun := fun p => ⟨(p.1 a, p.1 c), p.2.2.2⟩
      invFun := fun q => ⟨fun t => if t = a ∨ t = b then q.1.1 else q.1.2, by
        refine ⟨by simp, by simp [show ¬ (c = a ∨ c = b) from fun h => h.elim (fun h => hac h.symm) (fun h => hbc h.symm), show ¬ (d = a ∨ d = b) from fun h => h.elim (fun h => had h.symm) (fun h => hbd h.symm)], ?_⟩
        simp only [show (a = a ∨ a = b) from Or.inl rfl, if_true,
          show ¬ (c = a ∨ c = b) from by
            push_neg
            exact ⟨fun h => hac h.symm, fun h => hbc h.symm⟩, if_false]
        exact q.2⟩
      left_inv := by
        intro p
        apply Subtype.ext
        funext t
        by_cases ht : t = a ∨ t = b
        · simp only [ht, if_true]
          rcases ht with rfl | rfl
          · rfl
          · exact p.2.1
        · have htc : t = c ∨ t = d := by
            rcases hex t with h | h | h | h
            · exact absurd (Or.inl h) ht
            · exact absurd (Or.inr h) ht
            · exact Or.inl h
            · exact Or.inr h
          simp only [ht, if_false]
          rcases htc with rfl | rfl
          · rfl
          · exact p.2.2.1
      right_inv := by
        intro q
        apply Subtype.ext
        apply Prod.ext
        · simp
        · simp [show ¬ (c = a ∨ c = b) from fun h => h.elim (fun h => hac h.symm) (fun h => hbc h.symm)] }
  rw [Fintype.card_congr e]
  have hdiag : Fintype.card {q : Fin M × Fin M // q.1 = q.2} = M := by
    have e2 : {q : Fin M × Fin M // q.1 = q.2} ≃ Fin M :=
      { toFun := fun q => q.1.1
        invFun := fun x => ⟨(x, x), rfl⟩
        left_inv := by
          intro q
          apply Subtype.ext
          apply Prod.ext
          · rfl
          · show q.1.1 = q.1.2
            exact q.2
        right_inv := by intro x; rfl }
    rw [Fintype.card_congr e2, Fintype.card_fin]
  rw [Fintype.card_subtype_compl, hdiag, Fintype.card_prod, Fintype.card_fin,
    Nat.mul_sub, Nat.mul_one]

/-- Union of the two cross pairings: `2 * M^2 - M` index assignments. -/
lemma card_pair_union {M : ℕ} {a b c d : Fin 4}
    (hab : a ≠ b) (hac : a ≠ c) (had : a ≠ d)
    (hbc : b ≠ c) (hbd : b ≠ d) (hcd : c ≠ d)
    (hex : ∀ t : Fin 4, t = a ∨ t = b ∨ t = c ∨ t = d) :
    Fintype.card {idx : Fin 4 → Fin M //
      (idx a = idx b ∧ idx c = idx d) ∨ (idx a = idx d ∧ idx c = idx b)}
      = 2 * M ^ 2 - M := by
  classical
  let S1 : Finset (Fin 4 → Fin M) :=
    Finset.univ.filter (fun idx => idx a = idx b ∧ idx c = idx d)
  let S2 : Finset (Fin 4 → Fin M) :=
    Finset.univ.filter (fun idx => idx a = idx d ∧ idx c = idx b)
  have hU : Finset.univ.filter (fun idx =>
      (idx a = idx b ∧ idx c = idx d) ∨ (idx a = idx d ∧ idx c = idx b))
      = S1 ∪ S2 := by
    ext idx
    simp [S1, S2, or_and_right]
  have hcard1 : S1.card = M * M := by
    have h := card_pair_eq (M := M) hac had hbc hbd hex
    rw [Fintype.card_subtype] at h
    exact h
  have hcard2 : S2.card = M * M := by
    have h := card_pair_eq (M := M) (a := a) (b := d) (c := c) (d := b)
      hac hab (Ne.symm hcd) (Ne.symm hbd) (fun t => by
        rcases hex t with h | h | h | h
        · exact Or.inl h
        · exact Or.inr (Or.inr (Or.inr h))
        · exact Or.inr (Or.inr (Or.inl h))
        · exact Or.inr (Or.inl h))
    rw [Fintype.card_subtype] at h
    exact h
  have hcardI : (S1 ∩ S2).card = M := by
    have hI : S1 ∩ S2 = Finset.univ.filter (fun idx =>
        (idx a = idx b ∧ idx c = idx d) ∧ (idx a = idx d ∧ idx c = idx b)) := by
      ext idx
      simp [S1, S2, and_assoc]
    rw [hI, ← Fintype.card_subtype]
    have e : {idx : Fin 4 → Fin M //
        (idx a = idx b ∧ idx c = idx d) ∧ (idx a = idx d ∧ idx c = idx b)}
        ≃ Fin M :=
      { toFun := fun p => p.1 a
        invFun := fun x => ⟨fun _ => x, by simp⟩
        left_inv := by
          intro p
          apply Subtype.ext
          funext t
          show p.1 a = p.1 t
          rcases hex t with rfl | rfl | rfl | rfl
          · rfl
          · exact p.2.1.1
          · exact p.2.2.1.trans p.2.1.2.symm
          · exact p.2.2.1
        right_inv := by intro x; rfl }
    rw [Fintype.card_congr e, Fintype.card_fin]
  have h := Finset.card_union_add_card_inter S1 S2
  rw [hcard1, hcard2, hcardI] at h
  rw [Fintype.card_subtype, hU]
  have hsq : M * M = M ^ 2 := by ring
  omega

/-- Length-2 index assignments with equal indices: `M` of them. -/
lemma card_idx_eq_two {M : ℕ} :
    Fintype.card {idx : Fin 2 → Fin M // idx 0 = idx 1} = M := by
  have e : {idx : Fin 2 → Fin M // idx 0 = idx 1} ≃ Fin M :=
    { toFun := fun p => p.1 0
      invFun := fun x => ⟨fun _ => x, rfl⟩
      left_inv := by
        intro p
        apply Subtype.ext
        funext t
        show p.1 0 = p.1 t
        fin_cases t
        · rfl
        · exact p.2
      right_inv := by intro x; rfl }
  rw [Fintype.card_congr e, Fintype.card_fin]


/-- The six sign words of length 4 whose suffix coefficients sum to zero.
`w1, w2` have coefficient pattern `(-,-,+,+)` / `(+,+,-,-)`;
`w3, w4` have `(+,-,-,+)` / `(-,+,+,-)`;
`w5, w6` have `(-,+,-,+)` / `(+,-,+,-)`. -/
def w1 : Fin 4 → Fin 2 := fun i => if i = 0 then 0 else if i = 1 then 1 else if i = 2 then 0 else 0
def w2 : Fin 4 → Fin 2 := fun i => if i = 0 then 0 else if i = 1 then 1 else if i = 2 then 0 else 1
def w3 : Fin 4 → Fin 2 := fun i => if i = 0 then 1 else if i = 1 then 0 else if i = 2 then 1 else 0
def w4 : Fin 4 → Fin 2 := fun i => if i = 0 then 1 else if i = 1 then 0 else if i = 2 then 1 else 1
def w5 : Fin 4 → Fin 2 := fun i => if i = 0 then 1 else if i = 1 then 1 else if i = 2 then 1 else 0
def w6 : Fin 4 → Fin 2 := fun i => if i = 0 then 1 else if i = 1 then 1 else if i = 2 then 1 else 1

lemma sign4_classify (a : Fin 4 → Fin 2) (h : (∑ i, coeff a i) = 0) :
    a = w1 ∨ a = w2 ∨ a = w3 ∨ a = w4 ∨ a = w5 ∨ a = w6 := by
  revert h
  revert a
  decide

/-- Per-index sums with coefficient pattern `(-,-,+,+)` vanish exactly for
the cross pairings of `{0,1}` with `{2,3}`. -/
lemma zeroSum_mmpp {M : ℕ} (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (if idx 0 = j then (-1 : ℤ) else 0) +
        (if idx 1 = j then (-1 : ℤ) else 0) +
        (if idx 2 = j then (1 : ℤ) else 0) +
        (if idx 3 = j then (1 : ℤ) else 0) = 0) ↔
      (idx 0 = idx 2 ∧ idx 1 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 1 = idx 2) := by
  constructor
  · intro h
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h02, h13⟩ | ⟨h03, h12⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j1 : idx 1 = j
      all_goals simp_all only [↓reduceIte, h02, h13] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j1 : idx 1 = j
      all_goals simp_all only [↓reduceIte, h03, h12] <;> omega

lemma zeroSum_ppmm {M : ℕ} (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (if idx 0 = j then (1 : ℤ) else 0) +
        (if idx 1 = j then (1 : ℤ) else 0) +
        (if idx 2 = j then (-1 : ℤ) else 0) +
        (if idx 3 = j then (-1 : ℤ) else 0) = 0) ↔
      (idx 0 = idx 2 ∧ idx 1 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 1 = idx 2) := by
  constructor
  · intro h
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h02, h13⟩ | ⟨h03, h12⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j1 : idx 1 = j
      all_goals simp_all only [↓reduceIte, h02, h13] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j1 : idx 1 = j
      all_goals simp_all only [↓reduceIte, h03, h12] <;> omega

lemma zeroSum_pmmp {M : ℕ} (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (if idx 0 = j then (1 : ℤ) else 0) +
        (if idx 1 = j then (-1 : ℤ) else 0) +
        (if idx 2 = j then (-1 : ℤ) else 0) +
        (if idx 3 = j then (1 : ℤ) else 0) = 0) ↔
      (idx 0 = idx 1 ∧ idx 3 = idx 2) ∨ (idx 0 = idx 2 ∧ idx 3 = idx 1) := by
  constructor
  · intro h
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h01, h32⟩ | ⟨h02, h31⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j3 : idx 3 = j
      all_goals simp_all only [↓reduceIte, h01, h32] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j3 : idx 3 = j
      all_goals simp_all only [↓reduceIte, h02, h31] <;> omega

lemma zeroSum_mppm {M : ℕ} (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (if idx 0 = j then (-1 : ℤ) else 0) +
        (if idx 1 = j then (1 : ℤ) else 0) +
        (if idx 2 = j then (1 : ℤ) else 0) +
        (if idx 3 = j then (-1 : ℤ) else 0) = 0) ↔
      (idx 0 = idx 1 ∧ idx 3 = idx 2) ∨ (idx 0 = idx 2 ∧ idx 3 = idx 1) := by
  constructor
  · intro h
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h01, h32⟩ | ⟨h02, h31⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j3 : idx 3 = j
      all_goals simp_all only [↓reduceIte, h01, h32] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j3 : idx 3 = j
      all_goals simp_all only [↓reduceIte, h02, h31] <;> omega

lemma zeroSum_mpmp {M : ℕ} (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (if idx 0 = j then (-1 : ℤ) else 0) +
        (if idx 1 = j then (1 : ℤ) else 0) +
        (if idx 2 = j then (-1 : ℤ) else 0) +
        (if idx 3 = j then (1 : ℤ) else 0) = 0) ↔
      (idx 0 = idx 1 ∧ idx 2 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 2 = idx 1) := by
  constructor
  · intro h
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h01, h23⟩ | ⟨h03, h21⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j2 : idx 2 = j
      all_goals simp_all only [↓reduceIte, h01, h23] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j2 : idx 2 = j
      all_goals simp_all only [↓reduceIte, h03, h21] <;> omega

lemma zeroSum_pmpm {M : ℕ} (idx : Fin 4 → Fin M) :
    (∀ j : Fin M, (if idx 0 = j then (1 : ℤ) else 0) +
        (if idx 1 = j then (-1 : ℤ) else 0) +
        (if idx 2 = j then (1 : ℤ) else 0) +
        (if idx 3 = j then (-1 : ℤ) else 0) = 0) ↔
      (idx 0 = idx 1 ∧ idx 2 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 2 = idx 1) := by
  constructor
  · intro h
    have h0 := h (idx 0)
    have h1 := h (idx 1)
    have h2 := h (idx 2)
    have h3 := h (idx 3)
    simp only [↓reduceIte] at h0 h1 h2 h3
    omega
  · rintro (⟨h01, h23⟩ | ⟨h03, h21⟩)
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j2 : idx 2 = j
      all_goals simp_all only [↓reduceIte, h01, h23] <;> omega
    · intro j
      by_cases j0 : idx 0 = j <;> by_cases j2 : idx 2 = j
      all_goals simp_all only [↓reduceIte, h03, h21] <;> omega

lemma classClosed_w1 {M : ℕ} (idx : Fin 4 → Fin M) :
    classClosed M 4 (idx, w1) ↔
      (idx 0 = idx 2 ∧ idx 1 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 1 = idx 2) := by
  unfold classClosed
  simp only [Fin.sum_univ_four]
  have hc : coeff w1 0 = -1 ∧ coeff w1 1 = -1 ∧ coeff w1 2 = 1 ∧ coeff w1 3 = 1 := by
    decide
  rw [hc.1, hc.2.1, hc.2.2.1, hc.2.2.2]
  exact zeroSum_mmpp idx

lemma classClosed_w2 {M : ℕ} (idx : Fin 4 → Fin M) :
    classClosed M 4 (idx, w2) ↔
      (idx 0 = idx 2 ∧ idx 1 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 1 = idx 2) := by
  unfold classClosed
  simp only [Fin.sum_univ_four]
  have hc : coeff w2 0 = 1 ∧ coeff w2 1 = 1 ∧ coeff w2 2 = -1 ∧ coeff w2 3 = -1 := by
    decide
  rw [hc.1, hc.2.1, hc.2.2.1, hc.2.2.2]
  exact zeroSum_ppmm idx

lemma classClosed_w3 {M : ℕ} (idx : Fin 4 → Fin M) :
    classClosed M 4 (idx, w3) ↔
      (idx 0 = idx 1 ∧ idx 3 = idx 2) ∨ (idx 0 = idx 2 ∧ idx 3 = idx 1) := by
  unfold classClosed
  simp only [Fin.sum_univ_four]
  have hc : coeff w3 0 = 1 ∧ coeff w3 1 = -1 ∧ coeff w3 2 = -1 ∧ coeff w3 3 = 1 := by
    decide
  rw [hc.1, hc.2.1, hc.2.2.1, hc.2.2.2]
  exact zeroSum_pmmp idx

lemma classClosed_w4 {M : ℕ} (idx : Fin 4 → Fin M) :
    classClosed M 4 (idx, w4) ↔
      (idx 0 = idx 1 ∧ idx 3 = idx 2) ∨ (idx 0 = idx 2 ∧ idx 3 = idx 1) := by
  unfold classClosed
  simp only [Fin.sum_univ_four]
  have hc : coeff w4 0 = -1 ∧ coeff w4 1 = 1 ∧ coeff w4 2 = 1 ∧ coeff w4 3 = -1 := by
    decide
  rw [hc.1, hc.2.1, hc.2.2.1, hc.2.2.2]
  exact zeroSum_mppm idx

lemma classClosed_w5 {M : ℕ} (idx : Fin 4 → Fin M) :
    classClosed M 4 (idx, w5) ↔
      (idx 0 = idx 1 ∧ idx 2 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 2 = idx 1) := by
  unfold classClosed
  simp only [Fin.sum_univ_four]
  have hc : coeff w5 0 = -1 ∧ coeff w5 1 = 1 ∧ coeff w5 2 = -1 ∧ coeff w5 3 = 1 := by
    decide
  rw [hc.1, hc.2.1, hc.2.2.1, hc.2.2.2]
  exact zeroSum_mpmp idx

lemma classClosed_w6 {M : ℕ} (idx : Fin 4 → Fin M) :
    classClosed M 4 (idx, w6) ↔
      (idx 0 = idx 1 ∧ idx 2 = idx 3) ∨ (idx 0 = idx 3 ∧ idx 2 = idx 1) := by
  unfold classClosed
  simp only [Fin.sum_univ_four]
  have hc : coeff w6 0 = 1 ∧ coeff w6 1 = -1 ∧ coeff w6 2 = 1 ∧ coeff w6 3 = -1 := by
    decide
  rw [hc.1, hc.2.1, hc.2.2.1, hc.2.2.2]
  exact zeroSum_pmpm idx


lemma card_subtype_empty {α : Type*} [Fintype α] {P : α → Prop} [DecidablePred P]
    (h : ∀ x, ¬ P x) :
    Fintype.card {x // P x} = 0 :=
  Fintype.card_eq_zero_iff.mpr ⟨fun x => h x.1 x.2⟩

lemma not_classClosed_of_coeff_sum_ne {M m : ℕ} {idx : Fin m → Fin M}
    {a : Fin m → Fin 2} (h : (∑ i, coeff a i) ≠ 0) :
    ¬ classClosed M m (idx, a) := by
  intro hc
  apply h
  have hsum : (∑ j, ∑ i, if idx i = j then coeff a i else 0) = 0 :=
    Finset.sum_eq_zero fun j _ => hc j
  rw [Finset.sum_comm] at hsum
  have hinner : ∀ i, (∑ j, if idx i = j then coeff a i else 0) = coeff a i := by
    intro i
    simp
  simp_rw [hinner] at hsum
  exact hsum

lemma card_pat_subtype {M m : ℕ} (P : Pat M m → Prop) [DecidablePred P] :
    Fintype.card {p : Pat M m // P p}
      = ∑ a, Fintype.card {idx : Fin m → Fin M // P (idx, a)} := by
  have e : {p : Pat M m // P p} ≃ Σ a, {idx : Fin m → Fin M // P (idx, a)} :=
    { toFun := fun p => ⟨p.1.2, ⟨p.1.1, p.2⟩⟩
      invFun := fun q => ⟨(q.2.1, q.1), q.2.2⟩
      left_inv := fun p => rfl
      right_inv := fun q => rfl }
  rw [Fintype.card_congr e, Fintype.card_sigma]

lemma sum_ite_const {α : Type*} [Fintype α] (P : α → Prop) [DecidablePred P]
    (K : ℕ) :
    (∑ a, if P a then K else 0) = (Finset.univ.filter P).card * K := by
  rw [← Finset.sum_filter]
  simp [Finset.sum_const, Nat.mul_comm]

lemma arith_counts (M : ℕ) :
    6 * (2 * M ^ 2 - M) = 12 * M ^ 2 - 6 * M ∧
    3 * (2 * M ^ 2 - M) = 6 * M ^ 2 - 3 * M := by
  have hM : M ≤ 2 * M ^ 2 := by
    rcases M with _ | M
    · simp
    · have h : M + 1 ≤ (M + 1) ^ 2 := Nat.le_self_pow (by norm_num) _
      omega
  constructor <;> omega

/-- For a fixed sign word, the class-closed index assignments at `m = 4`:
`2*M^2 - M` if the coefficients sum to zero, else none. -/
lemma card_idx_classClosed_four {M : ℕ} (a : Fin 4 → Fin 2) :
    Fintype.card {idx : Fin 4 → Fin M // classClosed M 4 (idx, a)}
      = if (∑ i, coeff a i) = 0 then 2 * M ^ 2 - M else 0 := by
  by_cases hsum : (∑ i, coeff a i) = 0
  · rw [if_pos hsum]
    rcases sign4_classify a hsum with rfl | rfl | rfl | rfl | rfl | rfl
    · rw [Fintype.card_congr (Equiv.subtypeEquivRight fun idx => classClosed_w1 idx)]
      exact card_pair_union (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)
    · rw [Fintype.card_congr (Equiv.subtypeEquivRight fun idx => classClosed_w2 idx)]
      exact card_pair_union (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)
    · rw [Fintype.card_congr (Equiv.subtypeEquivRight fun idx => classClosed_w3 idx)]
      exact card_pair_union (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)
    · rw [Fintype.card_congr (Equiv.subtypeEquivRight fun idx => classClosed_w4 idx)]
      exact card_pair_union (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)
    · rw [Fintype.card_congr (Equiv.subtypeEquivRight fun idx => classClosed_w5 idx)]
      exact card_pair_union (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)
    · rw [Fintype.card_congr (Equiv.subtypeEquivRight fun idx => classClosed_w6 idx)]
      exact card_pair_union (by decide) (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)
  · rw [if_neg hsum]
    exact card_subtype_empty fun idx => not_classClosed_of_coeff_sum_ne hsum

/-- Fixed sign word and total sign at `m = 4`. -/
lemma card_idx_classClosed_four_sign {M : ℕ} (a : Fin 4 → Fin 2) (t : ℤ) :
    Fintype.card {idx : Fin 4 → Fin M //
        classClosed M 4 (idx, a) ∧ totalSign (idx, a) = t}
      = if (∑ i, coeff a i) = 0 ∧ (∏ i, sval (a i)) = t
        then 2 * M ^ 2 - M else 0 := by
  by_cases h : (∑ i, coeff a i) = 0 ∧ (∏ i, sval (a i)) = t
  · rw [if_pos h]
    have e : {idx : Fin 4 → Fin M //
          classClosed M 4 (idx, a) ∧ totalSign (idx, a) = t}
        ≃ {idx : Fin 4 → Fin M // classClosed M 4 (idx, a)} :=
      Equiv.subtypeEquivRight fun idx =>
        ⟨fun hh => hh.1, fun hh => ⟨hh, h.2⟩⟩
    rw [Fintype.card_congr e, card_idx_classClosed_four, if_pos h.1]
  · rw [if_neg h]
    apply card_subtype_empty
    intro idx hh
    apply h
    constructor
    · by_contra hs
      exact not_classClosed_of_coeff_sum_ne hs hh.1
    · exact hh.2

/-- Fixed sign word, no lag-2 class closure at `(0,2)` or `(1,3)`. -/
lemma card_idx_noLag {M : ℕ} (a : Fin 4 → Fin 2) :
    Fintype.card {idx : Fin 4 → Fin M //
        classClosed M 4 (idx, a) ∧
        ¬ (idx 0 = idx 1 ∧ sval (a 0) = -1) ∧
        ¬ (idx 1 = idx 2 ∧ sval (a 1) = -1)}
      = if a = w1 ∨ a = w2 ∨ a = w3 ∨ a = w4 then M * (M - 1) else 0 := by
  by_cases hsum : (∑ i, coeff a i) = 0
  · rcases sign4_classify a hsum with rfl | rfl | rfl | rfl | rfl | rfl
    · rw [if_pos (Or.inl rfl)]
      have hiff : ∀ idx : Fin 4 → Fin M,
          (classClosed M 4 (idx, w1) ∧
            ¬ (idx 0 = idx 1 ∧ sval (w1 0) = -1) ∧
            ¬ (idx 1 = idx 2 ∧ sval (w1 1) = -1)) ↔
          (idx 0 = idx 2 ∧ idx 1 = idx 3 ∧ idx 0 ≠ idx 1) := by
        intro idx
        have hs0 : sval (w1 0) = 1 := by decide
        have hs1 : sval (w1 1) = -1 := by decide
        rw [classClosed_w1, hs0, hs1]
        constructor
        · rintro ⟨hpair, -, hlag⟩
          have h12 : idx 1 ≠ idx 2 := fun hh => hlag ⟨hh, rfl⟩
          rcases hpair with ⟨h02, h13⟩ | ⟨-, h12'⟩
          · exact ⟨h02, h13, fun h01 => h12 (h01.symm.trans h02)⟩
          · exact absurd h12' h12
        · rintro ⟨h02, h13, h01⟩
          exact ⟨Or.inl ⟨h02, h13⟩, by simp,
            fun hh => h01 (h02.trans hh.1.symm)⟩
      rw [Fintype.card_congr (Equiv.subtypeEquivRight hiff)]
      exact card_pair_eq_ne (by decide) (by decide) (by decide) (by decide)
        (by decide)
    · rw [if_pos (Or.inr (Or.inl rfl))]
      have hiff : ∀ idx : Fin 4 → Fin M,
          (classClosed M 4 (idx, w2) ∧
            ¬ (idx 0 = idx 1 ∧ sval (w2 0) = -1) ∧
            ¬ (idx 1 = idx 2 ∧ sval (w2 1) = -1)) ↔
          (idx 0 = idx 2 ∧ idx 1 = idx 3 ∧ idx 0 ≠ idx 1) := by
        intro idx
        have hs0 : sval (w2 0) = 1 := by decide
        have hs1 : sval (w2 1) = -1 := by decide
        rw [classClosed_w2, hs0, hs1]
        constructor
        · rintro ⟨hpair, -, hlag⟩
          have h12 : idx 1 ≠ idx 2 := fun hh => hlag ⟨hh, rfl⟩
          rcases hpair with ⟨h02, h13⟩ | ⟨-, h12'⟩
          · exact ⟨h02, h13, fun h01 => h12 (h01.symm.trans h02)⟩
          · exact absurd h12' h12
        · rintro ⟨h02, h13, h01⟩
          exact ⟨Or.inl ⟨h02, h13⟩, by simp,
            fun hh => h01 (h02.trans hh.1.symm)⟩
      rw [Fintype.card_congr (Equiv.subtypeEquivRight hiff)]
      exact card_pair_eq_ne (by decide) (by decide) (by decide) (by decide)
        (by decide)
    · rw [if_pos (Or.inr (Or.inr (Or.inl rfl)))]
      have hiff : ∀ idx : Fin 4 → Fin M,
          (classClosed M 4 (idx, w3) ∧
            ¬ (idx 0 = idx 1 ∧ sval (w3 0) = -1) ∧
            ¬ (idx 1 = idx 2 ∧ sval (w3 1) = -1)) ↔
          (idx 0 = idx 2 ∧ idx 3 = idx 1 ∧ idx 0 ≠ idx 3) := by
        intro idx
        have hs0 : sval (w3 0) = -1 := by decide
        have hs1 : sval (w3 1) = 1 := by decide
        rw [classClosed_w3, hs0, hs1]
        constructor
        · rintro ⟨hpair, hlag, -⟩
          have h01 : idx 0 ≠ idx 1 := fun hh => hlag ⟨hh, rfl⟩
          rcases hpair with ⟨h01', -⟩ | ⟨h02, h31⟩
          · exact absurd h01' h01
          · exact ⟨h02, h31, fun h03 => h01 (h03.trans h31)⟩
        · rintro ⟨h02, h31, h03⟩
          exact ⟨Or.inr ⟨h02, h31⟩,
            fun hh => h03 (hh.1.trans h31.symm), by simp⟩
      rw [Fintype.card_congr (Equiv.subtypeEquivRight hiff)]
      exact card_pair_eq_ne (by decide) (by decide) (by decide) (by decide)
        (by decide)
    · rw [if_pos (Or.inr (Or.inr (Or.inr rfl)))]
      have hiff : ∀ idx : Fin 4 → Fin M,
          (classClosed M 4 (idx, w4) ∧
            ¬ (idx 0 = idx 1 ∧ sval (w4 0) = -1) ∧
            ¬ (idx 1 = idx 2 ∧ sval (w4 1) = -1)) ↔
          (idx 0 = idx 2 ∧ idx 3 = idx 1 ∧ idx 0 ≠ idx 3) := by
        intro idx
        have hs0 : sval (w4 0) = -1 := by decide
        have hs1 : sval (w4 1) = 1 := by decide
        rw [classClosed_w4, hs0, hs1]
        constructor
        · rintro ⟨hpair, hlag, -⟩
          have h01 : idx 0 ≠ idx 1 := fun hh => hlag ⟨hh, rfl⟩
          rcases hpair with ⟨h01', -⟩ | ⟨h02, h31⟩
          · exact absurd h01' h01
          · exact ⟨h02, h31, fun h03 => h01 (h03.trans h31)⟩
        · rintro ⟨h02, h31, h03⟩
          exact ⟨Or.inr ⟨h02, h31⟩,
            fun hh => h03 (hh.1.trans h31.symm), by simp⟩
      rw [Fintype.card_congr (Equiv.subtypeEquivRight hiff)]
      exact card_pair_eq_ne (by decide) (by decide) (by decide) (by decide)
        (by decide)
    · rw [if_neg (by decide)]
      apply card_subtype_empty
      intro idx hh
      have hs0 : sval (w5 0) = -1 := by decide
      have hs1 : sval (w5 1) = -1 := by decide
      have h01 : idx 0 ≠ idx 1 := fun hh2 => hh.2.1 ⟨hh2, hs0⟩
      have h12 : idx 1 ≠ idx 2 := fun hh2 => hh.2.2 ⟨hh2, hs1⟩
      rcases (classClosed_w5 idx).mp hh.1 with ⟨h01', -⟩ | ⟨-, h21⟩
      · exact h01 h01'
      · exact h12 h21.symm
    · rw [if_neg (by decide)]
      apply card_subtype_empty
      intro idx hh
      have hs0 : sval (w6 0) = -1 := by decide
      have hs1 : sval (w6 1) = -1 := by decide
      have h01 : idx 0 ≠ idx 1 := fun hh2 => hh.2.1 ⟨hh2, hs0⟩
      have h12 : idx 1 ≠ idx 2 := fun hh2 => hh.2.2 ⟨hh2, hs1⟩
      rcases (classClosed_w6 idx).mp hh.1 with ⟨h01', -⟩ | ⟨-, h21⟩
      · exact h01 h01'
      · exact h12 h21.symm
  · rw [if_neg]
    · exact card_subtype_empty fun idx hh =>
        not_classClosed_of_coeff_sum_ne hsum hh.1
    · rintro (rfl | rfl | rfl | rfl) <;> exact hsum (by decide)

lemma classClosed_two_iff {M : ℕ} (idx : Fin 2 → Fin M) (a : Fin 2 → Fin 2) :
    classClosed M 2 (idx, a) ↔ idx 0 = idx 1 ∧ sval (a 0) = -1 := by
  unfold classClosed
  simp only [Fin.sum_univ_two, coeff_two_zero, coeff_two_one]
  constructor
  · intro h
    have h0 := h (idx 0)
    simp only [↓reduceIte] at h0
    by_cases heq : idx 1 = idx 0
    · simp only [heq, ↓reduceIte] at h0
      refine ⟨heq.symm, ?_⟩
      rcases sval_cases (a 0) with hs | hs <;>
        rcases sval_cases (a 1) with hs1 | hs1 <;>
        simp [hs, hs1] at h0 ⊢
    · simp only [heq, ↓reduceIte] at h0
      rcases sval_cases (a 0) with hs | hs <;>
        rcases sval_cases (a 1) with hs1 | hs1 <;>
        simp [hs, hs1] at h0
  · rintro ⟨heq, hs⟩
    intro j
    by_cases hj : idx 0 = j
    · have hj1 : idx 1 = j := heq.symm.trans hj
      simp [hj, hj1, hs]
    · have hj1 : idx 1 ≠ j := fun hh => hj (heq.trans hh)
      simp [hj, hj1]

lemma card_idx_classClosed_two {M : ℕ} (a : Fin 2 → Fin 2) :
    Fintype.card {idx : Fin 2 → Fin M // classClosed M 2 (idx, a)}
      = if sval (a 0) = -1 then M else 0 := by
  by_cases hs : sval (a 0) = -1
  · rw [if_pos hs]
    have e : {idx : Fin 2 → Fin M // classClosed M 2 (idx, a)}
        ≃ {idx : Fin 2 → Fin M // idx 0 = idx 1} :=
      Equiv.subtypeEquivRight fun idx =>
        ⟨fun hh => ((classClosed_two_iff idx a).mp hh).1,
         fun hh => (classClosed_two_iff idx a).mpr ⟨hh, hs⟩⟩
    rw [Fintype.card_congr e]
    exact card_idx_eq_two
  · rw [if_neg hs]
    exact card_subtype_empty fun idx hh =>
      hs ((classClosed_two_iff idx a).mp hh).2


/-- Free closure in the sense of S-02129: total sign `+1` and vanishing
per-index coefficient sums (return to the same point, not just the class). -/
def freeClosed (M m : ℕ) (p : Pat M m) : Prop :=
  totalSign p = 1 ∧ classClosed M m p

noncomputable def freeClosedSet (M m : ℕ) : Finset (Pat M m) := by
  classical
  exact Finset.univ.filter (freeClosed M m)

/-- Length-2 class closures: `2 * M`. -/
theorem classSet_two_card (M : ℕ) : (classSet M 2).card = 2 * M := by
  classical
  unfold classSet
  rw [← Fintype.card_subtype, card_pat_subtype]
  have hsum : (∑ a, Fintype.card {idx : Fin 2 → Fin M // classClosed M 2 (idx, a)})
      = ∑ a : Fin 2 → Fin 2, if sval (a 0) = -1 then M else 0 :=
    Finset.sum_congr rfl fun a _ => card_idx_classClosed_two a
  rw [hsum, sum_ite_const]
  have hfilter : (Finset.univ.filter
      (fun a : Fin 2 → Fin 2 => sval (a 0) = -1)).card = 2 := by decide
  rw [hfilter]

/-- Length-4 class closures: `12 * M^2 - 6 * M`, twice the free-closed
(point-closure) count. -/
theorem classSet_four_card (M : ℕ) :
    (classSet M 4).card = 12 * M ^ 2 - 6 * M := by
  classical
  unfold classSet
  rw [← Fintype.card_subtype, card_pat_subtype]
  have hsum : (∑ a, Fintype.card {idx : Fin 4 → Fin M // classClosed M 4 (idx, a)})
      = ∑ a, if (∑ i, coeff a i) = 0 then 2 * M ^ 2 - M else 0 :=
    Finset.sum_congr rfl fun a _ => card_idx_classClosed_four a
  rw [hsum, sum_ite_const]
  have hfilter : (Finset.univ.filter
      (fun a : Fin 4 → Fin 2 => (∑ i, coeff a i) = 0)).card = 6 := by decide
  rw [hfilter]
  exact (arith_counts M).1

/-- Decomposition by total sign: each of the two total-sign classes
contributes exactly `6 * M^2 - 3 * M` length-4 class closures. -/
theorem classSetSign_four_card (M : ℕ) {t : ℤ} (ht : t = 1 ∨ t = -1) :
    (classSetSign M 4 t).card = 6 * M ^ 2 - 3 * M := by
  classical
  unfold classSetSign
  rw [← Fintype.card_subtype, card_pat_subtype]
  have hsum : (∑ a, Fintype.card {idx : Fin 4 → Fin M //
        classClosed M 4 (idx, a) ∧ totalSign (idx, a) = t})
      = ∑ a, if (∑ i, coeff a i) = 0 ∧ (∏ i, sval (a i)) = t
        then 2 * M ^ 2 - M else 0 :=
    Finset.sum_congr rfl fun a _ => card_idx_classClosed_four_sign a t
  rw [hsum, sum_ite_const]
  have hfilter : (Finset.univ.filter
      (fun a : Fin 4 → Fin 2 => (∑ i, coeff a i) = 0 ∧ (∏ i, sval (a i)) = t)).card
      = 3 := by
    rcases ht with rfl | rfl <;> decide
  rw [hfilter]
  exact (arith_counts M).2

/-- The `s = +1` part recovers the free-closed count of S-02129. -/
theorem freeClosedSet_four_card (M : ℕ) :
    (freeClosedSet M 4).card = 6 * M ^ 2 - 3 * M := by
  classical
  have h : freeClosedSet M 4 = classSetSign M 4 1 := by
    ext p
    simp [freeClosedSet, classSetSign, freeClosed, and_comm]
  rw [h]
  exact classSetSign_four_card M (Or.inl rfl)

/-- Length-4 class closures with no lag-2 class closure at state pair
`(0,2)` and none at `(1,3)`: `4 * M * (M - 1)`. -/
theorem noLagSet_card (M : ℕ) : (noLagSet M).card = 4 * M * (M - 1) := by
  classical
  unfold noLagSet
  rw [← Fintype.card_subtype, card_pat_subtype]
  have hsum : (∑ a, Fintype.card {idx : Fin 4 → Fin M //
        classClosed M 4 (idx, a) ∧
        ¬ (idx 0 = idx 1 ∧ sval (a 0) = -1) ∧
        ¬ (idx 1 = idx 2 ∧ sval (a 1) = -1)})
      = ∑ a, if a = w1 ∨ a = w2 ∨ a = w3 ∨ a = w4 then M * (M - 1) else 0 :=
    Finset.sum_congr rfl fun a _ => card_idx_noLag a
  rw [hsum, sum_ite_const]
  have hfilter : (Finset.univ.filter
      (fun a : Fin 4 → Fin 2 => a = w1 ∨ a = w2 ∨ a = w3 ∨ a = w4)).card
      = 4 := by decide
  rw [hfilter]
  ring

/-- Per-addition lag-2 hazard of the idealised free-jump walk: the
class-closure count divided by the pattern-space size `(2*M)^2`.
This is a statement about the idealised walk only, not about any
measured walk. -/
theorem hazard_lag2 {M : ℕ} (hM : 0 < M) :
    ((classSet M 2).card : ℚ) / (2 * M) ^ 2 = 1 / (2 * M) := by
  rw [classSet_two_card]
  have hM' : (M : ℚ) ≠ 0 := by exact_mod_cast ne_of_gt hM
  push_cast
  field_simp

/-- Per-addition lag-4 hazard of the idealised free-jump walk, counting
only class closures not pre-empted by a lag-2 class closure at `(0,2)`
or `(1,3)`: the count divided by `(2*M)^4`.  Idealised walk only. -/
theorem hazard_lag4 {M : ℕ} (hM : 0 < M) :
    ((noLagSet M).card : ℚ) / (2 * M) ^ 4 = ((M : ℚ) - 1) / (4 * M ^ 3) := by
  rw [noLagSet_card]
  have hM' : (M : ℚ) ≠ 0 := by exact_mod_cast ne_of_gt hM
  have hcast : ((4 * M * (M - 1) : ℕ) : ℚ) = 4 * (M : ℚ) * ((M : ℚ) - 1) := by
    push_cast [Nat.cast_sub hM]
    ring
  rw [hcast]
  push_cast
  field_simp
  ring

/-- The four cardinalities evaluated at `M = 2, 3, 4, 6, 8`
(lag-2, lag-4, no-lag-2 triples). -/
theorem evaluations :
    (classSet 2 2).card = 4 ∧ (classSet 2 4).card = 36 ∧ (noLagSet 2).card = 8 ∧
    (classSet 3 2).card = 6 ∧ (classSet 3 4).card = 90 ∧ (noLagSet 3).card = 24 ∧
    (classSet 4 2).card = 8 ∧ (classSet 4 4).card = 168 ∧ (noLagSet 4).card = 48 ∧
    (classSet 6 2).card = 12 ∧ (classSet 6 4).card = 396 ∧ (noLagSet 6).card = 120 ∧
    (classSet 8 2).card = 16 ∧ (classSet 8 4).card = 720 ∧ (noLagSet 8).card = 224 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    simp [classSet_two_card, classSet_four_card, noLagSet_card]


end T1688
