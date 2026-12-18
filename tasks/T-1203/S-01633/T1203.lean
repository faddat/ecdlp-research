import Mathlib

open Finset

namespace T1203

/-- Bipartite pure-shift difference-basis barrier: if `[0, W) ⊆ A - B` then `4 W ≤ (|A| + |B|)^2`. -/
theorem pure_shift_bound (A B : Finset ℤ) (W : ℕ)
    (h : ∀ d : ℤ, 0 ≤ d → d < W → ∃ a ∈ A, ∃ b ∈ B, a - b = d) :
    4 * W ≤ (A.card + B.card) ^ 2 := by
  classical
  have hsub : Finset.Ico (0 : ℤ) W ⊆ Finset.image₂ (fun a b => a - b) A B := by
    intro d hd
    rw [Finset.mem_Ico] at hd
    obtain ⟨a, ha, b, hb, hab⟩ := h d hd.1 hd.2
    exact Finset.mem_image₂.mpr ⟨a, ha, b, hb, hab⟩
  have h1 : W ≤ A.card * B.card := by
    have := Finset.card_le_card hsub
    have h2 := Finset.card_image₂_le (fun a b : ℤ => a - b) A B
    simpa using this.trans h2
  nlinarith [sq_nonneg ((A.card : ℤ) - B.card)]

/-- Negation-symmetric version: `[0, W) ⊆ (A - B) ∪ (-A - B)` gives `2 W ≤ (|A|+|B|)^2`. -/
theorem symmetric_shift_bound (A B : Finset ℤ) (W : ℕ)
    (h : ∀ d : ℤ, 0 ≤ d → d < W → (∃ a ∈ A, ∃ b ∈ B, a - b = d) ∨ (∃ a ∈ A, ∃ b ∈ B, -a - b = d)) :
    2 * W ≤ (A.card + B.card) ^ 2 := by
  classical
  have hsub : Finset.Ico (0 : ℤ) W ⊆
      Finset.image₂ (fun a b => a - b) A B ∪ Finset.image₂ (fun a b => -a - b) A B := by
    intro d hd
    rw [Finset.mem_Ico] at hd
    rcases h d hd.1 hd.2 with ⟨a, ha, b, hb, hab⟩ | ⟨a, ha, b, hb, hab⟩
    · exact Finset.mem_union_left _ (Finset.mem_image₂.mpr ⟨a, ha, b, hb, hab⟩)
    · exact Finset.mem_union_right _ (Finset.mem_image₂.mpr ⟨a, ha, b, hb, hab⟩)
  have h1 : W ≤ A.card * B.card + A.card * B.card := by
    have h0 := Finset.card_le_card hsub
    have h2 := Finset.card_union_le (Finset.image₂ (fun a b : ℤ => a - b) A B)
      (Finset.image₂ (fun a b : ℤ => -a - b) A B)
    have h3 := Finset.card_image₂_le (fun a b : ℤ => a - b) A B
    have h4 := Finset.card_image₂_le (fun a b : ℤ => -a - b) A B
    simp only [Int.card_Ico, sub_zero, Int.toNat_natCast] at h0
    omega
  nlinarith [sq_nonneg ((A.card : ℤ) - B.card)]

/-- Single-set difference-basis barrier: `{0,..,W-1} ⊆ A - A` gives `2 (W - 1) ≤ |A| (|A| - 1)`. -/
theorem single_set_bound (A : Finset ℤ) (W : ℕ)
    (h : ∀ d : ℤ, 0 ≤ d → d < W → ∃ a ∈ A, ∃ b ∈ A, a - b = d) :
    2 * (W - 1) ≤ A.card * (A.card - 1) := by
  classical
  have hmem : ∀ d : ℤ, d ≠ 0 → (d ∈ Finset.Ico (-(W : ℤ) + 1) W) →
      d ∈ Finset.image (fun p : ℤ × ℤ => p.1 - p.2) A.offDiag := by
    intro d hd0 hd
    rw [Finset.mem_Ico] at hd
    rcases lt_or_gt_of_ne hd0 with hneg | hpos
    · obtain ⟨a, ha, b, hb, hab⟩ := h (-d) (by omega) (by omega)
      refine Finset.mem_image.mpr ⟨(b, a), ?_, by simp; omega⟩
      rw [Finset.mem_offDiag]
      exact ⟨hb, ha, by intro e; omega⟩
    · obtain ⟨a, ha, b, hb, hab⟩ := h d (by omega) (by omega)
      refine Finset.mem_image.mpr ⟨(a, b), ?_, by simpa using hab⟩
      rw [Finset.mem_offDiag]
      exact ⟨ha, hb, by intro e; omega⟩
  have hsub : (Finset.Ico (-(W : ℤ) + 1) W).erase 0 ⊆
      Finset.image (fun p : ℤ × ℤ => p.1 - p.2) A.offDiag := by
    intro d hd
    rw [Finset.mem_erase] at hd
    exact hmem d hd.1 hd.2
  have hW : W = 0 ∨ 1 ≤ W := by omega
  rcases hW with rfl | hW
  · simp
  · have hc : ((Finset.Ico (-(W : ℤ) + 1) W).erase 0).card = 2 * (W - 1) := by
      rw [Finset.card_erase_of_mem (by rw [Finset.mem_Ico]; omega)]
      simp only [Int.card_Ico]
      omega
    have h1 := Finset.card_le_card hsub
    have h2 := Finset.card_image_le (s := A.offDiag) (f := fun p : ℤ × ℤ => p.1 - p.2)
    have h3 := Finset.offDiag_card A
    rw [hc] at h1
    have h4 : A.card * A.card - A.card = A.card * (A.card - 1) := by
      rw [Nat.mul_sub, Nat.mul_one]
    omega


/-! ### Affine-query collision counting over a prime field -/

section Affine

variable {r : ℕ} [hr : Fact r.Prime]

instance : NeZero r := ⟨hr.out.ne_zero⟩

/-- Value of the affine form `(a, b)` at the secret `n`: `a + b * n`. -/
def ev (f : ZMod r × ZMod r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

/-- Two different affine forms agree on at most one secret. -/
theorem agree_card_le_one (f g : ZMod r × ZMod r) (hne : f ≠ g) :
    (Finset.univ.filter (fun n : ZMod r => ev f n = ev g n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n1 h1 n2 h2
  rw [Finset.mem_filter] at h1 h2
  have e1 := h1.2
  have e2 := h2.2
  unfold ev at e1 e2
  by_cases hb : f.2 = g.2
  · exfalso
    apply hne
    have ha : f.1 = g.1 := by
      rw [hb] at e1
      exact add_right_cancel e1
    exact Prod.ext ha hb
  · have hb' : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have : (f.2 - g.2) * n1 = (f.2 - g.2) * n2 := by
      linear_combination e1 - e2
    exact mul_left_cancel₀ hb' this

/-- Collision set of the first `m` forms: secrets where two of them coincide. -/
def collSet (m : ℕ) (f : ℕ → ZMod r × ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter (fun n => ∃ i < m, ∃ j < i, ev (f i) n = ev (f j) n)

/-- Union bound: `m` pairwise distinct affine forms collide on at most `C(m,2)` secrets. -/
theorem collSet_card_le (m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, f i ≠ f j) : (collSet m f).card ≤ m.choose 2 := by
  classical
  have hsub : collSet m f ⊆ (Finset.range m).biUnion (fun i => (Finset.range i).biUnion
      (fun j => Finset.univ.filter (fun n : ZMod r => ev (f i) n = ev (f j) n))) := by
    intro n hn
    unfold collSet at hn
    rw [Finset.mem_filter] at hn
    obtain ⟨i, hi, j, hj, he⟩ := hn.2
    simp only [Finset.mem_biUnion, Finset.mem_range, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨i, hi, j, hj, he⟩
  calc (collSet m f).card
      ≤ ((Finset.range m).biUnion (fun i => (Finset.range i).biUnion
          (fun j => Finset.univ.filter (fun n : ZMod r => ev (f i) n = ev (f j) n)))).card :=
        Finset.card_le_card hsub
    _ ≤ ∑ i ∈ Finset.range m, ((Finset.range i).biUnion
          (fun j => Finset.univ.filter (fun n : ZMod r => ev (f i) n = ev (f j) n))).card :=
        Finset.card_biUnion_le
    _ ≤ ∑ i ∈ Finset.range m, i := by
        apply Finset.sum_le_sum
        intro i hi
        rw [Finset.mem_range] at hi
        calc ((Finset.range i).biUnion
              (fun j => Finset.univ.filter (fun n : ZMod r => ev (f i) n = ev (f j) n))).card
            ≤ ∑ j ∈ Finset.range i, (Finset.univ.filter
                (fun n : ZMod r => ev (f i) n = ev (f j) n)).card := Finset.card_biUnion_le
          _ ≤ ∑ j ∈ Finset.range i, 1 := by
              apply Finset.sum_le_sum
              intro j hj
              rw [Finset.mem_range] at hj
              exact agree_card_le_one _ _ (hd i hi j hj)
          _ = i := by simp
    _ = m.choose 2 := by
        rw [Finset.sum_range_id, Nat.choose_two_right]

/-- Secrets solved by a deterministic guess depending only on the equality pattern of `m` forms. -/
def pattern (m : ℕ) (f : ℕ → ZMod r × ZMod r) (n : ZMod r) : ℕ → ℕ → Bool :=
  fun i j => decide (i < m ∧ j < i ∧ ev (f i) n = ev (f j) n)

theorem solved_subset (m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (guess : (ℕ → ℕ → Bool) → ZMod r) :
    Finset.univ.filter (fun n : ZMod r => guess (pattern m f n) = n) ⊆
      collSet m f ∪ {guess (fun _ _ => false)} := by
  intro n hn
  rw [Finset.mem_filter] at hn
  by_cases hc : n ∈ collSet m f
  · exact Finset.mem_union_left _ hc
  · apply Finset.mem_union_right
    have hp : pattern m f n = fun _ _ => false := by
      funext i j
      unfold pattern
      simp only [decide_eq_false_iff_not]
      intro h
      apply hc
      unfold collSet
      rw [Finset.mem_filter]
      exact ⟨Finset.mem_univ _, i, h.1, j, h.2.1, h.2.2⟩
    rw [hp] at hn
    rw [Finset.mem_singleton]
    exact hn.2.symm

/-- Affine-query bound: at most `C(m,2) + 1` secrets are solved, with `m = T + 2` forms. -/
theorem solved_card_le (m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, f i ≠ f j) (guess : (ℕ → ℕ → Bool) → ZMod r) :
    (Finset.univ.filter (fun n : ZMod r => guess (pattern m f n) = n)).card ≤ m.choose 2 + 1 := by
  classical
  calc _ ≤ (collSet m f ∪ {guess (fun _ _ => false)}).card :=
        Finset.card_le_card (solved_subset m f guess)
    _ ≤ (collSet m f).card + ({guess (fun _ _ => false)} : Finset (ZMod r)).card :=
        Finset.card_union_le _ _
    _ ≤ m.choose 2 + 1 := by
        have := collSet_card_le m f hd
        simp only [Finset.card_singleton]
        omega


/-- The interval `I_W = {0, 1, ..., W-1}` inside `ZMod r`. -/
def interval (r W : ℕ) : Finset (ZMod r) := (Finset.range W).image (fun k : ℕ => (k : ZMod r))

theorem interval_card (W : ℕ) (hW : W ≤ r) : (interval r W).card = W := by
  unfold interval
  rw [Finset.card_image_of_injOn, Finset.card_range]
  intro a ha b hb hab
  rw [Finset.coe_range, Set.mem_Iio] at ha hb
  have h1 := congrArg ZMod.val hab
  rw [ZMod.val_natCast, ZMod.val_natCast, Nat.mod_eq_of_lt (by omega),
    Nat.mod_eq_of_lt (by omega)] at h1
  exact h1

/-- Interval affine-query barrier: at most `C(m,2)+1` secrets of `I_W` are solved. -/
theorem interval_solved_card_le (W m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, f i ≠ f j) (guess : (ℕ → ℕ → Bool) → ZMod r) :
    ((interval r W).filter (fun n : ZMod r => guess (pattern m f n) = n)).card ≤ m.choose 2 + 1 := by
  classical
  calc _ ≤ (Finset.univ.filter (fun n : ZMod r => guess (pattern m f n) = n)).card := by
        apply Finset.card_le_card
        intro n hn
        rw [Finset.mem_filter] at hn ⊢
        exact ⟨Finset.mem_univ _, hn.2⟩
    _ ≤ m.choose 2 + 1 := solved_card_le m f hd guess

/-- Success probability on the uniform interval `I_W` (`1 ≤ W ≤ r`, `m = T + 2` forms). -/
theorem interval_probability_le (W m : ℕ) (hW1 : 1 ≤ W) (hWr : W ≤ r) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, f i ≠ f j) (guess : (ℕ → ℕ → Bool) → ZMod r) :
    (((interval r W).filter (fun n : ZMod r => guess (pattern m f n) = n)).card : ℚ) /
        ((interval r W).card : ℚ) ≤ ((m.choose 2 + 1 : ℕ) : ℚ) / (W : ℚ) := by
  classical
  rw [interval_card W hWr]
  have hWpos : (0 : ℚ) < W := by exact_mod_cast hW1
  rw [div_le_div_iff_of_pos_right hWpos]
  exact_mod_cast interval_solved_card_le W m f hd guess

/-! ### k-orbit equality oracle -/

open scoped Classical in
/-- Secrets where some form equals a unit multiple of an earlier form. -/
def collSetOrb (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter (fun n => ∃ i < m, ∃ j < i, ∃ u ∈ U, ev (f i) n = u * ev (f j) n)

theorem collSetOrb_card_le (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, ∀ u ∈ U, f i ≠ (u * (f j).1, u * (f j).2)) :
    (collSetOrb U m f).card ≤ U.card * m.choose 2 := by
  classical
  have key : ∀ (g : ZMod r × ZMod r) (u : ZMod r) (n : ZMod r), ev (u * g.1, u * g.2) n = u * ev g n := by
    intro g u n; unfold ev; ring
  have hsub : collSetOrb U m f ⊆ (Finset.range m).biUnion (fun i => (Finset.range i).biUnion
      (fun j => U.biUnion (fun u => Finset.univ.filter
        (fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n)))) := by
    intro n hn
    unfold collSetOrb at hn
    rw [Finset.mem_filter] at hn
    obtain ⟨i, hi, j, hj, u, hu, he⟩ := hn.2
    simp only [Finset.mem_biUnion, Finset.mem_range, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨i, hi, j, hj, u, hu, by rw [key]; exact he⟩
  calc (collSetOrb U m f).card
      ≤ _ := Finset.card_le_card hsub
    _ ≤ ∑ i ∈ Finset.range m, ((Finset.range i).biUnion (fun j => U.biUnion (fun u => Finset.univ.filter
        (fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n)))).card :=
        Finset.card_biUnion_le
    _ ≤ ∑ i ∈ Finset.range m, i * U.card := by
        apply Finset.sum_le_sum
        intro i hi
        rw [Finset.mem_range] at hi
        calc ((Finset.range i).biUnion (fun j => U.biUnion (fun u => Finset.univ.filter
              (fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n)))).card
            ≤ ∑ j ∈ Finset.range i, (U.biUnion (fun u => Finset.univ.filter
              (fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n))).card :=
              Finset.card_biUnion_le
          _ ≤ ∑ j ∈ Finset.range i, U.card := by
              apply Finset.sum_le_sum
              intro j hj
              rw [Finset.mem_range] at hj
              calc (U.biUnion (fun u => Finset.univ.filter
                    (fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n))).card
                  ≤ ∑ u ∈ U, (Finset.univ.filter
                    (fun n : ZMod r => ev (f i) n = ev (u * (f j).1, u * (f j).2) n)).card :=
                    Finset.card_biUnion_le
                _ ≤ ∑ u ∈ U, 1 := by
                    apply Finset.sum_le_sum
                    intro u hu
                    exact agree_card_le_one _ _ (hd i hi j hj u hu)
                _ = U.card := by simp
          _ = i * U.card := by simp
    _ = U.card * m.choose 2 := by
        rw [← Finset.sum_mul, Finset.sum_range_id, Nat.choose_two_right, mul_comm]

open scoped Classical in
def patternOrb (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r) (n : ZMod r) :
    ℕ → ℕ → Bool :=
  fun i j => decide (i < m ∧ j < i ∧ ∃ u ∈ U, ev (f i) n = u * ev (f j) n)

/-- `k`-orbit oracle (`k = |U|`, e.g. `U = {1, -1}`): at most `k * C(m,2) + 1` secrets are solved. -/
theorem orbit_solved_card_le (U : Finset (ZMod r)) (m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, ∀ u ∈ U, f i ≠ (u * (f j).1, u * (f j).2))
    (guess : (ℕ → ℕ → Bool) → ZMod r) :
    (Finset.univ.filter (fun n : ZMod r => guess (patternOrb U m f n) = n)).card
      ≤ U.card * m.choose 2 + 1 := by
  classical
  have hsub : Finset.univ.filter (fun n : ZMod r => guess (patternOrb U m f n) = n) ⊆
      collSetOrb U m f ∪ {guess (fun _ _ => false)} := by
    intro n hn
    rw [Finset.mem_filter] at hn
    by_cases hc : n ∈ collSetOrb U m f
    · exact Finset.mem_union_left _ hc
    · apply Finset.mem_union_right
      have hp : patternOrb U m f n = fun _ _ => false := by
        funext i j
        unfold patternOrb
        simp only [decide_eq_false_iff_not]
        intro h
        apply hc
        unfold collSetOrb
        rw [Finset.mem_filter]
        exact ⟨Finset.mem_univ _, i, h.1, j, h.2.1, h.2.2⟩
      rw [hp] at hn
      rw [Finset.mem_singleton]
      exact hn.2.symm
  calc _ ≤ (collSetOrb U m f ∪ {guess (fun _ _ => false)}).card := Finset.card_le_card hsub
    _ ≤ (collSetOrb U m f).card + ({guess (fun _ _ => false)} : Finset (ZMod r)).card :=
        Finset.card_union_le _ _
    _ ≤ U.card * m.choose 2 + 1 := by
        have := collSetOrb_card_le U m f hd
        simp only [Finset.card_singleton]
        omega

theorem interval_orbit_solved_card_le (U : Finset (ZMod r)) (W m : ℕ) (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, ∀ u ∈ U, f i ≠ (u * (f j).1, u * (f j).2))
    (guess : (ℕ → ℕ → Bool) → ZMod r) :
    ((interval r W).filter (fun n : ZMod r => guess (patternOrb U m f n) = n)).card
      ≤ U.card * m.choose 2 + 1 := by
  classical
  calc _ ≤ (Finset.univ.filter (fun n : ZMod r => guess (patternOrb U m f n) = n)).card := by
        apply Finset.card_le_card
        intro n hn
        rw [Finset.mem_filter] at hn ⊢
        exact ⟨Finset.mem_univ _, hn.2⟩
    _ ≤ U.card * m.choose 2 + 1 := orbit_solved_card_le U m f hd guess


/-! ### Adaptive algorithms

An adaptive generic algorithm chooses its `t`-th affine form from the equality answers it has seen
so far (`trunc t` keeps only answers about earlier forms).  `run n t` is the form actually queried
at step `t` when the secret is `n`; the hypothesis `hrun` is the defining recursion. -/

/-- Keep only the answers `p i j` with `i < t` (information available before query `t`). -/
def trunc (t : ℕ) (p : ℕ → ℕ → Bool) : ℕ → ℕ → Bool := fun i j => if i < t then p i j else false

/-- Adaptive affine-query barrier: any deterministic adaptive algorithm making `m = T + 2` form
queries (the reference run, where every answer is "different", queries pairwise distinct forms)
solves at most `C(m,2) + 1` secrets. -/
theorem adaptive_solved_card_le (m : ℕ)
    (form : ℕ → (ℕ → ℕ → Bool) → ZMod r × ZMod r)
    (guess : (ℕ → ℕ → Bool) → ZMod r)
    (run : ZMod r → ℕ → ZMod r × ZMod r)
    (hrun : ∀ n t, run n t = form t (trunc t (pattern m (run n) n)))
    (hd : ∀ i < m, ∀ j < i, form i (fun _ _ => false) ≠ form j (fun _ _ => false)) :
    (Finset.univ.filter (fun n : ZMod r => guess (pattern m (run n) n) = n)).card
      ≤ m.choose 2 + 1 := by
  classical
  set ref : ℕ → ZMod r × ZMod r := fun t => form t (fun _ _ => false) with href
  have claimA : ∀ n, n ∉ collSet m ref → ∀ t, t < m → run n t = ref t := by
    intro n hn t
    induction t using Nat.strong_induction_on with
    | _ t ih =>
      intro ht
      rw [hrun n t]
      have htr : trunc t (pattern m (run n) n) = fun _ _ => false := by
        funext i j
        unfold trunc pattern
        by_cases hi : i < t
        · simp only [hi, if_true, decide_eq_false_iff_not]
          rintro ⟨hi', hj, he⟩
          have e1 : run n i = ref i := ih i hi (by omega)
          have e2 : run n j = ref j := ih j (by omega) (by omega)
          rw [e1, e2] at he
          apply hn
          unfold collSet
          rw [Finset.mem_filter]
          exact ⟨Finset.mem_univ _, i, hi', j, hj, he⟩
        · simp [hi]
      rw [htr]
  have claimB : ∀ n, n ∉ collSet m ref → pattern m (run n) n = fun _ _ => false := by
    intro n hn
    funext i j
    unfold pattern
    simp only [decide_eq_false_iff_not]
    rintro ⟨hi, hj, he⟩
    have e1 : run n i = ref i := claimA n hn i hi
    have e2 : run n j = ref j := claimA n hn j (by omega)
    rw [e1, e2] at he
    apply hn
    unfold collSet
    rw [Finset.mem_filter]
    exact ⟨Finset.mem_univ _, i, hi, j, hj, he⟩
  have hsub : Finset.univ.filter (fun n : ZMod r => guess (pattern m (run n) n) = n) ⊆
      collSet m ref ∪ {guess (fun _ _ => false)} := by
    intro n hn
    rw [Finset.mem_filter] at hn
    by_cases hc : n ∈ collSet m ref
    · exact Finset.mem_union_left _ hc
    · apply Finset.mem_union_right
      have hp := claimB n hc
      rw [hp] at hn
      rw [Finset.mem_singleton]
      exact hn.2.symm
  have hcoll : (collSet m ref).card ≤ m.choose 2 := collSet_card_le m ref hd
  calc _ ≤ (collSet m ref ∪ {guess (fun _ _ => false)}).card := Finset.card_le_card hsub
    _ ≤ (collSet m ref).card + ({guess (fun _ _ => false)} : Finset (ZMod r)).card :=
        Finset.card_union_le _ _
    _ ≤ m.choose 2 + 1 := by
        simp only [Finset.card_singleton]
        omega

/-- Interval version for adaptive algorithms: success probability on `I_W` is at most
`(C(m,2) + 1) / W`. -/
theorem adaptive_interval_probability_le (W m : ℕ) (hW1 : 1 ≤ W) (hWr : W ≤ r)
    (form : ℕ → (ℕ → ℕ → Bool) → ZMod r × ZMod r)
    (guess : (ℕ → ℕ → Bool) → ZMod r)
    (run : ZMod r → ℕ → ZMod r × ZMod r)
    (hrun : ∀ n t, run n t = form t (trunc t (pattern m (run n) n)))
    (hd : ∀ i < m, ∀ j < i, form i (fun _ _ => false) ≠ form j (fun _ _ => false)) :
    (((interval r W).filter (fun n : ZMod r => guess (pattern m (run n) n) = n)).card : ℚ) /
        ((interval r W).card : ℚ) ≤ ((m.choose 2 + 1 : ℕ) : ℚ) / (W : ℚ) := by
  classical
  rw [interval_card W hWr]
  have hWpos : (0 : ℚ) < W := by exact_mod_cast hW1
  rw [div_le_div_iff_of_pos_right hWpos]
  have h1 : ((interval r W).filter (fun n : ZMod r => guess (pattern m (run n) n) = n)).card ≤
      (Finset.univ.filter (fun n : ZMod r => guess (pattern m (run n) n) = n)).card := by
    apply Finset.card_le_card
    intro n hn
    rw [Finset.mem_filter] at hn ⊢
    exact ⟨Finset.mem_univ _, hn.2⟩
  exact_mod_cast h1.trans (adaptive_solved_card_le m form guess run hrun hd)


/-- `k`-orbit oracle on the interval: success probability at most `(k * C(m,2) + 1) / W`. -/
theorem interval_orbit_probability_le (U : Finset (ZMod r)) (W m : ℕ) (hW1 : 1 ≤ W) (hWr : W ≤ r)
    (f : ℕ → ZMod r × ZMod r)
    (hd : ∀ i < m, ∀ j < i, ∀ u ∈ U, f i ≠ (u * (f j).1, u * (f j).2))
    (guess : (ℕ → ℕ → Bool) → ZMod r) :
    (((interval r W).filter (fun n : ZMod r => guess (patternOrb U m f n) = n)).card : ℚ) /
        ((interval r W).card : ℚ) ≤ ((U.card * m.choose 2 + 1 : ℕ) : ℚ) / (W : ℚ) := by
  classical
  rw [interval_card W hWr]
  have hWpos : (0 : ℚ) < W := by exact_mod_cast hW1
  rw [div_le_div_iff_of_pos_right hWpos]
  exact_mod_cast interval_orbit_solved_card_le U W m f hd guess

end Affine

end T1203
