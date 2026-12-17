import Mathlib

theorem pairs_card_le (m : ℕ) : (Finset.univ.filter (fun p : Fin m × Fin m => p.1 < p.2)).card ≤ m.choose 2 := by
  classical
  have h : (Finset.univ.filter (fun p : Fin m × Fin m => p.1 < p.2)).card ≤
      (Finset.powersetCard 2 (Finset.univ : Finset (Fin m))).card := by
    apply Finset.card_le_card_of_injOn (fun p => ({p.1, p.2} : Finset (Fin m)))
    · intro p hp
      have hlt : p.1 < p.2 := (Finset.mem_filter.mp hp).2
      rw [Finset.mem_coe, Finset.mem_powersetCard]
      exact ⟨Finset.subset_univ _, Finset.card_pair (ne_of_lt hlt)⟩
    · intro p hp q hq hpq
      have hp' : p.1 < p.2 := (Finset.mem_filter.mp hp).2
      have hq' : q.1 < q.2 := (Finset.mem_filter.mp hq).2
      have e1 := Finset.ext_iff.mp hpq p.1
      have e2 := Finset.ext_iff.mp hpq p.2
      have e3 := Finset.ext_iff.mp hpq q.1
      have e4 := Finset.ext_iff.mp hpq q.2
      simp only [Finset.mem_insert, Finset.mem_singleton, true_or, or_true, true_iff, iff_true] at e1 e2 e3 e4
      apply Prod.ext
      · rcases e1 with h1 | h1 <;> rcases e3 with h3 | h3 <;>
          (rw [Fin.ext_iff] at h1 h3; rw [Fin.lt_def] at hp' hq'; apply Fin.ext; omega)
      · rcases e2 with h2 | h2 <;> rcases e4 with h4 | h4 <;>
          (rw [Fin.ext_iff] at h2 h4; rw [Fin.lt_def] at hp' hq'; apply Fin.ext; omega)
  simpa [Finset.card_powersetCard] using h

/-- Secrets at which two held elements with different slopes coincide. -/
def Pinned (r m : ℕ) [Fact r.Prime] (a b : Fin m → ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter (fun n : ZMod r => ∃ i j : Fin m, i < j ∧ b i ≠ b j ∧ a i + b i * n = a j + b j * n)

/-- Counting lemma of the algebraic group model with linear representations: `m` held elements with
forms `(a i, b i)` over `ZMod r` pin at most `m.choose 2` secrets (m = t + 2 after t operations). -/
theorem pinned_card_le (r m : ℕ) [Fact r.Prime] (a b : Fin m → ZMod r) :
    (Pinned r m a b).card ≤ m.choose 2 := by
  let pairs : Finset (Fin m × Fin m) := Finset.univ.filter (fun p => p.1 < p.2)
  let f : Fin m × Fin m → ZMod r := fun p => (a p.2 - a p.1) / (b p.1 - b p.2)
  have hsub : Pinned r m a b ⊆ pairs.image f := by
    intro n hn
    unfold Pinned at hn
    obtain ⟨i, j, hij, hb, he⟩ := (Finset.mem_filter.mp hn).2
    refine Finset.mem_image.mpr ⟨(i, j), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hij⟩, ?_⟩
    have hne : b i - b j ≠ 0 := sub_ne_zero.mpr hb
    show (a j - a i) / (b i - b j) = n
    rw [div_eq_iff hne]
    linear_combination -he
  calc _ ≤ (pairs.image f).card := Finset.card_le_card hsub
    _ ≤ pairs.card := Finset.card_image_le
    _ ≤ m.choose 2 := pairs_card_le m

/-- Null-run bound: if every solved secret other than the null-run guess `g` is pinned, at most
`m.choose 2 + 1` secrets are solved. -/
theorem solved_card_le (r m : ℕ) [Fact r.Prime] (a b : Fin m → ZMod r)
    (S : Finset (ZMod r)) (g : ZMod r) (h : ∀ n ∈ S, n ≠ g → n ∈ Pinned r m a b) :
    S.card ≤ m.choose 2 + 1 := by
  have hS : S ⊆ insert g (Pinned r m a b) := by
    intro n hn
    by_cases hng : n = g
    · simp [hng]
    · exact Finset.mem_insert_of_mem (h n hn hng)
  calc S.card ≤ (insert g (Pinned r m a b)).card := Finset.card_le_card hS
    _ ≤ (Pinned r m a b).card + 1 := Finset.card_insert_le _ _
    _ ≤ m.choose 2 + 1 := Nat.succ_le_succ (pinned_card_le r m a b)

/-- With m = t + 2 held elements the bound reads `C(t+2, 2) + 1`; and it is at least `r` once t is large,
so the bound is vacuous exactly when `t + 2` reaches the square-root scale. -/
theorem success_prob_numerator (r t : ℕ) [Fact r.Prime] (a b : Fin (t + 2) → ZMod r)
    (S : Finset (ZMod r)) (g : ZMod r) (h : ∀ n ∈ S, n ≠ g → n ∈ Pinned r (t + 2) a b) :
    S.card ≤ (t + 2).choose 2 + 1 := solved_card_le r (t + 2) a b S g h
