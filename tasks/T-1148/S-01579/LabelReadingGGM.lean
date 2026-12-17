import Mathlib

open Finset

/-!
# T-1148 (R22.1): Comparison-Only Memory-M Bound vs. Label-Reading Memory-Independent Shoup Bound

This standalone Lean 4 file formalizes three distinct finite generic-group models over `ZMod r`
(`r` prime) and proves an exact separation between comparison-only memory-`M` algorithms and
label-reading memory-`M` algorithms.

## Which Model Each Theorem Covers

1. **Comparison-Only Memory-`M` Model (`MemGGM.Strat`, `MemGGM.runInit`) — from S-01543:**
   - The algorithm holds at most `M` symbolic forms `(a, b) : ZMod r × ZMod r` representing
     `a P + b Q`, initialized to `[P, Q] = [(1, 0), (0, 1)]` (`M ≥ 2`).
   - At each query, the oracle only returns `firstIdx` — the index of the first *currently stored*
     form evaluating to the same group element, or `none`. Control state is unrestricted.
   - **Covered theorems:** `success_card`, `success_card_init` (`≤ 2 + ∑ k < T, min (2 + k) M`),
     `shoup_recovery`, `small_memory`, `two_slots`, and `mem2_comp_r11_T3_le_8`.

2. **Seeded Families of Comparison-Only Strategies (`SeededCompFamily r T K := Fin K → Strat r T`):**
   - A finite family of comparison-only `Strat` decision trees indexed by a seed `s : Fin K`.
   - **Covered theorems:**
     - `seeded_comp_average_le_mem`: if every seed executes under the *same* fixed memory `M ≥ 2`,
       the average solved secrets over `Fin K` **still** satisfies `≤ 2 + ∑ k < T, min (2 + k) M`.
       Hence `Fin K → Strat r T` at fixed `M` models only *randomized comparison-only* algorithms
       and cannot violate the comparison-only memory-`M` bound.
     - `seeded_comp_sum_le_shoup` / `seeded_comp_average_le_shoup`: even when each seed `s : Fin K`
       has its own arbitrary memory budget `M s ≥ 2` (possibly unbounded), the average solved
       secrets over `Fin K` is at most `Nat.choose (T + 2) 2 + 1`.

3. **Label-Reading Memory-`M` Model (`LRStrat`, `LRProg`, `lrRunInit`) under Random Bijective
   Encodings `σ : Equiv.Perm (ZMod r)`:**
   - The algorithm still holds at most `M` group elements in its group-operation registers
     (`held : List (L r)`, updated via `update M`), so every group operation must combine two
     currently held slots.
   - However, instead of receiving only `firstIdx` against `held`, the algorithm receives the
     full encoded label `σ (ev f n) : ZMod r` (where `σ : Equiv.Perm (ZMod r)` is drawn uniformly
     from the `K = r!` bijective encodings) and may branch arbitrarily on label bits (e.g., hash
     routing, distinguished points, or remembering evicted labels in control state).
   - **Covered theorems:**
     - `lr_consistent_card_le`: along the lazy-sampling generic path, the number of winning pairs
       `(σ, n)` consistent with `ℓ` seen forms is at most `(r - ℓ)! * (1 + ∑ k < t, (ℓ + k))`,
       i.e., `1` plus the number of compared pairs along the full generic history.
     - `lr_sum_le_shoup` / `lr_average_le_shoup`: for **every** prime `r`, **every** `T`,
       **every** memory size `M : ℕ` (including `M = 2`), and **every** `P : LRProg r (ZMod r) T`,
       the average over all `r!` bijective encodings `σ` of solved secrets is at most
       `Nat.choose (T + 2) 2 + 1` (Shoup's memory-independent bound).
     - `seeded_lr_average_le_shoup`: the same memory-independent Shoup bound holds for any
       externally seeded family `Fin K → LRProg r (ZMod r) T` with arbitrary per-seed memory `M s`.

4. **Exact Kernel-Checked Separation Witness at `r = 11, M = 2, T = 3`:**
   - `witnessProg : LRProg 11 (ZMod 11) 3` executes strictly with `M = 2` group registers
     (`lrRunInit 2`), transforming `[P, Q] → [P, P+Q] → [P, 2P+2Q]` and querying `P - (2P+2Q)`.
   - **Covered theorems:** `witness_solved_card` (solves exactly `9` secrets for *every*
     `σ : Equiv.Perm (ZMod 11)`), `witness_exceeds_mem2_bound` (`8 < 9`),
     `witness_average_exceeds_mem2_bound` (exact rational average over all `11!` bijective
     encodings is `9 > 8 = 2 + ∑ k < 3, min (2 + k) 2`), and `separation_M2_r11_T3` combining
     both sides (`≤ 8` for all comparison-only `M = 2` strategies vs. `9 > 8` for `witnessProg`
     at `M = 2`, while obeying Shoup's bound `9 ≤ 11`).
-/

namespace MemGGM

/-! ## Section 1: Comparison-Only Memory-`M` Model (from S-01543) -/

abbrev L (r : ℕ) := ZMod r × ZMod r

def ev {r : ℕ} (f : L r) (n : ZMod r) : ZMod r := f.1 + f.2 * n

def firstIdx {α : Type*} (p : α → Prop) [DecidablePred p] : List α → Option ℕ
  | [] => none
  | h :: t => if p h then some 0 else (firstIdx p t).map (· + 1)

theorem firstIdx_congr {α : Type*} (p q : α → Prop) [DecidablePred p] [DecidablePred q] :
    ∀ (l : List α), (∀ a ∈ l, p a ↔ q a) → firstIdx p l = firstIdx q l
  | [], _ => rfl
  | h :: t, hpq => by
    have h1 : p h ↔ q h := hpq h (by simp)
    have h2 := firstIdx_congr p q t (fun a ha => hpq a (by simp [ha]))
    by_cases hp : p h
    · have hq := h1.mp hp
      simp [firstIdx, hp, hq]
    · have hq : ¬ q h := fun hq => hp (h1.mpr hq)
      simp [firstIdx, hp, hq, h2]

/-- A deterministic comparison-only adaptive strategy with at most `t` further queries. -/
inductive Strat (r : ℕ) : ℕ → Type
  | done {t : ℕ} : ZMod r → Strat r t
  | query {t : ℕ} : ℕ → ℕ → Bool → Option ℕ → (Option ℕ → Strat r t) → Strat r (t + 1)

def newLab {r : ℕ} (held : List (L r)) (i j : ℕ) (s : Bool) : L r :=
  if s then held.getD i 0 + held.getD j 0 else held.getD i 0 - held.getD j 0

def update {r : ℕ} (M : ℕ) (held : List (L r)) (f : L r) : Option ℕ → List (L r)
  | none => held
  | some e => if held.length < M then held ++ [f] else held.set e f

/-- Real execution of a comparison-only `Strat` on secret `n` with memory `M`. -/
def run {r : ℕ} (M : ℕ) (n : ZMod r) : ∀ {t : ℕ}, Strat r t → List (L r) → ZMod r
  | _, .done g, _ => g
  | _, .query i j s st k, held =>
    run M n (k (firstIdx (fun h => ev h n = ev (newLab held i j s) n) held))
      (update M held (newLab held i j s) st)

open Classical in
/-- The single secret (if any) at which distinct forms `h` and `f` collide. -/
def root {r : ℕ} (h f : L r) : Finset (ZMod r) :=
  if h.2 = f.2 then ∅ else {(f.1 - h.1) * (h.2 - f.2)⁻¹}

def roots {r : ℕ} (held : List (L r)) (f : L r) : Finset (ZMod r) :=
  (held.toFinset.filter (fun h => h ≠ f)).biUnion (fun h => root h f)

/-- Generic execution (all non-identical forms answered "different"). -/
def gen {r : ℕ} (M : ℕ) : ∀ {t : ℕ}, Strat r t → List (L r) → ZMod r × Finset (ZMod r)
  | _, .done g, _ => (g, ∅)
  | _, .query i j s st k, held =>
    ((gen M (k (firstIdx (fun h => h = newLab held i j s) held))
        (update M held (newLab held i j s) st)).1,
     roots held (newLab held i j s) ∪
      (gen M (k (firstIdx (fun h => h = newLab held i j s) held))
        (update M held (newLab held i j s) st)).2)

theorem card_root_le {r : ℕ} (h f : L r) : (root h f).card ≤ 1 := by
  unfold root
  split_ifs <;> simp

theorem mem_root {r : ℕ} [Fact r.Prime] (h f : L r) (n : ZMod r) (hne : h ≠ f)
    (he : ev h n = ev f n) : n ∈ root h f := by
  unfold ev at he
  by_cases hb : h.2 = f.2
  · exfalso
    apply hne
    have : h.1 = f.1 := by
      rw [hb] at he
      exact add_right_cancel he
    exact Prod.ext this hb
  · have hb' : h.2 - f.2 ≠ 0 := sub_ne_zero.mpr hb
    simp only [root, hb, ite_false, mem_singleton]
    rw [eq_mul_inv_iff_mul_eq₀ hb']
    linear_combination he

theorem card_roots_le {r : ℕ} (held : List (L r)) (f : L r) : (roots held f).card ≤ held.length := by
  unfold roots
  calc _ ≤ ∑ a ∈ held.toFinset.filter (fun h => h ≠ f), (root a f).card := card_biUnion_le
    _ ≤ ∑ a ∈ held.toFinset.filter (fun h => h ≠ f), 1 :=
        sum_le_sum (fun a _ => card_root_le a f)
    _ = (held.toFinset.filter (fun h => h ≠ f)).card := by simp
    _ ≤ held.toFinset.card := card_filter_le _ _
    _ ≤ held.length := List.toFinset_card_le _

theorem run_eq_gen {r : ℕ} [Fact r.Prime] (M : ℕ) :
    ∀ {t : ℕ} (S : Strat r t) (held : List (L r)) (n : ZMod r),
      n ∉ (gen M S held).2 → run M n S held = (gen M S held).1
  | _, .done g, held, n, _ => rfl
  | _, .query i j s st k, held, n, hn => by
    have hn1 : n ∉ roots held (newLab held i j s) := fun h => hn (by
      simp only [gen]; exact mem_union_left _ h)
    have hn2 : n ∉ (gen M (k (firstIdx (fun h => h = newLab held i j s) held))
        (update M held (newLab held i j s) st)).2 := fun h => hn (by
      simp only [gen]; exact mem_union_right _ h)
    have hobs : firstIdx (fun h => ev h n = ev (newLab held i j s) n) held
        = firstIdx (fun h => h = newLab held i j s) held := by
      apply firstIdx_congr
      intro h hh
      constructor
      · intro he
        by_contra hne
        apply hn1
        unfold roots
        rw [mem_biUnion]
        exact ⟨h, by simp [hh, hne], mem_root h _ n hne he⟩
      · intro heq
        rw [heq]
    simp only [run, gen]
    rw [hobs]
    exact run_eq_gen M _ _ n hn2

theorem length_update_le {r : ℕ} (M : ℕ) (held : List (L r)) (f : L r) (st : Option ℕ)
    (hM : held.length ≤ M) : (update M held f st).length ≤ M ∧
      (update M held f st).length ≤ held.length + 1 := by
  cases st with
  | none =>
    simp only [update]
    exact ⟨hM, Nat.le_succ _⟩
  | some e =>
    by_cases h : held.length < M
    · simp only [update, h, ite_true, List.length_append, List.length_singleton]
      exact ⟨h, le_rfl⟩
    · simp only [update, h, ite_false, List.length_set]
      exact ⟨hM, Nat.le_succ _⟩

theorem card_bad {r : ℕ} [Fact r.Prime] (M : ℕ) :
    ∀ {t : ℕ} (S : Strat r t) (held : List (L r)) (ℓ : ℕ), held.length ≤ M → held.length ≤ ℓ →
      ((gen M S held).2).card ≤ ∑ k ∈ range t, min (ℓ + k) M
  | _, .done g, held, ℓ, _, _ => by simp [gen]
  | t + 1, .query i j s st k, held, ℓ, h1, h2 => by
    obtain ⟨u1, u2⟩ := length_update_le M held (newLab held i j s) st h1
    have ih := card_bad M (k (firstIdx (fun h => h = newLab held i j s) held))
      (update M held (newLab held i j s) st) (ℓ + 1) u1 (by omega)
    have hr := card_roots_le held (newLab held i j s)
    simp only [gen]
    calc _ ≤ (roots held (newLab held i j s)).card +
          (gen M (k (firstIdx (fun h => h = newLab held i j s) held))
            (update M held (newLab held i j s) st)).2.card := card_union_le _ _
      _ ≤ min ℓ M + ∑ k ∈ range t, min (ℓ + 1 + k) M := by
          have : (roots held (newLab held i j s)).card ≤ min ℓ M := le_min (by omega) (by omega)
          omega
      _ = ∑ k ∈ range (t + 1), min (ℓ + k) M := by
          rw [sum_range_succ']
          have : ∀ x ∈ range t, min (ℓ + 1 + x) M = min (ℓ + (x + 1)) M := by
            intro x _; congr 1; omega
          rw [sum_congr rfl this]
          simp [add_comm]

/-- Secrets solved by a comparison-only strategy starting from `[P, Q]`. -/
theorem success_card {r : ℕ} [Fact r.Prime] (M : ℕ) (hM : 2 ≤ M) {T : ℕ} (S : Strat r T) :
    (univ.filter (fun n : ZMod r => run M n S [((1 : ZMod r), (0 : ZMod r)), (0, 1)] = n)).card
      ≤ 1 + ∑ k ∈ range T, min (2 + k) M := by
  set held : List (L r) := [((1 : ZMod r), (0 : ZMod r)), (0, 1)]
  have hb := card_bad M S held 2 (by simp [held]; omega) (by simp [held])
  have hsub : univ.filter (fun n : ZMod r => run M n S held = n)
      ⊆ insert (gen M S held).1 (gen M S held).2 := by
    intro n hn
    rw [mem_filter] at hn
    by_cases hmem : n ∈ (gen M S held).2
    · exact mem_insert_of_mem hmem
    · have := run_eq_gen M S held n hmem
      rw [this] at hn
      exact mem_insert.mpr (Or.inl hn.2.symm)
  calc _ ≤ (insert (gen M S held).1 (gen M S held).2).card := card_le_card hsub
    _ ≤ (gen M S held).2.card + 1 := card_insert_le _ _
    _ ≤ _ := by omega

/-- Comparison-only execution with the free initial observation `P = Q ⇔ n = 1`. -/
def runInit {r : ℕ} (M : ℕ) (n : ZMod r) {T : ℕ} (S : Strat r T) : ZMod r :=
  if n = 1 then 1 else run M n S [((1 : ZMod r), (0 : ZMod r)), (0, 1)]

theorem success_card_init {r : ℕ} [Fact r.Prime] (M : ℕ) (hM : 2 ≤ M) {T : ℕ} (S : Strat r T) :
    (univ.filter (fun n : ZMod r => runInit M n S = n)).card
      ≤ 2 + ∑ k ∈ range T, min (2 + k) M := by
  have h := success_card M hM S
  have hsub : univ.filter (fun n : ZMod r => runInit M n S = n) ⊆
      insert 1 (univ.filter (fun n : ZMod r => run M n S [((1 : ZMod r), (0 : ZMod r)), (0, 1)] = n)) := by
    intro n hn
    rw [mem_filter] at hn
    by_cases h1 : n = 1
    · exact mem_insert.mpr (Or.inl h1)
    · apply mem_insert_of_mem
      rw [mem_filter]
      refine ⟨mem_univ _, ?_⟩
      have := hn.2
      simpa [runInit, h1] using this
  calc _ ≤ _ := card_le_card hsub
    _ ≤ _ := card_insert_le _ _
    _ ≤ _ := by omega

theorem sum_two_add (T : ℕ) : 2 + ∑ k ∈ range T, (2 + k) = Nat.choose (T + 2) 2 + 1 := by
  induction T with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ← add_assoc, ih]
    have : Nat.choose (n + 1 + 2) 2 = Nat.choose (n + 2) 1 + Nat.choose (n + 2) 2 := by
      rw [show n + 1 + 2 = (n + 2) + 1 by ring]; exact Nat.choose_succ_succ _ _
    rw [this, Nat.choose_one_right]
    omega

/-- Recovery of the Shoup bound `(C(T+2,2)+1)/r` when memory is unbounded (`M ≥ T+2`). -/
theorem shoup_recovery {r : ℕ} [Fact r.Prime] (M T : ℕ) (hM : T + 2 ≤ M) (S : Strat r T) :
    ((univ.filter (fun n : ZMod r => runInit M n S = n)).card : ℚ) / r
      ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) / r := by
  have h := success_card_init M (by omega) S
  have hs : ∑ k ∈ range T, min (2 + k) M = ∑ k ∈ range T, (2 + k) :=
    sum_congr rfl (fun k hk => by rw [mem_range] at hk; exact min_eq_left (by omega))
  rw [hs, sum_two_add] at h
  have hr : (0 : ℚ) ≤ r := by positivity
  apply div_le_div_of_nonneg_right _ hr
  exact_mod_cast h

/-- Small-memory comparison-only bound: success probability at most `(M T + 2)/r`. -/
theorem small_memory {r : ℕ} [Fact r.Prime] (M T : ℕ) (hM : 2 ≤ M) (S : Strat r T) :
    ((univ.filter (fun n : ZMod r => runInit M n S = n)).card : ℚ) / r
      ≤ ((M * T + 2 : ℕ) : ℚ) / r := by
  have h := success_card_init M hM S
  have hs : ∑ k ∈ range T, min (2 + k) M ≤ M * T := by
    calc _ ≤ ∑ k ∈ range T, M := sum_le_sum (fun k _ => min_le_right _ _)
      _ = M * T := by simp [mul_comm]
  have hr : (0 : ℚ) ≤ r := by positivity
  apply div_le_div_of_nonneg_right _ hr
  have : (univ.filter (fun n : ZMod r => runInit M n S = n)).card ≤ M * T + 2 := by omega
  exact_mod_cast this

/-- `M = 2` comparison-only bound: success probability at most `(2T+2)/r`. -/
theorem two_slots {r : ℕ} [Fact r.Prime] (T : ℕ) (S : Strat r T) :
    ((univ.filter (fun n : ZMod r => runInit 2 n S = n)).card : ℚ) / r
      ≤ ((2 * T + 2 : ℕ) : ℚ) / r := by
  have h := success_card_init 2 le_rfl S
  have hs : ∑ k ∈ range T, min (2 + k) 2 = 2 * T := by
    have : ∀ k ∈ range T, min (2 + k) 2 = 2 := fun k _ => by omega
    rw [sum_congr rfl this]; simp [mul_comm]
  rw [hs] at h
  have hr : (0 : ℚ) ≤ r := by positivity
  apply div_le_div_of_nonneg_right _ hr
  have : (univ.filter (fun n : ZMod r => runInit 2 n S = n)).card ≤ 2 * T + 2 := by omega
  exact_mod_cast this

/-! ## Section 2: Seeded Families of Comparison-Only Strategies -/

/-- A finite family of comparison-only strategies indexed by a seed `s : Fin K`. -/
abbrev SeededCompFamily (r T K : ℕ) := Fin K → Strat r T

/-- Total solved secrets summed over seeds when seed `s` runs with memory `M s`. -/
def seededCompSolved {r : ℕ} [Fact r.Prime] {T K : ℕ}
    (M : Fin K → ℕ) (F : SeededCompFamily r T K) : ℕ :=
  ∑ s : Fin K, (univ.filter (fun n : ZMod r => runInit (M s) n (F s) = n)).card

/-- A seeded family of comparison-only strategies with the *same* fixed memory `M ≥ 2`
still obeys the comparison-only memory-`M` bound on average. Thus `Fin K → Strat r T` at
fixed `M` models randomized comparison-only algorithms, not label-reading algorithms. -/
theorem seeded_comp_average_le_mem {r : ℕ} [Fact r.Prime] (K T M : ℕ) (hK : 0 < K) (hM : 2 ≤ M)
    (F : SeededCompFamily r T K) :
    ((seededCompSolved (fun _ => M) F : ℕ) : ℚ) / K
      ≤ ((2 + ∑ k ∈ range T, min (2 + k) M : ℕ) : ℚ) := by
  have hsum : seededCompSolved (fun _ => M) F ≤ K * (2 + ∑ k ∈ range T, min (2 + k) M) := by
    unfold seededCompSolved
    calc ∑ s : Fin K, (univ.filter (fun n : ZMod r => runInit M n (F s) = n)).card
        ≤ ∑ _s : Fin K, (2 + ∑ k ∈ range T, min (2 + k) M) :=
          sum_le_sum (fun s _ => success_card_init M hM (F s))
      _ = K * (2 + ∑ k ∈ range T, min (2 + k) M) := by simp
  have hKq : (0 : ℚ) < K := by exact_mod_cast hK
  rw [div_le_iff₀ hKq]
  calc ((seededCompSolved (fun _ => M) F : ℕ) : ℚ)
      ≤ ((K * (2 + ∑ k ∈ range T, min (2 + k) M) : ℕ) : ℚ) := by exact_mod_cast hsum
    _ = ((2 + ∑ k ∈ range T, min (2 + k) M : ℕ) : ℚ) * K := by push_cast; ring

/-- Even if each seed `s : Fin K` has its own arbitrary (possibly unbounded) memory `M s ≥ 2`,
the sum of solved secrets over seeds is at most `K * (C(T+2, 2) + 1)`. -/
theorem seeded_comp_sum_le_shoup {r : ℕ} [Fact r.Prime] (K T : ℕ)
    (M : Fin K → ℕ) (hM : ∀ s, 2 ≤ M s) (F : SeededCompFamily r T K) :
    seededCompSolved M F ≤ K * (Nat.choose (T + 2) 2 + 1) := by
  unfold seededCompSolved
  have hper : ∀ s : Fin K,
      (univ.filter (fun n : ZMod r => runInit (M s) n (F s) = n)).card
        ≤ Nat.choose (T + 2) 2 + 1 := by
    intro s
    have h := success_card_init (M s) (hM s) (F s)
    have hs : ∑ k ∈ range T, min (2 + k) (M s) ≤ ∑ k ∈ range T, (2 + k) :=
      sum_le_sum (fun k _ => min_le_left _ _)
    have h2 := sum_two_add T
    omega
  calc ∑ s : Fin K, (univ.filter (fun n : ZMod r => runInit (M s) n (F s) = n)).card
      ≤ ∑ _s : Fin K, (Nat.choose (T + 2) 2 + 1) := sum_le_sum (fun s _ => hper s)
    _ = K * (Nat.choose (T + 2) 2 + 1) := by simp

/-- Rational-average Shoup bound for seeded comparison-only families with arbitrary per-seed memory. -/
theorem seeded_comp_average_le_shoup {r : ℕ} [Fact r.Prime] (K T : ℕ) (hK : 0 < K)
    (M : Fin K → ℕ) (hM : ∀ s, 2 ≤ M s) (F : SeededCompFamily r T K) :
    ((seededCompSolved M F : ℕ) : ℚ) / K ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) := by
  have hsum := seeded_comp_sum_le_shoup K T M hM F
  have hKq : (0 : ℚ) < K := by exact_mod_cast hK
  rw [div_le_iff₀ hKq]
  calc ((seededCompSolved M F : ℕ) : ℚ)
      ≤ ((K * (Nat.choose (T + 2) 2 + 1) : ℕ) : ℚ) := by exact_mod_cast hsum
    _ = ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) * K := by push_cast; ring

/-! ## Section 3: Label-Reading Memory-`M` Model & Memory-Independent Shoup Bound -/

/-- A label-reading strategy with at most `t` further group queries over label alphabet `α`.
At each query `(i, j, s, st, k)`, it combines held slots `i, j`, receives the full encoded
label `σ (ev f n) : α` of the resulting group element, updates its `≤ M` group registers via
`update M held f st`, and branches arbitrarily on the observed label `α`. -/
inductive LRStrat (r : ℕ) (α : Type) : ℕ → Type
  | done {t : ℕ} : ZMod r → LRStrat r α t
  | query {t : ℕ} : ℕ → ℕ → Bool → Option ℕ → (α → LRStrat r α t) → LRStrat r α (t + 1)

/-- A complete `T`-query label-reading program: given the initial encoded labels `(σ 1, σ n)`
of `P` and `Q`, returns an `LRStrat r α T`. -/
abbrev LRProg (r : ℕ) (α : Type) (T : ℕ) := α → α → LRStrat r α T

/-- Execution of a label-reading strategy with memory `M` group registers and encoding `σ`. -/
def lrRun {r : ℕ} {α : Type} (M : ℕ) (σ : ZMod r → α) (n : ZMod r) :
    ∀ {t : ℕ}, LRStrat r α t → List (L r) → ZMod r
  | _, .done g, _ => g
  | _, .query i j s st k, held =>
    let f := newLab held i j s
    lrRun M σ n (k (σ (ev f n))) (update M held f st)

/-- Initial execution of a label-reading program from `[P, Q] = [(1, 0), (0, 1)]`. -/
def lrRunInit {r : ℕ} {α : Type} (M : ℕ) (σ : ZMod r → α) (n : ZMod r) {T : ℕ}
    (P : LRProg r α T) : ZMod r :=
  lrRun M σ n (P (σ 1) (σ n)) [((1 : ZMod r), (0 : ZMod r)), (0, 1)]

/-- A bijective encoding `σ` is consistent with `(seen, lab)` at secret `n` if every form
`seen[i]` evaluates to a group element whose encoding under `σ` equals `lab[i]`. -/
def Consistent {r : ℕ} (seen : List (L r)) (lab : List (ZMod r)) (n : ZMod r)
    (σ : Equiv.Perm (ZMod r)) : Prop :=
  ∀ (i : ℕ) (hi : i < seen.length) (hl : i < lab.length),
    σ (ev (seen[i]'hi) n) = lab[i]'hl

instance {r : ℕ} (seen : List (L r)) (lab : List (ZMod r)) (n : ZMod r)
    (σ : Equiv.Perm (ZMod r)) : Decidable (Consistent seen lab n σ) := by
  unfold Consistent
  infer_instance

/-- For any fixed secret `n` and distinct label list `lab` paired with `seen`, at most
`(r - lab.length)!` permutations `σ : Equiv.Perm (ZMod r)` are consistent with `(seen, lab)`. -/
lemma card_perm_consistent_le {r : ℕ} [Fact r.Prime]
    (seen : List (L r)) (lab : List (ZMod r))
    (hlen : seen.length = lab.length) (hnd : lab.Nodup) (n : ZMod r) :
    (univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab n σ)).card
      ≤ (r - lab.length).factorial := by
  classical
  set S := univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab n σ)
  by_cases hne : S.Nonempty
  · obtain ⟨σ₀, hσ₀⟩ := hne
    have hσ₀c : Consistent seen lab n σ₀ := (mem_filter.mp hσ₀).2
    -- Every `σ ∈ S` satisfies that `σ * σ₀⁻¹` fixes every element of `lab`.
    have hfix : ∀ σ ∈ S, ∀ y ∈ lab, (σ * σ₀⁻¹) y = y := by
      intro σ hσ y hy
      have hσc : Consistent seen lab n σ := (mem_filter.mp hσ).2
      obtain ⟨i, hi, rfl⟩ := List.mem_iff_getElem.mp hy
      have his : i < seen.length := by omega
      have h0 : σ₀ (ev (seen[i]'his) n) = lab[i]'hi := hσ₀c i his hi
      have h1 : σ (ev (seen[i]'his) n) = lab[i]'hi := hσc i his hi
      calc (σ * σ₀⁻¹) (lab[i]'hi)
          = (σ * σ₀⁻¹) (σ₀ (ev (seen[i]'his) n)) := by rw [← h0]
        _ = σ (ev (seen[i]'his) n) := by simp [Equiv.Perm.mul_apply]
        _ = lab[i]'hi := h1
    -- Map `σ ∈ S` injectively into `Equiv.Perm {y : ZMod r // y ∉ lab}`.
    let mapPerm : ∀ σ : Equiv.Perm (ZMod r),
        (∀ y ∈ lab, (σ * σ₀⁻¹) y = y) → Equiv.Perm {y : ZMod r // y ∉ lab} :=
      fun σ h =>
        { toFun := fun ⟨y, hy⟩ => ⟨(σ * σ₀⁻¹) y, fun hmem => by
            have h1 := h ((σ * σ₀⁻¹) y) hmem
            have heq : (σ * σ₀⁻¹) y = y := (σ * σ₀⁻¹).injective h1
            rw [heq] at hmem
            exact hy hmem⟩
          invFun := fun ⟨y, hy⟩ => ⟨(σ * σ₀⁻¹)⁻¹ y, fun hmem => by
            have h1 := h ((σ * σ₀⁻¹)⁻¹ y) hmem
            have h2 : (σ * σ₀⁻¹) ((σ * σ₀⁻¹)⁻¹ y) = y := by simp
            rw [h2] at h1
            rw [← h1] at hmem
            exact hy hmem⟩
          left_inv := fun ⟨y, _⟩ => by ext; simp
          right_inv := fun ⟨y, _⟩ => by ext; simp }
    have hinj : ∀ (σ₁ : Equiv.Perm (ZMod r)) (h₁ : σ₁ ∈ S)
        (σ₂ : Equiv.Perm (ZMod r)) (h₂ : σ₂ ∈ S),
        mapPerm σ₁ (hfix σ₁ h₁) = mapPerm σ₂ (hfix σ₂ h₂) → σ₁ = σ₂ := by
      intro σ₁ h₁ σ₂ h₂ heq
      have hmul : σ₁ * σ₀⁻¹ = σ₂ * σ₀⁻¹ := by
        ext y
        by_cases hy : y ∈ lab
        · rw [hfix σ₁ h₁ y hy, hfix σ₂ h₂ y hy]
        · have := congrArg (fun e => (e ⟨y, hy⟩).1) heq
          simpa [mapPerm] using this
      calc σ₁ = (σ₁ * σ₀⁻¹) * σ₀ := by group
        _ = (σ₂ * σ₀⁻¹) * σ₀ := by rw [hmul]
        _ = σ₂ := by group
    have hcard_le : S.card ≤ Fintype.card (Equiv.Perm {y : ZMod r // y ∉ lab}) := by
      let f : {σ : Equiv.Perm (ZMod r) // σ ∈ S} → Equiv.Perm {y : ZMod r // y ∉ lab} :=
        fun ⟨σ, hσ⟩ => mapPerm σ (hfix σ hσ)
      have hf : Function.Injective f := by
        intro ⟨σ₁, h₁⟩ ⟨σ₂, h₂⟩ hfeq
        ext : 1
        exact hinj σ₁ h₁ σ₂ h₂ hfeq
      have := Fintype.card_le_of_injective f hf
      simpa [Fintype.card_coe] using this
    have hcompl : Fintype.card {y : ZMod r // y ∉ lab} = r - lab.length := by
      rw [Fintype.card_subtype_compl, ZMod.card]
      have : Fintype.card {y : ZMod r // y ∈ lab} = lab.toFinset.card := by
        rw [Fintype.card_subtype]
        congr 1
        ext y
        simp
      rw [this, List.toFinset_card_of_nodup hnd]
    rw [Fintype.card_perm, hcompl] at hcard_le
    exact hcard_le
  · rw [Finset.not_nonempty_iff_eq_empty.mp hne]
    simp

open Classical in
/-- Auxiliary winning-pair set for a label-reading strategy consistent with `(seen, lab)`. -/
noncomputable def lrWin {r : ℕ} [Fact r.Prime] (M : ℕ) {t : ℕ} (S : LRStrat r (ZMod r) t)
    (held seen : List (L r)) (lab : List (ZMod r)) : Finset (Equiv.Perm (ZMod r) × ZMod r) :=
  univ.filter (fun p => Consistent seen lab p.2 p.1 ∧ lrRun M p.1 p.2 S held = p.2)

/-- Core inductive counting bound for label-reading strategies: along the lazy-sampling generic
path, starting from `ℓ` seen forms, at most `(r - ℓ)! * (1 + ∑ k < t, (ℓ + k))` pairs `(σ, n)`
are consistent with `(seen, lab)` and win. Notice this bound is completely independent of `M`. -/
theorem lr_consistent_card_le {r : ℕ} [Fact r.Prime] (M : ℕ) :
    ∀ {t : ℕ} (S : LRStrat r (ZMod r) t) (held seen : List (L r)) (lab : List (ZMod r)),
      seen.length = lab.length → lab.Nodup → seen.length + t ≤ r →
      (lrWin M S held seen lab).card
        ≤ (r - seen.length).factorial * (1 + ∑ k ∈ range t, (seen.length + k))
  | t, .done g, held, seen, lab, hlen, hnd, _ => by
    have hsub : lrWin M (.done g : LRStrat r (ZMod r) t) held seen lab ⊆
        (univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab g σ)).image
          (fun σ => (σ, g)) := by
      intro ⟨σ, n⟩ hp
      rw [lrWin, mem_filter] at hp
      obtain ⟨_, hcons, hgn⟩ := hp
      change g = n at hgn
      rw [← hgn] at hcons ⊢
      exact mem_image.mpr ⟨σ, mem_filter.mpr ⟨mem_univ _, hcons⟩, rfl⟩
    calc (lrWin M (.done g : LRStrat r (ZMod r) t) held seen lab).card
        ≤ ((univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab g σ)).image
            (fun σ => (σ, g))).card := card_le_card hsub
      _ ≤ (univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab g σ)).card :=
          card_image_le
      _ ≤ (r - lab.length).factorial := card_perm_consistent_le seen lab hlen hnd g
      _ ≤ (r - seen.length).factorial * (1 + ∑ k ∈ range t, (seen.length + k)) := by
          rw [hlen]
          have : 1 ≤ 1 + ∑ k ∈ range t, (lab.length + k) := Nat.le_add_right _ _
          nlinarith [Nat.factorial_pos (r - lab.length)]
  | t + 1, .query i j s st k, held, seen, lab, hlen, hnd, hle => by
    classical
    set f := newLab held i j s
    set held' := update M held f st
    by_cases hf : f ∈ seen
    · -- Subcase A: `f` is syntactically already in `seen`; its label is fixed to `lab[m]`.
      obtain ⟨m, hm, hfm⟩ := List.mem_iff_getElem.mp hf
      have hml : m < lab.length := by omega
      have hsub : lrWin M (.query i j s st k) held seen lab ⊆
          lrWin M (k (lab[m]'hml)) held' seen lab := by
        intro ⟨σ, n⟩ hp
        rw [lrWin, mem_filter] at hp ⊢
        obtain ⟨_, hcons, hrun⟩ := hp
        have hσf : σ (ev f n) = lab[m]'hml := by
          rw [← hfm]
          exact hcons m hm hml
        refine ⟨mem_univ _, hcons, ?_⟩
        change lrRun M σ n (k (σ (ev f n))) held' = n at hrun
        rwa [hσf] at hrun
      have ih := lr_consistent_card_le M (k (lab[m]'hml)) held' seen lab hlen hnd (by omega)
      have hsum_le : 1 + ∑ x ∈ range t, (seen.length + x)
          ≤ 1 + ∑ x ∈ range (t + 1), (seen.length + x) := by
        rw [sum_range_succ]; omega
      calc (lrWin M (.query i j s st k) held seen lab).card
          ≤ (lrWin M (k (lab[m]'hml)) held' seen lab).card := card_le_card hsub
        _ ≤ (r - seen.length).factorial * (1 + ∑ x ∈ range t, (seen.length + x)) := ih
        _ ≤ (r - seen.length).factorial * (1 + ∑ x ∈ range (t + 1), (seen.length + x)) :=
            Nat.mul_le_mul_left _ hsum_le
    · -- Subcase B: `f ∉ seen`; split into collision (`n ∈ roots seen f`) and fresh label.
      set W := lrWin M (.query i j s st k) held seen lab
      set W_coll := W.filter (fun p => p.2 ∈ roots seen f)
      set W_fresh := W.filter (fun p => p.2 ∉ roots seen f)
      have hsplit : W.card = W_coll.card + W_fresh.card :=
        (card_filter_add_card_filter_not (s := W) (p := fun p => p.2 ∈ roots seen f)).symm
      -- Piece 1 (collision): at most `seen.length * (r - seen.length)!` pairs.
      have hcoll_sub : W_coll ⊆ (roots seen f).biUnion (fun n =>
          (univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab n σ)).image
            (fun σ => (σ, n))) := by
        intro ⟨σ, n⟩ hp
        rw [mem_filter] at hp
        obtain ⟨hpW, hroot⟩ := hp
        dsimp only [W] at hpW
        rw [lrWin, mem_filter] at hpW
        rw [mem_biUnion]
        exact ⟨n, hroot, mem_image.mpr ⟨σ, mem_filter.mpr ⟨mem_univ _, hpW.2.1⟩, rfl⟩⟩
      have hcoll_card : W_coll.card ≤ seen.length * (r - seen.length).factorial := by
        calc W_coll.card
            ≤ ∑ n ∈ roots seen f,
                ((univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab n σ)).image
                  (fun σ => (σ, n))).card := le_trans (card_le_card hcoll_sub) card_biUnion_le
          _ ≤ ∑ n ∈ roots seen f,
                (univ.filter (fun σ : Equiv.Perm (ZMod r) => Consistent seen lab n σ)).card :=
              sum_le_sum (fun _ _ => card_image_le)
          _ ≤ ∑ _n ∈ roots seen f, (r - seen.length).factorial :=
              sum_le_sum (fun n _ => by rw [hlen]; exact card_perm_consistent_le seen lab hlen hnd n)
          _ = (roots seen f).card * (r - seen.length).factorial := by simp
          _ ≤ seen.length * (r - seen.length).factorial :=
              Nat.mul_le_mul_right _ (card_roots_le seen f)
      -- Piece 2 (fresh label): each `(σ, n) ∈ W_fresh` produces a unique fresh `y ∉ lab`.
      have hfresh_sub : W_fresh ⊆ (univ.filter (fun y : ZMod r => y ∉ lab)).biUnion (fun y =>
          lrWin M (k y) held' (seen ++ [f]) (lab ++ [y])) := by
        intro ⟨σ, n⟩ hp
        rw [mem_filter] at hp
        obtain ⟨hpW, hnotroot⟩ := hp
        dsimp only [W] at hpW
        rw [lrWin, mem_filter] at hpW
        obtain ⟨_, hcons, hrun⟩ := hpW
        change lrRun M σ n (k (σ (ev f n))) held' = n at hrun
        set y := σ (ev f n)
        have hy_not_mem : y ∉ lab := by
          intro hmem
          obtain ⟨m, hm, hym⟩ := List.mem_iff_getElem.mp hmem
          have hms : m < seen.length := by omega
          have hσm : σ (ev (seen[m]'hms) n) = lab[m]'hm := hcons m hms hm
          have hev_eq : ev (seen[m]'hms) n = ev f n := σ.injective (by rw [hσm, hym])
          have hne_form : seen[m]'hms ≠ f := fun heq => hf (heq ▸ List.getElem_mem hms)
          apply hnotroot
          unfold roots
          rw [mem_biUnion]
          exact ⟨seen[m]'hms, by simp [List.getElem_mem hms, hne_form],
            mem_root (seen[m]'hms) f n hne_form hev_eq⟩
        have hcons' : Consistent (seen ++ [f]) (lab ++ [y]) n σ := by
          intro idx hi hl
          simp only [List.length_append, List.length_singleton] at hi hl
          by_cases hlt : idx < seen.length
          · have hltl : idx < lab.length := by omega
            simp only [List.getElem_append_left hlt, List.getElem_append_left hltl]
            exact hcons idx hlt hltl
          · simp only [List.getElem_append_right (by omega : seen.length ≤ idx),
              List.getElem_append_right (by omega : lab.length ≤ idx),
              show idx - seen.length = 0 by omega, show idx - lab.length = 0 by omega,
              List.getElem_singleton]
            rfl
        rw [mem_biUnion]
        refine ⟨y, mem_filter.mpr ⟨mem_univ _, hy_not_mem⟩, ?_⟩
        rw [lrWin, mem_filter]
        exact ⟨mem_univ _, hcons', hrun⟩
      have hfresh_card : W_fresh.card
          ≤ (r - seen.length).factorial * (1 + ∑ x ∈ range t, (seen.length + 1 + x)) := by
        have hlen_fresh : (univ.filter (fun y : ZMod r => y ∉ lab)).card = r - seen.length := by
          have : univ.filter (fun y : ZMod r => y ∉ lab) = univ \ lab.toFinset := by
            ext y; simp
          rw [this, Finset.card_sdiff, Finset.inter_univ, card_univ, ZMod.card,
            List.toFinset_card_of_nodup hnd, hlen]
        have hfac : (r - seen.length) * (r - (seen.length + 1)).factorial
            = (r - seen.length).factorial := by
          have hpos : r - seen.length = (r - (seen.length + 1)) + 1 := by omega
          rw [hpos, Nat.factorial_succ]
        calc W_fresh.card
            ≤ ∑ y ∈ univ.filter (fun y : ZMod r => y ∉ lab),
                (lrWin M (k y) held' (seen ++ [f]) (lab ++ [y])).card :=
              le_trans (card_le_card hfresh_sub) card_biUnion_le
          _ ≤ ∑ _y ∈ univ.filter (fun y : ZMod r => y ∉ lab),
                (r - (seen.length + 1)).factorial * (1 + ∑ x ∈ range t, (seen.length + 1 + x)) := by
              refine sum_le_sum (fun y hy => ?_)
              have hyn : y ∉ lab := (mem_filter.mp hy).2
              have hnd' : (lab ++ [y]).Nodup := by
                rw [List.nodup_append]
                refine ⟨hnd, List.nodup_singleton y, ?_⟩
                intro a ha b hb
                simp only [List.mem_singleton] at hb
                subst hb
                exact fun heq => hyn (heq ▸ ha)
              have hlen' : (seen ++ [f]).length = (lab ++ [y]).length := by simp [hlen]
              have hle' : (seen ++ [f]).length + t ≤ r := by simp; omega
              have ih := lr_consistent_card_le M (k y) held' (seen ++ [f]) (lab ++ [y]) hlen' hnd' hle'
              simpa [List.length_append] using ih
          _ = (r - seen.length) *
                ((r - (seen.length + 1)).factorial * (1 + ∑ x ∈ range t, (seen.length + 1 + x))) := by
              rw [sum_const, hlen_fresh, smul_eq_mul]
          _ = (r - seen.length).factorial * (1 + ∑ x ∈ range t, (seen.length + 1 + x)) := by
              rw [← mul_assoc, hfac]
      -- Combine Piece 1 + Piece 2.
      have hsum_step : seen.length + ∑ x ∈ range t, (seen.length + 1 + x)
          = ∑ x ∈ range (t + 1), (seen.length + x) := by
        rw [sum_range_succ']
        have : ∀ x ∈ range t, seen.length + 1 + x = seen.length + (x + 1) := fun x _ => by omega
        rw [sum_congr rfl this]
        simp [add_comm]
      calc W.card = W_coll.card + W_fresh.card := hsplit
        _ ≤ seen.length * (r - seen.length).factorial +
              (r - seen.length).factorial * (1 + ∑ x ∈ range t, (seen.length + 1 + x)) :=
            Nat.add_le_add hcoll_card hfresh_card
        _ = (r - seen.length).factorial *
              (1 + (seen.length + ∑ x ∈ range t, (seen.length + 1 + x))) := by ring
        _ = (r - seen.length).factorial * (1 + ∑ x ∈ range (t + 1), (seen.length + x)) := by
            rw [hsum_step]

/-- Total solved pairs `(σ, n)` over all `r!` bijective encodings `σ : Equiv.Perm (ZMod r)`
for a label-reading program `P` with memory `M`. Uses `[NeZero r]` (rather than `[Fact r.Prime]`)
so the `Fintype (Equiv.Perm (ZMod r))` instance stays canonical for concrete primes like `r = 11`. -/
def lrSolvedSum {r : ℕ} [NeZero r] (M : ℕ) {T : ℕ} (P : LRProg r (ZMod r) T) : ℕ :=
  ∑ σ : Equiv.Perm (ZMod r), (univ.filter (fun n : ZMod r => lrRunInit M σ n P = n)).card

/-- Memory-independent Shoup sum bound for *every* label-reading program `P` and *every*
memory budget `M : ℕ` (including `M = 2`): the sum over all `r!` bijective encodings `σ` of
the number of solved secrets is at most `r! * (C(T+2, 2) + 1)`. -/
theorem lr_sum_le_shoup {r : ℕ} [NeZero r] [Fact r.Prime] (M T : ℕ) (P : LRProg r (ZMod r) T) :
    lrSolvedSum M P ≤ Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1) := by
  classical
  have hcard_perm : Fintype.card (Equiv.Perm (ZMod r)) = r.factorial := by
    rw [Fintype.card_perm, ZMod.card]
  have hrewrite : lrSolvedSum M P =
      ((univ : Finset (Equiv.Perm (ZMod r) × ZMod r)).filter
        (fun p => lrRunInit M p.1 p.2 P = p.2)).card := by
    unfold lrSolvedSum
    rw [Finset.card_filter, Fintype.sum_prod_type]
    refine sum_congr rfl (fun σ _ => ?_)
    rw [Finset.card_filter]
  rw [hrewrite, hcard_perm]
  set W := (univ : Finset (Equiv.Perm (ZMod r) × ZMod r)).filter
    (fun p => lrRunInit M p.1 p.2 P = p.2)
  by_cases hrT : 2 + T ≤ r
  · -- Non-trivial regime `T + 2 ≤ r`: split `n = 1` vs `n ≠ 1`.
    set W1 := W.filter (fun p => p.2 = 1)
    set Wne := W.filter (fun p => p.2 ≠ 1)
    have hsplit : W.card = W1.card + Wne.card :=
      (card_filter_add_card_filter_not (s := W) (p := fun p => p.2 = 1)).symm
    have hW1 : W1.card ≤ r.factorial := by
      have hsub : W1 ⊆ univ.image (fun σ : Equiv.Perm (ZMod r) => (σ, (1 : ZMod r))) := by
        intro ⟨σ, n⟩ hp
        have hn1 : n = 1 := (mem_filter.mp hp).2
        subst hn1
        exact mem_image.mpr ⟨σ, mem_univ _, rfl⟩
      calc W1.card ≤ (univ.image (fun σ : Equiv.Perm (ZMod r) => (σ, (1 : ZMod r)))).card :=
            card_le_card hsub
        _ ≤ (univ : Finset (Equiv.Perm (ZMod r))).card := card_image_le
        _ = r.factorial := by rw [card_univ, hcard_perm]
    set initForms : List (L r) := [((1 : ZMod r), (0 : ZMod r)), (0, 1)]
    set distinctPairs := (univ : Finset (ZMod r × ZMod r)).filter (fun q => q.1 ≠ q.2)
    have hWne_sub : Wne ⊆ distinctPairs.biUnion (fun q =>
        lrWin M (P q.1 q.2) initForms initForms [q.1, q.2]) := by
      intro ⟨σ, n⟩ hp
      rw [mem_filter] at hp
      obtain ⟨hpW, hne1⟩ := hp
      rw [mem_filter] at hpW
      obtain ⟨_, hrun⟩ := hpW
      have hqne : σ 1 ≠ σ n := fun h => hne1 (σ.injective h).symm
      rw [mem_biUnion]
      refine ⟨(σ 1, σ n), mem_filter.mpr ⟨mem_univ _, hqne⟩, ?_⟩
      rw [lrWin, mem_filter]
      refine ⟨mem_univ _, ?_, ?_⟩
      · intro idx hi hl
        simp only [initForms, List.length_cons, List.length_nil] at hi hl
        interval_cases idx
        · simp [initForms, ev]
        · simp [initForms, ev]
      · simpa [lrRunInit, initForms] using hrun
    have hcard_dp : distinctPairs.card = r * (r - 1) := by
      have hdiag : ((univ : Finset (ZMod r × ZMod r)).filter (fun q => q.1 = q.2)).card = r := by
        have : (univ : Finset (ZMod r × ZMod r)).filter (fun q => q.1 = q.2)
            = univ.image (fun x : ZMod r => (x, x)) := by
          ext ⟨a, b⟩; simp [eq_comm]
        rw [this, card_image_of_injective _ (fun a b h => (Prod.mk.inj h).1), card_univ, ZMod.card]
      have htot := card_filter_add_card_filter_not
        (s := (univ : Finset (ZMod r × ZMod r))) (p := fun q => q.1 = q.2)
      have huniv : (univ : Finset (ZMod r × ZMod r)).card = r * r := by
        rw [card_univ, Fintype.card_prod, ZMod.card]
      have hdp_eq : distinctPairs = (univ : Finset (ZMod r × ZMod r)).filter (fun q => ¬ q.1 = q.2) := rfl
      rw [← hdp_eq, hdiag, huniv] at htot
      have hr1 : 1 ≤ r := (Fact.out : r.Prime).one_le
      zify [hr1] at htot ⊢
      linarith
    have hfac2 : r * (r - 1) * (r - 2).factorial = r.factorial := by
      have hr2 : 2 ≤ r := (Fact.out : r.Prime).two_le
      have h1 : (r - 1) * (r - 2).factorial = (r - 1).factorial := by
        simpa [show r - 1 - 1 = r - 2 by omega] using Nat.mul_factorial_pred (by omega : r - 1 ≠ 0)
      have h2 : r * (r - 1).factorial = r.factorial :=
        Nat.mul_factorial_pred (by omega : r ≠ 0)
      rw [mul_assoc, h1, h2]
    have hWne : Wne.card ≤ r.factorial * (1 + ∑ k ∈ range T, (2 + k)) := by
      calc Wne.card
          ≤ ∑ q ∈ distinctPairs, (lrWin M (P q.1 q.2) initForms initForms [q.1, q.2]).card :=
            le_trans (card_le_card hWne_sub) card_biUnion_le
        _ ≤ ∑ _q ∈ distinctPairs, (r - 2).factorial * (1 + ∑ k ∈ range T, (2 + k)) := by
            refine sum_le_sum (fun q hq => ?_)
            have hqne : q.1 ≠ q.2 := (mem_filter.mp hq).2
            have hnd : ([q.1, q.2] : List (ZMod r)).Nodup := by simp [hqne]
            have h := lr_consistent_card_le M (P q.1 q.2) initForms initForms [q.1, q.2]
              rfl hnd (by simpa [initForms] using hrT)
            simpa [initForms] using h
        _ = r * (r - 1) * ((r - 2).factorial * (1 + ∑ k ∈ range T, (2 + k))) := by
            rw [sum_const, hcard_dp, smul_eq_mul]
        _ = r.factorial * (1 + ∑ k ∈ range T, (2 + k)) := by
            rw [← mul_assoc, hfac2]
    calc W.card = W1.card + Wne.card := hsplit
      _ ≤ r.factorial + r.factorial * (1 + ∑ k ∈ range T, (2 + k)) := Nat.add_le_add hW1 hWne
      _ = r.factorial * (2 + ∑ k ∈ range T, (2 + k)) := by ring
      _ = r.factorial * (Nat.choose (T + 2) 2 + 1) := by rw [sum_two_add]
  · -- Degenerate regime `r < T + 2`: `r ≤ C(T+2, 2) + 1`, so trivial bound `W.card ≤ r! * r` suffices.
    have hW_triv : W.card ≤ r.factorial * r := by
      calc W.card ≤ (univ : Finset (Equiv.Perm (ZMod r) × ZMod r)).card := card_le_card (subset_univ _)
        _ = r.factorial * r := by rw [card_univ, Fintype.card_prod, hcard_perm, ZMod.card]
    have hr_le : r ≤ Nat.choose (T + 2) 2 + 1 := by
      have hchoose : T + 1 ≤ Nat.choose (T + 2) 2 := by
        rw [Nat.choose_two_right, show T + 2 - 1 = T + 1 by omega]
        have h1 : 2 * (T + 1) ≤ (T + 2) * (T + 1) := Nat.mul_le_mul_right (T + 1) (by omega)
        omega
      omega
    exact le_trans hW_triv (Nat.mul_le_mul_left _ hr_le)

/-- Rational-average Shoup bound for *every* label-reading program `P` and *every* memory size `M`:
the average over all `r!` random bijective encodings `σ` of solved secrets is at most `C(T+2, 2) + 1`. -/
theorem lr_average_le_shoup {r : ℕ} [NeZero r] [Fact r.Prime] (M T : ℕ) (P : LRProg r (ZMod r) T) :
    ((lrSolvedSum M P : ℕ) : ℚ) / (Fintype.card (Equiv.Perm (ZMod r)) : ℚ)
      ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) := by
  have hsum := lr_sum_le_shoup M T P
  have hpos : (0 : ℚ) < (Fintype.card (Equiv.Perm (ZMod r)) : ℚ) := by
    rw [Fintype.card_perm, ZMod.card]
    exact_mod_cast Nat.factorial_pos r
  rw [div_le_iff₀ hpos]
  calc ((lrSolvedSum M P : ℕ) : ℚ)
      ≤ ((Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1) : ℕ) : ℚ) := by
        exact_mod_cast hsum
    _ = ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) * (Fintype.card (Equiv.Perm (ZMod r)) : ℚ) := by
        push_cast; ring

/-- Externally seeded family of label-reading programs: even with an arbitrary external seed
`s : Fin K` and arbitrary per-seed memory `M : Fin K → ℕ`, the joint average over `(s, σ)`
is still at most `C(T+2, 2) + 1`. -/
theorem seeded_lr_average_le_shoup {r : ℕ} [NeZero r] [Fact r.Prime] (K T : ℕ) (hK : 0 < K)
    (M : Fin K → ℕ) (F : Fin K → LRProg r (ZMod r) T) :
    ((∑ s : Fin K, lrSolvedSum (M s) (F s) : ℕ) : ℚ) /
        ((K * Fintype.card (Equiv.Perm (ZMod r)) : ℕ) : ℚ)
      ≤ ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) := by
  have hsum : ∑ s : Fin K, lrSolvedSum (M s) (F s)
      ≤ K * Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1) := by
    calc ∑ s : Fin K, lrSolvedSum (M s) (F s)
        ≤ ∑ _s : Fin K, Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1) :=
          sum_le_sum (fun s _ => lr_sum_le_shoup (M s) T (F s))
      _ = K * (Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1)) := by simp
      _ = K * Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1) := by ring
  have hpos : (0 : ℚ) < ((K * Fintype.card (Equiv.Perm (ZMod r)) : ℕ) : ℚ) := by
    rw [Fintype.card_perm, ZMod.card]
    exact_mod_cast Nat.mul_pos hK (Nat.factorial_pos r)
  rw [div_le_iff₀ hpos]
  calc ((∑ s : Fin K, lrSolvedSum (M s) (F s) : ℕ) : ℚ)
      ≤ ((K * Fintype.card (Equiv.Perm (ZMod r)) * (Nat.choose (T + 2) 2 + 1) : ℕ) : ℚ) := by
        exact_mod_cast hsum
    _ = ((Nat.choose (T + 2) 2 + 1 : ℕ) : ℚ) *
          ((K * Fintype.card (Equiv.Perm (ZMod r)) : ℕ) : ℚ) := by
        push_cast; ring

/-! ## Section 4: Explicit Kernel-Checked Separation Witness (`r = 11, M = 2, T = 3`) -/

instance fact_prime_11 : Fact (Nat.Prime 11) := ⟨by decide⟩

/-- Explicit `M = 2` label-reading program on `r = 11` with `T = 3` group queries:
- Starts with `held = [P, Q]` (`M = 2` slots) and observes `y0 = σ(P)`, `y1 = σ(Q)`.
- Query 1: `R1 = P + Q` (`i=0, j=1, add`), overwrites slot `1` → `held = [P, P+Q]` (still `2` slots).
- Query 2: `R2 = 2 R1 = 2P + 2Q` (`i=1, j=1, add`), overwrites slot `1` → `held = [P, 2P+2Q]`.
- Query 3: `R3 = P - R2 = -P - 2Q` (`i=0, j=1, sub`), `store = none` (`held` stays `2` slots).
- Guesses `n` purely from label equalities among `(y0, y1, y2, y3, y4)`, including collisions
  against the evicted labels `y1 = σ(Q)` and `y2 = σ(P+Q)` that a comparison-only `M = 2`
  oracle cannot test. -/
def witnessProg : LRProg 11 (ZMod 11) 3 :=
  fun y0 y1 =>
    .query 0 1 true (some 1) fun y2 =>
      .query 1 1 true (some 1) fun y3 =>
        .query 0 1 false none fun y4 =>
          .done (
            if y0 = y1 then 1
            else if y0 = y2 then 0
            else if y0 = y3 then 5
            else if y0 = y4 then 10
            else if y1 = y3 then 9
            else if y1 = y4 then 7
            else if y2 = y4 then 3
            else if y3 = y4 then 2
            else 4)

/-- Closed-form guess function realized by `witnessProg` under any bijective encoding `σ`. -/
def witnessGuess (n : ZMod 11) : ZMod 11 :=
  if (1 : ZMod 11) = n then 1
  else if (1 : ZMod 11) = 1 + n then 0
  else if (1 : ZMod 11) = 2 + 2 * n then 5
  else if (1 : ZMod 11) = 10 + 9 * n then 10
  else if n = 2 + 2 * n then 9
  else if n = 10 + 9 * n then 7
  else if 1 + n = 10 + 9 * n then 3
  else if 2 + 2 * n = 10 + 9 * n then 2
  else 4

/-- Because `σ : Equiv.Perm (ZMod 11)` is injective, `lrRunInit 2 σ n witnessProg` depends only
on group-element equalities and is invariant across all `11! = 39,916,800` bijective encodings. -/
lemma witness_eval (σ : Equiv.Perm (ZMod 11)) (n : ZMod 11) :
    lrRunInit 2 σ n witnessProg = witnessGuess n := by
  have hinv : ∀ a b : ZMod 11, (σ a = σ b) ↔ (a = b) := fun a b => σ.injective.eq_iff
  have hf1 : newLab [((1 : ZMod 11), (0 : ZMod 11)), (0, 1)] 0 1 true = (1, 1) := by decide
  have hu1 : update 2 [((1 : ZMod 11), (0 : ZMod 11)), (0, 1)] (1, 1) (some 1) = [(1, 0), (1, 1)] := by decide
  have hf2 : newLab [((1 : ZMod 11), (0 : ZMod 11)), (1, 1)] 1 1 true = (2, 2) := by decide
  have hu2 : update 2 [((1 : ZMod 11), (0 : ZMod 11)), (1, 1)] (2, 2) (some 1) = [(1, 0), (2, 2)] := by decide
  have hf3 : newLab [((1 : ZMod 11), (0 : ZMod 11)), (2, 2)] 0 1 false = (10, 9) := by decide
  unfold lrRunInit witnessProg witnessGuess
  simp only [lrRun, hf1, hu1, hf2, hu2, hf3, ev, one_mul, hinv]

/-- `witnessGuess` succeeds on every element of `ZMod 11` except `6` and `8`. -/
lemma witnessGuess_iff : ∀ n : ZMod 11, witnessGuess n = n ↔ ¬ (n = 6 ∨ n = 8) := by
  decide

/-- Explicit solved set `univ \ {6, 8} = {0, 1, 2, 3, 4, 5, 7, 9, 10}` of `witnessProg` at `M = 2`:
exactly `9` secrets out of `11` are solved for every bijective encoding `σ`. -/
theorem witness_solved_card (σ : Equiv.Perm (ZMod 11)) :
    (univ.filter (fun n : ZMod 11 => lrRunInit 2 σ n witnessProg = n)).card = 9 := by
  have hset : univ.filter (fun n : ZMod 11 => lrRunInit 2 σ n witnessProg = n) =
      univ \ ({6, 8} : Finset (ZMod 11)) := by
    ext n
    simp only [mem_filter, mem_univ, true_and, mem_sdiff, mem_insert, mem_singleton]
    rw [witness_eval σ n]
    exact witnessGuess_iff n
  rw [hset, Finset.card_sdiff, Finset.inter_univ, card_univ, ZMod.card,
    card_pair (by decide : (6 : ZMod 11) ≠ 8)]

/-- The comparison-only `M = 2, T = 3` bound equals `8`. -/
theorem mem2_bound_T3 : 2 + ∑ k ∈ range 3, min (2 + k) 2 = 8 := by decide

/-- Every comparison-only `Strat` on `r = 11` with `M = 2` and `T = 3` solves at most `8` secrets. -/
theorem mem2_comp_r11_T3_le_8 (S : Strat 11 3) :
    (univ.filter (fun n : ZMod 11 => runInit 2 n S = n)).card ≤ 8 := by
  have h := success_card_init 2 le_rfl S
  rwa [mem2_bound_T3] at h

/-- Pointwise separation: for every `σ : Equiv.Perm (ZMod 11)`, the `M = 2` label-reading
program `witnessProg` strictly exceeds the `M = 2` comparison-only bound (`9 > 8`). -/
theorem witness_exceeds_mem2_bound (σ : Equiv.Perm (ZMod 11)) :
    2 + ∑ k ∈ range 3, min (2 + k) 2
      < (univ.filter (fun n : ZMod 11 => lrRunInit 2 σ n witnessProg = n)).card := by
  rw [mem2_bound_T3, witness_solved_card σ]
  omega

/-- Polymorphic helper: if a label-reading program solves `c` secrets for every bijective
encoding `σ : Equiv.Perm (ZMod r)`, its exact rational average over all `r!` encodings is `c`. -/
lemma lr_average_eq_const {r : ℕ} [NeZero r] (M T c : ℕ) (P : LRProg r (ZMod r) T)
    (hc : ∀ σ : Equiv.Perm (ZMod r),
      (univ.filter (fun n : ZMod r => lrRunInit M σ n P = n)).card = c) :
    ((lrSolvedSum M P : ℕ) : ℚ) / (Fintype.card (Equiv.Perm (ZMod r)) : ℚ) = (c : ℚ) := by
  have hsum : lrSolvedSum M P = Fintype.card (Equiv.Perm (ZMod r)) * c := by
    unfold lrSolvedSum
    rw [sum_congr rfl (fun σ _ => hc σ), sum_const, card_univ, smul_eq_mul]
  have hpos : (0 : ℚ) < (Fintype.card (Equiv.Perm (ZMod r)) : ℚ) := by
    exact_mod_cast (Fintype.card_pos : 0 < Fintype.card (Equiv.Perm (ZMod r)))
  rw [hsum]
  push_cast
  rw [mul_div_cancel_left₀ _ (ne_of_gt hpos)]

/-- Averaged separation over all `11! = 39,916,800` bijective encodings:
the exact average solved count of `witnessProg` at `M = 2` is `9 > 8`. -/
theorem witness_average_exceeds_mem2_bound :
    ((2 + ∑ k ∈ range 3, min (2 + k) 2 : ℕ) : ℚ)
      < ((lrSolvedSum 2 witnessProg : ℕ) : ℚ) /
          (Fintype.card (Equiv.Perm (ZMod 11)) : ℚ) := by
  rw [mem2_bound_T3, lr_average_eq_const 2 3 9 witnessProg witness_solved_card]
  norm_num

/-- Complete kernel-checked separation at `r = 11, M = 2, T = 3`:
(1) every comparison-only `M = 2` strategy (and every fixed-`M = 2` seeded comparison-only family)
    averages at most `8` solved secrets;
(2) the `M = 2` label-reading program `witnessProg` averages `9 > 8` solved secrets over all
    `11!` random bijective encodings;
(3) `witnessProg` still obeys the memory-independent Shoup bound `9 ≤ C(5, 2) + 1 = 11`. -/
theorem separation_M2_r11_T3 :
    (∀ S : Strat 11 3, (univ.filter (fun n : ZMod 11 => runInit 2 n S = n)).card ≤ 8) ∧
    (∀ (K : ℕ) (_ : 0 < K) (F : SeededCompFamily 11 3 K),
      ((seededCompSolved (fun _ => 2) F : ℕ) : ℚ) / K ≤ 8) ∧
    ((8 : ℚ) < ((lrSolvedSum 2 witnessProg : ℕ) : ℚ) /
        (Fintype.card (Equiv.Perm (ZMod 11)) : ℚ)) ∧
    (((lrSolvedSum 2 witnessProg : ℕ) : ℚ) /
        (Fintype.card (Equiv.Perm (ZMod 11)) : ℚ) ≤ ((Nat.choose (3 + 2) 2 + 1 : ℕ) : ℚ)) := by
  refine ⟨mem2_comp_r11_T3_le_8, ?_, ?_, lr_average_le_shoup 2 3 witnessProg⟩
  · intro K hK F
    have h := seeded_comp_average_le_mem K 3 2 hK le_rfl F
    rwa [mem2_bound_T3] at h
  · have h := witness_average_exceeds_mem2_bound
    rwa [mem2_bound_T3] at h

end MemGGM
