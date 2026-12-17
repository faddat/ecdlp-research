import Mathlib

open Finset

/-!
# Memory-bounded generic-group counting bound

Model (stated exactly).
* Group `Z/r`, `r` prime, generator `P`, target `Q = n P`, `n` uniform. Labels are random
  bijective encodings; hence the only information an algorithm gets from a label is whether it equals
  another label it can compare with.  A label is represented by its *form* `(a, b)` meaning the
  group element `a P + b Q` (value `a + b n`).  The algorithm holds at most `M` forms
  (memory of group elements), initially `P = (1,0)` and `Q = (0,1)` (so `M ≥ 2`).
* A query (group operation oracle) names two held slots `i, j` (an out of range slot reads as the
  identity `(0,0)`), a sign (add or subtract) and creates the new element `f`.  The oracle answers
  with the index of the first held label equal to `f` (or `none`): this is the equality oracle,
  restricted to the labels that are still stored.  The algorithm then stores `f` or discards it:
  `none` discards, `some e` appends `f` if fewer than `M` forms are held, otherwise overwrites slot `e`.
* Control state is unrestricted: a strategy is a decision tree (`Strat`), so it remembers the whole
  answer history; only stored group elements are limited to `M`.
* Deterministic.  `run M n S held` is the final guess when the secret is `n`.
* Initial equality `P = Q` (i.e. `n = 1`) is given to the algorithm for free (accounted as +1).
-/

namespace MemGGM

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

/-- A deterministic adaptive strategy with at most `t` further queries. -/
inductive Strat (r : ℕ) : ℕ → Type
  | done {t : ℕ} : ZMod r → Strat r t
  | query {t : ℕ} : ℕ → ℕ → Bool → Option ℕ → (Option ℕ → Strat r t) → Strat r (t + 1)

def newLab {r : ℕ} (held : List (L r)) (i j : ℕ) (s : Bool) : L r :=
  if s then held.getD i 0 + held.getD j 0 else held.getD i 0 - held.getD j 0

def update {r : ℕ} (M : ℕ) (held : List (L r)) (f : L r) : Option ℕ → List (L r)
  | none => held
  | some e => if held.length < M then held ++ [f] else held.set e f

/-- Real execution on secret `n`. -/
def run {r : ℕ} (M : ℕ) (n : ZMod r) : ∀ {t : ℕ}, Strat r t → List (L r) → ZMod r
  | _, .done g, _ => g
  | _, .query i j s st k, held =>
    run M n (k (firstIdx (fun h => ev h n = ev (newLab held i j s) n) held))
      (update M held (newLab held i j s) st)

open Classical in
/-- The single secret (if any) at which the forms `h` and `f` collide. -/
def root {r : ℕ} (h f : L r) : Finset (ZMod r) :=
  if h.2 = f.2 then ∅ else {(f.1 - h.1) * (h.2 - f.2)⁻¹}

def roots {r : ℕ} (held : List (L r)) (f : L r) : Finset (ZMod r) :=
  (held.toFinset.filter (fun h => h ≠ f)).biUnion (fun h => root h f)

/-- Generic execution (all non-identical forms answered "different"): guess and the set of secrets
whose real run may deviate (collision set). -/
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
    simp only [root, hb, if_false, mem_singleton]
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
  | none => simp [update] <;> omega
  | some e =>
    by_cases h : held.length < M
    · simp [update, h] <;> omega
    · simp [update, h] <;> omega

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

/-- Secrets solved by a strategy that started from `[P, Q]`. -/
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

/-- With the free initial observation `P = Q ⇔ n = 1`. -/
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

/-- Small-memory case: success probability at most `(M T + 2)/r`. -/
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

/-- `M = 2` (one working pair): success at most `(2T+2)/r`, linear in `T`. -/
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

end MemGGM
