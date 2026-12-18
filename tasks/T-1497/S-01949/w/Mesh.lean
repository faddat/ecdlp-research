import Mathlib

/-!
# Mesh bisection, diameter and area-time lower bounds for collision detection (T-1497)

Abstract model, no hardware assumption.  Cells are `Fin s × Fin s`.  Time is discrete, `T` steps.
A *message* is an indivisible token of an arbitrary type `M`; at every time `t ≤ T` it sits in exactly one cell
(`pos m t`).  In each step it either stays or moves to a mesh neighbour (cells at Manhattan distance 1).
Capacity: for each directed edge `(u, v)` and each step at most one message moves along it (two messages making the
same move `u → v` with `u ≠ v` in the same step are equal).  Cells have unbounded local storage and compute;
only edge traffic and distance are charged.  Everything below is a statement about this abstract model;
no claim about physical devices and no ECDLP/asymptotic claim.
-/

namespace T1497

abbrev Cell (s : ℕ) := Fin s × Fin s

/-- Mesh adjacency: same row and adjacent columns, or same column and adjacent rows. -/
def Adj {s : ℕ} (u v : Cell s) : Prop :=
  (u.1 = v.1 ∧ (u.2.val + 1 = v.2.val ∨ v.2.val + 1 = u.2.val)) ∨
  (u.2 = v.2 ∧ (u.1.val + 1 = v.1.val ∨ v.1.val + 1 = u.1.val))

instance {s : ℕ} (u v : Cell s) : Decidable (Adj u v) := by unfold Adj; infer_instance

/-- Manhattan distance. -/
def mdist {s : ℕ} (u v : Cell s) : ℕ :=
  ((u.1.val : ℤ) - v.1.val).natAbs + ((u.2.val : ℤ) - v.2.val).natAbs

/-- A schedule of `T` steps on the `s × s` mesh for messages of type `M`. -/
structure Schedule (s T : ℕ) (M : Type*) where
  pos : M → ℕ → Cell s
  step : ∀ m t, t < T → pos m (t + 1) = pos m t ∨ Adj (pos m t) (pos m (t + 1))
  cap : ∀ t, t < T → ∀ m m', pos m t ≠ pos m (t + 1) →
    pos m t = pos m' t → pos m (t + 1) = pos m' (t + 1) → m = m'

variable {s T : ℕ} {M : Type*}

theorem mdist_triangle (u v w : Cell s) : mdist u w ≤ mdist u v + mdist v w := by
  unfold mdist; omega

theorem mdist_self (u : Cell s) : mdist u u = 0 := by simp [mdist]

theorem mdist_le_one_of_adj {u v : Cell s} (h : Adj u v) : mdist u v ≤ 1 := by
  unfold Adj at h
  rcases h with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · have := congrArg Fin.val h1
    unfold mdist; omega
  · have := congrArg Fin.val h1
    unfold mdist; omega

theorem mdist_step (S : Schedule s T M) (m : M) {t : ℕ} (ht : t < T) :
    mdist (S.pos m t) (S.pos m (t + 1)) ≤ 1 := by
  rcases S.step m t ht with h | h
  · rw [h, mdist_self]; omega
  · exact mdist_le_one_of_adj h

/-- (ii) A message moves at most one unit of Manhattan distance per step. -/
theorem mdist_le_time (S : Schedule s T M) (m : M) : ∀ t, t ≤ T → mdist (S.pos m 0) (S.pos m t) ≤ t := by
  intro t
  induction t with
  | zero => intro _; rw [mdist_self]
  | succ n ih =>
    intro hn
    have h1 := ih (by omega)
    have h2 := mdist_step S m (t := n) (by omega)
    have h3 := mdist_triangle (S.pos m 0) (S.pos m n) (S.pos m (n + 1))
    omega

/-- Diameter bound: delivering a message from `u` to `v` needs at least `mdist u v` steps. -/
theorem diameter_bound (S : Schedule s T M) (m : M) :
    mdist (S.pos m 0) (S.pos m T) ≤ T := mdist_le_time S m T le_rfl

theorem mdist_le_diam (u v : Cell s) : mdist u v ≤ 2 * (s - 1) := by
  have h1 := u.1.isLt; have h2 := u.2.isLt; have h3 := v.1.isLt; have h4 := v.2.isLt
  unfold mdist; omega

/-- Worst pair: opposite corners are at distance exactly `2 (s-1)`, so `T ≥ 2 (s-1)`. -/
theorem diameter_corners (hs : 0 < s) (S : Schedule s T M) (m : M)
    (h0 : S.pos m 0 = (⟨0, hs⟩, ⟨0, hs⟩)) (hT : S.pos m T = (⟨s - 1, by omega⟩, ⟨s - 1, by omega⟩)) :
    2 * (s - 1) ≤ T := by
  have := diameter_bound S m
  rw [h0, hT] at this
  unfold mdist at this
  simp at this
  omega

/-- A pair of cells in one row at distance `s-1` needs `T ≥ s-1`. -/
theorem diameter_row (hs : 0 < s) (S : Schedule s T M) (m : M)
    (h0 : S.pos m 0 = (⟨0, hs⟩, ⟨0, hs⟩)) (hT : S.pos m T = (⟨0, hs⟩, ⟨s - 1, by omega⟩)) :
    s - 1 ≤ T := by
  have := diameter_bound S m
  rw [h0, hT] at this
  unfold mdist at this
  simp at this
  omega

/-- No two cells are farther apart than `2 (s-1)` (the corner pair attains it). -/
theorem corner_dist_eq (hs : 0 < s) :
    mdist ((⟨0, hs⟩ : Fin s), (⟨0, hs⟩ : Fin s)) ((⟨s - 1, by omega⟩ : Fin s), (⟨s - 1, by omega⟩ : Fin s)) = 2 * (s - 1) := by
  unfold mdist; simp; omega

/-- A crossing step of the vertical cut between columns `j` and `j+1`. -/
theorem exists_cross (S : Schedule s T M) (m : M) (j : ℕ) (h0 : (S.pos m 0).2.val ≤ j)
    (hT : j < (S.pos m T).2.val) :
    ∃ t, t < T ∧ (S.pos m t).2.val = j ∧ (S.pos m (t + 1)).2.val = j + 1 ∧
      (S.pos m t).1 = (S.pos m (t + 1)).1 := by
  have aux : ∀ n, n ≤ T → (S.pos m n).2.val ≤ j ∨
      ∃ t, t < n ∧ (S.pos m t).2.val = j ∧ (S.pos m (t + 1)).2.val = j + 1 ∧
        (S.pos m t).1 = (S.pos m (t + 1)).1 := by
    intro n
    induction n with
    | zero => intro _; exact Or.inl h0
    | succ n ih =>
      intro hn
      rcases ih (by omega) with h | ⟨t, ht, hh⟩
      · by_cases h' : (S.pos m (n + 1)).2.val ≤ j
        · exact Or.inl h'
        · right
          refine ⟨n, by omega, ?_⟩
          rcases S.step m n (by omega) with he | ha
          · rw [he] at h'; omega
          · unfold Adj at ha
            rcases ha with ⟨h1, h2⟩ | ⟨h1, h2⟩
            · refine ⟨by omega, by omega, h1⟩
            · have := congrArg Fin.val h1; omega
      · exact Or.inr ⟨t, by omega, hh⟩
  rcases aux T le_rfl with h | ⟨t, ht, hh⟩
  · omega
  · exact ⟨t, ht, hh⟩

/-- (i) Bisection bound.  Let the cut sit between columns `j` and `j+1`.  The number of distinct messages that
start in columns `≤ j` and end in columns `> j` after `T` steps is at most `s * T`. -/
theorem bisection_bound (S : Schedule s T M) (j : ℕ) (K : Finset M)
    (hK : ∀ m ∈ K, (S.pos m 0).2.val ≤ j ∧ j < (S.pos m T).2.val) : K.card ≤ s * T := by
  classical
  have hc : ∀ m ∈ K, ∃ t, t < T ∧ (S.pos m t).2.val = j ∧ (S.pos m (t + 1)).2.val = j + 1 ∧
      (S.pos m t).1 = (S.pos m (t + 1)).1 := fun m hm => exists_cross S m j (hK m hm).1 (hK m hm).2
  choose! tm htm using hc
  have key : K.card ≤ ((Finset.range T) ×ˢ (Finset.univ : Finset (Fin s))).card := by
    apply Finset.card_le_card_of_injOn (fun m => (tm m, (S.pos m (tm m)).1))
    · intro m hm
      simp only [Finset.coe_product, Finset.coe_range, Finset.coe_univ, Set.mem_prod, Set.mem_Iio, Set.mem_univ, and_true]
      exact (htm m hm).1
    · intro m hm m' hm' heq
      simp only [Prod.mk.injEq] at heq
      obtain ⟨hteq, hrow⟩ := heq
      obtain ⟨ht1, hc1, hc2, hr1⟩ := htm m hm
      obtain ⟨ht2, hc1', hc2', hr1'⟩ := htm m' hm'
      rw [← hteq] at hc1' hc2' hr1' hrow
      have e0 : S.pos m (tm m) = S.pos m' (tm m) := by
        apply Prod.ext hrow; apply Fin.ext; omega
      have e1 : S.pos m (tm m + 1) = S.pos m' (tm m + 1) := by
        apply Prod.ext; · rw [← hr1, hrow, hr1']
        · apply Fin.ext; omega
      have hne : S.pos m (tm m) ≠ S.pos m (tm m + 1) := by
        intro h; rw [h] at hc1; omega
      exact S.cap (tm m) ht1 m m' hne e0 e1
  simpa [Finset.card_product, mul_comm] using key

/-- Delivering `k` distinct messages from the left of the cut to one collector cell on the right needs
`k ≤ s * T`; equivalently `⌈k / s⌉ ≤ T`. -/
theorem collector_time (S : Schedule s T M) (j : ℕ) (K : Finset M) (c : Cell s) (hc : j < c.2.val)
    (hK : ∀ m ∈ K, (S.pos m 0).2.val ≤ j ∧ S.pos m T = c) :
    K.card ≤ s * T := by
  apply bisection_bound S j K
  intro m hm
  refine ⟨(hK m hm).1, ?_⟩
  rw [(hK m hm).2]; exact hc

theorem collector_time_ceil (hs : 0 < s) (S : Schedule s T M) (j : ℕ) (K : Finset M) (c : Cell s) (hc : j < c.2.val)
    (hK : ∀ m ∈ K, (S.pos m 0).2.val ≤ j ∧ S.pos m T = c) :
    (K.card + s - 1) / s ≤ T := by
  have h := collector_time S j K c hc hK
  rw [Nat.div_le_iff_le_mul_add_pred hs]
  have : s * T + (s - 1) ≥ K.card + s - 1 := by omega
  rw [mul_comm] at this ⊢
  omega

/-- (iii) Area-time, bisection form: with area `A = s * s`, `A * T ≥ s * k`. -/
theorem AT_bisection (S : Schedule s T M) (j : ℕ) (K : Finset M) (c : Cell s) (hc : j < c.2.val)
    (hK : ∀ m ∈ K, (S.pos m 0).2.val ≤ j ∧ S.pos m T = c) :
    s * K.card ≤ (s * s) * T := by
  have h := collector_time S j K c hc hK
  calc s * K.card ≤ s * (s * T) := Nat.mul_le_mul_left s h
    _ = (s * s) * T := by ring

/-- (iii) Area-time, diameter form: `A * T ≥ s^3 - s^2` (natural subtraction), for the row pair at distance `s - 1`. -/
theorem AT_diameter (hs : 0 < s) (S : Schedule s T M) (m : M)
    (h0 : S.pos m 0 = (⟨0, hs⟩, ⟨0, hs⟩)) (hT : S.pos m T = (⟨0, hs⟩, ⟨s - 1, by omega⟩)) :
    s ^ 3 - s ^ 2 ≤ (s * s) * T := by
  have h := diameter_row hs S m h0 hT
  have e : s ^ 3 - s ^ 2 = (s * s) * (s - 1) := by
    rw [Nat.mul_sub, pow_succ, pow_two]; simp [mul_assoc]
  rw [e]; exact Nat.mul_le_mul_left _ h

/-- Same with the opposite corners: `A * T ≥ 2 (s^3 - s^2)`. -/
theorem AT_diameter_corners (hs : 0 < s) (S : Schedule s T M) (m : M)
    (h0 : S.pos m 0 = (⟨0, hs⟩, ⟨0, hs⟩)) (hT : S.pos m T = (⟨s - 1, by omega⟩, ⟨s - 1, by omega⟩)) :
    2 * (s ^ 3 - s ^ 2) ≤ (s * s) * T := by
  have h := diameter_corners hs S m h0 hT
  have e : s ^ 3 - s ^ 2 = (s * s) * (s - 1) := by
    rw [Nat.mul_sub, pow_succ, pow_two]; simp [mul_assoc]
  rw [e]; calc 2 * ((s * s) * (s - 1)) = (s * s) * (2 * (s - 1)) := by ring
    _ ≤ (s * s) * T := Nat.mul_le_mul_left _ h

/-! ### Small instances decided by the kernel -/

/-- Directed mesh edges crossing the cut between columns `j` and `j+1` (left to right): exactly `s` of them. -/
def cutEdges (s j : ℕ) : Finset (Cell s × Cell s) :=
  Finset.univ.filter (fun e => Adj e.1 e.2 ∧ e.1.2.val = j ∧ e.2.2.val = j + 1)

theorem cutEdges_two : (cutEdges 2 0).card = 2 := by decide
theorem cutEdges_three_0 : (cutEdges 3 0).card = 3 := by decide
theorem cutEdges_three_1 : (cutEdges 3 1).card = 3 := by decide

theorem diam_two : (∀ u v : Cell 2, mdist u v ≤ 2) ∧ ∃ u v : Cell 2, mdist u v = 2 := by decide
theorem diam_three : (∀ u v : Cell 3, mdist u v ≤ 4) ∧ ∃ u v : Cell 3, mdist u v = 4 := by decide

/-- s = 2, T = 1: the bisection bound is tight, 2 = s * T messages cross. -/
def tight2 : Schedule 2 1 (Fin 2) where
  pos := fun m t => (m, if t = 0 then 0 else 1)
  step := by decide
  cap := by decide

theorem tight2_cross :
    (Finset.univ : Finset (Fin 2)).card = 2 * 1 ∧
    ∀ m ∈ (Finset.univ : Finset (Fin 2)), ((tight2.pos m 0).2.val ≤ 0 ∧ 0 < (tight2.pos m 1).2.val) := by decide

/-- s = 3, T = 2: 6 = s * T messages (two per row) cross the cut between columns 0 and 1; the bound is tight. -/
def tight3 : Schedule 3 2 (Fin 3 × Fin 2) where
  pos := fun m t => (m.1, if t ≤ m.2.val then 0 else 1)
  step := by decide
  cap := by
    intro t ht
    have : t = 0 ∨ t = 1 := by omega
    rcases this with rfl | rfl <;> decide

theorem tight3_cross :
    (Finset.univ : Finset (Fin 3 × Fin 2)).card = 3 * 2 ∧
    ∀ m ∈ (Finset.univ : Finset (Fin 3 × Fin 2)), ((tight3.pos m 0).2.val ≤ 0 ∧ 0 < (tight3.pos m 2).2.val) := by decide

set_option maxRecDepth 100000 in
/-- s = 2, T = 1, k = 3: no schedule delivers 3 messages across the cut between columns 0 and 1
(exhaustive over all 64 x 64 pairs of start/end position tables). -/
theorem no_three_s2_T1 :
    ¬ ∃ p0 : Fin 3 → Cell 2, ∃ p1 : Fin 3 → Cell 2,
      (∀ m, (p0 m).2.val = 0 ∧ (p1 m).2.val = 1) ∧
      (∀ m, p1 m = p0 m ∨ Adj (p0 m) (p1 m)) ∧
      (∀ m m', p0 m ≠ p1 m → p0 m = p0 m' → p1 m = p1 m' → m = m') := by
  decide +kernel

end T1497
