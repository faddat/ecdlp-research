import Mathlib

open Finset BigOperators

namespace OneMoreDL

/-!
# Finite one-more discrete-log game: compression lower bounds in restricted oracle models

Secret: x : Fin n → ZMod r (n independent uniform discrete logs; one-more DL has n = q + 1).
The adversary is a deterministic adaptive strategy tree (randomised strategies are averages of
these, so the success probability of a randomised strategy is at most the best deterministic one).
It is only allowed to interact through oracles, each of whose answers is a function of the secret.

**Model A (any oracle with answers in ZMod r).** Each call chooses an arbitrary function
`Q : (Fin n → ZMod r) → ZMod r` and receives `Q x`.  A discrete-log oracle call on the group element
with exponent form `c·x + d` is the special case `Q x = c·x + d`.  After `k` calls the strategy
outputs a guess `g : Fin n → ZMod r` and wins iff `g = x`.
Theorem `winsA_card_le`: the number of winning secrets is at most `r ^ k`; hence with `n = q + 1`
and `k = q` calls the success probability over the uniform secret is at most `1/r`.

**Model B (DL oracle plus a collision oracle with a hit budget).**  In addition to DL calls, the
strategy makes `t` group-operation queries.  Each one asks an arbitrary function
`E : secrets → Option (Fin m)`; `none` means "the new element equals no held element" and
`some j` is a collision with held element `j` (`m` bounds the number of held elements).  The
restriction: along every path at most `h` collision answers are allowed (a strategy tree has no
branch beyond that; secrets reaching such a branch count as losses).
Theorem `winsB_card_le`: wins ≤ r^q · F m t h with
F m t 0 = 1, F m 0 h = 1, F m (t+1) (h+1) = F m t (h+1) + m * F m t h.
For h = 0 this gives 1/r (collision-free labels), for h = 1 it gives (1 + m t)/r.

NOT proved: a bound for unrestricted generic adversaries (arbitrarily many collisions); that needs a
Shoup-style subspace counting argument that is not formalised here.
-/

abbrev Sec (n r : ℕ) := Fin n → ZMod r

/-! ## Model A -/

/-- Adaptive strategy with at most `k` oracle calls (answers in `ZMod r`). -/
inductive OStrat (n r : ℕ) : ℕ → Type
  | leaf (guess : Sec n r) : OStrat n r 0
  | node {k : ℕ} (Q : Sec n r → ZMod r) (next : ZMod r → OStrat n r k) : OStrat n r (k + 1)

/-- Output of the strategy on secret `x`. -/
def OStrat.run {n r : ℕ} : {k : ℕ} → OStrat n r k → Sec n r → Sec n r
  | _, .leaf g, _ => g
  | _, .node Q next, x => (next (Q x)).run x

/-- The set of secrets on which the strategy wins. -/
noncomputable def winsA {n r k : ℕ} [NeZero r] (s : OStrat n r k) : Finset (Sec n r) :=
  open Classical in Finset.univ.filter fun x => s.run x = x

theorem mem_winsA {n r k : ℕ} [NeZero r] (s : OStrat n r k) (x : Sec n r) :
    x ∈ winsA s ↔ s.run x = x := by
  unfold winsA; simp

theorem winsA_card_le {n r : ℕ} [NeZero r] : ∀ {k : ℕ} (s : OStrat n r k), (winsA s).card ≤ r ^ k
  | _, .leaf g => by
      classical
      have h : winsA (OStrat.leaf g : OStrat n r 0) ⊆ {g} := by
        intro x hx
        rw [mem_winsA] at hx
        simp only [OStrat.run] at hx
        simp [hx.symm]
      simpa using Finset.card_le_card h
  | _, .node Q next => by
      classical
      have hsub : winsA (OStrat.node Q next) ⊆
          Finset.univ.biUnion (fun a : ZMod r => winsA (next a)) := by
        intro x hx
        rw [mem_winsA] at hx
        simp only [OStrat.run] at hx
        simp only [Finset.mem_biUnion, Finset.mem_univ, true_and]
        exact ⟨Q x, (mem_winsA _ _).mpr hx⟩
      calc (winsA (OStrat.node Q next)).card
          ≤ (Finset.univ.biUnion (fun a : ZMod r => winsA (next a))).card := Finset.card_le_card hsub
        _ ≤ ∑ a : ZMod r, (winsA (next a)).card := Finset.card_biUnion_le
        _ ≤ ∑ _a : ZMod r, r ^ _ := Finset.sum_le_sum (fun a _ => winsA_card_le (next a))
        _ = r ^ (_ + 1) := by simp [ZMod.card, pow_succ, mul_comm]

/-- The number of secrets. -/
theorem card_sec (n r : ℕ) [NeZero r] : Fintype.card (Sec n r) = r ^ n := by
  simp [ZMod.card]

/-- Success probability of a strategy over a uniform secret. -/
noncomputable def probA {n r k : ℕ} [NeZero r] (s : OStrat n r k) : ℚ :=
  ((winsA s).card : ℚ) / (r ^ n : ℚ)

/-- **Compression bound**: `k` oracle answers cannot determine `n` uniform logs better than `r^(k-n)`. -/
theorem probA_le {n r k : ℕ} [NeZero r] (s : OStrat n r k) :
    probA s ≤ (r : ℚ) ^ k / (r : ℚ) ^ n := by
  unfold probA
  have hr : (0 : ℚ) < r := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne r)
  have h : ((winsA s).card : ℚ) ≤ (r : ℚ) ^ k := by exact_mod_cast winsA_card_le s
  exact div_le_div_of_nonneg_right h (by positivity)

/-- **One-more DL, oracle model**: `q` discrete-log answers and `q + 1` independent challenges:
the success probability is at most `1/r`. -/
theorem one_more_dl_oracle {r q : ℕ} [NeZero r] (s : OStrat (q + 1) r q) :
    probA s ≤ 1 / (r : ℚ) := by
  have hr : (0 : ℚ) < r := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne r)
  have := probA_le s
  have e : (r : ℚ) ^ q / (r : ℚ) ^ (q + 1) = 1 / (r : ℚ) := by
    field_simp
    ring
  linarith

/-- Strictly fewer answers than unknowns: probability at most `r^(-(n-k))`. -/
theorem probA_le_pow {r n k : ℕ} [NeZero r] (hk : k ≤ n) (s : OStrat n r k) :
    probA s ≤ 1 / (r : ℚ) ^ (n - k) := by
  have hr : (0 : ℚ) < r := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne r)
  have := probA_le s
  have e : (r : ℚ) ^ k / (r : ℚ) ^ n = 1 / (r : ℚ) ^ (n - k) := by
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hk
    rw [Nat.add_sub_cancel_left, pow_add]
    field_simp
  linarith

/-! ## Model B: DL oracle + collision oracle with a hit budget -/

/-- `F m t h`: number of "collision patterns" with at most `h` hits among `t` group queries,
each hit having `m` possible partners. -/
def F (m : ℕ) : ℕ → ℕ → ℕ
  | _, 0 => 1
  | 0, _ + 1 => 1
  | t + 1, h + 1 => F m t (h + 1) + m * F m t h

theorem F_pos (m t h : ℕ) : 1 ≤ F m t h := by
  induction t generalizing h with
  | zero => cases h <;> simp [F]
  | succ t ih => cases h with
    | zero => simp [F]
    | succ h => simp only [F]; have := ih (h + 1); omega

/-- Strategy: `q` DL calls, `t` group queries (collision oracle), at most `h` collision answers on a path. -/
inductive HStrat (n r m : ℕ) : ℕ → ℕ → ℕ → Type
  | leaf (q t h : ℕ) (guess : Sec n r) : HStrat n r m q t h
  | dl {q t h : ℕ} (Q : Sec n r → ZMod r) (next : ZMod r → HStrat n r m q t h) :
      HStrat n r m (q + 1) t h
  | grp0 {q t : ℕ} (E : Sec n r → Option (Fin m)) (miss : HStrat n r m q t 0) :
      HStrat n r m q (t + 1) 0
  | grp {q t h : ℕ} (E : Sec n r → Option (Fin m)) (miss : HStrat n r m q t (h + 1))
      (hit : Fin m → HStrat n r m q t h) : HStrat n r m q (t + 1) (h + 1)

def HStrat.run {n r m : ℕ} : {q t h : ℕ} → HStrat n r m q t h → Sec n r → Sec n r
  | _, _, _, .leaf _ _ _ g, _ => g
  | _, _, _, .dl Q next, x => (next (Q x)).run x
  | _, _, _, .grp0 _ miss, x => miss.run x
  | _, _, _, .grp E miss hit, x =>
      match E x with
      | none => miss.run x
      | some j => (hit j).run x

/-- Winning secrets.  Secrets whose collision answers exceed the budget are routed to the `grp0`
branch, which only has the `none` continuation; for them the strategy is evaluated on that branch
(they may still win there by guessing); to keep the statement clean `winsB` counts only secrets on
which the strategy's *answer sequence stays within budget*, see `inBudget`. -/
def HStrat.inBudget {n r m : ℕ} : {q t h : ℕ} → HStrat n r m q t h → Sec n r → Prop
  | _, _, _, .leaf _ _ _ _, _ => True
  | _, _, _, .dl Q next, x => (next (Q x)).inBudget x
  | _, _, _, .grp0 E miss, x => E x = none ∧ miss.inBudget x
  | _, _, _, .grp E miss hit, x =>
      match E x with
      | none => miss.inBudget x
      | some j => (hit j).inBudget x

noncomputable def winsB {n r m q t h : ℕ} [NeZero r] (s : HStrat n r m q t h) : Finset (Sec n r) :=
  open Classical in Finset.univ.filter fun x => s.inBudget x ∧ s.run x = x

theorem mem_winsB {n r m q t h : ℕ} [NeZero r] (s : HStrat n r m q t h) (x : Sec n r) :
    x ∈ winsB s ↔ (s.inBudget x ∧ s.run x = x) := by
  unfold winsB; simp

theorem winsB_card_le {n r m : ℕ} [NeZero r] :
    ∀ {q t h : ℕ} (s : HStrat n r m q t h), (winsB s).card ≤ r ^ q * F m t h
  | q, t, h, .leaf _ _ _ g => by
      classical
      have hsub : winsB (HStrat.leaf q t h g : HStrat n r m q t h) ⊆ {g} := by
        intro x hx
        rw [mem_winsB] at hx
        simp only [HStrat.run] at hx
        simp [hx.2.symm]
      have := Finset.card_le_card hsub
      have h1 := F_pos m t h
      have h2 : 1 ≤ r ^ q := Nat.one_le_pow _ _ (Nat.pos_of_ne_zero (NeZero.ne r))
      calc (winsB (HStrat.leaf q t h g : HStrat n r m q t h)).card ≤ 1 := by simpa using this
        _ ≤ r ^ q * F m t h := Nat.one_le_iff_ne_zero.mpr (by positivity)
  | _, t, h, .dl Q next => by
      classical
      rename_i q
      have hsub : winsB (HStrat.dl Q next : HStrat n r m (q + 1) t h) ⊆
          Finset.univ.biUnion (fun a : ZMod r => winsB (next a)) := by
        intro x hx
        rw [mem_winsB] at hx
        simp only [HStrat.run, HStrat.inBudget] at hx
        simp only [Finset.mem_biUnion, Finset.mem_univ, true_and]
        exact ⟨Q x, (mem_winsB _ _).mpr hx⟩
      calc (winsB (HStrat.dl Q next : HStrat n r m (q + 1) t h)).card
          ≤ (Finset.univ.biUnion (fun a : ZMod r => winsB (next a))).card := Finset.card_le_card hsub
        _ ≤ ∑ a : ZMod r, (winsB (next a)).card := Finset.card_biUnion_le
        _ ≤ ∑ _a : ZMod r, r ^ q * F m t h := Finset.sum_le_sum (fun a _ => winsB_card_le (next a))
        _ = r ^ (q + 1) * F m t h := by simp [ZMod.card, pow_succ]; ring
  | q, _, _, .grp0 E miss => by
      classical
      have hsub : winsB (HStrat.grp0 E miss : HStrat n r m q _ 0) ⊆ winsB miss := by
        intro x hx
        rw [mem_winsB] at hx
        simp only [HStrat.run, HStrat.inBudget] at hx
        exact (mem_winsB _ _).mpr ⟨hx.1.2, hx.2⟩
      calc (winsB (HStrat.grp0 E miss : HStrat n r m q _ 0)).card ≤ (winsB miss).card :=
            Finset.card_le_card hsub
        _ ≤ r ^ q * F m _ 0 := winsB_card_le miss
        _ = r ^ q * F m (_ + 1) 0 := by simp [F]
  | q, _, _, .grp E miss hit => by
      classical
      rename_i t h
      have hsub : winsB (HStrat.grp E miss hit : HStrat n r m q (t + 1) (h + 1)) ⊆
          winsB miss ∪ Finset.univ.biUnion (fun j : Fin m => winsB (hit j)) := by
        intro x hx
        rw [mem_winsB] at hx
        simp only [HStrat.run, HStrat.inBudget] at hx
        rw [Finset.mem_union]
        rcases hE : E x with _ | j
        · left
          simp only [hE] at hx
          exact (mem_winsB _ _).mpr hx
        · right
          simp only [hE] at hx
          simp only [Finset.mem_biUnion, Finset.mem_univ, true_and]
          exact ⟨j, (mem_winsB _ _).mpr hx⟩
      calc (winsB (HStrat.grp E miss hit : HStrat n r m q (t + 1) (h + 1))).card
          ≤ (winsB miss ∪ Finset.univ.biUnion (fun j : Fin m => winsB (hit j))).card :=
            Finset.card_le_card hsub
        _ ≤ (winsB miss).card + (Finset.univ.biUnion (fun j : Fin m => winsB (hit j))).card :=
            Finset.card_union_le _ _
        _ ≤ (winsB miss).card + ∑ j : Fin m, (winsB (hit j)).card :=
            Nat.add_le_add_left Finset.card_biUnion_le _
        _ ≤ r ^ q * F m t (h + 1) + ∑ _j : Fin m, r ^ q * F m t h :=
            Nat.add_le_add (winsB_card_le miss) (Finset.sum_le_sum (fun j _ => winsB_card_le (hit j)))
        _ = r ^ q * F m (t + 1) (h + 1) := by simp [F]; ring

noncomputable def probB {n r m q t h : ℕ} [NeZero r] (s : HStrat n r m q t h) : ℚ :=
  ((winsB s).card : ℚ) / (r ^ n : ℚ)

/-- **Model B bound.** -/
theorem probB_le {n r m q t h : ℕ} [NeZero r] (s : HStrat n r m q t h) :
    probB s ≤ (r : ℚ) ^ q * (F m t h : ℚ) / (r : ℚ) ^ n := by
  unfold probB
  have h1 : ((winsB s).card : ℚ) ≤ (r : ℚ) ^ q * (F m t h : ℚ) := by exact_mod_cast winsB_card_le s
  exact div_le_div_of_nonneg_right h1 (by positivity)

/-- One-more DL with a collision-free oracle (`h = 0`): at most `1/r`. -/
theorem one_more_dl_collision_free {r m q t : ℕ} [NeZero r] (s : HStrat (q + 1) r m q t 0) :
    probB s ≤ 1 / (r : ℚ) := by
  have hr : (0 : ℚ) < r := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne r)
  have h := probB_le s
  have hF : F m t 0 = 1 := by cases t <;> simp [F]
  rw [hF] at h
  have e : (r : ℚ) ^ q * ((1 : ℕ) : ℚ) / (r : ℚ) ^ (q + 1) = 1 / (r : ℚ) := by
    push_cast; field_simp; ring
  linarith

theorem F_one (m t : ℕ) : F m t 1 = 1 + m * t := by
  induction t with
  | zero => simp [F]
  | succ t ih =>
    simp only [F]; rw [ih]; ring

/-- One-more DL with at most one collision answer per path: at most `(1 + m t)/r`. -/
theorem one_more_dl_one_hit {r m q t : ℕ} [NeZero r] (s : HStrat (q + 1) r m q t 1) :
    probB s ≤ (1 + (m : ℚ) * t) / (r : ℚ) := by
  have hr : (0 : ℚ) < r := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne r)
  have h := probB_le s
  rw [F_one] at h
  have e : (r : ℚ) ^ q * ((1 + m * t : ℕ) : ℚ) / (r : ℚ) ^ (q + 1) = (1 + (m : ℚ) * t) / (r : ℚ) := by
    push_cast; field_simp; ring
  linarith

end OneMoreDL
