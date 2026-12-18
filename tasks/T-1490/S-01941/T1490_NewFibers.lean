import Mathlib

/-!
# R32.1 Exact timing / Hamming-weight leakage bounds for unblinded GLV on j = 0 CM curves

This file is a finite, kernel-checked analysis of what an *unblinded* GLV scalar
multiplication on a `j = 0` CM curve leaks through its group-operation count, and of how much
that leak helps an adversary that may additionally spend a bounded number of equality tests.

## Model and standing assumptions

* `E / F_p : y^2 = x^3 + b` with `p = 1 (mod 3)` has `j = 0` and an automorphism of order three
  which acts on a prime-order subgroup `<P>`, `#<P> = r`, as multiplication by a scalar
  `lambda` with `lambda^2 + lambda + 1 = 0 (mod r)`.  This structural fact is the standing
  assumption of the GLV setting and is *not* re-proved here; what is proved here is every
  arithmetic and combinatorial statement built on top of it, including the existence of such a
  `lambda` for each `r` treated below (`lam7_rel`, `lam13_rel`, `lam19_rel`) and its absence
  for `r = 2 (mod 3)` (`no_cube_root_11`, `no_cube_root_17`).
* Canonical balanced GLV representative: `n = a + b * lambda (mod r)` with `(a, b)` minimising
  the Eisenstein norm `a^2 - a*b + b^2`, ties broken by smaller `max (|a|, |b|)` and then
  lexicographically (`keyLe`).  Each table below is proved to be exactly this minimum inside an
  explicit search box (`rep7_canonical`, `rep13_canonical`, `rep19_canonical`).
* Deterministic timing assumption (A1, *pair-resolving*): the implementation evaluates
  `[a]P + [b]phi(P)` by interleaved double-and-add with shared doublings, no blinding, no dummy
  operations, constant per-operation cost, and the measurement separates the two addition
  chains.  Then the observation is exactly `leakOf (a, b) = (popcount |a|, popcount |b|)`:
  additions per coordinate are `popcount |k| - 1` (`addsFor`), so the pair of addition counts and
  the pair of Hamming weights determine each other (`cost_pins_leak_7/13/19`).
* Deterministic timing assumption (A2, *sum-only*): the measurement reveals only the total
  addition count, i.e. `sumLeakOf (a, b) = popcount |a| + popcount |b|`.  A2 is strictly weaker
  than A1 and its coarser fibers are also computed below.
* Adversary model: after observing the leak the adversary may run an adaptive sequence of
  equality tests `n = x?` inside the leak fiber.  Since a failed test reveals nothing but
  `n != x`, every deterministic adaptive strategy follows one fixed all-"no" query path, which
  is what `EqAdversary` records: at most `N` queries plus one final output.  With the Shoup
  convention of the platform record (T-1374), `T` generic group operations afford
  `N = C(T+2, 2)` truthful equality tests, hence at most `N + 1 = C(T+2, 2) + 1` scalars can be
  pinned down inside one fiber.

## What is proved

* `guess_success_le`: observing any leak with finitely many values `L` and then guessing once
  succeeds for at most `L.card` secrets -- the exact maximum-posterior bound.
* `success_in_fiber_le`, `total_success_le`: an `N`-query adaptive equality adversary succeeds
  on at most `min (fiber size) (N + 1)` secrets per fiber, hence on at most
  `sum over fibers of min (fiber size) (N + 1)` secrets overall.
* Exact fiber cardinalities and the resulting bounds for `r = 7, 13, 19` under A1 and A2, the
  degenerate `r = 11, 17` controls, and the numeric Shoup budgets for `T = 0, 1, 2, 3, 4`.
* Attainment: `total13_T1_tight` and `total19_T2_tight` exhibit explicit adversaries meeting
  the bound, so those counts are exact; `budget13_saturates` and `budget19_saturates` locate
  the budget `T = 3` from which the fiberwise bound degenerates to `r`.

## Scope

Every statement is a finite exact count for the listed `r`; nothing here is asymptotic, and no
claim of any kind about `o(sqrt r)` ECDLP complexity is made or implied.  The bounds are
information-theoretic upper bounds on what the stated leak plus a bounded query budget can
reveal; they say nothing about any deployed implementation.
-/

namespace GLVTimingLeak

open Finset

/-! ## 1. Bit-level cost primitives -/

/-- Fuel-driven population count: structural recursion only, so the kernel reduces it. -/
def popcountAux : ℕ → ℕ → ℕ
  | 0, _ => 0
  | _ + 1, 0 => 0
  | fuel + 1, n + 1 => (n + 1) % 2 + popcountAux fuel ((n + 1) / 2)

/-- Hamming weight of the binary expansion of `n`. -/
def popcount (n : ℕ) : ℕ := popcountAux (n + 1) n

/-- Fuel-driven bit length. -/
def bitlenAux : ℕ → ℕ → ℕ
  | 0, _ => 0
  | _ + 1, 0 => 0
  | fuel + 1, n + 1 => 1 + bitlenAux fuel ((n + 1) / 2)

/-- Number of bits of `n` (`bitlen 0 = 0`). -/
def bitlen (n : ℕ) : ℕ := bitlenAux (n + 1) n

/-- Group additions of a left-to-right double-and-add chain for the scalar `k`; signed digits
cost nothing extra because inversion on `E` is free. -/
def addsFor (k : ℤ) : ℕ := popcount k.natAbs - 1

/-- Additions of the interleaved GLV evaluation of `[a]P + [b]phi(P)`. -/
def addCost (p : ℤ × ℤ) : ℕ := addsFor p.1 + addsFor p.2

/-- Doublings of the interleaved GLV evaluation (shared between both chains). -/
def dblCost (p : ℤ × ℤ) : ℕ := max (bitlen p.1.natAbs) (bitlen p.2.natAbs) - 1

/-- Number of nonzero coordinates of a representative pair. -/
def nonzeroCoords (p : ℤ × ℤ) : ℕ :=
  (if p.1 = 0 then 0 else 1) + (if p.2 = 0 then 0 else 1)

/-- Observation under assumption A1 (pair-resolving measurement). -/
def leakOf (p : ℤ × ℤ) : ℕ × ℕ := (popcount p.1.natAbs, popcount p.2.natAbs)

/-- Observation under assumption A2 (sum-only measurement). -/
def sumLeakOf (p : ℤ × ℤ) : ℕ := popcount p.1.natAbs + popcount p.2.natAbs

/-- Eisenstein norm of `a + b*omega`, `omega^2 + omega + 1 = 0`. -/
def eisNorm (a b : ℤ) : ℤ := a * a - a * b + b * b

/-- Canonical selection order: minimal Eisenstein norm, then minimal `max (|a|, |b|)`, then
lexicographic in `(a, b)`. -/
def keyLe (p q : ℤ × ℤ) : Bool :=
  let n1 := eisNorm p.1 p.2
  let n2 := eisNorm q.1 q.2
  let m1 := max p.1.natAbs p.2.natAbs
  let m2 := max q.1.natAbs q.2.natAbs
  decide (n1 < n2) ||
    (decide (n1 = n2) &&
      (decide (m1 < m2) ||
        (decide (m1 = m2) &&
          (decide (p.1 < q.1) || (decide (p.1 = q.1) && decide (p.2 ≤ q.2))))))

/-! ## 2. Generic leakage combinatorics -/

variable {α β : Type*}

/-- The set of secrets sharing one observed leak value. -/
def fiber [Fintype α] [DecidableEq β] (leak : α → β) (l : β) : Finset α :=
  univ.filter (fun a => leak a = l)

/-- A deterministic adaptive equality-test adversary with budget `N`.  A failed test
`n = x?` reveals only `n != x`, so the whole strategy is pinned down by the queries it asks on
the all-"no" path together with its final output. -/
structure EqAdversary (α : Type*) (N : ℕ) where
  /-- The queries asked along the all-"no" path. -/
  q : Fin N → α
  /-- The value output after every query failed. -/
  out : α

/-- Every secret such an adversary can ever name. -/
def named [DecidableEq α] {N : ℕ} (st : EqAdversary α N) : Finset α :=
  (univ.image st.q) ∪ {st.out}

theorem card_named_le [DecidableEq α] {N : ℕ} (st : EqAdversary α N) :
    (named st).card ≤ N + 1 := by
  refine (Finset.card_union_le _ _).trans ?_
  have h1 : (univ.image st.q).card ≤ N := by
    simpa using Finset.card_image_le (s := (univ : Finset (Fin N))) (f := st.q)
  simpa using Nat.add_le_add h1 (le_refl 1)

/-- Inside one fiber of size `m`, an `N`-query adaptive equality adversary can name at most
`min m (N + 1)` secrets. -/
theorem success_in_fiber_le [DecidableEq α] {N : ℕ} (S : Finset α) (st : EqAdversary α N) :
    (S ∩ named st).card ≤ min S.card (N + 1) :=
  le_min (Finset.card_le_card Finset.inter_subset_left)
    ((Finset.card_le_card Finset.inter_subset_right).trans (card_named_le st))

/-- Maximum-posterior bound: after observing a leak with at most `L.card` possible values, a
single guess is correct for at most `L.card` secrets. -/
theorem guess_success_le [Fintype α] [DecidableEq α] [DecidableEq β]
    (leak : α → β) (L : Finset β) (hL : ∀ a, leak a ∈ L) (g : β → α) :
    (univ.filter (fun a => g (leak a) = a)).card ≤ L.card := by
  refine Finset.card_le_card_of_injOn leak (fun a _ => hL a) ?_
  intro x hx y hy hxy
  have hx' : g (leak x) = x := by simpa using hx
  have hy' : g (leak y) = y := by simpa using hy
  rw [← hx', ← hy', hxy]

/-- Leak-plus-queries bound: an adversary that observes the leak and then spends at most `N`
adaptive equality tests inside the fiber names at most
`sum over fibers of min (fiber size) (N + 1)` secrets. -/
theorem total_success_le [Fintype α] [DecidableEq α] [DecidableEq β] {N : ℕ}
    (leak : α → β) (L : Finset β) (hL : ∀ a, leak a ∈ L) (st : β → EqAdversary α N) :
    (univ.filter (fun a => a ∈ named (st (leak a)))).card
      ≤ ∑ l ∈ L, min (fiber leak l).card (N + 1) := by
  have hpart :
      (univ.filter (fun a => a ∈ named (st (leak a)))).card
        = ∑ l ∈ L, ((univ.filter (fun a => a ∈ named (st (leak a)))).filter
            (fun a => leak a = l)).card :=
    Finset.card_eq_sum_card_fiberwise (fun a _ => hL a)
  rw [hpart]
  refine Finset.sum_le_sum ?_
  intro l _
  refine le_trans (Finset.card_le_card ?_) (success_in_fiber_le (fiber leak l) (st l))
  intro a ha
  simp only [Finset.mem_filter, Finset.mem_univ, true_and] at ha
  obtain ⟨hmem, hleak⟩ := ha
  subst hleak
  exact Finset.mem_inter.mpr ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ a, rfl⟩, hmem⟩

/-- Bridge from the integer congruences used by the tables to equalities in `ZMod c`. -/
theorem int_emod_to_zmod {c : ℕ} {a b : ℤ} (h : a % (c : ℤ) = b % (c : ℤ)) :
    ((a : ZMod c)) = ((b : ZMod c)) :=
  (ZMod.intCast_eq_intCast_iff a b c).mpr h

/-! ## 3. Shoup query budget (platform convention of T-1374) -/

/-- `T` generic group operations afford `C(T+2, 2)` truthful equality tests. -/
theorem shoup_budget :
    Nat.choose 2 2 = 1 ∧ Nat.choose 3 2 = 3 ∧ Nat.choose 4 2 = 6 ∧
      Nat.choose 5 2 = 10 ∧ Nat.choose 6 2 = 15 := by decide

/-! ## 4. `r = 7`, `lambda = 2` -/

theorem lam7_rel : ((2 : ZMod 7)) ^ 2 + 2 + 1 = 0 := by decide

/-- Canonical balanced GLV representatives for `r = 7`. -/
def repTable7 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (0, 1)
  | 3 => (1, 1)
  | 4 => (-1, -1)
  | 5 => (0, -1)
  | 6 => (-1, 0)
  | _ => (0, 0)

def rep7 (n : Fin 7) : ℤ × ℤ := repTable7 (n : ℕ)

theorem rep7_valid : ∀ n : Fin 7, ((rep7 n).1 + (rep7 n).2 * 2) % 7 = ((n : ℕ) : ℤ) % 7 := by
  decide

theorem rep7_valid_zmod (n : Fin 7) :
    ((((rep7 n).1 + (rep7 n).2 * 2 : ℤ) : ZMod 7)) = (((n : ℕ) : ℤ) : ZMod 7) :=
  int_emod_to_zmod (rep7_valid n)

theorem rep7_canonical :
    ∀ n : Fin 7, ∀ i : Fin 7, ∀ j : Fin 7,
      (((i : ℕ) : ℤ) - 3 + (((j : ℕ) : ℤ) - 3) * 2) % 7 = ((n : ℕ) : ℤ) % 7 →
        keyLe (rep7 n) ((((i : ℕ) : ℤ) - 3), (((j : ℕ) : ℤ) - 3)) = true := by
  decide

def leak7 (n : Fin 7) : ℕ × ℕ := leakOf (rep7 n)

def leaks7 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (1, 0), (1, 1)}

theorem leak7_mem : ∀ n : Fin 7, leak7 n ∈ leaks7 := by decide

theorem leaks7_card : leaks7.card = 4 := by decide

/-- Exact candidate counts (fiber cardinalities) for `r = 7` under A1. -/
theorem fiber7_cards :
    (fiber leak7 (0, 0)).card = 1 ∧ (fiber leak7 (0, 1)).card = 2 ∧
      (fiber leak7 (1, 0)).card = 2 ∧ (fiber leak7 (1, 1)).card = 2 := by decide

/-- The addition count pins the leak down exactly: cost and Hamming weights determine each
other on every canonical representative. -/
theorem cost_pins_leak_7 :
    ∀ n : Fin 7, addCost (rep7 n) + nonzeroCoords (rep7 n) = sumLeakOf (rep7 n) := by decide

/-- Maximum-posterior bound for `r = 7`: at most 4 of the 7 scalars. -/
theorem guess7_le (g : (ℕ × ℕ) → Fin 7) :
    (univ.filter (fun n : Fin 7 => g (leak7 n) = n)).card ≤ 4 :=
  (guess_success_le leak7 leaks7 leak7_mem g).trans (le_of_eq leaks7_card)

theorem total7_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 7) 1) :
    (univ.filter (fun n : Fin 7 => n ∈ named (st (leak7 n)))).card ≤ 7 :=
  (total_success_le leak7 leaks7 leak7_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks7, min (fiber leak7 l).card (1 + 1) = 7))

/-! ## 5. `r = 13`, `lambda = 3` -/

theorem lam13_rel : ((3 : ZMod 13)) ^ 2 + 3 + 1 = 0 := by decide

def repTable13 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (-1, 1)
  | 3 => (0, 1)
  | 4 => (1, 1)
  | 5 => (2, 1)
  | 6 => (-1, -2)
  | 7 => (1, 2)
  | 8 => (-2, -1)
  | 9 => (-1, -1)
  | 10 => (0, -1)
  | 11 => (1, -1)
  | 12 => (-1, 0)
  | _ => (0, 0)

def rep13 (n : Fin 13) : ℤ × ℤ := repTable13 (n : ℕ)

theorem rep13_valid : ∀ n : Fin 13, ((rep13 n).1 + (rep13 n).2 * 3) % 13 = ((n : ℕ) : ℤ) % 13 := by
  decide

theorem rep13_valid_zmod (n : Fin 13) :
    ((((rep13 n).1 + (rep13 n).2 * 3 : ℤ) : ZMod 13)) = (((n : ℕ) : ℤ) : ZMod 13) :=
  int_emod_to_zmod (rep13_valid n)

theorem rep13_canonical :
    ∀ n : Fin 13, ∀ i : Fin 9, ∀ j : Fin 9,
      (((i : ℕ) : ℤ) - 4 + (((j : ℕ) : ℤ) - 4) * 3) % 13 = ((n : ℕ) : ℤ) % 13 →
        keyLe (rep13 n) ((((i : ℕ) : ℤ) - 4), (((j : ℕ) : ℤ) - 4)) = true := by
  decide

def leak13 (n : Fin 13) : ℕ × ℕ := leakOf (rep13 n)

def leaks13 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (1, 0), (1, 1)}

theorem leak13_mem : ∀ n : Fin 13, leak13 n ∈ leaks13 := by decide

theorem leaks13_card : leaks13.card = 4 := by decide

/-- Exact candidate counts for `r = 13` under A1: one singleton fiber, two pairs and one fiber
of eight scalars. -/
theorem fiber13_cards :
    (fiber leak13 (0, 0)).card = 1 ∧ (fiber leak13 (0, 1)).card = 2 ∧
      (fiber leak13 (1, 0)).card = 2 ∧ (fiber leak13 (1, 1)).card = 8 := by decide

/-- Coarser fibers under the weaker sum-only assumption A2. -/
theorem sumfiber13_cards :
    (fiber (fun n : Fin 13 => sumLeakOf (rep13 n)) 0).card = 1 ∧
      (fiber (fun n : Fin 13 => sumLeakOf (rep13 n)) 1).card = 4 ∧
        (fiber (fun n : Fin 13 => sumLeakOf (rep13 n)) 2).card = 8 := by decide

theorem cost_pins_leak_13 :
    ∀ n : Fin 13, addCost (rep13 n) + nonzeroCoords (rep13 n) = sumLeakOf (rep13 n) := by decide

/-- Maximum-posterior bound for `r = 13`: at most 4 of the 13 scalars. -/
theorem guess13_le (g : (ℕ × ℕ) → Fin 13) :
    (univ.filter (fun n : Fin 13 => g (leak13 n) = n)).card ≤ 4 :=
  (guess_success_le leak13 leaks13 leak13_mem g).trans (le_of_eq leaks13_card)

/-- `T = 0` (one truthful equality test): at most 7 of the 13 scalars. -/
theorem total13_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 13) 1) :
    (univ.filter (fun n : Fin 13 => n ∈ named (st (leak13 n)))).card ≤ 7 :=
  (total_success_le leak13 leaks13 leak13_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks13, min (fiber leak13 l).card (1 + 1) = 7))

/-- `T = 1` (`C(3,2) = 3` tests): at most 9 of the 13 scalars. -/
theorem total13_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 13) 3) :
    (univ.filter (fun n : Fin 13 => n ∈ named (st (leak13 n)))).card ≤ 9 :=
  (total_success_le leak13 leaks13 leak13_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks13, min (fiber leak13 l).card (3 + 1) = 9))

/-- `T = 2` (`C(4,2) = 6` tests): at most 12 of the 13 scalars, so at least one scalar survives. -/
theorem total13_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 13) 6) :
    (univ.filter (fun n : Fin 13 => n ∈ named (st (leak13 n)))).card ≤ 12 :=
  (total_success_le leak13 leaks13 leak13_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks13, min (fiber leak13 l).card (6 + 1) = 12))

/-- The `T = 1` bound is attained: this explicit adversary names exactly 9 of the 13 scalars
(the singleton fiber, both scalars of each two-element fiber, and 4 of the 8 scalars of the
large fiber), so `total13_T1` is exact and not merely an upper bound. -/
def st13_T1 : (ℕ × ℕ) → EqAdversary (Fin 13) 3 := fun l =>
  if l = (0, 0) then ⟨fun _ => 0, 0⟩
  else if l = (1, 0) then ⟨fun _ => 1, 12⟩
  else if l = (0, 1) then ⟨fun _ => 3, 10⟩
  else if l = (1, 1) then
    ⟨fun i => if (i : ℕ) = 0 then 2 else if (i : ℕ) = 1 then 4 else 5, 6⟩
  else ⟨fun _ => 0, 0⟩

theorem total13_T1_tight :
    (univ.filter (fun n : Fin 13 => n ∈ named (st13_T1 (leak13 n)))).card = 9 := by decide

/-- Saturation point for `r = 13`: with `T = 3`, i.e. `C(5,2) = 10` truthful equality tests, the
fiberwise budget already covers every scalar, so no bound below `r` survives from `T = 3` on. -/
theorem budget13_saturates :
    (∑ l ∈ leaks13, min (fiber leak13 l).card (10 + 1) = 13) ∧
      (∑ l ∈ leaks13, min (fiber leak13 l).card (15 + 1) = 13) := by decide

/-! ## 6. `r = 19`, `lambda = 7` -/

theorem lam19_rel : ((7 : ZMod 19)) ^ 2 + 7 + 1 = 0 := by decide

def repTable19 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (2, 0)
  | 3 => (-2, -2)
  | 4 => (-1, -2)
  | 5 => (0, -2)
  | 6 => (-1, 1)
  | 7 => (0, 1)
  | 8 => (1, 1)
  | 9 => (2, 1)
  | 10 => (-2, -1)
  | 11 => (-1, -1)
  | 12 => (0, -1)
  | 13 => (1, -1)
  | 14 => (0, 2)
  | 15 => (1, 2)
  | 16 => (2, 2)
  | 17 => (-2, 0)
  | 18 => (-1, 0)
  | _ => (0, 0)

def rep19 (n : Fin 19) : ℤ × ℤ := repTable19 (n : ℕ)

theorem rep19_valid : ∀ n : Fin 19, ((rep19 n).1 + (rep19 n).2 * 7) % 19 = ((n : ℕ) : ℤ) % 19 := by
  decide

theorem rep19_valid_zmod (n : Fin 19) :
    ((((rep19 n).1 + (rep19 n).2 * 7 : ℤ) : ZMod 19)) = (((n : ℕ) : ℤ) : ZMod 19) :=
  int_emod_to_zmod (rep19_valid n)

theorem rep19_canonical :
    ∀ n : Fin 19, ∀ i : Fin 9, ∀ j : Fin 9,
      (((i : ℕ) : ℤ) - 4 + (((j : ℕ) : ℤ) - 4) * 7) % 19 = ((n : ℕ) : ℤ) % 19 →
        keyLe (rep19 n) ((((i : ℕ) : ℤ) - 4), (((j : ℕ) : ℤ) - 4)) = true := by
  decide

def leak19 (n : Fin 19) : ℕ × ℕ := leakOf (rep19 n)

def leaks19 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (1, 0), (1, 1)}

theorem leak19_mem : ∀ n : Fin 19, leak19 n ∈ leaks19 := by decide

theorem leaks19_card : leaks19.card = 4 := by decide

/-- Exact candidate counts for `r = 19` under A1. -/
theorem fiber19_cards :
    (fiber leak19 (0, 0)).card = 1 ∧ (fiber leak19 (0, 1)).card = 4 ∧
      (fiber leak19 (1, 0)).card = 4 ∧ (fiber leak19 (1, 1)).card = 10 := by decide

theorem cost_pins_leak_19 :
    ∀ n : Fin 19, addCost (rep19 n) + nonzeroCoords (rep19 n) = sumLeakOf (rep19 n) := by decide

/-- Maximum-posterior bound for `r = 19`: at most 4 of the 19 scalars. -/
theorem guess19_le (g : (ℕ × ℕ) → Fin 19) :
    (univ.filter (fun n : Fin 19 => g (leak19 n) = n)).card ≤ 4 :=
  (guess_success_le leak19 leaks19 leak19_mem g).trans (le_of_eq leaks19_card)

theorem total19_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 19) 1) :
    (univ.filter (fun n : Fin 19 => n ∈ named (st (leak19 n)))).card ≤ 7 :=
  (total_success_le leak19 leaks19 leak19_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks19, min (fiber leak19 l).card (1 + 1) = 7))

theorem total19_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 19) 3) :
    (univ.filter (fun n : Fin 19 => n ∈ named (st (leak19 n)))).card ≤ 13 :=
  (total_success_le leak19 leaks19 leak19_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks19, min (fiber leak19 l).card (3 + 1) = 13))

theorem total19_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 19) 6) :
    (univ.filter (fun n : Fin 19 => n ∈ named (st (leak19 n)))).card ≤ 16 :=
  (total_success_le leak19 leaks19 leak19_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks19, min (fiber leak19 l).card (6 + 1) = 16))

/-- The `T = 2` bound is attained for `r = 19`: this explicit adversary names exactly 16 of the
19 scalars. -/
def st19_T2 : (ℕ × ℕ) → EqAdversary (Fin 19) 6 := fun l =>
  if l = (0, 0) then ⟨fun _ => 0, 0⟩
  else if l = (1, 0) then
    ⟨fun i => if (i : ℕ) = 0 then 1 else if (i : ℕ) = 1 then 2 else 17, 18⟩
  else if l = (0, 1) then
    ⟨fun i => if (i : ℕ) = 0 then 5 else if (i : ℕ) = 1 then 7 else 12, 14⟩
  else if l = (1, 1) then
    ⟨fun i =>
      if (i : ℕ) = 0 then 3 else if (i : ℕ) = 1 then 4 else if (i : ℕ) = 2 then 6
      else if (i : ℕ) = 3 then 8 else if (i : ℕ) = 4 then 9 else 10, 11⟩
  else ⟨fun _ => 0, 0⟩

theorem total19_T2_tight :
    (univ.filter (fun n : Fin 19 => n ∈ named (st19_T2 (leak19 n)))).card = 16 := by decide

/-- Saturation point for `r = 19`: `T = 3` (`C(5,2) = 10` tests) already covers every scalar. -/
theorem budget19_saturates :
    (∑ l ∈ leaks19, min (fiber leak19 l).card (10 + 1) = 19) ∧
      (∑ l ∈ leaks19, min (fiber leak19 l).card (15 + 1) = 19) := by decide

/-! ## 7. Degenerate controls `r = 2 (mod 3)`: no order-three endomorphism scalar -/

theorem no_cube_root_11 : ∀ x : ZMod 11, x ^ 2 + x + 1 ≠ 0 := by decide

theorem no_cube_root_17 : ∀ x : ZMod 17, x ^ 2 + x + 1 ≠ 0 := by decide

/-- Plain (non-GLV) scalar Hamming-weight leak. -/
def plainLeak (r : ℕ) (n : Fin r) : ℕ := popcount (n : ℕ)

/-- Control fibers for `r = 11`: sizes 1, 4, 5, 1. -/
theorem plain11_cards :
    (fiber (plainLeak 11) 0).card = 1 ∧ (fiber (plainLeak 11) 1).card = 4 ∧
      (fiber (plainLeak 11) 2).card = 5 ∧ (fiber (plainLeak 11) 3).card = 1 := by decide

/-- Control fibers for `r = 17`: sizes 1, 5, 6, 4, 1. -/
theorem plain17_cards :
    (fiber (plainLeak 17) 0).card = 1 ∧ (fiber (plainLeak 17) 1).card = 5 ∧
      (fiber (plainLeak 17) 2).card = 6 ∧ (fiber (plainLeak 17) 3).card = 4 ∧
        (fiber (plainLeak 17) 4).card = 1 := by decide



/-! ============================================================================
T-1490 extension: the next five prime orders r = 31, 37, 43, 61, 67.
Only the representative tables and verdicts are new; the generic lemmas
(guess_success_le, success_in_fiber_le, total_success_le, EqAdversary, keyLe,
leakOf, ... ) are exactly those of R32.1 above.  The canonical box is
|a|,|b| <= 6 for all five r.  No asymptotic claim.
============================================================================ -/


/-! ## `r = 31`, `lambda = 5` -/
theorem lam31_rel : ((5 : ZMod 31)) ^ 2 + 5 + 1 = 0 := by decide

def repTable31 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (2, 0)
  | 3 => (-2, 1)
  | 4 => (-1, 1)
  | 5 => (0, 1)
  | 6 => (1, 1)
  | 7 => (2, 1)
  | 8 => (3, 1)
  | 9 => (-1, 2)
  | 10 => (0, 2)
  | 11 => (1, 2)
  | 12 => (2, 2)
  | 13 => (3, 2)
  | 14 => (-2, -3)
  | 15 => (-1, -3)
  | 16 => (1, 3)
  | 17 => (2, 3)
  | 18 => (-3, -2)
  | 19 => (-2, -2)
  | 20 => (-1, -2)
  | 21 => (0, -2)
  | 22 => (1, -2)
  | 23 => (-3, -1)
  | 24 => (-2, -1)
  | 25 => (-1, -1)
  | 26 => (0, -1)
  | 27 => (1, -1)
  | 28 => (2, -1)
  | 29 => (-2, 0)
  | 30 => (-1, 0)
  | _ => (0, 0)

def rep31 (n : Fin 31) : ℤ × ℤ := repTable31 (n : ℕ)

theorem rep31_valid : ∀ n : Fin 31, ((rep31 n).1 + (rep31 n).2 * 5) % 31 = ((n : ℕ) : ℤ) % 31 := by
  decide

theorem rep31_valid_zmod (n : Fin 31) :
    ((((rep31 n).1 + (rep31 n).2 * 5 : ℤ) : ZMod 31)) = (((n : ℕ) : ℤ) : ZMod 31) :=
  int_emod_to_zmod (rep31_valid n)

theorem rep31_canonical :
    ∀ n : Fin 31, ∀ i : Fin 13, ∀ j : Fin 13,
      (((i : ℕ) : ℤ) - 6 + (((j : ℕ) : ℤ) - 6) * 5) % 31 = ((n : ℕ) : ℤ) % 31 →
        keyLe (rep31 n) ((((i : ℕ) : ℤ) - 6), (((j : ℕ) : ℤ) - 6)) = true := by
  decide

def leak31 (n : Fin 31) : ℕ × ℕ := leakOf (rep31 n)

def leaks31 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (1, 0), (1, 1), (1, 2), (2, 1)}

theorem leak31_mem : ∀ n : Fin 31, leak31 n ∈ leaks31 := by decide

theorem leaks31_card : leaks31.card = 6 := by decide

theorem fiber31_cards :
      (fiber leak31 (0, 0)).card = 1 ∧
      (fiber leak31 (0, 1)).card = 4 ∧
      (fiber leak31 (1, 0)).card = 4 ∧
      (fiber leak31 (1, 1)).card = 14 ∧
      (fiber leak31 (1, 2)).card = 4 ∧
      (fiber leak31 (2, 1)).card = 4
    := by decide

theorem largest31 : (fiber leak31 (1, 1)).card = 14 ∧
    ∀ l ∈ leaks31, (fiber leak31 l).card ≤ 14 := by decide

theorem total31_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 31) 1) :
    (univ.filter (fun n : Fin 31 => n ∈ named (st (leak31 n)))).card ≤ 11 :=
  (total_success_le leak31 leaks31 leak31_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks31, min (fiber leak31 l).card (1 + 1) = 11))

theorem total31_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 31) 3) :
    (univ.filter (fun n : Fin 31 => n ∈ named (st (leak31 n)))).card ≤ 21 :=
  (total_success_le leak31 leaks31 leak31_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks31, min (fiber leak31 l).card (3 + 1) = 21))

theorem total31_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 31) 6) :
    (univ.filter (fun n : Fin 31 => n ∈ named (st (leak31 n)))).card ≤ 24 :=
  (total_success_le leak31 leaks31 leak31_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks31, min (fiber leak31 l).card (6 + 1) = 24))

theorem total31_T3 (st : (ℕ × ℕ) → EqAdversary (Fin 31) 10) :
    (univ.filter (fun n : Fin 31 => n ∈ named (st (leak31 n)))).card ≤ 28 :=
  (total_success_le leak31 leaks31 leak31_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks31, min (fiber leak31 l).card (10 + 1) = 28))

theorem total31_T4 (st : (ℕ × ℕ) → EqAdversary (Fin 31) 15) :
    (univ.filter (fun n : Fin 31 => n ∈ named (st (leak31 n)))).card ≤ 31 :=
  (total_success_le leak31 leaks31 leak31_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks31, min (fiber leak31 l).card (15 + 1) = 31))

theorem budget31_saturates :
    (∑ l ∈ leaks31, min (fiber leak31 l).card (10 + 1) = 28) ∧
      (∑ l ∈ leaks31, min (fiber leak31 l).card (15 + 1) = 31) := by decide


/-! ## `r = 37`, `lambda = 10` -/
theorem lam37_rel : ((10 : ZMod 37)) ^ 2 + 10 + 1 = 0 := by decide

def repTable37 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (2, 0)
  | 3 => (3, 0)
  | 4 => (-3, -3)
  | 5 => (-2, -3)
  | 6 => (-1, -3)
  | 7 => (0, -3)
  | 8 => (-2, 1)
  | 9 => (-1, 1)
  | 10 => (0, 1)
  | 11 => (1, 1)
  | 12 => (2, 1)
  | 13 => (3, 1)
  | 14 => (-3, -2)
  | 15 => (-2, -2)
  | 16 => (-1, -2)
  | 17 => (0, -2)
  | 18 => (1, -2)
  | 19 => (-1, 2)
  | 20 => (0, 2)
  | 21 => (1, 2)
  | 22 => (2, 2)
  | 23 => (3, 2)
  | 24 => (-3, -1)
  | 25 => (-2, -1)
  | 26 => (-1, -1)
  | 27 => (0, -1)
  | 28 => (1, -1)
  | 29 => (2, -1)
  | 30 => (0, 3)
  | 31 => (1, 3)
  | 32 => (2, 3)
  | 33 => (3, 3)
  | 34 => (-3, 0)
  | 35 => (-2, 0)
  | 36 => (-1, 0)
  | _ => (0, 0)

def rep37 (n : Fin 37) : ℤ × ℤ := repTable37 (n : ℕ)

theorem rep37_valid : ∀ n : Fin 37, ((rep37 n).1 + (rep37 n).2 * 10) % 37 = ((n : ℕ) : ℤ) % 37 := by
  decide

theorem rep37_valid_zmod (n : Fin 37) :
    ((((rep37 n).1 + (rep37 n).2 * 10 : ℤ) : ZMod 37)) = (((n : ℕ) : ℤ) : ZMod 37) :=
  int_emod_to_zmod (rep37_valid n)

theorem rep37_canonical :
    ∀ n : Fin 37, ∀ i : Fin 13, ∀ j : Fin 13,
      (((i : ℕ) : ℤ) - 6 + (((j : ℕ) : ℤ) - 6) * 10) % 37 = ((n : ℕ) : ℤ) % 37 →
        keyLe (rep37 n) ((((i : ℕ) : ℤ) - 6), (((j : ℕ) : ℤ) - 6)) = true := by
  decide

def leak37 (n : Fin 37) : ℕ × ℕ := leakOf (rep37 n)

def leaks37 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)}

theorem leak37_mem : ∀ n : Fin 37, leak37 n ∈ leaks37 := by decide

theorem leaks37_card : leaks37.card = 9 := by decide

theorem fiber37_cards :
      (fiber leak37 (0, 0)).card = 1 ∧
      (fiber leak37 (0, 1)).card = 4 ∧
      (fiber leak37 (0, 2)).card = 2 ∧
      (fiber leak37 (1, 0)).card = 4 ∧
      (fiber leak37 (1, 1)).card = 14 ∧
      (fiber leak37 (1, 2)).card = 4 ∧
      (fiber leak37 (2, 0)).card = 2 ∧
      (fiber leak37 (2, 1)).card = 4 ∧
      (fiber leak37 (2, 2)).card = 2
    := by decide

theorem largest37 : (fiber leak37 (1, 1)).card = 14 ∧
    ∀ l ∈ leaks37, (fiber leak37 l).card ≤ 14 := by decide

theorem total37_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 37) 1) :
    (univ.filter (fun n : Fin 37 => n ∈ named (st (leak37 n)))).card ≤ 17 :=
  (total_success_le leak37 leaks37 leak37_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks37, min (fiber leak37 l).card (1 + 1) = 17))

theorem total37_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 37) 3) :
    (univ.filter (fun n : Fin 37 => n ∈ named (st (leak37 n)))).card ≤ 27 :=
  (total_success_le leak37 leaks37 leak37_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks37, min (fiber leak37 l).card (3 + 1) = 27))

theorem total37_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 37) 6) :
    (univ.filter (fun n : Fin 37 => n ∈ named (st (leak37 n)))).card ≤ 30 :=
  (total_success_le leak37 leaks37 leak37_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks37, min (fiber leak37 l).card (6 + 1) = 30))

theorem total37_T3 (st : (ℕ × ℕ) → EqAdversary (Fin 37) 10) :
    (univ.filter (fun n : Fin 37 => n ∈ named (st (leak37 n)))).card ≤ 34 :=
  (total_success_le leak37 leaks37 leak37_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks37, min (fiber leak37 l).card (10 + 1) = 34))

theorem total37_T4 (st : (ℕ × ℕ) → EqAdversary (Fin 37) 15) :
    (univ.filter (fun n : Fin 37 => n ∈ named (st (leak37 n)))).card ≤ 37 :=
  (total_success_le leak37 leaks37 leak37_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks37, min (fiber leak37 l).card (15 + 1) = 37))

theorem budget37_saturates :
    (∑ l ∈ leaks37, min (fiber leak37 l).card (10 + 1) = 34) ∧
      (∑ l ∈ leaks37, min (fiber leak37 l).card (15 + 1) = 37) := by decide


/-! ## `r = 43`, `lambda = 6` -/
theorem lam43_rel : ((6 : ZMod 43)) ^ 2 + 6 + 1 = 0 := by decide

def repTable43 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (2, 0)
  | 3 => (3, 0)
  | 4 => (-2, 1)
  | 5 => (-1, 1)
  | 6 => (0, 1)
  | 7 => (1, 1)
  | 8 => (2, 1)
  | 9 => (3, 1)
  | 10 => (-2, 2)
  | 11 => (-1, 2)
  | 12 => (0, 2)
  | 13 => (1, 2)
  | 14 => (2, 2)
  | 15 => (3, 2)
  | 16 => (4, 2)
  | 17 => (-2, -4)
  | 18 => (0, 3)
  | 19 => (1, 3)
  | 20 => (2, 3)
  | 21 => (3, 3)
  | 22 => (-3, -3)
  | 23 => (-2, -3)
  | 24 => (-1, -3)
  | 25 => (0, -3)
  | 26 => (2, 4)
  | 27 => (-4, -2)
  | 28 => (-3, -2)
  | 29 => (-2, -2)
  | 30 => (-1, -2)
  | 31 => (0, -2)
  | 32 => (1, -2)
  | 33 => (2, -2)
  | 34 => (-3, -1)
  | 35 => (-2, -1)
  | 36 => (-1, -1)
  | 37 => (0, -1)
  | 38 => (1, -1)
  | 39 => (2, -1)
  | 40 => (-3, 0)
  | 41 => (-2, 0)
  | 42 => (-1, 0)
  | _ => (0, 0)

def rep43 (n : Fin 43) : ℤ × ℤ := repTable43 (n : ℕ)

theorem rep43_valid : ∀ n : Fin 43, ((rep43 n).1 + (rep43 n).2 * 6) % 43 = ((n : ℕ) : ℤ) % 43 := by
  decide

theorem rep43_valid_zmod (n : Fin 43) :
    ((((rep43 n).1 + (rep43 n).2 * 6 : ℤ) : ZMod 43)) = (((n : ℕ) : ℤ) : ZMod 43) :=
  int_emod_to_zmod (rep43_valid n)

theorem rep43_canonical :
    ∀ n : Fin 43, ∀ i : Fin 13, ∀ j : Fin 13,
      (((i : ℕ) : ℤ) - 6 + (((j : ℕ) : ℤ) - 6) * 6) % 43 = ((n : ℕ) : ℤ) % 43 →
        keyLe (rep43 n) ((((i : ℕ) : ℤ) - 6), (((j : ℕ) : ℤ) - 6)) = true := by
  decide

def leak43 (n : Fin 43) : ℕ × ℕ := leakOf (rep43 n)

def leaks43 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)}

theorem leak43_mem : ∀ n : Fin 43, leak43 n ∈ leaks43 := by decide

theorem leaks43_card : leaks43.card = 9 := by decide

theorem fiber43_cards :
      (fiber leak43 (0, 0)).card = 1 ∧
      (fiber leak43 (0, 1)).card = 4 ∧
      (fiber leak43 (0, 2)).card = 2 ∧
      (fiber leak43 (1, 0)).card = 4 ∧
      (fiber leak43 (1, 1)).card = 20 ∧
      (fiber leak43 (1, 2)).card = 4 ∧
      (fiber leak43 (2, 0)).card = 2 ∧
      (fiber leak43 (2, 1)).card = 4 ∧
      (fiber leak43 (2, 2)).card = 2
    := by decide

theorem largest43 : (fiber leak43 (1, 1)).card = 20 ∧
    ∀ l ∈ leaks43, (fiber leak43 l).card ≤ 20 := by decide

theorem total43_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 43) 1) :
    (univ.filter (fun n : Fin 43 => n ∈ named (st (leak43 n)))).card ≤ 17 :=
  (total_success_le leak43 leaks43 leak43_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks43, min (fiber leak43 l).card (1 + 1) = 17))

theorem total43_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 43) 3) :
    (univ.filter (fun n : Fin 43 => n ∈ named (st (leak43 n)))).card ≤ 27 :=
  (total_success_le leak43 leaks43 leak43_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks43, min (fiber leak43 l).card (3 + 1) = 27))

theorem total43_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 43) 6) :
    (univ.filter (fun n : Fin 43 => n ∈ named (st (leak43 n)))).card ≤ 30 :=
  (total_success_le leak43 leaks43 leak43_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks43, min (fiber leak43 l).card (6 + 1) = 30))

theorem total43_T3 (st : (ℕ × ℕ) → EqAdversary (Fin 43) 10) :
    (univ.filter (fun n : Fin 43 => n ∈ named (st (leak43 n)))).card ≤ 34 :=
  (total_success_le leak43 leaks43 leak43_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks43, min (fiber leak43 l).card (10 + 1) = 34))

theorem total43_T4 (st : (ℕ × ℕ) → EqAdversary (Fin 43) 15) :
    (univ.filter (fun n : Fin 43 => n ∈ named (st (leak43 n)))).card ≤ 39 :=
  (total_success_le leak43 leaks43 leak43_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks43, min (fiber leak43 l).card (15 + 1) = 39))

theorem budget43_saturates :
    (∑ l ∈ leaks43, min (fiber leak43 l).card (15 + 1) = 39) ∧
      (∑ l ∈ leaks43, min (fiber leak43 l).card (21 + 1) = 43) := by decide


/-! ## `r = 61`, `lambda = 13` -/
theorem lam61_rel : ((13 : ZMod 61)) ^ 2 + 13 + 1 = 0 := by decide

def repTable61 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (2, 0)
  | 3 => (3, 0)
  | 4 => (4, 0)
  | 5 => (-4, -4)
  | 6 => (-3, -4)
  | 7 => (-2, -4)
  | 8 => (-1, -4)
  | 9 => (0, -4)
  | 10 => (-3, 1)
  | 11 => (-2, 1)
  | 12 => (-1, 1)
  | 13 => (0, 1)
  | 14 => (1, 1)
  | 15 => (2, 1)
  | 16 => (3, 1)
  | 17 => (4, 1)
  | 18 => (-4, -3)
  | 19 => (-3, -3)
  | 20 => (-2, -3)
  | 21 => (-1, -3)
  | 22 => (0, -3)
  | 23 => (1, -3)
  | 24 => (-2, 2)
  | 25 => (-1, 2)
  | 26 => (0, 2)
  | 27 => (1, 2)
  | 28 => (2, 2)
  | 29 => (3, 2)
  | 30 => (4, 2)
  | 31 => (-4, -2)
  | 32 => (-3, -2)
  | 33 => (-2, -2)
  | 34 => (-1, -2)
  | 35 => (0, -2)
  | 36 => (1, -2)
  | 37 => (2, -2)
  | 38 => (-1, 3)
  | 39 => (0, 3)
  | 40 => (1, 3)
  | 41 => (2, 3)
  | 42 => (3, 3)
  | 43 => (4, 3)
  | 44 => (-4, -1)
  | 45 => (-3, -1)
  | 46 => (-2, -1)
  | 47 => (-1, -1)
  | 48 => (0, -1)
  | 49 => (1, -1)
  | 50 => (2, -1)
  | 51 => (3, -1)
  | 52 => (0, 4)
  | 53 => (1, 4)
  | 54 => (2, 4)
  | 55 => (3, 4)
  | 56 => (4, 4)
  | 57 => (-4, 0)
  | 58 => (-3, 0)
  | 59 => (-2, 0)
  | 60 => (-1, 0)
  | _ => (0, 0)

def rep61 (n : Fin 61) : ℤ × ℤ := repTable61 (n : ℕ)

theorem rep61_valid : ∀ n : Fin 61, ((rep61 n).1 + (rep61 n).2 * 13) % 61 = ((n : ℕ) : ℤ) % 61 := by
  decide

theorem rep61_valid_zmod (n : Fin 61) :
    ((((rep61 n).1 + (rep61 n).2 * 13 : ℤ) : ZMod 61)) = (((n : ℕ) : ℤ) : ZMod 61) :=
  int_emod_to_zmod (rep61_valid n)

theorem rep61_canonical :
    ∀ n : Fin 61, ∀ i : Fin 13, ∀ j : Fin 13,
      (((i : ℕ) : ℤ) - 6 + (((j : ℕ) : ℤ) - 6) * 13) % 61 = ((n : ℕ) : ℤ) % 61 →
        keyLe (rep61 n) ((((i : ℕ) : ℤ) - 6), (((j : ℕ) : ℤ) - 6)) = true := by
  decide

def leak61 (n : Fin 61) : ℕ × ℕ := leakOf (rep61 n)

def leaks61 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)}

theorem leak61_mem : ∀ n : Fin 61, leak61 n ∈ leaks61 := by decide

theorem leaks61_card : leaks61.card = 9 := by decide

theorem fiber61_cards :
      (fiber leak61 (0, 0)).card = 1 ∧
      (fiber leak61 (0, 1)).card = 6 ∧
      (fiber leak61 (0, 2)).card = 2 ∧
      (fiber leak61 (1, 0)).card = 6 ∧
      (fiber leak61 (1, 1)).card = 26 ∧
      (fiber leak61 (1, 2)).card = 8 ∧
      (fiber leak61 (2, 0)).card = 2 ∧
      (fiber leak61 (2, 1)).card = 8 ∧
      (fiber leak61 (2, 2)).card = 2
    := by decide

theorem largest61 : (fiber leak61 (1, 1)).card = 26 ∧
    ∀ l ∈ leaks61, (fiber leak61 l).card ≤ 26 := by decide

theorem total61_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 61) 1) :
    (univ.filter (fun n : Fin 61 => n ∈ named (st (leak61 n)))).card ≤ 17 :=
  (total_success_le leak61 leaks61 leak61_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks61, min (fiber leak61 l).card (1 + 1) = 17))

theorem total61_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 61) 3) :
    (univ.filter (fun n : Fin 61 => n ∈ named (st (leak61 n)))).card ≤ 27 :=
  (total_success_le leak61 leaks61 leak61_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks61, min (fiber leak61 l).card (3 + 1) = 27))

theorem total61_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 61) 6) :
    (univ.filter (fun n : Fin 61 => n ∈ named (st (leak61 n)))).card ≤ 40 :=
  (total_success_le leak61 leaks61 leak61_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks61, min (fiber leak61 l).card (6 + 1) = 40))

theorem total61_T3 (st : (ℕ × ℕ) → EqAdversary (Fin 61) 10) :
    (univ.filter (fun n : Fin 61 => n ∈ named (st (leak61 n)))).card ≤ 46 :=
  (total_success_le leak61 leaks61 leak61_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks61, min (fiber leak61 l).card (10 + 1) = 46))

theorem total61_T4 (st : (ℕ × ℕ) → EqAdversary (Fin 61) 15) :
    (univ.filter (fun n : Fin 61 => n ∈ named (st (leak61 n)))).card ≤ 51 :=
  (total_success_le leak61 leaks61 leak61_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks61, min (fiber leak61 l).card (15 + 1) = 51))

theorem budget61_saturates :
    (∑ l ∈ leaks61, min (fiber leak61 l).card (21 + 1) = 57) ∧
      (∑ l ∈ leaks61, min (fiber leak61 l).card (28 + 1) = 61) := by decide


/-! ## `r = 67`, `lambda = 29` -/
theorem lam67_rel : ((29 : ZMod 67)) ^ 2 + 29 + 1 = 0 := by decide

def repTable67 : ℕ → ℤ × ℤ
  | 0 => (0, 0)
  | 1 => (1, 0)
  | 2 => (2, 0)
  | 3 => (3, 0)
  | 4 => (4, 0)
  | 5 => (-4, -2)
  | 6 => (-3, -2)
  | 7 => (-2, -2)
  | 8 => (-1, -2)
  | 9 => (0, -2)
  | 10 => (1, -2)
  | 11 => (2, -2)
  | 12 => (3, -2)
  | 13 => (2, 5)
  | 14 => (-4, -4)
  | 15 => (-3, -4)
  | 16 => (-2, -4)
  | 17 => (-1, -4)
  | 18 => (0, -4)
  | 19 => (-1, 3)
  | 20 => (0, 3)
  | 21 => (1, 3)
  | 22 => (2, 3)
  | 23 => (3, 3)
  | 24 => (4, 3)
  | 25 => (5, 3)
  | 26 => (-3, 1)
  | 27 => (-2, 1)
  | 28 => (-1, 1)
  | 29 => (0, 1)
  | 30 => (1, 1)
  | 31 => (2, 1)
  | 32 => (3, 1)
  | 33 => (4, 1)
  | 34 => (-4, -1)
  | 35 => (-3, -1)
  | 36 => (-2, -1)
  | 37 => (-1, -1)
  | 38 => (0, -1)
  | 39 => (1, -1)
  | 40 => (2, -1)
  | 41 => (3, -1)
  | 42 => (-5, -3)
  | 43 => (-4, -3)
  | 44 => (-3, -3)
  | 45 => (-2, -3)
  | 46 => (-1, -3)
  | 47 => (0, -3)
  | 48 => (1, -3)
  | 49 => (0, 4)
  | 50 => (1, 4)
  | 51 => (2, 4)
  | 52 => (3, 4)
  | 53 => (4, 4)
  | 54 => (-2, -5)
  | 55 => (-3, 2)
  | 56 => (-2, 2)
  | 57 => (-1, 2)
  | 58 => (0, 2)
  | 59 => (1, 2)
  | 60 => (2, 2)
  | 61 => (3, 2)
  | 62 => (4, 2)
  | 63 => (-4, 0)
  | 64 => (-3, 0)
  | 65 => (-2, 0)
  | 66 => (-1, 0)
  | _ => (0, 0)

def rep67 (n : Fin 67) : ℤ × ℤ := repTable67 (n : ℕ)

theorem rep67_valid : ∀ n : Fin 67, ((rep67 n).1 + (rep67 n).2 * 29) % 67 = ((n : ℕ) : ℤ) % 67 := by
  decide

theorem rep67_valid_zmod (n : Fin 67) :
    ((((rep67 n).1 + (rep67 n).2 * 29 : ℤ) : ZMod 67)) = (((n : ℕ) : ℤ) : ZMod 67) :=
  int_emod_to_zmod (rep67_valid n)

theorem rep67_canonical :
    ∀ n : Fin 67, ∀ i : Fin 13, ∀ j : Fin 13,
      (((i : ℕ) : ℤ) - 6 + (((j : ℕ) : ℤ) - 6) * 29) % 67 = ((n : ℕ) : ℤ) % 67 →
        keyLe (rep67 n) ((((i : ℕ) : ℤ) - 6), (((j : ℕ) : ℤ) - 6)) = true := by
  decide

def leak67 (n : Fin 67) : ℕ × ℕ := leakOf (rep67 n)

def leaks67 : Finset (ℕ × ℕ) := {(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)}

theorem leak67_mem : ∀ n : Fin 67, leak67 n ∈ leaks67 := by decide

theorem leaks67_card : leaks67.card = 9 := by decide

theorem fiber67_cards :
      (fiber leak67 (0, 0)).card = 1 ∧
      (fiber leak67 (0, 1)).card = 6 ∧
      (fiber leak67 (0, 2)).card = 2 ∧
      (fiber leak67 (1, 0)).card = 6 ∧
      (fiber leak67 (1, 1)).card = 26 ∧
      (fiber leak67 (1, 2)).card = 10 ∧
      (fiber leak67 (2, 0)).card = 2 ∧
      (fiber leak67 (2, 1)).card = 10 ∧
      (fiber leak67 (2, 2)).card = 4
    := by decide

theorem largest67 : (fiber leak67 (1, 1)).card = 26 ∧
    ∀ l ∈ leaks67, (fiber leak67 l).card ≤ 26 := by decide

theorem total67_T0 (st : (ℕ × ℕ) → EqAdversary (Fin 67) 1) :
    (univ.filter (fun n : Fin 67 => n ∈ named (st (leak67 n)))).card ≤ 17 :=
  (total_success_le leak67 leaks67 leak67_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks67, min (fiber leak67 l).card (1 + 1) = 17))

theorem total67_T1 (st : (ℕ × ℕ) → EqAdversary (Fin 67) 3) :
    (univ.filter (fun n : Fin 67 => n ∈ named (st (leak67 n)))).card ≤ 29 :=
  (total_success_le leak67 leaks67 leak67_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks67, min (fiber leak67 l).card (3 + 1) = 29))

theorem total67_T2 (st : (ℕ × ℕ) → EqAdversary (Fin 67) 6) :
    (univ.filter (fun n : Fin 67 => n ∈ named (st (leak67 n)))).card ≤ 42 :=
  (total_success_le leak67 leaks67 leak67_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks67, min (fiber leak67 l).card (6 + 1) = 42))

theorem total67_T3 (st : (ℕ × ℕ) → EqAdversary (Fin 67) 10) :
    (univ.filter (fun n : Fin 67 => n ∈ named (st (leak67 n)))).card ≤ 52 :=
  (total_success_le leak67 leaks67 leak67_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks67, min (fiber leak67 l).card (10 + 1) = 52))

theorem total67_T4 (st : (ℕ × ℕ) → EqAdversary (Fin 67) 15) :
    (univ.filter (fun n : Fin 67 => n ∈ named (st (leak67 n)))).card ≤ 57 :=
  (total_success_le leak67 leaks67 leak67_mem st).trans
    (le_of_eq (by decide : ∑ l ∈ leaks67, min (fiber leak67 l).card (15 + 1) = 57))

theorem budget67_saturates :
    (∑ l ∈ leaks67, min (fiber leak67 l).card (21 + 1) = 63) ∧
      (∑ l ∈ leaks67, min (fiber leak67 l).card (28 + 1) = 67) := by decide

def st31_T1 : (ℕ × ℕ) → EqAdversary (Fin 31) 3 := fun l =>
  if l = (0, 0) then ⟨fun _ => 0, 0⟩
  else if l = (0, 1) then ⟨fun i => if (i : ℕ) = 0 then 5 else if (i : ℕ) = 1 then 10 else 21, 26⟩
  else if l = (1, 0) then ⟨fun i => if (i : ℕ) = 0 then 1 else if (i : ℕ) = 1 then 2 else 29, 30⟩
  else if l = (1, 1) then ⟨fun i => if (i : ℕ) = 0 then 3 else if (i : ℕ) = 1 then 4 else 6, 7⟩
  else if l = (1, 2) then ⟨fun i => if (i : ℕ) = 0 then 14 else if (i : ℕ) = 1 then 15 else 16, 17⟩
  else if l = (2, 1) then ⟨fun i => if (i : ℕ) = 0 then 8 else if (i : ℕ) = 1 then 13 else 18, 23⟩
  else ⟨fun _ => 0, 0⟩

theorem total31_T1_tight :
    (univ.filter (fun n : Fin 31 => n ∈ named (st31_T1 (leak31 n)))).card = 21 := by decide

def st37_T1 : (ℕ × ℕ) → EqAdversary (Fin 37) 3 := fun l =>
  if l = (0, 0) then ⟨fun _ => 0, 0⟩
  else if l = (0, 1) then ⟨fun i => if (i : ℕ) = 0 then 10 else if (i : ℕ) = 1 then 17 else 20, 27⟩
  else if l = (0, 2) then ⟨fun _ => 7, 30⟩
  else if l = (1, 0) then ⟨fun i => if (i : ℕ) = 0 then 1 else if (i : ℕ) = 1 then 2 else 35, 36⟩
  else if l = (1, 1) then ⟨fun i => if (i : ℕ) = 0 then 8 else if (i : ℕ) = 1 then 9 else 11, 12⟩
  else if l = (1, 2) then ⟨fun i => if (i : ℕ) = 0 then 5 else if (i : ℕ) = 1 then 6 else 31, 32⟩
  else if l = (2, 0) then ⟨fun _ => 3, 34⟩
  else if l = (2, 1) then ⟨fun i => if (i : ℕ) = 0 then 13 else if (i : ℕ) = 1 then 14 else 23, 24⟩
  else if l = (2, 2) then ⟨fun _ => 4, 33⟩
  else ⟨fun _ => 0, 0⟩

theorem total37_T1_tight :
    (univ.filter (fun n : Fin 37 => n ∈ named (st37_T1 (leak37 n)))).card = 27 := by decide

end GLVTimingLeak
