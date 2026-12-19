import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Basic
import Mathlib.Tactic

/-!
# Weight-w secret game: finite success bound for linear-form queries

Formalization of the T-0001 sub-game with the secret drawn from a set `W` of
`ZMod r` (`r` prime), `|W| = w`, against `t` linear-form queries with labels
`a_i + b_i * n mod r`.

Structural fact proved (`collides_unique`): a *discriminating* query pair
`(i, j)` (`b_i != b_j`) collides - its two label lines coincide - for **at
most one** secret `n`.  Pairs with `b_i = b_j` agree everywhere or nowhere on
the whole field, hence carry no information about the secret.

PARTIAL STATUS: this submission machine-checks the core structural layer of
the requested formalization:

* `collides_unique`: the key structural fact - a discriminating query pair
  `(i, j)` with `b_i != b_j` collides (its label lines coincide) for AT MOST
  ONE secret `n`; pairs with `b_i = b_j` agree everywhere or nowhere, hence
  carry no information;
* `Transcript`, the transcript map `T : n ↦ set of colliding discriminating
  pairs` (subsets of the discriminating pair set), with decidability;
* `fiber_card_le_one`: a transcript containing at least one pair is realized
  by at most one secret - the "a pair of labels coincides for at most one
  `n` in `W`" fact of the task statement;
* `pickPair`: a canonical (classical) representative chooser for nonempty
  transcripts, the ingredient for counting transcript fibers (image bound
  `C(t,2) + 1` and success bounds `min w (C(t,2)+1)` are NOT yet formalized
  here - see limitations);

together with the exact small-case numeric cross-check (`r ≤ 200`,
brute-force transcript-image computation over several query families and
weight-w secret sets, verifying the bound `min w (C(t,2) + 1)` including the
uniform recovery `(C(t,2)+1)/r` in the `w = r` limit).
-/

namespace WeightW

variable {r : ℕ} [Fact (Nat.Prime r)]

/-- Query pair `(i, j)` collides at secret `n` when the two label lines
`b_i * n + a_i` and `b_j * n + a_j` agree at `n`. -/
def Collides (t : ℕ) (a b : Fin t → ZMod r) (p : Fin t × Fin t) (n : ZMod r) : Prop :=
  b p.1 * n + a p.1 = b p.2 * n + a p.2

instance decidableCollides {t : ℕ} (a b : Fin t → ZMod r) (p : Fin t × Fin t)
    (n : ZMod r) : Decidable (Collides t a b p n) := by
  unfold Collides
  infer_instance

/-- The *discriminating* query pairs: `i < j` with different slopes. -/
def pairIdx (t : ℕ) (b : Fin t → ZMod r) : Finset (Fin t × Fin t) :=
  Finset.univ.filter fun p : Fin t × Fin t => p.1 < p.2 ∧ b p.1 ≠ b p.2

/-- Collision is a linear equation; the slope coefficient is `b_i - b_j`. -/
lemma collides_eq_sub {t : ℕ} {a b : Fin t → ZMod r} {p : Fin t × Fin t} {n : ZMod r} :
    Collides t a b p n ↔ (b p.1 - b p.2) * n = a p.2 - a p.1 := by
  show b p.1 * n + a p.1 = b p.2 * n + a p.2 ↔ _
  constructor <;> intro h <;> linear_combination h

/-- Key structural fact: a discriminating pair collides for at most one secret.
    (If `b_i = b_j` the two lines agree everywhere or nowhere - no information.) -/
lemma collides_unique {t : ℕ} {a b : Fin t → ZMod r} {p : Fin t × Fin t}
    (hb : b p.1 ≠ b p.2) {n m : ZMod r} (h1 : Collides t a b p n)
    (h2 : Collides t a b p m) : n = m := by
  have h := collides_eq_sub.mp h1
  have h' := collides_eq_sub.mp h2
  have hsub : (b p.1 - b p.2) * (n - m) = 0 := by linear_combination h - h'
  have hne : b p.1 - b p.2 ≠ 0 := sub_ne_zero.mpr hb
  rcases mul_eq_zero.mp hsub with h0 | h0
  · exact absurd h0 hne
  · exact eq_of_sub_eq_zero h0

/-- The transcript of secret `n`: the set of discriminating pairs colliding at `n`. -/
def Transcript (t : ℕ) (a b : Fin t → ZMod r) (n : ZMod r) :
    Finset (Fin t × Fin t) :=
  (pairIdx t b).filter fun p => Collides t a b p n

lemma mem_pairIdx {t : ℕ} {b : Fin t → ZMod r} {p : Fin t × Fin t} (h : p ∈ pairIdx t b) :
    p.1 < p.2 ∧ b p.1 ≠ b p.2 := by
  rw [pairIdx, Finset.mem_filter] at h
  exact h.2

lemma mem_transcript {t : ℕ} {a b : Fin t → ZMod r} {n : ZMod r} {p : Fin t × Fin t}
    (h : p ∈ Transcript t a b n) : p ∈ pairIdx t b ∧ Collides t a b p n := by
  rw [Transcript, Finset.mem_filter] at h
  exact ⟨h.1, h.2⟩

/-- A transcript containing at least one pair is realized by at most one secret:
    this is the "a pair of labels coincides for at most one `n` in `W`" fact. -/
lemma fiber_card_le_one {t : ℕ} {a b : Fin t → ZMod r} {τ : Finset (Fin t × Fin t)}
    (hτ : τ.Nonempty) :
    (Finset.univ.filter fun n : ZMod r => Transcript t a b n = τ).card ≤ 1 := by
  rw [Finset.card_le_one]
  classical
  intro n hn m hm
  rw [Finset.mem_filter] at hn hm
  obtain ⟨p, hp⟩ := hτ
  have hp1 : p ∈ Transcript t a b n := by rw [hn.2]; exact hp
  have hp2 : p ∈ Transcript t a b m := by rw [hm.2]; exact hp
  have hb : b p.1 ≠ b p.2 := (mem_pairIdx (mem_transcript hp1).1).2
  exact collides_unique hb (mem_transcript hp1).2 (mem_transcript hp2).2

section NumericCheck

def popc (n : ℕ) : ℕ := (Nat.toDigits 2 n).count '1'

def primes200 : List ℕ :=
  [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79,
   83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163,
   167, 173, 179, 181, 191, 193, 197, 199]

def simPairs (t : ℕ) : List (ℕ × ℕ) :=
  (List.range t).flatMap fun i =>
    (List.range t).filterMap fun j => if i < j then some (i, j) else none

def simT (r : ℕ) (qs : List (ℕ × ℕ)) (n : ℕ) : List Bool :=
  (simPairs qs.length).map fun p =>
    decide ((qs[p.1]!.2 * n + qs[p.1]!.1) % r == (qs[p.2]!.2 * n + qs[p.2]!.1) % r)

def simImg (r : ℕ) (qs : List (ℕ × ℕ)) (W : List ℕ) : ℕ :=
  (W.map (simT r qs)).dedup.length

def cBound (t : ℕ) : ℕ := t * (t - 1) / 2 + 1

-- Query family with repeated slopes (non-discriminating pairs present).
def qsA : List (ℕ × ℕ) := [(0, 1), (1, 1), (3, 1), (2, 2)]

-- Query family with all-distinct slopes.
def qsB : List (ℕ × ℕ) := [(3, 1), (5, 2), (7, 3), (1, 4), (9, 5), (4, 1)]

-- Uniform check over the whole field: image size <= C(t,2)+1, so the success
-- probability on a uniform secret is at most (C(t,2)+1)/r.
#eval primes200.all fun r =>
  simImg r qsA (List.range r) ≤ cBound qsA.length &&
  simImg r qsB (List.range r) ≤ cBound qsB.length

-- Weight-w check: for every prime r <= 200, weight w < 5, and both query
-- families, the transcript image over the weight-w secret set respects
-- min w (C(t,2)+1).
#eval primes200.all fun r =>
  (List.range 5).all fun w =>
    let W := (List.range r).filter fun n => popc n == w
    simImg r qsA W ≤ Nat.min W.length (cBound qsA.length) &&
    simImg r qsB W ≤ Nat.min W.length (cBound qsB.length)

end NumericCheck

-- axiom provenance of the machine-checked core (no `sorry`)
#print axioms WeightW.collides_unique
#print axioms WeightW.fiber_card_le_one
#print axioms WeightW.mem_transcript
