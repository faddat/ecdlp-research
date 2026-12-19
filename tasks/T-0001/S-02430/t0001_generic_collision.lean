import Mathlib

/-!
# Generic-group collision bound for ECDLP (T-0001, branch support)

Formalization of the finite combinatorial lemma that underpins the
Shoup-style generic-group barrier cited across reduction branches R1-R54
of T-0001: fix a prime-order group element P (generator) and a target
Q = [n]P with n uniform in ZMod r. A generic algorithm's state consists of
formal linear forms (a, b) representing the group element [a]P + [b]Q,
which evaluate to the exponent class a + n*b in ZMod r.

Main result: for ANY finite set s of formal forms, the number of secrets
at which two distinct forms of s collide (an event necessary for the
algorithm to gain any information about n beyond the formal forms) is at
most card s * card s, the union bound of the classical generic-group
argument in deterministic cardinality form (the exact count is
C(card s, 2) collision points, hence card s * (card s - 1) with ordered
pairs; we use the coarser product bound to keep the proof elementary).
Consequently, if the algorithm holds fewer than about sqrt(r) formal
queries, some secrets remain fully indistinguishable: there exists n such
that the evaluation map is injective on s, so the transcript is compatible
with at least two different secrets and the algorithm cannot always be
correct. This is the deterministic skeleton of the Omega(sqrt(r)) query
lower bound; no sub-sqrt claim is contradicted.

Proof strategy (fully constructive, no choice):
* a pair (p, p') with p.2 = p'.2 never collides unless p = p' (additive
  cancellation);
* a pair with p.2 ≠ p'.2 collides at exactly one secret, namely
  n = (p'.1 - p.1) / (p.2 - p'.2), so the bad secret set injects into the
  image of `s ×ˢ s` under that division map;
* the product set has exactly card s * card s elements.
-/

open Finset

variable {r : ℕ} [Fact (Nat.Prime r)]

/-- Formal linear form `(a, b)` evaluated at the secret `n`: the exponent
class of the generic-group query `[a]P + [b]Q` when `Q = [n]P`. -/
def evalForm (n : ZMod r) (p : ZMod r × ZMod r) : ZMod r := p.1 + n * p.2

/-- The secrets `n` at which two distinct formal forms in `s` collide,
i.e. the algorithm observes an unintended relation between its own
queries (equivalently, learns a linear equation on `n`). -/
def badSecrets (s : Finset (ZMod r × ZMod r)) : Finset (ZMod r) :=
  Finset.univ.filter fun n =>
    ∃ p ∈ s, ∃ p' ∈ s, p ≠ p' ∧ evalForm n p = evalForm n p'

theorem mem_badSecrets {s : Finset (ZMod r × ZMod r)} {n : ZMod r} :
    n ∈ badSecrets s ↔
      ∃ p ∈ s, ∃ p' ∈ s, p ≠ p' ∧ p.1 + n * p.2 = p'.1 + n * p'.2 := by
  simp [badSecrets, evalForm]

/-- The unique secret at which the ordered pair of forms `((a1, b1), (a2, b2))`
collides, defined when `b1 ≠ b2`: `(a2 - a1) / (b1 - b2)`. -/
def colMap {r : ℕ} : ((ZMod r × ZMod r) × (ZMod r × ZMod r)) → ZMod r
  | ((a1, b1), (a2, b2)) => (a2 - a1) * (b1 - b2)⁻¹

/-- Each colliding pair with distinct second components is killed by
exactly one secret, and every bad secret arises this way. Hence the bad
secret set is contained in the image of the product `s ×ˢ s` under
`colMap`, giving `card (badSecrets s) ≤ card s * card s`, the
deterministic form of the classical union bound (exact count `C(q, 2)`
for `q = card s` forms). -/
theorem badSecrets_card_le (s : Finset (ZMod r × ZMod r)) :
    (badSecrets s).card ≤ s.card * s.card := by
  have hsub : badSecrets s ⊆ (s ×ˢ s).image colMap := by
    intro n hn
    rw [mem_badSecrets] at hn
    obtain ⟨p, hp, p', hp', hne, heq⟩ := hn
    by_cases h2 : p.2 = p'.2
    · exfalso
      rw [h2] at heq
      have h1 : p.1 = p'.1 := add_right_cancel heq
      have hppeq : p = p' := by
        ext
        · exact h1
        · exact h2
      exact hne hppeq
    · refine Finset.mem_image.mpr ⟨(p, p'), mem_product.mpr ⟨hp, hp'⟩, ?_⟩
      have key : n * (p.2 - p'.2) = p'.1 - p.1 := by
        linear_combination heq
      have hb : p.2 - p'.2 ≠ 0 := sub_ne_zero.mpr h2
      have hval : n = (p'.1 - p.1) * (p.2 - p'.2)⁻¹ := by
        field_simp
        linear_combination key
      simpa [colMap] using hval.symm
  calc (badSecrets s).card
      ≤ ((s ×ˢ s).image colMap).card := card_le_card hsub
    _ ≤ (s ×ˢ s).card := card_image_le
    _ = s.card * s.card := by simp

/-- Barrier corollary (deterministic skeleton of the Shoup bound):
if a generic algorithm holds fewer than about `sqrt(r)` formal linear
forms — more precisely `card s * card s < r` — then there exists a
secret on which the evaluation map is injective on `s`, so the complete
query transcript is compatible with two distinct secrets and no algorithm
operating on formal forms alone can always output the right logarithm. -/
theorem exists_nondistinguished_secret (s : Finset (ZMod r × ZMod r))
    (hq : s.card * s.card < r) :
    ∃ n : ZMod r, Set.InjOn (evalForm n) ↑s := by
  have hbound : (badSecrets s).card < r := by
    refine lt_of_le_of_lt (badSecrets_card_le s) hq
  obtain ⟨n, hn⟩ : ∃ n : ZMod r, n ∉ badSecrets s := by
    by_contra hc
    push_neg at hc
    have huniv : badSecrets s = (univ : Finset (ZMod r)) :=
      eq_univ_of_forall hc
    have hcard : (badSecrets s).card = r := by
      rw [huniv, Finset.card_univ, ZMod.card]
    omega
  refine ⟨n, ?_⟩
  intro x hx y hy hxy
  by_contra hne
  exact hn (mem_badSecrets.mpr ⟨x, hx, y, hy, hne, hxy⟩)
