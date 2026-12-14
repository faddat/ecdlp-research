import Mathlib

/-!
# T-0817: the explicit Balasubramanian-Koblitz cardinality bounds

From the counting bound of S-01133, for a set `S` of primes `r >= R` each dividing some
`p^(k+1) - 1` with `k < B`:

* `R ^ S.card <= p ^ (∑_{k<B} (k+1))`;
* if `p <= R^2` then `S.card <= B*(B+1)`;
* if `p <= R` then `S.card <= ∑_{k<B} (k+1)` (half the previous bound).
-/

namespace BKCard

open Finset

/-- Arithmetic: `2 * ∑_{k<B} (k+1) = B*(B+1)` (division-free form). -/
theorem two_mul_sum_succ (B : ℕ) :
    2 * ((Finset.range B).sum (fun k => k + 1)) = B * (B + 1) := by
  induction B with
  | zero => simp
  | succ n ih =>
      rw [Finset.sum_range_succ]
      nlinarith

/-- Product of distinct primes dividing `M` divides `M`. -/
theorem prod_primes_dvd {M : ℕ} {S : Finset ℕ} (hprime : ∀ r ∈ S, r.Prime)
    (hdvd : ∀ r ∈ S, r ∣ M) : S.prod id ∣ M := by
  induction S using Finset.induction_on with
  | empty => simp
  | insert r S hr ih =>
      rw [Finset.prod_insert hr]
      have hrprime : r.Prime := hprime r (Finset.mem_insert_self r S)
      have hSprime : ∀ s ∈ S, s.Prime := fun s hs => hprime s (Finset.mem_insert_of_mem hs)
      have hSdvd : ∀ s ∈ S, s ∣ M := fun s hs => hdvd s (Finset.mem_insert_of_mem hs)
      have ihS : S.prod id ∣ M := ih hSprime hSdvd
      have hcop : Nat.Coprime r (S.prod id) := by
        apply Nat.Coprime.prod_right
        intro s hs
        exact (Nat.coprime_primes hrprime (hSprime s hs)).mpr
          (fun h => hr (by rw [h]; exact hs))
      exact Nat.Coprime.mul_dvd_of_dvd_of_dvd hcop (hdvd r (Finset.mem_insert_self r S)) ihS

/-- The product of powers. -/
theorem prod_pow_identity (p B : ℕ) :
    ((Finset.range B).prod (fun k => p ^ (k + 1)))
      = p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  induction B with
  | zero => simp
  | succ n ih =>
      rw [Finset.prod_range_succ, Finset.sum_range_succ, ih, ← pow_add]

/-- Arithmetic bound: `∏(p^(k+1) - 1) ≤ p^(∑(k+1))`. -/
theorem bk_prod_bound (p B : ℕ) (hp : 1 ≤ p) :
    ((Finset.range B).prod (fun k => p ^ (k + 1) - 1))
      ≤ p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  have hle : ∀ k ∈ Finset.range B, p ^ (k + 1) - 1 ≤ p ^ (k + 1) := by
    intro k _
    exact Nat.sub_le _ _
  have hmono : ((Finset.range B).prod (fun k => p ^ (k + 1) - 1))
      ≤ (Finset.range B).prod (fun k => p ^ (k + 1)) :=
    Finset.prod_le_prod' hle
  rw [prod_pow_identity p B] at hmono
  exact hmono

/-- Counting bound: primes dividing the product have their product bounded. -/
theorem bk_counting_bound (p B : ℕ) (hp : 2 ≤ p) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime)
    (hdvd : ∀ r ∈ S, r ∣ (Finset.range B).prod (fun k => p ^ (k + 1) - 1)) :
    S.prod id ≤ p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  have hd : S.prod id ∣ (Finset.range B).prod (fun k => p ^ (k + 1) - 1) :=
    prod_primes_dvd hprime hdvd
  have hpos : 0 < (Finset.range B).prod (fun k => p ^ (k + 1) - 1) := by
    apply Finset.prod_pos
    intro k _
    have h2 : 1 < p ^ (k + 1) := Nat.one_lt_pow (by omega : k + 1 ≠ 0) (by omega : 1 < p)
    omega
  have hle : S.prod id ≤ (Finset.range B).prod (fun k => p ^ (k + 1) - 1) :=
    Nat.le_of_dvd hpos hd
  exact le_trans hle (bk_prod_bound p B (by omega))

/-- **Main cardinality bound**: `R ^ |S| <= p^(∑_{k<B} (k+1))`. -/
theorem bk_card_bound (p B R : ℕ) (hp : 2 ≤ p) (hR : 2 ≤ R) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime) (hRmin : ∀ r ∈ S, R ≤ r)
    (hdvd : ∀ r ∈ S, ∃ k < B, r ∣ p ^ (k + 1) - 1) :
    R ^ S.card ≤ p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  have hdvd' : ∀ r ∈ S, r ∣ (Finset.range B).prod (fun k => p ^ (k + 1) - 1) := by
    intro r hr
    obtain ⟨k, hk, hkr⟩ := hdvd r hr
    exact dvd_trans hkr (Finset.dvd_prod_of_mem _ (Finset.mem_range.mpr hk))
  have hbound := bk_counting_bound p B hp S hprime hdvd'
  have hlow : R ^ S.card ≤ S.prod id := by
    have h := Finset.pow_card_le_prod S id R (fun r hr => hRmin r hr)
    simpa using h
  exact le_trans hlow hbound


/-- **Cardinality bound when `p <= R^2`**: `|S| <= B*(B+1)`. -/
theorem bk_card_bound_sq (p B R : ℕ) (hp : 2 ≤ p) (hR : 2 ≤ R) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime) (hRmin : ∀ r ∈ S, R ≤ r)
    (hdvd : ∀ r ∈ S, ∃ k < B, r ∣ p ^ (k + 1) - 1) (hpR : p ≤ R ^ 2) :
    S.card ≤ B * (B + 1) := by
  have h1 := bk_card_bound p B R hp hR S hprime hRmin hdvd
  have h2 : p ^ ((Finset.range B).sum (fun k => k + 1))
      ≤ (R ^ 2) ^ ((Finset.range B).sum (fun k => k + 1)) :=
    Nat.pow_le_pow_left hpR _
  have h3 : R ^ S.card ≤ R ^ (B * (B + 1)) := by
    calc R ^ S.card
        ≤ p ^ ((Finset.range B).sum (fun k => k + 1)) := h1
      _ ≤ (R ^ 2) ^ ((Finset.range B).sum (fun k => k + 1)) := h2
      _ = R ^ (2 * ((Finset.range B).sum (fun k => k + 1))) := by rw [pow_mul]
      _ = R ^ (B * (B + 1)) := by rw [two_mul_sum_succ]
  exact (Nat.pow_le_pow_iff_right (by omega : 1 < R)).mp h3

/-- **Cardinality bound when `p <= R`**: `|S| <= B*(B+1)/2`, i.e. half the Hasse-interval bound. -/
theorem bk_card_bound_lin (p B R : ℕ) (hp : 2 ≤ p) (hR : 2 ≤ R) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime) (hRmin : ∀ r ∈ S, R ≤ r)
    (hdvd : ∀ r ∈ S, ∃ k < B, r ∣ p ^ (k + 1) - 1) (hpR : p ≤ R) :
    S.card ≤ B * (B + 1) / 2 := by
  have h1 := bk_card_bound p B R hp hR S hprime hRmin hdvd
  have h2 : p ^ ((Finset.range B).sum (fun k => k + 1))
      ≤ R ^ ((Finset.range B).sum (fun k => k + 1)) :=
    Nat.pow_le_pow_left hpR _
  have h3 : R ^ S.card ≤ R ^ ((Finset.range B).sum (fun k => k + 1)) := le_trans h1 h2
  have h4 : S.card ≤ (Finset.range B).sum (fun k => k + 1) :=
    (Nat.pow_le_pow_iff_right (by omega : 1 < R)).mp h3
  have h5 : 2 * S.card ≤ B * (B + 1) := by
    have := two_mul_sum_succ B
    omega
  omega

end BKCard
