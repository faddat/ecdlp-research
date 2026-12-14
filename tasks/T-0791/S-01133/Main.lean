import Mathlib

/-!
# T-0791: the Balasubramanian–Koblitz prime-counting assembly

* `prod_primes_dvd`: a product of distinct primes, each dividing `M`, divides `M`.
* `bk_counting_dvd`: the same for primes dividing `∏_{k<B} (p^(k+1) - 1)`.
* `bk_counting_bound`: that product is at most `p^(∑_{k<B} (k+1))`.
* plus the two arithmetic theorems of S-01113 (`prod_pow_identity`, `bk_prod_bound`).
-/

namespace BK

open Finset

/-- **Product of distinct primes.** If every element of `S` is prime and divides `M`,
then `∏ S` divides `M`. -/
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

/-- **Product of powers (range form).** `∏_{k<B} p^(k+1) = p^(∑_{k<B} (k+1))`. -/
theorem prod_pow_identity (p B : ℕ) :
    ((Finset.range B).prod (fun k => p ^ (k + 1)))
      = p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  induction B with
  | zero => simp
  | succ n ih =>
      rw [Finset.prod_range_succ, Finset.sum_range_succ, ih, ← pow_add]

/-- **Arithmetic bound.** `∏_{k<B} (p^(k+1) - 1) ≤ p^(∑_{k<B} (k+1))`. -/
theorem bk_prod_bound (p B : ℕ) (hp : 2 ≤ p) :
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

/-- **Counting divisibility.** If `S` is a set of primes each dividing
`∏_{k<B} (p^(k+1) - 1)`, then `∏ S` divides that product. -/
theorem bk_counting_dvd (p B : ℕ) (S : Finset ℕ) (hprime : ∀ r ∈ S, r.Prime)
    (hdvd : ∀ r ∈ S, r ∣ (Finset.range B).prod (fun k => p ^ (k + 1) - 1)) :
    S.prod id ∣ (Finset.range B).prod (fun k => p ^ (k + 1) - 1) :=
  prod_primes_dvd hprime hdvd

/-- **Balasubramanian–Koblitz counting bound.** The product of a set of primes, each
dividing `∏_{k<B} (p^(k+1) - 1)`, is at most `p^(∑_{k<B} (k+1))`. -/
theorem bk_counting_bound (p B : ℕ) (hp : 2 ≤ p) (S : Finset ℕ)
    (hprime : ∀ r ∈ S, r.Prime)
    (hdvd : ∀ r ∈ S, r ∣ (Finset.range B).prod (fun k => p ^ (k + 1) - 1)) :
    S.prod id ≤ p ^ ((Finset.range B).sum (fun k => k + 1)) := by
  have hd := bk_counting_dvd p B S hprime hdvd
  have hpos : 0 < (Finset.range B).prod (fun k => p ^ (k + 1) - 1) := by
    apply Finset.prod_pos
    intro k _
    have h2 : 1 < p ^ (k + 1) := Nat.one_lt_pow (by omega : k + 1 ≠ 0) (by omega : 1 < p)
    omega
  have hle := Nat.le_of_dvd hpos hd
  exact le_trans hle (bk_prod_bound p B hp)

end BK
