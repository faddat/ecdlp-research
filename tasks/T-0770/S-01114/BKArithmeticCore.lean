import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.Interval
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Nat.GCD.BigOperators
import Mathlib.Tactic

/-!
# Arithmetic Core of the Balasubramanian-Koblitz Counting Bound (`T-0770`)

This file proves the arithmetic core of the Balasubramanian-Koblitz (BK) counting bound
over `ℕ`, completely independent of embedding-degree bookkeeping:

1. `two_mul_sum_Icc` and `sum_Icc_identity`:
   `∑ k ∈ Icc 1 B, k = B * (B + 1) / 2`.
2. `prod_pow_identity` and `prod_pow_closed_form`:
   `∏ k ∈ Icc 1 B, p ^ k = p ^ (∑ k ∈ Icc 1 B, k) = p ^ (B * (B + 1) / 2)`.
3. `bk_prod_bound_sum`, `bk_prod_bound`, and `bk_prod_strict_bound`:
   for all `p ≥ 1` and `B ≥ 0`,
   `∏ k ∈ Icc 1 B, (p ^ k - 1) ≤ p ^ (B * (B + 1) / 2)`,
   with strict inequality whenever `p ≥ 2` and `B ≥ 1`.
4. `bk_prod_pos`, `bk_prod_monotone_B`, `bk_prime_prod_le`, and `bk_prime_card_pow_bound`:
   positivity of the BK product for `p ≥ 2`, monotonicity in `B`, and the immediate
   prime-divisor counting corollary `Rmin ^ S.card ≤ p ^ (B * (B + 1) / 2)`.

All proofs use standard Lean 4 / Mathlib axioms only (`propext`, `Classical.choice`,
`Quot.sound`), with zero `sorry`, zero `axiom`, and zero `native_decide`.
-/

namespace BKArithmeticCore

private lemma Icc_one_zero_eq_empty : Finset.Icc (1 : ℕ) 0 = ∅ := by
  decide

/-- Doubled triangular sum identity over `Finset.Icc 1 B`. -/
theorem two_mul_sum_Icc (B : ℕ) :
    2 * (Finset.Icc 1 B).sum (fun k => k) = B * (B + 1) := by
  induction B with
  | zero =>
    simp [Icc_one_zero_eq_empty]
  | succ n ih =>
    rw [Finset.sum_Icc_succ_top (by omega : 1 ≤ n + 1)]
    linarith

/-- Triangular sum identity: `∑_{k=1}^{B} k = B * (B + 1) / 2`. -/
theorem sum_Icc_identity (B : ℕ) :
    (Finset.Icc 1 B).sum (fun k => k) = B * (B + 1) / 2 := by
  have h := two_mul_sum_Icc B
  omega

/-- Parity witness: `B * (B + 1)` is always even. -/
theorem two_dvd_mul_succ (B : ℕ) : 2 ∣ B * (B + 1) := by
  refine ⟨(Finset.Icc 1 B).sum (fun k => k), ?_⟩
  exact (two_mul_sum_Icc B).symm

/-- Product-of-powers identity over `1..B`:
`∏_{k=1}^{B} p^k = p^(∑_{k=1}^{B} k)`. -/
theorem prod_pow_identity (p B : ℕ) :
    (Finset.Icc 1 B).prod (fun k => p ^ k) =
      p ^ ((Finset.Icc 1 B).sum (fun k => k)) := by
  induction B with
  | zero =>
    simp [Icc_one_zero_eq_empty]
  | succ n ih =>
    have hprod := Finset.prod_Icc_succ_top (by omega : 1 ≤ n + 1) (fun k => p ^ k)
    have hsum := Finset.sum_Icc_succ_top (by omega : 1 ≤ n + 1) (fun k => k)
    rw [hprod, hsum, ih, pow_add]
    ring

/-- Closed-form product of powers: `∏_{k=1}^{B} p^k = p^(B * (B + 1) / 2)`. -/
theorem prod_pow_closed_form (p B : ℕ) :
    (Finset.Icc 1 B).prod (fun k => p ^ k) = p ^ (B * (B + 1) / 2) := by
  rw [prod_pow_identity, sum_Icc_identity]

/-- Sum-exponent form of the Balasubramanian-Koblitz product bound. -/
theorem bk_prod_bound_sum (p B : ℕ) :
    (Finset.Icc 1 B).prod (fun k => p ^ k - 1) ≤
      p ^ ((Finset.Icc 1 B).sum (fun k => k)) := by
  calc
    (Finset.Icc 1 B).prod (fun k => p ^ k - 1)
        ≤ (Finset.Icc 1 B).prod (fun k => p ^ k) :=
          Finset.prod_le_prod' (fun k _ => Nat.sub_le (p ^ k) 1)
    _ = p ^ ((Finset.Icc 1 B).sum (fun k => k)) :=
          prod_pow_identity p B

/-- Unconditional closed-form Balasubramanian-Koblitz product bound for all `p, B : ℕ`. -/
theorem bk_prod_bound_unconditional (p B : ℕ) :
    (Finset.Icc 1 B).prod (fun k => p ^ k - 1) ≤ p ^ (B * (B + 1) / 2) := by
  simpa [sum_Icc_identity] using bk_prod_bound_sum p B

/-- Main Balasubramanian-Koblitz product bound for `p ≥ 1` and `B ≥ 0`:
`∏_{k=1}^{B} (p^k - 1) ≤ p^(B * (B + 1) / 2)`. -/
theorem bk_prod_bound (p B : ℕ) (_hp : 1 ≤ p) :
    (Finset.Icc 1 B).prod (fun k => p ^ k - 1) ≤ p ^ (B * (B + 1) / 2) :=
  bk_prod_bound_unconditional p B

/-- For `p ≥ 2`, every factor `p^k - 1` (`k ≥ 1`) is positive, so the BK product is positive. -/
theorem bk_prod_pos {p B : ℕ} (hp : 2 ≤ p) :
    0 < (Finset.Icc 1 B).prod (fun k => p ^ k - 1) := by
  refine Finset.prod_pos (fun k hk => ?_)
  have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
  have hpow : 2 ≤ p ^ k := by
    calc
      2 ≤ p := hp
      _ = p ^ 1 := (pow_one p).symm
      _ ≤ p ^ k := Nat.pow_le_pow_right (by omega) hk1
  omega

/-- Strict Balasubramanian-Koblitz product bound whenever `p ≥ 2` and `B ≥ 1`:
`∏_{k=1}^{B} (p^k - 1) < p^(B * (B + 1) / 2)`. -/
theorem bk_prod_strict_bound {p B : ℕ} (hp : 2 ≤ p) (hB : 1 ≤ B) :
    (Finset.Icc 1 B).prod (fun k => p ^ k - 1) < p ^ (B * (B + 1) / 2) := by
  have h1mem : (1 : ℕ) ∈ Finset.Icc 1 B := Finset.mem_Icc.mpr ⟨le_rfl, hB⟩
  have herase_le :
      ((Finset.Icc 1 B).erase 1).prod (fun k => p ^ k - 1) ≤
        ((Finset.Icc 1 B).erase 1).prod (fun k => p ^ k) :=
    Finset.prod_le_prod' (fun k _ => Nat.sub_le (p ^ k) 1)
  have herase_pos : 0 < ((Finset.Icc 1 B).erase 1).prod (fun k => p ^ k) :=
    Finset.prod_pos (fun k _ => Nat.pow_pos (by omega : 0 < p))
  have hfirst_lt : p ^ 1 - 1 < p ^ 1 := by
    simp only [pow_one]
    omega
  calc
    (Finset.Icc 1 B).prod (fun k => p ^ k - 1)
        = (p ^ 1 - 1) * ((Finset.Icc 1 B).erase 1).prod (fun k => p ^ k - 1) :=
          (Finset.mul_prod_erase (Finset.Icc 1 B) (fun k => p ^ k - 1) h1mem).symm
    _ ≤ (p ^ 1 - 1) * ((Finset.Icc 1 B).erase 1).prod (fun k => p ^ k) :=
          Nat.mul_le_mul_left (p ^ 1 - 1) herase_le
    _ < p ^ 1 * ((Finset.Icc 1 B).erase 1).prod (fun k => p ^ k) :=
          Nat.mul_lt_mul_of_pos_right hfirst_lt herase_pos
    _ = (Finset.Icc 1 B).prod (fun k => p ^ k) :=
          Finset.mul_prod_erase (Finset.Icc 1 B) (fun k => p ^ k) h1mem
    _ = p ^ (B * (B + 1) / 2) :=
          prod_pow_closed_form p B

/-- Monotonicity of the BK product in the bound `B` for `p ≥ 2`. -/
theorem bk_prod_mono_B {p B₁ B₂ : ℕ} (hp : 2 ≤ p) (hB : B₁ ≤ B₂) :
    (Finset.Icc 1 B₁).prod (fun k => p ^ k - 1) ≤
      (Finset.Icc 1 B₂).prod (fun k => p ^ k - 1) := by
  have hsub : Finset.Icc 1 B₁ ⊆ Finset.Icc 1 B₂ := by
    intro k hk
    rcases Finset.mem_Icc.mp hk with ⟨h1, h2⟩
    exact Finset.mem_Icc.mpr ⟨h1, le_trans h2 hB⟩
  have hsplit := Finset.prod_sdiff hsub (f := fun k => p ^ k - 1)
  have hge1 : 1 ≤ (Finset.Icc 1 B₂ \ Finset.Icc 1 B₁).prod (fun k => p ^ k - 1) := by
    refine Nat.succ_le_of_lt (Finset.prod_pos (fun k hk => ?_))
    have hk1 : 1 ≤ k := (Finset.mem_Icc.mp (Finset.mem_sdiff.mp hk).1).1
    have hpow : 2 ≤ p ^ k := by
      calc
        2 ≤ p := hp
        _ = p ^ 1 := (pow_one p).symm
        _ ≤ p ^ k := Nat.pow_le_pow_right (by omega) hk1
    omega
  calc
    (Finset.Icc 1 B₁).prod (fun k => p ^ k - 1)
        = 1 * (Finset.Icc 1 B₁).prod (fun k => p ^ k - 1) := (one_mul _).symm
    _ ≤ (Finset.Icc 1 B₂ \ Finset.Icc 1 B₁).prod (fun k => p ^ k - 1) *
          (Finset.Icc 1 B₁).prod (fun k => p ^ k - 1) :=
          Nat.mul_le_mul_right _ hge1
    _ = (Finset.Icc 1 B₂).prod (fun k => p ^ k - 1) := hsplit

/-- Any finite set `S` of distinct primes each dividing `M` satisfies `∏ r ∈ S, r ∣ M`. -/
theorem prod_primes_dvd_of_forall_dvd {S : Finset ℕ} {M : ℕ}
    (hprime : ∀ r ∈ S, Nat.Prime r)
    (hdvd : ∀ r ∈ S, r ∣ M) :
    S.prod (fun r => r) ∣ M := by
  classical
  induction S using Finset.induction_on with
  | empty =>
    simp
  | @insert r s hr ih =>
    rw [Finset.prod_insert hr]
    have hr_prime : Nat.Prime r := hprime r (Finset.mem_insert_self r s)
    have hr_dvd : r ∣ M := hdvd r (Finset.mem_insert_self r s)
    have hs_dvd : s.prod (fun q => q) ∣ M :=
      ih (fun q hq => hprime q (Finset.mem_insert_of_mem hq))
         (fun q hq => hdvd q (Finset.mem_insert_of_mem hq))
    have hcop : Nat.Coprime r (s.prod (fun q => q)) := by
      refine Nat.Coprime.prod_right (fun q hq => ?_)
      have hq_prime : Nat.Prime q := hprime q (Finset.mem_insert_of_mem hq)
      have hne : r ≠ q := fun heq => hr (heq ▸ hq)
      exact (Nat.coprime_primes hr_prime hq_prime).mpr hne
    exact hcop.mul_dvd_of_dvd_of_dvd hr_dvd hs_dvd

/-- Direct BK prime-product corollary: the product of all distinct primes `r ∈ S`
dividing `∏_{k=1}^{B} (p^k - 1)` is at most `p^(B * (B + 1) / 2)`. -/
theorem bk_prime_prod_le {p B : ℕ} (hp : 2 ≤ p) {S : Finset ℕ}
    (hprime : ∀ r ∈ S, Nat.Prime r)
    (hdvd : ∀ r ∈ S, r ∣ (Finset.Icc 1 B).prod (fun k => p ^ k - 1)) :
    S.prod (fun r => r) ≤ p ^ (B * (B + 1) / 2) := by
  have hprod_dvd : S.prod (fun r => r) ∣ (Finset.Icc 1 B).prod (fun k => p ^ k - 1) :=
    prod_primes_dvd_of_forall_dvd hprime hdvd
  have hprod_le : S.prod (fun r => r) ≤ (Finset.Icc 1 B).prod (fun k => p ^ k - 1) :=
    Nat.le_of_dvd (bk_prod_pos hp) hprod_dvd
  exact le_trans hprod_le (bk_prod_bound p B (by omega))

/-- Cardinality power corollary: if every prime `r ∈ S` satisfies `Rmin ≤ r` and divides
`∏_{k=1}^{B} (p^k - 1)` (for `p ≥ 2`), then `Rmin ^ S.card ≤ p^(B * (B + 1) / 2)`. -/
theorem bk_prime_card_pow_bound {p B Rmin : ℕ} (hp : 2 ≤ p) {S : Finset ℕ}
    (hprime : ∀ r ∈ S, Nat.Prime r)
    (hmin : ∀ r ∈ S, Rmin ≤ r)
    (hdvd : ∀ r ∈ S, r ∣ (Finset.Icc 1 B).prod (fun k => p ^ k - 1)) :
    Rmin ^ S.card ≤ p ^ (B * (B + 1) / 2) := by
  calc
    Rmin ^ S.card = S.prod (fun _ => Rmin) := by
      rw [Finset.prod_const]
    _ ≤ S.prod (fun r => r) :=
      Finset.prod_le_prod' (fun r hr => hmin r hr)
    _ ≤ p ^ (B * (B + 1) / 2) :=
      bk_prime_prod_le hp hprime hdvd

end BKArithmeticCore
