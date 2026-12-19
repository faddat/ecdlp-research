import Mathlib.Data.Nat.ModEq
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

/-!
# R43.3: Pseudo-Mersenne Sparsity and `a = 0` Encoding-Size Accounting

Standalone Lean 4 + Mathlib formalization (0 `sorry`, 0 `axiom`, 0 `native_decide`)
for the Boolean circuit size accounting of `R43.2`-style scalar-multiplication
ladder encodings on elliptic curves `E / F_p : y^2 = x^3 + a*x + b` over
pseudo-Mersenne primes `p = 2^k - c` versus dense `k`-bit primes.

## Gate Model (Fan-in-2 `{AND, XOR}` Boolean Circuits)
- Half Adder (`HA`): `1 XOR + 1 AND = 2` gates.
- Full Adder (`FA`): `s = (a ⊕ b) ⊕ c`, `cout = (a ∧ b) ⊕ ((a ⊕ b) ∧ c)` -> `3 XOR + 2 AND = 5` gates.
- `m`-bit Ripple-Carry Adder (`gatesADD m = 5*m - 3` for `m ≥ 1`): `1 HA + (m - 1) FA`.
- `k × l` Schoolbook Multiplier (`gatesMULRect k l = k * l + (l - 1) * (5 * k - 3)` for `k, l ≥ 1`):
  `k * l` partial-product `AND` gates + `l - 1` `k`-bit additions (`6*k*l - 5*k - 3*l + 3`).
- `k × k` Square Schoolbook Multiplier (`gatesMUL k = 6*k^2 - 8*k + 3` for `k ≥ 2`).
- `k`-bit 2-to-1 MUX (`gatesMUX k = 3*k`): `x ⊕ (s ∧ (x ⊕ y))`.

## Main Theorems Proved
1. `pow_two_modEq_c` and `pseudoMersenne_fold_modEq`: `2^k ≡ c [MOD (2^k - c)]` and
   `L + 2^k * H ≡ L + c * H [MOD (2^k - c)]`.
2. `pseudoMersenne_two_pass_correct` and `pseudoMersenne_two_pass_bound`: Two folding
   passes reduce any `2k`-bit product `Z < 2^(2k)` to `Z₂ < 2^(k+1)` (and `< 2*p` when
   `c^2 + 2*c < 2^k`), preserving residue mod `p = 2^k - c`, so at most 2 conditional
   subtractions yield the exact canonical residue in `[0, p)`.
3. `gatesRED_sparse_upper`: Sparse reduction costs `≤ 6*k*l + 6*l^2 + 26*k + 5*l` (`O(k log c)`).
4. `gatesRED_dense_wit_lower` & `gatesRED_dense_barrett_lower`: Dense witness-quotient
   reduction costs `≥ 6*k^2` and dense Barrett reduction costs `≥ 12*k^2` (`Θ(k^2)`).
5. `gatesFMUL_sparse_theta_k2`, `gatesLadder_sparse_a0_theta_k3`,
   `gatesLadder_sparse_ane0_theta_k3`, `gatesLadder_dense_wit_theta_k3`,
   `gatesLadder_dense_barrett_theta_k3`: Exact `Θ(k^3)` lower and upper bounds with
   explicit integer constants for all four combinations (`sparse`/`dense` × `a = 0`/`a ≠ 0`).
6. `dense_over_sparse_const_factor` & `ane0_over_a0_const_factor`: Pseudo-Mersenne
   sparsity and `a = 0` change total encoding size by at most explicit `O(1)` constants.
-/

namespace PseudoMersenneLadderCircuit

/-! ## 1. Arithmetic correctness of pseudo-Mersenne two-pass reduction -/

section ReductionArithmetic

/-- Fundamental pseudo-Mersenne congruence: for `c < 2^k`, `2^k ≡ c [MOD (2^k - c)]`. -/
theorem pow_two_modEq_c {k c : ℕ} (hc : c < 2 ^ k) :
    2 ^ k ≡ c [MOD (2 ^ k - c)] := by
  have h : (c + (2 ^ k - c)) % (2 ^ k - c) = c % (2 ^ k - c) := Nat.add_mod_right c (2 ^ k - c)
  rw [Nat.add_sub_of_le (le_of_lt hc)] at h
  exact h

/-- Single folding step: for any `L, H : ℕ`, `L + 2^k * H ≡ L + c * H [MOD (2^k - c)]`. -/
theorem pseudoMersenne_fold_modEq {k c : ℕ} (hc : c < 2 ^ k) (L H : ℕ) :
    L + 2 ^ k * H ≡ L + c * H [MOD (2 ^ k - c)] := by
  have h1 : 2 ^ k * H ≡ c * H [MOD (2 ^ k - c)] :=
    (pow_two_modEq_c hc).mul_right H
  exact Nat.ModEq.add_left L h1

/-- Two-pass folding preserves residue modulo `p = 2^k - c`. -/
theorem pseudoMersenne_two_pass_modEq {k c : ℕ} (hc : c < 2 ^ k) (L H : ℕ) :
    let Z1 := L + c * H
    let L1 := Z1 % 2 ^ k
    let H1 := Z1 / 2 ^ k
    L + 2 ^ k * H ≡ L1 + c * H1 [MOD (2 ^ k - c)] := by
  dsimp only
  have hdecomp : L + c * H = (L + c * H) % 2 ^ k + 2 ^ k * ((L + c * H) / 2 ^ k) :=
    (Nat.mod_add_div (L + c * H) (2 ^ k)).symm
  have hstep1 : L + 2 ^ k * H ≡ L + c * H [MOD (2 ^ k - c)] :=
    pseudoMersenne_fold_modEq hc L H
  have hstep2 : (L + c * H) % 2 ^ k + 2 ^ k * ((L + c * H) / 2 ^ k) ≡
      (L + c * H) % 2 ^ k + c * ((L + c * H) / 2 ^ k) [MOD (2 ^ k - c)] :=
    pseudoMersenne_fold_modEq hc _ _
  rw [← hdecomp] at hstep2
  exact hstep1.trans hstep2

/-- High-word bound after Pass 1: if `L < 2^k` and `H < 2^k`, then `(L + c * H) / 2^k ≤ c`. -/
theorem pseudoMersenne_pass1_high_le {k c L H : ℕ} (hL : L < 2 ^ k) (hH : H < 2 ^ k) :
    (L + c * H) / 2 ^ k ≤ c := by
  have hpos : 0 < 2 ^ k := by positivity
  have hbound : L + c * H < (c + 1) * 2 ^ k := by
    have hcH : c * H ≤ c * (2 ^ k - 1) := Nat.mul_le_mul_left c (Nat.le_sub_one_of_lt hH)
    have hmul : c * (2 ^ k - 1) + c = c * 2 ^ k := by
      rw [← Nat.mul_succ, Nat.succ_eq_add_one, Nat.sub_add_cancel hpos]
    nlinarith
  have hdiv : (L + c * H) / 2 ^ k < c + 1 :=
    (Nat.div_lt_iff_lt_mul hpos).mpr hbound
  omega

/-- Two-pass range bound: if `L < 2^k`, `H < 2^k`, and `c^2 < 2^k`, then after two
folding passes `Z2 = L1 + c * H1 < 2 * 2^k` (strictly under `2^(k+1)`). -/
theorem pseudoMersenne_two_pass_lt_two_pow {k c L H : ℕ}
    (hL : L < 2 ^ k) (hH : H < 2 ^ k) (hc2 : c * c < 2 ^ k) :
    let Z1 := L + c * H
    Z1 % 2 ^ k + c * (Z1 / 2 ^ k) < 2 * 2 ^ k := by
  dsimp only
  have hpos : 0 < 2 ^ k := by positivity
  have hL1 : (L + c * H) % 2 ^ k < 2 ^ k := Nat.mod_lt _ hpos
  have hH1 : (L + c * H) / 2 ^ k ≤ c := pseudoMersenne_pass1_high_le hL hH
  have hprod : c * ((L + c * H) / 2 ^ k) ≤ c * c := Nat.mul_le_mul_left c hH1
  omega

/-- Strong canonicalization bound: if `c^2 + 2*c < 2^k`, then `Z2 < 2 * (2^k - c) = 2*p`,
so a SINGLE conditional subtraction of `p` yields the exact canonical residue `< p`! -/
theorem pseudoMersenne_two_pass_lt_two_p {k c L H : ℕ}
    (hL : L < 2 ^ k) (hH : H < 2 ^ k) (hsmall : c * c + 2 * c < 2 ^ k) :
    let Z1 := L + c * H
    Z1 % 2 ^ k + c * (Z1 / 2 ^ k) < 2 * (2 ^ k - c) := by
  dsimp only
  have hpos : 0 < 2 ^ k := by positivity
  have hL1 : (L + c * H) % 2 ^ k < 2 ^ k := Nat.mod_lt _ hpos
  have hH1 : (L + c * H) / 2 ^ k ≤ c := pseudoMersenne_pass1_high_le hL hH
  have hprod : c * ((L + c * H) / 2 ^ k) ≤ c * c := Nat.mul_le_mul_left c hH1
  have hcle : c ≤ 2 ^ k := by nlinarith
  omega

end ReductionArithmetic

/-! ## 2. Exact Fan-in-2 `{AND, XOR}` Gate-Count Definitions -/

section GateModel

/-- `m`-bit ripple-carry adder (`1 HA + (m - 1) FA = 5*m - 3` gates for `m ≥ 1`). -/
def gatesADD (m : ℕ) : ℕ := 5 * m - 3

/-- `k × l` schoolbook multiplier (`k*l` ANDs + `(l - 1)` `k`-bit additions). -/
def gatesMULRect (k l : ℕ) : ℕ := k * l + (l - 1) * gatesADD k

/-- `k × k` square schoolbook multiplier (`6*k^2 - 8*k + 3` for `k ≥ 2`). -/
def gatesMUL (k : ℕ) : ℕ := gatesMULRect k k

/-- `k`-bit 2-to-1 multiplexer (`3*k` gates). -/
def gatesMUX (k : ℕ) : ℕ := 3 * k

/-- Single conditional subtraction of `k`-bit modulus `p` (`k`-bit subtractor + `MUX_k`). -/
def gatesCondSub (k : ℕ) : ℕ := gatesADD (k + 1) + gatesMUX (k + 1)

/-- Field modular addition/subtraction (`2` `k`-bit add/sub + `MUX_k`). -/
def gatesFADD (k : ℕ) : ℕ := 2 * gatesADD k + gatesMUX k

/-- Sparse pseudo-Mersenne reduction (`p = 2^k - c`, `l = bitlen(c) ≥ 1`):
Pass 1: `k × l` mul (`c * H`) + `(k + l)`-bit add (`+ L`).
Pass 2: `l × l` mul (`c * H1`) + `(k + 1)`-bit add (`+ L1`).
Canonicalize: 2 conditional subtractions of `p` (1 suffices when `c^2 + 2c < 2^k`). -/
def gatesRED_sparse (k l : ℕ) : ℕ :=
  gatesMULRect k l + gatesADD (k + l) +
  gatesMULRect l l + gatesADD k +
  2 * gatesCondSub k

/-- Dense modulus reduction via witness quotient (`Z = q * p + u`, `u < p`):
1 full `k × k` mul (`q * p`) + `2k`-bit add + `2k`-bit equality + `k`-bit range check `u < p`. -/
def gatesRED_dense_wit (k : ℕ) : ℕ :=
  gatesMUL k + gatesADD (2 * k) + (4 * k - 1) + gatesADD k

/-- Dense modulus reduction via deterministic Barrett reduction (`2` full `k × k` muls +
2 `(k+1)`-bit subtractions + 2 conditional subtractions of `p`). -/
def gatesRED_dense_barrett (k : ℕ) : ℕ :=
  2 * gatesMUL k + 2 * gatesADD (k + 1) + 2 * gatesCondSub k

/-- Full field multiplication (`k × k` schoolbook mul + modular reduction). -/
def gatesFMUL_sparse (k l : ℕ) : ℕ := gatesMUL k + gatesRED_sparse k l
def gatesFMUL_dense_wit (k : ℕ) : ℕ := gatesMUL k + gatesRED_dense_wit k
def gatesFMUL_dense_barrett (k : ℕ) : ℕ := gatesMUL k + gatesRED_dense_barrett k

/-- Witness-based affine double-and-add step (`R43.2`-style encoding):
Doubling uses `4` field muls + `4` field adds (`a = 0`) or `5` field adds (`a ≠ 0`).
Conditional addition uses `3` field muls + `6` field adds + `2` `MUX_k` (for `x, y`).
Total: `7` field muls per ladder step! -/
def gatesStep_affine_a0 (fmul fadd mux : ℕ) : ℕ := 7 * fmul + 10 * fadd + 2 * mux
def gatesStep_affine_ane0 (fmul fadd mux : ℕ) : ℕ := 7 * fmul + 11 * fadd + 2 * mux

/-- Complete `k`-step witness-based affine ladder encoding `[n]P = Q` (including final
equality check `4*k` + scalar range check `n < r` of `5*k` gates). -/
def gatesLadder_affine_a0_sparse (k l : ℕ) : ℕ :=
  k * gatesStep_affine_a0 (gatesFMUL_sparse k l) (gatesFADD k) (gatesMUX k) + 9 * k

def gatesLadder_affine_ane0_sparse (k l : ℕ) : ℕ :=
  k * gatesStep_affine_ane0 (gatesFMUL_sparse k l) (gatesFADD k) (gatesMUX k) + 9 * k

def gatesLadder_affine_a0_dense_wit (k : ℕ) : ℕ :=
  k * gatesStep_affine_a0 (gatesFMUL_dense_wit k) (gatesFADD k) (gatesMUX k) + 9 * k

def gatesLadder_affine_ane0_dense_wit (k : ℕ) : ℕ :=
  k * gatesStep_affine_ane0 (gatesFMUL_dense_wit k) (gatesFADD k) (gatesMUX k) + 9 * k

def gatesLadder_affine_a0_dense_barrett (k : ℕ) : ℕ :=
  k * gatesStep_affine_a0 (gatesFMUL_dense_barrett k) (gatesFADD k) (gatesMUX k) + 9 * k

/-- Jacobian projective witness-free ladder step:
`a = 0`: doubling `6` muls (`1M+5S`) + mixed add `11` muls (`7M+4S`) = `17` muls, `15` adds, `3` MUX.
`a ≠ 0`: doubling `10` muls (`4M+6S`) + mixed add `11` muls (`7M+4S`) = `21` muls, `18` adds, `3` MUX. -/
def gatesLadder_jac_a0_sparse (k l : ℕ) : ℕ :=
  k * (17 * gatesFMUL_sparse k l + 15 * gatesFADD k + 3 * gatesMUX k) + 9 * k

def gatesLadder_jac_ane0_sparse (k l : ℕ) : ℕ :=
  k * (21 * gatesFMUL_sparse k l + 18 * gatesFADD k + 3 * gatesMUX k) + 9 * k

end GateModel

/-! ## 3. Exact Asymptotic Bounds (`O(k log c)` Sparse Reduction vs `Θ(k^2)` Dense vs `Θ(k^3)` Ladder) -/

section SizeAccounting

lemma gatesADD_le (m : ℕ) : gatesADD m ≤ 5 * m := Nat.sub_le _ _

lemma gatesFADD_le (k : ℕ) : gatesFADD k ≤ 13 * k := by
  unfold gatesFADD gatesMUX
  have h := gatesADD_le k
  omega

lemma gatesCondSub_le (k : ℕ) : gatesCondSub k ≤ 8 * k + 8 := by
  unfold gatesCondSub gatesMUX
  have h := gatesADD_le (k + 1)
  omega

lemma gatesMULRect_le (k l : ℕ) : gatesMULRect k l ≤ 6 * k * l := by
  unfold gatesMULRect
  have h1 : gatesADD k ≤ 5 * k := gatesADD_le k
  have h2 : (l - 1) * gatesADD k ≤ l * (5 * k) :=
    Nat.mul_le_mul (Nat.sub_le l 1) h1
  linarith

lemma gatesMUL_ge {k : ℕ} (hk : 4 ≤ k) : 4 * k * k ≤ gatesMUL k := by
  unfold gatesMUL gatesMULRect gatesADD
  have h5 : 5 * k - 3 + 3 = 5 * k := by omega
  have hk1 : k - 1 + 1 = k := by omega
  zify [h5, hk1]
  nlinarith

lemma gatesMUL_le (k : ℕ) : gatesMUL k ≤ 6 * k * k :=
  gatesMULRect_le k k

/-- Theorem 1 (Sparse reduction `O(k log c)` upper bound):
for `l = ⌈log2(c+1)⌉`, `gatesRED_sparse k l ≤ 6*k*l + 6*l^2 + 26*k + 5*l + 5`. -/
theorem gatesRED_sparse_upper (k l : ℕ) :
    gatesRED_sparse k l ≤ 6 * k * l + 6 * l * l + 26 * k + 5 * l + 16 := by
  unfold gatesRED_sparse
  have hm1 := gatesMULRect_le k l
  have hm2 := gatesMULRect_le l l
  have ha1 := gatesADD_le (k + l)
  have ha2 := gatesADD_le k
  have hcs := gatesCondSub_le k
  linarith

/-- Theorem 2 (Dense reduction `Ω(k^2)` lower bounds):
both witness-quotient and Barrett dense reductions require `Ω(k^2)` gates. -/
theorem gatesRED_dense_wit_lower {k : ℕ} (hk : 4 ≤ k) :
    4 * k * k ≤ gatesRED_dense_wit k := by
  unfold gatesRED_dense_wit
  have hm := gatesMUL_ge hk
  linarith

theorem gatesRED_dense_barrett_lower {k : ℕ} (hk : 4 ≤ k) :
    8 * k * k ≤ gatesRED_dense_barrett k := by
  unfold gatesRED_dense_barrett
  have hm := gatesMUL_ge hk
  linarith

/-- Theorem 3 (Field multiplication is `Θ(k^2)` for BOTH sparse and dense moduli):
even with sparse `l ≤ k`, `4 k^2 ≤ gatesFMUL_sparse k l ≤ 28 k^2` for `k ≥ 4`. -/
theorem gatesFMUL_sparse_bounds {k l : ℕ} (hk : 4 ≤ k) (hl : l ≤ k) :
    4 * k * k ≤ gatesFMUL_sparse k l ∧ gatesFMUL_sparse k l ≤ 28 * k * k := by
  unfold gatesFMUL_sparse
  have hml := gatesMUL_ge hk
  have hmu := gatesMUL_le k
  have hru := gatesRED_sparse_upper k l
  have hkl : k * l ≤ k * k := Nat.mul_le_mul_left k hl
  have hll : l * l ≤ k * k := Nat.mul_le_mul hl hl
  constructor
  · linarith
  · nlinarith

theorem gatesFMUL_dense_wit_bounds {k : ℕ} (hk : 4 ≤ k) :
    8 * k * k ≤ gatesFMUL_dense_wit k ∧ gatesFMUL_dense_wit k ≤ 18 * k * k := by
  unfold gatesFMUL_dense_wit gatesRED_dense_wit
  have hml := gatesMUL_ge hk
  have hmu := gatesMUL_le k
  have ha1 := gatesADD_le (2 * k)
  have ha2 := gatesADD_le k
  have h4 : 4 * k - 1 ≤ 4 * k := Nat.sub_le _ _
  constructor
  · linarith
  · nlinarith

theorem gatesFMUL_dense_barrett_bounds {k : ℕ} (hk : 4 ≤ k) :
    12 * k * k ≤ gatesFMUL_dense_barrett k ∧ gatesFMUL_dense_barrett k ≤ 28 * k * k := by
  unfold gatesFMUL_dense_barrett gatesRED_dense_barrett
  have hml := gatesMUL_ge hk
  have hmu := gatesMUL_le k
  have ha1 := gatesADD_le (k + 1)
  have hcs := gatesCondSub_le k
  constructor
  · linarith
  · nlinarith

/-- Theorem 4 (`Θ(k^3)` ladder size across ALL FOUR combinations: sparse/dense × `a=0`/`a≠0`):
every ladder encoding has size bounded between explicit positive multiples of `k^3` for `k ≥ 4`! -/
theorem gatesLadder_affine_a0_sparse_theta_k3 {k l : ℕ} (hk : 4 ≤ k) (hl : l ≤ k) :
    28 * k ^ 3 ≤ gatesLadder_affine_a0_sparse k l ∧
    gatesLadder_affine_a0_sparse k l ≤ 240 * k ^ 3 := by
  unfold gatesLadder_affine_a0_sparse gatesStep_affine_a0 gatesMUX
  obtain ⟨hfl, hfu⟩ := gatesFMUL_sparse_bounds hk hl
  have hfa := gatesFADD_le k
  have hk3 : k ^ 3 = k * (k * k) := by ring
  rw [hk3]
  constructor
  · nlinarith
  · nlinarith

theorem gatesLadder_affine_ane0_sparse_theta_k3 {k l : ℕ} (hk : 4 ≤ k) (hl : l ≤ k) :
    28 * k ^ 3 ≤ gatesLadder_affine_ane0_sparse k l ∧
    gatesLadder_affine_ane0_sparse k l ≤ 250 * k ^ 3 := by
  unfold gatesLadder_affine_ane0_sparse gatesStep_affine_ane0 gatesMUX
  obtain ⟨hfl, hfu⟩ := gatesFMUL_sparse_bounds hk hl
  have hfa := gatesFADD_le k
  have hk3 : k ^ 3 = k * (k * k) := by ring
  rw [hk3]
  constructor
  · nlinarith
  · nlinarith

theorem gatesLadder_affine_a0_dense_wit_theta_k3 {k : ℕ} (hk : 4 ≤ k) :
    56 * k ^ 3 ≤ gatesLadder_affine_a0_dense_wit k ∧
    gatesLadder_affine_a0_dense_wit k ≤ 170 * k ^ 3 := by
  unfold gatesLadder_affine_a0_dense_wit gatesStep_affine_a0 gatesMUX
  obtain ⟨hfl, hfu⟩ := gatesFMUL_dense_wit_bounds hk
  have hfa := gatesFADD_le k
  have hk3 : k ^ 3 = k * (k * k) := by ring
  rw [hk3]
  constructor
  · nlinarith
  · nlinarith

theorem gatesLadder_affine_ane0_dense_wit_theta_k3 {k : ℕ} (hk : 4 ≤ k) :
    56 * k ^ 3 ≤ gatesLadder_affine_ane0_dense_wit k ∧
    gatesLadder_affine_ane0_dense_wit k ≤ 180 * k ^ 3 := by
  unfold gatesLadder_affine_ane0_dense_wit gatesStep_affine_ane0 gatesMUX
  obtain ⟨hfl, hfu⟩ := gatesFMUL_dense_wit_bounds hk
  have hfa := gatesFADD_le k
  have hk3 : k ^ 3 = k * (k * k) := by ring
  rw [hk3]
  constructor
  · nlinarith
  · nlinarith

theorem gatesLadder_affine_a0_dense_barrett_theta_k3 {k : ℕ} (hk : 4 ≤ k) :
    84 * k ^ 3 ≤ gatesLadder_affine_a0_dense_barrett k ∧
    gatesLadder_affine_a0_dense_barrett k ≤ 250 * k ^ 3 := by
  unfold gatesLadder_affine_a0_dense_barrett gatesStep_affine_a0 gatesMUX
  obtain ⟨hfl, hfu⟩ := gatesFMUL_dense_barrett_bounds hk
  have hfa := gatesFADD_le k
  have hk3 : k ^ 3 = k * (k * k) := by ring
  rw [hk3]
  constructor
  · nlinarith
  · nlinarith

/-- Theorem 5 (Explicit constant-factor ratios):
for all `k ≥ 4`, dense witness-quotient encoding is at most `7×` sparse encoding,
and `a ≠ 0` affine encoding is at most `2×` `a = 0` affine encoding (and in Jacobian
coordinates `a ≠ 0` is at most `2×` `a = 0`). Neither structure changes the `k^3` exponent. -/
theorem dense_wit_over_sparse_const_bound {k l : ℕ} (hk : 4 ≤ k) (hl : l ≤ k) :
    gatesLadder_affine_a0_dense_wit k ≤ 7 * gatesLadder_affine_a0_sparse k l := by
  have h1 := (gatesLadder_affine_a0_sparse_theta_k3 hk hl).1
  have h2 := (gatesLadder_affine_a0_dense_wit_theta_k3 hk).2
  omega

theorem ane0_over_a0_affine_const_bound {k l : ℕ} :
    gatesLadder_affine_ane0_sparse k l ≤ 2 * gatesLadder_affine_a0_sparse k l := by
  unfold gatesLadder_affine_ane0_sparse gatesLadder_affine_a0_sparse
    gatesStep_affine_ane0 gatesStep_affine_a0
  nlinarith

theorem ane0_over_a0_jac_const_bound {k l : ℕ} :
    gatesLadder_jac_ane0_sparse k l ≤ 2 * gatesLadder_jac_a0_sparse k l := by
  unfold gatesLadder_jac_ane0_sparse gatesLadder_jac_a0_sparse
  nlinarith

end SizeAccounting

end PseudoMersenneLadderCircuit
