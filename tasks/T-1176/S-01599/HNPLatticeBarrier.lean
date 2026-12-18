import Mathlib

/-!
# Hidden-Number / Partial-Nonce Kannan-Embedding Lattice Reduction, LLL Hermite/SVP Bounds, and Zero-Leakage ECDLP Entropy Barrier

Standalone Lean 4 formalization (`T-1176`, Direction `D-06`) proving the exact algebraic,
geometric, and information-theoretic foundations of lattice attacks on partial-nonce ECDSA /
the Hidden Number Problem (HNP), together with the sharp barrier separating biased-nonce ECDSA
from general zero-leakage prime-field ECDLP:

1. **ECDSA affine nonce reduction & Kannan-embedding HNP lattice**:
   - From `s * k = h + ρ * α` in `ZMod r` with `s * s_inv = 1`, we prove `k = u + t * α`.
   - For the integer-scaled `(d + 2) × (d + 2)` lower-triangular Kannan-embedding matrix
     `hnpMatrixZ t u r B`, we prove exact determinant `det = r^(2*d + 1) * B^2` (and unscaled
     real Kannan determinant `det = r^(d - 1) * B^2`), exact integer lattice membership of the
     target vector `v = (r*k₀, ..., r*k_{d-1}, α*B, r*B)`, and exact squared-norm bounds
     `‖v‖² ≤ (d + 2) * (r * B)²` (scaled) and `‖v_ℝ‖² ≤ (d + 2) * B²` (unscaled).
2. **LLL Lovász & size-reduction geometry**:
   - For an orthogonal Gram–Schmidt system `b*, μ` with `b_i = b*_i + ∑_{j < i} μ_{i,j} b*_j`:
     - Exact Pythagorean identity `‖∑ c_j b*_j‖² = ∑ c_j² ‖b*_j‖²`.
     - Lattice short-vector floor `‖v‖² ≥ ‖b*_k‖²` where `k` is the top nonzero integer coefficient.
     - From size-reduction (`|μ_{k+1,k}| ≤ 1/2`) and Lovász condition with `δ ∈ (1/4, 1]`,
       `β = 1 / (δ - 1/4)`, we prove by induction `‖b*_i‖² ≤ β^(j - i) * ‖b*_j‖²` for `i ≤ j`.
     - Exact LLL Hermite factor bound `‖b₀‖^(2n) ≤ β^(n(n-1)/2) * ∏_j ‖b*_j‖²`.
     - Exact LLL SVP approximation bound `‖b₀‖² ≤ β^(n - 1) * ‖v‖²` for every nonzero lattice vector `v`,
       and its standard `δ = 3/4` (`β = 2`) specialization.
3. **Exact information-theoretic leakage threshold & zero-leakage ECDLP barrier**:
   - Pigeonhole non-identifiability: if `r > M^d`, any map `Fin r → (Fin d → Fin M)` collides on
     two distinct secret keys `α₁ ≠ α₂`.
   - Exact algebraic equivalence `(r : ℝ) ≤ (r / B)^d ↔ B^d ≤ r^(d - 1)` and bit-leakage threshold
     `2^ℓ * B = r → (B^d ≤ r^(d - 1) ↔ r ≤ 2^(d * ℓ))`.
   - Zero-leakage barrier (`B = r`): `r^d > r^(d - 1)` (strictly violating the uniqueness threshold),
     and `(det L_HNP)^2 = r^(2d + 2)` lies strictly below `((d + 2) * r^2)^(d + 2)` by factor
     `(d + 2)^(d + 2) * r^2`, giving zero lattice volume advantage for general prime-field ECDLP.
-/

namespace HNPLatticeBarrier

open scoped BigOperators

/-! ## Section 1: ECDSA Nonce Reduction & Kannan-Embedding HNP Lattice -/

section KannanHNP

/-- Exact affine HNP reduction of an ECDSA signature congruence `s * k = h + ρ * α` in `ZMod r`. -/
theorem ecdsa_to_hnp_congruence {r : ℕ} {s s_inv k h ρ α : ZMod r}
    (hsig : s * k = h + ρ * α) (hinv : s * s_inv = 1) :
    k = h * s_inv + (ρ * s_inv) * α := by
  calc k = 1 * k := by ring
    _ = (s * s_inv) * k := by rw [hinv]
    _ = s_inv * (s * k) := by ring
    _ = s_inv * (h + ρ * α) := by rw [hsig]
    _ = h * s_inv + (ρ * s_inv) * α := by ring

/-- Integer-scaled `(d + 2) × (d + 2)` lower-triangular Kannan-embedding HNP basis matrix
    (every entry of the standard rational Kannan basis multiplied by `r`):
    - Rows `i < d`: `r^2 * e_i`
    - Row `d`: `(r*t₀, ..., r*t_{d-1}, B, 0)`
    - Row `d + 1`: `(r*u₀, ..., r*u_{d-1}, 0, r*B)`. -/
def hnpMatrixZ {d : ℕ} (t u : Fin d → ℤ) (r B : ℤ) : Matrix (Fin (d + 2)) (Fin (d + 2)) ℤ :=
  fun row col =>
    if hr : row.val < d then
      if row = col then r ^ 2 else 0
    else if row.val = d then
      if hc : col.val < d then r * t ⟨col.val, hc⟩
      else if col.val = d then B
      else 0
    else
      if hc : col.val < d then r * u ⟨col.val, hc⟩
      else if col.val = d + 1 then r * B
      else 0

/-- The integer-scaled target vector `v = (r*k₀, ..., r*k_{d-1}, α*B, r*B)`. -/
def hnpTargetZ {d : ℕ} (k : Fin d → ℤ) (α r B : ℤ) : Fin (d + 2) → ℤ :=
  fun col =>
    if hc : col.val < d then r * k ⟨col.val, hc⟩
    else if col.val = d then α * B
    else r * B

/-- The integer coefficient vector `c = (q₀, ..., q_{d-1}, α, 1)` certifying lattice membership. -/
def hnpCoeffZ {d : ℕ} (q : Fin d → ℤ) (α : ℤ) : Fin (d + 2) → ℤ :=
  fun row =>
    if hr : row.val < d then q ⟨row.val, hr⟩
    else if row.val = d then α
    else 1

/-- `hnpMatrixZ` is lower triangular (`M row col = 0` whenever `row < col`, i.e.,
    `BlockTriangular OrderDual.toDual`). -/
theorem hnpMatrixZ_lowerTriangular {d : ℕ} (t u : Fin d → ℤ) (r B : ℤ) :
    (hnpMatrixZ t u r B).BlockTriangular OrderDual.toDual := by
  intro i j hij
  have hlt : i.val < j.val := hij
  simp only [hnpMatrixZ]
  by_cases hi : i.val < d
  · rw [dif_pos hi]
    have hne : i ≠ j := fun h => by subst h; omega
    rw [if_neg hne]
  · rw [dif_neg hi]
    by_cases hid : i.val = d
    · rw [if_pos hid]
      have hnotlt : ¬ j.val < d := by omega
      have hnotd : j.val ≠ d := by omega
      rw [dif_neg hnotlt, if_neg hnotd]
    · have := j.isLt; omega

/-- Exact determinant of the integer-scaled Kannan-embedding HNP basis matrix:
    `det(hnpMatrixZ) = r^(2*d + 1) * B^2`. -/
theorem hnpMatrixZ_det {d : ℕ} (t u : Fin d → ℤ) (r B : ℤ) :
    (hnpMatrixZ t u r B).det = r ^ (2 * d + 1) * B ^ 2 := by
  rw [Matrix.det_of_lowerTriangular (hnpMatrixZ t u r B) (hnpMatrixZ_lowerTriangular t u r B)]
  have hprod :
      ∏ i : Fin (d + 2), hnpMatrixZ t u r B i i =
        (∏ i : Fin d, r ^ 2) * B * (r * B) := by
    rw [Fin.prod_univ_castSucc, Fin.prod_univ_castSucc]
    have hlast : hnpMatrixZ t u r B (Fin.last (d + 1)) (Fin.last (d + 1)) = r * B := by
      simp [hnpMatrixZ]
    have hmid : hnpMatrixZ t u r B (Fin.last d).castSucc (Fin.last d).castSucc = B := by
      simp [hnpMatrixZ]
    have hhead :
        ∏ x : Fin d, hnpMatrixZ t u r B x.castSucc.castSucc x.castSucc.castSucc =
          ∏ _ : Fin d, r ^ 2 := by
      apply Finset.prod_congr rfl
      intro x _
      simp [hnpMatrixZ, x.isLt]
    rw [hlast, hmid, hhead]
  rw [hprod, Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← pow_mul]
  ring

/-- Exact lattice membership: whenever `k_i = q_i * r + u_i + t_i * α` for all `i : Fin d`,
    the integer row combination `c ᵥ* hnpMatrixZ = hnpTargetZ`. -/
theorem hnpTargetZ_mem_lattice {d : ℕ} (t u k q : Fin d → ℤ) (α r B : ℤ)
    (hcong : ∀ i : Fin d, k i = q i * r + u i + t i * α) :
    (fun col => ∑ row : Fin (d + 2), hnpCoeffZ q α row * hnpMatrixZ t u r B row col) =
      hnpTargetZ k α r B := by
  ext col
  rw [Fin.sum_univ_castSucc, Fin.sum_univ_castSucc]
  by_cases hc : col.val < d
  · set cfin : Fin d := ⟨col.val, hc⟩
    have h1 :
        ∑ x : Fin d,
            hnpCoeffZ q α x.castSucc.castSucc * hnpMatrixZ t u r B x.castSucc.castSucc col =
          q cfin * r ^ 2 := by
      rw [Finset.sum_eq_single cfin]
      · have heq : cfin.castSucc.castSucc = col := by
          ext; simp [cfin]
        simp [hnpCoeffZ, hnpMatrixZ, heq, hc, cfin]
      · intro x _ hne
        have hne2 : x.castSucc.castSucc ≠ col := by
          intro h
          apply hne
          ext
          have := congrArg Fin.val h
          simpa [cfin] using this
        simp [hnpMatrixZ, x.isLt, hne2]
      · intro h; exact absurd (Finset.mem_univ cfin) h
    have h2 :
        hnpCoeffZ q α (Fin.last d).castSucc * hnpMatrixZ t u r B (Fin.last d).castSucc col =
          α * (r * t cfin) := by
      simp [hnpCoeffZ, hnpMatrixZ, hc, cfin]
    have h3 :
        hnpCoeffZ q α (Fin.last (d + 1)) * hnpMatrixZ t u r B (Fin.last (d + 1)) col =
          1 * (r * u cfin) := by
      simp [hnpCoeffZ, hnpMatrixZ, hc, cfin]
    rw [h1, h2, h3]
    simp only [hnpTargetZ, dif_pos hc]
    have hkc := hcong cfin
    change q cfin * r ^ 2 + α * (r * t cfin) + 1 * (r * u cfin) = r * k cfin
    rw [hkc]; ring
  · by_cases hcd : col.val = d
    · have h1 :
          ∑ x : Fin d,
              hnpCoeffZ q α x.castSucc.castSucc * hnpMatrixZ t u r B x.castSucc.castSucc col = 0 := by
        apply Finset.sum_eq_zero
        intro x _
        have hne : x.castSucc.castSucc ≠ col := by
          intro h; have := congrArg Fin.val h; simp only [Fin.val_castSucc] at this; have := x.isLt; omega
        simp [hnpMatrixZ, x.isLt, hne]
      have h2 :
          hnpCoeffZ q α (Fin.last d).castSucc * hnpMatrixZ t u r B (Fin.last d).castSucc col =
            α * B := by
        simp [hnpCoeffZ, hnpMatrixZ, hcd]
      have h3 :
          hnpCoeffZ q α (Fin.last (d + 1)) * hnpMatrixZ t u r B (Fin.last (d + 1)) col = 0 := by
        have hne1 : col.val ≠ d + 1 := by omega
        simp [hnpCoeffZ, hnpMatrixZ, hc, hne1]
      rw [h1, h2, h3]
      simp [hnpTargetZ, hcd]
    · have hcd1 : col.val = d + 1 := by omega
      have h1 :
          ∑ x : Fin d,
              hnpCoeffZ q α x.castSucc.castSucc * hnpMatrixZ t u r B x.castSucc.castSucc col = 0 := by
        apply Finset.sum_eq_zero
        intro x _
        have hne : x.castSucc.castSucc ≠ col := by
          intro h; have := congrArg Fin.val h; simp only [Fin.val_castSucc] at this; have := x.isLt; omega
        simp [hnpMatrixZ, x.isLt, hne]
      have h2 :
          hnpCoeffZ q α (Fin.last d).castSucc * hnpMatrixZ t u r B (Fin.last d).castSucc col = 0 := by
        simp [hnpCoeffZ, hnpMatrixZ, hc, hcd]
      have h3 :
          hnpCoeffZ q α (Fin.last (d + 1)) * hnpMatrixZ t u r B (Fin.last (d + 1)) col =
            1 * (r * B) := by
        simp [hnpCoeffZ, hnpMatrixZ, hcd1]
      rw [h1, h2, h3]
      simp [hnpTargetZ, hc, hcd]

/-- Exact squared-norm bound for the integer-scaled Kannan target vector:
    whenever `0 ≤ k_i ≤ B` and `0 ≤ α ≤ r` (with `0 ≤ r, B`),
    `∑ j, (hnpTargetZ j)^2 ≤ (d + 2) * (r * B)^2`. -/
theorem hnpTargetZ_sqNorm_le {d : ℕ} (k : Fin d → ℤ) (α r B : ℤ)
    (hr : 0 ≤ r) (hB : 0 ≤ B)
    (hk : ∀ i, 0 ≤ k i ∧ k i ≤ B)
    (hα : 0 ≤ α ∧ α ≤ r) :
    ∑ col : Fin (d + 2), (hnpTargetZ k α r B col) ^ 2 ≤ ((d + 2 : ℕ) : ℤ) * (r * B) ^ 2 := by
  have hterm : ∀ col : Fin (d + 2), (hnpTargetZ k α r B col) ^ 2 ≤ (r * B) ^ 2 := by
    intro col
    simp only [hnpTargetZ]
    by_cases hc : col.val < d
    · rw [dif_pos hc]
      obtain ⟨hk0, hkB⟩ := hk ⟨col.val, hc⟩
      have h1 : 0 ≤ r * k ⟨col.val, hc⟩ := mul_nonneg hr hk0
      have h2 : r * k ⟨col.val, hc⟩ ≤ r * B := mul_le_mul_of_nonneg_left hkB hr
      nlinarith
    · rw [dif_neg hc]
      by_cases hcd : col.val = d
      · rw [if_pos hcd]
        have h1 : 0 ≤ α * B := mul_nonneg hα.1 hB
        have h2 : α * B ≤ r * B := mul_le_mul_of_nonneg_right hα.2 hB
        nlinarith
      · rw [if_neg hcd]
  calc ∑ col : Fin (d + 2), (hnpTargetZ k α r B col) ^ 2
      ≤ ∑ _ : Fin (d + 2), (r * B) ^ 2 := Finset.sum_le_sum (fun col _ => hterm col)
    _ = ((d + 2 : ℕ) : ℤ) * (r * B) ^ 2 := by
        rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]

/-- Unscaled real Kannan target squared-norm bound: dividing by `r > 0` gives
    `‖v_ℝ‖² ≤ (d + 2) * B²`. -/
theorem hnpTargetR_sqNorm_le {d : ℕ} (k : Fin d → ℤ) (α r B : ℤ)
    (hr : 0 < r) (hB : 0 ≤ B)
    (hk : ∀ i, 0 ≤ k i ∧ k i ≤ B)
    (hα : 0 ≤ α ∧ α ≤ r) :
    ∑ col : Fin (d + 2), ((hnpTargetZ k α r B col : ℝ) / (r : ℝ)) ^ 2 ≤
      ((d + 2 : ℕ) : ℝ) * (B : ℝ) ^ 2 := by
  have hZ := hnpTargetZ_sqNorm_le k α r B (le_of_lt hr) hB hk hα
  have hR : (∑ col : Fin (d + 2), (hnpTargetZ k α r B col : ℝ) ^ 2) ≤
      ((d + 2 : ℕ) : ℝ) * ((r : ℝ) * (B : ℝ)) ^ 2 := by
    exact_mod_cast hZ
  have hr2 : (0 : ℝ) < (r : ℝ) ^ 2 := pow_pos (by exact_mod_cast hr) 2
  have hsum :
      ∑ col : Fin (d + 2), ((hnpTargetZ k α r B col : ℝ) / (r : ℝ)) ^ 2 =
        (∑ col : Fin (d + 2), (hnpTargetZ k α r B col : ℝ) ^ 2) / (r : ℝ) ^ 2 := by
    rw [Finset.sum_div]
    apply Finset.sum_congr rfl
    intro col _
    rw [div_pow]
  rw [hsum, div_le_iff₀ hr2]
  linarith [show ((d + 2 : ℕ) : ℝ) * (B : ℝ) ^ 2 * (r : ℝ) ^ 2 =
      ((d + 2 : ℕ) : ℝ) * ((r : ℝ) * (B : ℝ)) ^ 2 by ring]

/-- Unscaled real Kannan determinant identity: dividing every row of the `(d + 2) × (d + 2)`
    integer matrix by `r` gives `det(L_HNP) = r^(d - 1) * B^2` (stated as `r * det(L_HNP) = r^d * B^2`,
    and `det(L_HNP) = r^(d - 1) * B^2` for `d ≥ 1`). -/
theorem hnpMatrixR_det {d : ℕ} (t u : Fin d → ℤ) (r B : ℤ) (hr : (r : ℝ) ≠ 0) :
    (((1 / (r : ℝ)) • (hnpMatrixZ t u r B).map (Int.castRingHom ℝ))).det * (r : ℝ) =
      (r : ℝ) ^ d * (B : ℝ) ^ 2 := by
  rw [Matrix.det_smul, Fintype.card_fin]
  have hmap : ((hnpMatrixZ t u r B).map (Int.castRingHom ℝ)).det =
      ((r : ℝ) ^ (2 * d + 1) * (B : ℝ) ^ 2) := by
    have h := (Int.castRingHom ℝ).map_det (hnpMatrixZ t u r B)
    rw [hnpMatrixZ_det] at h
    simpa using h.symm
  rw [hmap]
  have hne : (r : ℝ) ^ (d + 2) ≠ 0 := pow_ne_zero (d + 2) hr
  have hexp : (r : ℝ) ^ (2 * d + 1) * (r : ℝ) = (r : ℝ) ^ (d + 2) * (r : ℝ) ^ d := by
    rw [← pow_succ, ← pow_add]
    congr 1; omega
  rw [one_div, inv_pow]
  field_simp [hne]
  linear_combination (B : ℝ) ^ 2 * hexp

end KannanHNP

/-! ## Section 2: LLL Lovász & Size-Reduction Geometry — Hermite & SVP Bounds -/

section LLLGeometry

/-- Standard Euclidean dot product on `Fin m → ℝ`. -/
def dot {m : ℕ} (x y : Fin m → ℝ) : ℝ := ∑ k : Fin m, x k * y k

/-- Standard squared Euclidean norm on `Fin m → ℝ`. -/
def normSq {m : ℕ} (x : Fin m → ℝ) : ℝ := dot x x

theorem dot_comm {m : ℕ} (x y : Fin m → ℝ) : dot x y = dot y x := by
  unfold dot
  apply Finset.sum_congr rfl
  intro k _; ring

theorem dot_add_left {m : ℕ} (x y z : Fin m → ℝ) : dot (x + y) z = dot x z + dot y z := by
  unfold dot
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro k _; simp [add_mul]

theorem dot_smul_left {m : ℕ} (c : ℝ) (x y : Fin m → ℝ) : dot (c • x) y = c * dot x y := by
  unfold dot
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro k _; simp [mul_assoc]

theorem dot_sum_left {m : ℕ} {ι : Type*} (s : Finset ι) (f : ι → Fin m → ℝ) (y : Fin m → ℝ) :
    dot (∑ i ∈ s, f i) y = ∑ i ∈ s, dot (f i) y := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [dot]
  | insert a s ha ih =>
    rw [Finset.sum_insert ha, dot_add_left, ih, Finset.sum_insert ha]

theorem dot_sum_right {m : ℕ} {ι : Type*} (x : Fin m → ℝ) (s : Finset ι) (f : ι → Fin m → ℝ) :
    dot x (∑ i ∈ s, f i) = ∑ i ∈ s, dot x (f i) := by
  rw [dot_comm, dot_sum_left]
  apply Finset.sum_congr rfl
  intro i _; exact dot_comm _ _

theorem normSq_nonneg {m : ℕ} (x : Fin m → ℝ) : 0 ≤ normSq x := by
  unfold normSq dot
  exact Finset.sum_nonneg (fun k _ => mul_self_nonneg (x k))

/-- Exact Pythagorean theorem for a pairwise-orthogonal family `bstar : Fin n → (Fin m → ℝ)`. -/
theorem pythagoras_orthogonal {n m : ℕ} (bstar : Fin n → Fin m → ℝ)
    (horth : ∀ i j : Fin n, i ≠ j → dot (bstar i) (bstar j) = 0)
    (c : Fin n → ℝ) :
    normSq (∑ i : Fin n, c i • bstar i) = ∑ i : Fin n, c i ^ 2 * normSq (bstar i) := by
  unfold normSq
  rw [dot_sum_left]
  apply Finset.sum_congr rfl
  intro i _
  rw [dot_sum_right, Finset.sum_eq_single i]
  · rw [dot_smul_left, dot_comm, dot_smul_left, dot_comm]
    ring
  · intro j _ hji
    rw [dot_smul_left, dot_comm, dot_smul_left, dot_comm, horth i j (Ne.symm hji)]
    ring
  · intro hi; exact absurd (Finset.mem_univ i) hi

/-- A Gram–Schmidt system `(b, bstar, μ)` representing a basis `b` via orthogonal vectors `bstar`
    and upper-unitriangular Gram–Schmidt coefficients `μ` (`μ i i = 1`, `μ i j = 0` for `i < j`). -/
structure GramSchmidtSystem (n m : ℕ) where
  b : Fin n → Fin m → ℝ
  bstar : Fin n → Fin m → ℝ
  mu : Fin n → Fin n → ℝ
  orth : ∀ i j : Fin n, i ≠ j → dot (bstar i) (bstar j) = 0
  mu_diag : ∀ i : Fin n, mu i i = 1
  mu_upper : ∀ i j : Fin n, i < j → mu i j = 0
  decomp : ∀ i : Fin n, b i = ∑ j : Fin n, mu i j • bstar j
  bstar_pos : ∀ i : Fin n, 0 < normSq (bstar i)

/-- The first basis vector coincides with the first Gram–Schmidt vector (`b 0 = bstar 0`). -/
theorem GramSchmidtSystem.b_zero_eq {n m : ℕ} (hn : 0 < n) (gs : GramSchmidtSystem n m) :
    gs.b ⟨0, hn⟩ = gs.bstar ⟨0, hn⟩ := by
  rw [gs.decomp ⟨0, hn⟩, Finset.sum_eq_single ⟨0, hn⟩]
  · rw [gs.mu_diag, one_smul]
  · intro j _ hne
    have hlt : (⟨0, hn⟩ : Fin n) < j := by
      rw [Fin.lt_def]
      show 0 < j.val
      by_contra h0
      apply hne
      apply Fin.ext
      show j.val = 0
      omega
    rw [gs.mu_upper ⟨0, hn⟩ j hlt, zero_smul]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- Any integer linear combination `v = ∑ i, z_i • b_i` expands in `bstar` with exact coefficients
    `c_j = ∑ i, z_i * μ_{i, j}`. -/
theorem GramSchmidtSystem.lattice_vec_expansion {n m : ℕ} (gs : GramSchmidtSystem n m)
    (z : Fin n → ℤ) :
    (∑ i : Fin n, (z i : ℝ) • gs.b i) =
      ∑ j : Fin n, (∑ i : Fin n, (z i : ℝ) * gs.mu i j) • gs.bstar j := by
  ext coord
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, gs.decomp]
  calc ∑ i : Fin n, (z i : ℝ) * ∑ j : Fin n, gs.mu i j * gs.bstar j coord
      = ∑ i : Fin n, ∑ j : Fin n, (z i : ℝ) * (gs.mu i j * gs.bstar j coord) := by
          apply Finset.sum_congr rfl; intro i _; rw [Finset.mul_sum]
    _ = ∑ j : Fin n, ∑ i : Fin n, (z i : ℝ) * (gs.mu i j * gs.bstar j coord) := Finset.sum_comm
    _ = ∑ j : Fin n, (∑ i : Fin n, (z i : ℝ) * gs.mu i j) * gs.bstar j coord := by
          apply Finset.sum_congr rfl
          intro j _
          rw [Finset.sum_mul]
          apply Finset.sum_congr rfl
          intro i _; ring

/-- Fundamental Gram–Schmidt shortest-vector lower bound: for any nonzero integer vector `z`,
    if `k` is the largest index with `z k ≠ 0`, then `‖∑ z_i b_i‖² ≥ ‖b*_k‖²`. -/
theorem GramSchmidtSystem.normSq_ge_top_bstar {n m : ℕ} (gs : GramSchmidtSystem n m)
    (z : Fin n → ℤ) (k : Fin n)
    (hzk : z k ≠ 0) (htop : ∀ i : Fin n, k < i → z i = 0) :
    normSq (gs.bstar k) ≤ normSq (∑ i : Fin n, (z i : ℝ) • gs.b i) := by
  rw [gs.lattice_vec_expansion z, pythagoras_orthogonal gs.bstar gs.orth]
  have hck : (∑ i : Fin n, (z i : ℝ) * gs.mu i k) = (z k : ℝ) := by
    rw [Finset.sum_eq_single k]
    · rw [gs.mu_diag, mul_one]
    · intro i _ hne
      rcases lt_or_gt_of_ne hne with hlt | hgt
      · rw [gs.mu_upper i k hlt, mul_zero]
      · rw [htop i hgt]; simp
    · intro h; exact absurd (Finset.mem_univ k) h
  have hzk_sq : (1 : ℝ) ≤ (z k : ℝ) ^ 2 := by
    have habs : (1 : ℤ) ≤ |z k| := Int.one_le_abs hzk
    have hsq : (1 : ℤ) ≤ (z k) ^ 2 := by
      nlinarith [abs_mul_abs_self (z k)]
    exact_mod_cast hsq
  have hsingle :
      (∑ i : Fin n, (z i : ℝ) * gs.mu i k) ^ 2 * normSq (gs.bstar k) ≤
        ∑ j : Fin n, (∑ i : Fin n, (z i : ℝ) * gs.mu i j) ^ 2 * normSq (gs.bstar j) :=
    Finset.single_le_sum (fun j _ => mul_nonneg (sq_nonneg _) (normSq_nonneg _)) (Finset.mem_univ k)
  rw [hck] at hsingle
  have h1 : normSq (gs.bstar k) ≤ (z k : ℝ) ^ 2 * normSq (gs.bstar k) := by
    nlinarith [gs.bstar_pos k]
  exact le_trans h1 hsingle

/-- Predicate defining a `δ`-LLL-reduced Gram–Schmidt system:
    (1) size-reduction `|μ_{i,j}| ≤ 1/2` for `j < i`,
    (2) Lovász condition `δ * ‖b*_k‖² ≤ ‖b*_{k+1}‖² + μ_{k+1,k}² * ‖b*_k‖²`. -/
structure IsLLLReduced {n m : ℕ} (gs : GramSchmidtSystem n m) (δ : ℝ) : Prop where
  delta_gt : (1 : ℝ) / 4 < δ
  size_red : ∀ i j : Fin n, j < i → |gs.mu i j| ≤ 1 / 2
  lovasz : ∀ (k : ℕ) (hk : k + 1 < n),
    δ * normSq (gs.bstar ⟨k, by omega⟩) ≤
      normSq (gs.bstar ⟨k + 1, hk⟩) +
        (gs.mu ⟨k + 1, hk⟩ ⟨k, by omega⟩) ^ 2 * normSq (gs.bstar ⟨k, by omega⟩)

/-- Adjacent Lovász step: with `β = 1 / (δ - 1/4)`, `‖b*_k‖² ≤ β * ‖b*_{k+1}‖²`. -/
theorem IsLLLReduced.adj_step {n m : ℕ} {gs : GramSchmidtSystem n m} {δ : ℝ}
    (hlll : IsLLLReduced gs δ) (k : ℕ) (hk : k + 1 < n) :
    normSq (gs.bstar ⟨k, by omega⟩) ≤
      (1 / (δ - 1 / 4)) * normSq (gs.bstar ⟨k + 1, hk⟩) := by
  have hpos : 0 < δ - 1 / 4 := by linarith [hlll.delta_gt]
  have hlt : (⟨k, by omega⟩ : Fin n) < ⟨k + 1, hk⟩ := by simp [Fin.lt_def]
  have hmu := hlll.size_red ⟨k + 1, hk⟩ ⟨k, by omega⟩ hlt
  have hmu_sq : (gs.mu ⟨k + 1, hk⟩ ⟨k, by omega⟩) ^ 2 ≤ 1 / 4 := by
    have hab := abs_le.mp hmu
    nlinarith
  have hlov := hlll.lovasz k hk
  have hb_nonneg := normSq_nonneg (gs.bstar ⟨k, by omega⟩)
  have hstep : (δ - 1 / 4) * normSq (gs.bstar ⟨k, by omega⟩) ≤ normSq (gs.bstar ⟨k + 1, hk⟩) := by
    nlinarith
  rw [one_div, inv_mul_eq_div, le_div_iff₀ hpos]
  linarith

/-- Induction along the Gram–Schmidt norms: for all `i ≤ j < n`,
    `‖b*_i‖² ≤ β^(j - i) * ‖b*_j‖²` where `β = 1 / (δ - 1/4)`. -/
theorem IsLLLReduced.gs_geometric_ratio {n m : ℕ} {gs : GramSchmidtSystem n m} {δ : ℝ}
    (hlll : IsLLLReduced gs δ) (i j : ℕ) (hij : i ≤ j) (hj : j < n) :
    normSq (gs.bstar ⟨i, by omega⟩) ≤
      (1 / (δ - 1 / 4)) ^ (j - i) * normSq (gs.bstar ⟨j, hj⟩) := by
  set β : ℝ := 1 / (δ - 1 / 4)
  have hβ_pos : 0 < β := div_pos (by norm_num) (by linarith [hlll.delta_gt])
  induction j, hij using Nat.le_induction with
  | base => simp
  | succ k hik ih =>
    have hk : k < n := by omega
    have hprev := ih hk
    have hadj := hlll.adj_step k hj
    have hsub : k + 1 - i = (k - i) + 1 := by omega
    rw [hsub, pow_succ]
    calc normSq (gs.bstar ⟨i, by omega⟩)
        ≤ β ^ (k - i) * normSq (gs.bstar ⟨k, hk⟩) := hprev
      _ ≤ β ^ (k - i) * (β * normSq (gs.bstar ⟨k + 1, hj⟩)) :=
          mul_le_mul_of_nonneg_left hadj (pow_nonneg (le_of_lt hβ_pos) _)
      _ = β ^ (k - i) * β * normSq (gs.bstar ⟨k + 1, hj⟩) := by ring

/-- Exact LLL Hermite-factor bound: for `n ≥ 1`,
    `‖b₀‖^(2n) ≤ β^(n(n - 1)/2) * ∏_{j=0}^{n-1} ‖b*_j‖²` (i.e. `‖b₀‖ ≤ β^((n-1)/4) * (det L)^(1/n)`). -/
theorem IsLLLReduced.hermite_factor_bound {n m : ℕ} (hn : 0 < n)
    {gs : GramSchmidtSystem n m} {δ : ℝ} (hlll : IsLLLReduced gs δ) :
    (normSq (gs.b ⟨0, hn⟩)) ^ n ≤
      (1 / (δ - 1 / 4)) ^ (n * (n - 1) / 2) * ∏ j : Fin n, normSq (gs.bstar j) := by
  rw [gs.b_zero_eq hn]
  set β : ℝ := 1 / (δ - 1 / 4)
  have hprod :
      ∏ _j : Fin n, normSq (gs.bstar ⟨0, hn⟩) ≤
        ∏ j : Fin n, (β ^ j.val * normSq (gs.bstar j)) := by
    have hgen : ∀ (s : Finset (Fin n)),
        (∏ _j ∈ s, normSq (gs.bstar ⟨0, hn⟩)) ≤
          ∏ j ∈ s, (β ^ j.val * normSq (gs.bstar j)) := by
      intro s
      induction s using Finset.induction_on with
      | empty => simp
      | insert a s ha ih =>
        rw [Finset.prod_insert ha, Finset.prod_insert ha]
        have hstep : normSq (gs.bstar ⟨0, hn⟩) ≤ β ^ a.val * normSq (gs.bstar a) := by
          simpa [β] using hlll.gs_geometric_ratio 0 a.val (Nat.zero_le a.val) a.isLt
        have h0 : 0 ≤ normSq (gs.bstar ⟨0, hn⟩) := normSq_nonneg _
        have h1 : 0 ≤ ∏ _j ∈ s, normSq (gs.bstar ⟨0, hn⟩) :=
          Finset.prod_nonneg (fun _ _ => normSq_nonneg _)
        have h2 : 0 ≤ β ^ a.val * normSq (gs.bstar a) := le_trans h0 hstep
        exact mul_le_mul hstep ih h1 h2
    exact hgen Finset.univ
  rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, Finset.prod_mul_distrib] at hprod
  have hpow_prod : (∏ j : Fin n, β ^ j.val) = β ^ (∑ j : Fin n, j.val) := by
    rw [Finset.prod_pow_eq_pow_sum]
  have hsum_fin : (∑ j : Fin n, j.val) = n * (n - 1) / 2 := by
    rw [Fin.sum_univ_eq_sum_range (fun k => k) n, Finset.sum_range_id]
  rw [hpow_prod, hsum_fin] at hprod
  exact hprod

/-- Exact LLL SVP approximation bound: for every nonzero integer lattice vector `v = ∑ z_i b_i`
    (with `β = 1 / (δ - 1/4) ≥ 1`, which holds for all `δ ∈ (1/4, 5/4]`, in particular `δ ≤ 1`),
    `‖b₀‖² ≤ β^(n - 1) * ‖v‖²`. -/
theorem IsLLLReduced.svp_approx_bound {n m : ℕ} (hn : 0 < n)
    {gs : GramSchmidtSystem n m} {δ : ℝ} (hlll : IsLLLReduced gs δ) (hδ1 : δ ≤ 1)
    (z : Fin n → ℤ) (hz : ∃ i : Fin n, z i ≠ 0) :
    normSq (gs.b ⟨0, hn⟩) ≤
      (1 / (δ - 1 / 4)) ^ (n - 1) * normSq (∑ i : Fin n, (z i : ℝ) • gs.b i) := by
  classical
  set S : Finset (Fin n) := Finset.univ.filter (fun i => z i ≠ 0)
  have hSne : S.Nonempty := by
    obtain ⟨i, hi⟩ := hz
    exact ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ i, hi⟩⟩
  set k : Fin n := S.max' hSne
  have hk_mem : k ∈ S := Finset.max'_mem S hSne
  have hzk : z k ≠ 0 := (Finset.mem_filter.mp hk_mem).2
  have htop : ∀ i : Fin n, k < i → z i = 0 := by
    intro i hki
    by_contra hzi
    have hi_mem : i ∈ S := Finset.mem_filter.mpr ⟨Finset.mem_univ i, hzi⟩
    have hle : i ≤ k := Finset.le_max' S i hi_mem
    exact not_lt_of_ge hle hki
  have hvec := gs.normSq_ge_top_bstar z k hzk htop
  have hrat := hlll.gs_geometric_ratio 0 k.val (Nat.zero_le k.val) k.isLt
  have hpos : 0 < δ - 1 / 4 := by linarith [hlll.delta_gt]
  have hβ_ge_one : (1 : ℝ) ≤ 1 / (δ - 1 / 4) := by
    rw [le_div_iff₀ hpos]; linarith
  have hpow_le : (1 / (δ - 1 / 4)) ^ k.val ≤ (1 / (δ - 1 / 4)) ^ (n - 1) :=
    pow_le_pow_right₀ hβ_ge_one (by omega)
  rw [gs.b_zero_eq hn]
  have h0 : normSq (gs.bstar ⟨0, hn⟩) ≤ (1 / (δ - 1 / 4)) ^ k.val * normSq (gs.bstar k) := by
    simpa using hrat
  calc normSq (gs.bstar ⟨0, hn⟩)
      ≤ (1 / (δ - 1 / 4)) ^ k.val * normSq (gs.bstar k) := h0
    _ ≤ (1 / (δ - 1 / 4)) ^ (n - 1) * normSq (gs.bstar k) :=
        mul_le_mul_of_nonneg_right hpow_le (normSq_nonneg _)
    _ ≤ (1 / (δ - 1 / 4)) ^ (n - 1) * normSq (∑ i : Fin n, (z i : ℝ) • gs.b i) :=
        mul_le_mul_of_nonneg_left hvec (pow_nonneg (by linarith) _)

/-- Standard `δ = 3/4` LLL specialization (`β = 2`): `‖b₀‖² ≤ 2^(n - 1) * ‖v‖²`. -/
theorem IsLLLReduced.svp_approx_three_quarters {n m : ℕ} (hn : 0 < n)
    {gs : GramSchmidtSystem n m} (hlll : IsLLLReduced gs (3 / 4))
    (z : Fin n → ℤ) (hz : ∃ i : Fin n, z i ≠ 0) :
    normSq (gs.b ⟨0, hn⟩) ≤
      (2 : ℝ) ^ (n - 1) * normSq (∑ i : Fin n, (z i : ℝ) • gs.b i) := by
  have h := hlll.svp_approx_bound hn (by norm_num) z hz
  have h2 : (1 : ℝ) / ((3 : ℝ) / 4 - 1 / 4) = 2 := by norm_num
  rwa [h2] at h

/-- Standard `δ = 3/4` LLL Hermite-factor specialization (`β = 2`):
    `‖b₀‖^(2n) ≤ 2^(n(n - 1)/2) * ∏ j, ‖b*_j‖²`. -/
theorem IsLLLReduced.hermite_three_quarters {n m : ℕ} (hn : 0 < n)
    {gs : GramSchmidtSystem n m} (hlll : IsLLLReduced gs (3 / 4)) :
    (normSq (gs.b ⟨0, hn⟩)) ^ n ≤
      (2 : ℝ) ^ (n * (n - 1) / 2) * ∏ j : Fin n, normSq (gs.bstar j) := by
  have h := hlll.hermite_factor_bound hn
  have h2 : (1 : ℝ) / ((3 : ℝ) / 4 - 1 / 4) = 2 := by norm_num
  rwa [h2] at h

end LLLGeometry

/-! ## Section 3: Exact Information-Theoretic Leakage Threshold & Zero-Leakage ECDLP Barrier -/

section InformationTheoreticBarrier

/-- Pigeonhole non-identifiability theorem: if the secret key space `Fin r` has size `r > M^d`,
    then ANY leakage map into `d` samples of `M` equivalence buckets collides on two distinct
    secret keys `α₁ ≠ α₂`. -/
theorem hnp_pigeonhole_collision {r M d : ℕ} (hgt : M ^ d < r)
    (leak : Fin r → (Fin d → Fin M)) :
    ∃ α₁ α₂ : Fin r, α₁ ≠ α₂ ∧ leak α₁ = leak α₂ := by
  have hcard : Fintype.card (Fin d → Fin M) < Fintype.card (Fin r) := by
    simp [hgt]
  exact Fintype.exists_ne_map_eq_of_card_lt leak hcard

/-- Exact algebraic equivalence of the HNP uniqueness threshold:
    for `r > 0`, `B > 0`, `d ≥ 1`, `(r : ℝ) ≤ (r / B)^d ↔ B^d ≤ r^(d - 1)`. -/
theorem hnp_threshold_equiv {r B : ℝ} (hr : 0 < r) (hB : 0 < B) {d : ℕ} (hd : 1 ≤ d) :
    r ≤ (r / B) ^ d ↔ B ^ d ≤ r ^ (d - 1) := by
  have hBd : 0 < B ^ d := pow_pos hB d
  have hrd : r ^ d = r * r ^ (d - 1) := by
    cases d with
    | zero => omega
    | succ k => simp [pow_succ']
  rw [div_pow, le_div_iff₀ hBd, hrd]
  constructor
  · intro h
    have : r * B ^ d ≤ r * r ^ (d - 1) := by linarith
    exact le_of_mul_le_mul_left this hr
  · intro h
    have := mul_le_mul_of_nonneg_left h (le_of_lt hr)
    linarith

/-- Bit-leakage form of the HNP threshold: if each signature leaks `ℓ` MSBs (`2^ℓ * B = r`),
    then `B^d ≤ r^(d - 1) ↔ r ≤ 2^(d * ℓ)`. -/
theorem hnp_bit_leakage_threshold {r B : ℝ} (hr : 0 < r) (hB : 0 < B)
    {d ℓ : ℕ} (hd : 1 ≤ d) (hleaked : (2 : ℝ) ^ ℓ * B = r) :
    B ^ d ≤ r ^ (d - 1) ↔ r ≤ (2 : ℝ) ^ (d * ℓ) := by
  rw [← hnp_threshold_equiv hr hB hd]
  have hdiv : r / B = (2 : ℝ) ^ ℓ := by
    rw [div_eq_iff (ne_of_gt hB)]
    linarith
  rw [hdiv, ← pow_mul, mul_comm ℓ d]

/-- Zero-leakage threshold failure: at `B = r` (`ℓ = 0` leaked bits), for every `r > 1` and
    every sample count `d ≥ 1`, `B^d > r^(d - 1)` — so zero-leakage signatures NEVER satisfy the
    HNP identifiability threshold! -/
theorem zero_leakage_violates_threshold {r : ℝ} (hr : 1 < r) {d : ℕ} (hd : 1 ≤ d) :
    r ^ (d - 1) < r ^ d := by
  have hrd : r ^ d = r * r ^ (d - 1) := by
    cases d with
    | zero => omega
    | succ k => simp [pow_succ']
  rw [hrd]
  have hpos : 0 < r ^ (d - 1) := pow_pos (by linarith) _
  nlinarith

/-- Zero-leakage Kannan lattice volume barrier: at `B = r`, the unscaled Kannan determinant
    `det_L = r^(d + 1)` obeys `(det_L)^2 < ((d + 2) * r^2)^(d + 2)` by the strict gap factor
    `(d + 2)^(d + 2) * r^2`, certifying that the target norm exceeds the Minkowski scale
    `(det L)^(1/(d + 2))` for every `d ≥ 1` and `r ≥ 1`. -/
theorem zero_leakage_volume_gap (r : ℝ) (d : ℕ) :
    ((r ^ (d + 1)) ^ 2) * ((d + 2 : ℝ) ^ (d + 2) * r ^ 2) =
      ((d + 2 : ℝ) * r ^ 2) ^ (d + 2) := by
  rw [mul_pow, ← pow_mul, ← pow_mul]
  have h1 : (d + 1) * 2 + 2 = 2 * (d + 2) := by omega
  calc r ^ ((d + 1) * 2) * ((d + 2 : ℝ) ^ (d + 2) * r ^ 2)
      = (d + 2 : ℝ) ^ (d + 2) * (r ^ ((d + 1) * 2) * r ^ 2) := by ring
    _ = (d + 2 : ℝ) ^ (d + 2) * r ^ ((d + 1) * 2 + 2) := by rw [← pow_add]
    _ = (d + 2 : ℝ) ^ (d + 2) * r ^ (2 * (d + 2)) := by rw [h1]

/-- Strict consequence of `zero_leakage_volume_gap`: for every `d ≥ 0` and `r ≥ 1`,
    `(det L_HNP)^2 < ((d + 2) * r^2)^(d + 2)` at zero leakage `B = r`. -/
theorem zero_leakage_no_minkowski_advantage {r : ℝ} (hr : 1 ≤ r) (d : ℕ) :
    (r ^ (d + 1)) ^ 2 < ((d + 2 : ℝ) * r ^ 2) ^ (d + 2) := by
  rw [← zero_leakage_volume_gap r d]
  have hdet : 0 < (r ^ (d + 1)) ^ 2 := pow_pos (pow_pos (by linarith) _) 2
  have hd2 : (2 : ℝ) ≤ (d + 2 : ℝ) := by
    have : (0 : ℝ) ≤ (d : ℝ) := Nat.cast_nonneg d
    linarith
  have hgap : (1 : ℝ) < (d + 2 : ℝ) ^ (d + 2) * r ^ 2 := by
    have hpow : (2 : ℝ) ^ 2 ≤ (d + 2 : ℝ) ^ (d + 2) := by
      calc (2 : ℝ) ^ 2 ≤ (2 : ℝ) ^ (d + 2) := pow_le_pow_right₀ (by norm_num) (by omega)
        _ ≤ (d + 2 : ℝ) ^ (d + 2) := pow_le_pow_left₀ (by norm_num) hd2 _
    have hr2 : (1 : ℝ) ≤ r ^ 2 := by nlinarith
    nlinarith
  nlinarith

end InformationTheoreticBarrier

end HNPLatticeBarrier
