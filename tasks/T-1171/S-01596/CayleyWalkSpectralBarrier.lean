import Mathlib

/-!
# Abelian Cayley-Graph Fourier Spectrum, Welch/Alon-Boppana Floor, and Dirichlet Fixed-M Slow-Mixing Barrier for r-Adding Rho Walks

Standalone Lean 4 formalization of the exact Fourier-analytic spectral-gap and mixing theory
of `M`-branch `r`-adding Pollard/Teske walks on `ZMod r` (`r ≥ 2`, step table `S : Fin M → ZMod r`):

1. **Additive characters & exact orthogonality on `ZMod r`**:
   `charZ r k x = exp(2πi · (k·x).val / r)` satisfies `charZ_add`, `star_charZ`, `norm_charZ = 1`,
   and `∑ x : ZMod r, charZ r k x = if k = 0 then r else 0`.
2. **Cayley & `G_2`-symmetrized Markov operators**:
   `cayleyOp S` and `symCayleyOp S` are diagonalized by `charZ r k` with eigenvalues
   `cayleyEig S k = (1/M) ∑ j, charZ r k (S j)` and `Re(cayleyEig S k)`, satisfying
   `cayleyEig S 0 = 1` and `|Re(λ_k)| ≤ ‖λ_k‖ ≤ 1`.
3. **Exact Parseval identity & Welch / Abelian Alon-Boppana spectral-radius floor**:
   `∑ k, ‖λ_k(S)‖^2 = (r / M^2) · #{(i, j) : S i = S j} ≥ r / M`, yielding the unconditional
   floor `∃ k ≠ 0, (r - M) / (M · (r - 1)) ≤ ‖λ_k(S)‖^2` for all `1 ≤ M < r`.
4. **Exact `t`-step Plancherel identity & Cauchy-Schwarz TV-to-`L^2` mixing bound**:
   `∑ x, ‖P_S^t(0, x) - 1/r‖^2 = (1/r) ∑_{k ≠ 0} ‖λ_k(S)‖^(2t)` and
   `4 · TV(p, U)^2 ≤ r · L^2(p, U) ≤ (r - 1) · λ_*^(2t)`.
5. **Dirichlet simultaneous-pigeonhole fixed-`M` slow-mixing barrier**:
   Whenever `L ≥ 1` and `L^M < r`, for ANY `S : Fin M → ZMod r` there exists `k ≠ 0` such that
   every centered residue `min (k * S j).val (r - (k * S j).val) ≤ r / L`, forcing
   `1 - 2(π / L)^2 ≤ Re(λ_k(S)) ≤ ‖λ_k(S)‖` (`1 - λ_* = O(r^(-2/M))`).
6. **Random-table average second moment (Alon-Roichman `L^2` identity)**:
   For every `k ≠ 0`, `∑_{S : Fin M → ZMod r} ‖λ_k(S)‖^2 = r^M / M` (`𝔼_S[‖λ_k(S)‖^2] = 1/M`).
-/

namespace CayleyWalkSpectralBarrier

open scoped BigOperators

/-! ### Section 1: Complex Additive Characters on `ZMod r` -/

/-- Primitive `r`-th root of unity `ζ_r = exp(2πi / r)`. -/
noncomputable def zeta (r : ℕ) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I / (r : ℂ))

/-- Additive character `χ_k(x) = ζ_r^((k * x).val)` on `ZMod r`. -/
noncomputable def charZ (r : ℕ) (k x : ZMod r) : ℂ :=
  (zeta r) ^ (k * x).val

theorem zeta_pow_r {r : ℕ} [NeZero r] : (zeta r) ^ r = 1 := by
  unfold zeta
  rw [← Complex.exp_nat_mul]
  have hr : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  have h : (r : ℂ) * (2 * ↑Real.pi * Complex.I / (r : ℂ)) = 2 * ↑Real.pi * Complex.I := by
    field_simp
  rw [h, Complex.exp_two_pi_mul_I]

theorem zeta_pow_mod {r : ℕ} [NeZero r] (n : ℕ) :
    (zeta r) ^ (n % r) = (zeta r) ^ n := by
  conv_rhs => rw [← Nat.div_add_mod n r]
  rw [pow_add, pow_mul, zeta_pow_r, one_pow, one_mul]

theorem norm_zeta (r : ℕ) : ‖zeta r‖ = 1 := by
  unfold zeta
  have h : (2 * ↑Real.pi * Complex.I / (r : ℂ)) = ((2 * Real.pi / (r : ℝ) : ℝ) : ℂ) * Complex.I := by
    push_cast
    ring
  rw [h, Complex.norm_exp_ofReal_mul_I]

theorem norm_charZ (r : ℕ) (k x : ZMod r) : ‖charZ r k x‖ = 1 := by
  unfold charZ
  rw [norm_pow, norm_zeta, one_pow]

theorem charZ_zero_left {r : ℕ} [NeZero r] (x : ZMod r) : charZ r 0 x = 1 := by
  simp [charZ]

theorem charZ_zero_right {r : ℕ} [NeZero r] (k : ZMod r) : charZ r k 0 = 1 := by
  simp [charZ]

theorem charZ_comm (r : ℕ) (k x : ZMod r) : charZ r k x = charZ r x k := by
  simp [charZ, mul_comm]

theorem charZ_add {r : ℕ} [NeZero r] (k x y : ZMod r) :
    charZ r k (x + y) = charZ r k x * charZ r k y := by
  unfold charZ
  rw [mul_add, ZMod.val_add, zeta_pow_mod, pow_add]

theorem charZ_add_left {r : ℕ} [NeZero r] (k1 k2 x : ZMod r) :
    charZ r (k1 + k2) x = charZ r k1 x * charZ r k2 x := by
  rw [charZ_comm r (k1 + k2) x, charZ_add, charZ_comm r x k1, charZ_comm r x k2]

theorem star_zeta (r : ℕ) : star (zeta r) = Complex.exp (-(2 * ↑Real.pi * Complex.I / (r : ℂ))) := by
  unfold zeta
  rw [Complex.star_def, ← Complex.exp_conj]
  congr 1
  simp only [map_div₀, map_mul, map_ofNat, map_natCast, Complex.conj_ofReal, Complex.conj_I]
  ring

theorem zeta_mul_star_zeta (r : ℕ) : zeta r * star (zeta r) = 1 := by
  rw [star_zeta]
  unfold zeta
  rw [← Complex.exp_add, add_neg_cancel, Complex.exp_zero]

theorem star_charZ {r : ℕ} [NeZero r] (k x : ZMod r) :
    star (charZ r k x) = charZ r k (-x) := by
  have h1 : charZ r k x * star (charZ r k x) = 1 := by
    unfold charZ
    rw [star_pow, ← mul_pow, zeta_mul_star_zeta, one_pow]
  have h2 : charZ r k x * charZ r k (-x) = 1 := by
    rw [← charZ_add, add_neg_cancel, charZ_zero_right]
  have hne : charZ r k x ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at h1
    exact zero_ne_one h1
  exact mul_left_cancel₀ hne (h1.trans h2.symm)

theorem charZ_sub {r : ℕ} [NeZero r] (k x y : ZMod r) :
    charZ r k (x - y) = charZ r k x * star (charZ r k y) := by
  rw [sub_eq_add_neg, charZ_add, star_charZ]

theorem charZ_one_ne_one {r : ℕ} [NeZero r] {k : ZMod r} (hk : k ≠ 0) :
    charZ r k 1 ≠ 1 := by
  unfold charZ zeta
  rw [mul_one, ← Complex.exp_nat_mul]
  intro h
  rw [Complex.exp_eq_one_iff] at h
  rcases h with ⟨n, hn⟩
  have hr : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  have hpi : (2 * (Real.pi : ℂ) * Complex.I) ≠ 0 := by
    simp [Real.pi_ne_zero, Complex.I_ne_zero]
  have hrew :
      (k.val : ℂ) * (2 * ↑Real.pi * Complex.I / (r : ℂ)) =
        ((k.val : ℂ) / (r : ℂ)) * (2 * ↑Real.pi * Complex.I) := by ring
  rw [hrew] at hn
  have hdiv : (k.val : ℂ) / (r : ℂ) = (n : ℂ) := mul_right_cancel₀ hpi hn
  have hmul : (k.val : ℂ) = (n : ℂ) * (r : ℂ) := (div_eq_iff hr).mp hdiv
  have hmulZ : (k.val : ℤ) = n * (r : ℤ) := by
    exact_mod_cast hmul
  have hlt : k.val < r := k.val_lt
  have hpos : 0 < k.val := by
    by_contra h0
    have hv : k.val = 0 := by omega
    exact hk ((ZMod.val_eq_zero k).mp hv)
  have hltZ : (0 : ℤ) < (k.val : ℤ) ∧ (k.val : ℤ) < (r : ℤ) := ⟨by omega, by omega⟩
  have hdivZ : (r : ℤ) ∣ (k.val : ℤ) := ⟨n, by linarith⟩
  have hle : (r : ℤ) ≤ (k.val : ℤ) := Int.le_of_dvd hltZ.1 hdivZ
  omega

/-- Exact character orthogonality on `ZMod r`: `∑ x, χ_k(x) = r` if `k = 0`, else `0`. -/
theorem sum_charZ {r : ℕ} [NeZero r] (k : ZMod r) :
    ∑ x : ZMod r, charZ r k x = if k = 0 then (r : ℂ) else 0 := by
  split_ifs with hk
  · subst hk
    simp [charZ_zero_left, ZMod.card]
  · have hshift : charZ r k 1 * ∑ x : ZMod r, charZ r k x = ∑ x : ZMod r, charZ r k x := by
      rw [Finset.mul_sum]
      calc
        ∑ x : ZMod r, charZ r k 1 * charZ r k x
          = ∑ x : ZMod r, charZ r k (1 + x) := by
              refine Finset.sum_congr rfl (fun x _ => ?_)
              rw [charZ_add]
        _ = ∑ x : ZMod r, charZ r k x :=
              Equiv.sum_comp (Equiv.addLeft (1 : ZMod r)) (fun x => charZ r k x)
    have hmul : (charZ r k 1 - 1) * ∑ x : ZMod r, charZ r k x = 0 := by
      linear_combination hshift
    have hne : charZ r k 1 - 1 ≠ 0 := sub_ne_zero.mpr (charZ_one_ne_one hk)
    exact (mul_eq_zero.mp hmul).resolve_left hne

theorem sum_charZ_left {r : ℕ} [NeZero r] (x : ZMod r) :
    ∑ k : ZMod r, charZ r k x = if x = 0 then (r : ℂ) else 0 := by
  have h : (∑ k : ZMod r, charZ r k x) = ∑ k : ZMod r, charZ r x k :=
    Finset.sum_congr rfl (fun k _ => charZ_comm r k x)
  rw [h, sum_charZ]

/-! ### Section 2: Cayley & `G_2`-Symmetrized Walk Operators and Eigenvalues -/

/-- `M`-branch `r`-adding Cayley Markov operator `P_S f(x) = (1/M) ∑_j f(x + S j)`. -/
noncomputable def cayleyOp {r M : ℕ} (S : Fin M → ZMod r) (f : ZMod r → ℂ) (x : ZMod r) : ℂ :=
  (1 / (M : ℂ)) * ∑ j : Fin M, f (x + S j)

/-- `G_2`-symmetrized Cayley operator `Q_S f(x) = (1/(2M)) ∑_j (f(x + S j) + f(x - S j))`. -/
noncomputable def symCayleyOp {r M : ℕ} (S : Fin M → ZMod r) (f : ZMod r → ℂ) (x : ZMod r) : ℂ :=
  (1 / (2 * (M : ℂ))) * ∑ j : Fin M, (f (x + S j) + f (x - S j))

/-- Fourier eigenvalue `λ_k(S) = (1/M) ∑_j χ_k(S j)`. -/
noncomputable def cayleyEig {r M : ℕ} (S : Fin M → ZMod r) (k : ZMod r) : ℂ :=
  (1 / (M : ℂ)) * ∑ j : Fin M, charZ r k (S j)

/-- Exact Fourier diagonalization of `P_S` on `ZMod r`. -/
theorem cayleyOp_charZ {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) (k x : ZMod r) :
    cayleyOp S (charZ r k) x = cayleyEig S k * charZ r k x := by
  unfold cayleyOp cayleyEig
  have h : ∑ j : Fin M, charZ r k (x + S j) = (∑ j : Fin M, charZ r k (S j)) * charZ r k x := by
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [charZ_add, mul_comm]
  rw [h]
  ring

/-- Exact Fourier diagonalization of the `G_2`-symmetrized operator `Q_S` with real eigenvalue `Re(λ_k(S))`. -/
theorem symCayleyOp_charZ {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) (k x : ZMod r) :
    symCayleyOp S (charZ r k) x = ((cayleyEig S k).re : ℂ) * charZ r k x := by
  unfold symCayleyOp
  have h1 :
      ∑ j : Fin M, (charZ r k (x + S j) + charZ r k (x - S j)) =
        (∑ j : Fin M, (charZ r k (S j) + star (charZ r k (S j)))) * charZ r k x := by
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl (fun j _ => ?_)
    rw [charZ_add, charZ_sub]
    ring
  rw [h1]
  have h2 :
      (1 / (2 * (M : ℂ))) * ∑ j : Fin M, (charZ r k (S j) + star (charZ r k (S j))) =
        ((cayleyEig S k).re : ℂ) := by
    rw [Finset.sum_add_distrib, ← star_sum]
    have hstar : star (cayleyEig S k) = (1 / (M : ℂ)) * star (∑ j : Fin M, charZ r k (S j)) := by
      unfold cayleyEig
      simp
    have hre : ((cayleyEig S k).re : ℂ) = (cayleyEig S k + star (cayleyEig S k)) / 2 := by
      rw [Complex.star_def, Complex.add_conj]
      push_cast
      ring
    rw [hre, hstar]
    unfold cayleyEig
    ring
  calc
    (1 / (2 * (M : ℂ))) *
        ((∑ j : Fin M, (charZ r k (S j) + star (charZ r k (S j)))) * charZ r k x)
      = ((1 / (2 * (M : ℂ))) * ∑ j : Fin M, (charZ r k (S j) + star (charZ r k (S j)))) *
          charZ r k x := by ring
    _ = ((cayleyEig S k).re : ℂ) * charZ r k x := by rw [h2]

theorem cayleyEig_zero {r M : ℕ} [NeZero r] (hM : M ≠ 0) (S : Fin M → ZMod r) :
    cayleyEig S 0 = 1 := by
  unfold cayleyEig
  simp [charZ_zero_left, hM]

theorem norm_cayleyEig_le_one {r M : ℕ} (hM : 1 ≤ M) (S : Fin M → ZMod r) (k : ZMod r) :
    ‖cayleyEig S k‖ ≤ 1 := by
  unfold cayleyEig
  rw [norm_mul, norm_div, norm_one, Complex.norm_natCast]
  have hsum : ‖∑ j : Fin M, charZ r k (S j)‖ ≤ (M : ℝ) := by
    calc
      ‖∑ j : Fin M, charZ r k (S j)‖ ≤ ∑ j : Fin M, ‖charZ r k (S j)‖ := norm_sum_le _ _
      _ = ∑ _j : Fin M, (1 : ℝ) := Finset.sum_congr rfl (fun j _ => norm_charZ r k (S j))
      _ = (M : ℝ) := by simp
  have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (by omega : 0 < M)
  rw [one_div, inv_mul_le_iff₀ hMpos]
  linarith

theorem abs_symCayleyEig_le_norm {r M : ℕ} (S : Fin M → ZMod r) (k : ZMod r) :
    |(cayleyEig S k).re| ≤ ‖cayleyEig S k‖ :=
  Complex.abs_re_le_norm (cayleyEig S k)

/-! ### Section 3: Exact Parseval Identity & Unconditional Welch / Alon-Boppana Floor -/

/-- Exact norm-squared expansion of `λ_k(S)` as a double sum of characters. -/
theorem norm_sq_cayleyEig_eq {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) (k : ZMod r) :
    ((‖cayleyEig S k‖ ^ 2 : ℝ) : ℂ) =
      (1 / ((M : ℂ) ^ 2)) * ∑ i : Fin M, ∑ j : Fin M, charZ r k (S i - S j) := by
  have hsq : ((‖cayleyEig S k‖ ^ 2 : ℝ) : ℂ) = cayleyEig S k * star (cayleyEig S k) := by
    rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]
  rw [hsq]
  unfold cayleyEig
  simp only [star_mul', star_div₀, star_one, Complex.star_def, map_natCast, star_sum]
  rw [show (1 / (M : ℂ)) * (∑ i : Fin M, charZ r k (S i)) *
        ((1 / (M : ℂ)) * ∑ j : Fin M, (starRingEnd ℂ) (charZ r k (S j))) =
      (1 / ((M : ℂ) ^ 2)) * ((∑ i : Fin M, charZ r k (S i)) *
        (∑ j : Fin M, star (charZ r k (S j)))) by simp [Complex.star_def]; ring]
  congr 1
  rw [Finset.sum_mul_sum]
  refine Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j _ => ?_))
  rw [charZ_sub]

/-- Collision count `#{(i, j) : S i = S j}` of a step multiset `S : Fin M → ZMod r`. -/
def stepCollisionCount {r M : ℕ} (S : Fin M → ZMod r) : ℕ :=
  (Finset.univ.filter (fun p : Fin M × Fin M => S p.1 = S p.2)).card

theorem stepCollisionCount_ge_M {r M : ℕ} (S : Fin M → ZMod r) :
    M ≤ stepCollisionCount S := by
  unfold stepCollisionCount
  have hsub : (Finset.univ.image (fun i : Fin M => (i, i))) ⊆
      Finset.univ.filter (fun p : Fin M × Fin M => S p.1 = S p.2) := by
    intro p hp
    rcases Finset.mem_image.mp hp with ⟨i, _, rfl⟩
    simp
  have hcard : (Finset.univ.image (fun i : Fin M => (i, i))).card = M := by
    rw [Finset.card_image_of_injective _ (fun a b h => by simpa using h)]
    simp
  linarith [Finset.card_le_card hsub]

/-- Exact Parseval identity: `∑_{k ∈ Z/rZ} ‖λ_k(S)‖^2 = (r / M^2) · #{(i, j) : S i = S j}`. -/
theorem parseval_cayleyEig {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) :
    ∑ k : ZMod r, ‖cayleyEig S k‖ ^ 2 =
      ((r : ℝ) / ((M : ℝ) ^ 2)) * (stepCollisionCount S : ℝ) := by
  have hC : ((∑ k : ZMod r, ‖cayleyEig S k‖ ^ 2 : ℝ) : ℂ) =
      (((r : ℝ) / ((M : ℝ) ^ 2)) * (stepCollisionCount S : ℝ) : ℂ) := by
    rw [Complex.ofReal_sum]
    calc
      ∑ k : ZMod r, ((‖cayleyEig S k‖ ^ 2 : ℝ) : ℂ)
        = ∑ k : ZMod r, ((1 / ((M : ℂ) ^ 2)) * ∑ i : Fin M, ∑ j : Fin M, charZ r k (S i - S j)) :=
            Finset.sum_congr rfl (fun k _ => norm_sq_cayleyEig_eq S k)
      _ = (1 / ((M : ℂ) ^ 2)) * ∑ k : ZMod r, ∑ i : Fin M, ∑ j : Fin M, charZ r k (S i - S j) := by
            rw [Finset.mul_sum]
      _ = (1 / ((M : ℂ) ^ 2)) * ∑ i : Fin M, ∑ j : Fin M, ∑ k : ZMod r, charZ r k (S i - S j) := by
            congr 1
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl (fun i _ => Finset.sum_comm)
      _ = (1 / ((M : ℂ) ^ 2)) * ∑ i : Fin M, ∑ j : Fin M, (if S i = S j then (r : ℂ) else 0) := by
            congr 1
            refine Finset.sum_congr rfl (fun i _ => Finset.sum_congr rfl (fun j _ => ?_))
            rw [sum_charZ_left]
            simp only [sub_eq_zero]
      _ = (1 / ((M : ℂ) ^ 2)) * ((stepCollisionCount S : ℂ) * (r : ℂ)) := by
            congr 1
            rw [← Finset.sum_product']
            simp [stepCollisionCount, Finset.sum_ite]
      _ = (((r : ℝ) / ((M : ℝ) ^ 2)) * (stepCollisionCount S : ℝ) : ℂ) := by
            push_cast
            ring
  exact_mod_cast hC

/-- Unconditional Parseval lower bound `∑ k, ‖λ_k(S)‖^2 ≥ r / M`. -/
theorem parseval_cayleyEig_ge {r M : ℕ} [NeZero r] (hM : 1 ≤ M) (S : Fin M → ZMod r) :
    (r : ℝ) / (M : ℝ) ≤ ∑ k : ZMod r, ‖cayleyEig S k‖ ^ 2 := by
  rw [parseval_cayleyEig]
  have hcol : (M : ℝ) ≤ (stepCollisionCount S : ℝ) := by
    exact_mod_cast stepCollisionCount_ge_M S
  have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (by omega : 0 < M)
  have hfac : 0 ≤ (r : ℝ) / ((M : ℝ) ^ 2) := by positivity
  calc
    (r : ℝ) / (M : ℝ) = ((r : ℝ) / ((M : ℝ) ^ 2)) * (M : ℝ) := by field_simp
    _ ≤ ((r : ℝ) / ((M : ℝ) ^ 2)) * (stepCollisionCount S : ℝ) :=
      mul_le_mul_of_nonneg_left hcol hfac

/-- Nonzero-frequency sum lower bound `∑_{k ≠ 0} ‖λ_k(S)‖^2 ≥ (r - M) / M`. -/
theorem sum_nonzero_cayleyEig_sq_ge {r M : ℕ} [NeZero r] (hM : 1 ≤ M) (S : Fin M → ZMod r) :
    ((r : ℝ) - (M : ℝ)) / (M : ℝ) ≤ ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ 2 := by
  have htot := parseval_cayleyEig_ge hM S
  have hsplit :
      ∑ k : ZMod r, ‖cayleyEig S k‖ ^ 2 =
        ‖cayleyEig S 0‖ ^ 2 + ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ 2 :=
    (Finset.add_sum_erase _ _ (Finset.mem_univ (0 : ZMod r))).symm
  have h0 : ‖cayleyEig S 0‖ ^ 2 = 1 := by
    rw [cayleyEig_zero (by omega), norm_one, one_pow]
  have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (by omega : 0 < M)
  have hsub : ((r : ℝ) - (M : ℝ)) / (M : ℝ) = (r : ℝ) / (M : ℝ) - 1 := by field_simp
  linarith

/-- **Unconditional Welch / Abelian Alon-Boppana Spectral-Radius Floor**:
    for any `1 ≤ M < r` and any `M`-branch step table `S`, any upper bound `B` on
    `‖λ_k(S)‖^2` (`k ≠ 0`) must satisfy `(r - M) / (M · (r - 1)) ≤ B`. -/
theorem welch_alon_boppana_floor {r M : ℕ} [NeZero r]
    (hM : 1 ≤ M) (hr : 2 ≤ r) (S : Fin M → ZMod r) (B : ℝ)
    (hB : ∀ k : ZMod r, k ≠ 0 → ‖cayleyEig S k‖ ^ 2 ≤ B) :
    ((r : ℝ) - (M : ℝ)) / ((M : ℝ) * ((r : ℝ) - 1)) ≤ B := by
  have hsum := sum_nonzero_cayleyEig_sq_ge hM S
  have hcard : (Finset.univ.erase (0 : ZMod r)).card = r - 1 := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]
  have hub : ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ 2 ≤ ((r - 1 : ℕ) : ℝ) * B := by
    calc
      ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ 2
        ≤ ∑ _k ∈ Finset.univ.erase (0 : ZMod r), B := by
            refine Finset.sum_le_sum (fun k hk => hB k (Finset.mem_erase.mp hk).1)
      _ = ((r - 1 : ℕ) : ℝ) * B := by simp [hcard]
  have hr1 : ((r - 1 : ℕ) : ℝ) = (r : ℝ) - 1 := by
    rw [Nat.cast_sub (by omega), Nat.cast_one]
  rw [hr1] at hub
  have hr1_pos : (0 : ℝ) < (r : ℝ) - 1 := by
    have : (2 : ℝ) ≤ (r : ℝ) := by exact_mod_cast hr
    linarith
  have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (by omega : 0 < M)
  have hle : ((r : ℝ) - (M : ℝ)) / (M : ℝ) ≤ ((r : ℝ) - 1) * B := le_trans hsum hub
  rw [div_le_iff₀ (mul_pos hMpos hr1_pos)]
  have hle' : (r : ℝ) - (M : ℝ) ≤ (M : ℝ) * (((r : ℝ) - 1) * B) := by
    rwa [div_le_iff₀ hMpos, mul_comm] at hle
  linarith

/-- Existence version of the Welch / Abelian Alon-Boppana floor:
    there exists a nonzero frequency `k ≠ 0` with `‖λ_k(S)‖^2 ≥ (r - M) / (M · (r - 1))`. -/
theorem exists_welch_eigenvalue {r M : ℕ} [NeZero r]
    (hM : 1 ≤ M) (hr : 2 ≤ r) (S : Fin M → ZMod r) :
    ∃ k : ZMod r, k ≠ 0 ∧ ((r : ℝ) - (M : ℝ)) / ((M : ℝ) * ((r : ℝ) - 1)) ≤ ‖cayleyEig S k‖ ^ 2 := by
  by_contra h
  push Not at h
  have hne : (Finset.univ.erase (0 : ZMod r)).Nonempty := by
    rw [← Finset.card_pos, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]
    omega
  obtain ⟨k0, hk0_mem, hk0_max⟩ :=
    Finset.exists_max_image (Finset.univ.erase (0 : ZMod r)) (fun k => ‖cayleyEig S k‖ ^ 2) hne
  have hk0_ne : k0 ≠ 0 := (Finset.mem_erase.mp hk0_mem).1
  have hfloor := welch_alon_boppana_floor hM hr S (‖cayleyEig S k0‖ ^ 2) (fun k hk =>
    hk0_max k (Finset.mem_erase.mpr ⟨hk, Finset.mem_univ k⟩))
  linarith [h k0 hk0_ne]

/-! ### Section 4: Exact `t`-Step Plancherel Identity & Cauchy-Schwarz TV-to-`L^2` Mixing Bound -/

/-- Total-variation distance `TV(p, U) = (1/2) ∑_x |p(x) - 1/r|`. -/
noncomputable def tvDist {r : ℕ} [NeZero r] (p : ZMod r → ℝ) : ℝ :=
  (1 / 2) * ∑ x : ZMod r, |p x - 1 / (r : ℝ)|

/-- Squared `L^2` distance `‖p - U‖_2^2 = ∑_x (p(x) - 1/r)^2`. -/
noncomputable def l2Sq {r : ℕ} [NeZero r] (p : ZMod r → ℝ) : ℝ :=
  ∑ x : ZMod r, (p x - 1 / (r : ℝ)) ^ 2

/-- Cauchy-Schwarz TV-to-`L^2` mixing bound: `4 · TV(p, U)^2 ≤ r · ‖p - U‖_2^2`. -/
theorem four_tvDist_sq_le_r_l2Sq {r : ℕ} [NeZero r] (p : ZMod r → ℝ) :
    4 * (tvDist p) ^ 2 ≤ (r : ℝ) * l2Sq p := by
  unfold tvDist l2Sq
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (ZMod r))
    (fun _ => (1 : ℝ)) (fun x => |p x - 1 / (r : ℝ)|)
  simp only [one_mul, one_pow, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul,
    mul_one, sq_abs] at hcs
  nlinarith

/-- Explicit `t`-step distribution from `0` via Fourier inversion:
    `P_S^t(0, x) = (1/r) ∑_k λ_k(S)^t · χ_k(-x)`. -/
noncomputable def cayleyDist {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) (t : ℕ) (x : ZMod r) : ℂ :=
  (1 / (r : ℂ)) * ∑ k : ZMod r, (cayleyEig S k) ^ t * charZ r k (-x)

theorem cayleyDist_zero {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) (x : ZMod r) :
    cayleyDist S 0 x = if x = 0 then 1 else 0 := by
  unfold cayleyDist
  simp only [pow_zero, one_mul, sum_charZ_left, neg_eq_zero]
  have hr : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
  split_ifs <;> simp [hr]

theorem cayleyDist_succ {r M : ℕ} [NeZero r] (S : Fin M → ZMod r) (t : ℕ) (x : ZMod r) :
    cayleyDist S (t + 1) x = (1 / (M : ℂ)) * ∑ j : Fin M, cayleyDist S t (x - S j) := by
  unfold cayleyDist
  have h :
      ∑ j : Fin M, ((1 / (r : ℂ)) * ∑ k : ZMod r, cayleyEig S k ^ t * charZ r k (-(x - S j))) =
        (1 / (r : ℂ)) * ∑ k : ZMod r,
          (cayleyEig S k ^ t * (∑ j : Fin M, charZ r k (S j))) * charZ r k (-x) := by
    rw [← Finset.mul_sum]
    congr 1
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl (fun k _ => ?_)
    have hinner :
        ∑ j : Fin M, cayleyEig S k ^ t * charZ r k (-(x - S j)) =
          cayleyEig S k ^ t * (∑ j : Fin M, charZ r k (S j)) * charZ r k (-x) := by
      rw [Finset.mul_sum, Finset.sum_mul]
      refine Finset.sum_congr rfl (fun j _ => ?_)
      have hneg : -(x - S j) = S j + (-x) := by ring
      rw [hneg, charZ_add]
      ring
    exact hinner
  rw [h, ← mul_assoc, mul_comm (1 / (M : ℂ)) (1 / (r : ℂ)), mul_assoc]
  congr 1
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl (fun k _ => ?_)
  unfold cayleyEig
  rw [pow_succ]
  ring

/-- Exact `t`-step Plancherel identity:
    `∑ x, ‖P_S^t(0, x) - 1/r‖^2 = (1/r) ∑_{k ≠ 0} ‖λ_k(S)‖^(2t)`. -/
theorem plancherel_cayleyDist {r M : ℕ} [NeZero r] (hM : M ≠ 0) (S : Fin M → ZMod r) (t : ℕ) :
    ∑ x : ZMod r, ‖cayleyDist S t x - 1 / (r : ℂ)‖ ^ 2 =
      (1 / (r : ℝ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ (2 * t) := by
  have hdiff : ∀ x : ZMod r,
      cayleyDist S t x - 1 / (r : ℂ) =
        (1 / (r : ℂ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r),
          (cayleyEig S k) ^ t * charZ r k (-x) := by
    intro x
    unfold cayleyDist
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ (0 : ZMod r))]
    rw [cayleyEig_zero hM, one_pow, charZ_zero_left, one_mul]
    ring
  have hC :
      ((∑ x : ZMod r, ‖cayleyDist S t x - 1 / (r : ℂ)‖ ^ 2 : ℝ) : ℂ) =
        (((1 / (r : ℝ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ (2 * t) : ℝ) : ℂ) := by
    rw [Complex.ofReal_sum, Complex.ofReal_mul, Complex.ofReal_sum]
    simp only [Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_natCast]
    have hr : (r : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
    have hexpand : ∀ x : ZMod r,
        ((‖cayleyDist S t x - 1 / (r : ℂ)‖ ^ 2 : ℝ) : ℂ) =
          (1 / ((r : ℂ) ^ 2)) *
            ∑ k1 ∈ Finset.univ.erase (0 : ZMod r),
              ∑ k2 ∈ Finset.univ.erase (0 : ZMod r),
                (cayleyEig S k1) ^ t * star ((cayleyEig S k2) ^ t) * charZ r (k2 - k1) x := by
      intro x
      rw [hdiff x]
      have hsq : ((‖(1 / (r : ℂ)) *
          ∑ k ∈ Finset.univ.erase (0 : ZMod r), cayleyEig S k ^ t * charZ r k (-x)‖ ^ 2 : ℝ) : ℂ) =
          ((1 / (r : ℂ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r), cayleyEig S k ^ t * charZ r k (-x)) *
          star ((1 / (r : ℂ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r), cayleyEig S k ^ t * charZ r k (-x)) := by
        rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq]
      rw [hsq]
      simp only [star_mul', star_div₀, star_one, Complex.star_def, map_natCast, star_sum]
      rw [show (1 / (r : ℂ)) *
            (∑ k1 ∈ Finset.univ.erase (0 : ZMod r), cayleyEig S k1 ^ t * charZ r k1 (-x)) *
            ((1 / (r : ℂ)) * ∑ k2 ∈ Finset.univ.erase (0 : ZMod r),
              (starRingEnd ℂ) (cayleyEig S k2 ^ t) * (starRingEnd ℂ) (charZ r k2 (-x))) =
          (1 / ((r : ℂ) ^ 2)) *
            ((∑ k1 ∈ Finset.univ.erase (0 : ZMod r), cayleyEig S k1 ^ t * charZ r k1 (-x)) *
             (∑ k2 ∈ Finset.univ.erase (0 : ZMod r),
               star (cayleyEig S k2 ^ t) * star (charZ r k2 (-x)))) by simp [Complex.star_def]; ring]
      congr 1
      rw [Finset.sum_mul_sum]
      refine Finset.sum_congr rfl (fun k1 _ => Finset.sum_congr rfl (fun k2 _ => ?_))
      have hch : charZ r k1 (-x) * star (charZ r k2 (-x)) = charZ r (k2 - k1) x := by
        have h1 : charZ r k1 (-x) = charZ r (-k1) x := by
          unfold charZ
          rw [mul_neg, ← neg_mul]
        rw [h1, star_charZ, neg_neg, ← charZ_add_left]
        congr 1
        ring
      calc
        cayleyEig S k1 ^ t * charZ r k1 (-x) * (star (cayleyEig S k2 ^ t) * star (charZ r k2 (-x)))
          = cayleyEig S k1 ^ t * star (cayleyEig S k2 ^ t) *
              (charZ r k1 (-x) * star (charZ r k2 (-x))) := by ring
        _ = cayleyEig S k1 ^ t * star (cayleyEig S k2 ^ t) * charZ r (k2 - k1) x := by rw [hch]
    calc
      ∑ x : ZMod r, ((‖cayleyDist S t x - 1 / (r : ℂ)‖ ^ 2 : ℝ) : ℂ)
        = (1 / ((r : ℂ) ^ 2)) *
            ∑ x : ZMod r, ∑ k1 ∈ Finset.univ.erase (0 : ZMod r),
              ∑ k2 ∈ Finset.univ.erase (0 : ZMod r),
                cayleyEig S k1 ^ t * star (cayleyEig S k2 ^ t) * charZ r (k2 - k1) x := by
            rw [Finset.mul_sum]
            exact Finset.sum_congr rfl (fun x _ => hexpand x)
      _ = (1 / ((r : ℂ) ^ 2)) *
            ∑ k1 ∈ Finset.univ.erase (0 : ZMod r),
              ∑ k2 ∈ Finset.univ.erase (0 : ZMod r),
                (cayleyEig S k1 ^ t * star (cayleyEig S k2 ^ t)) *
                  ∑ x : ZMod r, charZ r (k2 - k1) x := by
            congr 1
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl (fun k1 _ => ?_)
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl (fun k2 _ => ?_)
            rw [Finset.mul_sum]
      _ = (1 / ((r : ℂ) ^ 2)) *
            ∑ k1 ∈ Finset.univ.erase (0 : ZMod r),
              (cayleyEig S k1 ^ t * star (cayleyEig S k1 ^ t)) * (r : ℂ) := by
            congr 1
            refine Finset.sum_congr rfl (fun k1 hk1 => ?_)
            have hinner :
                ∑ k2 ∈ Finset.univ.erase (0 : ZMod r),
                  cayleyEig S k1 ^ t * star (cayleyEig S k2 ^ t) *
                    ∑ x : ZMod r, charZ r (k2 - k1) x =
                  cayleyEig S k1 ^ t * star (cayleyEig S k1 ^ t) * (r : ℂ) := by
              rw [Finset.sum_eq_single k1]
              · rw [sub_self, sum_charZ, if_pos rfl]
              · intro k2 _ hne
                rw [sum_charZ, if_neg (sub_ne_zero.mpr hne), mul_zero]
              · intro hnot
                exact absurd hk1 hnot
            exact hinner
      _ = (1 / (r : ℂ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r), ((‖cayleyEig S k‖ ^ (2 * t) : ℝ) : ℂ) := by
            rw [← Finset.sum_mul, show (1 / ((r : ℂ) ^ 2)) *
              ((∑ k1 ∈ Finset.univ.erase (0 : ZMod r),
                cayleyEig S k1 ^ t * star (cayleyEig S k1 ^ t)) * (r : ℂ)) =
              (1 / (r : ℂ)) * ∑ k1 ∈ Finset.univ.erase (0 : ZMod r),
                cayleyEig S k1 ^ t * star (cayleyEig S k1 ^ t) by field_simp]
            congr 1
            refine Finset.sum_congr rfl (fun k _ => ?_)
            rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq, norm_pow,
                ← pow_mul, mul_comm t 2]
  exact_mod_cast hC

/-- Spectral-gap `L^2` decay bound: if `‖λ_k(S)‖ ≤ lamStar` for all `k ≠ 0`, then
    `∑ x, ‖P_S^t(0, x) - 1/r‖^2 ≤ ((r - 1) / r) · lamStar^(2t)`. -/
theorem plancherel_spectral_decay {r M : ℕ} [NeZero r] (hM : M ≠ 0)
    (S : Fin M → ZMod r) (t : ℕ) (lamStar : ℝ)
    (hB : ∀ k : ZMod r, k ≠ 0 → ‖cayleyEig S k‖ ≤ lamStar) :
    ∑ x : ZMod r, ‖cayleyDist S t x - 1 / (r : ℂ)‖ ^ 2 ≤
      (((r - 1 : ℕ) : ℝ) / (r : ℝ)) * lamStar ^ (2 * t) := by
  rw [plancherel_cayleyDist hM S t]
  have hcard : (Finset.univ.erase (0 : ZMod r)).card = r - 1 := by
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]
  have hsum : ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ (2 * t) ≤
      ((r - 1 : ℕ) : ℝ) * lamStar ^ (2 * t) := by
    calc
      ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ (2 * t)
        ≤ ∑ _k ∈ Finset.univ.erase (0 : ZMod r), lamStar ^ (2 * t) := by
            refine Finset.sum_le_sum (fun k hk => ?_)
            exact pow_le_pow_left₀ (norm_nonneg _) (hB k (Finset.mem_erase.mp hk).1) (2 * t)
      _ = ((r - 1 : ℕ) : ℝ) * lamStar ^ (2 * t) := by simp [hcard]
  have hrinv : 0 ≤ (1 / (r : ℝ)) := by positivity
  calc
    (1 / (r : ℝ)) * ∑ k ∈ Finset.univ.erase (0 : ZMod r), ‖cayleyEig S k‖ ^ (2 * t)
      ≤ (1 / (r : ℝ)) * (((r - 1 : ℕ) : ℝ) * lamStar ^ (2 * t)) :=
        mul_le_mul_of_nonneg_left hsum hrinv
    _ = (((r - 1 : ℕ) : ℝ) / (r : ℝ)) * lamStar ^ (2 * t) := by ring

/-! ### Section 5: Dirichlet Simultaneous-Pigeonhole Fixed-`M` Slow-Mixing Barrier -/

/-- Centered modular distance `min(x.val, r - x.val)` of `x ∈ ZMod r` from `0`. -/
def centeredDist (r : ℕ) (x : ZMod r) : ℕ := min x.val (r - x.val)

/-- **Dirichlet Simultaneous-Pigeonhole Fixed-`M` Obstruction**:
    whenever `L ≥ 1` and `L^M < r`, for ANY `M`-element step table `S : Fin M → ZMod r`
    there exists a nonzero frequency `k ≠ 0` such that EVERY `k · S j` lies within
    centered distance `≤ r / L` of `0` (in fact `≤ (r - 1) / L`). -/
theorem dirichlet_fixed_M_pigeonhole {r M L : ℕ} [NeZero r]
    (hL : 1 ≤ L) (hLM : L ^ M < r) (S : Fin M → ZMod r) :
    ∃ k : ZMod r, k ≠ 0 ∧ ∀ j : Fin M, centeredDist r (k * S j) ≤ r / L := by
  have hr_pos : 0 < r := Nat.pos_of_ne_zero (NeZero.ne r)
  let bucket : Fin (L ^ M + 1) → (Fin M → Fin L) := fun i j =>
    ⟨(((i.val : ZMod r) * S j).val * L) / r, by
      have hlt : ((i.val : ZMod r) * S j).val < r := ZMod.val_lt _
      exact (Nat.div_lt_iff_lt_mul hr_pos).mpr (by nlinarith)⟩
  have hcard : Fintype.card (Fin M → Fin L) < Fintype.card (Fin (L ^ M + 1)) := by
    simp
  obtain ⟨i1, i2, hne, heq⟩ := Fintype.exists_ne_map_eq_of_card_lt bucket hcard
  have hlt_or : i1.val < i2.val ∨ i2.val < i1.val :=
    lt_or_gt_of_ne (fun h => hne (Fin.ext h))
  -- Without loss of generality extract (lo, hi) with lo < hi and bucket lo = bucket hi
  obtain ⟨lo, hi, hlo_lt, hbeq⟩ :
      ∃ lo hi : Fin (L ^ M + 1), lo.val < hi.val ∧ bucket lo = bucket hi := by
    rcases hlt_or with h | h
    · exact ⟨i1, i2, h, heq⟩
    · exact ⟨i2, i1, h, heq.symm⟩
  let kn : ℕ := hi.val - lo.val
  have hkn_pos : 0 < kn := by omega
  have hkn_lt : kn < r := by
    have hhi : hi.val ≤ L ^ M := Nat.lt_succ_iff.mp hi.isLt
    omega
  refine ⟨(kn : ZMod r), ?_, ?_⟩
  · intro hk0
    have hv : ((kn : ZMod r)).val = 0 := (ZMod.val_eq_zero _).mpr hk0
    rw [ZMod.val_natCast, Nat.mod_eq_of_lt hkn_lt] at hv
    omega
  · intro j
    have hbj : ((((lo.val : ZMod r) * S j).val * L) / r) =
        ((((hi.val : ZMod r) * S j).val * L) / r) := by
      have := congrArg (fun f => (f j).val) hbeq
      exact this
    set u := ((lo.val : ZMod r) * S j).val
    set v := ((hi.val : ZMod r) * S j).val
    have hu_lt : u < r := ZMod.val_lt _
    have hv_lt : v < r := ZMod.val_lt _
    -- From u*L / r = v*L / r = q, both u*L and v*L lie in [q*r, (q+1)*r), so |v - u| * L < r
    set q := (u * L) / r
    have hu_lo : q * r ≤ u * L := Nat.div_mul_le_self (u * L) r
    have hu_hi : u * L < (q + 1) * r := by
      have h1 := Nat.lt_div_mul_add hr_pos (a := u * L)
      have h2 : (u * L) / r = q := rfl
      rw [h2] at h1
      linarith
    have hv_lo : q * r ≤ v * L := by
      have h1 : (v * L) / r * r ≤ v * L := Nat.div_mul_le_self (v * L) r
      rw [← hbj] at h1
      exact h1
    have hv_hi : v * L < (q + 1) * r := by
      have h1 := Nat.lt_div_mul_add hr_pos (a := v * L)
      rw [← hbj] at h1
      linarith
    have hdiff_zmod : (kn : ZMod r) * S j = (hi.val : ZMod r) * S j - (lo.val : ZMod r) * S j := by
      have hcast : (kn : ZMod r) = (hi.val : ZMod r) - (lo.val : ZMod r) := by
        have hnat : hi.val = kn + lo.val := by omega
        have hz : ((hi.val : ℕ) : ZMod r) = ((kn + lo.val : ℕ) : ZMod r) := congrArg Nat.cast hnat
        rw [Nat.cast_add] at hz
        linear_combination -hz
      rw [hcast, sub_mul]
    rw [hdiff_zmod]
    unfold centeredDist
    by_cases huv : u ≤ v
    · have hval : (((hi.val : ZMod r) * S j - (lo.val : ZMod r) * S j).val) = v - u := by
        have hsub : ((v - u : ℕ) : ZMod r) = (hi.val : ZMod r) * S j - (lo.val : ZMod r) * S j := by
          rw [Nat.cast_sub huv, ZMod.natCast_zmod_val, ZMod.natCast_zmod_val]
        rw [← hsub, ZMod.val_natCast, Nat.mod_eq_of_lt (by omega)]
      rw [hval]
      have hmul : (v - u) * L ≤ r := by
        have h1 : v * L - u * L < r := by
          have : (q + 1) * r = q * r + r := by ring
          omega
        rw [Nat.sub_mul]
        omega
      exact le_trans (min_le_left _ _) ((Nat.le_div_iff_mul_le (by omega : 0 < L)).mpr hmul)
    · have hvu : v < u := by omega
      have hval : (((hi.val : ZMod r) * S j - (lo.val : ZMod r) * S j).val) = r - (u - v) := by
        have hsub : ((r - (u - v) : ℕ) : ZMod r) =
            (hi.val : ZMod r) * S j - (lo.val : ZMod r) * S j := by
          rw [Nat.cast_sub (by omega), ZMod.natCast_self, zero_sub,
              Nat.cast_sub (by omega), ZMod.natCast_zmod_val, ZMod.natCast_zmod_val]
          ring
        rw [← hsub, ZMod.val_natCast, Nat.mod_eq_of_lt (by omega)]
      rw [hval]
      have hcomp : r - (r - (u - v)) = u - v := by omega
      rw [hcomp]
      have hmul : (u - v) * L ≤ r := by
        have h1 : u * L - v * L < r := by
          have : (q + 1) * r = q * r + r := by ring
          omega
        rw [Nat.sub_mul]
        omega
      exact le_trans (min_le_right _ _) ((Nat.le_div_iff_mul_le (by omega : 0 < L)).mpr hmul)

/-- Real part of `charZ r k x` equals `cos(2π · centeredDist(k·x) / r)`. -/
theorem re_charZ_eq_cos_centeredDist {r : ℕ} [NeZero r] (k x : ZMod r) :
    (charZ r k x).re = Real.cos (2 * Real.pi * (centeredDist r (k * x) : ℝ) / (r : ℝ)) := by
  unfold charZ zeta
  rw [← Complex.exp_nat_mul]
  have harg :
      ((k * x).val : ℂ) * (2 * ↑Real.pi * Complex.I / (r : ℂ)) =
        ((2 * Real.pi * ((k * x).val : ℝ) / (r : ℝ) : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [harg, Complex.exp_ofReal_mul_I_re]
  unfold centeredDist
  by_cases hle : (k * x).val ≤ r - (k * x).val
  · rw [min_eq_left hle]
  · rw [min_eq_right (le_of_not_ge hle)]
    have hlt : (k * x).val < r := ZMod.val_lt _
    have hr : (r : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne r)
    have hsub :
        2 * Real.pi * ((r - (k * x).val : ℕ) : ℝ) / (r : ℝ) =
          2 * Real.pi - 2 * Real.pi * ((k * x).val : ℝ) / (r : ℝ) := by
      rw [Nat.cast_sub (le_of_lt hlt)]
      field_simp
    rw [hsub, Real.cos_two_pi_sub]

/-- **Dirichlet Spectral-Gap Corollary**:
    whenever `L ≥ 1` and `L^M < r`, there exists `k ≠ 0` with
    `1 - 2 · (π / L)^2 ≤ Re(λ_k(S)) ≤ ‖λ_k(S)‖`, forcing `1 - λ_* = O(r^(-2/M))`. -/
theorem dirichlet_spectral_gap_upper_bound {r M L : ℕ} [NeZero r]
    (hM : 1 ≤ M) (hL : 1 ≤ L) (hLM : L ^ M < r) (S : Fin M → ZMod r) :
    ∃ k : ZMod r, k ≠ 0 ∧
      1 - 2 * (Real.pi / (L : ℝ)) ^ 2 ≤ (cayleyEig S k).re ∧
      1 - 2 * (Real.pi / (L : ℝ)) ^ 2 ≤ ‖cayleyEig S k‖ := by
  obtain ⟨k, hk0, hdist⟩ := dirichlet_fixed_M_pigeonhole hL hLM S
  refine ⟨k, hk0, ?_, ?_⟩
  · have hre_eig :
        (cayleyEig S k).re = (1 / (M : ℝ)) * ∑ j : Fin M, (charZ r k (S j)).re := by
      unfold cayleyEig
      have h1 : (1 / (M : ℂ)) = ((1 / (M : ℝ) : ℝ) : ℂ) := by push_cast; rfl
      rw [h1, Complex.re_ofReal_mul, Complex.re_sum]
    rw [hre_eig]
    have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (by omega : 0 < M)
    have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast (by omega : 0 < L)
    have hrpos : (0 : ℝ) < (r : ℝ) := by exact_mod_cast (Nat.pos_of_ne_zero (NeZero.ne r))
    have hterm : ∀ j : Fin M, 1 - 2 * (Real.pi / (L : ℝ)) ^ 2 ≤ (charZ r k (S j)).re := by
      intro j
      rw [re_charZ_eq_cos_centeredDist]
      set θ := 2 * Real.pi * (centeredDist r (k * S j) : ℝ) / (r : ℝ)
      have hcos : 1 - θ ^ 2 / 2 ≤ Real.cos θ := Real.one_sub_sq_div_two_le_cos
      have hd : (centeredDist r (k * S j) : ℝ) ≤ (r : ℝ) / (L : ℝ) := by
        have h1 : centeredDist r (k * S j) * L ≤ r :=
          (Nat.le_div_iff_mul_le (by omega : 0 < L)).mp (hdist j)
        have h1R : (centeredDist r (k * S j) : ℝ) * (L : ℝ) ≤ (r : ℝ) := by exact_mod_cast h1
        exact (le_div_iff₀ hLpos).mpr h1R
      have hθ_nonneg : 0 ≤ θ := by positivity
      have hθ_le : θ ≤ 2 * Real.pi / (L : ℝ) := by
        dsimp only [θ]
        have hmul : 2 * Real.pi * (centeredDist r (k * S j) : ℝ) ≤ 2 * Real.pi * ((r : ℝ) / (L : ℝ)) :=
          mul_le_mul_of_nonneg_left hd (by positivity)
        have hdiv := div_le_div_of_nonneg_right hmul (le_of_lt hrpos)
        calc
          2 * Real.pi * (centeredDist r (k * S j) : ℝ) / (r : ℝ)
            ≤ 2 * Real.pi * ((r : ℝ) / (L : ℝ)) / (r : ℝ) := hdiv
          _ = 2 * Real.pi / (L : ℝ) := by field_simp
      have hθsq : θ ^ 2 ≤ (2 * Real.pi / (L : ℝ)) ^ 2 := by nlinarith
      have hring : (2 * Real.pi / (L : ℝ)) ^ 2 / 2 = 2 * (Real.pi / (L : ℝ)) ^ 2 := by ring
      linarith
    calc
      1 - 2 * (Real.pi / (L : ℝ)) ^ 2
        = (1 / (M : ℝ)) * ∑ _j : Fin M, (1 - 2 * (Real.pi / (L : ℝ)) ^ 2) := by
            simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
            field_simp
      _ ≤ (1 / (M : ℝ)) * ∑ j : Fin M, (charZ r k (S j)).re :=
            mul_le_mul_of_nonneg_left (Finset.sum_le_sum (fun j _ => hterm j)) (by positivity)
  · have hre_eig :
        (cayleyEig S k).re = (1 / (M : ℝ)) * ∑ j : Fin M, (charZ r k (S j)).re := by
      unfold cayleyEig
      have h1 : (1 / (M : ℂ)) = ((1 / (M : ℝ) : ℝ) : ℂ) := by push_cast; rfl
      rw [h1, Complex.re_ofReal_mul, Complex.re_sum]
    have h1 : 1 - 2 * (Real.pi / (L : ℝ)) ^ 2 ≤ (cayleyEig S k).re := by
      -- Reuse exact bound above via re_le_norm
      rw [hre_eig]
      have hMpos : (0 : ℝ) < (M : ℝ) := by exact_mod_cast (by omega : 0 < M)
      have hLpos : (0 : ℝ) < (L : ℝ) := by exact_mod_cast (by omega : 0 < L)
      have hrpos : (0 : ℝ) < (r : ℝ) := by exact_mod_cast (Nat.pos_of_ne_zero (NeZero.ne r))
      have hterm : ∀ j : Fin M, 1 - 2 * (Real.pi / (L : ℝ)) ^ 2 ≤ (charZ r k (S j)).re := by
        intro j
        rw [re_charZ_eq_cos_centeredDist]
        set θ := 2 * Real.pi * (centeredDist r (k * S j) : ℝ) / (r : ℝ)
        have hcos : 1 - θ ^ 2 / 2 ≤ Real.cos θ := Real.one_sub_sq_div_two_le_cos
        have hd : (centeredDist r (k * S j) : ℝ) ≤ (r : ℝ) / (L : ℝ) := by
          have h1' : centeredDist r (k * S j) * L ≤ r :=
            (Nat.le_div_iff_mul_le (by omega : 0 < L)).mp (hdist j)
          have h1R : (centeredDist r (k * S j) : ℝ) * (L : ℝ) ≤ (r : ℝ) := by exact_mod_cast h1'
          exact (le_div_iff₀ hLpos).mpr h1R
        have hθ_nonneg : 0 ≤ θ := by positivity
        have hθ_le : θ ≤ 2 * Real.pi / (L : ℝ) := by
          dsimp only [θ]
          have hmul : 2 * Real.pi * (centeredDist r (k * S j) : ℝ) ≤ 2 * Real.pi * ((r : ℝ) / (L : ℝ)) :=
            mul_le_mul_of_nonneg_left hd (by positivity)
          have hdiv := div_le_div_of_nonneg_right hmul (le_of_lt hrpos)
          calc
            2 * Real.pi * (centeredDist r (k * S j) : ℝ) / (r : ℝ)
              ≤ 2 * Real.pi * ((r : ℝ) / (L : ℝ)) / (r : ℝ) := hdiv
            _ = 2 * Real.pi / (L : ℝ) := by field_simp
        have hθsq : θ ^ 2 ≤ (2 * Real.pi / (L : ℝ)) ^ 2 := by nlinarith
        have hring : (2 * Real.pi / (L : ℝ)) ^ 2 / 2 = 2 * (Real.pi / (L : ℝ)) ^ 2 := by ring
        linarith
      calc
        1 - 2 * (Real.pi / (L : ℝ)) ^ 2
          = (1 / (M : ℝ)) * ∑ _j : Fin M, (1 - 2 * (Real.pi / (L : ℝ)) ^ 2) := by
              simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
              field_simp
        _ ≤ (1 / (M : ℝ)) * ∑ j : Fin M, (charZ r k (S j)).re :=
              mul_le_mul_of_nonneg_left (Finset.sum_le_sum (fun j _ => hterm j)) (by positivity)
    exact le_trans h1 (Complex.re_le_norm (cayleyEig S k))

/-! ### Section 6: Exact Random-Table Average Second Moment (`𝔼_S[‖λ_k(S)‖^2] = 1/M`) -/

/-- For distinct indices `i ≠ j` and nonzero frequency `k ≠ 0`, summing `χ_k(S i - S j)`
    over all step tables `S : Fin M → ZMod r` vanishes identically. -/
theorem sum_all_tables_charZ_sub_eq_zero {r M : ℕ} [NeZero r]
    {k : ZMod r} (hk : k ≠ 0) {i j : Fin M} (hij : i ≠ j) :
    ∑ S : Fin M → ZMod r, charZ r k (S i - S j) = 0 := by
  let shift_i : (Fin M → ZMod r) ≃ (Fin M → ZMod r) :=
    { toFun := fun S idx => if idx = i then S idx + 1 else S idx
      invFun := fun S idx => if idx = i then S idx - 1 else S idx
      left_inv := fun S => by ext idx; dsimp only; split_ifs <;> ring
      right_inv := fun S => by ext idx; dsimp only; split_ifs <;> ring }
  have hshift :
      charZ r k 1 * ∑ S : Fin M → ZMod r, charZ r k (S i - S j) =
        ∑ S : Fin M → ZMod r, charZ r k (S i - S j) := by
    rw [Finset.mul_sum]
    calc
      ∑ S : Fin M → ZMod r, charZ r k 1 * charZ r k (S i - S j)
        = ∑ S : Fin M → ZMod r, charZ r k (shift_i S i - shift_i S j) := by
            refine Finset.sum_congr rfl (fun S _ => ?_)
            have h1 : shift_i S i = S i + 1 := by simp [shift_i]
            have h2 : shift_i S j = S j := by simp [shift_i, hij.symm]
            rw [h1, h2, show S i + 1 - S j = 1 + (S i - S j) by ring, charZ_add]
      _ = ∑ S : Fin M → ZMod r, charZ r k (S i - S j) :=
            Equiv.sum_comp shift_i (fun S => charZ r k (S i - S j))
  have hmul : (charZ r k 1 - 1) * ∑ S : Fin M → ZMod r, charZ r k (S i - S j) = 0 := by
    linear_combination hshift
  exact (mul_eq_zero.mp hmul).resolve_left (sub_ne_zero.mpr (charZ_one_ne_one hk))

/-- **Exact Random-Table Second Moment Identity**:
    for any `M ≥ 1` and any nonzero frequency `k ≠ 0`,
    `∑_{S : Fin M → ZMod r} ‖λ_k(S)‖^2 = r^M / M` (equivalently `𝔼_S[‖λ_k(S)‖^2] = 1/M`). -/
theorem sum_all_tables_norm_sq_cayleyEig {r M : ℕ} [NeZero r]
    (hM : M ≠ 0) {k : ZMod r} (hk : k ≠ 0) :
    ∑ S : Fin M → ZMod r, ‖cayleyEig S k‖ ^ 2 = ((r : ℝ) ^ M) / (M : ℝ) := by
  have hC :
      ((∑ S : Fin M → ZMod r, ‖cayleyEig S k‖ ^ 2 : ℝ) : ℂ) =
        ((((r : ℝ) ^ M) / (M : ℝ) : ℝ) : ℂ) := by
    rw [Complex.ofReal_sum]
    calc
      ∑ S : Fin M → ZMod r, ((‖cayleyEig S k‖ ^ 2 : ℝ) : ℂ)
        = (1 / ((M : ℂ) ^ 2)) *
            ∑ S : Fin M → ZMod r, ∑ i : Fin M, ∑ j : Fin M, charZ r k (S i - S j) := by
            rw [Finset.mul_sum]
            exact Finset.sum_congr rfl (fun S _ => norm_sq_cayleyEig_eq S k)
      _ = (1 / ((M : ℂ) ^ 2)) *
            ∑ i : Fin M, ∑ j : Fin M, ∑ S : Fin M → ZMod r, charZ r k (S i - S j) := by
            congr 1
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl (fun i _ => Finset.sum_comm)
      _ = (1 / ((M : ℂ) ^ 2)) *
            ∑ i : Fin M, ∑ S : Fin M → ZMod r, (1 : ℂ) := by
            congr 1
            refine Finset.sum_congr rfl (fun i _ => ?_)
            rw [Finset.sum_eq_single i]
            · simp [charZ_zero_right]
            · intro j _ hji
              exact sum_all_tables_charZ_sub_eq_zero hk hji.symm
            · intro hnot
              exact absurd (Finset.mem_univ i) hnot
      _ = (1 / ((M : ℂ) ^ 2)) * ((M : ℂ) * (r : ℂ) ^ M) := by
            simp [ZMod.card]
      _ = ((((r : ℝ) ^ M) / (M : ℝ) : ℝ) : ℂ) := by
            push_cast
            have hMc : (M : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr hM
            field_simp
  exact_mod_cast hC

end CayleyWalkSpectralBarrier
