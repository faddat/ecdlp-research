import Mathlib

/-! T-1493: automorphism intertwining constraint on a polynomial log representation.

## All assumptions (explicit)

* `K` is a field (e.g. `ZMod p`) with a `DecidableEq K` instance (technical, for finsets).
* `r : Nat` is prime (`[Fact r.Prime]`) and `lam : ZMod r` satisfies
  `lam^2 + lam + 1 = 0` (the order-three scalar).
* `beta : K` satisfies `hbeta3 : beta^3 = 1` (and `hbeta1 : beta != 1` where the
  mod-3 coefficient theorem is used).
* `xm : ZMod r -> K` is injective (`hxm_inj`) and equivariant:
  `heq : forall n, xm (lam * n) = beta * xm n`.
* `T : Finset (ZMod r)` is lam-stable: `hT : forall n in T, lam * n in T`.
* `rho : ZMod r -> K` is an arbitrary chosen representative map, and
  `hf : forall n in T, f.eval (xm n) = rho n` for `f : Polynomial K`.
* For the vanishing and mod-3 coefficient conclusions one additionally assumes
  orbit constancy `hrho : forall n in T, rho (lam * n) = rho n` and the strict
  degree hypothesis `hdeg : f.natDegree < T.card`.
* For the coboundary coset theorem the extra premise is
  `hd : forall n in T, d.eval (xm n) = rho (lam * n) - rho n` for a polynomial `d`.
* For the agreement coset theorem the extra premise is
  `hg0 : forall n in T, g0.eval (xm n) = rho n` for a polynomial `g0` (and f agrees).
* No elliptic-curve arithmetic, no degree lower bound and no asymptotic claim.

Without `hrho` literal vanishing is not claimed: the exact general identity is
`(f(beta X) - f)(xm n) = rho(lam*n) - rho n`, and the exact coset form is proved
under `hd`.  With `hrho` the difference is zero on xm '' T; with `hdeg` also
`f(beta X) = f` and coefficients with index mod 3 nonzero vanish. -/

open Polynomial

namespace T1493

section
variable {K : Type*} [Field K] [DecidableEq K] {r : ℕ} [Fact r.Prime]

/-- Polynomials vanishing on a finite set of field points. -/
def vanishingIdeal (S : Finset K) : Set (Polynomial K) :=
  {q | ∀ x ∈ S, q.eval x = 0}

/-- The coset g0 + I(S) of the vanishing ideal of S. -/
def vanishingCoset (S : Finset K) (g0 : Polynomial K) : Set (Polynomial K) :=
  {f | f - g0 ∈ vanishingIdeal S}


/-- General identity without any orbit-constant assumption: the intertwining
difference evaluated at xm n is the scalar representative coboundary. -/
theorem intertwine_eval_coboundary
    (lam : ZMod r) (beta : K) (xm : ZMod r → K)
    (heq : ∀ n : ZMod r, xm (lam * n) = beta * xm n)
    (T : Finset (ZMod r)) (hT : ∀ n ∈ T, lam * n ∈ T)
    (rho : ZMod r → K) (f : Polynomial K)
    (hf : ∀ n ∈ T, f.eval (xm n) = rho n) :
    ∀ n ∈ T, (f.comp (C beta * X) - f).eval (xm n) = rho (lam * n) - rho n := by
  intro n hn
  have hcomp : (f.comp (C beta * X)).eval (xm n) = f.eval (beta * xm n) := by
    simp [Polynomial.eval_comp]
  rw [Polynomial.eval_sub, hcomp, ← heq n, hf (lam * n) (hT n hn), hf n hn]

/-- Exact coset form for the intertwining difference: if d interpolates the
coboundary rho(lam n)-rho n on xm '' T, then f(beta X)-f lies in d + I(xm '' T). -/
theorem intertwine_mem_coboundaryCoset
    (lam : ZMod r) (beta : K) (xm : ZMod r → K)
    (heq : ∀ n : ZMod r, xm (lam * n) = beta * xm n)
    (T : Finset (ZMod r)) (hT : ∀ n ∈ T, lam * n ∈ T)
    (rho : ZMod r → K) (d f : Polynomial K)
    (hd : ∀ n ∈ T, d.eval (xm n) = rho (lam * n) - rho n)
    (hf : ∀ n ∈ T, f.eval (xm n) = rho n) :
    f.comp (C beta * X) - f ∈ vanishingCoset (T.image xm) d := by
  intro x hx
  obtain ⟨n, hn, hxn⟩ := Finset.mem_image.mp hx
  rw [← hxn, Polynomial.eval_sub, intertwine_eval_coboundary lam beta xm heq T hT rho f hf n hn,
    hd n hn, sub_self]

/-- Exact linear condition on coefficients of the intertwining difference. -/
theorem coeff_intertwine
    (beta : K) (f : Polynomial K) (i : ℕ) :
    (f.comp (C beta * X) - f).coeff i = (beta ^ i - 1) * f.coeff i := by
  have h : (f.comp (C beta * X)).coeff i = f.coeff i * beta ^ i := by
    simpa using (Polynomial.comp_C_mul_X_coeff (p := f) (r := beta) (n := i))
  rw [Polynomial.coeff_sub, h]
  ring

/-- The mod-3 class reading of the exact coefficient condition: indices divisible
by 3 are annihilated by the intertwining difference automatically; indices in
classes 1 and 2 are multiplied by beta-1 and beta^2-1, respectively. -/
theorem coeff_intertwine_mod3
    (beta : K) (hbeta3 : beta ^ 3 = 1) (f : Polynomial K) (i : ℕ) :
    (i % 3 = 0 → (f.comp (C beta * X) - f).coeff i = 0) ∧
    (i % 3 = 1 → (f.comp (C beta * X) - f).coeff i = (beta - 1) * f.coeff i) ∧
    (i % 3 = 2 → (f.comp (C beta * X) - f).coeff i = (beta ^ 2 - 1) * f.coeff i) := by
  have hpow : beta ^ i = beta ^ (i % 3) := by
    have hdiv : i = 3 * (i / 3) + i % 3 := by omega
    conv_lhs => rw [hdiv]
    rw [pow_add, pow_mul, hbeta3]
    simp
  refine ⟨?_, ?_, ?_⟩
  · intro h
    rw [coeff_intertwine, hpow, h]; ring
  · intro h
    rw [coeff_intertwine, hpow, h]; ring
  · intro h
    rw [coeff_intertwine, hpow, h]

/-- Part (i): the intertwining difference f(beta*X)-f(X), pulled back by xm,
vanishes on the lambda-stable set T. -/
theorem intertwine_vanishes
    (lam : ZMod r) (beta : K) (xm : ZMod r → K)
    (heq : ∀ n : ZMod r, xm (lam * n) = beta * xm n)
    (T : Finset (ZMod r)) (hT : ∀ n ∈ T, lam * n ∈ T)
    (rho : ZMod r → K) (hrho : ∀ n ∈ T, rho (lam * n) = rho n)
    (f : Polynomial K) (hf : ∀ n ∈ T, f.eval (xm n) = rho n) :
    ∀ n ∈ T, (f.comp (C beta * X) - f).eval (xm n) = 0 := by
  intro n hn
  have hcomp : (f.comp (C beta * X)).eval (xm n) = f.eval (beta * xm n) := by
    simp [Polynomial.eval_comp]
  rw [Polynomial.eval_sub, hcomp, ← heq n,
    hf (lam * n) (hT n hn), hf n hn, hrho n hn, sub_self]

/-- If deg f < |T| and xm is injective, the intertwining difference vanishes
identically: f(beta*X)=f(X). -/
theorem intertwine_zero_of_degree_lt
    (lam : ZMod r) (beta : K) (xm : ZMod r → K)
    (heq : ∀ n : ZMod r, xm (lam * n) = beta * xm n)
    (hxm_inj : Function.Injective xm)
    (hbeta3 : beta ^ 3 = 1)
    (T : Finset (ZMod r)) (hT : ∀ n ∈ T, lam * n ∈ T)
    (rho : ZMod r → K) (hrho : ∀ n ∈ T, rho (lam * n) = rho n)
    (f : Polynomial K) (hf : ∀ n ∈ T, f.eval (xm n) = rho n)
    (hdeg : f.natDegree < T.card) :
    f.comp (C beta * X) - f = 0 := by
  classical
  let S : Finset K := T.image xm
  have hScard : S.card = T.card := by
    simpa [S] using Finset.card_image_of_injective T hxm_inj
  have hbeta0 : beta ≠ 0 := by
    intro hb
    rw [hb] at hbeta3
    norm_num at hbeta3
  have hlin_deg : (C beta * X : Polynomial K).natDegree = 1 := by
    -- `natDegree_C_mul_X` requires the scalar to be nonzero
    simpa [hbeta0] using Polynomial.natDegree_C_mul_X (R := K) beta
  have hcomp_deg : (f.comp (C beta * X)).natDegree ≤ f.natDegree := by
    have hle := Polynomial.natDegree_comp_le (p := f) (q := (C beta * X : Polynomial K))
    rw [hlin_deg] at hle
    simpa using hle
  have hdegQ : (f.comp (C beta * X) - f).natDegree < S.card := by
    have hle := Polynomial.natDegree_sub_le (f.comp (C beta * X)) f
    have hle' : (f.comp (C beta * X) - f).natDegree ≤ f.natDegree := by
      calc (f.comp (C beta * X) - f).natDegree
          ≤ max (f.comp (C beta * X)).natDegree f.natDegree := hle
        _ = f.natDegree := max_eq_right hcomp_deg
    rw [hScard]
    exact lt_of_le_of_lt hle' hdeg
  have hvan := intertwine_vanishes lam beta xm heq T hT rho hrho f hf
  have hQzero : (f.comp (C beta * X) - f) = 0 := by
    refine Polynomial.eq_zero_of_natDegree_lt_card_of_eval_eq_zero
      (p := (f.comp (C beta * X) - f)) (f := fun x : S => (x : K)) Subtype.val_injective ?_ ?_
    · intro x
      have hxmem : (x : K) ∈ S := x.property
      obtain ⟨n, hn, hxn⟩ := Finset.mem_image.mp hxmem
      rw [← hxn]
      exact hvan n hn
    · simpa using hdegQ
  exact hQzero

/-- The explicit coefficient condition: if deg f<|T|, then all coefficients
whose index is nonzero modulo 3 vanish. -/
theorem coeff_eq_zero_of_mod3_ne_zero
    (lam : ZMod r) (beta : K) (xm : ZMod r → K)
    (heq : ∀ n : ZMod r, xm (lam * n) = beta * xm n)
    (hxm_inj : Function.Injective xm)
    (hbeta3 : beta ^ 3 = 1) (hbeta1 : beta ≠ 1)
    (T : Finset (ZMod r)) (hT : ∀ n ∈ T, lam * n ∈ T)
    (rho : ZMod r → K) (hrho : ∀ n ∈ T, rho (lam * n) = rho n)
    (f : Polynomial K) (hf : ∀ n ∈ T, f.eval (xm n) = rho n)
    (hdeg : f.natDegree < T.card) :
    ∀ i : ℕ, i % 3 ≠ 0 → f.coeff i = 0 := by
  have hQzero := intertwine_zero_of_degree_lt lam beta xm heq hxm_inj hbeta3 T hT rho hrho f hf hdeg
  have hbeta0 : beta ≠ 0 := by
    intro hb; rw [hb] at hbeta3; norm_num at hbeta3
  have hbeta2 : beta ^ 2 ≠ 1 := by
    intro h2
    have hone : (1 : K) = beta := by
      calc (1 : K) = beta ^ 3 := hbeta3.symm
        _ = beta ^ 2 * beta := by ring
        _ = 1 * beta := by rw [h2]
        _ = beta := by ring
    exact hbeta1 hone.symm
  intro i hi
  have hcoeff : (f.comp (C beta * X)).coeff i = f.coeff i * beta ^ i := by
    simpa using (Polynomial.comp_C_mul_X_coeff (p := f) (r := beta) (n := i))
  have hs : (f.comp (C beta * X) - f).coeff i = 0 := by rw [hQzero]; simp
  rw [Polynomial.coeff_sub, hcoeff] at hs
  have hpowne : beta ^ i ≠ 1 := by
    have hmod : i % 3 = 1 ∨ i % 3 = 2 := by omega
    have hdiv : i = 3 * (i / 3) + i % 3 := by omega
    have hpow : beta ^ i = beta ^ (i % 3) := by
      conv_lhs => rw [hdiv]
      rw [pow_add, pow_mul, hbeta3]
      simp
    rcases hmod with h1 | h2
    · rw [hpow, h1]; simpa using hbeta1
    · rw [hpow, h2]; exact hbeta2
  have hprod : f.coeff i * (beta ^ i - 1) = 0 := by
    linear_combination hs
  exact (mul_eq_zero.mp hprod).resolve_right (sub_ne_zero.mpr hpowne)

/-- Coset statement: polynomials agreeing with a chosen representative map rho
on xm '' T form exactly the coset g0 + I(xm '' T) of the vanishing ideal,
whenever g0 is one such interpolant. -/
theorem agreement_iff_mem_vanishingCoset
    (xm : ZMod r → K) (T : Finset (ZMod r)) (rho : ZMod r → K)
    (g0 f : Polynomial K)
    (hg0 : ∀ n ∈ T, g0.eval (xm n) = rho n) :
    (∀ n ∈ T, f.eval (xm n) = rho n) ↔
      f ∈ vanishingCoset (T.image xm) g0 := by
  classical
  constructor
  · intro hf
    change f - g0 ∈ vanishingIdeal (T.image xm)
    intro x hx
    obtain ⟨n, hn, hxn⟩ := Finset.mem_image.mp hx
    rw [← hxn]
    rw [Polynomial.eval_sub, hf n hn, hg0 n hn, sub_self]
  · intro hf n hn
    have hx : xm n ∈ T.image xm := Finset.mem_image.mpr ⟨n, hn, rfl⟩
    have h0 : (f - g0).eval (xm n) = 0 := hf (xm n) hx
    rw [Polynomial.eval_sub] at h0
    have hg := hg0 n hn
    rw [hg] at h0
    exact sub_eq_zero.mp h0

end

section sanity

local instance : Fact (Nat.Prime 7) := ⟨by decide⟩

/-- r=7 sanity: lambda=beta=2, xm=id, T=univ, rho(n)=n^3, f=X^3.
The kernel checks the intertwining identity and the mod-3 coefficient condition. -/
example : (Polynomial.X ^ 3 : Polynomial (ZMod 7)).comp (C (2 : ZMod 7) * Polynomial.X)
    - Polynomial.X ^ 3 = 0 := by
  apply intertwine_zero_of_degree_lt (lam := (2 : ZMod 7)) (beta := (2 : ZMod 7))
    (xm := id) (heq := fun n => rfl) (hxm_inj := fun a b h => h)
    (hbeta3 := by decide) (T := Finset.univ) (hT := by simp)
    (rho := fun n : ZMod 7 => n ^ 3) (hrho := by
      intro n hn
      have h23 : (2 : ZMod 7) ^ 3 = 1 := by decide
      rw [mul_pow, h23, one_mul]) (f := Polynomial.X ^ 3)
    (hf := by simp) (hdeg := by simp [Polynomial.natDegree_X_pow])

example : ∀ i : ℕ, i % 3 ≠ 0 → (Polynomial.X ^ 3 : Polynomial (ZMod 7)).coeff i = 0 := by
  apply coeff_eq_zero_of_mod3_ne_zero (lam := (2 : ZMod 7)) (beta := (2 : ZMod 7))
    (xm := id) (heq := fun n => rfl) (hxm_inj := fun a b h => h)
    (hbeta3 := by decide) (hbeta1 := by decide)
    (T := Finset.univ) (hT := by simp) (rho := fun n : ZMod 7 => n ^ 3)
    (hrho := by
      intro n hn
      have h23 : (2 : ZMod 7) ^ 3 = 1 := by decide
      rw [mul_pow, h23, one_mul]) (f := Polynomial.X ^ 3)
    (hf := by simp) (hdeg := by simp [Polynomial.natDegree_X_pow])

end sanity

section sanity13

local instance : Fact (Nat.Prime 13) := ⟨by decide⟩

/-- r=13 sanity: lambda=beta=3, xm=id, T=univ, rho(n)=n^3, f=X^3. -/
example : (Polynomial.X ^ 3 : Polynomial (ZMod 13)).comp (C (3 : ZMod 13) * Polynomial.X)
    - Polynomial.X ^ 3 = 0 := by
  apply intertwine_zero_of_degree_lt (lam := (3 : ZMod 13)) (beta := (3 : ZMod 13))
    (xm := id) (heq := fun n => rfl) (hxm_inj := fun a b h => h)
    (hbeta3 := by decide) (T := Finset.univ) (hT := by simp)
    (rho := fun n : ZMod 13 => n ^ 3) (hrho := by
      intro n hn
      have h33 : (3 : ZMod 13) ^ 3 = 1 := by decide
      rw [mul_pow, h33, one_mul]) (f := Polynomial.X ^ 3)
    (hf := by simp) (hdeg := by simp [Polynomial.natDegree_X_pow])

example : ∀ i : ℕ, i % 3 ≠ 0 → (Polynomial.X ^ 3 : Polynomial (ZMod 13)).coeff i = 0 := by
  apply coeff_eq_zero_of_mod3_ne_zero (lam := (3 : ZMod 13)) (beta := (3 : ZMod 13))
    (xm := id) (heq := fun n => rfl) (hxm_inj := fun a b h => h)
    (hbeta3 := by decide) (hbeta1 := by decide)
    (T := Finset.univ) (hT := by simp) (rho := fun n : ZMod 13 => n ^ 3)
    (hrho := by
      intro n hn
      have h33 : (3 : ZMod 13) ^ 3 = 1 := by decide
      rw [mul_pow, h33, one_mul]) (f := Polynomial.X ^ 3)
    (hf := by simp) (hdeg := by simp [Polynomial.natDegree_X_pow])

end sanity13

end T1493
