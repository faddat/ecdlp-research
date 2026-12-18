import Mathlib

/-!
Fruitless cycles of the order-6 class walk: closure condition and the unit-sum obstruction

Setting.  `R` is a commutative ring with an element `ω` satisfying `ω^2 + ω + 1 = 0` (the cube root of
unity acting as the endomorphism `φ` of a `j = 0` curve), `M` is an `R`-module (the group of points
of prime order `r`, an `R`-module through `End(E)`), and `μ₆ = {±1, ±ω, ±ω²}`.
One step of the class walk sends a class representative `W` to `u • (W + j)` where `u ∈ μ₆`
canonicalizes and `j` is the jump value.

Everything below is an explicit statement about rings and modules: no probabilistic, asymptotic or
`o(√r)` claim.  Genericity hypotheses (`2` and `3` invertible on the group, injectivity of the jump,
formal independence of the jump values) appear as explicit Lean hypotheses.
-/

namespace OrderSix

section Closure

variable {R : Type*} [CommRing R] {M : Type*} [AddCommGroup M] [Module R M]

/-- One step of the class walk: `W ↦ u • (W + j)`. -/
def step (u : R) (j : M) (W : M) : M := u • (W + j)

/-- Composition of the steps along a list of (unit, jump) pairs, first element first. -/
def run : List (R × M) → M → M
  | [], W => W
  | p :: l, W => run l (step p.1 p.2 W)

/-- The product of the units of a list of steps. -/
def U (l : List (R × M)) : R := (l.map Prod.fst).prod

/-- The translation part: each jump is multiplied by the units of the later steps. -/
def S : List (R × M) → M
  | [] => 0
  | p :: l => (U l * p.1) • p.2 + S l

/-- **Closed form of `m` steps**: `W ↦ U • W + S`. -/
theorem run_eq (l : List (R × M)) (W : M) : run l W = U l • W + S l := by
  induction l generalizing W with
  | nil => simp [run, U, S]
  | cons p l ih =>
    have hU : U (p :: l) = p.1 * U l := by simp [U]
    rw [run, ih (step p.1 p.2 W), hU, S]
    simp only [step, smul_add, smul_smul]
    rw [mul_comm (U l) p.1]
    abel

/-- **Closure condition**: the walk returns to its starting class iff `(U - 1) • W = -S`. -/
theorem closure_iff (l : List (R × M)) (W : M) :
    run l W = W ↔ (U l - 1) • W = -S l := by
  rw [run_eq, sub_smul, one_smul]
  constructor
  · intro h
    have h1 : U l • W - W = (U l • W + S l) - W - S l := by abel
    rw [h1, h]
    abel
  · intro h
    have h1 : U l • W + S l = (U l • W - W) + S l + W := by abel
    rw [h1, h]
    abel

/-- Uniqueness of the closing class: if `U - 1` is a unit of `R`, at most one `W` closes. -/
theorem closing_unique (l : List (R × M)) (hu : IsUnit (U l - 1)) {W W' : M}
    (hW : run l W = W) (hW' : run l W' = W') : W = W' := by
  rw [closure_iff] at hW hW'
  exact (hu.smul_left_cancel).1 (hW.trans hW'.symm)

end Closure

section Mu6

variable {R : Type*} [CommRing R]

/-- `μ₆ = {±1, ±ω, ±ω², ...}`: the elements `s * ω^k` with `s = ±1`. -/
def IsMu6 (ω u : R) : Prop := ∃ (s : R) (k : ℕ), (s = 1 ∨ s = -1) ∧ u = s * ω ^ k

variable {ω : R}

theorem omega_cube (hω : ω ^ 2 + ω + 1 = 0) : ω ^ 3 = 1 := by
  linear_combination (ω - 1) * hω

theorem omega_pow_mod (hω : ω ^ 2 + ω + 1 = 0) (n : ℕ) : ω ^ n = ω ^ (n % 3) := by
  conv_lhs => rw [← Nat.div_add_mod n 3, pow_add, pow_mul, omega_cube hω, one_pow, one_mul]

theorem isUnit_omega (hω : ω ^ 2 + ω + 1 = 0) : IsUnit ω :=
  isUnit_iff_exists_inv.2 ⟨ω ^ 2, by linear_combination (ω - 1) * hω⟩

/-- `μ₆` is closed under multiplication. -/
theorem IsMu6.mul {u v : R} (hu : IsMu6 ω u) (hv : IsMu6 ω v) : IsMu6 ω (u * v) := by
  obtain ⟨s, a, hs, rfl⟩ := hu
  obtain ⟨t, b, ht, rfl⟩ := hv
  refine ⟨s * t, a + b, ?_, by ring⟩
  rcases hs with rfl | rfl <;> rcases ht with rfl | rfl <;> simp

theorem isMu6_one : IsMu6 ω (1 : R) := ⟨1, 0, Or.inl rfl, by simp⟩

/-- The explicit list of the six elements of `μ₆`. -/
theorem IsMu6.cases (hω : ω ^ 2 + ω + 1 = 0) {u : R} (hu : IsMu6 ω u) :
    u = 1 ∨ u = -1 ∨ u = ω ∨ u = -ω ∨ u = ω ^ 2 ∨ u = -ω ^ 2 := by
  obtain ⟨s, k, hs, rfl⟩ := hu
  rw [omega_pow_mod hω k]
  have hk : k % 3 < 3 := Nat.mod_lt k (by norm_num)
  have hk' : k % 3 = 0 ∨ k % 3 = 1 ∨ k % 3 = 2 := by omega
  rcases hs with rfl | rfl <;> rcases hk' with h | h | h <;> rw [h] <;> simp

theorem IsMu6.isUnit (hω : ω ^ 2 + ω + 1 = 0) {u : R} (hu : IsMu6 ω u) : IsUnit u := by
  obtain ⟨s, k, hs, rfl⟩ := hu
  have h1 : IsUnit s := by rcases hs with rfl | rfl <;> simp
  exact h1.mul ((isUnit_omega hω).pow k)

/-- **Invertibility of `u - 1`.**  Genericity hypotheses: `2` and `3` are invertible in `R`
(they are invertible on a group of prime order `r > 3`). -/
theorem isUnit_sub_one (hω : ω ^ 2 + ω + 1 = 0) (h2 : IsUnit (2 : R)) (h3 : IsUnit (3 : R))
    {u : R} (hu : IsMu6 ω u) (hne : u ≠ 1) : IsUnit (u - 1) := by
  have key : (ω - 1) * (ω ^ 2 - 1) = 3 := by linear_combination (ω - 2) * hω
  rcases hu.cases hω with h | h | h | h | h | h
  · exact absurd h hne
  · have : u - 1 = -2 := by rw [h]; ring
    rw [this]; exact h2.neg
  · rw [h]
    exact isUnit_of_mul_isUnit_left (x := ω - 1) (y := ω ^ 2 - 1) (by rw [key]; exact h3)
  · have : u - 1 = ω ^ 2 := by rw [h]; linear_combination (-1 : R) * hω
    rw [this]; exact (isUnit_omega hω).pow 2
  · rw [h]
    exact isUnit_of_mul_isUnit_right (x := ω - 1) (y := ω ^ 2 - 1) (by rw [key]; exact h3)
  · have : u - 1 = ω := by rw [h]; linear_combination (-1 : R) * hω
    rw [this]; exact isUnit_omega hω

end Mu6

section Combine

variable {R : Type*} [CommRing R] {M : Type*} [AddCommGroup M] [Module R M] {ω : R}

/-- The product of the units of steps with units in `μ₆` lies in `μ₆`. -/
theorem U_mem (l : List (R × M)) (hall : ∀ p ∈ l, IsMu6 ω p.1) : IsMu6 ω (U l) := by
  induction l with
  | nil => exact isMu6_one
  | cons p l ih =>
    have hU : U (p :: l) = p.1 * U l := by simp [U]
    rw [hU]
    exact (hall p (List.mem_cons_self)).mul (ih (fun q hq => hall q (List.mem_cons_of_mem _ hq)))

/-- **Generic closure, part 1.**  If the total unit `U` is not `1`, at most one class closes
(hypotheses: `2` and `3` invertible, all step units in `μ₆`). -/
theorem closing_unique_mu6 (hω : ω ^ 2 + ω + 1 = 0) (h2 : IsUnit (2 : R)) (h3 : IsUnit (3 : R))
    (l : List (R × M)) (hall : ∀ p ∈ l, IsMu6 ω p.1) (hne : U l ≠ 1) {W W' : M}
    (hW : run l W = W) (hW' : run l W' = W') : W = W' :=
  closing_unique l (isUnit_sub_one hω h2 h3 (U_mem l hall) hne) hW hW'

/-- The coefficients of the jump in the translation part: later units times the unit of the step. -/
def terms : List R → List R
  | [] => []
  | u :: l => (l.prod * u) :: terms l

theorem terms_length (l : List R) : (terms l).length = l.length := by
  induction l with
  | nil => rfl
  | cons u l ih => simp [terms, ih]

theorem prod_mem (l : List R) (hall : ∀ u ∈ l, IsMu6 ω u) : IsMu6 ω l.prod := by
  induction l with
  | nil => exact isMu6_one
  | cons u l ih =>
    rw [List.prod_cons]
    exact (hall u (List.mem_cons_self)).mul (ih (fun q hq => hall q (List.mem_cons_of_mem _ hq)))

theorem terms_mem (l : List R) (hall : ∀ u ∈ l, IsMu6 ω u) : ∀ x ∈ terms l, IsMu6 ω x := by
  induction l with
  | nil => simp [terms]
  | cons u l ih =>
    intro x hx
    simp only [terms, List.mem_cons] at hx
    rcases hx with rfl | hx
    · exact (prod_mem l (fun q hq => hall q (List.mem_cons_of_mem _ hq))).mul
        (hall u (List.mem_cons_self))
    · exact ih (fun q hq => hall q (List.mem_cons_of_mem _ hq)) x hx

theorem U_const (J : M) (l : List R) : U (l.map fun u => (u, J)) = l.prod := by
  simp [U, List.map_map, Function.comp_def]

/-- With one and the same jump value, the translation part is a sum of `m` units times the jump. -/
theorem S_const (J : M) (l : List R) : S (l.map fun u => (u, J)) = (terms l).sum • J := by
  induction l with
  | nil => simp [S, terms]
  | cons u l ih =>
    simp only [List.map_cons, S, ih, U_const, terms, List.sum_cons, add_smul]

/-- **Generic closure, part 2.**  For `U = 1` and one repeated jump value `J` with
`c • J = 0 → c = 0` (explicit genericity hypothesis), closure for every starting class
holds exactly when the sum of the `m` units `terms l` vanishes. -/
theorem closure_all_iff (J : M) (hJ : ∀ c : R, c • J = 0 → c = 0) (l : List R) (hU : l.prod = 1) :
    (∀ W : M, run (l.map fun u => (u, J)) W = W) ↔ (terms l).sum = 0 := by
  constructor
  · intro h
    have h0 := h 0
    rw [run_eq, U_const, S_const, smul_zero, zero_add] at h0
    exact hJ _ h0
  · intro h W
    rw [run_eq, U_const, S_const, hU, h, one_smul, zero_smul, add_zero]

end Combine

section UnitSums

variable {R : Type*} [CommRing R] {ω : R}

/-- Sums of signs have the parity of their length. -/
theorem sum_signs (l : List R) (h : ∀ x ∈ l, x = 1 ∨ x = -1) :
    ∃ n : ℤ, l.sum = (n : R) ∧ (Odd n ↔ Odd l.length) := by
  induction l with
  | nil => exact ⟨0, by simp, by simp⟩
  | cons x t ih =>
    obtain ⟨n, hn, hpar⟩ := ih (fun y hy => h y (List.mem_cons_of_mem _ hy))
    rcases h x (List.mem_cons_self) with rfl | rfl
    · refine ⟨1 + n, ?_, ?_⟩
      · simp [hn]
      · rw [List.length_cons, Int.odd_iff, Nat.odd_iff]
        rw [Int.odd_iff, Nat.odd_iff] at hpar
        omega
    · refine ⟨-1 + n, ?_, ?_⟩
      · simp [hn]
      · rw [List.length_cons, Int.odd_iff, Nat.odd_iff]
        rw [Int.odd_iff, Nat.odd_iff] at hpar
        omega

/-- **No vanishing sum of odd length for the negation map.**  The units are `{1, -1}`; in a ring of
characteristic zero every sum of an odd number of them is non-zero. -/
theorem no_odd_vanishing_neg [CharZero R] (l : List R) (h : ∀ x ∈ l, x = 1 ∨ x = -1)
    (hodd : Odd l.length) : l.sum ≠ 0 := by
  obtain ⟨n, hn, hpar⟩ := sum_signs l h
  rw [hn]
  intro h0
  have hn0 : n = 0 := by exact_mod_cast h0
  have := hpar.2 hodd
  rw [Int.odd_iff] at this
  omega

theorem mu6_neg_one : IsMu6 ω (-1 : R) := ⟨-1, 0, Or.inr rfl, by simp⟩
theorem mu6_omega : IsMu6 ω ω := ⟨1, 1, Or.inl rfl, by simp⟩
theorem mu6_omega_sq : IsMu6 ω (ω ^ 2) := ⟨1, 2, Or.inl rfl, by simp⟩

theorem vanishing_len2 : ∃ l : List R, l.length = 2 ∧ (∀ x ∈ l, IsMu6 ω x) ∧ l.sum = 0 := by
  refine ⟨[1, -1], rfl, ?_, by simp⟩
  intro x hx
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl
  · exact isMu6_one
  · exact mu6_neg_one

theorem vanishing_len3 (hω : ω ^ 2 + ω + 1 = 0) :
    ∃ l : List R, l.length = 3 ∧ (∀ x ∈ l, IsMu6 ω x) ∧ l.sum = 0 := by
  refine ⟨[1, ω, ω ^ 2], rfl, ?_, by simp; linear_combination hω⟩
  intro x hx
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl | rfl
  · exact isMu6_one
  · exact mu6_omega
  · exact mu6_omega_sq

theorem vanishing_len4 : ∃ l : List R, l.length = 4 ∧ (∀ x ∈ l, IsMu6 ω x) ∧ l.sum = 0 := by
  refine ⟨[1, -1, 1, -1], rfl, ?_, by simp⟩
  intro x hx
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl | rfl | rfl
  · exact isMu6_one
  · exact mu6_neg_one
  · exact isMu6_one
  · exact mu6_neg_one

theorem vanishing_len5 (hω : ω ^ 2 + ω + 1 = 0) :
    ∃ l : List R, l.length = 5 ∧ (∀ x ∈ l, IsMu6 ω x) ∧ l.sum = 0 := by
  refine ⟨[1, -1, 1, ω, ω ^ 2], rfl, ?_, by simp; linear_combination hω⟩
  intro x hx
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl | rfl | rfl | rfl
  · exact isMu6_one
  · exact mu6_neg_one
  · exact isMu6_one
  · exact mu6_omega
  · exact mu6_omega_sq

/-- No vanishing sum of length one in `μ₆` (hence none in `{1, -1}` either). -/
theorem no_vanishing_len1 [Nontrivial R] (hω : ω ^ 2 + ω + 1 = 0) (l : List R) (hl : l.length = 1)
    (hall : ∀ x ∈ l, IsMu6 ω x) : l.sum ≠ 0 := by
  match l, hl with
  | [x], _ =>
    have hx : IsMu6 ω x := hall x (List.mem_cons_self)
    simpa using (hx.isUnit hω).ne_zero

theorem no_vanishing_len1_signs [Nontrivial R] (l : List R) (hl : l.length = 1)
    (hall : ∀ x ∈ l, x = 1 ∨ x = -1) : l.sum ≠ 0 := by
  match l, hl with
  | [x], _ =>
    rcases hall x (List.mem_cons_self) with rfl | rfl <;> simp

end UnitSums

section Counting

variable {R : Type*} [CommRing R]

/-- Index-coincidence pattern `h : Fin m → Fin J` (the jump index used at each of the `m` steps)
**closes formally** for the unit coefficients `c`: for every jump index `a`, the units attached to
the steps that use `a` sum to zero. -/
def Closes {m : ℕ} (J : ℕ) (c : Fin m → R) (h : Fin m → Fin J) : Prop :=
  ∀ a : Fin J, ∑ i, (if h i = a then c i else 0) = 0

/-- Link with the closure condition: if the jump values are independent over `R`
(explicit hypothesis `hind`), the translation part `∑ c_i • jump (h i)` vanishes exactly when the
pattern closes formally. -/
theorem closes_iff_sum_zero {M : Type*} [AddCommGroup M] [Module R M] {m J : ℕ}
    (jump : Fin J → M) (hind : ∀ d : Fin J → R, ∑ a, d a • jump a = 0 → ∀ a, d a = 0)
    (c : Fin m → R) (h : Fin m → Fin J) :
    ∑ i, c i • jump (h i) = 0 ↔ Closes J c h := by
  have hreg : ∑ i, c i • jump (h i) =
      ∑ a : Fin J, (∑ i, (if h i = a then c i else 0)) • jump a := by
    have h1 : ∀ a : Fin J, (∑ i, (if h i = a then c i else 0)) • jump a =
        ∑ i, (if h i = a then c i • jump a else 0) := by
      intro a
      rw [Finset.sum_smul]
      refine Finset.sum_congr rfl (fun i _ => ?_)
      split_ifs <;> simp
    simp_rw [h1]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl (fun i _ => ?_)
    rw [Finset.sum_eq_single (h i)]
    · simp
    · intro b _ hb
      simp [Ne.symm hb]
    · simp
  rw [hreg]
  constructor
  · intro h0 a
    exact hind _ h0 a
  · intro hc
    simp [Closes] at hc
    simp [hc]

/-- **Period 2.**  For coefficients `c₀ + c₁ = 0`, `c₀ ≠ 0` (a unit and its negative), exactly the
`J` constant index patterns close formally. -/
theorem card_closes_two (J : ℕ) (c : Fin 2 → R) (hc : c 0 + c 1 = 0) (h0 : c 0 ≠ 0)
    [DecidablePred (Closes J c)] :
    (Finset.univ.filter (Closes J c)).card = J := by
  have hset : Finset.univ.filter (Closes J c) =
      Finset.univ.image (fun a : Fin J => (fun _ : Fin 2 => a)) := by
    ext h
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_image]
    constructor
    · intro hcl
      refine ⟨h 0, ?_⟩
      by_cases h01 : h 1 = h 0
      · funext i
        fin_cases i
        · rfl
        · exact h01.symm
      · exfalso
        have := hcl (h 0)
        rw [Fin.sum_univ_two] at this
        simp [h01] at this
        exact h0 this
    · rintro ⟨a, rfl⟩ b
      rw [Fin.sum_univ_two]
      by_cases hab : a = b
      · simp [hab, hc]
      · simp [hab]
  rw [hset, Finset.card_image_of_injective _ (fun a b hab => congrFun hab 0)]
  simp

theorem card_all_two (J : ℕ) : Fintype.card (Fin 2 → Fin J) = J ^ 2 := by simp

/-- The closing patterns at `m = 2` form a fraction `1 / J` of all `J ^ 2` patterns:
`card(closing) * J ^ 1 = card(all)`; the exponent is `1`. -/
theorem exponent_two (J : ℕ) (c : Fin 2 → R) (hc : c 0 + c 1 = 0) (h0 : c 0 ≠ 0)
    [DecidablePred (Closes J c)] :
    (Finset.univ.filter (Closes J c)).card * J ^ 1 = Fintype.card (Fin 2 → Fin J) := by
  rw [card_closes_two J c hc h0, card_all_two]; ring

/-- **Period 3.**  For `c₀ + c₁ + c₂ = 0` with no `c_i` and no pair sum zero (as for `1, ω, ω²` in a
non-trivial ring), exactly the `J` constant index patterns close formally. -/
theorem card_closes_three (J : ℕ) (c : Fin 3 → R) (hc : c 0 + c 1 + c 2 = 0)
    (h0 : c 0 ≠ 0) (h1 : c 1 ≠ 0) (h2 : c 2 ≠ 0)
    (h01 : c 0 + c 1 ≠ 0) (h02 : c 0 + c 2 ≠ 0) (h12 : c 1 + c 2 ≠ 0)
    [DecidablePred (Closes J c)] :
    (Finset.univ.filter (Closes J c)).card = J := by
  have hset : Finset.univ.filter (Closes J c) =
      Finset.univ.image (fun a : Fin J => (fun _ : Fin 3 => a)) := by
    ext h
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_image]
    constructor
    · intro hcl
      refine ⟨h 0, ?_⟩
      have e01 : h 1 = h 0 := by
        by_contra hne
        by_cases e2 : h 2 = h 0
        · have := hcl (h 0)
          rw [Fin.sum_univ_three] at this
          simp [hne, e2] at this
          exact h02 this
        · by_cases e12 : h 2 = h 1
          · have := hcl (h 1)
            rw [Fin.sum_univ_three] at this
            simp [hne, Ne.symm hne, e12] at this
            exact h12 this
          · have := hcl (h 0)
            rw [Fin.sum_univ_three] at this
            simp [hne, e2] at this
            exact h0 this
      have e02 : h 2 = h 0 := by
        by_contra hne
        have := hcl (h 2)
        rw [Fin.sum_univ_three] at this
        simp [hne, Ne.symm hne, e01] at this
        exact h2 this
      funext i
      fin_cases i
      · rfl
      · exact e01.symm
      · exact e02.symm
    · rintro ⟨a, rfl⟩ b
      rw [Fin.sum_univ_three]
      by_cases hab : a = b
      · simp [hab, hc]
      · simp [hab]
  rw [hset, Finset.card_image_of_injective _ (fun a b hab => congrFun hab 0)]
  simp

theorem card_all_three (J : ℕ) : Fintype.card (Fin 3 → Fin J) = J ^ 3 := by simp

/-- The closing patterns at `m = 3` form a fraction `1 / J ^ 2` of all `J ^ 3` patterns:
`card(closing) * J ^ 2 = card(all)`; the exponent is `2`. -/
theorem exponent_three (J : ℕ) (c : Fin 3 → R) (hc : c 0 + c 1 + c 2 = 0)
    (h0 : c 0 ≠ 0) (h1 : c 1 ≠ 0) (h2 : c 2 ≠ 0)
    (h01 : c 0 + c 1 ≠ 0) (h02 : c 0 + c 2 ≠ 0) (h12 : c 1 + c 2 ≠ 0)
    [DecidablePred (Closes J c)] :
    (Finset.univ.filter (Closes J c)).card * J ^ 2 = Fintype.card (Fin 3 → Fin J) := by
  rw [card_closes_three J c hc h0 h1 h2 h01 h02 h12, card_all_three]; ring

/-- The pattern count for the length-2 vanishing sum `1 + (-1) = 0`. -/
theorem card_closes_two_signs (J : ℕ) [Nontrivial R] [DecidablePred (Closes J (![1, -1] : Fin 2 → R))] :
    (Finset.univ.filter (Closes J (![1, -1] : Fin 2 → R))).card = J :=
  card_closes_two J _ (by simp) (by simp)

/-- The pattern count for the length-3 vanishing sum `1 + ω + ω² = 0` of `μ₆`
(`ω² + ω + 1 = 0`, non-trivial ring). -/
theorem card_closes_three_omega (J : ℕ) {ω : R} (hω : ω ^ 2 + ω + 1 = 0) [Nontrivial R]
    [DecidablePred (Closes J (![1, ω, ω ^ 2] : Fin 3 → R))] :
    (Finset.univ.filter (Closes J (![1, ω, ω ^ 2] : Fin 3 → R))).card = J := by
  have hu : IsUnit ω := isUnit_omega hω
  have e01 : 1 + ω = -ω ^ 2 := by linear_combination hω
  have e02 : 1 + ω ^ 2 = -ω := by linear_combination hω
  have e12 : ω + ω ^ 2 = -1 := by linear_combination hω
  refine card_closes_three J _ ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · simp; linear_combination hω
  · simp
  · simpa using hu.ne_zero
  · simpa using (hu.pow 2).ne_zero
  · simpa [e01] using (hu.pow 2).ne_zero
  · simpa [e02] using hu.ne_zero
  · simp [e12]

end Counting

end OrderSix
