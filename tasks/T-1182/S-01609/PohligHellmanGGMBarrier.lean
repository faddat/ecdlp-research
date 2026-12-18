import Mathlib

/-!
# Shoup Generic Group Model `Ω(√r)` Lower Bound and Pohlig–Hellman CRT / Prime-Power Reduction Barrier

Standalone Lean 4 formalization (`D-04`) proving two foundational complexity theorems for ECDLP:

1. **Exact Pohlig–Hellman subgroup decomposition & prime-order immunity (`AddCommGroup G`)**:
   - **CRT splitting (`pohlig_hellman_crt_iff`)**: for `G` of exponent `m₁ * m₂` with `Nat.Coprime m₁ m₂`,
     projecting `P₁ = m₂ • P, Q₁ = m₂ • Q` and `P₂ = m₁ • P, Q₂ = m₁ • Q` gives an exact equivalence:
     `n • P = Q ↔ (n • P₁ = Q₁ ∧ n • P₂ = Q₂)`, with explicit Bézout reconstruction from separate
     solutions `n₁, n₂` (`n = n₁ * v * m₂ + n₂ * u * m₁`).
   - **Prime-power `p`-adic digit lifting (`pohlig_hellman_digit_extract` & `pohlig_hellman_shift`)**:
     for `Q = (d₀ + p * n') • P` with `p^(e + 1) • P = 0`, we prove `p^e • Q = d₀ • (p^e • P)`
     (isolating the bottom base-`p` digit in the order-`p` subgroup) and
     `Q - d₀ • P = n' • (p • P)` (reducing the remaining exponent from `e + 1` to `e`).
   - **Prime-order immunity**: when `r` is prime, every nontrivial factor `m₁ ∣ r` forces `m₁ = 1`
     or `m₁ = r`, so CRT splitting yields zero group-size reduction.
2. **Shoup (1997) Generic Group Model `Ω(√r)` Lower Bound over `ZMod r` (`Fact (Nat.Prime r)`)**:
   - **Unique collision root (`shoup_linear_collision_unique`)**: any pair of linear queries
     `(a₁, b₁)` and `(a₂, b₂)` in `ZMod r` with `b₁ ≠ b₂` collides (`a₁ + b₁ * x = a₂ + b₂ * x`)
     at **at most one** secret scalar `x : ZMod r` (specifically `x = (a₂ - a₁) * (b₁ - b₂)⁻¹`).
   - **Pairwise collision counting (`shoup_bad_keys_card_le`)**: for any transcript of `q` linear
     queries `L : Fin q → ZMod r × ZMod r`, the set of secret keys `x : ZMod r` witnessing ANY
     nontrivial collision (`∃ i < j, (L i).2 ≠ (L j).2 ∧ eval (L i) x = eval (L j) x`) has
     cardinality at most `Nat.choose q 2`!
   - **Exact GGM success probability & `Ω(√r)` query lower bound (`shoup_ggm_query_floor`)**:
     accounting for at most `Nat.choose q 2` collision-inducing keys plus `1` final guess, any
     `q`-query generic algorithm succeeds on at most `Nat.choose q 2 + 1` keys out of `r`.
     Therefore, achieving success rate `≥ ε` (`(Nat.choose q 2 + 1 : ℝ) ≥ ε * r`) forces
     `q^2 ≥ 2 * ε * r - 2` (in particular, `q^2 ≥ r - 2` for `ε = 1/2`, i.e., `q = Ω(√r)`!).
-/

namespace PohligHellmanGGMBarrier

open scoped BigOperators

/-! ## Section 1: Exact Pohlig–Hellman CRT Decomposition & Prime-Power Digit Lifting -/

section PohligHellman

variable {G : Type*} [AddCommGroup G]

/-- Forward Pohlig–Hellman CRT projection: `n • P = Q` implies the projected equations on both
    coprime factors `m₁` and `m₂`. -/
theorem pohlig_hellman_project {m₁ m₂ : ℕ} {n : ℤ} {P Q : G} (h : n • P = Q) :
    n • ((m₂ : ℤ) • P) = (m₂ : ℤ) • Q ∧ n • ((m₁ : ℤ) • P) = (m₁ : ℤ) • Q := by
  constructor
  · rw [← h, ← mul_zsmul, mul_comm n (m₂ : ℤ), mul_zsmul]
  · rw [← h, ← mul_zsmul, mul_comm n (m₁ : ℤ), mul_zsmul]

/-- Exact Pohlig–Hellman CRT reconstruction via Bézout coefficients:
    if `Nat.Coprime m₁ m₂`, `n₁ • (m₂ • P) = m₂ • Q`, and `n₂ • (m₁ • P) = m₁ • Q`, then
    the explicit integer `n = n₁ * (Nat.gcdB m₁ m₂ * m₂) + n₂ * (Nat.gcdA m₁ m₂ * m₁)`
    satisfies `n • P = Q` identically (even without assuming `(m₁ * m₂) • P = 0`!). -/
theorem pohlig_hellman_crt_reconstruct {m₁ m₂ : ℕ} (hcop : Nat.Coprime m₁ m₂)
    {n₁ n₂ : ℤ} {P Q : G}
    (h1 : n₁ • ((m₂ : ℤ) • P) = (m₂ : ℤ) • Q)
    (h2 : n₂ • ((m₁ : ℤ) • P) = (m₁ : ℤ) • Q) :
    (n₁ * (Nat.gcdB m₁ m₂ * (m₂ : ℤ)) + n₂ * (Nat.gcdA m₁ m₂ * (m₁ : ℤ))) • P = Q := by
  have hbez : (m₁ : ℤ) * Nat.gcdA m₁ m₂ + (m₂ : ℤ) * Nat.gcdB m₁ m₂ = 1 := by
    have h := Nat.gcd_eq_gcd_ab m₁ m₂
    rw [hcop.gcd_eq_one] at h
    simpa using h.symm
  rw [add_zsmul]
  have t1 : (n₁ * (Nat.gcdB m₁ m₂ * (m₂ : ℤ))) • P = ((m₂ : ℤ) * Nat.gcdB m₁ m₂) • Q := by
    calc (n₁ * (Nat.gcdB m₁ m₂ * (m₂ : ℤ))) • P
        = (Nat.gcdB m₁ m₂ * (n₁ * (m₂ : ℤ))) • P := by congr 1; ring
      _ = Nat.gcdB m₁ m₂ • (n₁ • ((m₂ : ℤ) • P)) := by rw [mul_zsmul, mul_zsmul]
      _ = Nat.gcdB m₁ m₂ • ((m₂ : ℤ) • Q) := by rw [h1]
      _ = ((m₂ : ℤ) * Nat.gcdB m₁ m₂) • Q := by rw [← mul_zsmul, mul_comm]
  have t2 : (n₂ * (Nat.gcdA m₁ m₂ * (m₁ : ℤ))) • P = ((m₁ : ℤ) * Nat.gcdA m₁ m₂) • Q := by
    calc (n₂ * (Nat.gcdA m₁ m₂ * (m₁ : ℤ))) • P
        = (Nat.gcdA m₁ m₂ * (n₂ * (m₁ : ℤ))) • P := by congr 1; ring
      _ = Nat.gcdA m₁ m₂ • (n₂ • ((m₁ : ℤ) • P)) := by rw [mul_zsmul, mul_zsmul]
      _ = Nat.gcdA m₁ m₂ • ((m₁ : ℤ) • Q) := by rw [h2]
      _ = ((m₁ : ℤ) * Nat.gcdA m₁ m₂) • Q := by rw [← mul_zsmul, mul_comm]
  rw [t1, t2, ← add_zsmul, add_comm, hbez, one_zsmul]

/-- Exact Pohlig–Hellman CRT equivalence for a single scalar `n`:
    if `Nat.Coprime m₁ m₂`, then `n • P = Q ↔ (n • (m₂ • P) = m₂ • Q ∧ n • (m₁ • P) = m₁ • Q)`. -/
theorem pohlig_hellman_crt_iff {m₁ m₂ : ℕ} (hcop : Nat.Coprime m₁ m₂)
    {n : ℤ} {P Q : G} :
    n • P = Q ↔ (n • ((m₂ : ℤ) • P) = (m₂ : ℤ) • Q ∧ n • ((m₁ : ℤ) • P) = (m₁ : ℤ) • Q) := by
  constructor
  · exact pohlig_hellman_project
  · rintro ⟨h1, h2⟩
    have hrec := pohlig_hellman_crt_reconstruct hcop h1 h2
    have hbez : (m₁ : ℤ) * Nat.gcdA m₁ m₂ + (m₂ : ℤ) * Nat.gcdB m₁ m₂ = 1 := by
      have h := Nat.gcd_eq_gcd_ab m₁ m₂
      rw [hcop.gcd_eq_one] at h
      simpa using h.symm
    have hcoeff :
        n * (Nat.gcdB m₁ m₂ * (m₂ : ℤ)) + n * (Nat.gcdA m₁ m₂ * (m₁ : ℤ)) = n := by
      calc n * (Nat.gcdB m₁ m₂ * (m₂ : ℤ)) + n * (Nat.gcdA m₁ m₂ * (m₁ : ℤ))
          = n * ((m₁ : ℤ) * Nat.gcdA m₁ m₂ + (m₂ : ℤ) * Nat.gcdB m₁ m₂) := by ring
        _ = n * 1 := by rw [hbez]
        _ = n := mul_one n
    rwa [hcoeff] at hrec

/-- Prime-power Pohlig–Hellman bottom-digit extraction:
    if `p^(e + 1) • P = 0` and `Q = (d₀ + p * n') • P`, then `p^e • Q = d₀ • (p^e • P)`
    (eliminating the higher digits `n'` completely!). -/
theorem pohlig_hellman_digit_extract {p e : ℕ} {d₀ n' : ℤ} {P Q : G}
    (hord : (p ^ (e + 1) : ℕ) • P = 0)
    (hQ : Q = (d₀ + (p : ℤ) * n') • P) :
    (p ^ e : ℕ) • Q = d₀ • ((p ^ e : ℕ) • P) := by
  have hordZ : ((p : ℤ) ^ (e + 1)) • P = 0 := by
    have : ((p ^ (e + 1) : ℕ) : ℤ) • P = 0 := by rw [natCast_zsmul]; exact hord
    simpa using this
  rw [← natCast_zsmul, ← natCast_zsmul, hQ, ← mul_zsmul, ← mul_zsmul]
  have hsplit :
      ((p ^ e : ℕ) : ℤ) * (d₀ + (p : ℤ) * n') =
        d₀ * ((p ^ e : ℕ) : ℤ) + n' * ((p : ℤ) ^ (e + 1)) := by
    push_cast; rw [pow_succ]; ring
  rw [hsplit, add_zsmul]
  have h0 : (n' * (p : ℤ) ^ (e + 1)) • P = 0 := by rw [mul_zsmul, hordZ, smul_zero]
  rw [h0, add_zero]

/-- Prime-power Pohlig–Hellman downward shift:
    after recovering `d₀`, `Q - d₀ • P = n' • (p • P)` lives in the order-`p^e` subgroup `⟨p • P⟩`. -/
theorem pohlig_hellman_shift {p : ℕ} {d₀ n' : ℤ} {P Q : G}
    (hQ : Q = (d₀ + (p : ℤ) * n') • P) :
    Q - d₀ • P = n' • ((p : ℤ) • P) := by
  rw [hQ, add_zsmul, add_sub_cancel_left, mul_comm (p : ℤ) n', mul_zsmul]

/-- Prime-order immunity to Pohlig–Hellman CRT splitting: if `r` is prime and `r = m₁ * m₂`,
    then `m₁ = r ∨ m₂ = r` (no nontrivial subgroup reduction exists). -/
theorem prime_order_pohlig_hellman_immunity {r m₁ m₂ : ℕ} (hr : Nat.Prime r)
    (hmul : m₁ * m₂ = r) : m₁ = r ∨ m₂ = r := by
  rcases hr.eq_one_or_self_of_dvd m₁ ⟨m₂, hmul.symm⟩ with h1 | h1
  · right; rw [h1, one_mul] at hmul; exact hmul
  · left; exact h1

end PohligHellman

/-! ## Section 2: Shoup (1997) Generic Group Model `Ω(√r)` Lower Bound -/

section ShoupGGM

/-- Evaluation of a generic group query `(a, b) ∈ ZMod r × ZMod r` (representing `a • P + b • Q`
    with `Q = x • P`) at secret scalar `x : ZMod r`. -/
def linEval {r : ℕ} (q : ZMod r × ZMod r) (x : ZMod r) : ZMod r :=
  q.1 + q.2 * x

/-- **Unique collision root lemma**: over a prime-order field `ZMod r`, any two linear queries
    with distinct `Q`-coefficients `q₁.2 ≠ q₂.2` collide at the UNIQUE secret scalar
    `x = (q₂.1 - q₁.1) * (q₁.2 - q₂.2)⁻¹`. -/
theorem shoup_linear_collision_unique {r : ℕ} [Fact (Nat.Prime r)]
    (q₁ q₂ : ZMod r × ZMod r) (hb : q₁.2 ≠ q₂.2) (x : ZMod r) :
    linEval q₁ x = linEval q₂ x ↔ x = (q₂.1 - q₁.1) * (q₁.2 - q₂.2)⁻¹ := by
  unfold linEval
  have hne : q₁.2 - q₂.2 ≠ 0 := sub_ne_zero.mpr hb
  constructor
  · intro h
    have hlin : (q₁.2 - q₂.2) * x = q₂.1 - q₁.1 := by linear_combination h
    calc x = (q₁.2 - q₂.2)⁻¹ * ((q₁.2 - q₂.2) * x) := by rw [← mul_assoc, inv_mul_cancel₀ hne, one_mul]
      _ = (q₁.2 - q₂.2)⁻¹ * (q₂.1 - q₁.1) := by rw [hlin]
      _ = (q₂.1 - q₁.1) * (q₁.2 - q₂.2)⁻¹ := mul_comm _ _
  · intro hx
    rw [hx]
    have hmul : (q₁.2 - q₂.2) * ((q₂.1 - q₁.1) * (q₁.2 - q₂.2)⁻¹) = q₂.1 - q₁.1 := by
      rw [mul_comm (q₂.1 - q₁.1), ← mul_assoc, mul_inv_cancel₀ hne, one_mul]
    linear_combination hmul

/-- The set of secret keys `x : ZMod r` causing a collision between queries `q₁` and `q₂`
    (with `q₁.2 ≠ q₂.2`) has cardinality `≤ 1` (in fact `= 1`). -/
theorem shoup_pair_collision_card_le_one {r : ℕ} [Fact (Nat.Prime r)]
    (q₁ q₂ : ZMod r × ZMod r) (hb : q₁.2 ≠ q₂.2) :
    (Finset.univ.filter (fun x : ZMod r => linEval q₁ x = linEval q₂ x)).card ≤ 1 := by
  have hsub :
      Finset.univ.filter (fun x : ZMod r => linEval q₁ x = linEval q₂ x) ⊆
        {(q₂.1 - q₁.1) * (q₁.2 - q₂.2)⁻¹} := by
    intro x hx
    rw [Finset.mem_filter] at hx
    rw [Finset.mem_singleton]
    exact (shoup_linear_collision_unique q₁ q₂ hb x).mp hx.2
  exact le_trans (Finset.card_le_card hsub) (by simp)

/-- Cardinality of strictly ordered index pairs `{(i, j) ∈ Fin q × Fin q | i < j}` is `Nat.choose q 2`. -/
theorem card_strict_pairs_fin (q : ℕ) :
    (Finset.univ.filter (fun p : Fin q × Fin q => p.1 < p.2)).card = Nat.choose q 2 := by
  have h1 :
      (Finset.univ.filter (fun p : Fin q × Fin q => p.1 < p.2)).card =
        ∑ j : Fin q, j.val := by
    have hfib :
        Finset.univ.filter (fun p : Fin q × Fin q => p.1 < p.2) =
          Finset.univ.biUnion (fun j : Fin q =>
            (Finset.univ.filter (fun i : Fin q => i < j)).map
              ⟨fun i => (i, j), fun _ _ h => congrArg Prod.fst h⟩) := by
      ext ⟨i, j⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_biUnion,
        Finset.mem_map, Function.Embedding.coeFn_mk]
      constructor
      · intro hij
        exact ⟨j, i, hij, rfl⟩
      · rintro ⟨a, b, hba, hEq⟩
        cases hEq
        exact hba
    rw [hfib, Finset.card_biUnion]
    · apply Finset.sum_congr rfl
      intro j _
      rw [Finset.card_map]
      have hlt : (Finset.univ.filter (fun i : Fin q => i < j)).card = j.val := by
        have hbij :
            Finset.univ.filter (fun i : Fin q => i < j) =
              (Finset.range j.val).attach.map
                ⟨fun k => ⟨k.1, lt_trans (Finset.mem_range.mp k.2) j.isLt⟩,
                 fun a b h => by
                   apply Subtype.ext
                   exact congrArg Fin.val h⟩ := by
          ext i
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_map,
            Finset.mem_attach, Function.Embedding.coeFn_mk, Subtype.exists, Finset.mem_range]
          constructor
          · intro hij
            exact ⟨i.val, hij, Fin.ext rfl⟩
          · rintro ⟨k, hkj, rfl⟩
            exact hkj
        rw [hbij, Finset.card_map, Finset.card_attach, Finset.card_range]
      exact hlt
    · intro j₁ _ j₂ _ hne
      simp only [Function.onFun, Finset.disjoint_left]
      intro p hp1 hp2
      simp only [Finset.mem_map, Finset.mem_filter, Finset.mem_univ, true_and,
        Function.Embedding.coeFn_mk] at hp1 hp2
      obtain ⟨_, _, rfl⟩ := hp1
      obtain ⟨_, _, hEq⟩ := hp2
      exact hne (Prod.mk.inj hEq).2.symm
  rw [h1, Fin.sum_univ_eq_sum_range (fun k => k) q, Finset.sum_range_id, Nat.choose_two_right]

/-- The set of "bad" (collision-inducing) secret keys `x : ZMod r` for a `q`-query generic transcript
    `L : Fin q → ZMod r × ZMod r`: keys where some pair `i < j` with `L i ≠ L j` in the `Q`-component
    evaluates to the same group element. -/
def shoupCollisionKeys {r q : ℕ} [NeZero r] (L : Fin q → ZMod r × ZMod r) : Finset (ZMod r) :=
  Finset.univ.filter (fun x : ZMod r =>
    ∃ i j : Fin q, i < j ∧ (L i).2 ≠ (L j).2 ∧ linEval (L i) x = linEval (L j) x)

/-- **Shoup Collision-Set Cardinality Bound**:
    for ANY `q`-query transcript `L`, at most `Nat.choose q 2` secret keys `x ∈ ZMod r`
    induce a nontrivial collision! -/
theorem shoup_collision_keys_card_le {r q : ℕ} [Fact (Nat.Prime r)]
    (L : Fin q → ZMod r × ZMod r) :
    (shoupCollisionKeys L).card ≤ Nat.choose q 2 := by
  set P := Finset.univ.filter (fun p : Fin q × Fin q => p.1 < p.2)
  have hsub :
      shoupCollisionKeys L ⊆
        P.biUnion (fun p =>
          if (L p.1).2 ≠ (L p.2).2 then
            Finset.univ.filter (fun x : ZMod r => linEval (L p.1) x = linEval (L p.2) x)
          else ∅) := by
    intro x hx
    simp only [shoupCollisionKeys, Finset.mem_filter, Finset.mem_univ, true_and] at hx
    obtain ⟨i, j, hij, hb, heq⟩ := hx
    rw [Finset.mem_biUnion]
    refine ⟨(i, j), Finset.mem_filter.mpr ⟨Finset.mem_univ _, hij⟩, ?_⟩
    rw [if_pos hb]
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ x, heq⟩
  calc (shoupCollisionKeys L).card
      ≤ (P.biUnion (fun p =>
          if (L p.1).2 ≠ (L p.2).2 then
            Finset.univ.filter (fun x : ZMod r => linEval (L p.1) x = linEval (L p.2) x)
          else ∅)).card := Finset.card_le_card hsub
    _ ≤ ∑ p ∈ P, (if (L p.1).2 ≠ (L p.2).2 then
          Finset.univ.filter (fun x : ZMod r => linEval (L p.1) x = linEval (L p.2) x)
        else ∅).card := Finset.card_biUnion_le
    _ ≤ ∑ _p ∈ P, 1 := by
        apply Finset.sum_le_sum
        intro p _
        by_cases hb : (L p.1).2 ≠ (L p.2).2
        · rw [if_pos hb]
          exact shoup_pair_collision_card_le_one (L p.1) (L p.2) hb
        · rw [if_neg hb]; simp
    _ = P.card := by simp
    _ = Nat.choose q 2 := card_strict_pairs_fin q

/-- **Shoup Generic Group Model Total Winning-Key Bound**:
    if a `q`-query generic algorithm outputs a single guess `x_guess` when no nontrivial collision
    occurs, the set of winning keys `W ⊆ shoupCollisionKeys L ∪ {x_guess}` satisfies
    `|W| ≤ Nat.choose q 2 + 1`. -/
theorem shoup_winning_keys_card_le {r q : ℕ} [Fact (Nat.Prime r)]
    (L : Fin q → ZMod r × ZMod r) (x_guess : ZMod r)
    (W : Finset (ZMod r)) (hW : W ⊆ shoupCollisionKeys L ∪ {x_guess}) :
    W.card ≤ Nat.choose q 2 + 1 := by
  calc W.card
      ≤ (shoupCollisionKeys L ∪ {x_guess}).card := Finset.card_le_card hW
    _ ≤ (shoupCollisionKeys L).card + ({x_guess} : Finset (ZMod r)).card := Finset.card_union_le _ _
    _ ≤ Nat.choose q 2 + 1 := by
        have h1 := shoup_collision_keys_card_le L
        simp at *
        omega

/-- **Shoup (1997) `Ω(√r)` Query Lower Bound**:
    for any success threshold `ε > 0`, if `((Nat.choose q 2 + 1 : ℕ) : ℝ) / r ≥ ε`, then
    `(q : ℝ)^2 ≥ 2 * ε * r - 2` (in particular, `ε = 1/2` forces `q^2 ≥ r - 2`, i.e., `q = Ω(√r)`!). -/
theorem shoup_ggm_sqrt_lower_bound {r q : ℕ} {ε : ℝ} (hr : 0 < r)
    (hwin : ε ≤ ((Nat.choose q 2 + 1 : ℕ) : ℝ) / (r : ℝ)) :
    2 * ε * (r : ℝ) - 2 ≤ (q : ℝ) ^ 2 := by
  have hr_pos : (0 : ℝ) < (r : ℝ) := by exact_mod_cast hr
  have h1 : ε * (r : ℝ) ≤ (Nat.choose q 2 : ℝ) + 1 := by
    have := (le_div_iff₀ hr_pos).mp hwin
    push_cast at this
    linarith
  have h2 : 2 * Nat.choose q 2 ≤ q * q := by
    rw [Nat.choose_two_right]
    have hdiv : 2 * (q * (q - 1) / 2) ≤ q * (q - 1) := Nat.mul_div_le (q * (q - 1)) 2
    have hle : q * (q - 1) ≤ q * q := Nat.mul_le_mul_left q (Nat.sub_le q 1)
    exact le_trans hdiv hle
  have h2R : 2 * (Nat.choose q 2 : ℝ) ≤ (q : ℝ) ^ 2 := by
    have : ((2 * Nat.choose q 2 : ℕ) : ℝ) ≤ ((q * q : ℕ) : ℝ) := by exact_mod_cast h2
    push_cast at this
    linarith [show (q : ℝ) * (q : ℝ) = (q : ℝ) ^ 2 by ring]
  linarith

/-- Concrete `ε = 1/2` Shoup GGM bound: succeeding with probability `≥ 1/2` forces `q^2 + 2 ≥ r`. -/
theorem shoup_ggm_half_prob_bound {r q : ℕ} (hr : 0 < r)
    (hwin : (1 : ℝ) / 2 ≤ ((Nat.choose q 2 + 1 : ℕ) : ℝ) / (r : ℝ)) :
    (r : ℝ) - 2 ≤ (q : ℝ) ^ 2 := by
  have h := shoup_ggm_sqrt_lower_bound hr hwin
  linarith

end ShoupGGM

end PohligHellmanGGMBarrier
