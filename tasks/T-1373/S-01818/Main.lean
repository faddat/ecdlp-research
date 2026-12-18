import Mathlib

/-!
# R33.1 Finite noisy equality-oracle generic-group lower bound

Finite model. There are `r` candidate secrets (`Fin r`). A deterministic
strategy makes `T` equality queries; for secret `n` its truthful answer
vector is `a n : Fin T -> Bool`. (Adaptivity is collapsed into `a`: the
truthful answers along the adaptive path are still a single vector in
`Bool^T`, and the counting bound below uses only that.) Noise is
adversarial with at most `f` flipped answers: the received transcript is
`a n xor e` where `e : Fin T -> Bool` has Hamming weight at most `f`.
A deterministic decoder `D` maps received transcripts to a guessed secret.
Secret `n` is *solved* if `D (a n xor e) = n` for every admissible error
`e`. This is worst-case (adversarial-lie) semantics; no independence or
randomization assumption is used. The `epsilon`-noise model with
independent flips is the special case where the adversary is restricted
to typical error patterns; the bound here holds for every pattern of
weight at most `f`, hence in particular with probability at least
`1 - Pr[Bin(T, epsilon) > f]` under independent flips.

Main bound: if `K` secrets are solved and `V(T,f)` is the number of
admissible error patterns, then `K * V(T,f) <= 2^T`, and `K <= r`.
At `f = 0` (truthful oracle) this reduces to `K <= 2^T`, the finite
transcript-counting form of the Shoup bound for equality queries.
For `f >= 1`, `V(T,f) >= T + 1`, giving the explicit degradation
`K * (T + 1) <= 2^T`. No `o(sqrt r)` claim is made; this is a finite
counting barrier for the equality-oracle model only.
-/

namespace NoisyOracle

/-- Pointwise xor of answer vectors. -/
def vxor {T : Nat} (x e : Fin T -> Bool) : Fin T -> Bool :=
  fun i => xor (x i) (e i)

/-- Hamming weight of an error pattern. -/
def weight {T : Nat} (e : Fin T -> Bool) : Nat :=
  (Finset.univ.filter (fun i => e i = true)).card

/-- Admissible error patterns: weight at most `f`. -/
def errors (T f : Nat) : Finset (Fin T -> Bool) :=
  Finset.univ.filter (fun e => weight e <= f)

/-- `V(T,f)`, the number of admissible error patterns. -/
def V (T f : Nat) : Nat := (errors T f).card

theorem vxor_cancel_left {T : Nat} {x : Fin T -> Bool} {e e' : Fin T -> Bool}
    (h : vxor x e = vxor x e') : e = e' := by
  funext i
  have hi := congrFun h i
  simp only [vxor] at hi
  cases hx : x i <;> cases he : e i <;> cases he' : e' i <;> simp_all

/-- Main counting bound. `S` is the set of solved secrets, `a` the
truthful transcript map, `D` the deterministic decoder. -/
theorem card_mul_V_le {r T f : Nat} (a : Fin r -> (Fin T -> Bool))
    (D : (Fin T -> Bool) -> Fin r) (S : Finset (Fin r))
    (hS : ∀ n ∈ S, ∀ e ∈ errors T f, D (vxor (a n) e) = n) :
    S.card * V T f <= 2 ^ T := by
  have hinj : Set.InjOn (fun p : Fin r × (Fin T -> Bool) => vxor (a p.1) p.2)
      ↑(S ×ˢ errors T f) := by
    intro p hp q hq hpq
    simp only [Finset.coe_product, Set.mem_prod, Finset.mem_coe] at hp hq
    have h1 : D (vxor (a p.1) p.2) = p.1 := hS p.1 hp.1 p.2 hp.2
    have h2 : D (vxor (a q.1) q.2) = q.1 := hS q.1 hq.1 q.2 hq.2
    simp only [] at hpq
    rw [hpq] at h1
    have hnm : p.1 = q.1 := by rw [← h1, h2]
    have hee : p.2 = q.2 := by
      apply vxor_cancel_left (x := a q.1)
      rw [hnm] at hpq; exact hpq
    exact Prod.ext hnm hee
  have hcard := Finset.card_le_card_of_injOn
    (s := S ×ˢ errors T f) (t := (Finset.univ : Finset (Fin T -> Bool)))
    (fun p : Fin r × (Fin T -> Bool) => vxor (a p.1) p.2)
    (fun p _ => Finset.mem_univ _) hinj
  rw [Finset.card_product] at hcard
  have huniv : (Finset.univ : Finset (Fin T -> Bool)).card = 2 ^ T := by
    rw [Finset.card_univ, Fintype.card_fun]
    simp
  rw [huniv] at hcard
  exact hcard

/-- Trivial bound: solved secrets are among all `r` secrets. -/
theorem card_le_r {r : Nat} (S : Finset (Fin r)) : S.card <= r := by
  calc S.card <= (Finset.univ : Finset (Fin r)).card :=
        Finset.card_le_card (Finset.subset_univ S)
    _ = r := by simp

/-- Truthful case `f = 0`: `V(T,0) = 1`, so `K <= 2^T`. -/
theorem V_zero (T : Nat) : V T 0 = 1 := by
  have : errors T 0 = {fun _ => false} := by
    ext e
    simp only [errors, Finset.mem_filter, Finset.mem_univ, true_and,
      Finset.mem_singleton]
    constructor
    · intro h
      funext i
      by_contra hi
      have htrue : e i = true := by
        cases h' : e i with
        | false => exact absurd h' hi
        | true => rfl
      have : i ∈ Finset.univ.filter (fun j => e j = true) := by
        simp [htrue]
      have hpos : 0 < weight e := Finset.card_pos.mpr ⟨i, this⟩
      omega
    · intro h
      rw [h]
      simp [weight]
  rw [V, this, Finset.card_singleton]

theorem card_le_pow_of_truthful {r T : Nat} (a : Fin r -> (Fin T -> Bool))
    (D : (Fin T -> Bool) -> Fin r) (S : Finset (Fin r))
    (hS : ∀ n ∈ S, ∀ e ∈ errors T 0, D (vxor (a n) e) = n) :
    S.card <= 2 ^ T := by
  have h := card_mul_V_le a D S hS
  rw [V_zero, Nat.mul_one] at h
  exact h

/-- For `f >= 1` there are at least `T + 1` admissible errors
(the zero pattern and the `T` single flips). -/
theorem V_ge_of_pos {T f : Nat} (hf : 1 <= f) : T + 1 <= V T f := by
  classical
  let single : Fin T -> (Fin T -> Bool) := fun i j => decide (j = i)
  have hsub : insert (fun _ => false) (Finset.univ.image single) ⊆ errors T f := by
    intro e he
    simp only [Finset.mem_insert, Finset.mem_image, Finset.mem_univ, true_and] at he
    simp only [errors, Finset.mem_filter, Finset.mem_univ, true_and]
    rcases he with rfl | ⟨i, rfl⟩
    · simp [weight]
    · have hw : weight (single i) = 1 := by
        rw [weight]
        have : (Finset.univ.filter (fun j => single i j = true)) = {i} := by
          ext j
          simp [single, eq_comm]
        rw [this, Finset.card_singleton]
      omega
  have hcard := Finset.card_le_card hsub
  have hdisj : (fun _ => false) ∉ Finset.univ.image single := by
    simp only [Finset.mem_image, Finset.mem_univ, true_and]
    rintro ⟨i, hi⟩
    have := congrFun hi i
    simp [single] at this
  have hinj : Function.Injective single := by
    intro i j hij
    by_contra hne
    have := congrFun hij i
    simp [single, hne] at this
  rw [Finset.card_insert_of_notMem hdisj,
    Finset.card_image_of_injective _ hinj, Finset.card_univ,
    Fintype.card_fin] at hcard
  exact hcard

/-- Explicit degradation for `f >= 1`: `K * (T + 1) <= 2^T`. -/
theorem card_mul_succ_le_of_pos {r T f : Nat} (hf : 1 <= f)
    (a : Fin r -> (Fin T -> Bool)) (D : (Fin T -> Bool) -> Fin r)
    (S : Finset (Fin r))
    (hS : ∀ n ∈ S, ∀ e ∈ errors T f, D (vxor (a n) e) = n) :
    S.card * (T + 1) <= 2 ^ T :=
  le_trans (Nat.mul_le_mul_left _ (V_ge_of_pos hf)) (card_mul_V_le a D S hS)

/-- Success-fraction form: for uniform secret, `K / r <= 2^T / (r * V)`
whenever `r > 0` and `V > 0`, stated cross-multiplied to stay in `Nat`. -/
theorem success_fraction_bound {r T f : Nat} (a : Fin r -> (Fin T -> Bool))
    (D : (Fin T -> Bool) -> Fin r) (S : Finset (Fin r))
    (hS : ∀ n ∈ S, ∀ e ∈ errors T f, D (vxor (a n) e) = n) :
    S.card * V T f <= 2 ^ T ∧ S.card <= r :=
  ⟨card_mul_V_le a D S hS, card_le_r S⟩

/-- Small sanity instance: `T = 3`, `f = 1` gives `V >= 4`, so at most
`2` secrets can be solved (`K * 4 <= 8`). -/
example : V 3 1 >= 4 := V_ge_of_pos (by norm_num)

example {r : Nat} (a : Fin r -> (Fin 3 -> Bool))
    (D : (Fin 3 -> Bool) -> Fin r) (S : Finset (Fin r))
    (hS : ∀ n ∈ S, ∀ e ∈ errors 3 1, D (vxor (a n) e) = n) :
    S.card <= 2 := by
  have h := card_mul_succ_le_of_pos (by norm_num) a D S hS
  norm_num at h ⊢
  omega

/-- Small sanity instance: truthful `T = 2` solves at most `4` secrets. -/
example {r : Nat} (a : Fin r -> (Fin 2 -> Bool))
    (D : (Fin 2 -> Bool) -> Fin r) (S : Finset (Fin r))
    (hS : ∀ n ∈ S, ∀ e ∈ errors 2 0, D (vxor (a n) e) = n) :
    S.card <= 4 := by
  have h := card_le_pow_of_truthful a D S hS
  norm_num at h ⊢
  exact h

end NoisyOracle
