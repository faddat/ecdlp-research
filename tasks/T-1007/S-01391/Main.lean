import Mathlib

namespace Secant

variable {K : Type*} [Field K]

def entry (x : Fin 7 → K) (i : Fin 7) (p : Equiv.Perm (Fin 6)) (j : Fin 6) : K :=
  x (i.succAbove (p j))

def PairData (x k : Fin 7 → K) : Prop :=
  ∀ i, ∃ p : Equiv.Perm (Fin 6),
    entry x i p 0 * entry x i p 1 = k i ∧ entry x i p 2 * entry x i p 3 = k i ∧
      entry x i p 4 * entry x i p 5 = k i

theorem reciprocal (x k : Fin 7 → K) (hd : PairData x k) :
    PairData (fun i => (x i)⁻¹) (fun i => (k i)⁻¹) := by
  intro i
  obtain ⟨p, h₀, h₁, h₂⟩ := hd i
  have pair {a b : K} (h : a * b = k i) : a⁻¹ * b⁻¹ = (k i)⁻¹ := by
    simp [← h, mul_comm]
  exact ⟨p, pair h₀, pair h₁, pair h₂⟩

private theorem split_sum (f : Fin 7 → K) (i : Fin 7) :
    (∑ j, f j) = f i + ∑ j : Fin 6, f (i.succAbove j) := by
  first
    | exact Fin.sum_univ_succAbove f i
    | exact Fin.sum_univ_succAbove i f
    | simpa only [add_comm] using Fin.sum_univ_succAbove f i
    | simpa only [add_comm] using Fin.sum_univ_succAbove i f

private theorem account (f : K → K) (x : Fin 7 → K) (i : Fin 7) (p : Equiv.Perm (Fin 6)) :
    (∑ j, f (x j)) = f (x i) +
      (f (entry x i p 0) + f (entry x i p 1) + f (entry x i p 2) +
       f (entry x i p 3) + f (entry x i p 4) + f (entry x i p 5)) := by
  rw [split_sum (fun j => f (x j)) i, ← Equiv.sum_comp p (fun j : Fin 6 => f (x (i.succAbove j)))]
  simp [entry, Fin.sum_univ_succ, add_assoc]

private theorem product_rel (x k : Fin 7 → K) (hd : PairData x k) (i : Fin 7) :
    x i * k i ^ 3 = ∏ j, x j := by
  obtain ⟨p, h₀, h₁, h₂⟩ := hd i
  have h : (∏ j, x j) = x i * ∏ j : Fin 6, x (i.succAbove j) := by
    first
      | exact Fin.prod_univ_succAbove x i
      | exact Fin.prod_univ_succAbove i x
      | simpa only [mul_comm] using Fin.prod_univ_succAbove x i
      | simpa only [mul_comm] using Fin.prod_univ_succAbove i x
  rw [h, ← Equiv.prod_comp p (fun j : Fin 6 => x (i.succAbove j))]
  calc
    _ = x i * ((entry x i p 0 * entry x i p 1) * (entry x i p 2 * entry x i p 3) *
          (entry x i p 4 * entry x i p 5)) := by rw [h₀, h₁, h₂] <;> ring
    _ = _ := by simp [entry, Fin.prod_univ_succ, mul_assoc]

private theorem sum_rel (x k : Fin 7 → K) (hx : ∀ i, x i ≠ 0) (hd : PairData x k)
    (i : Fin 7) : (∑ j, x j) - x i = k i * ((∑ j, (x j)⁻¹) - (x i)⁻¹) := by
  obtain ⟨p, h₀, h₁, h₂⟩ := hd i
  have pair (u v : Fin 6) (h : entry x i p u * entry x i p v = k i) :
      entry x i p u + entry x i p v = k i * ((entry x i p u)⁻¹ + (entry x i p v)⁻¹) := by
    have hu : entry x i p u ≠ 0 := hx _
    have hv : entry x i p v ≠ 0 := hx _
    rw [← h]
    field_simp [hu, hv] <;> ring
  rw [account (fun a : K => a) x i p, account (fun a : K => a⁻¹) x i p]
  linear_combination pair 0 1 h₀ + pair 2 3 h₁ + pair 4 5 h₂

private def partner : Fin 6 → Fin 6 := ![1,0,3,2,5,4]

private theorem other (i j : Fin 7) (h : i ≠ j) : ∃ t : Fin 6, j.succAbove t = i := by
  have all : ∀ a b : Fin 7, a ≠ b → ∃ t : Fin 6, b.succAbove t = a := by decide
  exact all i j h

private theorem mate (x k : Fin 7 → K) (hd : PairData x k) (i j : Fin 7) (hij : i ≠ j) :
    ∃ t, t ≠ i ∧ x i * x t = k j := by
  obtain ⟨p, h₀, h₁, h₂⟩ := hd j
  have pairs (r : Fin 6) : entry x j p r * entry x j p (partner r) = k j := by
    fin_cases r
    · exact h₀
    · exact (mul_comm _ _).trans h₀
    · exact h₁
    · exact (mul_comm _ _).trans h₁
    · exact h₂
    · exact (mul_comm _ _).trans h₂
  obtain ⟨u, hu⟩ := other i j hij
  let r := p.symm u
  have hr : j.succAbove (p r) = i := by simpa [r] using hu
  refine ⟨j.succAbove (p (partner r)), ?_, ?_⟩
  · intro he
    have hn : ∀ v, partner v ≠ v := by decide
    exact hn r (p.injective (Fin.succAbove_right_injective (he.trans hr.symm)))
  · have he := pairs r
    unfold entry at he
    simpa only [hr] using he

private theorem quadratic_rel (x k : Fin 7 → K) (distinct : Function.Injective x)
    (hx : ∀ i, x i ≠ 0) (hd : PairData x k) (i : Fin 7) :
    k i = (∑ j, k j) - (∑ j, x j) * x i + (x i)^2 := by
  classical
  have kn (j : Fin 7) : k j ≠ 0 := by
    obtain ⟨p, h₀, _, _⟩ := hd j
    rw [← h₀]
    exact mul_ne_zero (hx _) (hx _)
  have kinj : Function.Injective k := by
    intro j l h
    apply distinct
    apply mul_right_cancel₀ (pow_ne_zero 3 (kn l))
    calc
      x j * k l ^ 3 = x j * k j ^ 3 := by rw [h]
      _ = x l * k l ^ 3 := (product_rel x k hd j).trans (product_rel x k hd l).symm
  have chooseMate (j : Fin 7) : ∃ t : Fin 7,
      (j = i → t = i) ∧ (j ≠ i → t ≠ i ∧ x i * x t = k j) := by
    by_cases h : j = i
    · exact ⟨i, fun _ => rfl, fun hn => False.elim (hn h)⟩
    · obtain ⟨t, ht, he⟩ := mate x k hd i j (Ne.symm h)
      exact ⟨t, fun hh => False.elim (h hh), fun _ => ⟨ht, he⟩⟩
  let g (j : Fin 7) := (chooseMate j).choose
  have gi : g i = i := (chooseMate i).choose_spec.1 rfl
  have hn (j : Fin 7) (h : j ≠ i) : g j ≠ i ∧ x i * x (g j) = k j :=
    (chooseMate j).choose_spec.2 h
  have inj : Function.Injective g := by
    intro j l he
    by_cases hj : j = i
    · subst j
      by_contra hl
      exact (hn l (Ne.symm hl)).1 (he.symm.trans gi)
    · by_cases hl : l = i
      · subst l
        exact False.elim ((hn j hj).1 (he.trans gi))
      · apply kinj
        rw [← (hn j hj).2, ← (hn l hl).2, he]
  have sur : Function.Surjective g := by
    first
      | exact Finite.surjective_of_injective g inj
      | exact Finite.surjective_of_injective inj
      | exact (Finite.injective_iff_surjective).mp inj
  let e : Equiv.Perm (Fin 7) := Equiv.ofBijective g ⟨inj, sur⟩
  have hg : (∑ j, x (g j)) = ∑ j, x j := Equiv.sum_comp e x
  have sumX : (∑ j, x j) = x i + ∑ u : Fin 6, x (g (i.succAbove u)) := by
    calc
      _ = ∑ j, x (g j) := hg.symm
      _ = _ := by rw [split_sum (fun j => x (g j)) i, gi]
  have sumK : (∑ j, k j) = k i + ∑ u : Fin 6, x i * x (g (i.succAbove u)) := by
    rw [split_sum k i]
    congr 1
    apply Finset.sum_congr rfl
    intro u _
    have skip : ∀ (j : Fin 7) (v : Fin 6), j.succAbove v ≠ j := by decide
    exact ((hn _ (skip i u)).2).symm
  rw [← Finset.mul_sum] at sumK
  linear_combination -sumK + (x i) * sumX

theorem relations (x k : Fin 7 → K) (distinct : Function.Injective x)
    (hx : ∀ i, x i ≠ 0) (hd : PairData x k) :
    (∀ i, x i * k i ^ 3 = ∏ j, x j) ∧
    (∀ i, (∑ j, x j) - x i = k i * ((∑ j, (x j)⁻¹) - (x i)⁻¹)) ∧
    (∀ i, k i = (∑ j, k j) - (∑ j, x j) * x i + (x i)^2) :=
  ⟨product_rel x k hd, sum_rel x k hx hd, quadratic_rel x k distinct hx hd⟩

end Secant


namespace Secant

open Polynomial

variable {K : Type*} [Field K]

/-- The first coefficient in a cubic that vanishes at seven distinct labels
vanishes over the input field, also in characteristics two, three and seven. -/
private theorem cubic_lead (x : Fin 7 → K) (hin : Function.Injective x) (A B U : K)
    (roots : ∀ i, B * x i ^ 3 - A * B * x i ^ 2 + U * B * x i - U = 0) : B = 0 := by
  let p : Polynomial K := C B * X ^ 3 - C (A * B) * X ^ 2 + C (U * B) * X - C U
  have hd : p.natDegree ≤ 3 := by
    unfold p
    compute_degree
  have hp : p = 0 := by
    apply Polynomial.eq_of_degrees_lt_of_eval_index_eq (v := x) (Finset.univ : Finset (Fin 7))
    · exact fun _ _ _ _ h => hin h
    · apply lt_of_le_of_lt Polynomial.degree_le_natDegree
      simp only [Finset.card_univ, Fintype.card_fin]
      exact_mod_cast (show p.natDegree < 7 by omega)
    · simp
      exact WithBot.bot_lt_coe _
    · intro i _
      simpa [p] using roots i
  have h := congrArg (fun q : Polynomial K => q.coeff 3) hp
  simpa [p, -map_mul, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, Polynomial.coeff_X] using h

private theorem inverse_sum_zero (x k : Fin 7 → K) (hin : Function.Injective x)
    (nz : ∀ i, x i ≠ 0) (A B U : K)
    (pairs : ∀ i, A - x i = k i * (B - (x i)⁻¹))
    (cover : ∀ i, k i = U - A * x i + x i ^ 2) : B = 0 := by
  apply cubic_lead x hin A B U
  intro i
  have eqn : (A - x i) * x i = k i * (B * x i - 1) := by
    rw [pairs i]
    field_simp [nz i]
    <;> ring
  rw [cover i] at eqn
  linear_combination -eqn

/-- Abstract form used to isolate the two applications of the incidence
identities, before and after inverting the projective parameter. -/
theorem power_of_relations (x k : Fin 7 → K) (hin : Function.Injective x) (nz : ∀ i, x i ≠ 0)
    (product : ∀ i, x i * k i ^ 3 = ∏ j, x j)
    (pairs : ∀ i, (∑ j, x j) - x i = k i * ((∑ j, (x j)⁻¹) - (x i)⁻¹))
    (cover : ∀ i, k i = (∑ j, k j) - (∑ j, x j) * x i + x i ^ 2)
    (invPairs : ∀ i, (∑ j, (x j)⁻¹) - (x i)⁻¹ =
      (k i)⁻¹ * ((∑ j, ((x j)⁻¹)⁻¹) - ((x i)⁻¹)⁻¹))
    (invCover : ∀ i, (k i)⁻¹ =
      (∑ j, (k j)⁻¹) - (∑ j, (x j)⁻¹) * (x i)⁻¹ + (x i)⁻¹ ^ 2) :
    ∀ i, x i ^ 7 = ∏ j, x j := by
  have hB := inverse_sum_zero x k hin nz _ _ _ pairs cover
  have hi : Function.Injective (fun i => (x i)⁻¹) :=
    fun _ _ h => hin (inv_injective h)
  have hA := inverse_sum_zero (fun i => (x i)⁻¹) (fun i => (k i)⁻¹)
    hi (fun i => inv_ne_zero (nz i)) _ _ _ invPairs invCover
  simp only [inv_inv] at hA
  intro i
  have h := pairs i
  rw [hA, hB] at h
  have hk : k i = x i ^ 2 := by
    field_simp [nz i] at h
    linear_combination h
  rw [← product i, hk]
  ring

theorem common_seventh_power (x k : Fin 7 → K) (hin : Function.Injective x)
    (nz : ∀ i, x i ≠ 0) (hd : PairData x k) : ∀ i, x i ^ 7 = ∏ j, x j := by
  obtain ⟨prod, pairs, cover⟩ := relations x k hin nz hd
  have hr := relations (fun i => (x i)⁻¹) (fun i => (k i)⁻¹)
    (fun _ _ h => hin (inv_injective h)) (fun i => inv_ne_zero (nz i)) (reciprocal x k hd)
  exact power_of_relations x k hin nz prod pairs cover hr.2.1 hr.2.2

end Secant


/-! Six survivors can be ordered as three pairs with a common sum.
Their power sums constrain the seven possible omitted values. -/

namespace Tangent

variable {K : Type*} [Field K]

def entry (x : Fin 7 → K) (i : Fin 7) (p : Equiv.Perm (Fin 6)) (j : Fin 6) : K :=
  x (i.succAbove (p j))

def Common (x : Fin 7 → K) (i : Fin 7) (s : K) : Prop :=
  ∃ p : Equiv.Perm (Fin 6),
    entry x i p 0 + entry x i p 1 = s ∧ entry x i p 2 + entry x i p 3 = s ∧
      entry x i p 4 + entry x i p 5 = s

def EveryDeletion (x : Fin 7 → K) : Prop := ∀ i, ∃ s, Common x i s

def total (x : Fin 7 → K) : K := ∑ i, x i
def moment (d : ℕ) (x : Fin 7 → K) : K := ∑ i, x i ^ d

private theorem account (f : K → K) (x : Fin 7 → K) (i : Fin 7) (p : Equiv.Perm (Fin 6)) :
    (∑ j, f (x j)) = f (x i) +
      (f (entry x i p 0) + f (entry x i p 1) + f (entry x i p 2) +
       f (entry x i p 3) + f (entry x i p 4) + f (entry x i p 5)) := by
  have hs : (∑ j, f (x j)) = f (x i) + ∑ j : Fin 6, f (x (i.succAbove j)) := by
    first
      | exact Fin.sum_univ_succAbove (fun j => f (x j)) i
      | exact Fin.sum_univ_succAbove i (fun j => f (x j))
      | simpa only [add_comm] using Fin.sum_univ_succAbove (fun j => f (x j)) i
  rw [hs, ← Equiv.sum_comp p (fun j : Fin 6 => f (x (i.succAbove j)))]
  simp [entry, Fin.sum_univ_succ, add_assoc]

theorem sum_condition (x : Fin 7 → K) (i : Fin 7) (s : K) (h : Common x i s) :
    total x = x i + 3 * s := by
  obtain ⟨p,h₀,h₁,h₂⟩ := h
  unfold total
  rw [account (fun a : K => a) x i p]
  linear_combination h₀ + h₁ + h₂

/-- This integral cubic requires no division by 2, 3 or 7. -/
theorem cubic (x : Fin 7 → K) (i : Fin 7) (s : K) (h : Common x i s) :
    -28 * x i ^ 3 + 12 * total x * x i ^ 2 +
      (9 * moment 2 x - 3 * total x ^ 2) * x i +
      (total x ^ 3 - 9 * total x * moment 2 x + 18 * moment 3 x) = 0 := by
  obtain ⟨p,h₀,h₁,h₂⟩ := h
  have hb : entry x i p 1 = s - entry x i p 0 := by linear_combination h₀
  have hd : entry x i p 3 = s - entry x i p 2 := by linear_combination h₁
  have hf : entry x i p 5 = s - entry x i p 4 := by linear_combination h₂
  unfold total moment
  rw [account (fun a : K => a) x i p, account (fun a : K => a ^ 2) x i p,
    account (fun a : K => a ^ 3) x i p, hb, hd, hf]
  ring

theorem centered_cube (x : Fin 7 → K) (each : EveryDeletion x) (hT : total x = 0) (i : Fin 7) :
    28 * x i ^ 3 = 9 * moment 2 x * x i + 18 * moment 3 x := by
  obtain ⟨s, hs⟩ := each i
  have h := cubic x i s hs
  rw [hT] at h
  linear_combination -h

private theorem top_coefficients (A B C D : K) (x : Fin 7 → K) (distinct : Function.Injective x)
    (root : ∀ i, A * x i ^ 3 + B * x i ^ 2 + C * x i + D = 0) : A = 0 ∧ B = 0 := by
  have sec (i j : Fin 7) (hij : i ≠ j) :
      A * ((x i)^2 + x i * x j + (x j)^2) + B * (x i + x j) + C = 0 := by
    apply (mul_eq_zero.mp (show (x i - x j) * _ = 0 from ?_)).resolve_left
      (sub_ne_zero.mpr (fun hh => hij (distinct hh)))
    linear_combination root i - root j
  have third (i j l : Fin 7) (hij : i ≠ j) (hil : i ≠ l) (hjl : j ≠ l) :
      A * (x i + x j + x l) + B = 0 := by
    apply (mul_eq_zero.mp (show (x j - x l) * _ = 0 from ?_)).resolve_left
      (sub_ne_zero.mpr (fun hh => hjl (distinct hh)))
    linear_combination sec i j hij - sec i l hil
  have u := third 0 1 2 (by decide) (by decide) (by decide)
  have v := third 0 1 3 (by decide) (by decide) (by decide)
  have hA : A = 0 := by
    apply (mul_eq_zero.mp (show (x 2 - x 3) * A = 0 from ?_)).resolve_left
      (sub_ne_zero.mpr (fun hh => (by decide : (2 : Fin 7) ≠ 3) (distinct hh)))
    linear_combination u - v
  exact ⟨hA, by simpa [hA] using u⟩

theorem coefficients_vanish (x : Fin 7 → K) (distinct : Function.Injective x) (each : EveryDeletion x) :
    (-28 : K) = 0 ∧ 12 * total x = 0 := by
  apply top_coefficients (-28) (12 * total x) (9 * moment 2 x - 3 * total x ^ 2)
    (total x ^ 3 - 9 * total x * moment 2 x + 18 * moment 3 x) x distinct
  intro i
  obtain ⟨s,hs⟩ := each i
  exact cubic x i s hs

theorem excludes_other_characteristics (x : Fin 7 → K) (distinct : Function.Injective x)
    (h2 : (2 : K) ≠ 0) (h7 : (7 : K) ≠ 0) : ¬ EveryDeletion x := by
  intro each
  have h := (coefficients_vanish x distinct each).1
  have nz := mul_ne_zero (mul_ne_zero h2 h2) h7
  apply nz
  linear_combination -h

theorem characteristic_seven_sum (x : Fin 7 → K) (distinct : Function.Injective x)
    (each : EveryDeletion x) (h7 : (7 : K) = 0) : total x = 0 := by
  have ht := (coefficients_vanish x distinct each).2
  linear_combination 3 * ht - (5 * total x) * h7

private def otherSlot : Fin 6 → Fin 6 := ![1,0,3,2,5,4]

private theorem index_laws :
    (∀ i : Fin 7, ∀ j : Fin 6, i.succAbove j ≠ i) ∧
    (∀ i : Fin 7, ∀ a b : Fin 6, i.succAbove a = i.succAbove b → a = b) ∧
    (∀ i j : Fin 7, j ≠ i → ∃ a : Fin 6, i.succAbove a = j) ∧
    (∀ j : Fin 6, otherSlot j ≠ j) := by decide

theorem partner_exists (x : Fin 7 → K) (i : Fin 7) (s : K) (h : Common x i s)
    (j : Fin 7) (hji : j ≠ i) : ∃ k : Fin 7, k ≠ i ∧ k ≠ j ∧ x j + x k = s := by
  obtain ⟨p,h₀,h₁,h₂⟩ := h
  have pair (u : Fin 6) : entry x i p u + entry x i p (otherSlot u) = s := by
    fin_cases u
    · exact h₀
    · exact (add_comm _ _).trans h₀
    · exact h₁
    · exact (add_comm _ _).trans h₁
    · exact h₂
    · exact (add_comm _ _).trans h₂
  obtain ⟨r, hr⟩ := index_laws.2.2.1 i j hji
  let t := p.symm r
  have hit : i.succAbove (p t) = j := by simpa [t] using hr
  refine ⟨i.succAbove (p (otherSlot t)), index_laws.1 _ _, ?_, ?_⟩
  · intro hh
    exact index_laws.2.2.2 t (p.injective (index_laws.2.1 i _ _ (hh.trans hit.symm)))
  · simpa only [entry, hit] using pair t

noncomputable def translatedPoints (x : Fin 7 → K) : Finset K := by
  classical
  exact insert 0 (Finset.univ.image (fun i => total x + x i))

theorem characteristic_two_subgroup (x : Fin 7 → K) (distinct : Function.Injective x)
    (each : EveryDeletion x) (h2 : (2 : K) = 0) :
    (translatedPoints x).card = 8 ∧
      ∃ H : AddSubgroup K, ∀ t : K, t ∈ H ↔ t = 0 ∨ ∃ i : Fin 7, t = total x + x i := by
  classical
  let y (i : Fin 7) := total x + x i
  have paired (i : Fin 7) : Common x i (y i) := by
    obtain ⟨s,hs⟩ := each i
    have ht := sum_condition x i s hs
    have hy : y i = s := by
      change total x + x i = s
      linear_combination ht + (x i + s) * h2
    rwa [hy]
  have self (t : K) : t + t = 0 := by linear_combination t * h2
  have nz (i : Fin 7) : y i ≠ 0 := by
    intro zero
    obtain ⟨j,hji⟩ := exists_ne i
    obtain ⟨k,_,hkj,hs⟩ := partner_exists x i (y i) (paired i) j hji
    have h : x j = x k := by linear_combination hs + zero - x k * h2
    exact hkj (distinct h).symm
  have yinj : Function.Injective y := by
    intro i j hh
    exact distinct (add_left_cancel hh)
  have notin : 0 ∉ Finset.univ.image y := by
    intro hh
    obtain ⟨i,_,hi⟩ := Finset.mem_image.mp hh
    exact nz i hi
  constructor
  · change (insert 0 (Finset.univ.image y)).card = 8
    rw [Finset.card_insert_of_notMem notin, Finset.card_image_of_injective _ yinj]
    decide
  · let P (t : K) : Prop := t = 0 ∨ ∃ i : Fin 7, t = y i
    have addClosed {a b : K} (ha : P a) (hb : P b) : P (a + b) := by
      rcases ha with rfl | ⟨i,rfl⟩
      · simpa using hb
      rcases hb with rfl | ⟨j,rfl⟩
      · exact Or.inr ⟨i, add_zero _⟩
      by_cases hji : j = i
      · subst j
        exact Or.inl (self _)
      · obtain ⟨k,_,_,hp⟩ := partner_exists x i (y i) (paired i) j hji
        refine Or.inr ⟨k, ?_⟩
        unfold y at hp ⊢
        linear_combination -hp + x j * h2
    let H : AddSubgroup K := {
      carrier := {t | P t}
      zero_mem' := Or.inl rfl
      add_mem' := addClosed
      neg_mem' := by
        intro t ht
        have he : -t = t := by linear_combination -(t * h2)
        simpa only [he] using ht }
    exact ⟨H, fun _ => Iff.rfl⟩

theorem characteristic_seven_reflections (x : Fin 7 → K) (distinct : Function.Injective x)
    (each : EveryDeletion x) (h7 : (7 : K) = 0) (i j : Fin 7) :
    ∃ k : Fin 7, x k = 2 * x i - x j := by
  by_cases hji : j = i
  · subst j
    exact ⟨i, by ring⟩
  · obtain ⟨s, hs⟩ := each i
    have ht := sum_condition x i s hs
    rw [characteristic_seven_sum x distinct each h7] at ht
    have he : s = 2 * x i := by linear_combination 2 * ht + s * h7
    obtain ⟨k,_,_,hk⟩ := partner_exists x i s hs j hji
    exact ⟨k, by linear_combination hk + he⟩

/-- Every nonzero difference of representatives 0,...,6 is coprime to 7. -/
private theorem small_bezout : ∀ i j : Fin 7, i ≠ j →
    ∃ a : Fin 7, ∃ b : Fin 15, ((a.val : ℤ) - 3) * 7 +
      ((b.val : ℤ) - 7) * ((i.val : ℤ) - (j.val : ℤ)) = 1 := by decide

private theorem seven_cast_injective (h7 : (7 : K) = 0) :
    Function.Injective (fun i : Fin 7 => (i.val : K)) := by
  intro i j he
  change (i.val : K) = (j.val : K) at he
  by_contra hn
  obtain ⟨a,b,hZ⟩ := small_bezout i j hn
  have hh := congrArg (fun z : ℤ => (z : K)) hZ
  push_cast at hh
  simpa [h7, he] using hh

/-- The labels form one affine line over the seven-element prime field. -/
theorem characteristic_seven_line (x : Fin 7 → K) (distinct : Function.Injective x)
    (each : EveryDeletion x) (h7 : (7 : K) = 0) :
    ∃ a d : K, d ≠ 0 ∧ Set.range x = Set.range (fun r : Fin 7 => a + (r.val : K) * d) := by
  classical
  let d := 2 * (x 1 - x 0)
  have two : (2 : K) ≠ 0 := by
    intro ht
    exact (one_ne_zero : (1 : K) ≠ 0) (by linear_combination h7 - 3 * ht)
  have hd : d ≠ 0 := mul_ne_zero two (sub_ne_zero.mpr
    (fun h => (by decide : (1 : Fin 7) ≠ 0) (distinct h)))
  have translate (i : Fin 7) : ∃ k : Fin 7, x k = x i + d := by
    obtain ⟨j,hj⟩ := characteristic_seven_reflections x distinct each h7 0 i
    obtain ⟨k,hk⟩ := characteristic_seven_reflections x distinct each h7 1 j
    refine ⟨k, ?_⟩
    dsimp only [d]
    linear_combination hk - hj
  have orbit (n : ℕ) : ∃ k : Fin 7, x k = x 0 + (n : K) * d := by
    induction n with
    | zero => exact ⟨0, by simp⟩
    | succ n ih =>
      obtain ⟨j,hj⟩ := ih
      obtain ⟨k,hk⟩ := translate j
      exact ⟨k, by rw [hk, hj, Nat.cast_succ]; ring⟩
  let line (r : Fin 7) := x 0 + (r.val : K) * d
  have linj : Function.Injective line := by
    intro i j he
    exact seven_cast_injective h7 (mul_right_cancel₀ hd (add_left_cancel he))
  have sub : Finset.univ.image line ⊆ Finset.univ.image x := by
    intro t ht
    obtain ⟨r,_,rfl⟩ := Finset.mem_image.mp ht
    obtain ⟨k,hk⟩ := orbit r.val
    exact Finset.mem_image.mpr ⟨k, Finset.mem_univ _, hk⟩
  have eqF : Finset.univ.image line = Finset.univ.image x :=
    Finset.eq_of_subset_of_card_le sub (by
      rw [Finset.card_image_of_injective _ linj, Finset.card_image_of_injective _ distinct])
  refine ⟨x 0,d,hd,?_⟩
  ext t
  change (∃ i : Fin 7, x i = t) ↔ ∃ r : Fin 7, line r = t
  simpa only [Finset.mem_image, Finset.mem_univ, true_and] using
    (show t ∈ Finset.univ.image x ↔ t ∈ Finset.univ.image line by rw [eqF])

end Tangent


namespace CenterLines

variable {K : Type*} [Field K]

def chord (a b X Y Z : K) : K := a * b * X - (a + b) * Y + Z

theorem secant (a b k : K) : chord a b 1 0 (-k) = 0 ↔ a*b = k := by
  unfold chord
  constructor <;> intro h <;> linear_combination h

theorem tangent (a b k : K) : chord a b 0 1 k = 0 ↔ a+b = k := by
  unfold chord
  constructor <;> intro h <;> linear_combination -h

theorem chord_determinant (a b X Y Z : K) :
    (b - a) * chord a b X Y Z =
      (b-a)*Z + (a^2-b^2)*Y + (a*b^2-a^2*b)*X := by
  unfold chord
  ring

end CenterLines
