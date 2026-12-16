import Mathlib

namespace AffineIncidence

theorem four_line_identity {R : Type*} [CommRing R] {a b c d e f u v : R}
    (hd : u * (d - b) = d - a) (he : v * (e - c) = e - a)
    (hf : u * (f - b) = v * (f - c)) :
    (d - a) * (e - c) * (f - b) = (e - a) * (d - b) * (f - c) := by
  calc
    (d - a) * (e - c) * (f - b) = (d - b) * (e - c) * (u * (f - b)) := by
      rw [← hd] <;> ring
    _ = (d - b) * (e - c) * (v * (f - c)) := by rw [hf]
    _ = (e - a) * (d - b) * (f - c) := by rw [← he] <;> ring

theorem sixth_label_unique {F : Type*} [Field F] {a b c d e f g : F}
    (hda : d ≠ a) (hec : e ≠ c) (hbc : b ≠ c)
    (hf : (d - a) * (e - c) * (f - b) = (e - a) * (d - b) * (f - c))
    (hg : (d - a) * (e - c) * (g - b) = (e - a) * (d - b) * (g - c)) :
    f = g := by
  let A := (d - a) * (e - c)
  let B := (e - a) * (d - b)
  change A * (f - b) = B * (f - c) at hf
  change A * (g - b) = B * (g - c) at hg
  have hA : A ≠ 0 := mul_ne_zero (sub_ne_zero.mpr hda) (sub_ne_zero.mpr hec)
  have hAB : A ≠ B := by
    intro heq
    have hcommon : A * (f - b) = A * (f - c) := hf.trans (by rw [heq])
    have hz : A * (c - b) = 0 := by linear_combination hcommon
    have hcb : c - b = 0 := (mul_eq_zero.mp hz).resolve_left hA
    exact hbc (sub_eq_zero.mp hcb).symm
  have hz : (A - B) * (f - g) = 0 := by linear_combination hf - hg
  exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr hAB))

theorem four_affine_forms_identity {F : Type*} [Field F]
    {u₀ u₁ u₂ u₃ v₀ v₁ v₂ v₃ a b c d e f : F} (hslope : u₀ ≠ u₁)
    (ha : u₀ * a + v₀ = u₁ * a + v₁) (hb : u₀ * b + v₀ = u₂ * b + v₂)
    (hc : u₀ * c + v₀ = u₃ * c + v₃) (hd : u₁ * d + v₁ = u₂ * d + v₂)
    (he : u₁ * e + v₁ = u₃ * e + v₃) (hf : u₂ * f + v₂ = u₃ * f + v₃) :
    (d - a) * (e - c) * (f - b) = (e - a) * (d - b) * (f - c) := by
  have hp : u₁ - u₀ ≠ 0 := sub_ne_zero.mpr hslope.symm
  have hd' : (u₂ - u₀) * (d - b) = (u₁ - u₀) * (d - a) := by
    linear_combination hb - ha - hd
  have he' : (u₃ - u₀) * (e - c) = (u₁ - u₀) * (e - a) := by
    linear_combination hc - ha - he
  have hf' : (u₂ - u₀) * (f - b) = (u₃ - u₀) * (f - c) := by
    linear_combination hb - hc + hf
  apply four_line_identity (u := (u₁ - u₀)⁻¹ * (u₂ - u₀)) (v := (u₁ - u₀)⁻¹ * (u₃ - u₀))
  · rw [mul_assoc, hd', ← mul_assoc, inv_mul_cancel₀ hp, one_mul]
  · rw [mul_assoc, he', ← mul_assoc, inv_mul_cancel₀ hp, one_mul]
  · simpa only [mul_assoc] using congrArg (fun z : F => (u₁ - u₀)⁻¹ * z) hf'

end AffineIncidence

namespace AffineIncidence

theorem k4_free_edge_bound {V : Type*} [Fintype V] (G : SimpleGraph V)
    [DecidableRel G.Adj] (hG : G.CliqueFree 4) :
    G.edgeFinset.card ≤ (Fintype.card V) ^ 2 / 3 := by
  simpa only [SimpleGraph.turanNumber_three] using
    (SimpleGraph.CliqueFree.card_edgeFinset_le (r := 3) hG)

theorem k4_free_root_bound {V Root : Type*} [Fintype V] [Fintype Root]
    (G : SimpleGraph V) [DecidableRel G.Adj] (hG : G.CliqueFree 4)
    (representative : Root ↪ ↥G.edgeFinset) :
    Fintype.card Root ≤ (Fintype.card V) ^ 2 / 3 := by
  have hcard := Fintype.card_le_of_injective representative representative.injective
  exact (show Fintype.card Root ≤ G.edgeFinset.card by simpa only [Fintype.card_coe] using hcard).trans
    (k4_free_edge_bound G hG)

end AffineIncidence

namespace AffineIncidence.Witness

def support : List Nat := [0, 1, 13, 23, 25, 27, 28]

def residueProduct (x y z u v w : Nat) : Nat :=
  ((x + 31 - u) * (y + 31 - v) * (z + 31 - w)) % 31

def checkTail (a b : Nat) : List Nat → Bool
  | c :: d :: e :: f :: _ =>
      residueProduct d e f a c b != residueProduct e d f a b c
  | _ => false

def checkPair (a b : Nat) : Bool :=
  ((support.erase a).erase b).permutations'.all (checkTail a b)

private theorem row_0 (b : Nat) (hb : b ∈ support.erase 0) : checkPair 0 b = true := by
  change b ∈ [1, 13, 23, 25, 27, 28] at hb
  have h : b = 1 ∨ b = 13 ∨ b = 23 ∨ b = 25 ∨ b = 27 ∨ b = 28 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

private theorem row_1 (b : Nat) (hb : b ∈ support.erase 1) : checkPair 1 b = true := by
  change b ∈ [0, 13, 23, 25, 27, 28] at hb
  have h : b = 0 ∨ b = 13 ∨ b = 23 ∨ b = 25 ∨ b = 27 ∨ b = 28 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

private theorem row_13 (b : Nat) (hb : b ∈ support.erase 13) : checkPair 13 b = true := by
  change b ∈ [0, 1, 23, 25, 27, 28] at hb
  have h : b = 0 ∨ b = 1 ∨ b = 23 ∨ b = 25 ∨ b = 27 ∨ b = 28 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

private theorem row_23 (b : Nat) (hb : b ∈ support.erase 23) : checkPair 23 b = true := by
  change b ∈ [0, 1, 13, 25, 27, 28] at hb
  have h : b = 0 ∨ b = 1 ∨ b = 13 ∨ b = 25 ∨ b = 27 ∨ b = 28 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

private theorem row_25 (b : Nat) (hb : b ∈ support.erase 25) : checkPair 25 b = true := by
  change b ∈ [0, 1, 13, 23, 27, 28] at hb
  have h : b = 0 ∨ b = 1 ∨ b = 13 ∨ b = 23 ∨ b = 27 ∨ b = 28 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

private theorem row_27 (b : Nat) (hb : b ∈ support.erase 27) : checkPair 27 b = true := by
  change b ∈ [0, 1, 13, 23, 25, 28] at hb
  have h : b = 0 ∨ b = 1 ∨ b = 13 ∨ b = 23 ∨ b = 25 ∨ b = 28 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

private theorem row_28 (b : Nat) (hb : b ∈ support.erase 28) : checkPair 28 b = true := by
  change b ∈ [0, 1, 13, 23, 25, 27] at hb
  have h : b = 0 ∨ b = 1 ∨ b = 13 ∨ b = 23 ∨ b = 25 ∨ b = 27 := by simpa using hb
  rcases h with rfl | rfl | rfl | rfl | rfl | rfl <;> decide

theorem checked_pair {a b : Nat} (ha : a ∈ support) (hb : b ∈ support.erase a) :
    checkPair a b = true := by
  simp [support] at ha
  rcases ha with rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact row_0 b hb
  · exact row_1 b hb
  · exact row_13 b hb
  · exact row_23 b hb
  · exact row_25 b hb
  · exact row_27 b hb
  · exact row_28 b hb

theorem ordered_witness {a b c d e f g : Nat} (h : [a, b, c, d, e, f, g].Perm support) :
    residueProduct d e f a c b ≠ residueProduct e d f a b c := by
  obtain ⟨ha, ht⟩ := List.cons_perm_iff_perm_erase.mp h
  obtain ⟨hb, hu⟩ := List.cons_perm_iff_perm_erase.mp ht
  have hall := checked_pair ha hb
  unfold checkPair at hall
  have hval := List.all_eq_true.mp hall _ (List.mem_permutations'.mpr hu)
  simpa [checkTail] using hval

end AffineIncidence.Witness

namespace ProjectiveExtension31

/-- Codes 0 through 30 represent (x:1), and code 31 represents (1:0). -/
def coordinates (x : Fin 32) : ZMod 31 × ZMod 31 :=
  if x.val = 31 then (1, 0) else (x.val, 1)

def bracket (x y : Fin 32) : ZMod 31 :=
  (coordinates x).1 * (coordinates y).2 - (coordinates x).2 * (coordinates y).1

def cubic (a b c d e f : Fin 32) : ZMod 31 :=
  bracket d a * bracket e c * bracket f b -
    bracket e a * bracket d b * bracket f c

def support : Finset (Fin 32) := {0, 1, 13, 23, 25, 27, 28}

/-- The sixth edge label is the new point itself. -/
structure Five where
  a : Fin 32
  b : Fin 32
  c : Fin 32
  d : Fin 32
  e : Fin 32

def chosen (x : Fin 32) : Five :=
  match x.val with
  | 2 => ⟨0, 13, 23, 25, 27⟩
  | 3 => ⟨1, 13, 23, 27, 25⟩
  | 4 => ⟨0, 1, 13, 25, 27⟩
  | 5 => ⟨0, 13, 25, 27, 28⟩
  | 6 => ⟨0, 1, 23, 27, 28⟩
  | 7 => ⟨0, 1, 13, 23, 28⟩
  | 8 => ⟨0, 1, 13, 27, 25⟩
  | 9 => ⟨1, 13, 27, 28, 25⟩
  | 10 => ⟨0, 1, 13, 25, 23⟩
  | 11 => ⟨0, 13, 23, 25, 28⟩
  | 12 => ⟨0, 1, 13, 28, 25⟩
  | 14 => ⟨0, 1, 13, 23, 25⟩
  | 15 => ⟨0, 1, 13, 25, 28⟩
  | 16 => ⟨0, 13, 25, 28, 27⟩
  | 17 => ⟨0, 1, 25, 27, 13⟩
  | 18 => ⟨0, 1, 23, 28, 27⟩
  | 19 => ⟨0, 1, 13, 23, 27⟩
  | 20 => ⟨0, 1, 23, 25, 27⟩
  | 21 => ⟨0, 1, 23, 25, 28⟩
  | 22 => ⟨0, 1, 13, 27, 28⟩
  | 24 => ⟨0, 1, 27, 28, 23⟩
  | 26 => ⟨13, 1, 25, 28, 27⟩
  | 29 => ⟨1, 0, 23, 25, 27⟩
  | 30 => ⟨0, 13, 27, 28, 25⟩
  | 31 => ⟨0, 1, 13, 28, 23⟩
  | _ => ⟨0, 0, 0, 0, 0⟩

/-- Adding any point outside the support supplies six distinct labels for
    which the homogeneous cubic vanishes. The first five are old points. -/
theorem every_extension (x : Fin 32) (fresh : x ∉ support) :
    let w := chosen x
    w.a ∈ support ∧ w.b ∈ support ∧ w.c ∈ support ∧ w.d ∈ support ∧ w.e ∈ support ∧
      [w.a, w.b, w.c, w.d, w.e, x].Nodup ∧ cubic w.a w.b w.c w.d w.e x = 0 := by
  revert fresh
  fin_cases x <;> decide

end ProjectiveExtension31

namespace FiniteStopping

variable {α : Type*} [DecidableEq α]

/-- Every correct label is either correctly named by time h or still running. -/
theorem late_count (labels good : Finset α) (stop : α → ℕ) (h budget : ℕ)
    (included : good ⊆ labels)
    (cap : (good.filter (fun x => stop x ≤ h)).card ≤ budget) :
    good.card - budget ≤ (labels.filter (fun x => h < stop x)).card := by
  have cover : good ⊆
      good.filter (fun x => stop x ≤ h) ∪ labels.filter (fun x => h < stop x) := by
    intro x hx
    by_cases early : stop x ≤ h
    · exact Finset.mem_union.mpr (Or.inl (Finset.mem_filter.mpr ⟨hx, early⟩))
    · exact Finset.mem_union.mpr
        (Or.inr (Finset.mem_filter.mpr ⟨included hx, Nat.lt_of_not_ge early⟩))
  have total : good.card ≤ (good.filter (fun x => stop x ≤ h)).card +
      (labels.filter (fun x => h < stop x)).card :=
    (Finset.card_le_card cover).trans (Finset.card_union_le _ _)
  omega

private theorem tail_indicator_sum (labels : Finset α) (stop : α → ℕ) (h : ℕ) :
    (∑ x ∈ labels, if h < stop x then 1 else 0) =
      (labels.filter (fun x => h < stop x)).card := by
  classical
  induction labels using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
      by_cases active : h < stop a <;>
        simp [Finset.filter_insert, ha, active, ih, Nat.add_comm]

/-- Double counting the pairs (x,h) with x in labels and h below both bounds. -/
theorem truncated_eq_tails (labels : Finset α) (stop : α → ℕ) (H : ℕ) :
    (∑ x ∈ labels, min H (stop x)) =
      ∑ h ∈ Finset.range H, (labels.filter (fun x => h < stop x)).card := by
  induction H with
  | zero => simp
  | succ H ih =>
      rw [Finset.sum_range_succ, ← ih, ← tail_indicator_sum, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro x _
      by_cases active : H < stop x
      · have next_le : H + 1 ≤ stop x := by omega
        simp [min_eq_left next_le, min_eq_left (Nat.le_of_lt active), active]
      · have now_le : stop x ≤ H := by omega
        have next_le : stop x ≤ H + 1 := by omega
        simp [min_eq_right next_le, min_eq_right now_le, active]

/-- The transcript cap is a hypothesis at each horizon. The conclusion counts
    all elapsed rounds, including rounds used on labels eventually answered wrongly.
    Natural subtraction takes the positive part. -/
theorem truncated_lower_bound (labels good : Finset α) (stop : α → ℕ)
    (capacity : ℕ → ℕ) (H : ℕ) (included : good ⊆ labels)
    (cap : ∀ h ∈ Finset.range H,
      (good.filter (fun x => stop x ≤ h)).card ≤ capacity h) :
    (∑ h ∈ Finset.range H, (good.card - capacity h)) ≤
      ∑ x ∈ labels, min H (stop x) := by
  rw [truncated_eq_tails]
  apply Finset.sum_le_sum
  intro h hh
  exact late_count labels good stop h _ included (cap h hh)

/-- Under this input cap for two processors, eight correct labels require
    a total of at least 15 truncated rounds. -/
theorem eight_label_bound (stop : Fin 8 → ℕ)
    (cap : ∀ h ∈ Finset.range 3,
      (Finset.univ.filter (fun x : Fin 8 => stop x ≤ h)).card ≤
        1 + (2 * h) ^ 2 / 3) :
    15 ≤ ∑ x : Fin 8, min 3 (stop x) := by
  have bound := truncated_lower_bound
    (Finset.univ : Finset (Fin 8)) Finset.univ stop (fun h => 1 + (2 * h) ^ 2 / 3) 3
    (by intro x hx; exact hx) cap
  have arithmetic :
      (∑ h ∈ Finset.range 3, ((Finset.univ : Finset (Fin 8)).card -
        (1 + (2 * h) ^ 2 / 3))) = 15 := by decide
  rw [arithmetic] at bound
  exact bound

def exampleStop (x : Fin 8) : ℕ :=
  if x.val = 0 then 0 else if x.val = 1 then 1 else if x.val < 6 then 2 else 3

/-- An abstract stopping schedule realizes equality for the finite arithmetic cap.
    Realizability by a particular query oracle is a separate condition. -/
theorem example_attains_bound :
    (∀ h : Fin 3, (Finset.univ.filter (fun x : Fin 8 => exampleStop x ≤ h.val)).card ≤
      1 + (2 * h.val) ^ 2 / 3) ∧ (∑ x : Fin 8, min 3 (exampleStop x)) = 15 := by
  decide

end FiniteStopping
