import Mathlib

/-!
# Sharp four-query bound on the prescribed seven-label support over `F_31`

Model (deterministic, coincidence-only, adaptive; the same model as T-0972 / T-0981):
a strategy has `next : List (List Bool) → K × K` (the affine form `a + b*x` chosen after seeing the
coincidence patterns of the earlier queries; the first call sees the empty history, so no query is
preloaded) and `out : List (List Bool) → K` (one output after the last query). The pattern of query `k`
is the list over `j < k` of the Booleans `value_k(x) = value_j(x)`. Repeated forms are allowed.

Padding convention for early stops: a strategy that stops after `k < 4` queries is padded to exactly
four queries by repeating its last form; a repeated form coincides exactly with the earlier queries that
coincide with the form it repeats, so it adds no information and the padded strategy has the same success set.
Every `≤ 4`-query strategy is therefore a four-query `Strategy` and the bounds below cover it.

Link to S-01352: the incidence identity (`four_affine_forms_identity`) and the seven-label witness
(`allOK_true`) are re-proved here and are now wired into the adaptive-strategy semantics.
Link to T-0972: `Strategy`, `pat`, `iter`, `run`, `exc` and `pat_eq_generic` are the T-0972 model
(re-stated so that this file is self-contained).
-/

namespace SharpFour

/-! ## The adaptive coincidence-pattern model -/

structure Strategy (K : Type*) where
  next : List (List Bool) → K × K
  out : List (List Bool) → K

def ev {K : Type*} [Field K] (f : K × K) (x : K) : K := f.1 + f.2 * x

variable {K : Type*} [Field K] [DecidableEq K]

namespace Strategy

variable (A : Strategy K)

def formAt (h : List (List Bool)) (j : ℕ) : K × K := A.next (h.take j)

def pat (h : List (List Bool)) (x : K) : List Bool :=
  (List.range h.length).map (fun j => decide (ev (A.formAt h j) x = ev (A.next h) x))

def step (h : List (List Bool)) (x : K) : List (List Bool) := h ++ [A.pat h x]

def iter : ℕ → K → List (List Bool) → List (List Bool)
  | 0, _, h => h
  | m + 1, x, h => iter m x (A.step h x)

/-- Final history of a `t`-query run on the hidden label `x`. -/
def run (t : ℕ) (x : K) : List (List Bool) := A.iter t x []

/-- Labels of `S` named correctly after four queries. -/
def correct (A : Strategy K) (S : Finset K) : Finset K :=
  S.filter (fun x => A.out (A.run 4 x) = x)

end Strategy

lemma coincide_card_le_one (f g : K × K) (hfg : f ≠ g) (S : Finset K) :
    (S.filter (fun n => ev f n = ev g n)).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro n hn n' hn'
  have hn := Finset.mem_filter.mp hn
  have hn' := Finset.mem_filter.mp hn'
  simp only [ev] at hn hn'
  by_cases hb : f.2 = g.2
  · exfalso
    apply hfg
    have ha : f.1 = g.1 := by
      have := hn.2
      rw [hb] at this
      exact add_right_cancel this
    exact Prod.ext ha hb
  · have hne : f.2 - g.2 ≠ 0 := sub_ne_zero.mpr hb
    have h1 : (f.2 - g.2) * n = (f.2 - g.2) * n' := by
      linear_combination hn.2 - hn'.2
    exact mul_left_cancel₀ hne h1

lemma slope_ne {f g : K × K} {x : K} (hfg : f ≠ g) (h : ev f x = ev g x) : f.2 ≠ g.2 := by
  intro hb
  apply hfg
  simp only [ev] at h
  rw [hb] at h
  exact Prod.ext (add_right_cancel h) hb

/-! ## The incidence identity (S-01352) -/

theorem four_line_identity {R : Type*} [CommRing R] {a b c d e f u v : R}
    (hd : u * (d - b) = d - a) (he : v * (e - c) = e - a)
    (hf : u * (f - b) = v * (f - c)) :
    (d - a) * (e - c) * (f - b) = (e - a) * (d - b) * (f - c) := by
  calc
    (d - a) * (e - c) * (f - b) = (d - b) * (e - c) * (u * (f - b)) := by
      rw [← hd] <;> ring
    _ = (d - b) * (e - c) * (v * (f - c)) := by rw [hf]
    _ = (e - a) * (d - b) * (f - c) := by rw [← he] <;> ring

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

/-! ## Avoiding supports and the root-set bound -/

/-- `S` is avoiding: no six distinct labels, in edge order 01,02,03,12,13,23, satisfy the incidence equation. -/
def Avoiding (S : Finset K) : Prop :=
  ∀ a ∈ S, ∀ b ∈ S, ∀ c ∈ S, ∀ d ∈ S, ∀ e ∈ S, ∀ f ∈ S, [a, b, c, d, e, f].Nodup →
    (d - a) * (e - c) * (f - b) ≠ (e - a) * (d - b) * (f - c)

/-- The six pairs of query indices among four queries. -/
def P : Finset (ℕ × ℕ) := {(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)}

lemma card_P : P.card = 6 := by decide

/-- Labels of `S` at which two distinct queried forms (of indices in `P`) coincide. -/
def rootSet (F : ℕ → K × K) (S : Finset K) : Finset K :=
  S.filter (fun x => ∃ p ∈ P, F p.1 ≠ F p.2 ∧ ev (F p.1) x = ev (F p.2) x)

theorem rootSet_card_le_five (F : ℕ → K × K) (S : Finset K) (hav : Avoiding S) :
    (rootSet F S).card ≤ 5 := by
  classical
  by_contra hlt
  push_neg at hlt
  set R := rootSet F S with hR
  have hex : ∀ x ∈ R, ∃ p ∈ P, F p.1 ≠ F p.2 ∧ ev (F p.1) x = ev (F p.2) x := by
    intro x hx
    exact (Finset.mem_filter.mp hx).2
  let π : K → ℕ × ℕ := fun x => if h : x ∈ R then Classical.choose (hex x h) else (0, 0)
  have hπ : ∀ x ∈ R, π x ∈ P ∧ F (π x).1 ≠ F (π x).2 ∧ ev (F (π x).1) x = ev (F (π x).2) x := by
    intro x hx
    simp only [π, dif_pos hx]
    exact Classical.choose_spec (hex x hx)
  have hinj : Set.InjOn π (R : Set K) := by
    intro x hx y hy hxy
    have hxS : x ∈ S := (Finset.mem_filter.mp hx).1
    have hyS : y ∈ S := (Finset.mem_filter.mp hy).1
    obtain ⟨_, hne, hx'⟩ := hπ x hx
    obtain ⟨_, _, hy'⟩ := hπ y hy
    rw [← hxy] at hy'
    have hc := coincide_card_le_one (F (π x).1) (F (π x).2) hne S
    exact Finset.card_le_one.mp hc x (Finset.mem_filter.mpr ⟨hxS, hx'⟩) y (Finset.mem_filter.mpr ⟨hyS, hy'⟩)
  have himg : R.image π = P := by
    apply Finset.eq_of_subset_of_card_le
    · intro p hp
      obtain ⟨x, hx, rfl⟩ := Finset.mem_image.mp hp
      exact (hπ x hx).1
    · rw [Finset.card_image_of_injOn hinj, card_P]
      omega
  have hsurj : ∀ p ∈ P, ∃ x ∈ R, π x = p := by
    intro p hp
    rw [← himg] at hp
    obtain ⟨x, hx, hxp⟩ := Finset.mem_image.mp hp
    exact ⟨x, hx, hxp⟩
  obtain ⟨x01, h01, p01⟩ := hsurj (0, 1) (by decide)
  obtain ⟨x02, h02, p02⟩ := hsurj (0, 2) (by decide)
  obtain ⟨x03, h03, p03⟩ := hsurj (0, 3) (by decide)
  obtain ⟨x12, h12, p12⟩ := hsurj (1, 2) (by decide)
  obtain ⟨x13, h13, p13⟩ := hsurj (1, 3) (by decide)
  obtain ⟨x23, h23, p23⟩ := hsurj (2, 3) (by decide)
  obtain ⟨-, n01, e01⟩ := hπ x01 h01
  obtain ⟨-, n02, e02⟩ := hπ x02 h02
  obtain ⟨-, n03, e03⟩ := hπ x03 h03
  obtain ⟨-, n12, e12⟩ := hπ x12 h12
  obtain ⟨-, n13, e13⟩ := hπ x13 h13
  obtain ⟨-, n23, e23⟩ := hπ x23 h23
  rw [p01] at n01 e01
  rw [p02] at n02 e02
  rw [p03] at n03 e03
  rw [p12] at n12 e12
  rw [p13] at n13 e13
  rw [p23] at n23 e23
  simp only at n01 e01 n02 e02 n03 e03 n12 e12 n13 e13 n23 e23
  have nd : [x01, x02, x03, x12, x13, x23].Nodup := by
    have d : ∀ {x y : K} {p q : ℕ × ℕ}, π x = p → π y = q → p ≠ q → x ≠ y := by
      intro x y p q hx hy hpq h
      subst h
      exact hpq (hx.symm.trans hy)
    simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or, List.nodup_nil,
      and_true, not_false_eq_true]
    exact ⟨⟨d p01 p02 (by decide), d p01 p03 (by decide), d p01 p12 (by decide),
        d p01 p13 (by decide), d p01 p23 (by decide)⟩,
      ⟨d p02 p03 (by decide), d p02 p12 (by decide), d p02 p13 (by decide), d p02 p23 (by decide)⟩,
      ⟨d p03 p12 (by decide), d p03 p13 (by decide), d p03 p23 (by decide)⟩,
      ⟨d p12 p13 (by decide), d p12 p23 (by decide)⟩, d p13 p23 (by decide)⟩
  have hS : ∀ x ∈ R, x ∈ S := fun x hx => (Finset.mem_filter.mp hx).1
  have hid := four_affine_forms_identity (u₀ := (F 0).2) (u₁ := (F 1).2) (u₂ := (F 2).2)
    (u₃ := (F 3).2) (v₀ := (F 0).1) (v₁ := (F 1).1) (v₂ := (F 2).1) (v₃ := (F 3).1)
    (a := x01) (b := x02) (c := x03) (d := x12) (e := x13) (f := x23)
    (slope_ne n01 e01)
    (by simp only [ev] at e01; linear_combination e01)
    (by simp only [ev] at e02; linear_combination e02)
    (by simp only [ev] at e03; linear_combination e03)
    (by simp only [ev] at e12; linear_combination e12)
    (by simp only [ev] at e13; linear_combination e13)
    (by simp only [ev] at e23; linear_combination e23)
  exact hav x01 (hS _ h01) x02 (hS _ h02) x03 (hS _ h03) x12 (hS _ h12) x13 (hS _ h13)
    x23 (hS _ h23) nd hid

/-! ## The generic branch of an adaptive strategy -/

namespace Strategy

variable (A : Strategy K)

/-- Generic pattern: only literally identical forms coincide. -/
def genPat (h : List (List Bool)) : List Bool :=
  (List.range h.length).map (fun j => decide (A.formAt h j = A.next h))

/-- History of the generic branch. -/
def genHist : ℕ → List (List Bool)
  | 0 => []
  | k + 1 => genHist k ++ [A.genPat (genHist k)]

lemma length_genHist (k : ℕ) : (A.genHist k).length = k := by
  induction k with
  | zero => rfl
  | succ k ih => simp [genHist, ih]

lemma take_genHist {j k : ℕ} (hjk : j ≤ k) : (A.genHist k).take j = A.genHist j := by
  induction k with
  | zero =>
    have : j = 0 := by omega
    subst this; simp [genHist]
  | succ k ih =>
    rcases Nat.lt_or_ge j (k + 1) with h | h
    · have hj : j ≤ k := by omega
      simp only [genHist]
      rw [List.take_append_of_le_length (by rw [length_genHist]; exact hj)]
      exact ih hj
    · have : j = k + 1 := by omega
      subst this
      exact List.take_of_length_le (by simp [length_genHist])

/-- The queried form of the generic branch at index `k`. -/
def F (k : ℕ) : K × K := A.next (A.genHist k)

lemma formAt_genHist {j k : ℕ} (hjk : j ≤ k) : A.formAt (A.genHist k) j = A.F j := by
  simp only [formAt, F]
  rw [take_genHist A hjk]

/-- A label is exceptional at history `h` when some earlier distinct form coincides with the new one. -/
def exc (h : List (List Bool)) (S : Finset K) : Finset K :=
  S.filter (fun n => ∃ j < h.length, A.formAt h j ≠ A.next h ∧
    ev (A.formAt h j) n = ev (A.next h) n)

lemma pat_eq_generic (h : List (List Bool)) (S : Finset K) {n : K} (hn : n ∈ S)
    (hn' : n ∉ A.exc h S) : A.pat h n = A.genPat h := by
  unfold pat genPat
  apply List.map_congr_left
  intro j hj
  have hjlt : j < h.length := List.mem_range.mp hj
  have hnot : ¬ (A.formAt h j ≠ A.next h ∧ ev (A.formAt h j) n = ev (A.next h) n) := by
    intro hc
    apply hn'
    simp only [exc, Finset.mem_filter]
    exact ⟨hn, j, hjlt, hc⟩
  by_cases hf : A.formAt h j = A.next h
  · simp [hf]
  · have hv : ¬ ev (A.formAt h j) n = ev (A.next h) n := fun hv => hnot ⟨hf, hv⟩
    simp [hv, hf]

lemma exc_genHist_subset (S : Finset K) {k : ℕ} (hk : k < 4) :
    A.exc (A.genHist k) S ⊆ rootSet A.F S := by
  intro x hx
  simp only [exc, Finset.mem_filter, length_genHist] at hx
  obtain ⟨hxS, j, hj, hne, heq⟩ := hx
  rw [A.formAt_genHist (by omega)] at hne heq
  have hnext : A.next (A.genHist k) = A.F k := rfl
  rw [hnext] at hne heq
  simp only [rootSet, Finset.mem_filter]
  refine ⟨hxS, (j, k), ?_, hne, heq⟩
  simp only [P, Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq]
  omega

/-- Off the root set, the run follows the generic branch. -/
lemma iter_eq_genHist (S : Finset K) {x : K} (hxS : x ∈ S) (hx : x ∉ rootSet A.F S) :
    ∀ m k : ℕ, k + m ≤ 4 → A.iter m x (A.genHist k) = A.genHist (k + m) := by
  intro m
  induction m with
  | zero => intro k _; simp [iter]
  | succ m ih =>
    intro k hkm
    have hk : k < 4 := by omega
    have hxe : x ∉ A.exc (A.genHist k) S := fun h => hx (A.exc_genHist_subset S hk h)
    have hstep : A.step (A.genHist k) x = A.genHist (k + 1) := by
      simp only [step, genHist]
      rw [A.pat_eq_generic _ S hxS hxe]
    simp only [iter]
    rw [hstep, ih (k + 1) (by omega)]
    congr 1
    omega

lemma run_eq_genHist (S : Finset K) {x : K} (hxS : x ∈ S) (hx : x ∉ rootSet A.F S) :
    A.run 4 x = A.genHist 4 := by
  have := A.iter_eq_genHist S hxS hx 4 0 (by omega)
  simpa [run, genHist] using this

/-- **Sharp upper bound.** On an avoiding support at most six labels are named correctly. -/
theorem correct_card_le_six (S : Finset K) (hav : Avoiding S) : (A.correct S).card ≤ 6 := by
  classical
  have hsub : A.correct S ⊆ rootSet A.F S ∪
      (S.filter (fun x => x ∉ rootSet A.F S ∧ A.out (A.run 4 x) = x)) := by
    intro x hx
    simp only [correct, Finset.mem_filter] at hx
    by_cases hr : x ∈ rootSet A.F S
    · exact Finset.mem_union_left _ hr
    · exact Finset.mem_union_right _ (Finset.mem_filter.mpr ⟨hx.1, hr, hx.2⟩)
  have hone : (S.filter (fun x => x ∉ rootSet A.F S ∧ A.out (A.run 4 x) = x)).card ≤ 1 := by
    rw [Finset.card_le_one]
    intro x hx y hy
    simp only [Finset.mem_filter] at hx hy
    have e1 := hx.2.2
    have e2 := hy.2.2
    rw [A.run_eq_genHist S hx.1 hx.2.1] at e1
    rw [A.run_eq_genHist S hy.1 hy.2.1] at e2
    rw [← e1, ← e2]
  calc (A.correct S).card
      ≤ (rootSet A.F S ∪ (S.filter (fun x => x ∉ rootSet A.F S ∧ A.out (A.run 4 x) = x))).card :=
        Finset.card_le_card hsub
    _ ≤ (rootSet A.F S).card + (S.filter (fun x => x ∉ rootSet A.F S ∧ A.out (A.run 4 x) = x)).card :=
        Finset.card_union_le _ _
    _ ≤ 5 + 1 := Nat.add_le_add (rootSet_card_le_five A.F S hav) hone
    _ = 6 := rfl

end Strategy

/-! ## The prescribed support over `F_31` -/

instance : Fact (Nat.Prime 31) := ⟨by norm_num⟩

abbrev S31 : Finset (ZMod 31) := {0, 1, 13, 23, 25, 27, 28}

def supportNat : List Nat := [0, 1, 13, 23, 25, 27, 28]

/-- Residue test of the incidence equation on natural representatives. -/
def badTuple (a b c d e f : Nat) : Bool :=
  ((d + 31 - a) * (e + 31 - c) * (f + 31 - b)) % 31 != ((e + 31 - a) * (d + 31 - b) * (f + 31 - c)) % 31

/-- All 5040 ordered sextuples of distinct labels of the support violate the incidence equation. -/
def allOK : Bool :=
  supportNat.all fun a => (supportNat.erase a).all fun b =>
    ((supportNat.erase a).erase b).all fun c =>
      (((supportNat.erase a).erase b).erase c).all fun d =>
        ((((supportNat.erase a).erase b).erase c).erase d).all fun e =>
          (((((supportNat.erase a).erase b).erase c).erase d).erase e).all fun f =>
            badTuple a b c d e f

theorem allOK_true : allOK = true := by decide +kernel

lemma val_mem {x : ZMod 31} (hx : x ∈ S31) : x.val ∈ supportNat := by
  simp only [Finset.mem_insert, Finset.mem_singleton] at hx
  rcases hx with rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> decide

lemma cast_sub31 (x y : ZMod 31) : ((x.val + 31 - y.val : ℕ) : ZMod 31) = x - y := by
  have hy := y.val_lt
  rw [Nat.cast_sub (by omega), Nat.cast_add, ZMod.natCast_zmod_val, ZMod.natCast_zmod_val]
  have h31 : ((31 : ℕ) : ZMod 31) = 0 := ZMod.natCast_self 31
  rw [h31]
  ring

theorem avoiding31 : Avoiding S31 := by
  intro a ha b hb c hc d hd e he f hf hnd heq
  simp only [List.nodup_cons, List.mem_cons, List.not_mem_nil, or_false, not_or, List.nodup_nil,
    and_true, not_false_eq_true] at hnd
  obtain ⟨⟨hab, hac, had, hae, haf⟩, ⟨hbc, hbd, hbe, hbf⟩, ⟨hcd, hce, hcf⟩, ⟨hde, hdf⟩, hef⟩ := hnd
  have ne : ∀ x y : ZMod 31, x ≠ y → x.val ≠ y.val := fun x y h h' => h (ZMod.val_injective 31 h')
  have hA := List.all_eq_true.mp allOK_true a.val (val_mem ha)
  have hB := List.all_eq_true.mp hA b.val
    ((List.mem_erase_of_ne (ne b a (Ne.symm hab))).mpr (val_mem hb))
  have hC := List.all_eq_true.mp hB c.val
    ((List.mem_erase_of_ne (ne c b (Ne.symm hbc))).mpr
      ((List.mem_erase_of_ne (ne c a (Ne.symm hac))).mpr (val_mem hc)))
  have hD := List.all_eq_true.mp hC d.val
    ((List.mem_erase_of_ne (ne d c (Ne.symm hcd))).mpr
      ((List.mem_erase_of_ne (ne d b (Ne.symm hbd))).mpr
        ((List.mem_erase_of_ne (ne d a (Ne.symm had))).mpr (val_mem hd))))
  have hE := List.all_eq_true.mp hD e.val
    ((List.mem_erase_of_ne (ne e d (Ne.symm hde))).mpr
      ((List.mem_erase_of_ne (ne e c (Ne.symm hce))).mpr
        ((List.mem_erase_of_ne (ne e b (Ne.symm hbe))).mpr
          ((List.mem_erase_of_ne (ne e a (Ne.symm hae))).mpr (val_mem he)))))
  have hF := List.all_eq_true.mp hE f.val
    ((List.mem_erase_of_ne (ne f e (Ne.symm hef))).mpr
      ((List.mem_erase_of_ne (ne f d (Ne.symm hdf))).mpr
        ((List.mem_erase_of_ne (ne f c (Ne.symm hcf))).mpr
          ((List.mem_erase_of_ne (ne f b (Ne.symm hbf))).mpr
            ((List.mem_erase_of_ne (ne f a (Ne.symm haf))).mpr (val_mem hf))))))
  simp only [badTuple, bne_iff_ne, ne_eq] at hF
  apply hF
  rw [← ZMod.natCast_eq_natCast_iff']
  push_cast [Nat.cast_mul, cast_sub31]
  exact heq

/-- **Sharp upper bound on the prescribed support:** every four-query strategy names at most six labels. -/
theorem correct_card_le_six_31 (A : Strategy (ZMod 31)) : (A.correct S31).card ≤ 6 :=
  A.correct_card_le_six S31 avoiding31

/-! ## An attaining fixed four-form strategy -/

/-- Fixed forms `0`, `X + 6`, `-X`, `1 - X`. -/
def forms4 : ℕ → ZMod 31 × ZMod 31
  | 0 => (0, 0)
  | 1 => (6, 1)
  | 2 => (0, -1)
  | _ => (1, -1)

/-- The non-adaptive base: queries forms by position, never reads the history. -/
def base : Strategy (ZMod 31) where
  next := fun h => forms4 h.length
  out := fun _ => 0

/-- Decoder: the first candidate whose fixed-form history equals the observed one, default `23`. -/
def attain : Strategy (ZMod 31) where
  next := fun h => forms4 h.length
  out := fun h => ([25, 0, 1, 28, 13, 23] : List (ZMod 31)).find? (fun c => decide (base.run 4 c = h)) |>.getD 23

lemma attain_run (x : ZMod 31) : attain.run 4 x = base.run 4 x := rfl

theorem attain_correct_set :
    attain.correct S31 = {0, 1, 13, 23, 25, 28} := by decide

theorem attain_card : (attain.correct S31).card = 6 := by
  rw [attain_correct_set]; decide

/-- **Sharp optimum.** On the support `{0,1,13,23,25,27,28}` over `F_31` the maximum number of labels
named correctly by a four-query strategy is exactly six. -/
theorem sharp_optimum :
    (∀ A : Strategy (ZMod 31), (A.correct S31).card ≤ 6) ∧ (attain.correct S31).card = 6 :=
  ⟨correct_card_le_six_31, attain_card⟩

/-- Uniform optimum `6/7`: no strategy exceeds it and the fixed-form strategy attains it. -/
theorem uniform_optimum_six_sevenths :
    (∀ A : Strategy (ZMod 31), ((A.correct S31).card : ℚ) / (S31.card : ℚ) ≤ 6 / 7) ∧
      ((attain.correct S31).card : ℚ) / (S31.card : ℚ) = 6 / 7 := by
  have h7 : (S31.card : ℚ) = 7 := by
    have : S31.card = 7 := by decide
    rw [this]; norm_num
  refine ⟨fun A => ?_, ?_⟩
  · rw [h7]
    have := correct_card_le_six_31 A
    have h : ((A.correct S31).card : ℚ) ≤ 6 := by exact_mod_cast this
    exact div_le_div_of_nonneg_right h (by norm_num)
  · rw [h7, attain_card]; norm_num

end SharpFour
