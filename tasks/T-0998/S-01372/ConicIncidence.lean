import Mathlib

namespace ConicIncidence

/-- The fifteen perfect matchings of `Fin 6`, listed as sequences `(a,b,c,d,e,f)` meaning pairs `{a,b},{c,d},{e,f}`. -/
def mt : Fin 15 → Fin 6 → Fin 6 := ![
  ![0,1,2,3,4,5], ![0,1,2,4,3,5], ![0,1,2,5,3,4],
  ![0,2,1,3,4,5], ![0,2,1,4,3,5], ![0,2,1,5,3,4],
  ![0,3,1,2,4,5], ![0,3,1,4,2,5], ![0,3,1,5,2,4],
  ![0,4,1,2,3,5], ![0,4,1,3,2,5], ![0,4,1,5,2,3],
  ![0,5,1,2,3,4], ![0,5,1,3,2,4], ![0,5,1,4,2,3]]

/-- `i` and `j` are the two members of one of the three pairs of matching `k`. -/
def Part (k : Fin 15) (i j : Fin 6) : Prop :=
  (i = mt k 0 ∧ j = mt k 1) ∨ (i = mt k 1 ∧ j = mt k 0) ∨
  (i = mt k 2 ∧ j = mt k 3) ∨ (i = mt k 3 ∧ j = mt k 2) ∨
  (i = mt k 4 ∧ j = mt k 5) ∨ (i = mt k 5 ∧ j = mt k 4)

instance (k : Fin 15) (i j : Fin 6) : Decidable (Part k i j) := by unfold Part; infer_instance

theorem mt_valid : ∀ k : Fin 15, Function.Bijective (mt k) := by decide

theorem mt_cover_aux : ∀ x0 x1 x2 x3 x4 x5 : Fin 6,
    (∀ i, (![x0, x1, x2, x3, x4, x5] : Fin 6 → Fin 6) ((![x0, x1, x2, x3, x4, x5] : Fin 6 → Fin 6) i) = i) →
    (∀ i, (![x0, x1, x2, x3, x4, x5] : Fin 6 → Fin 6) i ≠ i) →
    ∃ k : Fin 15, ∀ i, Part k i ((![x0, x1, x2, x3, x4, x5] : Fin 6 → Fin 6) i) := by
  decide +kernel

theorem mt_cover (σ : Fin 6 → Fin 6) (hinv : ∀ i, σ (σ i) = i) (hfix : ∀ i, σ i ≠ i) :
    ∃ k : Fin 15, ∀ i, Part k i (σ i) := by
  have hf : σ = ![σ 0, σ 1, σ 2, σ 3, σ 4, σ 5] := by
    funext i; fin_cases i <;> rfl
  rw [hf] at hinv hfix ⊢
  exact mt_cover_aux _ _ _ _ _ _ hinv hfix

/-- The involution of `Fin 6` swapping the members of each pair of matching `k`. -/
def sg (k : Fin 15) (i : Fin 6) : Fin 6 :=
  if i = mt k 0 then mt k 1 else if i = mt k 1 then mt k 0 else
  if i = mt k 2 then mt k 3 else if i = mt k 3 then mt k 2 else
  if i = mt k 4 then mt k 5 else if i = mt k 5 then mt k 4 else i

theorem sg_inv : ∀ k i, sg k (sg k i) = i := by decide
theorem sg_fix : ∀ k i, sg k i ≠ i := by decide
theorem sg_part : ∀ k i, Part k i (sg k i) := by decide
theorem part_unique : ∀ k i j j', Part k i j → Part k i j' → j = j' := by decide
theorem part_symm : ∀ k i j, Part k i j → Part k j i := by decide

section Geometry

variable {K : Type*} [Field K]

/-- Value at the center `(X:Y:Z)` of the secant through the conic points with homogeneous parameters
`(s:t)` and `(u:v)`; the secant has coefficient vector `(t v, -(s v + t u), s u)`. -/
def inc (s t u v X Y Z : K) : K := t * v * X - (s * v + t * u) * Y + s * u * Z

theorem inc_symm (s t u v X Y Z : K) : inc s t u v X Y Z = inc u v s t X Y Z := by
  unfold inc; ring

theorem inc_scale (l m s t u v X Y Z : K) :
    inc (l * s) (l * t) (m * u) (m * v) X Y Z = l * m * inc s t u v X Y Z := by
  unfold inc; ring

/-- The secant evaluated at a conic point `(r^2 : r q : q^2)`. -/
theorem inc_conic (s t u v r q : K) :
    inc s t u v (r ^ 2) (r * q) (q ^ 2) = (t * r - s * q) * (v * r - u * q) := by
  unfold inc; ring

theorem cross_zero {s t u v r q : K} (hr : r ≠ 0 ∨ q ≠ 0)
    (h1 : t * r - s * q = 0) (h2 : v * r - u * q = 0) : s * v - t * u = 0 := by
  rcases hr with hr | hq
  · have h : (s * v - t * u) * r = 0 := by linear_combination s * h2 - u * h1
    rcases mul_eq_zero.mp h with h | h
    · exact h
    · exact absurd h hr
  · have h : (s * v - t * u) * q = 0 := by linear_combination t * h2 - v * h1
    rcases mul_eq_zero.mp h with h | h
    · exact h
    · exact absurd h hq

/-- Every nonzero point of the conic `X Z = Y^2` is a scalar multiple of some `(r^2, r q, q^2)`. -/
theorem conic_param {X Y Z : K} (h : X * Z = Y ^ 2) (hO : ¬ (X = 0 ∧ Y = 0 ∧ Z = 0)) :
    ∃ r q c : K, (r ≠ 0 ∨ q ≠ 0) ∧ X = c * r ^ 2 ∧ Y = c * (r * q) ∧ Z = c * q ^ 2 := by
  by_cases hX : X = 0
  · have hY : Y = 0 := by
      have : Y ^ 2 = 0 := by rw [← h, hX]; ring
      exact pow_eq_zero_iff (two_ne_zero) |>.mp this
    have hZ : Z ≠ 0 := fun hZ => hO ⟨hX, hY, hZ⟩
    exact ⟨0, 1, Z, Or.inr one_ne_zero, by rw [hX]; ring, by rw [hY]; ring, by ring⟩
  · refine ⟨X, Y, X⁻¹, Or.inl hX, ?_, ?_, ?_⟩
    · field_simp
    · field_simp
    · field_simp; linear_combination h

/-- Secant vector of the pair `{i, j}`. -/
def chordVec (s t : Fin 6 → K) (i j : Fin 6) : Fin 3 → K :=
  ![t i * t j, -(s i * t j + t i * s j), s i * s j]

theorem chordVec_dot (s t : Fin 6 → K) (i j : Fin 6) (X Y Z : K) :
    chordVec s t i j ⬝ᵥ ![X, Y, Z] = inc (s i) (t i) (s j) (t j) X Y Z := by
  simp [chordVec, inc, dotProduct, Fin.sum_univ_three]
  ring

/-- Matrix whose rows are the secant vectors of the three pairs `{a,b}`, `{c,d}`, `{e,f}`. -/
def chordMat (s t : Fin 6 → K) (a b c d e f : Fin 6) : Matrix (Fin 3) (Fin 3) K :=
  Matrix.of ![chordVec s t a b, chordVec s t c d, chordVec s t e f]

/-- Homogeneous parameters of six pairwise distinct points of the projective line. -/
def Distinct6 (s t : Fin 6 → K) : Prop := ∀ i j, i ≠ j → s i * t j - t i * s j ≠ 0

/-- Pair lemma, every field: the determinant of three secants vanishes iff the secants meet in a point
off the conic (distinctness of the endpoints of two of the pairs is all that is used). -/
theorem pair_lemma (s t : Fin 6 → K) (hd : Distinct6 s t) (a b c d e f : Fin 6)
    (hac : a ≠ c) (had : a ≠ d) (hbc : b ≠ c) (hbd : b ≠ d) :
    (chordMat s t a b c d e f).det = 0 ↔
      ∃ X Y Z : K, X * Z - Y ^ 2 ≠ 0 ∧ inc (s a) (t a) (s b) (t b) X Y Z = 0 ∧
        inc (s c) (t c) (s d) (t d) X Y Z = 0 ∧ inc (s e) (t e) (s f) (t f) X Y Z = 0 := by
  have hmul : ∀ v : Fin 3 → K, (chordMat s t a b c d e f).mulVec v =
      ![chordVec s t a b ⬝ᵥ v, chordVec s t c d ⬝ᵥ v, chordVec s t e f ⬝ᵥ v] := by
    intro v
    funext i
    fin_cases i <;> rfl
  have hv : ∀ v : Fin 3 → K, v = ![v 0, v 1, v 2] := by
    intro v; funext i; fin_cases i <;> rfl
  constructor
  · intro hdet
    obtain ⟨v, hv0, hvm⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet
    rw [hmul, hv v] at hvm
    simp only [chordVec_dot] at hvm
    have h1 : inc (s a) (t a) (s b) (t b) (v 0) (v 1) (v 2) = 0 := congrFun hvm 0
    have h2 : inc (s c) (t c) (s d) (t d) (v 0) (v 1) (v 2) = 0 := congrFun hvm 1
    have h3 : inc (s e) (t e) (s f) (t f) (v 0) (v 1) (v 2) = 0 := congrFun hvm 2
    refine ⟨v 0, v 1, v 2, ?_, h1, h2, h3⟩
    intro hoff
    have hoff' : v 0 * v 2 = v 1 ^ 2 := by linear_combination hoff
    have hnz : ¬ (v 0 = 0 ∧ v 1 = 0 ∧ v 2 = 0) := by
      rintro ⟨e0, e1, e2⟩
      apply hv0
      funext i; fin_cases i <;> simp [e0, e1, e2]
    obtain ⟨r, q, m, hrq, hX, hY, hZ⟩ := conic_param hoff' hnz
    have hc : m ≠ 0 := by
      rintro rfl
      exact hnz ⟨by simpa using hX, by simpa using hY, by simpa using hZ⟩
    have hline : ∀ x y : Fin 6, inc (s x) (t x) (s y) (t y) (v 0) (v 1) (v 2) = 0 →
        (t x * r - s x * q) * (t y * r - s y * q) = 0 := by
      intro x y h
      rw [hX, hY, hZ] at h
      have : inc (s x) (t x) (s y) (t y) (m * r ^ 2) (m * (r * q)) (m * q ^ 2) =
          m * inc (s x) (t x) (s y) (t y) (r ^ 2) (r * q) (q ^ 2) := by unfold inc; ring
      rw [this, inc_conic] at h
      rcases mul_eq_zero.mp h with h | h
      · exact absurd h hc
      · exact h
    have e1 := hline a b h1
    have e2 := hline c d h2
    have key : ∀ x y : Fin 6, x ≠ y → t x * r - s x * q = 0 → t y * r - s y * q = 0 → False := by
      intro x y hxy hx hy
      exact hd x y hxy (cross_zero hrq hx hy)
    rcases mul_eq_zero.mp e1 with e1 | e1 <;> rcases mul_eq_zero.mp e2 with e2 | e2
    · exact key a c hac e1 e2
    · exact key a d had e1 e2
    · exact key b c hbc e1 e2
    · exact key b d hbd e1 e2
  · rintro ⟨X, Y, Z, hoff, h1, h2, h3⟩
    apply Matrix.exists_mulVec_eq_zero_iff.mp
    refine ⟨![X, Y, Z], ?_, ?_⟩
    · intro h0
      apply hoff
      have e0 := congrFun h0 0
      have e1 := congrFun h0 1
      have e2 := congrFun h0 2
      simp at e0 e1 e2
      rw [e0, e1, e2]; ring
    · rw [hmul]
      simp only [chordVec_dot]
      funext i
      fin_cases i <;> simp [h1, h2, h3]

/-- Determinant attached to the `k`-th of the fifteen matchings. -/
def detK (s t : Fin 6 → K) (k : Fin 15) : K :=
  (chordMat s t (mt k 0) (mt k 1) (mt k 2) (mt k 3) (mt k 4) (mt k 5)).det

/-- The geometric incidence statement: some partition of the six points into three pairs has its three
secants meeting at a point off the conic (hence nonzero). -/
def Concurrent (s t : Fin 6 → K) : Prop :=
  ∃ σ : Fin 6 → Fin 6, (∀ i, σ (σ i) = i) ∧ (∀ i, σ i ≠ i) ∧
    ∃ X Y Z : K, X * Z - Y ^ 2 ≠ 0 ∧ ∀ i, inc (s i) (t i) (s (σ i)) (t (σ i)) X Y Z = 0

theorem detK_iff (s t : Fin 6 → K) (hd : Distinct6 s t) (k : Fin 15) :
    detK s t k = 0 ↔ ∃ X Y Z : K, X * Z - Y ^ 2 ≠ 0 ∧
      ∀ i j, Part k i j → inc (s i) (t i) (s j) (t j) X Y Z = 0 := by
  have hinj := (mt_valid k).1
  have hac : mt k 0 ≠ mt k 2 := fun h => absurd (hinj h) (by decide)
  have had : mt k 0 ≠ mt k 3 := fun h => absurd (hinj h) (by decide)
  have hbc : mt k 1 ≠ mt k 2 := fun h => absurd (hinj h) (by decide)
  have hbd : mt k 1 ≠ mt k 3 := fun h => absurd (hinj h) (by decide)
  unfold detK
  rw [pair_lemma s t hd _ _ _ _ _ _ hac had hbc hbd]
  constructor
  · rintro ⟨X, Y, Z, hoff, h1, h2, h3⟩
    refine ⟨X, Y, Z, hoff, ?_⟩
    intro i j hij
    unfold Part at hij
    rcases hij with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact h1
    · rw [inc_symm]; exact h1
    · exact h2
    · rw [inc_symm]; exact h2
    · exact h3
    · rw [inc_symm]; exact h3
  · rintro ⟨X, Y, Z, hoff, h⟩
    exact ⟨X, Y, Z, hoff, h _ _ (by unfold Part; simp), h _ _ (by unfold Part; simp),
      h _ _ (by unfold Part; simp)⟩

/-- End-to-end theorem over every field: for six pairwise distinct points of the projective line given by
arbitrary homogeneous representatives `(s i : t i)` (infinity is `(1 : 0)`), the product of the fifteen
matching determinants vanishes iff for some partition into three pairs the three secants of the conic
`X Z = Y^2` meet at a point off the conic. -/
theorem main (s t : Fin 6 → K) (hd : Distinct6 s t) :
    (∏ k : Fin 15, detK s t k) = 0 ↔ Concurrent s t := by
  rw [Finset.prod_eq_zero_iff]
  constructor
  · rintro ⟨k, -, hk⟩
    obtain ⟨X, Y, Z, hoff, h⟩ := (detK_iff s t hd k).mp hk
    exact ⟨sg k, sg_inv k, sg_fix k, X, Y, Z, hoff, fun i => h i _ (sg_part k i)⟩
  · rintro ⟨σ, hinv, hfix, X, Y, Z, hoff, h⟩
    obtain ⟨k, hk⟩ := mt_cover σ hinv hfix
    refine ⟨k, Finset.mem_univ k, (detK_iff s t hd k).mpr ⟨X, Y, Z, hoff, ?_⟩⟩
    intro i j hij
    have : σ i = j := part_unique k i _ _ (hk i) hij
    rw [← this]; exact h i

/-- Independent rescaling of the representatives does not change the incidence statement. -/
theorem concurrent_rescale (s t l : Fin 6 → K) (hl : ∀ i, l i ≠ 0) :
    Concurrent (fun i => l i * s i) (fun i => l i * t i) ↔ Concurrent s t := by
  unfold Concurrent
  have key : ∀ (σ : Fin 6 → Fin 6) (X Y Z : K),
      (∀ i, inc (l i * s i) (l i * t i) (l (σ i) * s (σ i)) (l (σ i) * t (σ i)) X Y Z = 0) ↔
      (∀ i, inc (s i) (t i) (s (σ i)) (t (σ i)) X Y Z = 0) := by
    intro σ X Y Z
    refine forall_congr' fun i => ?_
    rw [inc_scale]
    constructor
    · intro h
      rcases mul_eq_zero.mp h with h | h
      · exact absurd h (mul_ne_zero (hl i) (hl (σ i)))
      · exact h
    · intro h; rw [h, mul_zero]
  constructor
  · rintro ⟨σ, h1, h2, X, Y, Z, ho, h⟩
    exact ⟨σ, h1, h2, X, Y, Z, ho, (key σ X Y Z).mp h⟩
  · rintro ⟨σ, h1, h2, X, Y, Z, ho, h⟩
    exact ⟨σ, h1, h2, X, Y, Z, ho, (key σ X Y Z).mpr h⟩

/-- Chart lemma for two finite points `(x : 1)`, `(y : 1)`: the secant vector is `(1, -(x+y), x y)`
(the affine row `(1, x+y, x y)` up to the sign of the middle column), with no division. -/
theorem chart_finite (x y X Y Z : K) :
    inc x 1 y 1 X Y Z = 1 * X + (-(x + y)) * Y + (x * y) * Z := by
  unfold inc; ring

/-- Chart lemma for the point at infinity `(1 : 0)` and a finite point `(x : 1)`: secant vector `(0, -1, x)`. -/
theorem chart_infinity (x X Y Z : K) :
    inc 1 0 x 1 X Y Z = 0 * X + (-1) * Y + x * Z := by
  unfold inc; ring

end Geometry

end ConicIncidence
