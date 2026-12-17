import Mathlib

namespace SevenPlaneCenters

abbrev PlanePoint (K : Type*) := K × K × K

variable {K : Type*} [Field K]

def scale (c : K) (p : PlanePoint K) : PlanePoint K :=
  (c * p.1, c * p.2.1, c * p.2.2)

def planeInc (p q center : PlanePoint K) : K :=
  p.1 * (q.2.1 * center.2.2 - q.2.2 * center.2.1) -
    p.2.1 * (q.1 * center.2.2 - q.2.2 * center.1) +
    p.2.2 * (q.1 * center.2.1 - q.2.1 * center.1)

def Off (p : PlanePoint K) : Prop := p.1 * p.2.2 - p.2.1 ^ 2 ≠ 0
def Nonzero (p : PlanePoint K) : Prop := ¬ (p.1 = 0 ∧ p.2.1 = 0 ∧ p.2.2 = 0)
def Conic (p : PlanePoint K) : Prop := p.1 * p.2.2 = p.2.1 ^ 2
def ProjectivelyDifferent (p q : PlanePoint K) : Prop := ∀ c : K, scale c p ≠ q

def DeletionAt (p : Fin 7 → PlanePoint K) (i : Fin 7) (center : PlanePoint K) : Prop :=
  Off center ∧ ∃ σ : Fin 6 → Fin 6, (∀ a, σ (σ a) = a) ∧ (∀ a, σ a ≠ a) ∧
    ∀ a, planeInc (p (i.succAbove a)) (p (i.succAbove (σ a))) center = 0

end SevenPlaneCenters

namespace TernaryTransport

open SevenPlaneCenters

variable {K : Type*} [Field K]

private def basisX : PlanePoint K := (1, 0, 0)
private def basisY : PlanePoint K := (0, 1, 0)
private def basisZ : PlanePoint K := (0, 0, 1)

private theorem split_point (p : PlanePoint K) :
    p = p.1 • basisX + p.2.1 • basisY + p.2.2 • basisZ := by
  rcases p with ⟨X, Y, Z⟩
  simp [basisX, basisY, basisZ, smul_eq_mul]

private def coords (p : PlanePoint K) : Fin 3 → K := ![p.1, p.2.1, p.2.2]

private theorem coords_map (e : PlanePoint K ≃ₗ[K] PlanePoint K)
    (p : PlanePoint K) (j : Fin 3) :
    coords (e p) j =
      p.1 * coords (e basisX) j + p.2.1 * coords (e basisY) j + p.2.2 * coords (e basisZ) j := by
  calc
    coords (e p) j = coords (e (p.1 • basisX + p.2.1 • basisY + p.2.2 • basisZ)) j :=
      congrArg (fun u => coords (e u) j) (split_point p)
    _ = _ := by
      simp only [map_add, LinearEquiv.map_smul]
      fin_cases j <;> simp [coords, smul_eq_mul]

private def rows (p q r : PlanePoint K) : Matrix (Fin 3) (Fin 3) K :=
  Matrix.of ![coords p, coords q, coords r]

private def transformMatrix (e : PlanePoint K ≃ₗ[K] PlanePoint K) : Matrix (Fin 3) (Fin 3) K :=
  rows (e basisX) (e basisY) (e basisZ)

private theorem rows_transform (e : PlanePoint K ≃ₗ[K] PlanePoint K) (p q r : PlanePoint K) :
    rows (e p) (e q) (e r) = rows p q r * transformMatrix e := by
  ext i j
  rw [Matrix.mul_apply, Fin.sum_univ_three]
  fin_cases i
  · exact coords_map e p j
  · exact coords_map e q j
  · exact coords_map e r j

private theorem rows_det (p q r : PlanePoint K) : (rows p q r).det = planeInc p q r := by
  rw [Matrix.det_fin_three]
  simp [rows, coords, planeInc]
  all_goals ring

private theorem incidence_map (e : PlanePoint K ≃ₗ[K] PlanePoint K) (p q r : PlanePoint K)
    (h : planeInc p q r = 0) : planeInc (e p) (e q) (e r) = 0 := by
  rw [← rows_det, rows_transform, Matrix.det_mul, rows_det, h, zero_mul]

theorem incidence_map_iff (e : PlanePoint K ≃ₗ[K] PlanePoint K) (p q r : PlanePoint K) :
    planeInc (e p) (e q) (e r) = 0 ↔ planeInc p q r = 0 := by
  refine ⟨?_, incidence_map e p q r⟩
  intro h
  simpa only [LinearEquiv.symm_apply_apply] using incidence_map e.symm (e p) (e q) (e r) h

theorem nonzero_iff_ne_zero (p : PlanePoint K) : Nonzero p ↔ p ≠ 0 := by
  constructor
  · intro hn hz
    subst p
    exact hn ⟨rfl, rfl, rfl⟩
  · intro hn hz
    exact hn (Prod.ext hz.1 (Prod.ext hz.2.1 hz.2.2))

theorem nonzero_map_iff (e : PlanePoint K ≃ₗ[K] PlanePoint K) (p : PlanePoint K) :
    Nonzero (e p) ↔ Nonzero p := by
  simp only [nonzero_iff_ne_zero]
  constructor
  · intro h hz
    exact h (by simp [hz])
  · intro h hz
    exact h (e.injective (by simpa using hz))

theorem scale_eq_smul (c : K) (p : PlanePoint K) : scale c p = c • p := by
  rcases p with ⟨X, Y, Z⟩
  simp [scale, smul_eq_mul]

theorem map_scale (e : PlanePoint K ≃ₗ[K] PlanePoint K) (c : K) (p : PlanePoint K) :
    e (scale c p) = scale c (e p) := by
  simpa only [scale_eq_smul] using e.map_smul c p

theorem different_map_iff (e : PlanePoint K ≃ₗ[K] PlanePoint K) (p q : PlanePoint K) :
    ProjectivelyDifferent (e p) (e q) ↔ ProjectivelyDifferent p q := by
  constructor
  · intro h c heq
    apply h c
    simpa only [map_scale] using congrArg (fun u => e u) heq
  · intro h c heq
    apply h c
    apply e.injective
    simpa only [map_scale] using heq

theorem off_map_iff (Q : PlanePoint K → K) (e : PlanePoint K ≃ₗ[K] PlanePoint K)
    (normalize : ∀ p, Q p = 0 ↔ Conic (e p)) (p : PlanePoint K) : Off (e p) ↔ Q p ≠ 0 := by
  unfold Off
  rw [sub_ne_zero]
  exact not_congr (normalize p).symm

def QuadraticDeletionAt (Q : PlanePoint K → K) (p : Fin 7 → PlanePoint K)
    (i : Fin 7) (center : PlanePoint K) : Prop :=
  Q center ≠ 0 ∧ ∃ σ : Fin 6 → Fin 6, (∀ a, σ (σ a) = a) ∧ (∀ a, σ a ≠ a) ∧
    ∀ a, planeInc (p (i.succAbove a)) (p (i.succAbove (σ a))) center = 0

theorem deletion_map_iff (Q : PlanePoint K → K) (e : PlanePoint K ≃ₗ[K] PlanePoint K)
    (normalize : ∀ p, Q p = 0 ↔ Conic (e p)) (p : Fin 7 → PlanePoint K)
    (i : Fin 7) (center : PlanePoint K) :
    DeletionAt (fun a => e (p a)) i (e center) ↔ QuadraticDeletionAt Q p i center := by
  constructor
  · rintro ⟨hOff, σ, hInv, hFix, hInc⟩
    refine ⟨(off_map_iff Q e normalize center).mp hOff, σ, hInv, hFix, ?_⟩
    intro a
    exact (incidence_map_iff e _ _ center).mp (hInc a)
  · rintro ⟨hOff, σ, hInv, hFix, hInc⟩
    refine ⟨(off_map_iff Q e normalize center).mpr hOff, σ, hInv, hFix, ?_⟩
    intro a
    exact (incidence_map_iff e _ _ center).mpr (hInc a)

/-- The statement of `SevenPlaneCenters.seven_distinct_centers` from S-01401. -/
def StandardSeven (K : Type*) [Field K] : Prop :=
  ∀ (p : Fin 7 → PlanePoint K),
    (∀ i, Conic (p i)) → (∀ i, Nonzero (p i)) →
    (∀ i j, i ≠ j → ProjectivelyDifferent (p i) (p j)) →
    ∀ missing : Fin 7, (∀ i, i ≠ missing → ∃ z, DeletionAt p i z) →
      ∃ centers : Fin 7 → PlanePoint K,
        (∀ i, Nonzero (centers i) ∧ DeletionAt p i (centers i)) ∧
        ∀ i j, i ≠ j → ProjectivelyDifferent (centers i) (centers j)

theorem seven_centers_of_normalization (standardModel : StandardSeven K)
    (Q : PlanePoint K → K) (e : PlanePoint K ≃ₗ[K] PlanePoint K)
    (normalize : ∀ p, Q p = 0 ↔ Conic (e p)) (p : Fin 7 → PlanePoint K)
    (conic : ∀ i, Q (p i) = 0) (nonzero : ∀ i, Nonzero (p i))
    (different : ∀ i j, i ≠ j → ProjectivelyDifferent (p i) (p j))
    (missing : Fin 7) (six : ∀ i, i ≠ missing → ∃ z, QuadraticDeletionAt Q p i z) :
    ∃ centers : Fin 7 → PlanePoint K,
      (∀ i, Nonzero (centers i) ∧ QuadraticDeletionAt Q p i (centers i)) ∧
      ∀ i j, i ≠ j → ProjectivelyDifferent (centers i) (centers j) := by
  let mapped := fun i => e (p i)
  have onModel (i : Fin 7) : Conic (mapped i) := (normalize (p i)).mp (conic i)
  have nonzeroModel (i : Fin 7) : Nonzero (mapped i) := (nonzero_map_iff e (p i)).mpr (nonzero i)
  have differentModel (i j : Fin 7) (hij : i ≠ j) : ProjectivelyDifferent (mapped i) (mapped j) :=
    (different_map_iff e (p i) (p j)).mpr (different i j hij)
  have sixModel (i : Fin 7) (hi : i ≠ missing) : ∃ z, DeletionAt mapped i z := by
    obtain ⟨z, hz⟩ := six i hi
    exact ⟨e z, (deletion_map_iff Q e normalize p i z).mpr hz⟩
  obtain ⟨w, hw, hDifferent⟩ := standardModel mapped onModel nonzeroModel differentModel missing sixModel
  let centers := fun i => e.symm (w i)
  have center_image (i : Fin 7) : e (centers i) = w i := e.apply_symm_apply (w i)
  refine ⟨centers, ?_, ?_⟩
  · intro i
    constructor
    · apply (nonzero_map_iff e (centers i)).mp
      rw [center_image i]
      exact (hw i).1
    · apply (deletion_map_iff Q e normalize p i (centers i)).mp
      rw [center_image i]
      exact (hw i).2
  · intro i j hij
    apply (different_map_iff e (centers i) (centers j)).mp
    rw [center_image i, center_image j]
    exact hDifferent i j hij

end TernaryTransport


namespace T1022Normalize

variable {K : Type*} [Field K]

def qmixed (a b c : K) (p : K × K × K) : K :=
  a * p.1 * p.2.1 + b * p.1 * p.2.2 + c * p.2.1 * p.2.2

private def forward (a b c : K) (p : K × K × K) : K × K × K :=
  (a * p.1 + c * p.2.2, (b * c) * p.2.2, (b * c) * (a * p.2.1 + b * p.2.2))

private def backward (a b c : K) (p : K × K × K) : K × K × K :=
  let z := p.2.1 / (b * c)
  ((p.1 - c * z) / a, (p.2.2 / (b * c) - b * z) / a, z)

private theorem product_div_left (k u : K) (hk : k ≠ 0) : k * u / k = u := by
  field_simp [hk] <;> ring

private theorem left_mul_div (k u : K) (hk : k ≠ 0) : k * (u / k) = u := by
  field_simp [hk] <;> ring

/-- A normalization valid in every characteristic. Its forward coordinates use only products and sums. -/
def normalizer (a b c : K) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    (K × K × K) ≃ₗ[K] (K × K × K) where
  toFun := forward a b c
  invFun := backward a b c
  left_inv := by
    rintro ⟨x, y, z⟩
    have hbc : b * c ≠ 0 := mul_ne_zero hb hc
    have hz : (b * c) * z / (b * c) = z := product_div_left _ _ hbc
    have hy : (b * c) * (a * y + b * z) / (b * c) = a * y + b * z :=
      product_div_left _ _ hbc
    apply Prod.ext
    · change (a * x + c * z - c * ((b * c) * z / (b * c))) / a = x
      rw [hz, add_sub_cancel_right]
      exact product_div_left _ _ ha
    · apply Prod.ext
      · change ((b * c) * (a * y + b * z) / (b * c) - b * ((b * c) * z / (b * c))) / a = y
        rw [hy, hz, add_sub_cancel_right]
        exact product_div_left _ _ ha
      · exact hz
  right_inv := by
    rintro ⟨u, v, w⟩
    have hbc : b * c ≠ 0 := mul_ne_zero hb hc
    apply Prod.ext
    · change a * ((u - c * (v / (b * c))) / a) + c * (v / (b * c)) = u
      rw [left_mul_div a _ ha, sub_add_cancel]
    · apply Prod.ext
      · change (b * c) * (v / (b * c)) = v
        exact left_mul_div _ _ hbc
      · change (b * c) * (a * ((w / (b * c) - b * (v / (b * c))) / a) + b * (v / (b * c))) = w
        rw [left_mul_div a _ ha, sub_add_cancel]
        exact left_mul_div _ _ hbc
  map_add' := by
    rintro ⟨x, y, z⟩ ⟨u, v, w⟩
    change (a * (x + u) + c * (z + w), (b * c) * (z + w),
      (b * c) * (a * (y + v) + b * (z + w))) =
      (a * x + c * z + (a * u + c * w), (b * c) * z + (b * c) * w,
        (b * c) * (a * y + b * z) + (b * c) * (a * v + b * w))
    ext <;> ring
  map_smul' := by
    rintro t ⟨x, y, z⟩
    change (a * (t * x) + c * (t * z), (b * c) * (t * z),
      (b * c) * (a * (t * y) + b * (t * z))) =
      (t * (a * x + c * z), t * ((b * c) * z), t * ((b * c) * (a * y + b * z)))
    ext <;> ring

theorem model_eq_abc (a b c : K) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (p : K × K × K) :
    (normalizer a b c ha hb hc p).1 * (normalizer a b c ha hb hc p).2.2 -
      (normalizer a b c ha hb hc p).2.1 ^ 2 = (a * b * c) * qmixed a b c p := by
  change (a * p.1 + c * p.2.2) * ((b * c) * (a * p.2.1 + b * p.2.2)) -
    ((b * c) * p.2.2) ^ 2 = (a * b * c) * qmixed a b c p
  unfold qmixed
  ring

theorem normalizer_conic_iff (a b c : K) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (p : K × K × K) :
    qmixed a b c p = 0 ↔ (normalizer a b c ha hb hc p).1 * (normalizer a b c ha hb hc p).2.2 =
      (normalizer a b c ha hb hc p).2.1 ^ 2 := by
  constructor
  · intro h
    apply sub_eq_zero.mp
    rw [model_eq_abc, h, mul_zero]
  · intro h
    have hz := sub_eq_zero.mpr h
    rw [model_eq_abc] at hz
    exact (mul_eq_zero.mp hz).resolve_left (mul_ne_zero (mul_ne_zero ha hb) hc)

theorem exists_normalizer (a b c : K) (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) :
    ∃ e : (K × K × K) ≃ₗ[K] (K × K × K), ∀ p,
      qmixed a b c p = 0 ↔ (e p).1 * (e p).2.2 = (e p).2.1 ^ 2 :=
  ⟨normalizer a b c ha hb hc, normalizer_conic_iff a b c ha hb hc⟩

end T1022Normalize

-- The plane-point definitions are supplied by SevenPlaneCenters.

namespace RegularPlane

open scoped BigOperators
open SevenPlaneCenters

variable {K : Type*} [Field K]

/-- Regularity means that the polar functional of each nonzero isotropic vector is nonzero.
This criterion also applies in characteristic two. -/
def Regular (Q : QuadraticForm K (PlanePoint K)) : Prop :=
  ∀ p : PlanePoint K, p ≠ 0 → Q p = 0 → ∃ z, Q.polarBilin p z ≠ 0

theorem nonzero_iff_ne_zero (p : PlanePoint K) : Nonzero p ↔ p ≠ 0 := by
  rcases p with ⟨x, y, z⟩
  simp [Nonzero]

private theorem pair_zero {p q : PlanePoint K} (hp : p ≠ 0) (hd : ProjectivelyDifferent p q)
    {x y : K} (h : x • p + y • q = 0) : x = 0 ∧ y = 0 := by
  have hlin : LinearIndependent K ![p, q] := (LinearIndependent.pair_iff' hp).mpr hd
  have hc := (Fintype.linearIndependent_iff.mp hlin) ![x, y]
    (by simpa [Fin.sum_univ_two] using h)
  exact ⟨hc 0, hc 1⟩

private theorem polar_symmetric (Q : QuadraticForm K (PlanePoint K)) (p q : PlanePoint K) :
    Q.polarBilin p q = Q.polarBilin q p := by
  simp only [QuadraticMap.polarBilin_apply_apply]
  exact QuadraticMap.polar_comm (⇑Q) p q

private theorem polar_self_zero (Q : QuadraticForm K (PlanePoint K)) {p : PlanePoint K}
    (hp : Q p = 0) : Q.polarBilin p p = 0 := by
  rw [QuadraticMap.polarBilin_apply_apply, QuadraticMap.polar_self, hp, smul_zero]

private theorem quadratic_add (Q : QuadraticForm K (PlanePoint K)) (p q : PlanePoint K) :
    Q (p + q) = Q p + Q q + Q.polarBilin p q := by
  rw [QuadraticMap.polarBilin_apply_apply]
  exact QuadraticMap.map_add (⇑Q) p q

private theorem quadratic_pair (Q : QuadraticForm K (PlanePoint K)) {p q : PlanePoint K}
    (hp : Q p = 0) (hq : Q q = 0) (a b : K) :
    Q (a • p + b • q) = a * b * Q.polarBilin p q := by
  simp only [quadratic_add, QuadraticMap.map_smul, hp, hq,
    map_smul, LinearMap.smul_apply, smul_eq_mul]
  ring

private noncomputable def tripleBasis {p q r : PlanePoint K}
    (h : LinearIndependent K ![p, q, r]) : Module.Basis (Fin 3) K (PlanePoint K) :=
  basisOfLinearIndependentOfCardEqFinrank h (by simp [PlanePoint, Module.finrank_prod])

private theorem tripleBasis_decompose {p q r : PlanePoint K}
    (h : LinearIndependent K ![p, q, r]) (z : PlanePoint K) :
    let c := (tripleBasis h).equivFun z
    c 0 • p + c 1 • q + c 2 • r = z := by
  have h0 : (![p, q, r] : Fin 3 → PlanePoint K) 0 = p := rfl
  have h1 : (![p, q, r] : Fin 3 → PlanePoint K) 1 = q := rfl
  have h2 : (![p, q, r] : Fin 3 → PlanePoint K) 2 = r := rfl
  simpa only [tripleBasis, Fin.sum_univ_three, coe_basisOfLinearIndependentOfCardEqFinrank,
    h0, h1, h2] using (tripleBasis h).sum_equivFun z

theorem polar_ne_zero (Q : QuadraticForm K (PlanePoint K)) (hreg : Regular Q)
    {p q : PlanePoint K} (hp : p ≠ 0) (hd : ProjectivelyDifferent p q)
    (hqp : Q p = 0) (hqq : Q q = 0) : Q.polarBilin p q ≠ 0 := by
  intro hpq
  obtain ⟨w, hw⟩ := hreg p hp hqp
  have hpp := polar_self_zero Q hqp
  have hqq' := polar_self_zero Q hqq
  have hqp' : Q.polarBilin q p = 0 := (polar_symmetric Q q p).trans hpq
  have hlin : LinearIndependent K ![p, q, w] := by
    apply Fintype.linearIndependent_iff.mpr
    intro a ha i
    have hsum : a 0 • p + a 1 • q + a 2 • w = 0 := by
      simpa [Fin.sum_univ_three] using ha
    have hthird : a 2 = 0 := by
      have h := congrArg (Q.polarBilin p) hsum
      have hm : a 2 * Q.polarBilin p w = 0 := by
        simpa only [map_add, map_smul, map_zero, hpp, hpq, smul_eq_mul, mul_zero, zero_add] using h
      exact (mul_eq_zero.mp hm).resolve_right hw
    have hpair := pair_zero hp hd (by simpa only [hthird, zero_smul, add_zero] using hsum)
    fin_cases i
    · exact hpair.1
    · exact hpair.2
    · exact hthird
  let a := -(Q.polarBilin q w)
  let b := Q.polarBilin p w
  let v := a • p + b • q
  have hv : v ≠ 0 := fun h => hw (pair_zero hp hd h).2
  have hqv : Q v = 0 := by
    rw [show v = a • p + b • q from rfl, quadratic_pair Q hqp hqq, hpq, mul_zero]
  have hvp : Q.polarBilin v p = 0 := by
    simp only [v, map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, hpp, hqp', smul_zero, add_zero]
  have hvq : Q.polarBilin v q = 0 := by
    simp only [v, map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, hpq, hqq', smul_zero, add_zero]
  have hvw : Q.polarBilin v w = 0 := by
    simp only [v, map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, a, b, smul_eq_mul]
    ring
  obtain ⟨z, hz⟩ := hreg v hv hqv
  let d := (tripleBasis hlin).equivFun z
  have hsum : d 0 • p + d 1 • q + d 2 • w = z := tripleBasis_decompose hlin z
  apply hz
  rw [← hsum]
  simp only [map_add, map_smul, hvp, hvq, hvw, smul_zero, add_zero]

theorem three_marked_independent (Q : QuadraticForm K (PlanePoint K)) (hreg : Regular Q)
    {p q r : PlanePoint K} (hp : p ≠ 0)
    (hpq : ProjectivelyDifferent p q) (hpr : ProjectivelyDifferent p r)
    (hqr : ProjectivelyDifferent q r)
    (hP : Q p = 0) (hQ : Q q = 0) (hR : Q r = 0) :
    LinearIndependent K ![p, q, r] := by
  apply Fintype.linearIndependent_iff.mpr
  intro a ha i
  have hsum : a 0 • p + a 1 • q + a 2 • r = 0 := by
    simpa [Fin.sum_univ_three] using ha
  have hThird : a 2 = 0 := by
    by_contra hn
    let c := (a 2)⁻¹
    let x := -(c * a 0)
    let y := -(c * a 1)
    have hscaled := congrArg (fun z : PlanePoint K => c • z) hsum
    have hsum' : (c * a 0) • p + (c * a 1) • q + r = 0 := by
      simpa only [smul_add, smul_smul, smul_zero, show c * a 2 = 1 from inv_mul_cancel₀ hn,
        one_smul] using hscaled
    have hr : r = x • p + y • q := by
      simpa only [x, y, neg_add, neg_smul] using eq_neg_of_add_eq_zero_right hsum'
    have hx : x ≠ 0 := by
      intro hz
      apply hqr y
      change y • q = r
      simpa only [hz, zero_smul, zero_add] using hr.symm
    have hy : y ≠ 0 := by
      intro hz
      apply hpr x
      change x • p = r
      simpa only [hz, zero_smul, add_zero] using hr.symm
    have hcontra := quadratic_pair Q hP hQ x y
    rw [← hr, hR] at hcontra
    exact (mul_ne_zero (mul_ne_zero hx hy) (polar_ne_zero Q hreg hp hpq hP hQ)) hcontra.symm
  have hpair := pair_zero hp hpq (by simpa only [hThird, zero_smul, add_zero] using hsum)
  fin_cases i
  · exact hpair.1
  · exact hpair.2
  · exact hThird

private def asTriple (K : Type*) [Field K] : (Fin 3 → K) ≃ₗ[K] PlanePoint K where
  toFun := fun x => (x 0, x 1, x 2)
  invFun := fun p => ![p.1, p.2.1, p.2.2]
  left_inv := by intro x; funext i; fin_cases i <;> rfl
  right_inv := by rintro ⟨x, y, z⟩; rfl
  map_add' := by intros; rfl
  map_smul' := by intros; rfl

private theorem quadratic_triple (Q : QuadraticForm K (PlanePoint K)) {p q r : PlanePoint K}
    (hp : Q p = 0) (hq : Q q = 0) (hr : Q r = 0) (x y z : K) :
    Q (x • p + y • q + z • r) =
      T1022Normalize.qmixed (Q.polarBilin p q) (Q.polarBilin p r) (Q.polarBilin q r) (x, y, z) := by
  rw [quadratic_add, quadratic_pair Q hp hq]
  simp only [T1022Normalize.qmixed, QuadraticMap.map_smul, hr,
    map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul]
  ring

/-- Three marked rational points supply the coordinate basis and a normalization over `K`. -/
theorem exists_normalization (Q : QuadraticForm K (PlanePoint K)) (hreg : Regular Q)
    {p q r : PlanePoint K} (hp : p ≠ 0) (hq : q ≠ 0)
    (hpq : ProjectivelyDifferent p q) (hpr : ProjectivelyDifferent p r)
    (hqr : ProjectivelyDifferent q r)
    (hP : Q p = 0) (hQ : Q q = 0) (hR : Q r = 0) :
    ∃ e : PlanePoint K ≃ₗ[K] PlanePoint K, ∀ z, Q z = 0 ↔ Conic (e z) := by
  let a := Q.polarBilin p q
  let b := Q.polarBilin p r
  let c := Q.polarBilin q r
  have ha : a ≠ 0 := polar_ne_zero Q hreg hp hpq hP hQ
  have hb : b ≠ 0 := polar_ne_zero Q hreg hp hpr hP hR
  have hc : c ≠ 0 := polar_ne_zero Q hreg hq hqr hQ hR
  have hlin := three_marked_independent Q hreg hp hpq hpr hqr hP hQ hR
  let coord := (tripleBasis hlin).equivFun.trans (asTriple K)
  let normalize := T1022Normalize.normalizer a b c ha hb hc
  refine ⟨coord.trans normalize, fun z => ?_⟩
  let t := (tripleBasis hlin).equivFun z
  have hsum : t 0 • p + t 1 • q + t 2 • r = z := tripleBasis_decompose hlin z
  have hqval : Q z = T1022Normalize.qmixed a b c (coord z) := by
    change Q z = T1022Normalize.qmixed a b c (t 0, t 1, t 2)
    exact hsum ▸ quadratic_triple Q hP hQ hR (t 0) (t 1) (t 2)
  rw [hqval]
  exact T1022Normalize.normalizer_conic_iff a b c ha hb hc (coord z)

end RegularPlane

namespace RegularPlaneExamples

open SevenPlaneCenters

noncomputable section

variable {K : Type*} [Field K]

def shear (v : PlanePoint K) : PlanePoint K := (v.1, v.1 + v.2.1, v.2.1 + v.2.2)
def undo (v : PlanePoint K) : PlanePoint K := (v.1, v.2.1 - v.1, v.2.2 - v.2.1 + v.1)
def qval (v : PlanePoint K) : K := v.1 * v.2.2 + v.1 * v.2.1 - v.2.1 ^ 2
def marked (t : K) : PlanePoint K := shear (1, t, t^2)

theorem shear_invertible (v : PlanePoint K) : undo (shear v) = v ∧ shear (undo v) = v := by
  rcases v with ⟨x, y, z⟩
  constructor <;> apply Prod.ext
  · rfl
  · apply Prod.ext <;> dsimp [undo, shear] <;> ring
  · rfl
  · apply Prod.ext <;> dsimp [undo, shear] <;> ring

theorem change_identity (v : PlanePoint K) : qval (shear v) = v.1 * v.2.2 - v.2.1^2 := by
  dsimp [qval, shear]
  ring

theorem marked_on_quadric (u : K) : qval (marked u) = 0 := by
  simp [marked, change_identity]

theorem marked_different (u v : K) (h : u ≠ v) :
    ProjectivelyDifferent (marked u) (marked v) := by
  intro c he
  have hc : c = 1 := by
    simpa [marked, shear, scale] using congrArg (fun p : PlanePoint K => p.1) he
  apply h
  simpa [marked, shear, scale, hc] using congrArg (fun p : PlanePoint K => p.2.1) he

theorem qval_regular (v : PlanePoint K) (hn : v ≠ 0) (hq : qval v = 0) :
    ∃ w, qval (v + w) - qval v - qval w ≠ 0 := by
  rcases v with ⟨x,y,z⟩
  by_cases hx : x = 0
  · subst x
    have hy : y = 0 := by
      simpa [qval] using hq
    subst y
    have hz : z ≠ 0 := by
      intro hz
      exact hn (by subst z; rfl)
    refine ⟨(1,0,0), ?_⟩
    change (0+1)*(z+0) + (0+1)*(0+0) - (0+0)^2 -
      (0*z+0*0-0^2) - (1*0+1*0-0^2) ≠ 0
    simpa using hz
  · refine ⟨(0,0,1), ?_⟩
    change (x+0)*(z+1) + (x+0)*(y+0) - (y+0)^2 -
      (x*z+x*y-y^2) - (0*1+0*0-0^2) ≠ 0
    convert hx using 1 <;> ring

abbrev OddF := ZMod 13
local instance : Fact (Nat.Prime 13) := ⟨by decide⟩

def labels13 : Fin 7 → OddF := ![0, 1, 2, 3, 4, 5, 9]
def center13 : Fin 7 → PlanePoint OddF :=
  ![(1,11,10), (1,0,9), (1,8,5), (1,12,3), (1,7,12), (1,9,11), (0,1,6)]
def partner13 : Fin 7 → Fin 6 → Fin 6 :=
  ![![5,3,4,1,2,0], ![2,5,0,4,3,1], ![5,4,3,2,1,0], ![3,2,1,0,5,4],
    ![1,0,4,5,2,3], ![2,3,0,1,5,4], ![5,4,3,2,1,0]]

theorem odd_pairing : ∀ i a, partner13 i (partner13 i a) = a ∧ partner13 i a ≠ a := by decide

theorem odd_secants : ∀ (i : Fin 7) (a : Fin 6),
    planeInc (marked (labels13 (i.succAbove a)))
      (marked (labels13 (i.succAbove (partner13 i a)))) (center13 i) = 0 := by decide

theorem odd_off : ∀ i, qval (center13 i) ≠ 0 := by decide

theorem odd_distinct : ∀ i j, i ≠ j → ProjectivelyDifferent (center13 i) (center13 j) := by
  unfold ProjectivelyDifferent
  decide

abbrev EvenF := GaloisField 2 3

theorem even_cardinality : Nat.card EvenF = 8 := by
  simpa using GaloisField.card 2 3 (by decide)

theorem two_zero : (2 : EvenF) = 0 := by exact CharP.cast_eq_zero EvenF 2

def center8 (d : EvenF) : PlanePoint EvenF := (0, 1, 1+d)

theorem twice_translate (u d : EvenF) : u+d+d=u := by linear_combination d * two_zero

-- Each nonzero d indexes the omitted point. Translation by d pairs the remaining six.
theorem even_matching (d : EvenF) (hd : d ≠ 0) (u : EvenF) (hu : u ≠ 0) (hud : u ≠ d) :
    u+d ≠ 0 ∧ u+d ≠ d ∧ u+d ≠ u ∧ (u+d)+d = u ∧
      planeInc (marked u) (marked (u+d)) (center8 d) = 0 := by
  refine ⟨?_, ?_, ?_, twice_translate u d, ?_⟩
  · intro h
    exact hud (by simpa [h] using (twice_translate u d).symm)
  · intro h
    apply hu
    linear_combination h
  · intro h
    apply hd
    linear_combination h
  · calc
      planeInc (marked u) (marked (u+d)) (center8 d) = -(2 : EvenF)*u*d := by
        dsimp [planeInc, marked, shear, center8]
        ring
      _ = 0 := by rw [two_zero]; ring

theorem even_off (d : EvenF) : qval (center8 d) ≠ 0 := by
  simp [qval, center8]

theorem even_distinct (d e : EvenF) (hne : d ≠ e) :
    ProjectivelyDifferent (center8 d) (center8 e) := by
  intro c h
  have hc : c = 1 := by
    simpa [scale, center8] using congrArg (fun p : PlanePoint EvenF => p.2.1) h
  have he := congrArg (fun p : PlanePoint EvenF => p.2.2) h
  apply hne
  simpa [scale, center8, hc] using he

-- The reducible form XZ vanishes identically on X=0. Its singular point is (0,1,0).
def singularVal (v : PlanePoint OddF) := v.1 * v.2.2
def isotropicLine (a b : OddF) : PlanePoint OddF := (0,a,b)
def singularTriple : Fin 3 → PlanePoint OddF := ![(0,1,0), (0,0,1), (0,1,1)]

theorem line_isotropic (a b : OddF) : singularVal (isotropicLine a b) = 0 := by
  simp [singularVal, isotropicLine]

theorem singular_radical (v : PlanePoint OddF) :
    singularVal ((0,1,0) + v) - singularVal (0,1,0) - singularVal v = 0 := by
  rcases v with ⟨x,y,z⟩
  change (0+x)*(0+z) - 0*0 - x*z = 0
  ring

theorem singular_three : (∀ i, singularVal (singularTriple i) = 0) ∧
    (∀ i j, i ≠ j → ProjectivelyDifferent (singularTriple i) (singularTriple j)) ∧
    (singularTriple 0 + singularTriple 1 = singularTriple 2) := by
  unfold ProjectivelyDifferent
  decide

end
end RegularPlaneExamples

namespace RegularPlane

open SevenPlaneCenters TernaryTransport

variable {K : Type*} [Field K]

/-- Coordinate-independent seven-center assertion, with the verified standard conic
theorem supplied as a named input. -/
theorem seven_centers_regular (standardModel : StandardSeven K)
    (Q : QuadraticForm K (PlanePoint K)) (hreg : Regular Q)
    (p : Fin 7 → PlanePoint K) (iso : ∀ i, Q (p i) = 0)
    (nz : ∀ i, Nonzero (p i)) (diff : ∀ i j, i ≠ j → ProjectivelyDifferent (p i) (p j))
    (missing : Fin 7) (hsix : ∀ i, i ≠ missing → ∃ z, QuadraticDeletionAt Q p i z) :
    ∃ centers : Fin 7 → PlanePoint K,
      (∀ i, Nonzero (centers i) ∧ QuadraticDeletionAt Q p i (centers i)) ∧
      ∀ i j, i ≠ j → ProjectivelyDifferent (centers i) (centers j) := by
  obtain ⟨e, he⟩ := exists_normalization Q hreg
    ((nonzero_iff_ne_zero _).mp (nz 0)) ((nonzero_iff_ne_zero _).mp (nz 1))
    (diff 0 1 (by decide)) (diff 0 2 (by decide)) (diff 1 2 (by decide)) (iso 0) (iso 1) (iso 2)
  exact seven_centers_of_normalization standardModel Q e he p iso nz diff missing hsix

end RegularPlane
