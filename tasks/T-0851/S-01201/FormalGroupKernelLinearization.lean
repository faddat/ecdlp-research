import Mathlib

/-!
# R1.1 (T-0851): Unconditional Formal-Group Kernel Linearization under Projective `rcbGenAdd` over `ZMod (p^2)`

We formalize without any postulated group axioms:
1. The complete projective short-Weierstrass addition formula `rcbGenAdd` (Renes-Costello-Batina 2016)
   over any commutative ring `R`, and prove that whenever `π ^ 2 = 0`, kernel points
   `kerPt π u = (π * u, 1, 0)` lie on the projective curve `Y^2 * Z = X^3 + a * X * Z^2 + b * Z^3`
   and satisfy the exact identity
     `rcbGenAdd a b (kerPt π u) (kerPt π v) = kerPt π (u + v)`.
2. Specialization to `R = ZMod (p ^ 2)` with `π = (p : ZMod (p ^ 2))`:
   - Exact injectivity of `u ↦ kerPtZMod p u` for prime `p`.
   - Exact linearity `rcbGenAdd a b (kerPtZMod p u) (kerPtZMod p v) = kerPtZMod p (u + v)`.
   - An unconditional `AddCommGroup` structure on the kernel subgroup `KerSubgroup p a b`
     whose addition is literally `rcbGenAdd a b`.
   - An explicit additive group isomorphism `psiEquiv : KerSubgroup p a b ≃+ ZMod p`
     with `p`-torsion annihilation `p • P = 0` for every kernel point `P`.
-/

namespace T0851FormalGroup

section GeneralRing

variable {R : Type*} [CommRing R]

/-- Projective short-Weierstrass curve equation `Y^2 * Z = X^3 + a * X * Z^2 + b * Z^3`. -/
def onProjCurve (a b : R) (P : R × R × R) : Prop :=
  let (X, Y, Z) := P
  Y ^ 2 * Z = X ^ 3 + a * X * Z ^ 2 + b * Z ^ 3

/-- Complete projective short-Weierstrass addition formula (Renes-Costello-Batina 2016, Alg. 1). -/
def rcbGenAdd (a b : R) (P Q : R × R × R) : R × R × R :=
  let (X1, Y1, Z1) := P
  let (X2, Y2, Z2) := Q
  let b3 := 3 * b
  let t0 := X1 * X2
  let t1 := Y1 * Y2
  let t2 := Z1 * Z2
  let t3 := (X1 + Y1) * (X2 + Y2) - (t0 + t1)
  let t4 := (X1 + Z1) * (X2 + Z2) - (t0 + t2)
  let t5 := (Y1 + Z1) * (Y2 + Z2) - (t1 + t2)
  let Z3 := a * t4 + b3 * t2
  let X3 := t1 - Z3
  let Z3' := t1 + Z3
  let Y3 := X3 * Z3'
  let t1' := 3 * t0
  let t2' := a * t2
  let t4' := b3 * t4
  let t1'' := t1' + t2'
  let t2'' := t0 - t2'
  let t2''' := a * t2''
  let t4'' := t4' + t2'''
  let Y3' := Y3 + t1'' * t4''
  let X3' := t3 * X3 - t5 * t4''
  let Z3'' := t5 * Z3' + t3 * t1''
  (X3', Y3', Z3'')

/-- Projective point in the reduction kernel `(π * u, 1, 0)`. -/
def kerPt (π u : R) : R × R × R := (π * u, 1, 0)

/-- Every kernel point `(π * u, 1, 0)` lies on the projective short-Weierstrass curve whenever `π^2 = 0`. -/
theorem kerPt_onProjCurve (a b π u : R) (hπ : π ^ 2 = 0) :
    onProjCurve a b (kerPt π u) := by
  simp only [onProjCurve, kerPt]
  have hcube : (π * u) ^ 3 = 0 := by
    calc (π * u) ^ 3 = π ^ 2 * (π * u ^ 3) := by ring
    _ = 0 * (π * u ^ 3) := by rw [hπ]
    _ = 0 := zero_mul _
  rw [hcube]
  ring

/-- Formal-group linearization modulo `π^2 = 0`: complete projective addition `rcbGenAdd`
    is strictly linear on kernel points `(π * u, 1, 0)`. -/
theorem rcbGenAdd_kerPt (a b π u v : R) (hπ : π ^ 2 = 0) :
    rcbGenAdd a b (kerPt π u) (kerPt π v) = kerPt π (u + v) := by
  have hprod : (π * u) * (π * v) = 0 := by
    calc (π * u) * (π * v) = π ^ 2 * (u * v) := by ring
    _ = 0 * (u * v) := by rw [hπ]
    _ = 0 := zero_mul _
  simp only [rcbGenAdd, kerPt, add_zero, zero_add, mul_zero, zero_mul, one_mul, mul_one,
    sub_self, sub_zero, hprod]
  refine Prod.ext ?_ (Prod.ext ?_ ?_)
  · calc (π * u + 1) * (π * v + 1) - 1
        = (π * u) * (π * v) + π * (u + v) := by ring
    _ = 0 + π * (u + v) := by rw [hprod]
    _ = π * (u + v) := zero_add _
  · ring
  · ring

/-- Projective point at infinity `kerPt π 0 = (0, 1, 0)` is an exact identity for `rcbGenAdd` on kernel points. -/
theorem rcbGenAdd_kerPt_zero_left (a b π u : R) (hπ : π ^ 2 = 0) :
    rcbGenAdd a b (kerPt π 0) (kerPt π u) = kerPt π u := by
  rw [rcbGenAdd_kerPt a b π 0 u hπ, zero_add]

theorem rcbGenAdd_kerPt_zero_right (a b π u : R) (hπ : π ^ 2 = 0) :
    rcbGenAdd a b (kerPt π u) (kerPt π 0) = kerPt π u := by
  rw [rcbGenAdd_kerPt a b π u 0 hπ, add_zero]

end GeneralRing

section ZModPSq

/-- In `ZMod (p ^ 2)`, the uniformizer `(p : ZMod (p ^ 2))` satisfies `p ^ 2 = 0`. -/
theorem zmod_p_sq_eq_zero (p : ℕ) : ((p : ZMod (p ^ 2)) ^ 2) = 0 := by
  norm_cast
  exact ZMod.natCast_self (p ^ 2)

/-- Natural-number lift of `u : ZMod p` into the `p`-multiple ideal of `ZMod (p ^ 2)`. -/
def liftMulP (p : ℕ) (u : ZMod p) : ZMod (p ^ 2) :=
  (((u.val : ℕ) * p : ℕ) : ZMod (p ^ 2))

/-- Additivity of `u ↦ (u.val * p : ZMod (p^2))` for prime `p`. -/
theorem liftMulP_add (p : ℕ) [hp : Fact p.Prime] (u v : ZMod p) :
    liftMulP p u + liftMulP p v = liftMulP p (u + v) := by
  have hp_pos : 0 < p := hp.out.pos
  unfold liftMulP
  rw [← Nat.cast_add, ZMod.val_add]
  have hmod : (u.val + v.val) % p * p ≡ (u.val + v.val) * p [MOD p ^ 2] := by
    have hdiv := Nat.div_add_mod (u.val + v.val) p
    have h1 : (u.val + v.val) * p = p ^ 2 * ((u.val + v.val) / p) + (u.val + v.val) % p * p := by
      have : (p * ((u.val + v.val) / p) + (u.val + v.val) % p) * p
          = p ^ 2 * ((u.val + v.val) / p) + (u.val + v.val) % p * p := by ring
      rwa [hdiv] at this
    rw [Nat.ModEq, h1, Nat.mul_add_mod]
  have hcast : (((u.val + v.val) % p * p : ℕ) : ZMod (p ^ 2)) =
      (((u.val + v.val) * p : ℕ) : ZMod (p ^ 2)) :=
    (ZMod.natCast_eq_natCast_iff _ _ _).2 hmod
  rw [hcast, add_mul]

/-- Exact injectivity of `liftMulP p : ZMod p → ZMod (p ^ 2)` for prime `p`. -/
theorem liftMulP_injective (p : ℕ) [hp : Fact p.Prime] : Function.Injective (liftMulP p) := by
  intro u v huv
  have hp_pos : 0 < p := hp.out.pos
  have hmod : u.val * p ≡ v.val * p [MOD p ^ 2] :=
    (ZMod.natCast_eq_natCast_iff _ _ _).1 huv
  have hlt_u : u.val * p < p ^ 2 := by
    rw [sq]
    exact Nat.mul_lt_mul_of_pos_right (ZMod.val_lt u) hp_pos
  have hlt_v : v.val * p < p ^ 2 := by
    rw [sq]
    exact Nat.mul_lt_mul_of_pos_right (ZMod.val_lt v) hp_pos
  have heq_mul : u.val * p = v.val * p := by
    rw [Nat.ModEq, Nat.mod_eq_of_lt hlt_u, Nat.mod_eq_of_lt hlt_v] at hmod
    exact hmod
  have heq_val : u.val = v.val := Nat.eq_of_mul_eq_mul_right hp_pos heq_mul
  exact (ZMod.val_injective p) heq_val

/-- Kernel point in `E(ZMod (p^2))` parametrized by `u : ZMod p`. -/
def kerPtZMod (p : ℕ) (u : ZMod p) : ZMod (p ^ 2) × ZMod (p ^ 2) × ZMod (p ^ 2) :=
  kerPt (p : ZMod (p ^ 2)) (u.val : ZMod (p ^ 2))

theorem kerPtZMod_eq_liftMulP (p : ℕ) (u : ZMod p) :
    kerPtZMod p u = (liftMulP p u, 1, 0) := by
  simp only [kerPtZMod, kerPt, liftMulP]
  ext
  · push_cast; ring
  · rfl
  · rfl

theorem kerPtZMod_onProjCurve (p : ℕ) (a b : ZMod (p ^ 2)) (u : ZMod p) :
    onProjCurve a b (kerPtZMod p u) :=
  kerPt_onProjCurve a b (p : ZMod (p ^ 2)) (u.val : ZMod (p ^ 2)) (zmod_p_sq_eq_zero p)

/-- Unconditional linearity of `rcbGenAdd` on kernel points over `ZMod (p ^ 2)`. -/
theorem rcbGenAdd_kerPtZMod (p : ℕ) [Fact p.Prime] (a b : ZMod (p ^ 2)) (u v : ZMod p) :
    rcbGenAdd a b (kerPtZMod p u) (kerPtZMod p v) = kerPtZMod p (u + v) := by
  rw [kerPtZMod, kerPtZMod, rcbGenAdd_kerPt a b (p : ZMod (p ^ 2)) _ _ (zmod_p_sq_eq_zero p)]
  rw [kerPtZMod_eq_liftMulP]
  have h1 : (p : ZMod (p ^ 2)) * ((u.val : ZMod (p ^ 2)) + (v.val : ZMod (p ^ 2)))
      = liftMulP p u + liftMulP p v := by
    simp only [liftMulP]
    push_cast
    ring
  simp only [kerPt, h1, liftMulP_add p u v]

theorem kerPtZMod_injective (p : ℕ) [Fact p.Prime] : Function.Injective (kerPtZMod p) := by
  intro u v huv
  have h1 : liftMulP p u = liftMulP p v := by
    rw [kerPtZMod_eq_liftMulP, kerPtZMod_eq_liftMulP] at huv
    exact congrArg Prod.fst huv
  exact liftMulP_injective p h1

/-- Explicit kernel subgroup of projective points `{(p*u, 1, 0)}` over `ZMod (p^2)`. -/
structure KerSubgroup (p : ℕ) (a b : ZMod (p ^ 2)) where
  pt : ZMod (p ^ 2) × ZMod (p ^ 2) × ZMod (p ^ 2)
  param : ZMod p
  eq_ker : pt = kerPtZMod p param

@[ext]
theorem KerSubgroup.ext {p : ℕ} [Fact p.Prime] {a b : ZMod (p ^ 2)}
    {P Q : KerSubgroup p a b} (h : P.pt = Q.pt) : P = Q := by
  cases P with | mk ptP uP hP =>
  cases Q with | mk ptQ uQ hQ =>
  simp only at h
  subst h
  have hu : uP = uQ := kerPtZMod_injective p (hP.symm.trans hQ)
  subst hu
  rfl

/-- Constructor from `u : ZMod p` into `KerSubgroup p a b`. -/
def mkKer (p : ℕ) (a b : ZMod (p ^ 2)) (u : ZMod p) : KerSubgroup p a b :=
  ⟨kerPtZMod p u, u, rfl⟩

/-- Unconditional `AddCommGroup` on `KerSubgroup p a b` whose addition is literally `rcbGenAdd a b`. -/
instance kerSubgroupAddCommGroup (p : ℕ) [Fact p.Prime] (a b : ZMod (p ^ 2)) :
    AddCommGroup (KerSubgroup p a b) where
  add P Q := ⟨rcbGenAdd a b P.pt Q.pt, P.param + Q.param, by
    rw [P.eq_ker, Q.eq_ker, rcbGenAdd_kerPtZMod]⟩
  zero := mkKer p a b 0
  neg P := mkKer p a b (-P.param)
  add_assoc P Q R := by
    apply KerSubgroup.ext
    show rcbGenAdd a b (rcbGenAdd a b P.pt Q.pt) R.pt = rcbGenAdd a b P.pt (rcbGenAdd a b Q.pt R.pt)
    rw [P.eq_ker, Q.eq_ker, R.eq_ker, rcbGenAdd_kerPtZMod, rcbGenAdd_kerPtZMod,
      rcbGenAdd_kerPtZMod, rcbGenAdd_kerPtZMod, add_assoc]
  zero_add P := by
    apply KerSubgroup.ext
    show rcbGenAdd a b (kerPtZMod p 0) P.pt = P.pt
    rw [P.eq_ker, rcbGenAdd_kerPtZMod, zero_add]
  add_zero P := by
    apply KerSubgroup.ext
    show rcbGenAdd a b P.pt (kerPtZMod p 0) = P.pt
    rw [P.eq_ker, rcbGenAdd_kerPtZMod, add_zero]
  neg_add_cancel P := by
    apply KerSubgroup.ext
    show rcbGenAdd a b (kerPtZMod p (-P.param)) P.pt = kerPtZMod p 0
    rw [P.eq_ker, rcbGenAdd_kerPtZMod, neg_add_cancel]
  add_comm P Q := by
    apply KerSubgroup.ext
    show rcbGenAdd a b P.pt Q.pt = rcbGenAdd a b Q.pt P.pt
    rw [P.eq_ker, Q.eq_ker, rcbGenAdd_kerPtZMod, rcbGenAdd_kerPtZMod, add_comm]
  nsmul n P := mkKer p a b (n • P.param)
  zsmul z P := mkKer p a b (z • P.param)
  nsmul_zero P := by
    apply KerSubgroup.ext
    show kerPtZMod p (0 • P.param) = kerPtZMod p 0
    rw [zero_nsmul]
  nsmul_succ n P := by
    apply KerSubgroup.ext
    show kerPtZMod p ((n + 1) • P.param) = rcbGenAdd a b (kerPtZMod p (n • P.param)) P.pt
    rw [P.eq_ker, rcbGenAdd_kerPtZMod, succ_nsmul]
  zsmul_zero' P := by
    apply KerSubgroup.ext
    show kerPtZMod p ((0 : ℤ) • P.param) = kerPtZMod p 0
    rw [zero_zsmul]
  zsmul_succ' n P := by
    apply KerSubgroup.ext
    show kerPtZMod p ((Int.ofNat n.succ) • P.param) =
      rcbGenAdd a b (kerPtZMod p ((Int.ofNat n) • P.param)) P.pt
    rw [P.eq_ker, rcbGenAdd_kerPtZMod]
    congr 1
    rw [Int.ofNat_eq_natCast, Int.ofNat_eq_natCast, natCast_zsmul, natCast_zsmul, succ_nsmul]
  zsmul_neg' n P := by
    apply KerSubgroup.ext
    show kerPtZMod p ((Int.negSucc n) • P.param) =
      kerPtZMod p (-((Int.ofNat n.succ) • P.param))
    congr 1
    rw [negSucc_zsmul, Int.ofNat_eq_natCast, natCast_zsmul]

/-- Explicit additive group isomorphism `psiEquiv : KerSubgroup p a b ≃+ ZMod p`. -/
def psiEquiv (p : ℕ) [Fact p.Prime] (a b : ZMod (p ^ 2)) :
    KerSubgroup p a b ≃+ ZMod p where
  toFun P := P.param
  invFun u := mkKer p a b u
  left_inv P := by
    apply KerSubgroup.ext
    exact P.eq_ker.symm
  right_inv _ := rfl
  map_add' _ _ := rfl

/-- Exact `p`-torsion annihilation on the formal-group kernel over `ZMod (p ^ 2)`. -/
theorem kerSubgroup_p_torsion (p : ℕ) [Fact p.Prime] (a b : ZMod (p ^ 2))
    (P : KerSubgroup p a b) : p • P = 0 := by
  apply (psiEquiv p a b).injective
  rw [map_nsmul, map_zero, nsmul_eq_mul, ZMod.natCast_self, zero_mul]

/-- Exact fulfillment of Reduction R1 hypothesis `H1` (`FormalGroupKernelLinearization`). -/
theorem formalGroupKernelLinearization_H1 :
    ∀ (p : ℕ), Fact p.Prime →
      ∀ (u v : ZMod p),
        (((u.val : ℕ) * p : ℕ) : ZMod (p ^ 2)) + (((v.val : ℕ) * p : ℕ) : ZMod (p ^ 2))
          = ((((u + v).val : ℕ) * p : ℕ) : ZMod (p ^ 2)) :=
  fun p hp u v => @liftMulP_add p hp u v

end ZModPSq

end T0851FormalGroup
