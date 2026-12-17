import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.NumberTheory.LegendreSymbol.Basic
import Mathlib.Tactic

/-!
# T-1003 (R14 Maurer-Wolf 3/3): Lean 4 Formalization of the Maurer-Wolf Reduction

This standalone file formalizes the algebraic soundness and explicit CDH oracle-query
accounting of the Maurer-Wolf reduction from ECDLP in a prime-order group `<P>` of
order `r > 3` to an exact ECCDH oracle `cdh (phi a) (phi b) = phi (a * b)`.

Scope note: This establishes the conditional algebraic soundness of the implicit-arithmetic layer of
the reduction from ECDLP to ECCDH given a `B`-smooth auxiliary elliptic curve `E_aux / F_r`. It does NOT
prove an unconditional classical `o(sqrt(r))` ECDLP algorithm.

Provenance: the structure of Parts 1, 2 and 4 follows the earlier submission S-01376 of this task, which was
returned for review; this version keeps those proofs and (a) adds the correspondence between the Jacobian
formulas and the affine group-law formulas (`jacDbl_affine`, `jacAddPub_affine`), (b) links the implicit
Legendre test to the existence of the embedding point (`embedding_iff_legendre`), (c) replaces the three
concrete instances by curves whose point counts are kernel-checked, and (d) states precisely which parts are
cost models and not formalized algorithms.

NOT formalized here: the Pohlig-Hellman projection, digit lifting and baby-step giant-step loops themselves
(only the cost model `phSubgroupQueries` and the bookkeeping of its sum are proved), the identification of the
Jacobian operations with the group law of Mathlib's `WeierstrassCurve.Affine.Point`, and any statement about
the existence of smooth-order curves.
-/

namespace MaurerWolf

/-! ## Part 1: Implicit `ZMod r` Arithmetic Oracle Model -/

/-- Abstract model of a prime-order subgroup `G` with generator embedding
`phi : ZMod r →+ G` (`n ↦ [n]P`) and an exact CDH oracle
`cdh (phi a) (phi b) = phi (a * b)`. -/
structure CDHOracle (r : ℕ) (G : Type*) [AddCommGroup G] where
  phi : ZMod r →+ G
  phi_inj : Function.Injective phi
  cdh : G → G → G
  cdh_spec : ∀ a b : ZMod r, cdh (phi a) (phi b) = phi (a * b)

section OracleBasics

variable {r : ℕ} {G : Type*} [AddCommGroup G]

theorem imp_add (O : CDHOracle r G) (a b : ZMod r) :
    O.phi a + O.phi b = O.phi (a + b) :=
  (O.phi.map_add a b).symm

theorem imp_sub (O : CDHOracle r G) (a b : ZMod r) :
    O.phi a - O.phi b = O.phi (a - b) :=
  (O.phi.map_sub a b).symm

theorem imp_neg (O : CDHOracle r G) (a : ZMod r) :
    -O.phi a = O.phi (-a) :=
  (O.phi.map_neg a).symm

theorem imp_nsmul (O : CDHOracle r G) (c : ℕ) (a : ZMod r) :
    c • O.phi a = O.phi ((c : ZMod r) * a) := by
  rw [← O.phi.map_nsmul, nsmul_eq_mul]

theorem imp_eq_iff (O : CDHOracle r G) (a b : ZMod r) :
    O.phi a = O.phi b ↔ a = b :=
  O.phi_inj.eq_iff

theorem imp_zero_iff (O : CDHOracle r G) (a : ZMod r) :
    O.phi a = 0 ↔ a = 0 := by
  rw [← O.phi.map_zero]
  exact O.phi_inj.eq_iff

end OracleBasics

/-! ## Part 2: Implicit Powering, Fermat Inversion, and Legendre Testing -/

/-- Cost-instrumented implicit binary square-and-multiply powering.
Returns `(result, cdh_queries)`. -/
def impPow {r : ℕ} {G : Type*} [AddCommGroup G] (O : CDHOracle r G) (u : G) : ℕ → G × ℕ
  | 0 => (O.phi 1, 0)
  | 1 => (u, 0)
  | n + 2 =>
    let k := n + 2
    let half := impPow O u (k / 2)
    let sq := O.cdh half.1 half.1
    if k % 2 = 0 then
      (sq, half.2 + 1)
    else
      (O.cdh sq u, half.2 + 2)
termination_by k => k
decreasing_by
  exact Nat.div_lt_self (by omega) (by decide)

theorem impPow_val {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (a : ZMod r) :
    ∀ k : ℕ, (impPow O (O.phi a) k).1 = O.phi (a ^ k) := by
  intro k
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    match k with
    | 0 =>
      simp [impPow]
    | 1 =>
      simp [impPow]
    | n + 2 =>
      have hlt : (n + 2) / 2 < n + 2 := Nat.div_lt_self (by omega) (by decide)
      have ih_half := ih ((n + 2) / 2) hlt
      unfold impPow
      dsimp only
      split_ifs with hmod
      · rw [ih_half, O.cdh_spec, ← pow_add]
        have hsum : (n + 2) / 2 + (n + 2) / 2 = n + 2 := by omega
        rw [hsum]
      · rw [ih_half, O.cdh_spec, O.cdh_spec, ← pow_add, ← pow_succ]
        have hsum : (n + 2) / 2 + (n + 2) / 2 + 1 = n + 2 := by omega
        rw [hsum]

theorem impPow_queries_le {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (u : G) :
    ∀ k : ℕ, (impPow O u k).2 ≤ 2 * Nat.log2 k := by
  intro k
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    match k with
    | 0 =>
      simp [impPow]
    | 1 =>
      simp [impPow]
    | n + 2 =>
      have hlt : (n + 2) / 2 < n + 2 := Nat.div_lt_self (by omega) (by decide)
      have ih_half := ih ((n + 2) / 2) hlt
      have hlog : Nat.log2 (n + 2) = Nat.log2 ((n + 2) / 2) + 1 := by
        rw [Nat.log2_def]
        simp [show 2 ≤ n + 2 by omega]
      unfold impPow
      dsimp only
      split_ifs <;> omega

/-- Implicit Fermat inversion via `a^(r - 2)` in `ZMod r`. -/
def impInv {r : ℕ} {G : Type*} [AddCommGroup G] (O : CDHOracle r G) (u : G) : G × ℕ :=
  impPow O u (r - 2)

/-- Implicit Legendre symbol evaluation via `a^((r - 1) / 2)` in `ZMod r`. -/
def impLegendre {r : ℕ} {G : Type*} [AddCommGroup G] (O : CDHOracle r G) (u : G) : G × ℕ :=
  impPow O u ((r - 1) / 2)

private lemma log2_mono {a b : ℕ} (h : a ≤ b) : Nat.log2 a ≤ Nat.log2 b := by
  by_cases ha : a = 0
  · subst ha
    exact Nat.zero_le _
  · rw [Nat.log2_eq_log_two, Nat.log2_eq_log_two]
    exact Nat.log_mono_right h

theorem zmod_pow_sub_two {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r)
    (a : ZMod r) (ha : a ≠ 0) :
    a ^ (r - 2) = a⁻¹ := by
  have hflt : a ^ (r - 1) = 1 := ZMod.pow_card_sub_one_eq_one ha
  have hmul : a ^ (r - 2) * a = 1 := by
    rw [← pow_succ, show r - 2 + 1 = r - 1 by omega]
    exact hflt
  exact eq_inv_of_mul_eq_one_left hmul

theorem impInv_val {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r)
    {G : Type*} [AddCommGroup G] (O : CDHOracle r G)
    (a : ZMod r) (ha : a ≠ 0) :
    (impInv O (O.phi a)).1 = O.phi a⁻¹ := by
  unfold impInv
  rw [impPow_val, zmod_pow_sub_two hr a ha]

theorem impInv_queries_le {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (u : G) :
    (impInv O u).2 ≤ 2 * Nat.log2 r := by
  unfold impInv
  calc (impPow O u (r - 2)).2 ≤ 2 * Nat.log2 (r - 2) := impPow_queries_le O u (r - 2)
    _ ≤ 2 * Nat.log2 r := Nat.mul_le_mul_left 2 (log2_mono (Nat.sub_le r 2))

theorem impLegendre_val {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (a : ZMod r) :
    (impLegendre O (O.phi a)).1 = O.phi (a ^ ((r - 1) / 2)) :=
  impPow_val O a ((r - 1) / 2)

theorem impLegendre_queries_le {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (u : G) :
    (impLegendre O u).2 ≤ 2 * Nat.log2 r := by
  unfold impLegendre
  calc (impPow O u ((r - 1) / 2)).2 ≤ 2 * Nat.log2 ((r - 1) / 2) :=
        impPow_queries_le O u ((r - 1) / 2)
    _ ≤ 2 * Nat.log2 r := Nat.mul_le_mul_left 2 (log2_mono (by omega))

theorem impLegendre_eq_one_iff_isSquare {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r)
    {G : Type*} [AddCommGroup G] (O : CDHOracle r G)
    (a : ZMod r) (ha : a ≠ 0) :
    (impLegendre O (O.phi a)).1 = O.phi 1 ↔ IsSquare a := by
  rw [impLegendre_val, O.phi_inj.eq_iff]
  have hprime : Nat.Prime r := Fact.out
  have hodd : r ≠ 2 := by omega
  have hodd_r : Odd r := hprime.odd_of_ne_two hodd
  have hmul : 2 * ((r - 1) / 2) = r - 1 := by
    rcases hodd_r with ⟨k, hk⟩
    omega
  constructor
  · intro hpow
    let u : (ZMod r)ˣ := Units.mk0 a ha
    obtain ⟨g, hg⟩ := IsCyclic.exists_generator (α := (ZMod r)ˣ)
    obtain ⟨k, hk⟩ := hg u
    have hu_pow : u ^ ((r - 1) / 2) = 1 := by
      ext
      simpa [u] using hpow
    have hgk : (g ^ k) ^ ((r - 1) / 2) = 1 := by
      simpa [hk] using hu_pow
    have hgk2 : g ^ (k * (((r - 1) / 2 : ℕ) : ℤ)) = 1 := by
      rw [zpow_mul, zpow_natCast]
      exact hgk
    have hord_eq : orderOf g = Fintype.card (ZMod r)ˣ := by
      rw [orderOf_eq_card_of_forall_mem_zpowers hg, Nat.card_eq_fintype_card]
    have hcard : Fintype.card (ZMod r)ˣ = r - 1 := by
      rw [ZMod.card_units_eq_totient, Nat.totient_prime hprime]
    have hdvd : ((r - 1 : ℕ) : ℤ) ∣ k * (((r - 1) / 2 : ℕ) : ℤ) := by
      have h1 : (orderOf g : ℤ) ∣ k * (((r - 1) / 2 : ℕ) : ℤ) :=
        orderOf_dvd_iff_zpow_eq_one.mpr hgk2
      rw [hord_eq, hcard] at h1
      exact h1
    have h2k : (2 : ℤ) ∣ k := by
      rcases hdvd with ⟨m, hm⟩
      refine ⟨m, ?_⟩
      have hhalf_pos : (0 : ℤ) < (((r - 1) / 2 : ℕ) : ℤ) := by omega
      have hmul_z : ((r - 1 : ℕ) : ℤ) = 2 * (((r - 1) / 2 : ℕ) : ℤ) := by omega
      rw [hmul_z] at hm
      nlinarith
    rcases h2k with ⟨m, rfl⟩
    refine ⟨((g ^ m : (ZMod r)ˣ) : ZMod r), ?_⟩
    have hgm : u = g ^ m * g ^ m := by
      dsimp only at hk
      rw [← hk, show 2 * m = m + m by ring, zpow_add]
    have hval := congrArg (fun x : (ZMod r)ˣ => (x : ZMod r)) hgm
    simpa [u] using hval
  · intro hsq
    rcases hsq with ⟨b, rfl⟩
    have hb : b ≠ 0 := by
      intro h0
      subst h0
      exact ha (by simp)
    rw [← pow_two, ← pow_mul, hmul]
    exact ZMod.pow_card_sub_one_eq_one hb

/-! ## Part 3: Lifted Weierstrass Jacobian Curve Arithmetic & Unique Secret Recovery -/

/-- Short-Weierstrass auxiliary elliptic curve `y^2 = x^3 + A x + B` over `ZMod r`. -/
structure AuxCurve (r : ℕ) where
  A : ZMod r
  B : ZMod r
  nonsingular : 4 * A ^ 3 + 27 * B ^ 2 ≠ 0

/-- Affine curve equation on `E_aux / ZMod r`. -/
def OnAffCurve {r : ℕ} (E : AuxCurve r) (x y : ZMod r) : Prop :=
  y ^ 2 = x ^ 3 + E.A * x + E.B

/-- Jacobian projective point `(X : Y : Z)` over `ZMod r`. -/
structure JacPt (r : ℕ) where
  X : ZMod r
  Y : ZMod r
  Z : ZMod r

/-- Jacobian projective curve equation `Y^2 = X^3 + A X Z^4 + B Z^6`. -/
def OnJacCurve {r : ℕ} (E : AuxCurve r) (P : JacPt r) : Prop :=
  P.Y ^ 2 = P.X ^ 3 + E.A * P.X * P.Z ^ 4 + E.B * P.Z ^ 6

/-- Projective-to-affine x-coordinate `X / Z^2`. -/
def jacAffX {r : ℕ} (P : JacPt r) : ZMod r := P.X * (P.Z ^ 2)⁻¹

/-- Projective-to-affine y-coordinate `Y / Z^3`. -/
def jacAffY {r : ℕ} (P : JacPt r) : ZMod r := P.Y * (P.Z ^ 3)⁻¹

theorem onJacCurve_toAff {r : ℕ} [Fact (Nat.Prime r)]
    (E : AuxCurve r) (P : JacPt r) (hP : OnJacCurve E P) (hZ : P.Z ≠ 0) :
    OnAffCurve E (jacAffX P) (jacAffY P) := by
  unfold OnAffCurve jacAffX jacAffY
  unfold OnJacCurve at hP
  have hZ2 : P.Z ^ 2 ≠ 0 := pow_ne_zero 2 hZ
  have hZ3 : P.Z ^ 3 ≠ 0 := pow_ne_zero 3 hZ
  have hZ6 : P.Z ^ 6 ≠ 0 := pow_ne_zero 6 hZ
  field_simp [hZ, hZ2, hZ3, hZ6]
  linear_combination hP

/-- Exact Jacobian doubling formula (`dbl-2007-bl`) over `ZMod r`. -/
def jacDbl {r : ℕ} (E : AuxCurve r) (P : JacPt r) : JacPt r :=
  let XX := P.X * P.X
  let YY := P.Y * P.Y
  let YYYY := YY * YY
  let ZZ := P.Z * P.Z
  let S := (2 : ZMod r) * ((P.X + YY) * (P.X + YY) - XX - YYYY)
  let ZZZZ := ZZ * ZZ
  let M := (3 : ZMod r) * XX + E.A * ZZZZ
  let X3 := M * M - (2 : ZMod r) * S
  let Y3 := M * (S - X3) - (8 : ZMod r) * YYYY
  let Z3 := (P.Y + P.Z) * (P.Y + P.Z) - YY - ZZ
  ⟨X3, Y3, Z3⟩

/-- Polynomial identity proving `jacDbl` preserves `OnJacCurve` unconditionally over any `ZMod r`. -/
theorem jacDbl_onCurve {r : ℕ} (E : AuxCurve r) (P : JacPt r) (hP : OnJacCurve E P) :
    OnJacCurve E (jacDbl E P) := by
  unfold OnJacCurve jacDbl at *
  dsimp only
  linear_combination (64 * P.Y ^ 6) * hP

/-- Exact mixed addition: Jacobian `P` + public affine `(x2, y2)` over `ZMod r`. -/
def jacAddPub {r : ℕ} (P : JacPt r) (x2 y2 : ZMod r) : JacPt r :=
  let Z1Z1 := P.Z * P.Z
  let U2 := x2 * Z1Z1
  let Z1Z1Z1 := P.Z * Z1Z1
  let S2 := y2 * Z1Z1Z1
  let H := U2 - P.X
  let R := S2 - P.Y
  let HH := H * H
  let HHH := H * HH
  let V := P.X * HH
  let X3 := R * R - HHH - (2 : ZMod r) * V
  let Y3 := R * (V - X3) - P.Y * HHH
  let Z3 := P.Z * H
  ⟨X3, Y3, Z3⟩

/-- Polynomial identity proving `jacAddPub` preserves `OnJacCurve` whenever `P` and `(x2, y2)` lie on `E`. -/
theorem jacAddPub_onCurve {r : ℕ} (E : AuxCurve r) (P : JacPt r) (x2 y2 : ZMod r)
    (hP : OnJacCurve E P) (h2 : OnAffCurve E x2 y2) :
    OnJacCurve E (jacAddPub P x2 y2) := by
  unfold OnJacCurve OnAffCurve jacAddPub at *
  dsimp only
  linear_combination
    (-P.Z ^ 12 * x2 ^ 3 * E.B - P.Z ^ 12 * x2 ^ 4 * E.A + P.Z ^ 12 * x2 ^ 6
     + 2 * P.Y * P.Z ^ 9 * x2 ^ 3 * y2 - P.Y ^ 2 * P.Z ^ 6 * x2 ^ 3
     + 3 * P.X * P.Z ^ 10 * x2 ^ 2 * E.B + 3 * P.X * P.Z ^ 10 * x2 ^ 3 * E.A
     - 6 * P.X * P.Z ^ 10 * x2 ^ 5 - 6 * P.X * P.Y * P.Z ^ 7 * x2 ^ 2 * y2
     + 3 * P.X * P.Y ^ 2 * P.Z ^ 4 * x2 ^ 2 - 3 * P.X ^ 2 * P.Z ^ 8 * x2 * E.B
     - 3 * P.X ^ 2 * P.Z ^ 8 * x2 ^ 2 * E.A + 12 * P.X ^ 2 * P.Z ^ 8 * x2 ^ 4
     + 6 * P.X ^ 2 * P.Y * P.Z ^ 5 * x2 * y2 - 3 * P.X ^ 2 * P.Y ^ 2 * P.Z ^ 2 * x2
     + P.X ^ 3 * P.Z ^ 6 * E.B + P.X ^ 3 * P.Z ^ 6 * x2 * E.A - 9 * P.X ^ 3 * P.Z ^ 6 * x2 ^ 3
     - 2 * P.X ^ 3 * P.Y * P.Z ^ 3 * y2 + P.X ^ 3 * P.Y ^ 2
     + 3 * P.X ^ 5 * P.Z ^ 2 * x2 - P.X ^ 6) * hP
    + (P.Z ^ 18 * x2 ^ 3 * E.B + P.Z ^ 18 * x2 ^ 3 * y2 ^ 2 - P.Z ^ 18 * x2 ^ 6
       - 2 * P.Y * P.Z ^ 15 * x2 ^ 3 * y2 - 3 * P.X * P.Z ^ 16 * x2 ^ 2 * E.B
       - 3 * P.X * P.Z ^ 16 * x2 ^ 2 * y2 ^ 2 + P.X * P.Z ^ 16 * x2 ^ 3 * E.A
       + 3 * P.X * P.Z ^ 16 * x2 ^ 5 + 6 * P.X * P.Y * P.Z ^ 13 * x2 ^ 2 * y2
       + 3 * P.X ^ 2 * P.Z ^ 14 * x2 * E.B + 3 * P.X ^ 2 * P.Z ^ 14 * x2 * y2 ^ 2
       - 3 * P.X ^ 2 * P.Z ^ 14 * x2 ^ 2 * E.A - 6 * P.X ^ 2 * P.Y * P.Z ^ 11 * x2 * y2
       - P.X ^ 3 * P.Z ^ 12 * E.B - P.X ^ 3 * P.Z ^ 12 * y2 ^ 2
       + 3 * P.X ^ 3 * P.Z ^ 12 * x2 * E.A - 9 * P.X ^ 3 * P.Z ^ 12 * x2 ^ 3
       + 2 * P.X ^ 3 * P.Y * P.Z ^ 9 * y2 - P.X ^ 4 * P.Z ^ 10 * E.A
       + 12 * P.X ^ 4 * P.Z ^ 10 * x2 ^ 2 - 6 * P.X ^ 5 * P.Z ^ 8 * x2
       + P.X ^ 6 * P.Z ^ 6) * h2


/-! ## Part 3b: Jacobian formulas versus the affine group law, and the embedding step -/

theorem two_ne_zero_zmod {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r) : (2 : ZMod r) ≠ 0 := by
  intro h
  have h' : ((2 : ℕ) : ZMod r) = 0 := by exact_mod_cast h
  have hd : r ∣ 2 := by
    first
      | exact (ZMod.natCast_eq_zero_iff 2 r).mp h'
      | exact (ZMod.natCast_zmod_eq_zero_iff_dvd 2 r).mp h'
  have := Nat.le_of_dvd (by norm_num) hd
  omega

/-- Affine doubling on `y^2 = x^3 + A x + B` (chord-tangent formulas). -/
def affDblX {r : ℕ} [Fact (Nat.Prime r)] (A x y : ZMod r) : ZMod r := ((3 * x ^ 2 + A) / (2 * y)) ^ 2 - 2 * x

def affDblY {r : ℕ} [Fact (Nat.Prime r)] (A x y : ZMod r) : ZMod r :=
  ((3 * x ^ 2 + A) / (2 * y)) * (x - affDblX A x y) - y

/-- Affine addition of two points with different abscissae. -/
def affAddX {r : ℕ} [Fact (Nat.Prime r)] (x1 y1 x2 y2 : ZMod r) : ZMod r := ((y2 - y1) / (x2 - x1)) ^ 2 - x1 - x2

def affAddY {r : ℕ} [Fact (Nat.Prime r)] (x1 y1 x2 y2 : ZMod r) : ZMod r :=
  ((y2 - y1) / (x2 - x1)) * (x1 - affAddX x1 y1 x2 y2) - y1

/-- `jacDbl` is affine doubling: for `Z != 0` and `Y != 0` the affine image of `jacDbl P` is the tangent-line
doubling of the affine image of `P`. -/
theorem jacDbl_affine {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r) (E : AuxCurve r) (P : JacPt r)
    (hZ : P.Z ≠ 0) (hY : P.Y ≠ 0) :
    (jacDbl E P).Z ≠ 0 ∧
      jacAffX (jacDbl E P) = affDblX E.A (jacAffX P) (jacAffY P) ∧
      jacAffY (jacDbl E P) = affDblY E.A (jacAffX P) (jacAffY P) := by
  have h2 := two_ne_zero_zmod hr
  have hZ3 : (jacDbl E P).Z = 2 * P.Y * P.Z := by unfold jacDbl; ring
  have hne : (jacDbl E P).Z ≠ 0 := by
    rw [hZ3]; exact mul_ne_zero (mul_ne_zero h2 hY) hZ
  refine ⟨hne, ?_, ?_⟩
  · simp only [jacAffX, jacAffY, affDblX]
    rw [hZ3]
    unfold jacDbl
    dsimp only
    field_simp
    ring
  · simp only [jacAffX, jacAffY, affDblY, affDblX]
    rw [hZ3]
    unfold jacDbl
    dsimp only
    field_simp
    ring

/-- `jacAddPub` is affine addition: for `Z != 0` and different abscissae the affine image of the mixed sum
is the chord-line sum of the affine image of `P` and the public point. -/
theorem jacAddPub_affine {r : ℕ} [Fact (Nat.Prime r)] (P : JacPt r) (x2 y2 : ZMod r)
    (hZ : P.Z ≠ 0) (hx : x2 ≠ jacAffX P) :
    (jacAddPub P x2 y2).Z ≠ 0 ∧
      jacAffX (jacAddPub P x2 y2) = affAddX (jacAffX P) (jacAffY P) x2 y2 ∧
      jacAffY (jacAddPub P x2 y2) = affAddY (jacAffX P) (jacAffY P) x2 y2 := by
  have hZ2 : P.Z ^ 2 ≠ 0 := pow_ne_zero 2 hZ
  have hZ3' : P.Z ^ 3 ≠ 0 := pow_ne_zero 3 hZ
  obtain ⟨H, hHd⟩ : ∃ H : ZMod r, H = x2 * (P.Z * P.Z) - P.X := ⟨_, rfl⟩
  obtain ⟨R, hRd⟩ : ∃ R : ZMod r, R = y2 * (P.Z * (P.Z * P.Z)) - P.Y := ⟨_, rfl⟩
  have hx' : x2 - P.X * (P.Z ^ 2)⁻¹ ≠ 0 := by simpa [jacAffX] using sub_ne_zero.mpr hx
  have hxH : x2 - P.X * (P.Z ^ 2)⁻¹ = H / P.Z ^ 2 := by
    rw [hHd]
    first | (field_simp; done) | (field_simp; ring)
  have hH : H ≠ 0 := by
    intro h0
    apply hx'
    rw [hxH, h0, zero_div]
  have hyR : y2 - P.Y * (P.Z ^ 3)⁻¹ = R / P.Z ^ 3 := by
    rw [hRd]
    first | (field_simp; done) | (field_simp; ring)
  have hx2 : x2 = (H + P.X) / P.Z ^ 2 := by
    rw [hHd]
    first | (field_simp; done) | (field_simp; ring)
  have hYd : P.Y = y2 * (P.Z * (P.Z * P.Z)) - R := by rw [hRd]; ring
  have hZ3 : (jacAddPub P x2 y2).Z = P.Z * (x2 * (P.Z * P.Z) - P.X) := by unfold jacAddPub; ring
  have hne : (jacAddPub P x2 y2).Z ≠ 0 := by
    rw [hZ3, ← hHd]; exact mul_ne_zero hZ hH
  refine ⟨hne, ?_, ?_⟩
  · simp only [jacAffX, jacAffY, affAddX]
    rw [hZ3]
    unfold jacAddPub
    dsimp only
    rw [← hHd, ← hRd, hxH, hyR, hx2]
    field_simp
    ring
  · simp only [jacAffX, jacAffY, affAddY, affAddX]
    rw [hZ3]
    unfold jacAddPub
    dsimp only
    rw [← hHd, ← hRd, hxH, hyR, hYd, hx2]
    field_simp
    ring

/-- Jacobian negation. -/
def jacNeg {r : ℕ} (P : JacPt r) : JacPt r := ⟨P.X, -P.Y, P.Z⟩

theorem jacNeg_onCurve {r : ℕ} (E : AuxCurve r) (P : JacPt r) (hP : OnJacCurve E P) :
    OnJacCurve E (jacNeg P) := by
  unfold OnJacCurve jacNeg at *
  simpa using hP

/-- A point and its negative have the same affine abscissa, which is why the reduction can only recover the
secret from the x-coordinate (no sign information is needed or used). -/
theorem jacAffX_neg {r : ℕ} (P : JacPt r) : jacAffX (jacNeg P) = jacAffX P := rfl

/-- The implicit Legendre test passes exactly when the shifted abscissa carries a point of `E_aux`. -/
theorem embedding_iff_legendre {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r)
    {G : Type*} [AddCommGroup G] (O : CDHOracle r G) (E : AuxCurve r) (x : ZMod r)
    (hx : x ^ 3 + E.A * x + E.B ≠ 0) :
    (impLegendre O (O.phi (x ^ 3 + E.A * x + E.B))).1 = O.phi 1 ↔ ∃ y : ZMod r, OnAffCurve E x y := by
  rw [impLegendre_eq_one_iff_isSquare hr O _ hx]
  constructor
  · rintro ⟨y, hy⟩
    exact ⟨y, by unfold OnAffCurve; rw [hy]; ring⟩
  · rintro ⟨y, hy⟩
    exact ⟨y, by unfold OnAffCurve at hy; rw [← hy]; ring⟩

/-- Implicit (oracle-lifted) Jacobian point stored as three group elements in `G`. -/
structure ImpJacPt (G : Type*) where
  X : G
  Y : G
  Z : G

/-- Representation invariant linking an implicit point `Q` in `G` to `P` on `E_aux / ZMod r`. -/
def Represents {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (P : JacPt r) (Q : ImpJacPt G) : Prop :=
  Q.X = O.phi P.X ∧ Q.Y = O.phi P.Y ∧ Q.Z = O.phi P.Z

/-- Lifted Jacobian doubling using exactly 9 `O.cdh` queries and public scalar multiplications. -/
def impJacDbl {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (A_nat : ℕ) (Q : ImpJacPt G) : ImpJacPt G × ℕ :=
  let XX := O.cdh Q.X Q.X
  let YY := O.cdh Q.Y Q.Y
  let YYYY := O.cdh YY YY
  let ZZ := O.cdh Q.Z Q.Z
  let X1_YY := Q.X + YY
  let S := (2 : ℕ) • (O.cdh X1_YY X1_YY - XX - YYYY)
  let ZZZZ := O.cdh ZZ ZZ
  let M := (3 : ℕ) • XX + A_nat • ZZZZ
  let X3 := O.cdh M M - (2 : ℕ) • S
  let Y3 := O.cdh M (S - X3) - (8 : ℕ) • YYYY
  let Y1_Z1 := Q.Y + Q.Z
  let Z3 := O.cdh Y1_Z1 Y1_Z1 - YY - ZZ
  (⟨X3, Y3, Z3⟩, 9)

theorem impJacDbl_represents {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (E : AuxCurve r) (A_nat : ℕ) (hA : (A_nat : ZMod r) = E.A)
    (P : JacPt r) (Q : ImpJacPt G) (hRep : Represents O P Q) :
    Represents O (jacDbl E P) (impJacDbl O A_nat Q).1 ∧ (impJacDbl O A_nat Q).2 = 9 := by
  rcases hRep with ⟨hX, hY, hZ⟩
  refine ⟨?_, rfl⟩
  unfold Represents impJacDbl jacDbl
  dsimp only
  rw [hX, hY, hZ]
  simp only [O.cdh_spec, imp_add, imp_sub, imp_nsmul, hA]
  norm_cast

/-- Lifted mixed addition with a public affine point `(x2_nat, y2_nat)` using exactly 9 `O.cdh` queries. -/
def impJacAddPub {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (Q : ImpJacPt G) (x2_nat y2_nat : ℕ) : ImpJacPt G × ℕ :=
  let Z1Z1 := O.cdh Q.Z Q.Z
  let U2 := x2_nat • Z1Z1
  let Z1Z1Z1 := O.cdh Q.Z Z1Z1
  let S2 := y2_nat • Z1Z1Z1
  let H := U2 - Q.X
  let R := S2 - Q.Y
  let HH := O.cdh H H
  let HHH := O.cdh H HH
  let V := O.cdh Q.X HH
  let X3 := O.cdh R R - HHH - (2 : ℕ) • V
  let Y3 := O.cdh R (V - X3) - O.cdh Q.Y HHH
  let Z3 := O.cdh Q.Z H
  (⟨X3, Y3, Z3⟩, 9)

theorem impJacAddPub_represents {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (P : JacPt r) (Q : ImpJacPt G) (hRep : Represents O P Q)
    (x2_nat y2_nat : ℕ) :
    Represents O (jacAddPub P (x2_nat : ZMod r) (y2_nat : ZMod r))
      (impJacAddPub O Q x2_nat y2_nat).1
    ∧ (impJacAddPub O Q x2_nat y2_nat).2 = 9 := by
  rcases hRep with ⟨hX, hY, hZ⟩
  refine ⟨?_, rfl⟩
  unfold Represents impJacAddPub jacAddPub
  dsimp only
  rw [hX, hY, hZ]
  simp only [O.cdh_spec, imp_sub, imp_nsmul]
  norm_cast

/-- Convert an implicit Jacobian point to its implicit affine x-coordinate `phi (X / Z^2)`. -/
def impJacToAffX {r : ℕ} {G : Type*} [AddCommGroup G]
    (O : CDHOracle r G) (Q : ImpJacPt G) : G × ℕ :=
  let invZ := impInv O Q.Z
  let invZ2 := O.cdh invZ.1 invZ.1
  let xAff := O.cdh Q.X invZ2
  (xAff, invZ.2 + 2)

theorem impJacToAffX_spec {r : ℕ} [Fact (Nat.Prime r)] (hr : 3 < r)
    {G : Type*} [AddCommGroup G] (O : CDHOracle r G)
    (P : JacPt r) (Q : ImpJacPt G) (hRep : Represents O P Q) (hZ : P.Z ≠ 0) :
    (impJacToAffX O Q).1 = O.phi (jacAffX P) ∧ (impJacToAffX O Q).2 ≤ 2 * Nat.log2 r + 2 := by
  rcases hRep with ⟨hX, _, hZeq⟩
  unfold impJacToAffX jacAffX
  dsimp only
  constructor
  · rw [hX, hZeq, impInv_val hr O P.Z hZ, O.cdh_spec, O.cdh_spec]
    congr 1
    rw [pow_two, mul_inv]
  · have hq := impInv_queries_le O Q.Z
    omega

/-- Secret recovery, conditional on the x-equivalence of the recovered and embedded points (the hypothesis
`hProjEq` is exactly what the Pohlig-Hellman step must deliver; it is not derived here): if `Q_target = phi n`, the embedded Jacobian point `P_emb`
has affine x-coordinate `n + delta`, and the recovered auxiliary multiple `P_rec` is projectively
x-equivalent to `P_emb` (`P_rec.X * P_emb.Z^2 = P_emb.X * P_rec.Z^2`), then
`n_rec = jacAffX P_rec - delta` uniquely recovers `n` and satisfies `phi n_rec = Q_target`. -/
theorem maurer_wolf_secret_recovery {r : ℕ} [Fact (Nat.Prime r)]
    {G : Type*} [AddCommGroup G] (O : CDHOracle r G)
    (n delta : ZMod r) (Q_target : G) (hQ : Q_target = O.phi n)
    (P_emb P_rec : JacPt r) (hZ_emb : P_emb.Z ≠ 0) (hZ_rec : P_rec.Z ≠ 0)
    (hEmb : jacAffX P_emb = n + delta)
    (hProjEq : P_rec.X * P_emb.Z ^ 2 = P_emb.X * P_rec.Z ^ 2) :
    let n_rec := jacAffX P_rec - delta
    n_rec = n ∧ O.phi n_rec = Q_target := by
  have hAffEq : jacAffX P_rec = jacAffX P_emb := by
    unfold jacAffX
    have hZe2 : P_emb.Z ^ 2 ≠ 0 := pow_ne_zero 2 hZ_emb
    have hZr2 : P_rec.Z ^ 2 ≠ 0 := pow_ne_zero 2 hZ_rec
    field_simp [hZe2, hZr2]
    rw [mul_comm (P_rec.Z ^ 2)]
    exact hProjEq
  have hn : jacAffX P_rec - delta = n := by
    rw [hAffEq, hEmb]
    ring
  exact ⟨hn, by rw [hn, hQ]⟩

/-! ## Part 4: Explicit B-Smooth Pohlig-Hellman CDH Query Upper Bounds -/

/-- Exact product of a prime-power factorization list `[(q_1, e_1), ...]`. -/
def factorProd (facs : List (ℕ × ℕ)) : ℕ :=
  (facs.map (fun pe => pe.1 ^ pe.2)).prod

/-- Total prime-power exponent sum `sum e_i`. -/
def totalMultiplicity (facs : List (ℕ × ℕ)) : ℕ :=
  (facs.map Prod.snd).sum

/-- COST MODEL (a definition, not a formalized algorithm). Assumed CDH query cost for one prime-power factor
`q^e || N` of the Pohlig-Hellman step, with constants taken from the companion implementation, using:
- projection into the `q^e`-subgroup via Jacobian double-and-add (`<= 25 * (log2 N + 1)`),
- for each of the `e` base-`q` digits: `ceil(sqrt q) <= Nat.sqrt q + 1` giant steps
  (9 CDH mixed add + 5 CDH batch-inv/x-conversion = 14 CDH/step), 1 batch inversion
  (`<= 2 * log2 r`), and 1 public-point subtraction (9 CDH). -/
def phSubgroupQueries (r N q e : ℕ) : ℕ :=
  25 * (Nat.log2 N + 1) + e * (14 * (Nat.sqrt q + 1) + 2 * Nat.log2 r + 9)

/-- Total Pohlig-Hellman CDH query budget across all prime-power factors of `N`. -/
def totalPHQueries (r N : ℕ) (facs : List (ℕ × ℕ)) : ℕ :=
  (facs.map (fun pe => phSubgroupQueries r N pe.1 pe.2)).sum

private lemma two_pow_totalMultiplicity_le (facs : List (ℕ × ℕ))
    (hge : ∀ pe ∈ facs, 2 ≤ pe.1) :
    2 ^ totalMultiplicity facs ≤ factorProd facs := by
  induction facs with
  | nil =>
    simp [totalMultiplicity, factorProd]
  | cons pe rest ih =>
    simp only [totalMultiplicity, factorProd, List.map_cons, List.sum_cons, List.prod_cons, pow_add]
    have hpe : 2 ≤ pe.1 := hge pe (by simp)
    have hrest : ∀ x ∈ rest, 2 ≤ x.1 := fun x hx => hge x (by simp [hx])
    exact Nat.mul_le_mul (Nat.pow_le_pow_left hpe pe.2) (ih hrest)

/-- Total prime-power multiplicity is bounded by `Nat.log2 N`. -/
theorem totalMultiplicity_le_log2 (facs : List (ℕ × ℕ))
    (hge : ∀ pe ∈ facs, 2 ≤ pe.1) :
    totalMultiplicity facs ≤ Nat.log2 (factorProd facs) := by
  have hpow := two_pow_totalMultiplicity_le facs hge
  have hpos : 0 < factorProd facs := lt_of_lt_of_le (Nat.two_pow_pos _) hpow
  rw [Nat.log2_eq_log_two]
  exact Nat.le_log_of_pow_le (by decide) hpow

/-- Number of distinct prime-power factors (each with `e >= 1`) is bounded by `totalMultiplicity`. -/
theorem length_le_totalMultiplicity (facs : List (ℕ × ℕ))
    (he : ∀ pe ∈ facs, 1 ≤ pe.2) :
    facs.length ≤ totalMultiplicity facs := by
  induction facs with
  | nil =>
    simp [totalMultiplicity]
  | cons pe rest ih =>
    simp only [List.length_cons, totalMultiplicity, List.map_cons, List.sum_cons]
    have h1 : 1 ≤ pe.2 := he pe (by simp)
    have h2 := ih (fun x hx => he x (by simp [hx]))
    unfold totalMultiplicity at h2
    omega

/-- Explicit CDH query upper bound for a `B`-smooth factorization in terms of `facs.length`,
`totalMultiplicity facs`, `Nat.log2 N`, `Nat.log2 r`, and `Nat.sqrt B`. -/
theorem totalPHQueries_le_of_smooth (r N B : ℕ) (facs : List (ℕ × ℕ))
    (hB : ∀ pe ∈ facs, pe.1 ≤ B) :
    totalPHQueries r N facs ≤
      facs.length * (25 * (Nat.log2 N + 1)) +
      totalMultiplicity facs * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) := by
  induction facs with
  | nil =>
    simp [totalPHQueries, totalMultiplicity]
  | cons pe rest ih =>
    simp only [totalPHQueries, totalMultiplicity, List.map_cons, List.sum_cons, List.length_cons]
    have hpe : pe.1 ≤ B := hB pe (by simp)
    have hsqrt : Nat.sqrt pe.1 ≤ Nat.sqrt B := Nat.sqrt_le_sqrt hpe
    have hrest := ih (fun x hx => hB x (by simp [hx]))
    have hstep : phSubgroupQueries r N pe.1 pe.2 ≤
        25 * (Nat.log2 N + 1) + pe.2 * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) := by
      unfold phSubgroupQueries
      have hmul : pe.2 * (14 * (Nat.sqrt pe.1 + 1) + 2 * Nat.log2 r + 9) ≤
          pe.2 * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) :=
        Nat.mul_le_mul_left pe.2 (by omega)
      omega
    calc phSubgroupQueries r N pe.1 pe.2 + totalPHQueries r N rest
        ≤ (25 * (Nat.log2 N + 1) + pe.2 * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9)) +
          (rest.length * (25 * (Nat.log2 N + 1)) +
           totalMultiplicity rest * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9)) :=
          Nat.add_le_add hstep hrest
      _ = (rest.length + 1) * (25 * (Nat.log2 N + 1)) +
          (pe.2 + totalMultiplicity rest) * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) := by
          ring

/-- Headline bound on the COST MODEL `totalPHQueries` (bookkeeping of the sum of the modelled costs, not a
bound for a formalized algorithm), for any `B`-smooth auxiliary order `N = factorProd facs`:
`totalPHQueries r N facs ≤ Nat.log2 N * (25 * (Nat.log2 N + 1) + 14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9)`. -/
theorem totalPHQueries_headline_bound (r B : ℕ) (facs : List (ℕ × ℕ))
    (hge : ∀ pe ∈ facs, 2 ≤ pe.1)
    (he : ∀ pe ∈ facs, 1 ≤ pe.2)
    (hB : ∀ pe ∈ facs, pe.1 ≤ B) :
    let N := factorProd facs
    totalPHQueries r N facs ≤
      Nat.log2 N * (25 * (Nat.log2 N + 1) + 14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) := by
  intro N
  have h1 := totalPHQueries_le_of_smooth r N B facs hB
  have hm : totalMultiplicity facs ≤ Nat.log2 N := totalMultiplicity_le_log2 facs hge
  have hl : facs.length ≤ Nat.log2 N := le_trans (length_le_totalMultiplicity facs he) hm
  calc totalPHQueries r N facs
      ≤ facs.length * (25 * (Nat.log2 N + 1)) +
        totalMultiplicity facs * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) := h1
    _ ≤ Nat.log2 N * (25 * (Nat.log2 N + 1)) +
        Nat.log2 N * (14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) :=
        Nat.add_le_add (Nat.mul_le_mul_right _ hl) (Nat.mul_le_mul_right _ hm)
    _ = Nat.log2 N * (25 * (Nat.log2 N + 1) + 14 * (Nat.sqrt B + 1) + 2 * Nat.log2 r + 9) := by
        ring

/-! ## Part 5: Concrete Kernel-Checked Small Prime Instances -/

/-- Canonical self-oracle on `ZMod r` (`phi = id`, `cdh = mul`) for kernel-checked concrete tests. -/
def stdOracle (r : ℕ) : CDHOracle r (ZMod r) where
  phi := AddMonoidHom.id (ZMod r)
  phi_inj := Function.injective_id
  cdh := (· * ·)
  cdh_spec := fun _ _ => rfl

private instance instFactPrime7 : Fact (Nat.Prime 7) := ⟨by decide⟩
private instance instFactPrime11 : Fact (Nat.Prime 11) := ⟨by decide⟩
private instance instFactPrime13 : Fact (Nat.Prime 13) := ⟨by decide⟩

/-- Concrete Instance 1: `r = 7`, `E_aux : y^2 = x^3 + 3 x + 1` over `ZMod 7`,
point `(0, 1, 1)`, smooth order `N = 12 = 2^2 * 3` (`B = 3`). -/
def curve7 : AuxCurve 7 where
  A := 3
  B := 1
  nonsingular := by decide

theorem instance_r7_checks :
    (impInv (stdOracle 7) (3 : ZMod 7)).1 = (5 : ZMod 7)
    ∧ (impInv (stdOracle 7) (3 : ZMod 7)).2 ≤ 2 * Nat.log2 7
    ∧ (impLegendre (stdOracle 7) (2 : ZMod 7)).1 = (1 : ZMod 7)
    ∧ OnJacCurve curve7 (jacDbl curve7 ⟨0, 1, 1⟩)
    ∧ factorProd [(2, 2), (3, 1)] = 12
    ∧ totalPHQueries 7 12 [(2, 2), (3, 1)] ≤
        Nat.log2 12 * (25 * (Nat.log2 12 + 1) + 14 * (Nat.sqrt 3 + 1) + 2 * Nat.log2 7 + 9) := by
  refine ⟨?_, impInv_queries_le _ _, ?_, ?_, by decide, ?_⟩
  · change (impInv (stdOracle 7) ((stdOracle 7).phi 3)).1 = (stdOracle 7).phi 5
    rw [impInv_val (by decide) (stdOracle 7) 3 (by decide)]
    exact congrArg (stdOracle 7).phi (inv_eq_of_mul_eq_one_right (by decide))
  · change (impLegendre (stdOracle 7) ((stdOracle 7).phi 2)).1 = (stdOracle 7).phi 1
    rw [impLegendre_val]
    decide
  · exact jacDbl_onCurve curve7 ⟨0, 1, 1⟩ (by unfold OnJacCurve curve7; decide)
  · exact totalPHQueries_headline_bound 7 3 [(2, 2), (3, 1)]
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)

/-- Concrete Instance 2: `r = 11`, `E_aux : y^2 = x^3 + 1` over `ZMod 11`,
point `(0, 1, 1)`, smooth order `N = 12 = 2^2 * 3` (`B = 3`). -/
def curve11 : AuxCurve 11 where
  A := 0
  B := 1
  nonsingular := by decide

theorem instance_r11_checks :
    (impInv (stdOracle 11) (4 : ZMod 11)).1 = (3 : ZMod 11)
    ∧ (impInv (stdOracle 11) (4 : ZMod 11)).2 ≤ 2 * Nat.log2 11
    ∧ (impLegendre (stdOracle 11) (3 : ZMod 11)).1 = (1 : ZMod 11)
    ∧ OnJacCurve curve11 (jacDbl curve11 ⟨0, 1, 1⟩)
    ∧ factorProd [(2, 2), (3, 1)] = 12
    ∧ totalPHQueries 11 12 [(2, 2), (3, 1)] ≤
        Nat.log2 12 * (25 * (Nat.log2 12 + 1) + 14 * (Nat.sqrt 3 + 1) + 2 * Nat.log2 11 + 9) := by
  refine ⟨?_, impInv_queries_le _ _, ?_, ?_, by decide, ?_⟩
  · change (impInv (stdOracle 11) ((stdOracle 11).phi 4)).1 = (stdOracle 11).phi 3
    rw [impInv_val (by decide) (stdOracle 11) 4 (by decide)]
    exact congrArg (stdOracle 11).phi (inv_eq_of_mul_eq_one_right (by decide))
  · change (impLegendre (stdOracle 11) ((stdOracle 11).phi 3)).1 = (stdOracle 11).phi 1
    rw [impLegendre_val]
    decide
  · exact jacDbl_onCurve curve11 ⟨0, 1, 1⟩ (by unfold OnJacCurve curve11; decide)
  · exact totalPHQueries_headline_bound 11 3 [(2, 2), (3, 1)]
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)

/-- Concrete Instance 3: `r = 13`, `E_aux : y^2 = x^3 + x + 1` over `ZMod 13`,
point `(0, 1, 1)`, smooth order `N = 18 = 2 * 3^2` (`B = 3`). -/
def curve13 : AuxCurve 13 where
  A := 1
  B := 1
  nonsingular := by decide

theorem instance_r13_checks :
    (impInv (stdOracle 13) (5 : ZMod 13)).1 = (8 : ZMod 13)
    ∧ (impInv (stdOracle 13) (5 : ZMod 13)).2 ≤ 2 * Nat.log2 13
    ∧ (impLegendre (stdOracle 13) (4 : ZMod 13)).1 = (1 : ZMod 13)
    ∧ OnJacCurve curve13 (jacDbl curve13 ⟨0, 1, 1⟩)
    ∧ factorProd [(2, 1), (3, 2)] = 18
    ∧ totalPHQueries 13 18 [(2, 1), (3, 2)] ≤
        Nat.log2 18 * (25 * (Nat.log2 18 + 1) + 14 * (Nat.sqrt 3 + 1) + 2 * Nat.log2 13 + 9) := by
  refine ⟨?_, impInv_queries_le _ _, ?_, ?_, by decide, ?_⟩
  · change (impInv (stdOracle 13) ((stdOracle 13).phi 5)).1 = (stdOracle 13).phi 8
    rw [impInv_val (by decide) (stdOracle 13) 5 (by decide)]
    exact congrArg (stdOracle 13).phi (inv_eq_of_mul_eq_one_right (by decide))
  · change (impLegendre (stdOracle 13) ((stdOracle 13).phi 4)).1 = (stdOracle 13).phi 1
    rw [impLegendre_val]
    decide
  · exact jacDbl_onCurve curve13 ⟨0, 1, 1⟩ (by unfold OnJacCurve curve13; decide)
  · exact totalPHQueries_headline_bound 13 3 [(2, 1), (3, 2)]
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)
      (by intro pe hpe; simp at hpe; rcases hpe with rfl | rfl <;> decide)

/-- Point counts of the three auxiliary curves (affine solutions plus the point at infinity), kernel-checked. -/
theorem curve7_order :
    (Finset.univ.filter (fun p : ZMod 7 × ZMod 7 => p.2 ^ 2 = p.1 ^ 3 + 3 * p.1 + 1)).card + 1 = 12 := by
  decide

theorem curve11_order :
    (Finset.univ.filter (fun p : ZMod 11 × ZMod 11 => p.2 ^ 2 = p.1 ^ 3 + 0 * p.1 + 1)).card + 1 = 12 := by
  decide

theorem curve13_order :
    (Finset.univ.filter (fun p : ZMod 13 × ZMod 13 => p.2 ^ 2 = p.1 ^ 3 + 1 * p.1 + 1)).card + 1 = 18 := by
  decide

end MaurerWolf
