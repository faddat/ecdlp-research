import Mathlib

/-!
# R1.3 (T-0853): Smart Anomalous DLP Extraction and Non-Anomalous `gcd(r, p) = 1` Bijective Mask Obstruction

Formalizes in zero-sorry Lean 4 + Mathlib (standard axioms only):
1. A clean `ReductionSystem p G E` packaging a reduction homomorphism `red : G →+ E`
   with an explicit kernel isomorphism `psi : red.ker ≃+ ZMod p`, proving `p`-torsion
   annihilation on `red.ker` directly from `psi`.
2. Smart/Semaev/Satoh-Araki anomalous extraction:
   - `smart_discrepancy_annihilation`: `red Q = k • red P → p • Q = k • (p • P)`.
   - `smart_anomalous_extraction`: when `p • P ∈ red.ker` and `psi(p • P) ≠ 0`,
     `psi(p • Q) * (psi(p • P))⁻¹ = (k : ZMod p)`.
   - `smart_canonical_lift_degeneracy`: when `psi(p • P) = 0`, `p • Q = 0` for all `k`.
   - Concrete non-vacuous instantiation on `ZMod (p ^ 2) →+ ZMod p`.
3. Non-anomalous `gcd(r, p) = 1` obstructions:
   - `non_anomalous_p_mul_outside_ker`: if `P_bar = red P` has order `r` (`r • P_bar = 0`,
     `∀ m, 0 < m → m < r → m • P_bar ≠ 0` or `addOrderOf P_bar = r`) and `Nat.Coprime r p`,
     then `p • P ∉ red.ker`.
   - `non_anomalous_r_mul_identity`: multiplying `Q = k • P + K` (`K ∈ red.ker`) by `r`
     exposes the unkilled discrepancy term `(r : ZMod p) * psi K`.
   - `non_anomalous_mask_bijective` & `non_anomalous_perfect_blinding`: for `Nat.Coprime r p`,
     the mask `u ↦ (r : ZMod p) * u` is bijective on `ZMod p`, so every output `y : ZMod p`
     is realized uniquely for every scalar `k : ℕ`.
4. Exact discharge of Reduction R1 hypothesis `H3` (`SmartExtractionAndNonAnomalousBarrier`).
-/

namespace T0853SmartExtraction

/-- A reduction system `red : G →+ E` with formal-group kernel isomorphic to `ZMod p`. -/
structure ReductionSystem (p : ℕ) [Fact p.Prime] (G E : Type*) [AddCommGroup G] [AddCommGroup E] where
  red : G →+ E
  psi : red.ker ≃+ ZMod p

section CoreTheorems

variable {p : ℕ} [hp : Fact p.Prime]
variable {G E : Type*} [AddCommGroup G] [AddCommGroup E]

/-- Every element of `red.ker` is `p`-torsion, derived unconditionally from `psi : red.ker ≃+ ZMod p`. -/
theorem ker_p_torsion (S : ReductionSystem p G E) (K : S.red.ker) : p • K = 0 := by
  apply S.psi.injective
  rw [map_nsmul, map_zero, nsmul_eq_mul, ZMod.natCast_self, zero_mul]

/-- Underlying group element version of `p`-torsion annihilation on `red.ker`. -/
theorem ker_p_torsion_val (S : ReductionSystem p G E) {K : G} (hK : K ∈ S.red.ker) :
    p • K = 0 := by
  have h := congrArg Subtype.val (ker_p_torsion S ⟨K, hK⟩)
  simpa using h

/-- Exact discrepancy annihilation: if `red Q = k • red P`, then `p • Q = k • (p • P)`. -/
theorem smart_discrepancy_annihilation (S : ReductionSystem p G E)
    (P Q : G) (k : ℕ) (hrel : S.red Q = k • S.red P) :
    p • Q = k • (p • P) := by
  have hdiff : Q - k • P ∈ S.red.ker := by
    rw [AddMonoidHom.mem_ker, map_sub, map_nsmul, hrel, sub_self]
  have hann : p • (Q - k • P) = 0 := ker_p_torsion_val S hdiff
  rw [smul_sub, sub_eq_zero] at hann
  rw [hann, smul_comm]

/-- Smart anomalous DLP extraction: when `p • P ∈ red.ker` and `psi(p • P) ≠ 0`,
    `psi(p • Q) * (psi(p • P))⁻¹ = (k : ZMod p)`. -/
theorem smart_anomalous_extraction (S : ReductionSystem p G E)
    (P Q : G) (k : ℕ)
    (hrel : S.red Q = k • S.red P)
    (hpP : p • P ∈ S.red.ker)
    (hpQ : p • Q ∈ S.red.ker)
    (hnondeg : S.psi ⟨p • P, hpP⟩ ≠ 0) :
    S.psi ⟨p • Q, hpQ⟩ * (S.psi ⟨p • P, hpP⟩)⁻¹ = (k : ZMod p) := by
  have heq : (⟨p • Q, hpQ⟩ : S.red.ker) = k • ⟨p • P, hpP⟩ := by
    apply Subtype.ext
    exact smart_discrepancy_annihilation S P Q k hrel
  rw [heq, map_nsmul, nsmul_eq_mul, mul_assoc, mul_inv_cancel₀ hnondeg, mul_one]

/-- Canonical-lift degeneracy: if `psi(p • P) = 0`, then `p • Q = 0` (and `psi(p • Q) = 0`)
    for every `k : ℕ`, so the lift yields zero information about `k`. -/
theorem smart_canonical_lift_degeneracy (S : ReductionSystem p G E)
    (P Q : G) (k : ℕ)
    (hrel : S.red Q = k • S.red P)
    (hpP : p • P ∈ S.red.ker)
    (hpQ : p • Q ∈ S.red.ker)
    (hcanon : S.psi ⟨p • P, hpP⟩ = 0) :
    S.psi ⟨p • Q, hpQ⟩ = 0 ∧ p • Q = 0 := by
  have hpP_zero : (⟨p • P, hpP⟩ : S.red.ker) = 0 :=
    S.psi.injective (by rw [hcanon, map_zero])
  have hpP_val : p • P = 0 := congrArg Subtype.val hpP_zero
  have hpQ_val : p • Q = 0 := by
    rw [smart_discrepancy_annihilation S P Q k hrel, hpP_val, smul_zero]
  have hpQ_zero : (⟨p • Q, hpQ⟩ : S.red.ker) = 0 := Subtype.ext hpQ_val
  exact ⟨by rw [hpQ_zero, map_zero], hpQ_val⟩

/-- Non-anomalous obstruction (a): if `red P` has exact additive order `r > 1` coprime to `p`,
    then `p • P` stays strictly outside `red.ker`. -/
theorem non_anomalous_p_mul_outside_ker (S : ReductionSystem p G E)
    (P : G) (r : ℕ) (hr_gt : 1 < r)
    (hord : addOrderOf (S.red P) = r)
    (hcop : Nat.Coprime r p) :
    p • P ∉ S.red.ker := by
  intro hmem
  rw [AddMonoidHom.mem_ker, map_nsmul] at hmem
  have hdvd : r ∣ p := by
    rw [← hord]
    exact addOrderOf_dvd_of_nsmul_eq_zero hmem
  have hr_dvd_one : r ∣ 1 := by
    have : r ∣ Nat.gcd r p := Nat.dvd_gcd (dvd_refl r) hdvd
    rwa [hcop.gcd_eq_one] at this
  have hr_le : r ≤ 1 := Nat.le_of_dvd Nat.one_pos hr_dvd_one
  omega

/-- Non-anomalous identity: when `r • P ∈ red.ker` and `Q = k • P + K` (`K ∈ red.ker`),
    multiplying by `r` exposes the unkilled discrepancy term `(r : ZMod p) * psi K`. -/
theorem non_anomalous_r_mul_identity (S : ReductionSystem p G E)
    (P Q : G) (k r : ℕ) (K : S.red.ker)
    (hQ : Q = k • P + K.val)
    (hrP : r • P ∈ S.red.ker)
    (hrQ : r • Q ∈ S.red.ker) :
    S.psi ⟨r • Q, hrQ⟩ = (k : ZMod p) * S.psi ⟨r • P, hrP⟩ + (r : ZMod p) * S.psi K := by
  have heq : (⟨r • Q, hrQ⟩ : S.red.ker) = k • ⟨r • P, hrP⟩ + r • K := by
    apply Subtype.ext
    show r • Q = k • (r • P) + r • K.val
    rw [hQ, smul_add, smul_comm]
  rw [heq, map_add, map_nsmul, map_nsmul, nsmul_eq_mul, nsmul_eq_mul]

/-- Non-anomalous obstruction (b): when `Nat.Coprime r p`, the discrepancy mask
    `u ↦ (r : ZMod p) * u` is bijective on `ZMod p`. -/
theorem non_anomalous_mask_bijective (p r : ℕ) [hp : Fact p.Prime] (hcop : Nat.Coprime r p) :
    Function.Bijective (fun u : ZMod p => (r : ZMod p) * u) := by
  have hr_ne : (r : ZMod p) ≠ 0 := by
    intro h0
    have hdvd : p ∣ r := (ZMod.natCast_eq_zero_iff r p).1 h0
    have hp_dvd_one : p ∣ 1 := by
      have : p ∣ Nat.gcd r p := Nat.dvd_gcd hdvd (dvd_refl p)
      rwa [hcop.gcd_eq_one] at this
    exact hp.out.not_dvd_one hp_dvd_one
  constructor
  · intro u v huv
    exact mul_left_cancel₀ hr_ne huv
  · intro y
    refine ⟨(r : ZMod p)⁻¹ * y, ?_⟩
    dsimp only
    rw [← mul_assoc, mul_inv_cancel₀ hr_ne, one_mul]

/-- Perfect blinding corollary: for any `k : ℕ`, any base value `uP : ZMod p`, and any observed
    target value `y : ZMod p`, there is a unique kernel discrepancy `uK : ZMod p` such that
    `(k : ZMod p) * uP + (r : ZMod p) * uK = y`. -/
theorem non_anomalous_perfect_blinding (p r : ℕ) [Fact p.Prime] (hcop : Nat.Coprime r p)
    (k : ℕ) (uP y : ZMod p) :
    ∃! uK : ZMod p, (k : ZMod p) * uP + (r : ZMod p) * uK = y := by
  have hbij := non_anomalous_mask_bijective p r hcop
  obtain ⟨uK, huK⟩ := hbij.2 (y - (k : ZMod p) * uP)
  dsimp only at huK
  refine ⟨uK, ?_, ?_⟩
  · linear_combination huK
  · intro u' hu'
    apply hbij.1
    dsimp only
    linear_combination hu' - huK

end CoreTheorems

section ConcreteInstantiation

/-- Canonical reduction `ZMod (p ^ 2) →+ ZMod p` realizing a concrete non-vacuous
    `ReductionSystem` with kernel isomorphic to `ZMod p`. -/
def zmodRed (p : ℕ) : ZMod (p ^ 2) →+ ZMod p :=
  (ZMod.castHom (dvd_pow_self p (by decide : 2 ≠ 0)) (ZMod p)).toAddMonoidHom

/-- Concrete embedding `u ↦ (u.val * p : ZMod (p^2))` into `ker(zmodRed p)`. -/
def zmodKerEmbed (p : ℕ) (u : ZMod p) : (zmodRed p).ker :=
  ⟨(((u.val : ℕ) * p : ℕ) : ZMod (p ^ 2)), by
    rw [AddMonoidHom.mem_ker]
    change (ZMod.castHom (dvd_pow_self p (by decide : 2 ≠ 0)) (ZMod p))
      (((u.val * p : ℕ) : ZMod (p ^ 2))) = 0
    rw [map_natCast, Nat.cast_mul, ZMod.natCast_self, mul_zero]⟩

/-- Concrete coordinate extraction `x ↦ (x.val / p : ZMod p)` from `ker(zmodRed p)`. -/
def zmodKerExtract (p : ℕ) (x : (zmodRed p).ker) : ZMod p :=
  ((x.val.val / p : ℕ) : ZMod p)

theorem zmodKer_left_inv (p : ℕ) [hp : Fact p.Prime] (x : (zmodRed p).ker) :
    zmodKerEmbed p (zmodKerExtract p x) = x := by
  have hp_pos : 0 < p := hp.out.pos
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  haveI : NeZero (p ^ 2) := ⟨pow_ne_zero 2 hp.out.ne_zero⟩
  have hx_lt : x.val.val < p ^ 2 := ZMod.val_lt x.val
  have hdiv_lt : x.val.val / p < p := by
    rw [Nat.div_lt_iff_lt_mul hp_pos, ← sq]
    exact hx_lt
  have hp_dvd : p ∣ x.val.val := by
    have h0 : ((x.val.val : ℕ) : ZMod p) = 0 := by
      have hm := x.property
      rw [AddMonoidHom.mem_ker] at hm
      have hcast : zmodRed p x.val = ((x.val.val : ℕ) : ZMod p) := by
        change ZMod.castHom (dvd_pow_self p (by decide : 2 ≠ 0)) (ZMod p) x.val = _
        have hnv : ((x.val.val : ℕ) : ZMod (p ^ 2)) = x.val := ZMod.natCast_zmod_val x.val
        conv_lhs => rw [← hnv]
        exact map_natCast _ _
      rwa [← hcast]
    exact (ZMod.natCast_eq_zero_iff _ _).1 h0
  apply Subtype.ext
  change ((((zmodKerExtract p x).val : ℕ) * p : ℕ) : ZMod (p ^ 2)) = x.val
  have hval : (zmodKerExtract p x).val = x.val.val / p := by
    unfold zmodKerExtract
    rw [ZMod.val_natCast, Nat.mod_eq_of_lt hdiv_lt]
  rw [hval, Nat.div_mul_cancel hp_dvd, ZMod.natCast_zmod_val]

theorem zmodKer_right_inv (p : ℕ) [hp : Fact p.Prime] (u : ZMod p) :
    zmodKerExtract p (zmodKerEmbed p u) = u := by
  have hp_pos : 0 < p := hp.out.pos
  haveI : NeZero (p ^ 2) := ⟨pow_ne_zero 2 hp.out.ne_zero⟩
  have hlt : u.val * p < p ^ 2 := by
    rw [sq]
    exact Nat.mul_lt_mul_of_pos_right (ZMod.val_lt u) hp_pos
  unfold zmodKerExtract zmodKerEmbed
  dsimp only
  rw [ZMod.val_natCast, Nat.mod_eq_of_lt hlt, Nat.mul_div_cancel _ hp_pos, ZMod.natCast_zmod_val]

/-- Concrete `ReductionSystem` instance for `ZMod (p ^ 2) →+ ZMod p`. -/
def zmodReductionSystem (p : ℕ) [hp : Fact p.Prime] :
    ReductionSystem p (ZMod (p ^ 2)) (ZMod p) where
  red := zmodRed p
  psi :=
    { toFun := zmodKerExtract p
      invFun := zmodKerEmbed p
      left_inv := zmodKer_left_inv p
      right_inv := zmodKer_right_inv p
      map_add' := by
        intro x y
        have hp_pos : 0 < p := hp.out.pos
        have hx : zmodKerEmbed p (zmodKerExtract p x) = x := zmodKer_left_inv p x
        have hy : zmodKerEmbed p (zmodKerExtract p y) = y := zmodKer_left_inv p y
        set u := zmodKerExtract p x
        set v := zmodKerExtract p y
        have hsum : x + y = zmodKerEmbed p (u + v) := by
          rw [← hx, ← hy]
          apply Subtype.ext
          change (((u.val * p : ℕ) : ZMod (p ^ 2)) + ((v.val * p : ℕ) : ZMod (p ^ 2)))
            = ((((u + v).val * p : ℕ) : ZMod (p ^ 2)))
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
        rw [hsum, zmodKer_right_inv] }

/-- Concrete Smart anomalous extraction on `ZMod (p ^ 2) →+ ZMod p`. -/
theorem concrete_zmod_smart_extraction (p : ℕ) [Fact p.Prime]
    (P Q : ZMod (p ^ 2)) (k : ℕ)
    (hrel : (zmodReductionSystem p).red Q = k • (zmodReductionSystem p).red P)
    (hpP : p • P ∈ (zmodReductionSystem p).red.ker)
    (hpQ : p • Q ∈ (zmodReductionSystem p).red.ker)
    (hnondeg : (zmodReductionSystem p).psi ⟨p • P, hpP⟩ ≠ 0) :
    (zmodReductionSystem p).psi ⟨p • Q, hpQ⟩ * ((zmodReductionSystem p).psi ⟨p • P, hpP⟩)⁻¹ = (k : ZMod p) :=
  smart_anomalous_extraction (zmodReductionSystem p) P Q k hrel hpP hpQ hnondeg

end ConcreteInstantiation

/-- Exact fulfillment of Reduction R1 hypothesis `H3` (`SmartExtractionAndNonAnomalousBarrier`). -/
theorem smartExtractionAndNonAnomalousBarrier_H3 :
    (∀ (p : ℕ), Fact p.Prime →
      ∀ (k uP uQ : ZMod p), uP ≠ 0 → uQ = k * uP → uQ * uP⁻¹ = k) ∧
    (∀ (p r : ℕ), Fact p.Prime → Nat.Coprime r p →
      Function.Bijective (fun u : ZMod p => (r : ZMod p) * u)) := by
  refine ⟨?_, fun p r hp hcop => @non_anomalous_mask_bijective p r hp hcop⟩
  intro p hp k uP uQ huP hq
  rw [hq, mul_assoc, mul_inv_cancel₀ huP, mul_one]

end T0853SmartExtraction
