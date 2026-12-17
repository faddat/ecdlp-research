import Mathlib

/-!
# Multi-target generic preprocessing: finite facts (NON-ADAPTIVE query model only)

Scope, stated up front: every theorem below concerns a strictly NON-ADAPTIVE online query
model — the batch of queries is fixed in advance from public parameters and, in the
advice-assisted part, from a precomputed advice string that is itself independent of the
secret(s); "exposure" is read off the fixed query values alone. We do **not** prove anything
about fully adaptive decision-tree algorithms (where a query may depend on the outcome of
earlier queries against the same secret): that is the setting the external
Corrigan-Gibbs-Kogan (EUROCRYPT 2018, "CDGS") presampling theorem is proved for, and it is used
in REPORT.md only as a cited, unproved external input connecting advice bits `S` to the scalar
`a` below — never re-derived or axiomatised here.

Both theorems in this file are UNCONDITIONAL: pure finite combinatorics / real-number algebra,
no external input, no `sorry`, no extra axioms. The step from these finite facts to the
probability/expectation statements used in REPORT.md (Pr[uniform secret ∈ a finite set S] =
S.card / r, then linearity of expectation over M independent secrets) is standard elementary
finite-probability reasoning; it is deliberately NOT re-formalized here (kept to pure counting,
as T-0913/S-01275 did for the single-target case this generalizes), and REPORT.md states that
explicitly rather than implying it is machine-checked.
-/

namespace MultiTargetPreproc

/-- UNCONDITIONAL. Shared-reference ("tame/wild") exposure set, built explicitly (not assumed):
from a finite set of `tame` public candidates and a finite set of `wild` public candidates for
one target, the set of residues the pair of batches could jointly "expose" as a secret is the
image of `tame ×ˢ wild` under subtraction, together with the wild set itself (covering a direct
hit). Its cardinality is at most `tame.card * wild.card + wild.card` — a direct, mechanical
consequence of `card_image_le`, `card_product` and `card_union_le`, with no extra hypothesis. -/
theorem tame_wild_exposure_card_le {r : ℕ} (tame wild : Finset (ZMod r)) :
    ((tame ×ˢ wild).image (fun p => p.1 - p.2) ∪ wild).card
      ≤ tame.card * wild.card + wild.card := by
  have h1 : ((tame ×ˢ wild).image (fun p => p.1 - p.2) ∪ wild).card
      ≤ ((tame ×ˢ wild).image (fun p => p.1 - p.2)).card + wild.card :=
    Finset.card_union_le _ _
  have h2 : ((tame ×ˢ wild).image (fun p => p.1 - p.2)).card ≤ (tame ×ˢ wild).card :=
    Finset.card_image_le
  have h3 : (tame ×ˢ wild).card = tame.card * wild.card := Finset.card_product _ _
  omega

/-- UNCONDITIONAL. AM-GM for a fixed total query budget `T = D + (T - D)` split into a shared
tame budget `D` and a wild budget `T - D`: the cross-product `D * (T - D)`, which bounds the
single-target exposure count by `tame_wild_exposure_card_le`, never exceeds `T^2 / 4`, with
equality exactly at the even split `D = T / 2`. This is the finite fact behind
"`T = Theta(sqrt(r))` is both necessary and (via the matching construction) sufficient to expose
one target with the tame/wild budget split", and behind the `D=T/2` optimal build/probe ratio
measured for shared-table rho on this board (S-01083, S-01077, T-0949). -/
theorem tame_wild_product_le (D T : ℕ) (hD : D ≤ T) :
    (D : ℝ) * ((T : ℝ) - D) ≤ (T : ℝ) ^ 2 / 4 := by
  have hD' : (D : ℝ) ≤ (T : ℝ) := by exact_mod_cast hD
  nlinarith [sq_nonneg ((T : ℝ) - 2 * D)]

/-- UNCONDITIONAL. The pointwise "concentration beats averaging" inequality behind the
advice-assisted per-target allocation model: if a target's exposure probability under its own
online budget `x` queries is modelled as `min 1 (a * x^2)` (quadratic while sub-1, capped at 1
once certain — `a` packages the advice/table-size contribution, instantiated as `a ~ S / r` via
the cited CDGS presampling substitution in REPORT.md, not re-derived here), then for all
`a, x ≥ 0`:  `min 1 (a*x^2) ≤ sqrt a * x`. Summed over `M` targets with budgets `T j` summing to
`T`, this gives `sum_j min 1 (a * (T j)^2) ≤ sqrt a * T` (`concentration_sum_le` below) for
*any* allocation, with equality approached only by concentrating budget into `sqrt(1/a)`-sized
chunks (solving `m* = min(M, T * sqrt a)` targets with certainty) rather than splitting evenly
(which gives the strictly smaller `a * T^2 / M` for the even split, worse whenever
`T < M / sqrt a`). -/
theorem concentration_pointwise (a x : ℝ) (ha : 0 ≤ a) (hx : 0 ≤ x) :
    min 1 (a * x ^ 2) ≤ Real.sqrt a * x := by
  have hax2 : 0 ≤ a * x ^ 2 := by positivity
  have hsqrt_nonneg : 0 ≤ Real.sqrt a * x := by positivity
  have hsq : (Real.sqrt a * x) ^ 2 = a * x ^ 2 := by
    rw [mul_pow, Real.sq_sqrt ha]
  rcases le_total (a * x ^ 2) 1 with hcase | hcase
  · rcases le_total (Real.sqrt a * x) 1 with hle | hge
    · calc min 1 (a * x ^ 2) ≤ a * x ^ 2 := min_le_right _ _
        _ = (Real.sqrt a * x) ^ 2 := hsq.symm
        _ ≤ (Real.sqrt a * x) * 1 := by nlinarith
        _ = Real.sqrt a * x := by ring
    · calc min 1 (a * x ^ 2) ≤ 1 := min_le_left _ _
        _ ≤ Real.sqrt a * x := hge
  · have h1 : (1 : ℝ) ≤ (Real.sqrt a * x) ^ 2 := by rw [hsq]; linarith
    have h2 : (1 : ℝ) ≤ Real.sqrt a * x := by nlinarith [sq_nonneg (Real.sqrt a * x - 1)]
    calc min 1 (a * x ^ 2) ≤ 1 := min_le_left _ _
      _ ≤ Real.sqrt a * x := h2

/-- UNCONDITIONAL. Sum form of `concentration_pointwise` over `M` targets with any allocation
`T : Fin M → ℝ` of nonnegative per-target budgets summing to the total `Tt`. -/
theorem concentration_sum_le {M : ℕ} (a : ℝ) (ha : 0 ≤ a) (T : Fin M → ℝ)
    (hT : ∀ j, 0 ≤ T j) (Tt : ℝ) (hsum : Finset.univ.sum T = Tt) :
    Finset.univ.sum (fun j => min 1 (a * (T j) ^ 2)) ≤ Real.sqrt a * Tt := by
  calc Finset.univ.sum (fun j => min 1 (a * (T j) ^ 2))
      ≤ Finset.univ.sum (fun j => Real.sqrt a * T j) :=
        Finset.sum_le_sum (fun j _ => concentration_pointwise a (T j) ha (hT j))
    _ = Real.sqrt a * Finset.univ.sum T := by rw [Finset.mul_sum]
    _ = Real.sqrt a * Tt := by rw [hsum]

end MultiTargetPreproc
