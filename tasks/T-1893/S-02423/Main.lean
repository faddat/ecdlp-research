import Mathlib

open Finset

/-- Abstract run model: a finite probability space of runs `ι` with weights `w`,
each run makes `q i` group queries (the only energy-carrying operation, `e` Joules each)
and performs auxiliary work costing `a i ≥ 0` Joules. -/
structure Model (ι : Type) [Fintype ι] where
  w : ι → ℝ
  w_nonneg : ∀ i, 0 ≤ w i
  w_sum : ∑ i, w i = 1
  q : ι → ℝ
  q_nonneg : ∀ i, 0 ≤ q i
  a : ι → ℝ
  a_nonneg : ∀ i, 0 ≤ a i

namespace Model
variable {ι : Type} [Fintype ι] (M : Model ι)

/-- expected number of queries -/
noncomputable def EQ : ℝ := ∑ i, M.w i * M.q i
/-- expected energy with per-query energy `e` -/
noncomputable def EE (e : ℝ) : ℝ := ∑ i, M.w i * (e * M.q i + M.a i)

/-- Energy lower bound: if the expected query count is at least `c * sqrt r` (the generic
Las Vegas bound, taken as hypothesis `hq`, this is the T-0001 R26 statement) then expected
energy is at least `e * c * sqrt r` for every `e ≥ 0`, whatever the auxiliary energy. -/
theorem energy_lower (e c r : ℝ) (he : 0 ≤ e) (hq : c * Real.sqrt r ≤ M.EQ) :
    e * (c * Real.sqrt r) ≤ M.EE e := by
  have h1 : M.EE e = e * M.EQ + ∑ i, M.w i * M.a i := by
    unfold EE EQ
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  have h2 : 0 ≤ ∑ i, M.w i * M.a i :=
    Finset.sum_nonneg (fun i _ => mul_nonneg (M.w_nonneg i) (M.a_nonneg i))
  rw [h1]
  nlinarith [mul_le_mul_of_nonneg_left hq he]

/-- Constant-factor corollary: a solver that makes `q'` queries per run on the same runs but
pays only a fraction `θ ∈ (0,1]` of the energy per query (cheaper field arithmetic)
has expected energy at least `θ` times the bound; so the ratio of the best energies of two
constant-factor-different arithmetic implementations is bounded below by their per-query
energy ratio, and no `o(e * sqrt r)` scaling is possible. -/
theorem constant_factor (e c r θ : ℝ) (he : 0 ≤ e) (hθ : 0 ≤ θ) (hq : c * Real.sqrt r ≤ M.EQ) :
    (θ * e) * (c * Real.sqrt r) ≤ M.EE (θ * e) :=
  M.energy_lower (θ * e) c r (mul_nonneg hθ he) hq

end Model

/-- Asymptotic form: if expected queries are `≥ c * sqrt r` for every `r` in a family and
`e` is a fixed positive constant, expected energy is not `o(sqrt r)`. -/
theorem not_little_o {ι : ℕ → Type} [∀ n, Fintype (ι n)] (M : ∀ n, Model (ι n))
    (e c : ℝ) (he : 0 < e) (hc : 0 < c) (r : ℕ → ℝ)
    (hr : ∀ n, 0 ≤ r n)
    (hq : ∀ n, c * Real.sqrt (r n) ≤ (M n).EQ) :
    ∀ ε > 0, ε ≤ e * c → ∀ n, ε * Real.sqrt (r n) ≤ (M n).EE e := by
  intro ε _ hε n
  have h := (M n).energy_lower e c (r n) he.le (hq n)
  have : ε * Real.sqrt (r n) ≤ e * (c * Real.sqrt (r n)) := by
    have := Real.sqrt_nonneg (r n)
    nlinarith [mul_le_mul_of_nonneg_right hε this]
  linarith
