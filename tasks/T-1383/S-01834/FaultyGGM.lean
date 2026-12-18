import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# Fault-tolerant generic-group ECDLP: corrupted group additions (R34.1)

Finite comparison-only generic-group game over `ZMod r` (`r` prime).  The solver holds the labels of
`P = (1,0)` and `Q = (0,1)` (a label is represented by its linear form `a + b x`), and may compare the
labels it holds exactly (so `x = 1`, i.e. `P = Q`, is known for free).  A *group query* adds a new
label `w`; the oracle reports the equality pattern of `w` against the held labels: `none` (fresh)
or `some g` (equal to the first held label `g` that has the same value).  The oracle state (the
list of held forms) is always the truthful one; a *fault* corrupts only the reported pattern of one
group addition (the adversary may report any valid pattern).  At most `f` of the `T` queries are faulty.
A secret `x` is *solved* if the solver outputs `x` against EVERY adversary with at most `f` faults.
The solver tree may add any form (a relaxation of the group law, so upper bounds stay valid).
Main result: at most `2 + (2T + C(T,2)) / (f+1)` secrets are solved, which for `f = 0` is Shoup's
`1 + C(T+2,2)`.  Random faults are NOT covered.  No `o(sqrt r)` claim.
-/

open scoped Classical

namespace FaultyGGM

abbrev Form (r : ℕ) := ZMod r × ZMod r

def eval {r : ℕ} (f : Form r) (x : ZMod r) : ZMod r := f.1 + f.2 * x

def formP (r : ℕ) : Form r := (1, 0)
def formQ (r : ℕ) : Form r := (0, 1)

def eqSet {r : ℕ} [NeZero r] (f g : Form r) : Finset (ZMod r) :=
  Finset.univ.filter (fun x => eval f x = eval g x)

theorem card_eqSet_le_one {r : ℕ} [NeZero r] [Fact (Nat.Prime r)] {f g : Form r} (hne : f ≠ g) :
    (eqSet f g).card ≤ 1 := by
  rw [eqSet, Finset.card_le_one]
  intro x hx y hy
  simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx hy
  have hdiff : (f.2 - g.2) * (x - y) = 0 := by
    unfold eval at hx hy
    linear_combination hx - hy
  rcases mul_eq_zero.mp hdiff with hb | hxy
  · exfalso
    have hb' : f.2 = g.2 := sub_eq_zero.mp hb
    have ha' : f.1 = g.1 := by
      unfold eval at hx
      rw [hb'] at hx
      exact add_right_cancel hx
    exact hne (Prod.ext ha' hb')
  · exact sub_eq_zero.mp hxy

/-- Adaptive solver with `T` group queries.  A node adds the label of form `w`; the next subtree is
chosen from the reported pattern (`none` = fresh label, `some g` = equal to held label `g`). -/
inductive FTree (r : ℕ) : ℕ → Type where
  | done (guess : ZMod r) : FTree r 0
  | query {T : ℕ} (w : Form r) (child : Option (Form r) → FTree r T) : FTree r (T + 1)

/-- Truthful pattern of the new label `w` for secret `x`: first held label with the same value. -/
noncomputable def truth {r : ℕ} (L : List (Form r)) (w : Form r) (x : ZMod r) : Option (Form r) :=
  L.find? (fun g => decide (eval g x = eval w x))

/-- Default ("generic") pattern: `w` is the same label as a held one only if the forms coincide. -/
noncomputable def dflt {r : ℕ} (L : List (Form r)) (w : Form r) : Option (Form r) :=
  if w ∈ L then some w else none

/-- A pattern the oracle can report: fresh or one of the held labels. -/
def Valid {r : ℕ} (L : List (Form r)) (p : Option (Form r)) : Prop := ∀ g, p = some g → g ∈ L

/-- `x` is solved against every adversary with at most `lies` faulty queries. -/
def advWins {r : ℕ} : ∀ {T : ℕ}, FTree r T → List (Form r) → ℕ → ZMod r → Prop
  | _, .done g, _, _, x => g = x
  | _, .query w ch, L, lies, x =>
      advWins (ch (truth L w x)) (L ++ [w]) lies x ∧
        (0 < lies → ∀ p, Valid L p → advWins (ch p) (L ++ [w]) (lies - 1) x)

/-- Guess reached when every query is answered with the default pattern. -/
noncomputable def spineGuess {r : ℕ} : ∀ {T : ℕ}, FTree r T → List (Form r) → ZMod r
  | _, .done g, _ => g
  | _, .query w ch, L => spineGuess (ch (dflt L w)) (L ++ [w])

/-- Number of queries on the default spine where the truthful answer for `x` differs from the default. -/
noncomputable def dev {r : ℕ} : ∀ {T : ℕ}, FTree r T → List (Form r) → ZMod r → ℕ
  | _, .done _, _, _ => 0
  | _, .query w ch, L, x =>
      (if truth L w x = dflt L w then 0 else 1) + dev (ch (dflt L w)) (L ++ [w]) x

theorem valid_dflt {r : ℕ} (L : List (Form r)) (w : Form r) : Valid L (dflt L w) := by
  intro g hg
  unfold dflt at hg
  split_ifs at hg with h
  cases hg
  exact h

/-- Spine lemma: a secret that survives `f` faults and is not the spine guess deviates from the
default at `f+1` or more queries (otherwise the adversary hides all its collisions). -/
theorem advWins_imp_dev {r T : ℕ} (t : FTree r T) :
    ∀ (L : List (Form r)) (f : ℕ) (x : ZMod r), advWins t L f x → x ≠ spineGuess t L →
      f + 1 ≤ dev t L x := by
  induction t with
  | done g =>
    intro L f x hw hne
    simp only [advWins, spineGuess] at hw hne
    exact (hne hw.symm).elim
  | query w ch ih =>
    intro L f x hw hne
    simp only [advWins] at hw
    simp only [spineGuess] at hne
    simp only [dev]
    by_cases h : truth L w x = dflt L w
    · rw [h] at hw
      have := ih (dflt L w) (L ++ [w]) f x hw.1 hne
      simp only [h, ite_true]
      omega
    · simp only [h, ite_false]
      cases f with
      | zero => omega
      | succ f' =>
        have hno := hw.2 (Nat.succ_pos f') (dflt L w) (valid_dflt L w)
        have := ih (dflt L w) (L ++ [w]) f' x hno hne
        omega

/-- If the truthful and default patterns differ, `x` collides with a held label of a different form. -/
theorem dev_witness {r : ℕ} (L : List (Form r)) (w : Form r) (x : ZMod r)
    (h : truth L w x ≠ dflt L w) : ∃ g ∈ L, g ≠ w ∧ eval g x = eval w x := by
  unfold truth at h
  cases hf : L.find? (fun g => decide (eval g x = eval w x)) with
  | none =>
    rw [hf] at h
    exfalso
    apply h
    have hall := List.find?_eq_none.mp hf
    unfold dflt
    by_cases hw : w ∈ L
    · exfalso
      have := hall w hw
      simp at this
    · simp [hw]
  | some g =>
    rw [hf] at h
    have hmem : g ∈ L := List.mem_of_find?_eq_some hf
    have hq : eval g x = eval w x := by
      have := List.find?_some hf
      simpa using this
    by_cases hgw : g = w
    · exfalso
      apply h
      unfold dflt
      subst hgw
      simp [hmem]
    · exact ⟨g, hmem, hgw, hq⟩

theorem card_dev_le {r : ℕ} [NeZero r] [Fact (Nat.Prime r)] (L : List (Form r)) (w : Form r) :
    (∑ x : ZMod r, (if truth L w x = dflt L w then 0 else 1)) ≤ L.length := by
  have hsum : (∑ x : ZMod r, (if truth L w x = dflt L w then 0 else 1)) =
      (Finset.univ.filter (fun x : ZMod r => truth L w x ≠ dflt L w)).card := by
    rw [Finset.card_filter]
    apply Finset.sum_congr rfl
    intro x _
    by_cases h : truth L w x = dflt L w <;> simp [h]
  rw [hsum]
  have hsub : (Finset.univ.filter (fun x : ZMod r => truth L w x ≠ dflt L w)) ⊆
      ((L.toFinset.filter (fun g => g ≠ w)).biUnion (fun g => eqSet g w)) := by
    intro x hx
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx
    obtain ⟨g, hg, hgw, hq⟩ := dev_witness L w x hx
    simp only [Finset.mem_biUnion, Finset.mem_filter, List.mem_toFinset]
    exact ⟨g, ⟨hg, hgw⟩, by simp [eqSet, hq]⟩
  calc (Finset.univ.filter (fun x : ZMod r => truth L w x ≠ dflt L w)).card
      ≤ ((L.toFinset.filter (fun g => g ≠ w)).biUnion (fun g => eqSet g w)).card :=
        Finset.card_le_card hsub
    _ ≤ ∑ g ∈ L.toFinset.filter (fun g => g ≠ w), (eqSet g w).card := Finset.card_biUnion_le
    _ ≤ ∑ g ∈ L.toFinset.filter (fun g => g ≠ w), 1 := by
        apply Finset.sum_le_sum
        intro g hg
        have hne : g ≠ w := (Finset.mem_filter.mp hg).2
        exact card_eqSet_le_one hne
    _ = (L.toFinset.filter (fun g => g ≠ w)).card := by simp
    _ ≤ L.toFinset.card := Finset.card_filter_le _ _
    _ ≤ L.length := List.toFinset_card_le L

theorem choose_two_succ (T : ℕ) : (T + 1).choose 2 = T.choose 2 + T := by
  rw [Nat.choose_succ_succ, Nat.choose_one_right]
  ring

/-- Total deviation mass along the default spine: at most `T * |L| + C(T,2)`. -/
theorem sum_dev_le {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) :
    ∀ (L : List (Form r)), (∑ x : ZMod r, dev t L x) ≤ T * L.length + T.choose 2 := by
  induction t with
  | done g => intro L; simp [dev]
  | @query T' w ch ih =>
    intro L
    simp only [dev]
    rw [Finset.sum_add_distrib]
    have h1 := card_dev_le L w
    have h2 := ih (dflt L w) (L ++ [w])
    rw [List.length_append, List.length_singleton] at h2
    rw [choose_two_succ]
    nlinarith

noncomputable def advSolved {r T : ℕ} [NeZero r] (t : FTree r T) (f : ℕ) : Finset (ZMod r) :=
  Finset.univ.filter (fun x => advWins t [formP r, formQ r] f x)

/-- Counting bound: `(f+1) (K-1) ≤ 2T + C(T,2)`. -/
theorem advSolved_card_bound {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) (f : ℕ) :
    (f + 1) * ((advSolved t f).card - 1) ≤ 2 * T + T.choose 2 := by
  set g := spineGuess t [formP r, formQ r]
  have hcard : (advSolved t f).card - 1 ≤ ((advSolved t f).erase g).card := by
    by_cases hm : g ∈ advSolved t f
    · rw [Finset.card_erase_of_mem hm]
    · rw [Finset.erase_eq_of_notMem hm]; omega
  set S := (advSolved t f).erase g
  have hS : (f + 1) * S.card ≤ ∑ x ∈ S, dev t [formP r, formQ r] x := by
    calc (f + 1) * S.card = ∑ _x ∈ S, (f + 1) := by rw [Finset.sum_const, smul_eq_mul, mul_comm]
      _ ≤ ∑ x ∈ S, dev t [formP r, formQ r] x := by
        refine Finset.sum_le_sum (fun x hx => ?_)
        have hne : x ≠ g := (Finset.mem_erase.mp hx).1
        have hw : advWins t [formP r, formQ r] f x :=
          (Finset.mem_filter.mp (Finset.mem_erase.mp hx).2).2
        exact advWins_imp_dev t _ f x hw hne
  have hsub : ∑ x ∈ S, dev t [formP r, formQ r] x ≤ ∑ x : ZMod r, dev t [formP r, formQ r] x :=
    Finset.sum_le_univ_sum_of_nonneg (fun _ => Nat.zero_le _)
  have htot := sum_dev_le t [formP r, formQ r]
  have hlen : ([formP r, formQ r] : List (Form r)).length = 2 := rfl
  rw [hlen] at htot
  calc (f + 1) * ((advSolved t f).card - 1) ≤ (f + 1) * S.card := Nat.mul_le_mul_left (f + 1) hcard
    _ ≤ ∑ x ∈ S, dev t [formP r, formQ r] x := hS
    _ ≤ ∑ x : ZMod r, dev t [formP r, formQ r] x := hsub
    _ ≤ T * 2 + T.choose 2 := htot
    _ = 2 * T + T.choose 2 := by ring

/-- Solved secrets including the free exact check `P = Q` (the secret `x = 1`). -/
noncomputable def solvedFree {r T : ℕ} [NeZero r] (t : FTree r T) (f : ℕ) : Finset (ZMod r) :=
  insert 1 (advSolved t f)

theorem solvedFree_card_le {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) (f : ℕ) :
    (solvedFree t f).card ≤ 2 + (2 * T + T.choose 2) / (f + 1) := by
  have h := advSolved_card_bound t f
  have hpos : 0 < f + 1 := Nat.succ_pos f
  have hdiv : (advSolved t f).card - 1 ≤ (2 * T + T.choose 2) / (f + 1) :=
    (Nat.le_div_iff_mul_le hpos).mpr (by rw [mul_comm]; exact h)
  have h1 : (solvedFree t f).card ≤ (advSolved t f).card + 1 := Finset.card_insert_le _ _
  omega

lemma two_T_add_choose (T : ℕ) : 2 * T + T.choose 2 + 1 = (T + 2).choose 2 := by
  have h1 := choose_two_succ (T + 1)
  have h2 := choose_two_succ T
  have h3 : (T + 2).choose 2 = (T + 1 + 1).choose 2 := rfl
  omega

/-- Truthful case `f = 0`: Shoup's bound `1 + C(T+2,2)`. -/
theorem shoup_f_zero {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) :
    (solvedFree t 0).card ≤ 1 + (T + 2).choose 2 := by
  have h := solvedFree_card_le t 0
  simp only [zero_add, Nat.div_one] at h
  have := two_T_add_choose T
  omega

/-- Too many faults: only the spine guess and `x = 1` survive. -/
theorem solvedFree_le_two {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) (f : ℕ)
    (hf : 2 * T + T.choose 2 < f + 1) : (solvedFree t f).card ≤ 2 := by
  have h := solvedFree_card_le t f
  have : (2 * T + T.choose 2) / (f + 1) = 0 := Nat.div_eq_of_lt hf
  omega

/-- Repetition / error-correction tradeoff: solving `K ≥ 2` secrets against `f` faults needs
`C(T+2,2) ≥ (f+1)(K-2) + 1`, i.e. a `(f+1)`-fold blow-up of the number of label pairs. -/
theorem fault_tradeoff {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) (f K : ℕ)
    (hK : K ≤ (solvedFree t f).card) :
    (f + 1) * (K - 2) + 1 ≤ (T + 2).choose 2 := by
  have h := solvedFree_card_le t f
  have hpos : 0 < f + 1 := Nat.succ_pos f
  have h2 : K - 2 ≤ (2 * T + T.choose 2) / (f + 1) := by
    generalize (2 * T + T.choose 2) / (f + 1) = X at h ⊢
    omega
  have h3 : (f + 1) * (K - 2) ≤ 2 * T + T.choose 2 :=
    (Nat.le_div_iff_mul_le hpos).mp h2 |> fun h => by rw [mul_comm]; exact h
  have := two_T_add_choose T
  omega

/-- Real-valued query lower bound with the `sqrt(f+1)` fault inflation. -/
theorem fault_sqrt_bound {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) (f K : ℕ)
    (hK : K ≤ (solvedFree t f).card) :
    Real.sqrt (2 * ((f : ℝ) + 1) * ((K : ℝ) - 2)) - 2 ≤ (T : ℝ) := by
  have h := fault_tradeoff t f K hK
  have hch : (2 : ℝ) * ((T + 2).choose 2 : ℝ) = ((T : ℝ) + 2) * ((T : ℝ) + 1) := by
    have hnat : 2 * (T + 2).choose 2 = (T + 2) * (T + 1) := by
      have := Nat.choose_two_right (T + 2)
      have h2 : (T + 2) * (T + 2 - 1) / 2 * 2 = (T + 2) * (T + 1) := by
        have hev : 2 ∣ (T + 2) * (T + 1) := by
          have := Nat.even_mul_succ_self (T + 1)
          rw [mul_comm]
          exact even_iff_two_dvd.mp (by simpa [Nat.add_assoc, mul_comm] using this)
        have hsub : T + 2 - 1 = T + 1 := by omega
        rw [hsub]
        exact Nat.div_mul_cancel hev
      omega
    exact_mod_cast hnat
  by_cases hK2 : (K : ℝ) - 2 ≤ 0
  · have : Real.sqrt (2 * ((f : ℝ) + 1) * ((K : ℝ) - 2)) = 0 :=
      Real.sqrt_eq_zero_of_nonpos (by nlinarith [(Nat.cast_nonneg f : (0 : ℝ) ≤ f)])
    rw [this]
    have : (0 : ℝ) ≤ (T : ℝ) := Nat.cast_nonneg T
    linarith
  · push Not at hK2
    have hK2' : 2 ≤ K := by
      by_contra hlt
      push Not at hlt
      have : (K : ℝ) ≤ 1 := by exact_mod_cast Nat.lt_succ_iff.mp hlt
      linarith
    have hcast : (((f + 1) * (K - 2) + 1 : ℕ) : ℝ) ≤ ((T + 2).choose 2 : ℝ) := by exact_mod_cast h
    have hsub : ((K - 2 : ℕ) : ℝ) = (K : ℝ) - 2 := by
      rw [Nat.cast_sub hK2']; norm_num
    push_cast at hcast
    rw [hsub] at hcast
    have hq : 2 * ((f : ℝ) + 1) * ((K : ℝ) - 2) ≤ ((T : ℝ) + 2) ^ 2 := by nlinarith
    have hsq : Real.sqrt (2 * ((f : ℝ) + 1) * ((K : ℝ) - 2)) ≤ (T : ℝ) + 2 := by
      calc Real.sqrt (2 * ((f : ℝ) + 1) * ((K : ℝ) - 2)) ≤ Real.sqrt (((T : ℝ) + 2) ^ 2) :=
            Real.sqrt_le_sqrt hq
        _ = (T : ℝ) + 2 := Real.sqrt_sq (by positivity)
    linarith

/-! ## Randomized solvers (finite mixtures of deterministic trees) -/

noncomputable def randSolved {r T : ℕ} [NeZero r] {Ω : Type*} [Fintype Ω] (f : ℕ) (w : Ω → ℝ)
    (trees : Ω → FTree r T) : ℝ :=
  ∑ ω : Ω, w ω * ((solvedFree (trees ω) f).card : ℝ)

theorem solvedFree_real_le {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] (t : FTree r T) (f : ℕ) :
    ((solvedFree t f).card : ℝ) ≤ 2 + ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1) := by
  have h := solvedFree_card_le t f
  have hpos : 0 < f + 1 := Nat.succ_pos f
  have hposR : (0 : ℝ) < (f : ℝ) + 1 := by positivity
  have hmul : (f + 1) * ((solvedFree t f).card - 2) ≤ 2 * T + T.choose 2 := by
    have h2 : (solvedFree t f).card - 2 ≤ (2 * T + T.choose 2) / (f + 1) := by
      generalize (2 * T + T.choose 2) / (f + 1) = X at h ⊢
      omega
    have := (Nat.le_div_iff_mul_le hpos).mp h2
    rw [mul_comm]; exact this
  by_cases h2 : 2 ≤ (solvedFree t f).card
  · have hc : (((f + 1) * ((solvedFree t f).card - 2) : ℕ) : ℝ) ≤ ((2 * T + T.choose 2 : ℕ) : ℝ) := by
      exact_mod_cast hmul
    push_cast [Nat.cast_sub h2] at hc
    have hc2 : (((solvedFree t f).card : ℝ) - 2) ≤ ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1) := by
      rw [le_div_iff₀ hposR]; push_cast; nlinarith
    linarith
  · push Not at h2
    have : ((solvedFree t f).card : ℝ) ≤ 1 := by exact_mod_cast Nat.lt_succ_iff.mp h2
    have : (0 : ℝ) ≤ ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1) := by positivity
    linarith

theorem randSolved_le {r T : ℕ} [NeZero r] [Fact (Nat.Prime r)] {Ω : Type*} [Fintype Ω] (f : ℕ)
    (w : Ω → ℝ) (hw : ∀ ω, 0 ≤ w ω) (hs : ∑ ω : Ω, w ω = 1) (trees : Ω → FTree r T) :
    randSolved f w trees ≤ 2 + ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1) := by
  unfold randSolved
  calc ∑ ω : Ω, w ω * ((solvedFree (trees ω) f).card : ℝ)
      ≤ ∑ ω : Ω, w ω * (2 + ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1)) :=
        Finset.sum_le_sum (fun ω _ => mul_le_mul_of_nonneg_left (solvedFree_real_le (trees ω) f) (hw ω))
    _ = (∑ ω : Ω, w ω) * (2 + ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1)) := by rw [← Finset.sum_mul]
    _ = 2 + ((2 * T + T.choose 2 : ℕ) : ℝ) / ((f : ℝ) + 1) := by rw [hs, one_mul]

/-! ## Small-r sanity instances -/

instance : Fact (Nat.Prime 7) := ⟨by decide⟩
instance : Fact (Nat.Prime 13) := ⟨by decide⟩

/-- `r = 13`, `T = 3`: truthful bound `1 + C(5,2) = 11`. -/
theorem sanity_r13_T3_f0 (t : FTree 13 3) : (solvedFree t 0).card ≤ 11 := by
  have := shoup_f_zero t
  simpa [Nat.choose] using this

/-- `r = 13`, `T = 3`, one fault: at most `2 + 9/2 = 6` secrets. -/
theorem sanity_r13_T3_f1 (t : FTree 13 3) : (solvedFree t 1).card ≤ 6 := by
  have := solvedFree_card_le t 1
  simpa [Nat.choose] using this

/-- `r = 7`, `T = 2`, two faults: at most `2 + 5/3 = 3` secrets. -/
theorem sanity_r7_T2_f2 (t : FTree 7 2) : (solvedFree t 2).card ≤ 3 := by
  have := solvedFree_card_le t 2
  simpa [Nat.choose] using this

/-- `r = 7`, `T = 2`, six faults (more than the `5` deviation mass): only 2. -/
theorem sanity_r7_T2_f5 (t : FTree 7 2) : (solvedFree t 5).card ≤ 2 :=
  solvedFree_le_two t 5 (by decide)

end FaultyGGM
