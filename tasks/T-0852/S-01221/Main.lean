import Mathlib

/-!
Hensel lifting on y^2 = x^3 + a*x + b from mod p to mod p^2, over the integers with
divisibility by p^2 (points of E(ZMod (p^2)) are integer pairs up to congruence mod p^2).
Proved: existence and uniqueness of the lifted y at fixed x (when p does not divide 2*y0),
the exact first-order (tangent) criterion for lifts over x = x0 + p*s, the slope
(3*x0^2+a)/(2*y0) mod p, and that the lift fiber over (x0,y0) consists of exactly p classes
mod p^2 (parametrized by s = 0..p-1). No sorry, no axioms beyond the standard ones.
-/

namespace HenselMod

def f (a b x : ℤ) : ℤ := x^3 + a*x + b
def f' (a x : ℤ) : ℤ := 3*x^2 + a

lemma expand (a b x0 y0 m p s t : ℤ) (hm : y0^2 - f a b x0 = p*m) :
    (y0 + p*t)^2 - f a b (x0 + p*s)
      = p*(m + 2*y0*t - s*f' a x0) + p^2*(t^2 - (3*x0*s^2 + p*s^3)) := by
  unfold f f' at *
  linear_combination hm

lemma lift_iff {p : ℤ} (hp0 : p ≠ 0) (a b x0 y0 m s t : ℤ) (hm : y0^2 - f a b x0 = p*m) :
    p^2 ∣ (y0 + p*t)^2 - f a b (x0 + p*s) ↔ p ∣ m + 2*y0*t - s*f' a x0 := by
  rw [expand a b x0 y0 m p s t hm]
  rw [dvd_add_left (dvd_mul_right (p^2) _)]
  rw [pow_two, mul_dvd_mul_iff_left hp0]

lemma exists_sol {p : ℤ} (hp : Prime p) {c : ℤ} (hc : ¬ p ∣ c) (r : ℤ) :
    ∃ t, p ∣ r + c*t := by
  have hcop : IsCoprime p c := (Irreducible.coprime_iff_not_dvd hp.irreducible).2 hc
  obtain ⟨u, v, huv⟩ := hcop
  exact ⟨-v*r, ⟨u*r, by linear_combination (-r) * huv⟩⟩

lemma unique_sol {p : ℤ} (hp : Prime p) {c : ℤ} (hc : ¬ p ∣ c) {r t t' : ℤ}
    (h : p ∣ r + c*t) (h' : p ∣ r + c*t') : p ∣ t - t' := by
  have h2 : p ∣ c*(t - t') := by
    have h3 := dvd_sub h h'
    have e : r + c*t - (r + c*t') = c*(t - t') := by ring
    rwa [e] at h3
  rcases hp.dvd_or_dvd h2 with h1 | h1
  · exact absurd h1 hc
  · exact h1

/-- p odd prime and p does not divide y0 give p does not divide 2*y0. -/
lemma not_dvd_two_mul {p : ℤ} (hp : Prime p) (hpos : 0 < p) (hodd : p ≠ 2) {y0 : ℤ}
    (hy : ¬ p ∣ y0) : ¬ p ∣ 2*y0 := by
  intro h
  rcases hp.dvd_or_dvd h with h1 | h1
  · have hle : p ≤ 2 := Int.le_of_dvd (by norm_num) h1
    have h1ne : p ≠ 1 := hp.ne_one
    omega
  · exact hy h1

/-- Existence and uniqueness of the lift of y over x = x0 + p*s (s = 0 is fixed x0). -/
theorem lift_exists_unique {p : ℤ} (hp : Prime p) (a b x0 y0 m : ℤ) (hy : ¬ p ∣ 2*y0)
    (hm : y0^2 - f a b x0 = p*m) (s : ℤ) :
    (∃ t, p^2 ∣ (y0 + p*t)^2 - f a b (x0 + p*s)) ∧
    (∀ t t', p^2 ∣ (y0 + p*t)^2 - f a b (x0 + p*s) →
             p^2 ∣ (y0 + p*t')^2 - f a b (x0 + p*s) → p ∣ t - t') := by
  have hp0 : p ≠ 0 := hp.ne_zero
  have key : ∀ t, m + 2*y0*t - s*f' a x0 = (m - s*f' a x0) + (2*y0)*t := fun t => by ring
  constructor
  · obtain ⟨t, ht⟩ := exists_sol hp hy (m - s*f' a x0)
    exact ⟨t, (lift_iff hp0 a b x0 y0 m s t hm).2 (by rw [key]; exact ht)⟩
  · intro t t' h h'
    rw [lift_iff hp0 a b x0 y0 m s t hm, key] at h
    rw [lift_iff hp0 a b x0 y0 m s t' hm, key] at h'
    exact unique_sol hp hy h h'

/-- Fixed x0: a lift y of y0 with y^2 = f(x0) mod p^2 exists. -/
theorem hensel_exists {p : ℤ} (hp : Prime p) (a b x0 y0 m : ℤ) (hy : ¬ p ∣ 2*y0)
    (hm : y0^2 - f a b x0 = p*m) :
    ∃ y, p ∣ y - y0 ∧ p^2 ∣ y^2 - f a b x0 := by
  obtain ⟨⟨t, ht⟩, -⟩ := lift_exists_unique hp a b x0 y0 m hy hm 0
  refine ⟨y0 + p*t, ⟨t, by ring⟩, ?_⟩
  simpa using ht

/-- Fixed x0: the lift is unique modulo p^2. -/
theorem hensel_unique {p : ℤ} (hp : Prime p) (a b x0 y0 m : ℤ) (hy : ¬ p ∣ 2*y0)
    (hm : y0^2 - f a b x0 = p*m) (y y' : ℤ)
    (h1 : p ∣ y - y0) (h1' : p ∣ y' - y0)
    (h2 : p^2 ∣ y^2 - f a b x0) (h2' : p^2 ∣ y'^2 - f a b x0) :
    p^2 ∣ y - y' := by
  obtain ⟨l, hl⟩ := h1
  obtain ⟨l', hl'⟩ := h1'
  obtain rfl : y = y0 + p*l := by linarith
  obtain rfl : y' = y0 + p*l' := by linarith
  have hU := (lift_exists_unique hp a b x0 y0 m hy hm 0).2 l l'
  simp only [mul_zero, add_zero] at hU
  obtain ⟨d, hd⟩ := hU h2 h2'
  exact ⟨d, by linear_combination p * hd⟩

/-- Tangent slope: lam solves 2*y0*lam = f'(x0) mod p, i.e. lam = (3*x0^2+a)/(2*y0). -/
theorem slope_exists {p : ℤ} (hp : Prime p) (a x0 y0 : ℤ) (hy : ¬ p ∣ 2*y0) :
    ∃ lam, p ∣ 2*y0*lam - f' a x0 := by
  obtain ⟨lam, h⟩ := exists_sol hp hy (-f' a x0)
  exact ⟨lam, by
    have e : 2*y0*lam - f' a x0 = -f' a x0 + 2*y0*lam := by ring
    rw [e]; exact h⟩

/-- Exact tangent parametrization: given one lift t0 over x0 and the slope lam, the lifts over
x = x0 + p*s are exactly the t congruent to t0 + s*lam mod p. -/
theorem tangent_fiber {p : ℤ} (hp : Prime p) (a b x0 y0 m : ℤ) (hy : ¬ p ∣ 2*y0)
    (hm : y0^2 - f a b x0 = p*m) (t0 lam : ℤ)
    (h0 : p^2 ∣ (y0 + p*t0)^2 - f a b x0) (hlam : p ∣ 2*y0*lam - f' a x0) (s t : ℤ) :
    p^2 ∣ (y0 + p*t)^2 - f a b (x0 + p*s) ↔ p ∣ t - (t0 + s*lam) := by
  have hp0 : p ≠ 0 := hp.ne_zero
  have h0' : p ∣ m + 2*y0*t0 - 0*f' a x0 := by
    have := (lift_iff hp0 a b x0 y0 m 0 t0 hm).1 (by simpa using h0)
    exact this
  have hsol : p ∣ m + 2*y0*(t0 + s*lam) - s*f' a x0 := by
    have e : m + 2*y0*(t0 + s*lam) - s*f' a x0
        = (m + 2*y0*t0 - 0*f' a x0) + s*(2*y0*lam - f' a x0) := by ring
    rw [e]; exact dvd_add h0' (dvd_mul_of_dvd_right hlam s)
  rw [lift_iff hp0 a b x0 y0 m s t hm]
  constructor
  · intro h
    have hr : p ∣ (m - s*f' a x0) + (2*y0)*t := by
      have e : (m - s*f' a x0) + (2*y0)*t = m + 2*y0*t - s*f' a x0 := by ring
      rw [e]; exact h
    have hr' : p ∣ (m - s*f' a x0) + (2*y0)*(t0 + s*lam) := by
      have e : (m - s*f' a x0) + (2*y0)*(t0 + s*lam) = m + 2*y0*(t0 + s*lam) - s*f' a x0 := by ring
      rw [e]; exact hsol
    exact unique_sol hp hy hr hr'
  · intro h
    have e : m + 2*y0*t - s*f' a x0
        = (m + 2*y0*(t0 + s*lam) - s*f' a x0) + 2*y0*(t - (t0 + s*lam)) := by ring
    rw [e]; exact dvd_add hsol (dvd_mul_of_dvd_right h _)

/-- Distinct s in [0,p) give distinct x classes mod p^2. -/
theorem fiber_inj {p : ℤ} (hpos : 0 < p) (x0 s s' : ℤ) (hs : 0 ≤ s) (hs2 : s < p)
    (hs' : 0 ≤ s') (hs2' : s' < p) (h : p^2 ∣ (x0 + p*s) - (x0 + p*s')) : s = s' := by
  have hp0 : p ≠ 0 := hpos.ne'
  have h1 : p ∣ s - s' := by
    have e : (x0 + p*s) - (x0 + p*s') = p*(s - s') := by ring
    rw [e, pow_two] at h
    exact (mul_dvd_mul_iff_left hp0).1 h
  have h2 : s - s' = 0 :=
    Int.eq_zero_of_abs_lt_dvd h1 (abs_lt.mpr ⟨by omega, by omega⟩)
  omega

/-- Completeness: every point over (x0,y0) mod p lying on the curve mod p^2 is congruent mod p^2
to a point with x = x0 + p*s, y = y0 + p*t, 0 <= s,t < p, and that point is on the curve. -/
theorem fiber_complete {p : ℤ} (hpos : 0 < p) (a b x0 y0 : ℤ) (x y : ℤ)
    (hx : p ∣ x - x0) (hy : p ∣ y - y0) (hc : p^2 ∣ y^2 - f a b x) :
    ∃ s t, 0 ≤ s ∧ s < p ∧ 0 ≤ t ∧ t < p ∧ p^2 ∣ x - (x0 + p*s) ∧ p^2 ∣ y - (y0 + p*t) ∧
      p^2 ∣ (y0 + p*t)^2 - f a b (x0 + p*s) := by
  have hp0 : p ≠ 0 := hpos.ne'
  obtain ⟨k, hk⟩ := hx
  obtain ⟨l, hl⟩ := hy
  have ek : k % p + p * (k / p) = k := by
    first
      | exact Int.emod_add_mul_ediv k p
      | (have := Int.ediv_add_emod k p; linarith)
      | (have := Int.mul_ediv_add_emod k p; linarith)
  have el : l % p + p * (l / p) = l := by
    first
      | exact Int.emod_add_mul_ediv l p
      | (have := Int.ediv_add_emod l p; linarith)
      | (have := Int.mul_ediv_add_emod l p; linarith)
  set s := k % p with hs
  set kq := k / p with hkq
  set t := l % p with ht
  set lq := l / p with hlq
  have hx' : x = x0 + p*s + p^2*kq := by
    calc x = x0 + p*k := by linarith
      _ = x0 + p*(s + p*kq) := by rw [ek]
      _ = _ := by ring
  have hy' : y = y0 + p*t + p^2*lq := by
    calc y = y0 + p*l := by linarith
      _ = y0 + p*(t + p*lq) := by rw [el]
      _ = _ := by ring
  have hs0 : 0 ≤ s := Int.emod_nonneg k hp0
  have hs1 : s < p := Int.emod_lt_of_pos k hpos
  have ht0 : 0 ≤ t := Int.emod_nonneg l hp0
  have ht1 : t < p := Int.emod_lt_of_pos l hpos
  refine ⟨s, t, hs0, hs1, ht0, ht1, ⟨kq, by rw [hx']; ring⟩, ⟨lq, by rw [hy']; ring⟩, ?_⟩
  have hd : p^2 ∣ (y^2 - f a b x) - ((y0 + p*t)^2 - f a b (x0 + p*s)) := by
    refine ⟨2*(y0+p*t)*lq + p^2*lq^2 - kq*(3*(x0+p*s)^2 + a)
        - 3*(x0+p*s)*p^2*kq^2 - p^4*kq^3, ?_⟩
    rw [hx', hy']
    unfold f
    ring
  have := dvd_sub hc hd
  have e : (y^2 - f a b x) - ((y^2 - f a b x) - ((y0 + p*t)^2 - f a b (x0 + p*s)))
      = (y0 + p*t)^2 - f a b (x0 + p*s) := by ring
  rwa [e] at this

/-- Bridge to ZMod (p^2): for an odd prime p, a smooth point mod p lifts to a unique y in
ZMod (p^2) (among those congruent to y0 mod p) with y^2 = f(x0) there. -/
theorem hensel_zmod {p : ℕ} (hp : Nat.Prime p) (hodd : p ≠ 2) (a b x0 y0 : ℤ)
    (hy : ¬ (p:ℤ) ∣ y0) (hm : (p:ℤ) ∣ y0^2 - f a b x0) :
    ∃ y : ZMod (p^2), y^2 = ((f a b x0 : ℤ) : ZMod (p^2)) ∧
      (∃ n : ℤ, y = (y0 : ZMod (p^2)) + (p : ZMod (p^2)) * (n : ZMod (p^2))) ∧
      ∀ y' : ZMod (p^2), y'^2 = ((f a b x0 : ℤ) : ZMod (p^2)) →
        (∃ n : ℤ, y' = (y0 : ZMod (p^2)) + (p : ZMod (p^2)) * (n : ZMod (p^2))) → y' = y := by
  have hpz : Prime (p:ℤ) := Nat.prime_iff_prime_int.mp hp
  have hpos : (0:ℤ) < p := by exact_mod_cast hp.pos
  have hodd' : (p:ℤ) ≠ 2 := by exact_mod_cast hodd
  have hy2 : ¬ (p:ℤ) ∣ 2*y0 := not_dvd_two_mul hpz hpos hodd' hy
  obtain ⟨m, hm'⟩ := hm
  have hm2 : y0^2 - f a b x0 = (p:ℤ)*m := hm'
  have hcast : ∀ u : ℤ, ((u : ℤ) : ZMod (p^2)) = 0 ↔ ((p:ℤ))^2 ∣ u := by
    intro u
    have := ZMod.intCast_zmod_eq_zero_iff_dvd u (p^2)
    simpa using this
  obtain ⟨Y, ⟨l, hl⟩, hY⟩ := hensel_exists hpz a b x0 y0 m hy2 hm2
  refine ⟨(Y : ZMod (p^2)), ?_, ⟨l + 0, ?_⟩, ?_⟩
  · have h := (hcast (Y^2 - f a b x0)).2 hY
    push_cast at h
    exact sub_eq_zero.1 h
  · have : Y = y0 + p*l := by linarith
    rw [this]; push_cast; ring
  · intro y' hy1 ⟨n, hn⟩
    obtain ⟨Y', rfl⟩ := ZMod.intCast_surjective y'
    have hY' : ((p:ℤ))^2 ∣ Y'^2 - f a b x0 := by
      rw [← hcast]; push_cast; rw [hy1]; ring
    have hdiv : ((p:ℤ))^2 ∣ Y' - (y0 + p*n) := by
      rw [← hcast]; push_cast; rw [hn]; ring
    obtain ⟨c, hc⟩ := hdiv
    have h1 : (p:ℤ) ∣ Y' - y0 := ⟨n + p*c, by linear_combination hc⟩
    have h2 := hensel_unique hpz a b x0 y0 m hy2 hm2 Y' Y h1 ⟨l, hl⟩ hY' hY
    have : (((Y' - Y : ℤ)) : ZMod (p^2)) = 0 := (hcast _).2 h2
    push_cast at this
    exact sub_eq_zero.1 this

end HenselMod
