import Mathlib

namespace T1457

/-- Every n in [0,m²) has an integer decomposition n=i*m-j with i≤m and j<m. -/
theorem exists_decomp (m n : ℕ) (hm : 0 < m) (hn : n < m^2) :
    ∃ i j : ℕ, i ≤ m ∧ j < m ∧ (n : ℤ) = (i : ℤ) * (m : ℤ) - (j : ℤ) := by
  let q := n / m
  let r := n % m
  have hrlt : r < m := Nat.mod_lt n hm
  have hqr : n = q * m + r := by
    have h := Nat.div_add_mod n m
    dsimp [q, r] at h ⊢
    rw [Nat.mul_comm] at h
    omega
  have hqlt : q < m := by
    nlinarith [hqr, hn, hm]
  by_cases hr : r = 0
  · refine ⟨q, 0, le_of_lt hqlt, by omega, ?_⟩
    have hnq : n = q * m := by omega
    have h := congrArg (fun t : ℕ => (t : ℤ)) hnq
    simpa using h
  · have hrpos : 0 < r := Nat.pos_of_ne_zero hr
    have hle : r ≤ m := le_of_lt hrlt
    refine ⟨q + 1, m - r, by omega, by omega, ?_⟩
    have hnval : (n : ℤ) = (q : ℤ) * (m : ℤ) + (r : ℤ) := by
      exact_mod_cast hqr
    have hmr : (m - r : ℕ) ≤ m := Nat.sub_le m r
    have hsubcast : ((m - r : ℕ) : ℤ) = (m : ℤ) - (r : ℤ) := by
      exact Nat.cast_sub hle
    have hcast : ((q + 1 : ℕ) : ℤ) = (q : ℤ) + 1 := by norm_num
    rw [hcast, hsubcast]
    linarith

/-- Uniqueness of the decomposition n=i*m-j with 0≤i≤m and 0≤j<m. -/
theorem decomp_unique (m n : ℕ) (hm : 0 < m) {i j i' j' : ℕ}
    (hi : i ≤ m) (hj : j < m) (hi' : i' ≤ m) (hj' : j' < m)
    (h : (n : ℤ) = (i : ℤ) * (m : ℤ) - (j : ℤ))
    (h' : (n : ℤ) = (i' : ℤ) * (m : ℤ) - (j' : ℤ)) :
    i = i' ∧ j = j' := by
  have hmpos : (0 : ℤ) < (m : ℤ) := by exact_mod_cast hm
  have heq : ((i : ℤ) - (i' : ℤ)) * (m : ℤ) = (j : ℤ) - (j' : ℤ) := by linarith
  have hj1 : (j : ℤ) < (m : ℤ) := by exact_mod_cast hj
  have hj2 : (0 : ℤ) ≤ (j : ℤ) := by exact_mod_cast Nat.zero_le j
  have hj1' : (j' : ℤ) < (m : ℤ) := by exact_mod_cast hj'
  have hj2' : (0 : ℤ) ≤ (j' : ℤ) := by exact_mod_cast Nat.zero_le j'
  have hdelta : |(j : ℤ) - (j' : ℤ)| < (m : ℤ) := by
    rw [abs_lt]
    constructor <;> linarith
  have habs : |((i : ℤ) - (i' : ℤ))| * (m : ℤ) = |(j : ℤ) - (j' : ℤ)| := by
    rw [← abs_of_pos hmpos, ← abs_mul, heq]
  have hdabs : |((i : ℤ) - (i' : ℤ))| < 1 := by
    nlinarith [hdelta, habs, hmpos]
  have hd : (i : ℤ) - (i' : ℤ) = 0 := by
    have := (abs_lt.mp hdabs)
    omega
  constructor
  · have : (i : ℤ) = (i' : ℤ) := by linarith
    exact_mod_cast this
  · rw [hd, zero_mul] at heq
    have : (j : ℤ) = (j' : ℤ) := by linarith
    exact_mod_cast this

/-- Scalar-action recovery: explicit injectivity on the range [0,r) is an
assumption of the scalar model (no elliptic-curve group structure is formalized). -/
theorem recovery {G : Type*} [AddCommGroup G] (P : G) (r m n i j : ℕ)
    (hr : 0 < r) (hm : 0 < m) (hi : i ≤ m) (hj : j < m)
    (hn : n < r) (hij : i * m - j < r) (hge : j ≤ i * m)
    (hinj : ∀ a b : ℕ, a < r → b < r → a • P = b • P → a = b)
    (hcoll : (i * m) • P - (n • P) = j • P) :
    n = i * m - j := by
  have hsum : i * m - j + j = i * m := Nat.sub_add_cancel hge
  have hA : (i * m) • P = (i * m - j) • P + j • P := by
    calc
      (i * m) • P = (i * m - j + j) • P := by rw [hsum]
      _ = (i * m - j) • P + j • P := by rw [add_nsmul]
  have hA2 : (i * m) • P = n • P + j • P := by
    have h := congrArg (fun x : G => x + n • P) hcoll
    rw [sub_add_cancel] at h
    simpa [add_comm] using h
  have hEq : (i * m - j) • P = n • P := by
    have htmp : (i * m - j) • P + j • P = n • P + j • P := by
      rw [← hA, hA2]
    exact add_right_cancel htmp
  exact (hinj (i * m - j) n hij hn hEq).symm

/-- Literal Q-version of the recovery statement. -/
theorem recovery_of_Q {G : Type*} [AddCommGroup G] (P Q : G) (r m n i j : ℕ)
    (hr : 0 < r) (hm : 0 < m) (hi : i ≤ m) (hj : j < m)
    (hn : n < r) (hij : i * m - j < r) (hge : j ≤ i * m)
    (hinj : ∀ a b : ℕ, a < r → b < r → a • P = b • P → a = b)
    (hQ : Q = n • P) (hcoll : (i * m) • P - Q = j • P) :
    n = i * m - j := by
  apply recovery P r m n i j hr hm hi hj hn hij hge hinj
  rwa [hQ] at hcoll

/-- Boundary n=0. -/
example (m : ℕ) (hm : 0 < m) :
    ∃ i j : ℕ, i ≤ m ∧ j < m ∧ (0 : ℤ) = (i : ℤ) * (m : ℤ) - (j : ℤ) := by
  exact ⟨0, 0, by omega, hm, by norm_num⟩

/-- Boundary n=m²-1 (for m>1; the m=1 case is n=0). -/
example (m : ℕ) (hm : 1 < m) :
    (((m^2 - 1 : ℕ) : ℤ) = (m : ℤ) * (m : ℤ) - 1) := by
  have hle : 1 ≤ m^2 := by nlinarith
  have hcast : ((m^2 - 1 : ℕ) : ℤ) = (m : ℤ)^2 - 1 := by
    rw [Nat.cast_sub hle]
    norm_num
  rw [hcast]
  ring

/-- Small numeric example m=5,n=17: 17=4*5-3. -/
example : (17 : ℤ) = (4 : ℤ) * (5 : ℤ) - 3 := by norm_num

end T1457
