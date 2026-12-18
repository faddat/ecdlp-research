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


/-! T-1460: BSGS coverage from T-1457. If r ≤ m^2, every n<r has a
    decomposition n=i*m-j with 0≤i≤m, 0≤j<m, and it yields the
    baby-step/giant-step collision (i*m)•P - n•P = j•P. -/
namespace T1460

theorem coverage_decomp (m r n : ℕ) (hm : 0 < m) (hrm : r ≤ m ^ 2) (hn : n < r) :
    ∃ i j : ℕ, i ≤ m ∧ j < m ∧
      (n : ℤ) = (i : ℤ) * (m : ℤ) - (j : ℤ) ∧
      i * m - j < r ∧ j ≤ i * m := by
  have hn2 : n < m ^ 2 := lt_of_lt_of_le hn hrm
  obtain ⟨i, j, hi, hj, hij⟩ := T1457.exists_decomp m n hm hn2
  have hleZ : (j : ℤ) ≤ (i : ℤ) * (m : ℤ) := by
    have hnon : (0 : ℤ) ≤ (n : ℤ) := by exact_mod_cast Nat.zero_le n
    linarith
  have hge : j ≤ i * m := by exact_mod_cast hleZ
  have hcast : ((i * m - j : ℕ) : ℤ) = (n : ℤ) := by
    rw [Nat.cast_sub hge, Nat.cast_mul]
    exact hij.symm
  have hlt : i * m - j < r := by
    have hltZ : ((i * m - j : ℕ) : ℤ) < (r : ℤ) := by
      rw [hcast]
      exact_mod_cast hn
    exact_mod_cast hltZ
  exact ⟨i, j, hi, hj, hij, hlt, hge⟩

theorem coverage_recovery {G : Type*} [AddCommGroup G] (P : G) (m r n : ℕ)
    (hm : 0 < m) (hrm : r ≤ m ^ 2) (hn : n < r)
    (hinj : ∀ a b : ℕ, a < r → b < r → a • P = b • P → a = b) :
    ∃ i j : ℕ, i ≤ m ∧ j < m ∧ n = i * m - j ∧
      (i * m) • P - n • P = j • P := by
  obtain ⟨i, j, hi, hj, hij, hlt, hge⟩ := coverage_decomp m r n hm hrm hn
  have hnat : n = i * m - j := by
    have hcast : ((i * m - j : ℕ) : ℤ) = (n : ℤ) := by
      rw [Nat.cast_sub hge, Nat.cast_mul]
      exact hij.symm
    exact_mod_cast hcast.symm
  have hsum : n + j = i * m := by omega
  have hcoll : (i * m) • P - n • P = j • P := by
    rw [← hsum, add_nsmul]
    abel
  have hrec := T1457.recovery (G := G) P r m n i j (by omega) hm hi hj hn hlt hge hinj hcoll
  exact ⟨i, j, hi, hj, hrec, hcoll⟩

/-- The BSGS variant with a separate target Q=nP. -/
theorem coverage_recovery_Q {G : Type*} [AddCommGroup G] (P Q : G) (m r n : ℕ)
    (hm : 0 < m) (hrm : r ≤ m ^ 2) (hn : n < r) (hQ : Q = n • P)
    (hinj : ∀ a b : ℕ, a < r → b < r → a • P = b • P → a = b) :
    ∃ i j : ℕ, i ≤ m ∧ j < m ∧ n = i * m - j ∧
      (i * m) • P - Q = j • P := by
  obtain ⟨i, j, hi, hj, hdec, hcoll⟩ := coverage_recovery P m r n hm hrm hn hinj
  refine ⟨i, j, hi, hj, hdec, ?_⟩
  simpa [hQ] using hcoll

/-- m=1 boundary: n<r≤1 forces n=0 and the decomposition (0,0). -/
example (r n : ℕ) (hr : 0 < r) (hrm : r ≤ 1) (hn : n < r) :
    ∃ i j : ℕ, i ≤ 1 ∧ j < 1 ∧ (n : ℤ) = (i : ℤ) * (1 : ℤ) - (j : ℤ) := by
  have hr1 : r = 1 := by omega
  have hn0 : n = 0 := by omega
  subst n
  exact ⟨0, 0, by omega, by omega, by norm_num⟩

/-- n=0 boundary for every m>0. -/
example (m : ℕ) (hm : 0 < m) :
    ∃ i j : ℕ, i ≤ m ∧ j < m ∧ (0 : ℤ) = (i : ℤ) * (m : ℤ) - (j : ℤ) := by
  exact ⟨0, 0, by omega, hm, by norm_num⟩

end T1460
