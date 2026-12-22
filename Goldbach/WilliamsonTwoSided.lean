import Goldbach.WilliamsonMurII

/-!
Finite implication for the two-sided test in the Li–Liu endpoint note.
The signed estimate, mixed identity and bound for proper powers are inputs.
No analytic estimate is formalized in this file.
-/
namespace WilliamsonMurII

/-- The mass left after removing rows that are not prime pairs. -/
noncomputable def twoSidedPrimeMass (P N : ℕ) (a : ℕ → ℝ) : ℝ :=
  ∑ i ∈ Finset.Icc 3 P, if Nat.Prime i ∧ Nat.Prime (N - i) then a i else 0

/-- The complementary mass, including all proper prime powers. -/
noncomputable def twoSidedOtherMass (P N : ℕ) (a : ℕ → ℝ) : ℝ :=
  ∑ i ∈ Finset.Icc 3 P, if Nat.Prime i ∧ Nat.Prime (N - i) then 0 else a i

theorem twoSidedMass_split (P N : ℕ) (a : ℕ → ℝ) :
    twoSidedPrimeMass P N a + twoSidedOtherMass P N a =
    ∑ i ∈ Finset.Icc 3 P, a i := by
  unfold twoSidedPrimeMass twoSidedOtherMass
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i _
  by_cases h : Nat.Prime i ∧ Nat.Prime (N - i) <;> simp [h]

/-- The mixed identity has the difference count with a positive sign.
Here M denotes the entire main term, including the overlap integral.
The slack is strict even after allowing M / 3000 for proper powers. -/
theorem twoSidedPrimeMass_lower {P N : ℕ} {a : ℕ → ℝ} {M plus R : ℝ}
    (hM : 0 < M) (hplus : 0 ≤ plus)
    (hid : R = plus - (∑ i ∈ Finset.Icc 3 P, a i) + M)
    (hsigned : R ≤ (540 / 1000 : ℝ) * (1851153 / 1000000) * M)
    (hpowers : twoSidedOtherMass P N a ≤ M / 3000) :
    M / 25000 < twoSidedPrimeMass P N a := by
  linarith only [hM, hplus, hid, hsigned, hpowers, twoSidedMass_split P N a]

/-- An exclusion at one height, conditional on the three analytic inputs. -/
theorem not_badFamily_of_twoSided {P N : ℕ} {a : ℕ → ℝ} {M plus R : ℝ}
    (hM : 0 < M) (hplus : 0 ≤ plus)
    (hid : R = plus - (∑ i ∈ Finset.Icc 3 P, a i) + M)
    (hsigned : R ≤ (540 / 1000 : ℝ) * (1851153 / 1000000) * M)
    (hpowers : twoSidedOtherMass P N a ≤ M / 3000) :
    ¬ BadFamily P N := by
  intro hbad
  have hpos := twoSidedPrimeMass_lower hM hplus hid hsigned hpowers
  have hz : twoSidedPrimeMass P N a = 0 := by
    unfold twoSidedPrimeMass
    apply Finset.sum_eq_zero
    intro i hi
    apply if_neg
    intro hp
    have hr := Finset.mem_Icc.mp hi
    exact (hbad.2.2 i ⟨hp.1, hr.1, hr.2⟩).1 hp.2
  linarith only [hM, hpos, hz]

#print axioms twoSidedPrimeMass_lower
#print axioms not_badFamily_of_twoSided

end WilliamsonMurII
