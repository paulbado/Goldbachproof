import Goldbach.WilliamsonTwoSided

/-!
Finite absorption of the extra interval in the two-sided test. The signed
bound and the outer sieve estimate remain explicit hypotheses.
-/
namespace WilliamsonMurII

/-- Transfer the mixed-entry estimate back to the original prime rows.
Here M is the main term after charging the predicted cost C of the tail.
T is the actual weighted tail, and R is the extended signed entry. -/
theorem sievedEndpoint_transfer {P : ℕ} {a : ℕ → ℝ} {M plus R T C : ℝ}
    (hM : 0 < M)
    (hid : R = plus - ((∑ i ∈ Finset.Icc 3 P, a i) + T) + (M + C))
    (hcap : T ≤ C + M / 40000)
    (hentry : R ≤ (5562 / 10000 : ℝ) * (1797174 / 1000000) * M) :
    plus - (∑ i ∈ Finset.Icc 3 P, a i) + M ≤
      (540 / 1000 : ℝ) * (1851153 / 1000000) * M := by
  linarith only [hM, hid, hcap, hentry]

/-- A lower bound on the retained mass and exclusion at this height.
All asymptotic estimates are assumptions of the finite implication. -/
theorem not_badFamily_of_sievedEndpoint {P N : ℕ} {a : ℕ → ℝ}
    {M plus R T C : ℝ} (hM : 0 < M) (hplus : 0 ≤ plus)
    (hid : R = plus - ((∑ i ∈ Finset.Icc 3 P, a i) + T) + (M + C))
    (hcap : T ≤ C + M / 40000)
    (hentry : R ≤ (5562 / 10000 : ℝ) * (1797174 / 1000000) * M)
    (hpowers : twoSidedOtherMass P N a ≤ M / 3000) :
    M / 25000 < twoSidedPrimeMass P N a ∧ ¬ BadFamily P N := by
  have h := sievedEndpoint_transfer hM hid hcap hentry
  exact ⟨twoSidedPrimeMass_lower hM hplus rfl h hpowers,
    not_badFamily_of_twoSided hM hplus rfl h hpowers⟩

#print axioms sievedEndpoint_transfer
#print axioms not_badFamily_of_sievedEndpoint

end WilliamsonMurII
