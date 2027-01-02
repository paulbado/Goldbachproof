import Goldbach.M23OwnerMoments
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23RobustDeficits
open M23OwnerMoments

/-- Nested prime-power owner sets. No primality hypothesis is needed. -/
theorem ownerRows_pow_antitone (P N r a b : ℕ) (hab : a ≤ b) :
    ownerRows P N (r^b) ⊆ ownerRows P N (r^a) := by
  have hd : r^a ∣ r^b := by
    refine ⟨r^(b-a),?_⟩
    have he : a+(b-a)=b := by omega
    rw [← pow_add,he]
  intro i hi
  rw [ownerRows,Finset.mem_filter] at hi ⊢
  exact ⟨hi.1,dvd_trans hd hi.2⟩

/-- The union over potentially fragile powers of one base has at most R
rows, rather than R times the number of powers. -/
def fragileBase (P N r R : ℕ) (A : Finset ℕ) : Finset ℕ :=
  (A.filter (fun a => ownerCount P N (r^a) ≤ R)).biUnion
    (fun a => ownerRows P N (r^a))

theorem fragileBase_card (P N r R : ℕ) (A : Finset ℕ) :
    (fragileBase P N r R A).card ≤ R := by
  classical
  let B := A.filter (fun a => ownerCount P N (r^a) ≤ R)
  by_cases hB : B.Nonempty
  · let a := B.min' hB
    have ha : a ∈ B := Finset.min'_mem B hB
    have hcap : (ownerRows P N (r^a)).card ≤ R :=
      (Finset.mem_filter.mp ha).2
    have hsub : fragileBase P N r R A ⊆ ownerRows P N (r^a) := by
      intro i hi
      obtain ⟨b,hb,hib⟩ := Finset.mem_biUnion.mp hi
      exact ownerRows_pow_antitone P N r a b (B.min'_le b hb) hib
    exact (Finset.card_le_card hsub).trans hcap
  · have hzero : B = ∅ := by simpa using hB
    change (B.biUnion (fun a => ownerRows P N (r^a))).card ≤ R
    rw [hzero]
    simp

def fragileRows (P N R : ℕ) (Q A : Finset ℕ) : Finset ℕ :=
  Q.biUnion (fun r => fragileBase P N r R A)

/-- Uniform budget for all fragile powers across the chosen base set. -/
theorem fragileRows_card (P N R : ℕ) (Q A : Finset ℕ) :
    (fragileRows P N R Q A).card ≤ Q.card*R := by
  classical
  calc
    _ ≤ ∑ r ∈ Q, (fragileBase P N r R A).card := Finset.card_biUnion_le
    _ ≤ ∑ _r ∈ Q, R := Finset.sum_le_sum (fun r _ => fragileBase_card P N r R A)
    _ = Q.card*R := by simp

/-- An incidence outside the fragile union retains a distinct witness after
any deletion of fewer than R other labels. The sets Q,A are explicit. -/
theorem robust_witness (P N R i r a : ℕ) (Q A D : Finset ℕ)
    (hr : r ∈ Q) (ha : a ∈ A) (hi : i ∈ ownerRows P N (r^a))
    (hgood : i ∉ fragileRows P N R Q A) (hD : D.card < R) :
    ∃ j ∈ ownerRows P N (r^a), j ≠ i ∧ j ∉ D := by
  classical
  have hlarge : R < ownerCount P N (r^a) := by
    by_contra hn
    apply hgood
    apply Finset.mem_biUnion.mpr
    refine ⟨r,hr,?_⟩
    apply Finset.mem_biUnion.mpr
    exact ⟨a,Finset.mem_filter.mpr ⟨ha,by omega⟩,hi⟩
  by_contra hn
  have hsub : ownerRows P N (r^a) ⊆ insert i D := by
    intro j hj
    by_cases hji : j=i
    · simp [hji]
    · by_cases hjD : j ∈ D
      · exact Finset.mem_insert_of_mem hjD
      · exact (hn ⟨j,hj,hji,hjD⟩).elim
  have hcard := Finset.card_le_card hsub
  have hcard' := Finset.card_insert_le i D
  unfold ownerCount at hlarge
  omega

#print axioms ownerRows_pow_antitone
#print axioms fragileBase_card
#print axioms fragileRows_card
#print axioms robust_witness
end Goldbach.M23RobustDeficits
