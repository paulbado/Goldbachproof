import Goldbach.M23RowCount
open scoped BigOperators

namespace Goldbach.M23OwnerMoments

/-- The ordered (k+1)-tuple count on a fiber of size c. -/
def orderedMoment (c k : ℕ) : ℕ :=
  c * ∏ j ∈ Finset.range k, (c - (j+1))

theorem crowd_point (c M k : ℕ) (hc : M+k ≤ c) :
    M^k * c ≤ orderedMoment c k := by
  have hp : M^k ≤ ∏ j ∈ Finset.range k, (c-(j+1)) := by
    calc
      M^k = ∏ _j ∈ Finset.range k, M := by simp
      _ ≤ _ := by
        apply Finset.prod_le_prod'
        intro j hj
        have hj' := Finset.mem_range.mp hj
        omega
  simpa [orderedMoment, Nat.mul_comm] using Nat.mul_le_mul_left c hp

theorem incidence_tail {α : Type*} (S : Finset α) (c : α → ℕ) (M k : ℕ) :
    M^k * (∑ q ∈ S.filter (fun q => M+k ≤ c q), c q)
      ≤ ∑ q ∈ S, orderedMoment (c q) k := by
  classical
  rw [Finset.mul_sum]
  calc
    _ ≤ ∑ q ∈ S.filter (fun q => M+k ≤ c q), orderedMoment (c q) k :=
      Finset.sum_le_sum (fun q hq => crowd_point _ _ _ (Finset.mem_filter.mp hq).2)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      (fun q _ _ => Nat.zero_le _)

def ownerRows (P N q : ℕ) : Finset ℕ :=
  (M23RowCount.oddLabels P).filter (fun ell => q ∣ N-ell)

def ownerCount (P N q : ℕ) : ℕ := (ownerRows P N q).card

def crowdedRows (P N : ℕ) (S : Finset ℕ) (M k : ℕ) : Finset ℕ :=
  (S.filter (fun q => M+k ≤ ownerCount P N q)).biUnion (ownerRows P N)

theorem crowded_card_le_incidence (P N : ℕ) (S : Finset ℕ) (M k : ℕ) :
    (crowdedRows P N S M k).card ≤
      ∑ q ∈ S.filter (fun q => M+k ≤ ownerCount P N q), ownerCount P N q := by
  classical
  unfold crowdedRows ownerCount
  exact Finset.card_biUnion_le

theorem crowded_row_moment (P N : ℕ) (S : Finset ℕ) (M k : ℕ) :
    M^k * (crowdedRows P N S M k).card ≤
      ∑ q ∈ S, orderedMoment (ownerCount P N q) k := by
  exact (Nat.mul_le_mul_left _ (crowded_card_le_incidence P N S M k)).trans
    (incidence_tail S (ownerCount P N) M k)

theorem orderedMoment_zero (c : ℕ) : orderedMoment c 0 = c := by
  simp [orderedMoment]

end Goldbach.M23OwnerMoments
#print axioms Goldbach.M23OwnerMoments.crowd_point
#print axioms Goldbach.M23OwnerMoments.incidence_tail
#print axioms Goldbach.M23OwnerMoments.crowded_card_le_incidence
#print axioms Goldbach.M23OwnerMoments.crowded_row_moment
#print axioms Goldbach.M23OwnerMoments.orderedMoment_zero
