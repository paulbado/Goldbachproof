import Mathlib
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23PoorResidues

theorem poor_point (n u e : ℝ) (hu : 0 < u) (he : 0 ≤ e)
    (hpoor : n ≤ (1-e)*u) :
    e^2*u*n ≤ (n-u)^2 := by
  have he0 : 0 ≤ e*u := mul_nonneg he hu.le
  have hgap : e*u ≤ u-n := by linarith
  have hsq := mul_self_le_mul_self he0 hgap
  have hnu : n ≤ u := by linarith
  calc
    e^2*u*n ≤ e^2*u*u := mul_le_mul_of_nonneg_left hnu (by positivity)
    _ = (e*u)*(e*u) := by ring
    _ ≤ (n-u)^2 := by nlinarith only [hsq]

theorem poor_incidence_bound {ι : Type*} (S : Finset ι)
    (n : ι → ℝ) (u e : ℝ) (hu : 0 < u) (he : 0 ≤ e) :
    e^2*u*(∑ i ∈ S.filter (fun i => n i ≤ (1-e)*u), n i) ≤
      ∑ i ∈ S, (n i-u)^2 := by
  classical
  rw [Finset.mul_sum]
  calc
    _ ≤ ∑ i ∈ S.filter (fun i => n i ≤ (1-e)*u), (n i-u)^2 :=
      Finset.sum_le_sum (fun i hi => poor_point (n i) u e hu he
        (Finset.mem_filter.mp hi).2)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      (fun i _ _ => sq_nonneg (n i-u))

/-- Uniform normalized occupancy floors imply a joint-mass lower bound. -/
theorem joint_floor {ι : Type*} (C : Finset ι) (x y : ι → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (hx : ∀ i ∈ C, a ≤ x i) (hy : ∀ i ∈ C, a ≤ y i) :
    (C.card : ℝ)*a^2 ≤ ∑ i ∈ C, x i*y i := by
  calc
    _ = ∑ _i ∈ C, a*a := by simp [pow_two]
    _ ≤ _ := Finset.sum_le_sum (fun i hi =>
      mul_le_mul (hx i hi) (hy i hi) ha (ha.trans (hx i hi)))

#print axioms poor_point
#print axioms poor_incidence_bound
#print axioms joint_floor
end Goldbach.M23PoorResidues
