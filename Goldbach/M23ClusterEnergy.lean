import Mathlib
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23ClusterEnergy

theorem support_energy {ι : Type*} (S T : Finset ι) (w : ι → ℝ)
    (hST : S ⊆ T) :
    (∑ i ∈ S, w i)^2 ≤ (S.card : ℝ)*(∑ i ∈ T, (w i)^2) := by
  classical
  have hCS := Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul S
    (r:=w) (f:=fun _ => (1:ℝ)) (g:=fun i => (w i)^2)
    (fun _ _ => by positivity) (fun _ _ => by positivity)
    (fun _ _ => by simp)
  have hCS' : (∑ i ∈ S, w i)^2 ≤ (S.card : ℝ)*(∑ i ∈ S, (w i)^2) := by
    simpa using hCS
  have hsum : (∑ i ∈ S, (w i)^2) ≤ ∑ i ∈ T, (w i)^2 := by
    exact Finset.sum_le_sum_of_subset_of_nonneg hST (fun _ _ _ => by positivity)
  exact le_trans hCS' (mul_le_mul_of_nonneg_left hsum (by positivity))

theorem sparse_support_energy {ι : Type*} (S T : Finset ι) (w : ι → ℝ)
    (hST : S ⊆ T) (κ M : ℝ) (hκ : 0 ≤ κ)
    (hcap : κ*(S.card : ℝ) ≤ M) :
    κ*(∑ i ∈ S, w i)^2 ≤ M*(∑ i ∈ T, (w i)^2) := by
  calc
    κ*(∑ i ∈ S, w i)^2 ≤ κ*((S.card : ℝ)*(∑ i ∈ T, (w i)^2)) :=
      mul_le_mul_of_nonneg_left (support_energy S T w hST) hκ
    _ = (κ*(S.card : ℝ))*(∑ i ∈ T, (w i)^2) := by ring
    _ ≤ M*(∑ i ∈ T, (w i)^2) := by
      apply mul_le_mul_of_nonneg_right hcap
      exact Finset.sum_nonneg (fun _ _ => sq_nonneg _)

theorem spectral_excess_from_support {ι : Type*} (S T : Finset ι) (w : ι → ℝ)
    (hST : S ⊆ T) (κ M A B E : ℝ) (hκ : 0 ≤ κ)
    (hcap : κ*(S.card : ℝ) ≤ M)
    (hmass : (∑ i ∈ S, w i)=A)
    (hParseval : M*(∑ i ∈ T, (w i)^2)=B^2+E) :
    κ*A^2-B^2 ≤ E := by
  have h := sparse_support_energy S T w hST κ M hκ hcap
  rw [hmass,hParseval] at h
  linarith

#print axioms support_energy
#print axioms sparse_support_energy
#print axioms spectral_excess_from_support
end Goldbach.M23ClusterEnergy
