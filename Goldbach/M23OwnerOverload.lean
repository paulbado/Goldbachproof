import Mathlib
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23OwnerOverload

/-- Optimal quadratic majorant for excess above a fixed relative threshold. -/
theorem excess_square (n u c : ℝ) (hu : 0 ≤ u) (hc : 1 ≤ c) :
    4*(c-1)*u*max (n-c*u) 0 ≤ (n-u)^2 := by
  by_cases h : 0 ≤ n-c*u
  · rw [max_eq_left h]
    nlinarith only [sq_nonneg (n-(2*c-1)*u)]
  · rw [max_eq_right (le_of_not_ge h), mul_zero]
    exact sq_nonneg _

/-- An internal owner class can only decrease the positive overload. -/
theorem internal_excess (n k u c : ℝ) (hk : k ≤ n) (hu : 0 ≤ u)
    (hc : 1 ≤ c) :
    4*(c-1)*u*max (k-c*u) 0 ≤ (n-u)^2 := by
  have h : max (k-c*u) 0 ≤ max (n-c*u) 0 :=
    max_le_max (sub_le_sub_right hk _) le_rfl
  exact (mul_le_mul_of_nonneg_left h (mul_nonneg (mul_nonneg (by norm_num) (sub_nonneg.mpr hc)) hu)).trans (excess_square n u c hu hc)

/-- Cancellations in shared class mass do not require any choice of witnesses. -/
theorem owner_debit (n u c : ℝ) (hn : 0 < n) :
    n * max (1-c*u/n) 0 = max (n-c*u) 0 := by
  by_cases h : 0 ≤ 1-c*u/n
  · have h' : 0 ≤ n-c*u := by
      have hh := mul_nonneg hn.le h
      have he : n*(1-c*u/n) = n-c*u := by field_simp [ne_of_gt hn] <;> ring
      linarith
    rw [max_eq_left h,max_eq_left h']
    field_simp [ne_of_gt hn]
    <;> ring
  · have h' : n-c*u ≤ 0 := by
      have hh := mul_nonpos_of_nonneg_of_nonpos hn.le (le_of_not_ge h)
      have he : n*(1-c*u/n) = n-c*u := by field_simp [ne_of_gt hn] <;> ring
      linarith
    rw [max_eq_right (le_of_not_ge h),max_eq_right h',mul_zero]

/-- Accounting identity for the lost contribution when two owner multiplicities are reduced. -/
theorem pair_loss (x y d e : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e) :
    x*y - x*e - y*d ≤ (x-d)*(y-e) := by
  nlinarith only [mul_nonneg hd he]

#print axioms excess_square
#print axioms internal_excess
#print axioms owner_debit
#print axioms pair_loss
end Goldbach.M23OwnerOverload
