import Mathlib

/-! Elementary certificates only; not a formalization of the measure law,
integrals, or analytic number theory. -/
namespace WilliamsonCapOptimizedCountermodel

theorem band_endpoint_certificate :
    (5/3 : ℚ) - 8427/10000 < 8427/10000 ∧
    (4/5 : ℚ) < 8427/10000 ∧
    (5/6 : ℚ) < 8427/10000 := by
  norm_num

theorem cap_endpoint_certificate :
    (1+(20/3)*(2/3) : ℚ)*(13/3-3*(2/3)) = 343/27 ∧
    (1+(20/3)*(5/6) : ℚ)*(13/3-3*(5/6)) = 649/54 ∧
    (343/27 : ℚ) > 12 ∧ (649/54 : ℚ) > 12 := by
  norm_num

theorem tail_arithmetic_certificate :
    (5/3 : ℚ) - 22/25 = 59/75 ∧
    (20/3 : ℚ)*(59/75-2/3)=4/5 ∧
    (1/5 : ℚ)/(1+9/50)=10/59 ∧
    (10/59 : ℚ)>1/6 ∧
    (1/6 : ℚ)*(1/23)^2=1/3174 := by
  norm_num

theorem tail_from_capacity (x h I : ℝ)
    (hx : x ≤ 1) (hh : h ≤ 9/50)
    (hI : I ≤ 4/5)
    (hb : x ≤ I + (1-x)*h) : x < 5/6 := by
  have hnon : 0 ≤ 1-x := by linarith
  have hm : (1-x)*h ≤ (1-x)*(9/50) :=
    mul_le_mul_of_nonneg_left hh hnon
  linarith

#print axioms band_endpoint_certificate
#print axioms cap_endpoint_certificate
#print axioms tail_arithmetic_certificate
#print axioms tail_from_capacity
end WilliamsonCapOptimizedCountermodel
