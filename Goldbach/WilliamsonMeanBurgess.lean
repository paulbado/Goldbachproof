import Mathlib

/-! Elementary rational margins for the proposed mean-character estimates.
    No analytic character-sum input is formalized here. -/
namespace WilliamsonMeanBurgess

theorem critical_prime_margin :
    (5/3 : ℚ) - (27/100)/2 - 1278/1000 - (101/400) = 7/6000 ∧
    (5/3 : ℚ) - 1 - 27/100 = 119/300 ∧
    (1278/1000 - 1271/1000 : ℚ)/(1278/1000) > 5/1000 := by
  norm_num

theorem refined_composite_margin :
    (5/3 : ℚ) - 95/1000 - 13/10 + (95/1000)/3 -
      (6/5)*(201/800) = 11/6000 ∧
    (5/3 : ℚ) - 6/5 - 95/1000 = 223/600 ∧
    (13/10 - 1296/1000 : ℚ)/(13/10) > 3/1000 := by
  norm_num

theorem gap_improvement :
    (11/24 : ℚ) - 7/18 = 5/72 ∧
    (5/3 : ℚ)/3 - 1/6 = 7/18 := by
  norm_num

theorem inner_rectangle_lower (V R q u ell : ℝ)
    (hq : R ≤ q) (hu : 0 ≤ u)
    (hv : V ≤ R*u) (he : 0 ≤ ell) :
    V ≤ ell + q*u := by
  have hh : R*u ≤ q*u := mul_le_mul_of_nonneg_right hq hu
  linarith

theorem inner_rectangle_upper (V Y P R D q u ell : ℝ)
    (hq : q ≤ R+D) (hu : 0 ≤ u)
    (hv : (R+D)*u ≤ V+Y-P) (he : ell ≤ P) :
    ell+q*u ≤ V+Y := by
  have hh : q*u ≤ (R+D)*u := mul_le_mul_of_nonneg_right hq hu
  linarith

#print axioms critical_prime_margin
#print axioms refined_composite_margin
#print axioms gap_improvement
#print axioms inner_rectangle_lower
#print axioms inner_rectangle_upper
end WilliamsonMeanBurgess
