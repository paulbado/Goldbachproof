import Mathlib

/-! Finite rational and linear certificates only. No analytic number theory formalized. -/
namespace WilliamsonCentralMassDiscriminator

theorem constants :
    (5/3 : ℚ) - 153/200 = 541/600 ∧
    (153/200 : ℚ) + 2/10000 = 1913/2500 ∧
    (2 : ℚ)*(1913/2500)-1=663/1250 ∧
    (5/3 : ℚ)-113/100-663/1250=47/7500 ∧
    (9/4999 : ℚ)<181/100000 ∧
    (139/10^9 : ℚ)>1/10^7 := by
  norm_num

theorem central_y_bound (x y : ℝ)
    (hm : (33/10000 : ℝ) < (153/200)*x+(541/600)*y)
    (ha : (2/3 : ℝ)*x-(59/600)*y ≤ 1/20000000) :
    32/10000 < y := by
  linarith

theorem mixed_gap (y z A B : ℝ)
    (hy : (32/10000 : ℝ)<y) (hz : z<181/100000)
    (hg : (1/10000 : ℝ)*(y-z) ≤ A-B) :
    (1/10000000 : ℝ)< A-B := by
  linarith

#print axioms constants
#print axioms central_y_bound
#print axioms mixed_gap
end WilliamsonCentralMassDiscriminator
