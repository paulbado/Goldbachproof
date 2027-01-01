import Mathlib
namespace Goldbach.M23LocalizedLevel
theorem localized_level_opt (t s : ℚ) (h1 : 2*s*(5-t) ≤ 1) (h2 : 3*s*(2+t) ≤ 1) : s ≤ 5/42 := by
  nlinarith only [h1,h2]
theorem localized_eta_opt (s e : ℚ) (he : 0 ≤ e) (hs : s ≤ 5/42) (h : (2-s)*e ≤ (2/3)*s) : e ≤ 10/237 := by
  have hh := mul_le_mul_of_nonneg_right hs he
  nlinarith only [hs,h,hh]
theorem localized_exponent : (3:ℚ)/5*(1-2*(10/237:ℚ))=217/395 := by norm_num
end Goldbach.M23LocalizedLevel
#print axioms Goldbach.M23LocalizedLevel.localized_level_opt
#print axioms Goldbach.M23LocalizedLevel.localized_eta_opt
#print axioms Goldbach.M23LocalizedLevel.localized_exponent
