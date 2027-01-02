import Mathlib

namespace Goldbach.M23Multiscale

theorem missing_band_cost :
    4 * (18 / 100 : ℚ) / ((319 / 1000) * 10000) = 9 / 39875 := by
  norm_num

theorem mark_margin :
    (815 / 10000 : ℚ) - 4 * (9 / 39875) - 1 / 150 > 73 / 1000 := by
  norm_num

theorem star_margin :
    (27 : ℚ) * (73 / 1000)^4 / (263 / 1000)^3 * (99 / 100)^4 > 4 / 100 := by
  norm_num

theorem exponent_margin :
    (3 / 100 : ℚ) -
      (1 / 10000 + 1 / 100000000 + 1 / 1000000000000 +
        1 / 10000000000000000) > 2989 / 100000 := by
  norm_num

#print axioms missing_band_cost
#print axioms mark_margin
#print axioms star_margin
#print axioms exponent_margin

end Goldbach.M23Multiscale
