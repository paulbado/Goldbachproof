import Mathlib
import Goldbach.M23RowCount
open scoped BigOperators

namespace Goldbach.M23RowDensity

theorem indicator_interp (n : ℕ) (hn : n ≤ 3) :
    (if 2 ≤ n then (1:ℚ) else 0) =
      (0:ℚ)^n + 3/2 - (8/3)*(1/2)^n + (1/6)*(-1)^n := by
  interval_cases n <;> norm_num

theorem actual_row_interp (P N l : ℕ)
    (h : (M23RowCount.highFactors P (N-l)).card ≤ 3) :
    (if 2 ≤ (M23RowCount.highFactors P (N-l)).card then (1:ℚ) else 0) =
      (0:ℚ)^((M23RowCount.highFactors P (N-l)).card) + 3/2 -
      (8/3)*(1/2)^((M23RowCount.highFactors P (N-l)).card) +
      (1/6)*(-1)^((M23RowCount.highFactors P (N-l)).card) :=
  indicator_interp _ h

theorem triangle_integrand (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha1 : a < 1) (hb1 : b < 1) :
    1+a+b ≤ 1/((1-a)*(1-b)) := by
  have hden : 0 < (1-a)*(1-b) := mul_pos (by linarith) (by linarith)
  apply (le_div_iff₀ hden).2
  have hb0 : 0 ≤ 1-b := by linarith
  have h1 : (1+a)*(1-a) ≤ 1 := by nlinarith [sq_nonneg a]
  have h2 : (1+b)*(1-b) ≤ 1 := by nlinarith [sq_nonneg b]
  have h2pos : 0 ≤ (1+b)*(1-b) := mul_nonneg (by linarith) hb0
  have h3 : ((1+a)*(1-a))*((1+b)*(1-b)) ≤ 1 := by
    calc
      _ ≤ 1*((1+b)*(1-b)) := mul_le_mul_of_nonneg_right h1 h2pos
      _ ≤ _ := by simpa using h2
  have h4 := mul_le_mul_of_nonneg_right (show 1+a+b ≤ (1+a)*(1+b) by nlinarith [mul_nonneg ha hb]) hden.le
  calc
    _ ≤ ((1+a)*(1+b))*((1-a)*(1-b)) := h4
    _ = ((1+a)*(1-a))*((1+b)*(1-b)) := by ring
    _ ≤ _ := h3

theorem density_constant :
    (Real.log 2)^2/2 - (8/25:ℝ)^2/4 - (8/25:ℝ)^3/6 < 21/100 := by
  have h0 : 0 ≤ Real.log 2 := Real.log_nonneg (by norm_num)
  have h1 : Real.log 2 ≤ (694/1000:ℝ) := by linarith [Real.log_two_lt_d9]
  have hh := mul_nonneg (sub_nonneg.mpr h1) (show 0 ≤ (694/1000:ℝ) + Real.log 2 by linarith)
  nlinarith

end Goldbach.M23RowDensity
#print axioms Goldbach.M23RowDensity.indicator_interp
#print axioms Goldbach.M23RowDensity.actual_row_interp
#print axioms Goldbach.M23RowDensity.triangle_integrand
#print axioms Goldbach.M23RowDensity.density_constant
