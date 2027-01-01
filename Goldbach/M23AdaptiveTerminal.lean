import Mathlib
open scoped BigOperators
namespace Goldbach.M23AdaptiveTerminal

def logUpper (r : ℚ) : ℚ :=
  r + r^2/2 + r^3/3 + r^4/4 + r^5/5 + r^6/6 + r^7/7 + r^8/(8*(1-r))

/-- The rational envelope is checked here. Its analytic log domination is
    the geometric-series argument in the research note, not assumed in Lean. -/
theorem bt_cap :
    (2500005/2500000 : ℚ)*(24/5)*logUpper (73625/569991) < 663875/1000000 ∧
    (2/3 : ℚ)-2*(31/1200)^2/(1-31/1200)-663875/1000000 > 14/10000 := by
  norm_num [logUpper]

theorem bv_cap :
    (2500005/2500000 : ℚ)*(24/5)*logUpper (8750/65217) < 691508/1000000 ∧
    (2/3 : ℚ)+161/6000-691508/1000000 > 199/100000 ∧
    (2173504347/11720819931500 : ℚ) < 1/5000 := by
  norm_num [logUpper]

theorem exponent_bt (k : ℝ) (hk : 5/3 ≤ k) :
    1-2*(31/200)*(2-k-1/6) ≤ (569/1000)*k := by
  linarith

theorem exponent_bv (k : ℝ) (hk : 5/3 ≤ k) :
    1-2*(161/1000)*(2-k-1/6) ≤ (2839/5000)*k := by
  linarith

/-- An actual analytic sublemma from Mathlib's Taylor estimate.
The more conservative remainder without the factor 1/8 still leaves slack. -/
theorem log_upper_real (r : ℝ) (hr : 0 ≤ r) (hr1 : r < 1) :
    -Real.log (1-r) ≤
      (∑ i ∈ Finset.range 7, r^(i+1)/((i:ℝ)+1)) + r^8/(1-r) := by
  have h := Real.abs_log_sub_add_sum_range_le
    (show |r| < 1 by simpa [abs_of_nonneg hr] using hr1) 7
  rw [abs_of_nonneg hr] at h
  have hl := (abs_le.mp h).1
  linarith

theorem real_bt_cap :
    (2500005/2500000 : ℝ)*(24/5) *
      (-Real.log (1-73625/569991)) < 663876/1000000 := by
  have h := log_upper_real (73625/569991) (by norm_num) (by norm_num)
  norm_num [Finset.sum_range_succ] at h
  linarith

theorem real_bv_cap :
    (2500005/2500000 : ℝ)*(24/5) *
      (-Real.log (1-8750/65217)) < 691509/1000000 := by
  have h := log_upper_real (8750/65217) (by norm_num) (by norm_num)
  norm_num [Finset.sum_range_succ] at h
  linarith

theorem relaxed_margin :
    (2/3 : ℚ)-2*(31/1200)^2/(1-31/1200)-663876/1000000 > 1/1000 ∧
    (2/3 : ℚ)+161/6000-691509/1000000 > 19/10000 := by
  norm_num

end Goldbach.M23AdaptiveTerminal

#print axioms Goldbach.M23AdaptiveTerminal.bt_cap
#print axioms Goldbach.M23AdaptiveTerminal.bv_cap
#print axioms Goldbach.M23AdaptiveTerminal.exponent_bt
#print axioms Goldbach.M23AdaptiveTerminal.exponent_bv

#print axioms Goldbach.M23AdaptiveTerminal.log_upper_real
#print axioms Goldbach.M23AdaptiveTerminal.real_bt_cap
#print axioms Goldbach.M23AdaptiveTerminal.real_bv_cap
#print axioms Goldbach.M23AdaptiveTerminal.relaxed_margin
