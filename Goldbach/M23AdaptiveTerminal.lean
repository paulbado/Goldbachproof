import Mathlib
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

end Goldbach.M23AdaptiveTerminal

#print axioms Goldbach.M23AdaptiveTerminal.bt_cap
#print axioms Goldbach.M23AdaptiveTerminal.bv_cap
#print axioms Goldbach.M23AdaptiveTerminal.exponent_bt
#print axioms Goldbach.M23AdaptiveTerminal.exponent_bv
