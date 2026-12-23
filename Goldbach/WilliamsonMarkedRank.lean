import Mathlib

/-! Algebraic margins for the two-factor cofactor estimate. -/
namespace WilliamsonMarkedRank

theorem endpoint_geometry (h : ℝ) (hh : 1/3 ≤ h) :
    h - 8*(h - 29/100) ≤ -(13/1000) ∧
    5*(h + 1/200)/(6000*h) < 85/100000 := by
  constructor
  · linarith
  · have hd : 0 < 6000*h := by linarith
    apply (div_lt_iff₀ hd).2
    linarith

theorem endpoint_savings :
    (29/100 : ℚ)/56 - 29/(4*56*28) - 1/100000 > 53/100000 ∧
    (2 : ℚ)*(53/100000) - 85/100000 > 1/5000 ∧
    (7/18 : ℚ) - 1/3 = 1/18 := by
  norm_num

theorem interior_savings :
    (5/3 : ℚ) - 1332/1000 - 6/1000 > 322/1000 ∧
    (322/1000 : ℚ) - 7*(5/3 - 1332/1000 - 6/1000 - 275/1000) < -(5/100) ∧
    (275/1000 : ℚ)/500 - 522/(4*500^2) > 25/1000000 ∧
    (2 : ℚ)*(25/1000000) - 220/10000000 > 2/10000000 ∧
    (69/100 : ℚ)*(10/1332) > 116/25000 := by
  norm_num

theorem mean_split (T V W d : ℝ) (hT : T ≤ V + W)
    (hV : V ≤ d) (hW : W ≤ d) : T ≤ 2*d := by
  linarith

theorem remove_marker (weighted raw cap target : ℝ)
    (hc : 0 < cap) (hl : cap * target < weighted)
    (hu : weighted ≤ cap * raw) : target < raw := by
  by_contra! hn
  have hs := mul_le_mul_of_nonneg_left hn hc.le
  linarith

#print axioms endpoint_geometry
#print axioms endpoint_savings
#print axioms interior_savings
#print axioms mean_split
#print axioms remove_marker
end WilliamsonMarkedRank
