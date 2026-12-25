import Mathlib

/- Scalar exponent checks for the extended dispersion argument. -/
namespace WilliamsonCubicBand

theorem curvature (t u K : ℝ) (hu : u < 1/2) (ht : t ≤ 1)
    (hk : 2*u+K < 3) :
    3*(u+t-1)+(K-u-t) < 2*t ∧ 2*(u+t-1) < t := by
  constructor <;> linarith

theorem sparse_high (s c d : ℝ) (hs : 0 < s) (hs' : s ≤ 1/3)
    (hc : 1-169/100*s ≤ c) (hd : 1 ≤ d)
    (hlo : 13/10*(1-169/100*s) ≤ d*s)
    (hhi : d*s ≤ 13/10*(1-169/100*s)+s) :
    9/10*s+(3-3*s)-c+
      max (c/(2*d)) ((c+d*(9/10*s)+1-(3-3*s))/d) < 2 := by
  have hp := mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr hc)
  have h₁ : c/(2*d) < 2-(9/10*s+(3-3*s)-c) := by
    apply (div_lt_iff₀ (by linarith : 0 < 2*d)).2
    linarith
  have h₂ : (c+d*(9/10*s)+1-(3-3*s))/d < 2-(9/10*s+(3-3*s)-c) := by
    apply (div_lt_iff₀ (by linarith : 0 < d)).2
    linarith
  linarith [max_lt h₁ h₂]

theorem sparse_low (K c : ℝ) (hk : 7/4 ≤ K) (hK : K ≤ 2)
    (hc : 85/100*K-121/100 ≤ c) :
    (999/1000-325/1000*K)+K-c+
      max (c/4) (max ((3*c-(K-1))/4) (c+(999/1000-325/1000*K)+1-K)) < 2 := by
  suffices max (c/4) (max ((3*c-(K-1))/4) (c+(999/1000-325/1000*K)+1-K)) <
      2-((999/1000-325/1000*K)+K-c) by linarith
  exact max_lt (by linarith) (max_lt (by linarith) (by linarith))

theorem adaptive (K m : ℝ) (hm : m = 1-102/100*((3-K)/3)) :
    m = 34/100*K-2/100 := by linarith

#print axioms curvature
#print axioms sparse_high
#print axioms sparse_low
#print axioms adaptive
end WilliamsonCubicBand
