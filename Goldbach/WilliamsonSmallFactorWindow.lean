import Mathlib

/-!
Finite arithmetic consequences of the small-factor window proposal.
The pair-density and window lower-mass estimates are not Lean theorems.
-/
namespace WilliamsonSmallFactorWindow

theorem exactly_two (n : ℕ) (w : ℝ)
    (hl : (n : ℝ) / 2 ≤ w) (hu : w ≤ n)
    (hw : 1 < w) (hw' : w < 3/2) : n = 2 := by
  have hge : 2 ≤ n := by
    by_contra! h
    have hn : (n : ℝ) ≤ 1 := by
      exact_mod_cast (show n ≤ 1 by omega)
    linarith
  have hle : n ≤ 2 := by
    by_contra! h
    have hn : (3 : ℝ) ≤ n := by
      exact_mod_cast (show 3 ≤ n by omega)
    linarith
  omega

theorem pair_bound_geometry (t u : ℝ)
    (ht : 1/2 ≤ t) (hu : 1/2 ≤ u)
    (hs : t + u ≤ 1 + 1/500) :
    t ≤ 1/2+1/500 ∧ u ≤ 1/2+1/500 := by
  constructor <;> linarith

theorem window_certificate :
    (576 : ℚ) * ((1/500)^2 - ((1/500)/4)^2)/4 = 27/50000 ∧
    (1/1000 : ℚ) - 27/50000 = 23/50000 ∧
    (23/50000 : ℚ) > 1/2500 := by
  norm_num

theorem mean_certificate :
    (1/3 - 1/18 + 1/81 : ℚ) = 47/162 ∧
    (47/162 : ℚ) < 291/1000 ∧
    (3/2000 : ℚ)*(709/1002) > 21/20000 := by
  norm_num

theorem band_certificate :
    (15 : ℚ)/100 = 3/20 ∧
    (1/5 : ℚ)-3/20 > 1/25 ∧
    (1 + 7/10 + (7/10)^2/2 + (7/10)^3/6 : ℚ) > 2 ∧
    (3/4 : ℚ)*(3/10)/(1+1/900) > 11/50 := by
  norm_num

#print axioms band_certificate
#print axioms exactly_two
#print axioms pair_bound_geometry
#print axioms window_certificate
#print axioms mean_certificate

end WilliamsonSmallFactorWindow
