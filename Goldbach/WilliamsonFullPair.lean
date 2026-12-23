import Mathlib

/-! Extremal row and parameter checks. No analytic estimate is formalized. -/
namespace WilliamsonFullPair

theorem two (x z : ℝ) (hx : x ≤ 1) (hz : z ≤ 1) :
    x+z-1 ≤ x*z := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hz)]

theorem triple (a z : ℝ) (ha : a ≤ 2*z) (hs : a+z ≤ 5/3)
    (hz : z ≤ 1) (hl : 1 ≤ a) :
    a+z-1 ≤ 27/25*z*a := by
  by_cases h : 25/27 ≤ z
  · nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ a by linarith)]
  have hn : 0 ≤ 1-27/25*z := by linarith
  by_cases h' : z ≤ 5/9
  · nlinarith [mul_nonneg hn (sub_nonneg.mpr ha),
      mul_nonneg (sub_nonneg.mpr h') (show 0 ≤ 5/6-z by linarith)]
  · have h₁ : a ≤ 5/3-z := by linarith
    nlinarith [mul_nonneg hn (sub_nonneg.mpr h₁),
      mul_nonneg (show 0 ≤ z-5/9 by linarith) (show 0 ≤ 10/9-z by linarith)]

theorem area (A : ℝ) (h : 7/6 ≤ 1 + 27/25*(12*A)) :
    25/1944 ≤ A := by linarith

theorem no_two_giants (u t d a b : ℝ) (hd : 0 < d)
    (hu : u ≤ 2/3-d) (ht : t ≤ u)
    (ha : 1-t-d/10 < a) (hb : 1-t-d/10 < b) :
    u < a+b := by linarith

theorem mixed_schur (v K x y : ℝ) :
    v/2-x+v-2*(K-x-y)+(v-x) = 5*v/2-2*(K-y) := by ring

#print axioms two
#print axioms triple
#print axioms area
#print axioms no_two_giants
#print axioms mixed_schur
end WilliamsonFullPair
