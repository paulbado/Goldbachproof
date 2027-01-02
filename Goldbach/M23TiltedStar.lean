import Mathlib

set_option autoImplicit false
namespace Goldbach.M23TiltedStar

/-- Polynomial three-term AM-GM; no real roots or logarithms needed. -/
theorem amgm3_cubic (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) : 27*a*b*c ≤ (a+b+c)^3 := by
  have h1 : 0 ≤ (a+b-2*c)^2 * (4*(a+b)+c) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  have h2 : 0 ≤ 27*c*(a-b)^2 :=
    mul_nonneg (mul_nonneg (by norm_num) hc) (sq_nonneg _)
  have hid : 4*(a+b+c)^3 - 108*a*b*c =
      (a+b-2*c)^2 * (4*(a+b)+c) + 27*c*(a-b)^2 := by ring
  nlinarith only [h1, h2, hid]

/-- Sum constraint on three factor exponents yields the reciprocal tilt. -/
theorem tilt3_denominator_bound (x y z t S : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z) (ht : 0 ≤ t)
    (hS : x+y+z ≤ S) :
    (1+t*x)*(1+t*y)*(1+t*z) ≤ (1+t*S/3)^3 := by
  let a := 1+t*x
  let b := 1+t*y
  let c := 1+t*z
  let f := 1+t*S/3
  have ha : 0 ≤ a := by dsimp [a]; positivity
  have hb : 0 ≤ b := by dsimp [b]; positivity
  have hc : 0 ≤ c := by dsimp [c]; positivity
  have hs : 0 ≤ S := by linarith
  have hf : 0 ≤ f := by dsimp [f]; positivity
  have hsum : a+b+c ≤ 3*f := by
    have hh := mul_le_mul_of_nonneg_left hS ht
    dsimp [a,b,c,f]
    linarith
  have hsum0 : 0 ≤ a+b+c := by linarith
  have hpow : (a+b+c)^3 ≤ (3*f)^3 := by
    have h1 := sub_nonneg.mpr hsum
    have h2 : 0 ≤ (3*f)^2 + (3*f)*(a+b+c) + (a+b+c)^2 := by positivity
    nlinarith [mul_nonneg h1 h2]
  have ham := amgm3_cubic a b c ha hb hc
  change a*b*c ≤ f^3
  nlinarith

#print axioms amgm3_cubic
#print axioms tilt3_denominator_bound

end Goldbach.M23TiltedStar
