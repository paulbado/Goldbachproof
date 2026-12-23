import Mathlib

/-! Algebra in the dispersion argument. No analytic estimates are assumed
to have been formalized. -/
namespace WilliamsonReciprocityPeriods

-- Clearing denominators in the reciprocal phase identity.
theorem phase_split (m q x y t n l : ℤ)
    (h : m*x + q*y = 1 + t*(q*m)) :
    n*l*x*m = -n*l*y*q + n*l + (n*l*t)*(q*m) := by
  linear_combination n*l*h

-- This version works in the residue ring, including composite moduli.
theorem determinant_mod (q : ℕ) (s g v w x y h i : ZMod q)
    (hx : (s*g*v)*x = 1) (hy : (s*g*w)*y = 1) :
    (s*g*v*w)*(h*x-i*y) = h*w-i*v := by
  linear_combination h*w*hx - i*v*hy

theorem level_slack (w f k r : ℚ)
    (h₁ : 2*r*(k*(k-1)+1) < w)
    (h₂ : 2*r*k^2 < k*w-f) :
    2*r*(k*(k-1)) < w-2*r ∧
    2*r*(k*(k-1)) < k*(w-2*r)-f := by
  constructor
  · linear_combination h₁
  · linear_combination h₂

theorem length_identity (u r e : ℚ) :
    (1-u)-(u-e)-2*(r+e) = 1-2*u-2*r-e ∧
    (1-u)-2*(u+r) = 1-3*u-2*r := by
  constructor <;> ring

theorem endpoint :
    1+(133041/10000 : ℚ)/(4994/10000) < 28 ∧
    (4994/10000 : ℚ)/(2*31*30)-1/10^12 > 2/10000 ∧
    (65/100 : ℚ)/(31*30)-1/10^12 > 2/10000 ∧
    2*(1/10^9 : ℚ)/(2/10000) = 1/100000 := by
  norm_num

#print axioms phase_split
#print axioms determinant_mod
#print axioms level_slack
#print axioms length_identity
#print axioms endpoint
end WilliamsonReciprocityPeriods
