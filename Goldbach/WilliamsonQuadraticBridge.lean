import Mathlib

/-! Elementary arithmetic margins; not a formalization of the analytic extension. -/
namespace WilliamsonQuadraticBridge

theorem exponent_certificate :
    (2 : ℚ)*(227/250)-1=102/125 ∧
    (2 : ℚ)-115/100-102/125=34/1000 ∧
    (237/100 : ℚ)-13/10-(1-2/10^13)>7/100 ∧
    (2/1000 : ℚ)/(237/100)>4/10000 := by
  norm_num

theorem phase_margin :
    (1/2^18 : ℚ)*(32/1000)*(998/1000)^3/48^2>1/10^11 ∧
    (1/10^11 : ℚ)>6/10^13 := by
  norm_num

theorem factorable_diagonal (K t e : ℝ) :
    (1+t+(1-t-e))/2=1-e/2 := by ring

theorem factorable_off_diagonal (K t e : ℝ) :
    t/2+5*((6-K-3*t)/6-e)/4+((3*t-K)/6)/4+(K-1)/4=1-5*e/4 := by ring

theorem square_gap (P u lo hi : ℝ)
    (hu : 0<u) (hl : 0<lo) (h : lo≤hi)
    (hs : u*(hi^2-lo^2)≤P) :
    u*lo*(hi-lo)≤P := by
  have h0 : 0≤hi-lo := by linarith
  have hhi : 0<hi := lt_of_lt_of_le hl h
  have h1 : 0≤u*hi := (mul_pos hu hhi).le
  have h2 := mul_nonneg h1 h0
  nlinarith

#print axioms exponent_certificate
#print axioms phase_margin
#print axioms factorable_diagonal
#print axioms factorable_off_diagonal
#print axioms square_gap
end WilliamsonQuadraticBridge
