import Mathlib

namespace Goldbach.M23WidenedTerminal

/-- Arithmetic data only. This does not prove the Type I/II analytic inequalities. -/
def exponents (a b s h u t : ℚ) : List ℚ :=
  [1+s-h, s+(b+h)/2+(9/10)*(2*u-1/2),
   2*s+3/2-a/2, (b+h)/2+s*(1+t)/2,
   7/8+s*(5-t)/4, 1-u/2+s, 5/4-a/4+5*s/4, 3/4+5*s/4, 1/2+s]

theorem lower_exponents :
    ∀ e ∈ exponents (5/3) (10003/6000) (1189/10000) (119/1000)
      (239/1000) (797/1000), e < 1 := by
  norm_num [exponents]
  <;> aesop

theorem upper_exponents :
    ∀ e ∈ exponents (10003/6000) (42/25) (117/1000) (1171/10000)
      (59/250) (731/1000), e < 1 := by
  norm_num [exponents]
  <;> aesop

theorem lower_shift : (2*(9/10)-10003/6000-119/1000 : ℚ) = 83/6000 := by norm_num
theorem upper_shift : (2*(9/10)-42/25-1171/10000 : ℚ) = 29/10000 := by norm_num

def logIntegralMajorant (d : ℚ) :=
  d^2/2+d^3/6+d^4/12+d^5/20+d^6/(30*(1-d))
def density (k d s : ℚ) :=
  1-(1/2+2*logIntegralMajorant d/s)/(k-1+d)

theorem low_density_exact :
    density (5/3) (21/500) (1189/10000) = 10337974958617121/37838215812500000 := by
  norm_num [density, logIntegralMajorant]

theorem density_floors :
    (27321/100000 : ℚ) < density (5/3) (21/500) (1189/10000) ∧
    (27321/100000 : ℚ) < density (10003/6000) (41/1000) (117/1000) := by
  norm_num [density, logIntegralMajorant]

theorem weight_floor :
    (16976/100000 : ℚ) < 4*(density (5/3) (21/500) (1189/10000))^3/(6932/10000)^2 := by
  norm_num [density, logIntegralMajorant]

#print axioms lower_exponents
#print axioms upper_exponents
#print axioms lower_shift
#print axioms upper_shift
#print axioms low_density_exact
#print axioms density_floors
#print axioms weight_floor
end Goldbach.M23WidenedTerminal
