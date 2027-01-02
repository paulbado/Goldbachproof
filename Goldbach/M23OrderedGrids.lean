import Goldbach.M23HighCycles
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23OrderedGrids

/-- A color prime dividing only one of the two alternating products
forces the integer determinant to be nonzero. -/
theorem private_prime_minor (p a b c d : ℕ)
    (hp : Nat.Prime p) (ha : p ∣ a)
    (hb : ¬ p ∣ b) (hc : ¬ p ∣ c) :
    a*d ≠ b*c := by
  intro h
  have hdiv : p ∣ a*d := dvd_mul_of_dvd_left ha d
  rw [h] at hdiv
  rcases hp.dvd_mul.mp hdiv with h₁ | h₂
  · exact hb h₁
  · exact hc h₂

/-- The column count exponent stays strictly below the residual-density
threshold for all four chosen triple-cohort profiles. -/
def gridMargin (beta k theta : ℚ) : Prop :=
  theta < k - k*((42/25-beta)/3) - (k-1)*((59/50-beta)/2)

theorem profile_margins :
    gridMargin (3/100) 4 (74/1000) ∧
    gridMargin (5/100) 5 (23/1000) ∧
    gridMargin (6/100) 5 (59/1000) ∧
    gridMargin (65/1000) 5 (78/1000) := by
  norm_num [gridMargin]

theorem role_girth_margin :
    (3:ℚ)*(2-167/100)>835/1000 := by norm_num

theorem supersaturation_constant :
    (815/10000:ℚ)^4*(55/100)^2*(575/1000)^2/4 > 1/1000000 := by
  norm_num

#print axioms private_prime_minor
#print axioms profile_margins
#print axioms role_girth_margin
#print axioms supersaturation_constant
end Goldbach.M23OrderedGrids
