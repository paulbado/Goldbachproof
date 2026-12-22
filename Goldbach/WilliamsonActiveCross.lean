import Mathlib

/-!
Finite implications used by the cross-active-prime pair estimate.
Analytic prime distribution and asymptotic errors are not formalized here.
-/

namespace WilliamsonActiveCross

theorem cross_lower (x y v e f a b : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hv : 0 ≤ v)
    (he : 0 ≤ e) (hf : 0 ≤ f) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hxe : a*v-e ≤ x) (hyf : b*v-f ≤ y) :
    a*b*v^2 - b*v*e - a*v*f ≤ x*y := by
  have hav : 0 ≤ a*v := mul_nonneg ha hv
  have hbv : 0 ≤ b*v := mul_nonneg hb hv
  have hxy : 0 ≤ x*y := mul_nonneg hx hy
  by_cases h₁ : 0 ≤ a*v-e
  · by_cases h₂ : 0 ≤ b*v-f
    · have hp := mul_le_mul hxe hyf h₂ hx
      nlinarith [mul_nonneg he hf]
    · have hn : 0 ≤ f-b*v := by
        have hneg : b*v-f < 0 := lt_of_not_ge h₂
        linarith
      have hp := mul_nonneg hav hn
      nlinarith [mul_nonneg hbv he]
  · have hn : 0 ≤ e-a*v := by
      have hneg : a*v-e < 0 := lt_of_not_ge h₁
      linarith
    have hp := mul_nonneg hbv hn
    nlinarith [mul_nonneg hav hf]

theorem mass_margin :
    (1 - 1/2500 - 1/10000000000 : ℚ) * (19/25 - 3749/5000) > 1019/100000 := by
  norm_num

theorem distinct_margin :
    (1 - 1/2500 - 1/10000000000 : ℚ)^2 > 9992/10000 := by
  norm_num

theorem separated_margin :
    (2 : ℚ)*(1/2 - 1/10000000000)*(1/3 - 1/2500 - 2/10000000000) > 3329/10000 := by
  norm_num

theorem exception_exponent :
    (2 : ℚ)*(19/25 + 40*(3/2000))-1 = 16/25 ∧
    (2/3 : ℚ)-16/25 = 2/75 := by
  norm_num

theorem tail39 :
    (8 : ℚ)^40 / (Nat.factorial 40 : ℚ) / (1 - 8/41) < 3/10^12 := by
  norm_num [Nat.factorial]

theorem tail40 :
    (8 : ℚ)^41 / (Nat.factorial 41 : ℚ) / (1 - 8/42) < 3/10^12 := by
  norm_num [Nat.factorial]

#print axioms cross_lower
#print axioms mass_margin
#print axioms distinct_margin
#print axioms separated_margin
#print axioms exception_exponent
#print axioms tail39
#print axioms tail40

end WilliamsonActiveCross
