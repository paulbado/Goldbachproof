import Mathlib

/-! Arithmetic certificates only, not formalization of PD or prime estimates. -/
namespace WilliamsonMulticore
theorem multicore_constants :
    (93600 : ℚ)/134393 < 7/10 ∧
    3*(79/100 : ℚ)>5/3 ∧
    2*(4/5 : ℚ)-1=3/5 := by norm_num

theorem variance_bound (u v e : ℝ)
    (h₁ : 1-e ≤ u) (h₂ : v ≤ 1+e) :
    v-2*u+1 ≤ 3*e := by linarith

theorem contradiction_margin (p q : ℝ)
    (hp : 98/100 ≤ p) (hq : q ≤ 7/10) : q < p := by linarith

#print axioms multicore_constants
#print axioms variance_bound
#print axioms contradiction_margin
end WilliamsonMulticore
