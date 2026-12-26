import Mathlib

/- Scalar checks only. No analytic statement is introduced as an axiom. -/
namespace WilliamsonPeriodicMoment

theorem split_diagonal (u r : ℝ) (hu : 23/4000 ≤ u) (hr : r < 56/10000) :
    (u+r)/2 < u - 1/20000 := by linarith

theorem split_period (l i a₁ a₂ : ℝ) (hi : i ≤ l/2)
    (ha : a₁ ≤ l/2) (hb : a₂ ≤ l/2) :
    i+a₁+a₂ ≤ 3*l/2 := by linarith

theorem cell (c u r t k f F b d : ℝ)
    (htu : t = 1-u) (hd : d ≤ c*(u+r))
    (hf : f ≤ F) (hl : b-2*r ≤ f)
    (hk : 0 < k)
    (h₁ : (2*k*(k-1)+c)*r < t-c*u)
    (h₂ : (2*k*(k-1)+c)*r < k*t-F-c*u)
    (h₃ : (2*k*(k-1)+c)*k*r + 4*r < 2*b-k*c*u) :
    2*r*k*(k-1) < t-d ∧
    2*r*k*(k-1) < k*t-f-d ∧
    2*r*k*(k-1) < 2*f/k-d := by
  constructor
  · linarith
  constructor
  · linarith
  · rw [lt_sub_iff_add_lt, lt_div_iff₀ hk]
    linarith [mul_le_mul_of_nonneg_right hd hk.le]

theorem coefficient_margin (K : ℝ) (h : 25 ≤ K) :
    2/K ≤ 2/25 := by
  rw [div_le_div_iff₀ (by linarith : 0 < K) (by norm_num : (0:ℝ) < 25)]
  linarith

#print axioms split_diagonal
#print axioms split_period
#print axioms cell
#print axioms coefficient_margin

end WilliamsonPeriodicMoment
