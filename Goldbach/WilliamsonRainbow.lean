import Mathlib

/-! Finite weighted lift and scalar checks. No analytic sieve or trace theorem here. -/
namespace WilliamsonRainbow

theorem lift_sum {ι : Type*} (s : Finset ι) (d D : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, 0 < D i) :
    2*a*(∑ i ∈ s, d i) - a^2*(∑ i ∈ s, D i) ≤ ∑ i ∈ s, d i ^ 2 / D i := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i hi
  apply (le_div_iff₀ (h i hi)).2
  nlinarith [sq_nonneg (d i - a * D i)]

theorem strip (t u : ℝ) (hu : 1 - 101/100 * (15/1000) ≤ u)
    (h : t+u ≤ 7/4) : t ≤ 766/1000 := by linarith

theorem loss :
    (96/10 : ℝ)*(101/100)*(766/1000) + 16/(6*(82/100)) < 107/10 := by
  norm_num

theorem short_cycle (J W M S : ℝ) (hj : 9255/100000 ≤ J)
    (hw : 22/10 * J + 68/100000 - 107/10 * (1/200) - 1/1000000 ≤ W)
    (hm : M ≤ J + 2/1000000)
    (hs : 2*(162/100)*W - (162/100)^2*M ≤ S) :
    263/100 * (J + 2/1000000) < S := by linarith

theorem long_cycle (J W M S : ℝ) (hj : J ≤ 114/1000)
    (hw : 22/10 * J + 68/100000 - 107/10 * (1/20000) - 1/1000000 ≤ W)
    (hm : M ≤ J + 2/1000000)
    (hs : 2*(22/10)*W - (22/10)^2*M ≤ S) :
    4845/1000 * (J + 2/1000000) < S := by linarith

theorem collision_exponent (k τ K : ℝ) (hk : 1 < k) (hτ : 3/4 < k*τ)
    (hK : K ≤ 7/4) : (K-1-τ)/(k-1) - τ < 0 := by
  suffices (K-1-τ)/(k-1) < τ by linarith
  apply (div_lt_iff₀ (by linarith : 0 < k-1)).2
  linarith

#print axioms lift_sum
#print axioms short_cycle
#print axioms long_cycle
#print axioms collision_exponent
end WilliamsonRainbow
