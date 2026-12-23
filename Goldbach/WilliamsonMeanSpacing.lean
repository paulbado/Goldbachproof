import Mathlib

/-! Scalar and finite checks only. No analytic distribution theorem is assumed here. -/
namespace WilliamsonMeanSpacing

theorem cell_cauchy {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (hs : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, x i)^2 ≤ (∑ i ∈ s, w i) * ∑ i ∈ s, x i ^ 2 / w i := by
  have aux (a b : ℝ) : (2*a*b)*(∑ i ∈ s, x i) - a^2*(∑ i ∈ s, w i) ≤
      b^2*(∑ i ∈ s, x i ^ 2 / w i) := by
    rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_le_sum
    intro i hi
    rw [← mul_div_assoc]
    apply (le_div_iff₀ (hw i hi)).2
    nlinarith only [sq_nonneg (b * x i - a * w i)]
  let a := ∑ i ∈ s, x i
  let b := ∑ i ∈ s, w i
  have h := aux a b
  change 2*a*b*a - a^2*b ≤ b^2 * (∑ i ∈ s, x i ^ 2 / w i) at h
  by_contra! hbad
  have hlt := mul_lt_mul_of_pos_left hbad hs
  change b*(b*(∑ i ∈ s, x i ^ 2 / w i)) < b*a^2 at hlt
  linarith only [h, hlt]

theorem single_window (K t u r : ℝ) (ht : t < 1)
    (hlo : K-1 < t) (hhi : t+u < K)
    (ha : t+u < 1+r) (hb : t+2*u < 2) (hc : t+3*u < 2+r) :
    K-u-t < 1-u ∧ 0 < K-u-t ∧
    1+t-u+u < 2 ∧ 1+t-u+2*u-r < 2 ∧ t+u+u < 2 ∧ t+u+2*u-r < 2 := by
  constructor
  · linarith
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem sparse (K c z loss : ℝ) (hk : 5/3 ≤ K) (hK : K ≤ 7/4)
    (hz : z = (2-K+599/1000)/2-2/10000)
    (hl : loss ≤ max (c-155/1000) (c+z+1-K))
    (hs : K ≤ 171/100 ∨ loss ≤ max (c-175/1000) (c+z+1-K)) :
    2*z < 2-K+599/1000 ∧ loss < c ∧ z+K-c+loss < 2 := by
  rcases hs with h | h
  · rcases le_max_iff.mp hl with h' | h' <;> exact ⟨by linarith, by linarith, by linarith⟩
  · rcases le_max_iff.mp h with h' | h' <;> exact ⟨by linarith, by linarith, by linarith⟩

#print axioms cell_cauchy
#print axioms single_window
#print axioms sparse
end WilliamsonMeanSpacing
