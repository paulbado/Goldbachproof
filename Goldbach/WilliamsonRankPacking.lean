import Mathlib

/-! Finite steps of the prime-denominator rank packing argument. -/
namespace WilliamsonRankPacking

theorem line_multiple (r h a q a' q' : ℤ)
    (he : r*a-h*q = r*a'-h*q') :
    h*(q-q') = r*(a-a') := by
  linarith

theorem strip_area (p b m : ℝ) (hb : 0 < b) (hm : 0 < m) :
    p*b/m * (p/b) = p^2/m := by
  field_simp
  <;> ring

theorem window_variance {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (mu : ℝ) (hm : 0 ≤ mu) (hb : ∀ i ∈ s, f i ≤ mu / 2) :
    (s.card : ℝ) * (mu / 2)^2 ≤ ∑ i ∈ s, (f i - mu)^2 := by
  calc
    _ = ∑ _i ∈ s, (mu / 2)^2 := by simp
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro i hi
      have hh : mu / 2 ≤ mu - f i := by linarith [hb i hi]
      have ht := mul_self_le_mul_self (by linarith : 0 ≤ mu / 2) hh
      nlinarith

theorem pack (bad H mu V : ℝ) (hh : 0 < H) (hm : 0 < mu)
    (hc : bad * H * (mu / 2)^2 ≤ V) :
    bad ≤ 4 * V / (H * mu^2) := by
  apply (le_div_iff₀ (by positivity : 0 < H * mu^2)).mpr
  linarith

#print axioms line_multiple
#print axioms strip_area
#print axioms window_variance
#print axioms pack
end WilliamsonRankPacking
