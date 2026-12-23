import Mathlib

/-! The weighted overlap, level selection and packing steps only. -/
namespace WilliamsonLocalEnergy

theorem charge {ι : Type*} (s : Finset ι) (w c b : ι → ℝ) (U T : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (hc : ∀ i ∈ s, c i ≤ U * w i + T * b i) :
    ∑ i ∈ s, w i * c i ≤
      U * ∑ i ∈ s, (w i)^2 + T * ∑ i ∈ s, w i * b i := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  calc
    _ ≤ w i * (U * w i + T * b i) := mul_le_mul_of_nonneg_left (hc i hi) (hw i hi)
    _ = _ := by ring

theorem capped_mass {ι : Type*} (s : Finset ι) (w : ι → ℝ) (R : ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i ∧ w i ≤ R) :
    ∑ i ∈ s, (w i)^2 ≤ R * ∑ i ∈ s, w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (h i hi).2 (h i hi).1

theorem levels (t m r z δ : ℝ)
    (hz : z ≤ min (1+m/2-t) (2+m-2*t-r) - δ) :
    2*t+2*z-m ≤ 2-2*δ ∧ 2*t+z+r-m ≤ 2-δ := by
  have hh := le_min_iff.mp (show z+δ ≤ min (1+m/2-t) (2+m-2*t-r) by linarith)
  constructor <;> linarith [hh.1, hh.2]

theorem critical_switch :
    (1:ℝ)+1/3-38/100 = 143/150 ∧
    (2:ℝ)/3-38/100 = 43/150 := by norm_num

theorem witness (C V : ℝ) (hc : C ≤ 16641/10000)
    (hm : 5/3 ≤ C + 1/25000 + 5/3*V) : 15/10000 < V := by linarith

#print axioms charge
#print axioms capped_mass
#print axioms levels
#print axioms critical_switch
#print axioms witness
end WilliamsonLocalEnergy
