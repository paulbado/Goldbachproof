import Mathlib

/-! Finite algebra in the signed product energy note. -/
namespace WilliamsonProductEnergy

theorem row_bound {ι : Type*} (s : Finset ι) (w : ι → ι → ℝ)
    (a : ι → ℝ) (R : ℝ)
    (hs : ∀ i j, w i j = w j i) (hw : ∀ i j, 0 ≤ w i j)
    (hr : ∀ i ∈ s, ∑ j ∈ s, w i j ≤ R) :
    ∑ i ∈ s, ∑ j ∈ s, w i j * a i * a j ≤ R * ∑ i ∈ s, (a i)^2 := by
  have h₁ : ∑ i ∈ s, ∑ j ∈ s, w i j * (a i)^2 ≤ R * ∑ i ∈ s, (a i)^2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i hi
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg _)
  have h₂ : ∑ i ∈ s, ∑ j ∈ s, w i j * (a j)^2 ≤ R * ∑ i ∈ s, (a i)^2 := by
    rw [Finset.sum_comm]
    apply le_trans _ h₁
    apply Finset.sum_le_sum
    intro j _
    apply Finset.sum_le_sum
    intro i _
    rw [hs i j]
  have h₃ : ∑ i ∈ s, ∑ j ∈ s, w i j * a i * a j ≤
      ∑ i ∈ s, ∑ j ∈ s, (w i j * (a i)^2 + w i j * (a j)^2) / 2 := by
    apply Finset.sum_le_sum
    intro i _
    apply Finset.sum_le_sum
    intro j _
    nlinarith [mul_nonneg (hw i j) (sq_nonneg (a i - a j))]
  simp only [div_eq_mul_inv, ← Finset.sum_mul] at h₃
  simp only [Finset.sum_add_distrib] at h₃
  linarith

theorem product_spacing (n U Q J M : ℝ) (hn : 0 < n) (hu : 0 < U)
    (hq : 0 < Q) (hm : 0 < M) :
    n*U*J/(n*U/(M*Q)) = M*Q*J := by
  field_simp <;> ring

theorem block_margins :
    let t : ℝ := 49/50
    let K : ℝ := 5/3
    let D : ℝ := 1/20
    let eta : ℝ := 1/1000
    let z := 1-K/6-t/2+D
    let h := z+t-1
    let r := h+eta
    let u := h+r
    let m := 2*r+1-t-eta
    let j := K+u-2*t
    z > 1-3*t/4 ∧ j < h ∧ j < 6*D+2*eta ∧ u < t ∧
      t+j < 122/100 ∧ m < 78/100 ∧
      2*h-t+78/100 > 32/100 ∧ 2*h-t-m+132/100 > 31/100 ∧
      6*D+2*eta < 31/100 ∧ 2*h+j > 75/100 := by
  norm_num

#print axioms row_bound
#print axioms product_spacing
#print axioms block_margins
end WilliamsonProductEnergy
