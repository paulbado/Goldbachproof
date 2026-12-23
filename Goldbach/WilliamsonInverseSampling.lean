import Mathlib

/-! Scalar inequalities in the inverse sampling and occupancy argument. -/
namespace WilliamsonInverseSampling

theorem inverse_exponents (w t z r : ℝ) (hw : w ≤ z) (hz : z ≤ 1/2)
    (ht : 8249/10000 ≤ t) (hr : 51/100 ≤ r) (hr' : r ≤ 661/1000)
    (hv : z ≤ 4/3 + 3*r - 3*t - 3/10000) :
    let δ := 2/3 - r + 1/20000
    let Y := 5/3 - w - t
    let B := t - w
    0 < δ ∧ 3*δ < 2*Y - B ∧ 2*δ < B ∧
      1 + 5/3 - δ - r < 2 ∧ w < r := by
  dsimp
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem collision_exponents (w z f r t : ℝ)
    (hw : w ≤ z) (ht : t < 1) (hf : r ≤ f) (hz : z < f)
    (h₁ : 2*z < 1/3+f) (h₂ : z+r < 1/3+f) :
    1+t+w-f < 2 ∧ 1+t+r-f < 2 ∧ 5/3+2*w-f < 2 ∧ 5/3+w+r-f < 2 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem occupancy (C F D G E : ℝ) (hD : 0 < D) (hG : 0 < G)
    (hF : 0 < F) (hC : 0 ≤ C) (hE : 0 ≤ E) :
    min (D/G) (C*G/(F*D) + E) ≤ Real.sqrt (C/F) + E := by
  have hx : 0 < D/G := div_pos hD hG
  have hid : (D/G) * (C*G/(F*D)) = C/F := by
    field_simp
  have hs := Real.sq_sqrt (div_nonneg hC hF.le)
  have hp := Real.sqrt_nonneg (C/F)
  by_cases h : D/G ≤ Real.sqrt (C/F)
  · exact le_trans (min_le_left _ _) (by linarith)
  · apply le_trans (min_le_right _ _)
    have hq : C*G/(F*D) ≤ Real.sqrt (C/F) := by
      by_contra! hbad
      have hprod := mul_lt_mul_of_pos_left hbad hx
      have hx2 : Real.sqrt (C/F) < D/G := lt_of_not_ge h
      have hh := mul_le_mul_of_nonneg_right hx2.le hp
      nlinarith
    linarith

#print axioms inverse_exponents
#print axioms collision_exponents
#print axioms occupancy
end WilliamsonInverseSampling
