import Mathlib
open scoped BigOperators

namespace Goldbach.M23HighCore

/-- Uniform high-family exponent, including small positive cutoff kappa. -/
theorem hybrid (K u t a D H L kappa : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hs : 1414/1000 ≤ u+t) (hut : u ≤ t)
    (ht : t ≤ 49999/50000) (ha : 0 ≤ a) (hD : 0 ≤ D)
    (hκ : kappa ≤ 1/1000000)
    (hsmall : kappa ≤ a+D) (hlev : a+D ≤ L)
    (hL : L ≤ 1-K/2-2/1000000) (hH : H = K-1+1/1000000) :
    -a-D+(max (2*a+H-K+t+D) 0 + max (2*a+H-t) 0)/2
      ≤ -kappa := by
  simp only [max_def]
  split_ifs <;> linarith

/-- Balanced high-product branch after the amplitude elimination. -/
theorem balanced (K u t D H w eta : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hu : 1/2 ≤ u) (huH : u ≤ H) (ht : t ≤ 8165/10000)
    (hD : D ≤ 1/(10^36)) (hη : eta ≤ 1/(10^30))
    (hH : H = K-1+1/1000000) (hw : w = K-u-t-D) :
    H-2*u+2*max (H-2*w) 0 + max (H-u) 0 + 3*eta
      ≤ -(53/1000 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

theorem derivative_margin (K H v a D : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hH : H = K-1+1/1000000) (hv : 1/100 ≤ v)
    (hsmall : a+D ≤ 1/(10^36)) :
    (H/80-v+a+D)/(2^78) ≤ -(2/(10^29) : ℚ) := by
  norm_num at *
  linarith

theorem derivative_second : (1/2000 : ℚ)/(80*2^78) > 2/(10^29) := by norm_num

/-- Elementary positive tail bound used for the omitted principal continuum terms. -/
theorem inv_sq_le_telescoping (b : ℝ) (hb : 1 < b) :
    1/b^2 ≤ 1/(b-1)-1/b := by
  have hb0 : 0 < b := by linarith
  have hb1 : 0 < b-1 := by linarith
  have hd : (b-1)*b ≤ b^2 := by nlinarith
  have hh : 1/b^2 ≤ 1/((b-1)*b) :=
    div_le_div_of_nonneg_left (by norm_num) (mul_pos hb1 hb0) hd
  have he : 1/((b-1)*b) = 1/(b-1)-1/b := by
    field_simp [ne_of_gt hb0, ne_of_gt hb1] <;> ring
  rwa [he] at hh

theorem finite_tail (B n : ℕ) (hB : 1 < B) :
    (∑ j ∈ Finset.range n, 1/((B:ℝ)+(j:ℝ))^2) ≤
      1/((B:ℝ)-1)-1/((B:ℝ)+(n:ℝ)-1) := by
  have hBr : (1:ℝ) < (B:ℝ) := by exact_mod_cast hB
  induction n with
  | zero => simp
  | succ n ih =>
      rw [Finset.sum_range_succ, Nat.cast_succ]
      have hEq : (B:ℝ)+((n:ℝ)+1)-1 = (B:ℝ)+(n:ℝ) := by ring
      rw [hEq]
      have hn : 0 ≤ (n:ℝ) := by positivity
      have h := inv_sq_le_telescoping ((B:ℝ)+(n:ℝ)) (by linarith)
      linarith only [ih,h]

end Goldbach.M23HighCore
#print axioms Goldbach.M23HighCore.hybrid
#print axioms Goldbach.M23HighCore.balanced
#print axioms Goldbach.M23HighCore.derivative_margin
#print axioms Goldbach.M23HighCore.derivative_second
#print axioms Goldbach.M23HighCore.inv_sq_le_telescoping
#print axioms Goldbach.M23HighCore.finite_tail
