import Mathlib

/-! Scalar and geometric steps in the sparse-height argument. -/
namespace WilliamsonSparseRank

/-- A frequency in an arc around a/d, after multiplication by D and reduction
modulo one, gives only a short interval of possible integer translations. -/
theorem shift_range (D x c w y z j r : ℝ) (hd : 0 ≤ D)
    (hx : |x - c| ≤ w) (hy : |y - z| ≤ r) (he : D*x = j+y) :
    |j - (D*c-z)| ≤ D*w+r := by
  rw [abs_le] at hx hy ⊢
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left hx.1 hd]
  · nlinarith [mul_le_mul_of_nonneg_left hx.2 hd]

theorem absorb_arcs (d Q D P B : ℝ) (hq : 0 < Q)
    (hd : 0 ≤ d) (hD : P ≤ D) (hb : 0 ≤ B) (h : d*Q ≤ P*B) :
    d ≤ D*B/Q := by
  exact (le_div_iff₀ hq).mpr (le_trans h (mul_le_mul_of_nonneg_right hD hb))

theorem cauchy_cost (Q B D T M : ℝ) (hq : 0 < Q) (hb : 0 < B)
    (hd : 0 < D) (ht : 0 < T) (hm : 0 < M) :
    (Q*B)/B^2 * (D*B/Q * (1+Q^2/(D*T)) * (T/M)) = (D*T+Q^2)/M := by
  field_simp
  <;> ring

theorem exponent_gap : (658:ℝ)/1000 + 13/1500 = 2/3 := by norm_num

theorem incompatible (K C V : ℝ) (hk : 5/3 ≤ K) (hk' : K ≤ 21/10)
    (hc : C + 48/100000 ≤ K)
    (hv : V ≤ 1/5000)
    (hm : K ≤ C + 1/20000 + K*V) : False := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hv) (show 0 ≤ K by linarith)]

#print axioms shift_range
#print axioms absorb_arcs
#print axioms cauchy_cost
#print axioms exponent_gap
#print axioms incompatible
end WilliamsonSparseRank
