import Mathlib

/-! Deterministic algebraic part of the sparse-height collision estimate.
The analytic energy and actual-row discrepancy bounds are NOT asserted here. -/
set_option autoImplicit false
namespace WilliamsonMurII

theorem sparse_collision_absorb {e δ A D C : ℝ}
    (he : 0 ≤ e) (hA : 0 ≤ A) (hD : 0 ≤ D)
    (hineq : δ^2 * e^2 ≤ A * (e * D + C * e^2))
    (habs : 2 * A * C ≤ δ^2) :
    δ^2 * e ≤ 2 * A * D := by
  by_cases hz : e = 0
  · rw [hz, mul_zero]
    positivity
  have hp : 0 < e := lt_of_le_of_ne he (Ne.symm hz)
  have hc : δ^2 * e ≤ A * (D + C * e) := by
    by_contra hn
    have hlt : A * (D + C * e) < δ^2 * e := lt_of_not_ge hn
    have ht := mul_lt_mul_of_pos_right hlt hp
    have hleft : A * (D + C * e) * e = A * (e * D + C * e^2) := by ring
    have hright : δ^2 * e * e = δ^2 * e^2 := by ring
    rw [hleft, hright] at ht
    exact (not_lt_of_ge hineq) ht
  have hm := mul_le_mul_of_nonneg_right habs he
  nlinarith only [hc, hm]

/-- An integer exceptional count must be zero once the diagonal is strictly
smaller than the squared discrepancy and the off-diagonal can be absorbed. -/
theorem sparse_collision_empty {n : ℕ} {δ A D C : ℝ}
    (hA : 0 ≤ A) (hD : 0 ≤ D)
    (hineq : δ^2 * (n : ℝ)^2 ≤ A * ((n : ℝ) * D + C * (n : ℝ)^2))
    (habs : 2 * A * C ≤ δ^2) (hsmall : 2 * A * D < δ^2) :
    n = 0 := by
  have hb := sparse_collision_absorb (e := (n : ℝ)) (by positivity) hA hD hineq habs
  by_contra hn
  have hn' : (1 : ℝ) ≤ (n : ℝ) := by
    exact_mod_cast (show 1 ≤ n by omega)
  have hh := mul_le_mul_of_nonneg_left hn' (sq_nonneg δ)
  rw [mul_one] at hh
  exact (not_lt_of_ge (hh.trans hb)) hsmall

#print axioms sparse_collision_absorb
#print axioms sparse_collision_empty
end WilliamsonMurII
