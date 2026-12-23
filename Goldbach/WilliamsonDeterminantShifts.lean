import Mathlib

/-! Scalar tests for the near-endpoint determinant shifts. -/
namespace WilliamsonDeterminantShifts

theorem period_identity (B M U J d z : ℝ)
    (hb : 0 < B) (hm : 0 < M) (hu : 0 < U)
    (hj : 0 < J) (hd : 0 < d) :
    B * U / M * (z/J) * ((d * (M/d))/U^2) = B * z/(U*J) := by
  field_simp
  <;> ring

theorem multiplicity_cost (R H g U : ℝ)
    (hr : 0 < R) (hg : 1 ≤ g) (hh : 0 ≤ H) (hu : U ≤ R * H / g) :
    U * (1 + H*g/R) ≤ R*H + H^2 := by
  have hp : 0 < g := by linarith
  have ha : U*g ≤ R*H := (le_div_iff₀ hp).mp hu
  have h1 : U ≤ R*H := le_trans hu (div_le_self (mul_nonneg hr.le hh) hg)
  have h2 : U*(H*g/R) ≤ H^2 := by
    rw [← mul_div_assoc, div_le_iff₀ hr]
    nlinarith [mul_le_mul_of_nonneg_right ha hh]
  linarith

theorem endpoint_margins (K t eta xi L D rho sig U J E : ℝ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 168/100)
    (ht : 9045/10000 ≤ t) (ht' : t ≤ 1)
    (he : 0 ≤ eta) (he' : eta ≤ 1/100000)
    (hx : xi = eta/10)
    (hd : D = 34/10000 + (t - 91/100)/20)
    (hl : L = 1-K/6-t/2+D)
    (hs : sig = 1-t-eta) (hr : rho = L-sig)
    (hu : U = L+rho+t-1+xi)
    (hj : J = K+U-2*t)
    (hg : E = 6*D + 30/1000000) :
    L + 2*E < U ∧ rho + 4*E < U ∧
    K - t + 14*E < 3*U ∧ U + 2*E < K - t ∧ E < J := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

#print axioms period_identity
#print axioms multiplicity_cost
#print axioms endpoint_margins
end WilliamsonDeterminantShifts
