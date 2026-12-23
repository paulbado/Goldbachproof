import Mathlib

/-! Finite algebra for the signed dual-frequency argument. -/
namespace WilliamsonDualShifts

theorem two_cauchy (K t lam rho sig xi eta delta jmax a e : ℝ)
    (hl : lam = 1 - K/6 - t/2 + delta)
    (hs : sig = 1 - t - eta)
    (hr : rho = lam - sig)
    (hj : jmax = K + lam + rho - 1 - t + xi)
    (hg : 6*delta + eta + 5*xi + 15/1000000 ≤ a + e) :
    lam + xi + 3*t/4 + (jmax - a)/4 - e/4 ≤ 1 - 15/4000000 := by
  linarith

theorem shift_product (B Q m s t J : ℝ)
    (hq : 0 < Q) (hm : 0 < m) (hs : 0 < s) (ht : 0 < t)
    (hj : J = B / Q^2) (hb : 0 < B) :
    (B/(m*Q)) * (1/s - 1/t) * (s*t*m) / J^3 = Q*(t-s)/J^2 := by
  rw [hj]
  field_simp
  <;> ring

theorem central_cell (K t lam rho sig J E : ℝ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 168/100)
    (ht : 72/100 ≤ t) (ht' : t ≤ 74/100)
    (hl : lam = 1 - K/6 - t/2 + 2750/1000000)
    (hs : sig = 1 - t - 1/100000)
    (hr : rho = lam - sig)
    (hj : J = K + lam + rho - 1 - t + 1/1000000)
    (he : E = (6*2750+30)/1000000) :
    sig + 4*E < J ∧ 2*rho + 8*E < J ∧
    30*E < 4*J - 1 + 1/100000 ∧
    2*E < 1 - 1/100000 - E/4 - 2*J := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem absorb_loss (J E a e cost : ℝ)
    (ha : 0 ≤ a) (he : e = E - a) (hc : 1 ≤ cost)
    (h : cost * E < J) : cost * e < J - a := by
  rw [he, mul_sub]
  linarith [mul_nonneg (sub_nonneg.mpr hc) ha]

#print axioms two_cauchy
#print axioms shift_product
#print axioms central_cell
#print axioms absorb_loss
end WilliamsonDualShifts
