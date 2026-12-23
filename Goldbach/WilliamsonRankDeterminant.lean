import Mathlib

/-! Finite algebra for rank averaging and the upper-sieve determinant. -/
namespace WilliamsonRankDeterminant

/-- The same Fourier frequency is used on both sides. -/
theorem determinant_dvd (D d q r k y a b : ℤ)
    (h₁ : d*r = k + q*a) (h₂ : D*r = y + q*b) :
    q ∣ D*k - d*y := by
  refine ⟨d*b-D*a, ?_⟩
  linear_combination d*h₂ - D*h₁

theorem zero_cost (g d D q H t : ℝ)
    (hg : 0 < g) (hd : 0 < d) (hD : 0 < D) (hh : 0 < H) (ht : 0 < t) :
    1 / ((d / g) * t) * (q / (H * ((D / g) * t))) =
      g^2*q / (d*D*H*t^2) := by
  field_simp
  <;> ring

theorem arc_square (m D H R : ℝ) (hd : 0 < D) (hh : 0 < H) (hr : 0 < R) :
    (R^2/H) * (1 + R^2/(D*H)) * (D*m) / R^2 =
    m * (D/H + R^2/H^2) := by
  field_simp
  <;> ring

theorem sieve_slack (h t slack level : ℝ)
    (hh : 0 < h) (hh' : h < 1/2)
    (hs : 0 < slack) (hs' : slack < h/2)
    (ht : 1/2+h-slack ≤ t) (ht' : t ≤ 1)
    (he : level = 1+h-t-slack) :
    0 < level ∧ level ≤ 1/2 ∧ level < t ∧
    t + level - h = 1 - slack ∧ 2*t + level - h - 1 ≤ 1 - slack := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem mass_transfer (total low top powers w : ℝ)
    (ht : 5/3 - 1/100000 ≤ total)
    (hl : low ≤ 829/1000 + 1/100000)
    (hh : top ≤ 5/3 - 829/1000 - 56/100000 + 1/100000)
    (hp : powers ≤ 1/100000)
    (hs : total ≤ low + top + powers + 2*w) :
    1/4000 ≤ w := by
  linarith

#print axioms determinant_dvd
#print axioms zero_cost
#print axioms arc_square
#print axioms sieve_slack
#print axioms mass_transfer
end WilliamsonRankDeterminant
