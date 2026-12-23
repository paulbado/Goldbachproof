import Mathlib

/-! Finite exponent and budget checks. The analytic estimates are separate. -/
namespace WilliamsonLocalScatter

noncomputable def cost (a v z : ℝ) : ℝ :=
  let x := 3*(1-v)/2
  a + 2*(v-a)/z + 6*(x - x^2/2 + x^3/3)

def Admissible (m b a v u z : ℝ) : Prop :=
  2*a < 1+m ∧ 6*u < 5-5/3-2*v ∧ z+v < 5/3 ∧
  v+b-m-u < 1 ∧ v+z-m < 1 ∧ 5/3+b-m < 2 ∧ 5/3+2*z-m < 2 ∧
  cost a v z < 83/50

theorem window :
    Admissible (71/100) 1 (8549/10000) (9488/10000) (239/1000) (521/1000) := by
  norm_num [Admissible, cost]

theorem middle :
    Admissible (66/100) (92/100) (8299/10000) (971/1000) (2315/10000) (496/1000) := by
  norm_num [Admissible, cost]

theorem short_window :
    Admissible (60/100) (82/100) (7999/10000) 1 (221/1000) (466/1000) := by
  norm_num [Admissible, cost]

theorem four_terms {m b a v u z t w : ℝ} (ok : Admissible m b a v u z)
    (ht : t ≤ v) (hw : u ≤ w) (hz : w ≤ z) :
    1+t+b-m-w < 2 ∧ 1+t+w-m < 2 ∧
    5/3+b-m < 2 ∧ 5/3+2*w-m < 2 := by
  rcases ok with ⟨_, _, _, h₁, h₂, h₃, h₄, _⟩
  constructor
  · linarith
  constructor
  · linarith
  exact ⟨h₃, by linarith⟩

theorem sample_bound (T U H M Q X : ℝ) (hu : 0 < U) (hh : 0 < H)
    (hm : 0 < M) (hq : 0 < Q) (hx : 0 < X) :
    (1/H)^2 * Q*U * ((X/(U*Q))*(H+Q^2/X)) * (H*(T+U^2)/M) =
    (T+U^2)/M * (Q^2/H + X) := by
  field_simp
  ring

#print axioms window
#print axioms middle
#print axioms short_window
#print axioms four_terms
#print axioms sample_bound
end WilliamsonLocalScatter

namespace WilliamsonRatioPaths

theorem split_exponents (c d j k : ℝ) (hc : d*c < k)
    (hj : d*j ≤ d*c-c/2) : c + d*j-k < c/2 := by
  linarith

theorem path_min (x y z t : ℝ) (hz : 0 ≤ z) (ht : 0 ≤ t)
    (hp : x*y ≤ t^2) : min x (y+z) ≤ t+z := by
  by_contra h
  have hlt := lt_of_not_ge h
  have hx : t < x := by linarith [min_le_left x (y+z)]
  have hy : t < y := by linarith [min_le_right x (y+z)]
  nlinarith [mul_pos (sub_pos.mpr hx) (sub_pos.mpr hy),
    mul_nonneg ht (sub_pos.mpr hx).le, mul_nonneg ht (sub_pos.mpr hy).le]

theorem survivor (C V : ℝ) (hc : C ≤ 1651282/1000000)
    (hm : 5/3 ≤ C + 1/5000 + 5/3*V) : 9/1000 < V := by linarith

#print axioms split_exponents
#print axioms path_min
#print axioms survivor
end WilliamsonRatioPaths
