import Mathlib

/-! Scalar checks only for the AP3 extension. -/
namespace WilliamsonWideTriple

theorem giant_pairs (K V t u z g₁ g₂ g₃ : ℝ) (hu : t ≤ u) (hz : u ≤ z)
    (hS : t+u+z ≤ K) (hK : K ≤ 7/4) (hV : V ≤ K-1+1/1000)
    (h₁ : K-V-u < g₁) (h₂ : K-V-t < g₂) (h₃ : K-V-t < g₃) :
    V < g₁+g₂ ∧ V < g₁+g₃ ∧ V < g₂+g₃ ∧ 2/5 < g₃ := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem residual (K V a b c : ℝ) (hK : K ≤ 7/4) (hV : V ≤ K-1+1/1000)
    (h₁ : K-V < a+b) (h₂ : K-V < a+c) (h₃ : K-V < b+c) :
    K-a-b-c < 26/100 := by linarith

theorem packet (d X Y M p W pre : ℝ)
    (hd : 0 < d) (hp : 1/2+d ≤ p) (hother : p+1+2*d ≤ X+Y)
    (hM : Y+M < W) (hw : W ≤ 15/16+d/100)
    (hpart : p+M ≤ Y ∨ X ≤ p+M) (hpre : pre < W-Y) :
    pre+M < 7/16-d/2 := by
  rcases hpart with h | h <;> linarith

theorem active_one (d v a x y : ℝ)
    (hd : 0 < d) (hv : v ≤ 3/4+d/1000)
    (ha : a ≤ 7/16-d/2) (hx : 9/16+d/3 ≤ x)
    (he : x+y+a = 1+v) :
    (2*v-x-y)+v/2-x < -d/2 := by linarith

theorem active_two (d v a x y : ℝ)
    (hd : 0 < d) (hv : v ≤ 3/4+d/1000)
    (ha : a ≤ 7/16-d/2) (he : x+y+a = 1+v) :
    3*(2*v-x-y)+v-x-y < -d := by linarith

theorem boundary (K z : ℝ) (hk : K ≤ 7/4) (hz : K-1/500 ≤ 3*z) :
    3/2*(K-1+1/1000)-(K-1/500)/2-z/2 < -(37/1000) := by linarith

#print axioms giant_pairs
#print axioms residual
#print axioms packet
#print axioms active_one
#print axioms active_two
#print axioms boundary
end WilliamsonWideTriple
