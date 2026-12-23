import Mathlib

/-! Scalar checks for the pair sieve. No analytic statements are assumed here. -/
namespace WilliamsonWidePair

theorem crossing (v t e a b : ℝ) (hv : v ≤ 5/7) (ht : 1/2 ≤ t)
    (he : e ≤ 1/10000) (ha : a < v+3*e-t) (hb : b ≤ a) :
    t+a+b < 1-3*e := by linarith

theorem five (K : ℝ) (hK : 5/3 < K) :
    2*(K/5) < K-1 ∧ 1 < 3*(K/5) := by constructor <;> linarith

theorem localized (v x a : ℝ) :
    v-2*a+(v-x)/2+v/2-x = (4*v-3*x-4*a)/2 := by ring

theorem packet (v X Y b e : ℝ) (hv : v ≤ 5/7) (he : e ≤ 1/10000)
    (hX : 1-v/4-10*e < X) (hY : Y < v+3*e)
    (hu : X < 5*v/4+10*e) (hl : 2*(X-Y) ≤ b) (hb : 2*b ≤ X) :
    5*v/4+10*e ≤ Y+b ∧ b < 45/100 ∧ 60/100 < Y ∧
    54/100 < 1+v-Y-b := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem resonance (v X Y M b e : ℝ) (hv : v ≤ 5/7) (he : 0 < e)
    (hs : X+Y+b = 1+v) (hm : X ≤ 3*M)
    (h₁ : 3*Y+4*b ≤ 4*v+100*e)
    (h₂ : 3*Y+4*M ≤ 4*v+100*e)
    (h₃ : 3*X+M ≤ 4*v+100*e) :
    2/7-1000*e < b ∧ b < 2/7+1000*e := by
  constructor <;> linarith

theorem joint (v a x y : ℝ) (hv : v ≤ 5/7+1/10000)
    (ha : a ≤ 45/100) (hx : 54/100 ≤ x) (hs : 1+v ≤ x+y+a) :
    3*v/2-2*x < -(1/200) ∧
    2*v-x-y+v/2-x < -(1/200) ∧
    3*(2*v-x-y)+v-x-y < -(1/200) := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

#print axioms crossing
#print axioms five
#print axioms localized
#print axioms packet
#print axioms resonance
#print axioms joint
end WilliamsonWidePair
