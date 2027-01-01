import Mathlib
open scoped BigOperators
namespace Goldbach.M23MajorArcGram

theorem mobile_quotient_congruence (q r U V u z w : ℤ)
    (hu : u = 1 + q*z) (h : U-u*V = q*r*w) :
    U-V = q*(V*z+r*w) := by
  calc
    U-V = (U-u*V)+(u-1)*V := by ring
    _ = _ := by rw [h,hu]; ring

theorem four_cycle_identity (N i1 i2 i3 i4 d a b c e : ℤ)
    (h1 : N-i1=d*a*c) (h2 : N-i2=d*a*e)
    (h3 : N-i3=d*b*e) (h4 : N-i4=d*b*c) :
    (N-i1)*(N-i3) = (N-i2)*(N-i4) := by
  rw [h1,h2,h3,h4]
  ring

theorem four_cycle_sum_diff (N i1 i2 i3 i4 d a b c e : ℤ)
    (h1 : N-i1=d*a*c) (h2 : N-i2=d*a*e)
    (h3 : N-i3=d*b*e) (h4 : N-i4=d*b*c) :
    i2+i4-i1-i3 = d*(a-b)*(c-e) := by
  calc
    _ = (N-i1)+(N-i3)-(N-i2)-(N-i4) := by ring
    _ = _ := by rw [h1,h2,h3,h4]; ring
theorem rank_one_kernel_square {ι : Type*} [Fintype ι]
    (a b : ι → ℂ) (h : ∀ k, a k * b k = 1) (i j : ι) :
    (∑ k, (a i * b k) * (a k * b j)) =
      (Fintype.card ι : ℂ) * (a i * b j) := by
  classical
  calc
    _ = ∑ k : ι, a i * b j := by
      apply Finset.sum_congr rfl
      intro k _
      calc
        _ = (a i * b j) * (a k * b k) := by ring
        _ = _ := by rw [h k, mul_one]
    _ = _ := by simp [nsmul_eq_mul]

end Goldbach.M23MajorArcGram
#print axioms Goldbach.M23MajorArcGram.mobile_quotient_congruence
#print axioms Goldbach.M23MajorArcGram.four_cycle_identity
#print axioms Goldbach.M23MajorArcGram.four_cycle_sum_diff
#print axioms Goldbach.M23MajorArcGram.rank_one_kernel_square
