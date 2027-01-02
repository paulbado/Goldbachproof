import Mathlib
namespace Goldbach.M23GlobalBands

def expList (a b s h u t d : ℚ) : List ℚ :=
  [1+s-h, s+(b+h)/2+(1-d)*(2*u-1/2),2*s+3/2-a/2,
   (b+h)/2+s*(1+t)/2,7/8+s*(5-t)/4,1-u/2+s,
   5/4-a/4+5*s/4,3/4+5*s/4,1/2+s]
def margin (a s d : ℚ) := a-1+d-2/s*(d+d^2/(2*(1-d)))
def validBand (a b s h u t d : ℚ) : Prop :=
  (∀ e ∈ expList a b s h u t d, e < 1) ∧
  0 < 2*(1-d)-b-h ∧ 0 < a-s-3/2 ∧
  15/10000 < margin a s d ∧ (1-2*d)/a ≤ 13773/25000

theorem band1 : validBand (5/3) (167/100) (1184/10000) (1185/10000)
    (237/1000) (782/1000) (409/10000) := by
  norm_num [validBand,expList,margin] <;> aesop
theorem band2 : validBand (167/100) (168/100) (117/1000) (1171/10000)
    (236/1000) (731/1000) (405/10000) := by
  norm_num [validBand,expList,margin] <;> aesop
theorem band3 : validBand (168/100) (170/100) (1141/10000) (1142/10000)
    (230/1000) (623/1000) (40/1000) := by
  norm_num [validBand,expList,margin] <;> aesop
theorem band4 : validBand (170/100) (174/100) (1084/10000) (1085/10000)
    (218/1000) (393/1000) (39/1000) := by
  norm_num [validBand,expList,margin] <;> aesop
theorem band5 : validBand (174/100) (178/100) (1027/10000) (1028/10000)
    (207/1000) (137/1000) (385/10000) := by
  norm_num [validBand,expList,margin] <;> aesop
theorem near_square : (100/183 : ℚ) < 13773/25000 := by norm_num
#print axioms band1
#print axioms band2
#print axioms band3
#print axioms band4
#print axioms band5
#print axioms near_square
end Goldbach.M23GlobalBands
