import Mathlib

/- Scalar inequalities only. No analytic or prime distribution hypothesis. -/
namespace WilliamsonPeriodShifts

theorem completed (K u v : ℝ) (hu : 0 ≤ u) (hK : 5/3 ≤ K)
    (hs : u + 3*v/2 < (3-K)/2) :
    u + v + v/2 + (K-1)/2 < 1 ∧ K-1-v > 0 := by
  constructor <;> linarith

theorem period_shift (K t u v : ℝ) (hK : 9/4 ≤ K)
    (ht : t ≤ 1) (hu : 0 ≤ u) (hs : u + 7*v/3 < (4-K)/3) :
    u + v + (t-u)/2 + (v+K-1)/6 < 1 ∧
    u + v + (t-u) - (v+K-1)/6 < 1 ∧ 3*v < K-t := by
  constructor
  · linarith
  constructor <;> linarith

theorem adaptive :
    (9781/10000 : ℝ) / (294/100) < 3332/10000 ∧
    (34/100 : ℝ) - (2/100)/(294/100) < 3332/10000 ∧
    (9781/10000 : ℝ) / 3 < 3261/10000 ∧
    (9813/10000 : ℝ) / (301/100) < 3261/10000 := by
  norm_num

theorem critical :
    (27 : ℝ) * (1 - (98/100)^2)/2 < 535/1000 ∧
    (9745/10000 : ℝ) + 27*(1-(9745/10000)^2)/2 < 5/3 := by
  norm_num

#print axioms completed
#print axioms period_shift
#print axioms adaptive
#print axioms critical

end WilliamsonPeriodShifts
