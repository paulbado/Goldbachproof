import Mathlib

namespace Goldbach.M23HT3Margins

/-- Exponent margin in the high-long-side hybrid character Cauchy bound. -/
theorem high_hybrid (K t a D H : ℚ)
    (ha : 0 ≤ a) (hD : 0 ≤ D)
    (hsmall : 1/10000000000 ≤ a+D)
    (hlevel : a+D ≤ 1-K/2-2/100000)
    (hT : K-1+2/100000 ≤ t) (ht : t ≤ 914/1000)
    (hH : H = K-1+1/100000) :
    -a-D+(max (2*a+H-K+t+D) 0 + max (2*a+H-t) 0)/2
      ≤ -(1/10000000000 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

/-- Exponent after eliminating the joint AC amplitude strata. -/
theorem block_gram_margin (K u t D H w : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hu : 1/2 ≤ u) (ht : t ≤ 8165/10000)
    (hs : u+t ≤ 1414/1000) (hD : D ≤ 1/10000000000)
    (hH : H = K-1+1/100000) (hw : w = K-u-t-D) :
    H-2*u+2*max (H-2*w) 0 + max (H-u) 0 + 3/5000
      ≤ -(1/10 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

/-- Direct low-long-side bound before the stronger family Gram step. -/
theorem direct_low (K u t a D h : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hS : 1295/1000 ≤ u+t) (hut : u ≤ t)
    (ht : t ≤ K-1+2/100000)
    (hh : 3/20 ≤ h) (hh' : h ≤ K-1+1/100000)
    (ha : 0 ≤ a) (hD : 0 ≤ D)
    (hlev : a+D ≤ 7/9-4*K/9-7/(9*100000)-1/100000) :
    -a-D-min (h/6) ((K-u-t-D-a)/2-h/6)
      +(max (2*a+h-u) 0 + max (2*a+h-t) 0)/2
      ≤ -(1/100000 : ℚ) := by
  simp only [min_def, max_def]
  split_ifs <;> linarith

/-- Four hybrid moment constraints in the family-Gram branch.
This establishes the scalar exponent, not the analytic moments. -/
theorem family_gram_margin (K u t a D H w : ℚ)
    (hk : 5/3 ≤ K) (hk' : K ≤ 42/25)
    (hS : 1295/1000 ≤ u+t) (hut : u ≤ t)
    (ht : t ≤ K-1+2/100000)
    (ha : 0 ≤ a) (hD : 0 ≤ D)
    (hlev : a+D ≤ (9-5*K)/8-9/(4*100000))
    (hH : H = K-1+1/100000) (hw : w = K-u-t-D) :
    -a-D + max (2*a+H-u) 0/2 + max (2*a+H-t) 0/8
      + max (2*a+H-2*w) 0/4 + (H-2*t+2*a)/8
      ≤ -(3/800000 : ℚ) := by
  simp only [max_def]
  split_ifs <;> linarith

/-- Absorb the diagonal-excluded term in a Gram block with an explicit
smallness inequality. Valid for arbitrary nonnegative real mass j. -/
theorem block_absorb (j v M eps : ℝ)
    (hj : 0 ≤ j) (he : M*eps ≤ v/2)
    (hgram : j*v ≤ M*(1+j*eps)) :
    j*v ≤ 2*M := by
  have hmul := mul_le_mul_of_nonneg_left he hj
  nlinarith only [hgram, hmul]

end Goldbach.M23HT3Margins

#print axioms Goldbach.M23HT3Margins.high_hybrid
#print axioms Goldbach.M23HT3Margins.block_gram_margin
#print axioms Goldbach.M23HT3Margins.direct_low
#print axioms Goldbach.M23HT3Margins.family_gram_margin
#print axioms Goldbach.M23HT3Margins.block_absorb
