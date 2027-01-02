import Mathlib
open scoped BigOperators
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
namespace Goldbach.M23MarkedFibres

/-- Delete fibres with marked fraction below eta without discarding the entire mass. -/
theorem mark_fraction_deletion {ι : Type*} (Q : Finset ι)
    (a t n b : ι → ℝ) (η : ℝ)
    (hη : 0 ≤ η)
    (ht : ∀ i ∈ Q, 0 ≤ t i)
    (hn : ∀ i ∈ Q, 0 ≤ n i)
    (ha : ∀ i ∈ Q, a i ≤ t i * b i) :
    (∑ i ∈ Q, a i) - η * (∑ i ∈ Q, t i*n i) ≤
      ∑ i ∈ Q.filter (fun i => η*n i ≤ b i), a i := by
  classical
  have hp : ∀ i ∈ Q, a i ≤
      (if η*n i ≤ b i then a i else 0) + η*(t i*n i) := by
    intro i hi
    split_ifs with h
    · linarith [mul_nonneg hη (mul_nonneg (ht i hi) (hn i hi))]
    · have hb := mul_le_mul_of_nonneg_left (le_of_lt (lt_of_not_ge h)) (ht i hi)
      calc
        a i ≤ t i*b i := ha i hi
        _ ≤ t i*(η*n i) := hb
        _ = 0 + η*(t i*n i) := by ring
  have hs := Finset.sum_le_sum hp
  rw [Finset.sum_add_distrib, ← Finset.mul_sum] at hs
  rw [Finset.sum_filter]
  linarith

/-- A fibre with many marked rows, at least eta times its occupancy, must
have many distinct marked divisors if each divisor has the odd-spacing cap. -/
theorem marked_divisor_floor
    (P q D m c η n b k : ℝ)
    (hP : 0 < P) (hq : 0 < q) (hD : 0 < D) (hk : 0 ≤ k)
    (hη : 0 ≤ η) (hqd : q*D ≤ P)
    (hn : c*m/q ≤ n) (hb : η*n ≤ b)
    (hpack : b ≤ k*(1 + P/(2*q*D))) :
    (2/3)*η*c*m*D/P ≤ k := by
  have hqD : 0 < q*D := mul_pos hq hD
  have hratio : (1:ℝ) ≤ P/(q*D) := (le_div_iff₀ hqD).mpr (by simpa using hqd)
  have hhalf : P/(2*q*D) = P/(q*D)/2 := by ring
  have hcap : 1 + P/(2*q*D) ≤ (3/2)*(P/(q*D)) := by
    rw [hhalf]
    linarith
  have hchain : η*(c*m/q) ≤ k*((3/2)*(P/(q*D))) :=
    (mul_le_mul_of_nonneg_left hn hη).trans (hb.trans
      (hpack.trans (mul_le_mul_of_nonneg_left hcap hk)))
  have hscaled := mul_le_mul_of_nonneg_right hchain (le_of_lt hqD)
  have hleft : η*(c*m/q)*(q*D) = η*c*m*D := by
    field_simp [ne_of_gt hq] <;> ring
  have hright : k*((3/2)*(P/(q*D)))*(q*D) = k*(3/2)*P := by
    field_simp [ne_of_gt hq,ne_of_gt hD] <;> ring
  rw [hleft, hright] at hscaled
  apply (div_le_iff₀ hP).mpr
  nlinarith

/-- Exact rational certificate for the remaining weighted mass after
the five upper-budget deletions. Logarithmic estimates are separate. -/
def logUpper (u : ℚ) : ℚ :=
  (∑ k ∈ Finset.range 16, u^(k+1)/((k+1 : ℕ) : ℚ)) +
  u^17/(17*(1-u))

theorem band65_margin :
    (197/300:ℚ) + (51/50)*(13/20-1/2) -
      2*logUpper (3/10) -
      (500/29)*logUpper (1/500) -
      (84/25)*logUpper (1/250) -
      (42/25)*(1/2000000)/(1/500) - (42/25)*(1/100) >
      31/1000 := by norm_num [logUpper, Finset.sum_range_succ]

theorem band63_margin :
    (197/300:ℚ) + (51/50)*(63/100-1/2) -
      2*logUpper (13/50) -
      (500/29)*logUpper (1/200) -
      (84/25)*logUpper (1/100) -
      (42/25)*(1/100000)/(1/200) - (42/25)*(1/100) >
      46/1000 := by norm_num [logUpper, Finset.sum_range_succ]

#print axioms mark_fraction_deletion
#print axioms marked_divisor_floor
#print axioms band65_margin
#print axioms band63_margin
end Goldbach.M23MarkedFibres
