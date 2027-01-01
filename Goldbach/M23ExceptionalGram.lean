import Mathlib
open scoped BigOperators

namespace Goldbach.M23ExceptionalGram

/-- A rational-threshold substitute for the fractional-exponent Hölder step.
It applies to the actual finite exceptional spectrum, with arbitrary real
nonnegative amplitudes. No cardinality bound is required at this interface. -/
theorem threshold_pointwise (u v s t : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hus : u ≤ s) (ht : 0 < t) :
    t^4 * (u^2 * v^2) ≤ t^6 * u^2 + s^2 * v^6 := by
  by_cases h : v ≤ t
  · have hvs : v^2 ≤ t^2 := by gcongr
    calc
      t^4 * (u^2 * v^2) ≤ t^4 * (u^2 * t^2) := by gcongr
      _ = t^6 * u^2 := by ring
      _ ≤ t^6 * u^2 + s^2 * v^6 := le_add_of_nonneg_right (by positivity)
  · have htv : t ≤ v := le_of_lt (lt_of_not_ge h)
    have hts : t^4 ≤ v^4 := by gcongr
    have hus2 : u^2 ≤ s^2 := by gcongr
    calc
      t^4 * (u^2 * v^2) ≤ v^4 * (s^2 * v^2) := by gcongr
      _ = s^2 * v^6 := by ring
      _ ≤ t^6 * u^2 + s^2 * v^6 := le_add_of_nonneg_left (by positivity)

/-- Sum the pointwise estimate using the actual second and sixth moment
hypotheses. This is a proved implication, not an assertion of either analytic
moment estimate. -/
theorem threshold_gram {ι : Type*} (E : Finset ι) (u v : ι → ℝ)
    (s t A B : ℝ) (ht : 0 < t)
    (hu : ∀ i ∈ E, 0 ≤ u i) (hv : ∀ i ∈ E, 0 ≤ v i)
    (hus : ∀ i ∈ E, u i ≤ s)
    (hA : (∑ i ∈ E, u i ^ 2) ≤ A)
    (hB : (∑ i ∈ E, v i ^ 6) ≤ B) :
    (∑ i ∈ E, u i ^ 2 * v i ^ 2) ≤ (t^6 * A + s^2 * B) / t^4 := by
  apply (le_div_iff₀ (by positivity : 0 < t^4)).2
  rw [mul_comm (∑ i ∈ E, u i ^ 2 * v i ^ 2), Finset.mul_sum]
  calc
    (∑ i ∈ E, t^4 * (u i ^ 2 * v i ^ 2))
        ≤ ∑ i ∈ E, (t^6 * u i ^ 2 + s^2 * v i ^ 6) :=
      Finset.sum_le_sum (fun i hi => threshold_pointwise (u i) (v i) s t
        (hu i hi) (hv i hi) (hus i hi) ht)
    _ = t^6 * (∑ i ∈ E, u i ^ 2) + s^2 * (∑ i ∈ E, v i ^ 6) := by
      rw [Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum]
    _ ≤ t^6 * A + s^2 * B := by gcongr

end Goldbach.M23ExceptionalGram
#print axioms Goldbach.M23ExceptionalGram.threshold_pointwise
#print axioms Goldbach.M23ExceptionalGram.threshold_gram
