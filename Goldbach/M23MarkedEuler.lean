import Mathlib
open scoped BigOperators

namespace Goldbach.M23MarkedEuler

/-- Dirichlet convolution in precisely the divisor-pair index set used by
the low-Mellin principal term. -/
theorem principal_numerator (f : ℕ) :
    (∑ x ∈ f.divisorsAntidiagonal,
        (ArithmeticFunction.moebius x.1 : ℚ) * (x.2 : ℚ)) =
      (f.totient : ℚ) := by
  -- Work over integers first; the pinned mathlib need not have the newer
  -- coefficient-polymorphic convenience lemma.
  have hconv : ArithmeticFunction.moebius *
      (↑ArithmeticFunction.id : ArithmeticFunction ℤ) =
      (↑ArithmeticFunction.totient : ArithmeticFunction ℤ) := by
    first
    | exact?
    | have hnat : ArithmeticFunction.totient * ArithmeticFunction.zeta =
          ArithmeticFunction.id := by exact?
      have h1 := congrArg (fun z : ArithmeticFunction ℕ =>
        (z : ArithmeticFunction ℤ)) hnat
      simp only [ArithmeticFunction.natCoe_mul] at h1
      have h2 : (↑ArithmeticFunction.zeta : ArithmeticFunction ℤ) *
          ArithmeticFunction.moebius = 1 := by exact?
      calc
        ArithmeticFunction.moebius * (↑ArithmeticFunction.id : ArithmeticFunction ℤ)
            = ArithmeticFunction.moebius *
                ((↑ArithmeticFunction.totient : ArithmeticFunction ℤ) *
                 (↑ArithmeticFunction.zeta : ArithmeticFunction ℤ)) := by rw [h1]
        _ = (↑ArithmeticFunction.totient : ArithmeticFunction ℤ) *
            ((↑ArithmeticFunction.zeta : ArithmeticFunction ℤ) *
              ArithmeticFunction.moebius) := by ac_rfl
        _ = (↑ArithmeticFunction.totient : ArithmeticFunction ℤ) := by rw [h2, mul_one]
  have h := congrArg (fun z : ArithmeticFunction ℤ => z f) hconv
  have hi : (∑ x ∈ f.divisorsAntidiagonal,
      ArithmeticFunction.moebius x.1 * (x.2 : ℤ)) =
      (f.totient : ℤ) := by
    simpa [ArithmeticFunction.mul_apply] using h
  exact_mod_cast hi

/-- Exact Euler factor for all positive moduli, not only squarefree moduli. -/
theorem principal_euler (f : ℕ) (hf : f ≠ 0) :
    (∑ x ∈ f.divisorsAntidiagonal,
        (ArithmeticFunction.moebius x.1 : ℚ) / (x.1 : ℚ)) =
      (f.totient : ℚ) / (f : ℚ) := by
  have hfn : (f : ℚ) ≠ 0 := by exact_mod_cast hf
  rw [← principal_numerator f, Finset.sum_div]
  apply Finset.sum_congr rfl
  intro x hx
  have hp : x.1 * x.2 = f := (Nat.mem_divisorsAntidiagonal.mp hx).1
  have hx1 : x.1 ≠ 0 := by
    intro hz
    apply hf
    simpa [hz] using hp.symm
  have hxq : (x.1 : ℚ) ≠ 0 := by exact_mod_cast hx1
  have hpq : (x.1 : ℚ) * (x.2 : ℚ) = (f : ℚ) := by exact_mod_cast hp
  apply (div_eq_div_iff hxq hfn).2
  rw [← hpq]
  ring

/-- The principal density is 1/(gp f) = 1/(dp) when d=gf.
There is no coprimality assumption on g and f. -/
theorem marked_density (f : ℕ) (g p : ℚ)
    (hf : 0 < f) (hg : g ≠ 0) (hp : p ≠ 0) :
    (∑ x ∈ f.divisorsAntidiagonal,
        (ArithmeticFunction.moebius x.1 : ℚ) / (x.1 : ℚ)) /
        (g * p * (f.totient : ℚ)) = 1 / (g * p * (f : ℚ)) := by
  rw [principal_euler f (Nat.ne_of_gt hf)]
  have hfn : (f : ℚ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hf)
  have hφ : 0 < f.totient := Nat.totient_pos.mpr hf
  have hφn : (f.totient : ℚ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt hφ)
  field_simp <;> ring

end Goldbach.M23MarkedEuler
#print axioms Goldbach.M23MarkedEuler.principal_numerator
#print axioms Goldbach.M23MarkedEuler.principal_euler
#print axioms Goldbach.M23MarkedEuler.marked_density
