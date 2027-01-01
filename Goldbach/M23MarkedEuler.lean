import Mathlib
open scoped BigOperators

namespace Goldbach.M23MarkedEuler

/-- Dirichlet convolution in precisely the divisor-pair index set used by
the low-Mellin principal term. -/
theorem principal_numerator (f : ℕ) :
    (∑ x ∈ f.divisorsAntidiagonal,
        (ArithmeticFunction.moebius x.1 : ℚ) * (x.2 : ℚ)) =
      (f.totient : ℚ) := by
  have h := congrArg (fun z : ArithmeticFunction ℚ => z f)
    (ArithmeticFunction.coe_moebius_mul_coe_id ℚ)
  simpa [ArithmeticFunction.mul_apply] using h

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
  field_simp

end Goldbach.M23MarkedEuler
#print axioms Goldbach.M23MarkedEuler.principal_numerator
#print axioms Goldbach.M23MarkedEuler.principal_euler
#print axioms Goldbach.M23MarkedEuler.marked_density
