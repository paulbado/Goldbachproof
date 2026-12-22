import Mathlib

/-! Algebraic certificate for the period-aligned Type II shift.
No analytic estimates or assertion of Goldbach are formalized. -/
namespace WilliamsonPeriodicStride

theorem periodic_stride {A : Type*} (g : ℕ → A) (d : ℕ)
    (hp : ∀ n : ℕ, g (n + d) = g n) (m v r : ℕ) :
    g (m * (v + r*d)) = g (m*v) := by
  have hs : ∀ n k : ℕ, g (n + k*d) = g n := by
    intro n k
    induction k with
    | zero => simp
    | succ k ih =>
      calc
        g (n + (k+1)*d) = g ((n+k*d)+d) := by
          congr 1 <;> ring
        _ = g (n+k*d) := hp _
        _ = g n := ih
  have he : m*(v+r*d) = m*v+(m*r)*d := by ring
  rw [he, hs]

theorem periodic_unit_cancel (g : ℕ → ℂ) (d : ℕ)
    (hp : ∀ n : ℕ, g (n+d) = g n)
    (hu : ∀ n : ℕ, g n * star (g n) = 1) (m v r : ℕ) :
    g (m*(v+r*d)) * star (g (m*v)) = 1 := by
  rw [periodic_stride g d hp m v r, hu]

theorem high_stride_margin :
    (3/25 : ℚ) + 4/10000 + 1/1000 < (1-3/25)/6-1/10000 ∧
    (2/3 : ℚ)*(1-3/25)-3/25-5/10000 > (1-3/25)/2-1/10000 := by
  norm_num

theorem critical_savings :
    (5/100 : ℚ)+8/100 < (99/100)/6 ∧
    (616/1000 : ℚ)/9 > 39/1000 ∧
    (609/1000 : ℚ)/12 > 39/1000 ∧
    (166/1000 : ℚ)/4 > 39/1000 ∧
    (8/100 : ℚ)/2 > 39/1000 ∧
    (2*(4949/10000 : ℚ)-(237/100+5/100+8/100-2*(99/100)+1/10000))/12 >
      39/1000 ∧
    (1/2 : ℚ)/12 > 39/1000 := by
  norm_num

theorem refined_exception_budget :
    (2 : ℚ)*(363/400)-1 = 163/200 ∧
    2*(1/100000 : ℚ)/(39/1000) < 52/100000 ∧
    (25/10000 : ℚ)-52/100000-5/100000-1/10000-4/10000 > 14/10000 ∧
    (14/10000 : ℚ)/(237/100) > 4/10000 := by
  norm_num

#print axioms periodic_stride
#print axioms periodic_unit_cancel
#print axioms high_stride_margin
#print axioms critical_savings
#print axioms refined_exception_budget

end WilliamsonPeriodicStride
