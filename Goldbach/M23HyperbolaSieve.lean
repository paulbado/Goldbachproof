import Mathlib

namespace Goldbach.M23HyperbolaSieve

/-- Actual local sieve condition in the two-variable reflected product. -/
def localRoot {p : ℕ} (N b q : ZMod p) : Prop :=
  q * (N - b * q) = 0

theorem localRoot_iff {p : ℕ} [Fact p.Prime] (N b q : ZMod p) :
    localRoot N b q ↔ q = 0 ∨ b * q = N := by
  unfold localRoot
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h₀ | h₁
    · exact Or.inl h₀
    · exact Or.inr (sub_eq_zero.mp h₁).symm
  · intro h
    rcases h with h₀ | h₁
    · rw [h₀, zero_mul]
    · rw [h₁, sub_self, mul_zero]

theorem zero_cofactor_roots {p : ℕ} [Fact p.Prime] (N q : ZMod p) :
    localRoot N 0 q ↔ q = 0 ∨ N = 0 := by
  rw [localRoot_iff, zero_mul]
  constructor <;> intro h <;> rcases h with h | h
  · exact Or.inl h
  · exact Or.inr h.symm
  · exact Or.inl h
  · exact Or.inr h.symm

theorem nonzero_q_root {p : ℕ} [Fact p.Prime] (N b q : ZMod p) (hq : q ≠ 0) :
    localRoot N b q ↔ b = N / q := by
  rw [localRoot_iff, or_iff_right hq, eq_div_iff hq]

def Band (a b η σ target : ℚ) : Prop :=
  0 < η ∧ 0 < σ ∧ a ≤ b ∧
  σ + b / 3 < 1 ∧ 2 * σ + b - 3 * (1 - η) / 2 < 1 ∧
  σ + 2 - a < 1 ∧ σ < a / 3 ∧ b < 2 * (1 - η) ∧
  η < 1 / 2 ∧ (1 - 2 * η) / a ≤ target

theorem bt_band :
    Band (5/3) (421/250) (13/1000) (199/500) (1461/2500) ∧
    (5/3 : ℚ) - 1 - 2*(13/1000)^2/(1-13/1000)
      - 8*(13/1000)/(199/500)^2 > 9/1000 := by
  norm_num [Band]

theorem bv_band_one :
    Band (5/3) (16697/10000) (174/12500) (20229/50000) (5833/10000) ∧
    (5/3 : ℚ) - 1 + 174/12500 - 8*(174/12500)/(20229/50000)^2 > 1/5000 := by
  norm_num [Band]

theorem bv_band_two :
    Band (16697/10000) (169/100) (163/12500) (19549/50000) (5833/10000) ∧
    (16697/10000 : ℚ) - 1 + 163/12500
      - 8*(163/12500)/(19549/50000)^2 > 1/5000 := by
  norm_num [Band]

/-- Short-interval BV transfer: rational endpoint certificates only. -/
theorem short_bv_constants :
    (2501/2500 : ℚ) * (71/500) * (1/12) /
        (((429/500)*(1/12)-1/10000)/4) < 83/125 ∧
    (2/3 : ℚ) - 2*((71/500)*(1/6))^2/(1-(71/500)*(1/6))
        - (2501/2500) * (71/500) * (1/12) /
          (((429/500)*(1/12)-1/10000)/4) > 23/10000 ∧
    (3/5 : ℚ) * (1-2*(71/500)*(1/6)) = 1429/2500 := by
  norm_num

theorem short_bv_exponent (k : ℝ) (hk : 5/3 ≤ k) :
    (1-2*(71/500)*(2-k-1/6))/k ≤ 1429/2500 := by
  have hp : 0 < k := by linarith
  rw [div_le_iff₀ hp]
  linarith

end Goldbach.M23HyperbolaSieve

#print axioms Goldbach.M23HyperbolaSieve.localRoot_iff
#print axioms Goldbach.M23HyperbolaSieve.zero_cofactor_roots
#print axioms Goldbach.M23HyperbolaSieve.nonzero_q_root
#print axioms Goldbach.M23HyperbolaSieve.bt_band
#print axioms Goldbach.M23HyperbolaSieve.bv_band_one
#print axioms Goldbach.M23HyperbolaSieve.bv_band_two

#print axioms Goldbach.M23HyperbolaSieve.short_bv_constants
#print axioms Goldbach.M23HyperbolaSieve.short_bv_exponent
