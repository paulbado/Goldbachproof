import Mathlib
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23OverloadCollision

theorem owner_mass_debit {ι : Type*} (Q : Finset ι)
    (n t q : ι → ℝ) (c m : ℝ)
    (ht : ∀ i ∈ Q, 0 ≤ t i) :
    (∑ i ∈ Q, t i*n i) - c*m*(∑ i ∈ Q,t i/q i) ≤
      ∑ i ∈ Q, t i*max (n i-c*m/q i) 0 := by
  calc
    _ = ∑ i ∈ Q, t i*(n i-c*m/q i) := by
      rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
      apply Finset.sum_congr rfl
      intro i hi
      ring
    _ ≤ _ := Finset.sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (le_max_left _ _) (ht i hi)

theorem positive_part_collision {ι : Type*} (Q : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ Q, max (f i) 0*g i)^2 ≤
      (∑ i ∈ Q, (f i)^2)*(∑ i ∈ Q, (g i)^2) := by
  classical
  have hc := Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul Q
    (r := fun i => max (f i) 0*g i) (f := fun i => (max (f i) 0)^2)
    (g := fun i => (g i)^2) (fun _ _ => sq_nonneg _) (fun _ _ => sq_nonneg _)
    (fun _ _ => by ring)
  have hsum : (∑ i ∈ Q, (max (f i) 0)^2) ≤ ∑ i ∈ Q, (f i)^2 := by
    apply Finset.sum_le_sum
    intro i hi
    by_cases h : 0 ≤ f i
    · rw [max_eq_left h]
    · rw [max_eq_right (le_of_not_ge h)]
      simpa using sq_nonneg (f i)
  exact hc.trans (mul_le_mul_of_nonneg_right hsum
    (Finset.sum_nonneg (fun i _ => sq_nonneg (g i))))

theorem sample_energy {ι : Type*} (Q : Finset ι) (f g : ι → ℝ) (d e : ℝ)
    (hd : 0 ≤ d) (he : 0 ≤ e)
    (h : d*e ≤ ∑ i ∈ Q, max (f i) 0*g i) :
    d^2*e^2 ≤ (∑ i ∈ Q, (f i)^2)*(∑ i ∈ Q, (g i)^2) := by
  calc
    _ = (d*e)^2 := by ring
    _ ≤ (∑ i ∈ Q, max (f i) 0*g i)^2 := by
      have hh := mul_self_le_mul_self (mul_nonneg hd he) h
      simpa only [pow_two] using hh
    _ ≤ _ := positive_part_collision Q f g

theorem reciprocal_owner_budget {α β : Type*} (Q : Finset β) (O : β → Finset α)
    (t q : β → ℝ) (m : ℝ) (hm : 0 < m)
    (hq : ∀ i ∈ Q, 0 < q i) (ho : ∀ i ∈ Q, (O i).Nonempty) :
    (∑ i ∈ Q, ∑ _j ∈ O i, t i/(q i*(O i).card/m)) =
      m*(∑ i ∈ Q,t i/q i) := by
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro i hi
  have hc : 0 < ((O i).card : ℝ) := by
    exact_mod_cast (Finset.card_pos.mpr (ho i hi))
  simp only [Finset.sum_const, nsmul_eq_mul]
  field_simp [ne_of_gt (hq i hi),ne_of_gt hm,ne_of_gt hc]
  <;> ring

#print axioms owner_mass_debit
#print axioms positive_part_collision
#print axioms sample_energy
#print axioms reciprocal_owner_budget
end Goldbach.M23OverloadCollision
