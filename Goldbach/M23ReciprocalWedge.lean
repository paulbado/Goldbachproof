import Goldbach.M23ClusterEnergy
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23ReciprocalWedge

theorem reciprocal_pair (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    4*((x⁻¹+y⁻¹)⁻¹)^2 ≤ x*y := by
  have he : x⁻¹+y⁻¹ = (x+y)/(x*y) := by
    field_simp [ne_of_gt hx,ne_of_gt hy]
    <;> ring
  rw [he, inv_div, div_pow, ← mul_div_assoc]
  apply (div_le_iff₀ (show 0 < (x+y)^2 by positivity)).2
  have h := mul_nonneg (show 0 ≤ x*y by positivity) (sq_nonneg (x-y))
  nlinarith only [h]

theorem inverse_square_bound {ι : Type*} (C : Finset ι) (a : ι → ℝ)
    (ha : ∀ i ∈ C, 0 < a i) :
    (C.card : ℝ)^3 ≤ (∑ i ∈ C, a i)^2*(∑ i ∈ C, ((a i)⁻¹)^2) := by
  classical
  let n : ℝ := C.card
  let A := ∑ i ∈ C, a i
  let B := ∑ i ∈ C, (a i)⁻¹
  let D := ∑ i ∈ C, ((a i)⁻¹)^2
  have hn : 0 ≤ n := by positivity
  have h1raw := Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul C
    (r:=fun _ => (1:ℝ)) (f:=a) (g:=fun i => (a i)⁻¹)
    (fun i hi => (ha i hi).le) (fun i hi => inv_nonneg.mpr (ha i hi).le)
    (fun i hi => by simp [ne_of_gt (ha i hi)])
  have h1 : n^2 ≤ A*B := by simpa [n,A,B] using h1raw
  have h2 : B^2 ≤ n*D := by
    simpa [n,B,D] using Goldbach.M23ClusterEnergy.support_energy C C
      (fun i => (a i)⁻¹) (fun _ hi => hi)
  have h3 : n^4 ≤ A^2*B^2 := by
    have hh := mul_self_le_mul_self (show 0 ≤ n^2 by positivity) h1
    nlinarith only [hh]
  have h4 : n^4 ≤ A^2*(n*D) :=
    h3.trans (mul_le_mul_of_nonneg_left h2 (sq_nonneg A))
  change n^3 ≤ A^2*D
  by_cases hz : n=0
  · have hD : 0 ≤ D := Finset.sum_nonneg (fun i _ => sq_nonneg _)
    have hAD : 0 ≤ A^2*D := mul_nonneg (sq_nonneg A) hD
    simpa [hz] using hAD
  · have hp : 0 < n := lt_of_le_of_ne hn (Ne.symm hz)
    apply (mul_le_mul_iff_right₀ hp).1
    calc
      n*n^3 = n^4 := by ring
      _ ≤ A^2*(n*D) := h4
      _ = n*(A^2*D) := by ring

/-- Exact reciprocal-budget inequality. Inputs need no independence. -/
theorem reciprocal_wedge_lower {ι : Type*} (C : Finset ι) (x y : ι → ℝ)
    (hx : ∀ i ∈ C, 0 < x i) (hy : ∀ i ∈ C, 0 < y i) :
    4*(C.card : ℝ)^3 ≤
      (∑ i ∈ C, ((x i)⁻¹+(y i)⁻¹))^2*(∑ i ∈ C, x i*y i) := by
  let a : ι → ℝ := fun i => (x i)⁻¹+(y i)⁻¹
  have ha : ∀ i ∈ C, 0 < a i := fun i hi =>
    add_pos (inv_pos.mpr (hx i hi)) (inv_pos.mpr (hy i hi))
  have h1 := inverse_square_bound C a ha
  have h2 : 4*(∑ i ∈ C, ((a i)⁻¹)^2) ≤ ∑ i ∈ C, x i*y i := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum (fun i hi => reciprocal_pair (x i) (y i) (hx i hi) (hy i hi))
  change 4*(C.card : ℝ)^3 ≤ (∑ i ∈ C, a i)^2*(∑ i ∈ C, x i*y i)
  calc
    _ ≤ 4*((∑ i ∈ C, a i)^2*(∑ i ∈ C, ((a i)⁻¹)^2)) :=
      mul_le_mul_of_nonneg_left h1 (by norm_num)
    _ = (∑ i ∈ C, a i)^2*(4*(∑ i ∈ C, ((a i)⁻¹)^2)) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h2 (sq_nonneg _)

#print axioms reciprocal_pair
#print axioms inverse_square_bound
#print axioms reciprocal_wedge_lower
end Goldbach.M23ReciprocalWedge
