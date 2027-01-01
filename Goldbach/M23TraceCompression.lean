import Mathlib
namespace Goldbach.M23TraceCompression
theorem lattice_det (u v c d nu z1 z2 w1 w2 : ℤ) (hg : u*d-v*c=1) :
    (u*z1-nu*c*z2)*(v*w1-nu*d*w2)-(v*z1-nu*d*z2)*(u*w1-nu*c*w2) = -nu*(z1*w2-z2*w1) := by
  calc
    _ = -nu*(u*d-v*c)*(z1*w2-z2*w1) := by ring
    _ = _ := by rw [hg]; ring
theorem swap_completion_det (u v c d : ℤ) (h : u*d-v*c=1) :
    v*(u-c)-u*(v-d)=1 := by
  calc
    _ = u*d-v*c := by ring
    _ = 1 := h
theorem lattice_coordinates (u v c d nu x y : ℤ)
    (hg : u*d-v*c=1) (h : nu ∣ u*y-v*x) :
    ∃ z1 z2 : ℤ, u*z1-nu*c*z2=x ∧ v*z1-nu*d*z2=y := by
  rcases h with ⟨k,hk⟩
  refine ⟨d*x-c*y,-k,?_,?_⟩
  · calc
      _ = u*(d*x-c*y)+c*(nu*k) := by ring
      _ = u*(d*x-c*y)+c*(u*y-v*x) := by rw [← hk]
      _ = (u*d-v*c)*x := by ring
      _ = _ := by rw [hg]; ring
  · calc
      _ = v*(d*x-c*y)+d*(nu*k) := by ring
      _ = v*(d*x-c*y)+d*(u*y-v*x) := by rw [← hk]
      _ = (u*d-v*c)*y := by ring
      _ = _ := by rw [hg]; ring
open scoped BigOperators
theorem spectral_weighted_power {ι κ : Type*} [Fintype ι] [Fintype κ]
    (r : ℕ) (a : ι → ℝ) (b : κ → ℝ) (w : ι → κ → ℝ)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ j, 0 ≤ b j)
    (hw : ∀ i j, 0 ≤ w i j)
    (hn : ∀ i, (∑ j, w i j) = 1)
    (hm : ∀ i, a i ≤ ∑ j, w i j * b j) :
    (∑ i, a i ^ r) ≤ ∑ j, (∑ i, w i j) * b j ^ r := by
  classical
  have hpoint (i : ι) : a i ^ r ≤ ∑ j, w i j * b j ^ r := by
    have hj := (convexOn_pow (𝕜 := ℝ) r).map_sum_le
      (t := Finset.univ) (w := w i) (p := b)
      (fun j _ => hw i j) (hn i) (fun j _ => hb j)
    have hj' : (∑ j, w i j * b j) ^ r ≤ ∑ j, w i j * b j ^ r := by
      simpa only [smul_eq_mul] using hj
    exact (pow_le_pow_left₀ (ha i) (hm i) r).trans hj'
  calc
    _ ≤ ∑ i, ∑ j, w i j * b j ^ r := Finset.sum_le_sum fun i _ => hpoint i
    _ = _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro j _
      rw [Finset.sum_mul]
end Goldbach.M23TraceCompression
#print axioms Goldbach.M23TraceCompression.spectral_weighted_power
#print axioms Goldbach.M23TraceCompression.lattice_det
#print axioms Goldbach.M23TraceCompression.swap_completion_det
#print axioms Goldbach.M23TraceCompression.lattice_coordinates
