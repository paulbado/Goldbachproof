import Mathlib

/-! Exact arithmetic of the shear for a moving reflected shift.
The analytic equidistribution of the fast coordinate is separate. -/
set_option autoImplicit false
namespace Goldbach.M23FastShift

def shear (k : ℤ) (z : ℤ × ℤ) : ℤ × ℤ := (z.1-k*z.2,z.2)
def det (z w : ℤ × ℤ) : ℤ := z.1*w.2-z.2*w.1
def tau (r : ℝ) (z : ℤ × ℤ) : ℝ := (z.1 : ℝ)-r*(z.2 : ℝ)

theorem shear_inverse (k : ℤ) (z : ℤ × ℤ) :
    shear (-k) (shear k z) = z := by
  apply Prod.ext
  · simp only [shear]
    ring
  · rfl

theorem shear_det (k : ℤ) (z w : ℤ × ℤ) :
    det (shear k z) (shear k w) = det z w := by
  simp only [shear,det]
  ring

theorem shear_tau (k : ℤ) (r : ℝ) (z : ℤ × ℤ) :
    tau (r-(k : ℝ)) (shear k z) = tau r z := by
  simp only [shear,tau,Int.cast_sub,Int.cast_mul]
  ring

theorem shear_ratio (k : ℤ) (r : ℝ) (z w : ℤ × ℤ) :
    tau (r-(k : ℝ)) (shear k w) / tau (r-(k : ℝ)) (shear k z) =
      tau r w / tau r z := by
  simp only [shear_tau]

theorem shear_first_bound (k : ℤ) (r C : ℝ) (z : ℤ × ℤ)
    (h0 : 0 ≤ r-(k : ℝ)) (h1 : r-(k : ℝ) ≤ 1)
    (ht : |tau r z| ≤ C) :
    |((shear k z).1 : ℝ)| ≤ C+|(z.2 : ℝ)| := by
  have he : ((shear k z).1 : ℝ) = tau r z+(r-(k : ℝ))*(z.2 : ℝ) := by
    simp only [shear,tau,Int.cast_sub,Int.cast_mul]
    ring
  rw [he]
  calc
    _ ≤ |tau r z|+|(r-(k : ℝ))*(z.2 : ℝ)| := abs_add_le _ _
    _ = |tau r z|+(r-(k : ℝ))*|(z.2 : ℝ)| := by rw [abs_mul, abs_of_nonneg h0]
    _ ≤ C+|(z.2 : ℝ)| := by
      apply add_le_add ht
      simpa using mul_le_mul_of_nonneg_right h1 (abs_nonneg (z.2 : ℝ))

theorem fast_coord_decomposition (n u S : ℕ) (hu : 0 < u) (hS : 0 < S) :
    ∃ k : ℕ, n = (u*S)*k+u*((n/u)%S)+n%u ∧
      u*((n/u)%S)+n%u < u*S := by
  refine ⟨(n/u)/S, ?_, ?_⟩
  · calc
      n = n%u+u*(n/u) := (Nat.mod_add_div n u).symm
      _ = n%u+u*((n/u)%S+S*((n/u)/S)) :=
        congrArg (fun t => n%u+u*t) (Nat.mod_add_div (n/u) S).symm
      _ = _ := by ring
  · calc
      u*((n/u)%S)+n%u < u*((n/u)%S)+u := Nat.add_lt_add_left (Nat.mod_lt n hu) _
      _ = u*((n/u)%S+1) := by ring
      _ ≤ u*S := Nat.mul_le_mul_left u (Nat.succ_le_of_lt (Nat.mod_lt (n/u) hS))

def clip (x : ℤ) : ℤ := if 1 ≤ x then 1 else 0

theorem clip_residual_sq (x : ℤ) : (x-clip x)^2 ≤ x*(x-1) := by
  by_cases h : 1 ≤ x
  · simp only [clip, if_pos h]
    nlinarith
  · have hx : x ≤ 0 := by omega
    simp only [clip, if_neg h]
    nlinarith

end Goldbach.M23FastShift

#print axioms Goldbach.M23FastShift.shear_inverse
#print axioms Goldbach.M23FastShift.shear_det
#print axioms Goldbach.M23FastShift.shear_tau
#print axioms Goldbach.M23FastShift.shear_ratio
#print axioms Goldbach.M23FastShift.shear_first_bound
#print axioms Goldbach.M23FastShift.fast_coord_decomposition
#print axioms Goldbach.M23FastShift.clip_residual_sq
