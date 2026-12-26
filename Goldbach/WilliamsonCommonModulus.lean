import Mathlib

/- Algebraic parts only. No analytic estimates are formalized or assumed. -/
namespace WilliamsonCommonModulus

theorem near_unique (n x h h' C : ℤ) (hn : 2*C < n)
    (h1 : |x-h*n| ≤ C) (h2 : |x-h'*n| ≤ C) : h = h' := by
  obtain ⟨ha,hb⟩ := abs_le.mp h1
  obtain ⟨hc,hd⟩ := abs_le.mp h2
  have hn' : 0 ≤ n := by omega
  rcases lt_trichotomy h h' with hl | he | hg
  · have hstep : h + 1 ≤ h' := by omega
    linarith [mul_le_mul_of_nonneg_right hstep hn']
  · exact he
  · have hstep : h' + 1 ≤ h := by omega
    linarith [mul_le_mul_of_nonneg_right hstep hn']

theorem near_saving (u v t : ℝ) (ht : u+t=1) (hu : 0<u) :
    2*(v+t)-v-(v+t-1) < 2 := by linarith

theorem fourth_shift (t w : ℝ) (h : 9*t/4 ≤ w) :
    (w - t/2)/14 ≥ t/8 := by linarith

theorem lower_order (j k t v r : ℝ) (hj : 4 ≤ j) (hk : j ≤ k)
    (ht : 0 ≤ t) (hr : 0 < r) (h : 2*r*k*(k-1) < t-v) :
    2*r*j*(j-1) < j*t - (j+1)*t/2 - v := by
  have h1 : j*(j-1) ≤ k*(k-1) :=
    mul_le_mul hk (by linarith) (by linarith) (by linarith)
  have h2 := mul_le_mul_of_nonneg_left h1 hr.le
  have h3 := mul_le_mul_of_nonneg_right hj ht
  linarith

#print axioms near_unique
#print axioms near_saving
#print axioms fourth_shift
#print axioms lower_order
end WilliamsonCommonModulus
