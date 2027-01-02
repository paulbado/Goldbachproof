import Mathlib

namespace Goldbach.M23GroupTail

open scoped BigOperators

/-- A single exact upper Riemann step for the positive part. -/
theorem positivePart_step (d l η : ℝ) (hη : 0 ≤ η) :
    max 0 (l + η - d) ≤ max 0 (l - d) +
      η * (if d < l + η then 1 else 0) := by
  simp only [max_def]
  split_ifs <;> simp_all <;> linarith

/-- Finite tail sums majorize a continuous hinge; no probability assumption. -/
theorem positivePart_grid (n : ℕ) (d η : ℝ)
    (hd : 0 ≤ d) (hη : 0 ≤ η) :
    max 0 ((n : ℝ) * η - d) ≤
      η * ∑ j ∈ Finset.range n, (if d < ((j : ℝ)+1)*η then 1 else 0) := by
  induction n with
  | zero =>
      simp [max_eq_left (show -d ≤ 0 by linarith)]
  | succ n ih =>
      rw [Nat.cast_succ, Finset.sum_range_succ, mul_add]
      have h := positivePart_step d ((n : ℝ)*η) η hη
      have h' : ((n : ℝ)+1)*η = (n : ℝ)*η+η := by ring
      rw [h']
      exact le_trans h (by linarith only [ih])

/-- Exact finite weighted grid transfer; labels may be arbitrary. -/
theorem weighted_grid {ι : Type*} (E : Finset ι) (m d : ι → ℝ)
    (w η : ℝ) (n : ℕ)
    (hm : ∀ i ∈ E, 0 ≤ m i) (hd : ∀ i ∈ E, 0 ≤ d i) (hη : 0 ≤ η) :
    ∑ i ∈ E, m i*(w-d i) ≤
      (w-(n:ℝ)*η)*(∑ i ∈ E, m i) +
      η*(∑ j ∈ Finset.range n, ∑ i ∈ E,
        m i*(if d i < ((j:ℝ)+1)*η then 1 else 0)) := by
  classical
  calc
    _ ≤ ∑ i ∈ E, (m i*(w-(n:ℝ)*η)+
          m i*(η*∑ j ∈ Finset.range n, (if d i < ((j:ℝ)+1)*η then 1 else 0))) := by
      apply Finset.sum_le_sum
      intro i hi
      have hg := positivePart_grid n (d i) η (hd i hi) hη
      have h := le_trans (le_max_right 0 ((n:ℝ)*η-d i)) hg
      have h' := mul_le_mul_of_nonneg_left h (hm i hi)
      linarith only [h']
    _ = _ := by
      rw [Finset.sum_add_distrib]
      congr 1
      · rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro i hi
        ring
      · calc
          _ = ∑ i ∈ E, ∑ j ∈ Finset.range n,
              η*(m i*(if d i < ((j:ℝ)+1)*η then 1 else 0)) := by
                apply Finset.sum_congr rfl
                intro i hi
                simp only [Finset.mul_sum]
                apply Finset.sum_congr rfl
                intro j hj
                ring
          _ = ∑ j ∈ Finset.range n, ∑ i ∈ E,
              η*(m i*(if d i < ((j:ℝ)+1)*η then 1 else 0)) := Finset.sum_comm
          _ = _ := by simp only [Finset.mul_sum]

/-- Direct weighted Young inequality, avoiding any appeal to Cauchy existence. -/
theorem oneSided_young (w J H lam : ℝ) (hw : 0 ≤ w)
    (hH : 0 < H) (hlam : 0 < lam) :
    w*J ≤ w*H + lam*(max 0 (J-H))^2/(2*H) + w^2*H/(2*lam) := by
  have h := mul_le_mul_of_nonneg_left (le_max_right 0 (J-H)) hw
  have hq := sq_nonneg (lam * max 0 (J-H) - w*H)
  have hp : 0 < 2*H*lam := by positivity
  have hq' : w * max 0 (J-H) ≤
      lam*(max 0 (J-H))^2/(2*H) + w^2*H/(2*lam) := by
    have hq'' : 0 ≤ (lam * max 0 (J-H) - w*H)^2/(2*H*lam) :=
      div_nonneg hq (le_of_lt hp)
    have heq : (lam * max 0 (J-H) - w*H)^2/(2*H*lam) =
        lam*(max 0 (J-H))^2/(2*H) + w^2*H/(2*lam) - w * max 0 (J-H) := by
      field_simp [ne_of_gt hH, ne_of_gt hlam] <;> ring
    rw [heq] at hq''
    linarith
  linarith only [h,hq']

/-- A positive affine gap dominates a nonnegative variance envelope. -/
theorem affine_gap (G I S A c x : ℝ) (hx : 0 ≤ x)
    (h0 : c*I/2 < G^2) (h1 : c*A/2 ≤ 2*G*S) :
    c*(I+A*x)/2 < (G+S*x)^2 := by
  have hp := mul_nonneg hx (sub_nonneg.mpr h1)
  nlinarith only [h0,hp,sq_nonneg (S*x)]

end Goldbach.M23GroupTail

#print axioms Goldbach.M23GroupTail.positivePart_step
#print axioms Goldbach.M23GroupTail.positivePart_grid
#print axioms Goldbach.M23GroupTail.weighted_grid
#print axioms Goldbach.M23GroupTail.oneSided_young
#print axioms Goldbach.M23GroupTail.affine_gap
