import Goldbach.M23AdaptiveCollision
open scoped BigOperators
open Finset
namespace Goldbach.M23RoughCollision
open Goldbach.M23RowCount Goldbach.M23AdaptiveCollision

theorem prime_weight_nonneg (P q : ℕ) (hP : 1 < P) (hq : Nat.Prime q) :
    0 ≤ weight P q := by
  have hq1 : (1:ℝ) ≤ (q:ℝ) := by exact_mod_cast hq.one_lt.le
  have hP1 : (1:ℝ) ≤ (P:ℝ) := by exact_mod_cast hP.le
  exact div_nonneg (Real.log_nonneg hq1) (Real.log_nonneg hP1)

/-- Off-diagonal squarefree-divisor kernel indexed by actual prime supports. -/
theorem squarefree_kernel (P n : ℕ) (F : Finset (Finset ℕ))
    (hP : 1 < P) (hn : n ≠ 0)
    (hF : ∀ t ∈ F, t ⊆ n.primeFactors ∧ t ≠ ∅) :
    (∑ t ∈ F, ∏ q ∈ t, weight P q) ≤
      Real.exp (Real.log (n:ℝ) / Real.log (P:ℝ)) - 1 := by
  classical
  let S := n.primeFactors
  have hw : ∀ q ∈ S, 0 ≤ weight P q := by
    intro q hq
    exact prime_weight_nonneg P q hP (Nat.mem_primeFactors.mp hq).1
  have hsub : insert ∅ F ⊆ S.powerset := by
    intro t ht
    rcases Finset.mem_insert.mp ht with he | hf
    · subst t
      simp
    · exact Finset.mem_powerset.mpr (hF t hf).1
  have he : (∅ : Finset ℕ) ∉ F := by
    intro h
    exact (hF ∅ h).2 rfl
  have hle :
      (∑ t ∈ insert ∅ F, ∏ q ∈ t, weight P q) ≤
      ∑ t ∈ S.powerset, ∏ q ∈ t, weight P q := by
    apply Finset.sum_le_sum_of_subset_of_nonneg hsub
    intro t ht _
    exact Finset.prod_nonneg (fun q hq => hw q ((Finset.mem_powerset.mp ht) hq))
  rw [Finset.sum_insert he, Finset.prod_empty] at hle
  have hprod :
      (∑ t ∈ S.powerset, ∏ q ∈ t, weight P q) ≤
      Real.exp (∑ q ∈ S, weight P q) := by
    rw [← Finset.prod_one_add, Real.exp_sum]
    exact Finset.prod_le_prod₀ (fun q hq => by linarith [hw q hq])
      (fun q _ => by simpa [add_comm] using Real.add_one_le_exp (weight P q))
  have hmass : (∑ q ∈ S, weight P q) ≤ Real.log (n:ℝ) / Real.log (P:ℝ) :=
    prime_log_mass P n S hP hn (fun q hq =>
      ⟨(Nat.mem_primeFactors.mp hq).1,(Nat.mem_primeFactors.mp hq).2.1⟩)
  have hlast := hprod.trans (Real.exp_le_exp.mpr hmass)
  linarith

theorem signed_squarefree_kernel (P n : ℕ) (F : Finset (Finset ℕ))
    (f g : Finset ℕ → ℝ) (hP : 1 < P) (hn : n ≠ 0)
    (hF : ∀ t ∈ F, t ⊆ n.primeFactors ∧ t ≠ ∅)
    (hf : ∀ t ∈ F, |f t| ≤ 1) (hg : ∀ t ∈ F, |g t| ≤ 1) :
    (∑ t ∈ F, (∏ q ∈ t, weight P q) * (f t*g t)) ≤
      Real.exp (Real.log (n:ℝ) / Real.log (P:ℝ)) - 1 := by
  refine (Finset.sum_le_sum ?_).trans (squarefree_kernel P n F hP hn hF)
  intro t ht
  apply masked_weight_le _ _ _ ?_ (hf t ht) (hg t ht)
  exact Finset.prod_nonneg (fun q hq =>
    prime_weight_nonneg P q hP (Nat.mem_primeFactors.mp ((hF t ht).1 hq)).1)

/-- Actual row occupancy of a modulus. -/
def count (P N d : ℕ) : ℕ :=
  ((oddLabels P).filter (fun l => d ∣ N-l)).card

theorem count_le_one (P N d : ℕ) (hNP : P ≤ N) (hd : P < d) :
    count P N d ≤ 1 := by
  unfold count
  apply Finset.card_le_one.mpr
  intro a ha b hb
  have ha' := Finset.mem_filter.mp ha
  have hb' := Finset.mem_filter.mp hb
  have haP : a ≤ P := by
    have hh := Finset.mem_range.mp (Finset.mem_filter.mp ha'.1).1
    omega
  have hbP : b ≤ P := by
    have hh := Finset.mem_range.mp (Finset.mem_filter.mp hb'.1).1
    omega
  by_contra hne
  rcases lt_or_gt_of_ne hne with hab | hba
  · have hv : d ∣ (N-a)-(N-b) := Nat.dvd_sub ha'.2 hb'.2
    have he : (N-a)-(N-b)=b-a := by omega
    rw [he] at hv
    have hle := Nat.le_of_dvd (show 0 < b-a by omega) hv
    omega
  · have hv : d ∣ (N-b)-(N-a) := Nat.dvd_sub hb'.2 ha'.2
    have he : (N-b)-(N-a)=a-b := by omega
    rw [he] at hv
    have hle := Nat.le_of_dvd (show 0 < a-b by omega) hv
    omega

theorem binary_tv (x b t : ℝ) (hx : x=0 ∨ x=1)
    (hb : 0 ≤ b) (hbt : b ≤ t) (ht : t ≤ 1) :
    b + (1-2*t)*x ≤ |x-b| := by
  rcases hx with h | h
  · rw [h, zero_sub, abs_neg, abs_of_nonneg hb]
    simp
  · rw [h, abs_of_nonneg (by linarith : 0 ≤ 1-b)]
    linarith

/-- Actual-row obstruction to uniform adaptive TV beyond P.
Scale by the number of prime labels to recover normalized TV. -/
theorem high_modulus_tv (P N : ℕ) (D : Finset ℕ) (w : ℕ → ℝ) (t : ℝ)
    (hNP : P ≤ N) (hd : ∀ d ∈ D, P < d)
    (hw : ∀ d ∈ D, 0 ≤ w d)
    (ht : t ≤ 1)
    (hbt : ∀ d ∈ D, ((oddLabels P).card:ℝ)/(d:ℝ) ≤ t) :
    (∑ d ∈ D, w d * (((oddLabels P).card:ℝ)/(d:ℝ))) +
      (1-2*t)*(∑ d ∈ D, w d * (count P N d:ℝ)) ≤
      ∑ d ∈ D, w d * |(count P N d:ℝ)-((oddLabels P).card:ℝ)/(d:ℝ)| := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro d hd'
  have hc := count_le_one P N d hNP (hd d hd')
  have hx : (count P N d:ℝ)=0 ∨ (count P N d:ℝ)=1 := by
    have hh : count P N d=0 ∨ count P N d=1 := by omega
    rcases hh with hh | hh
    · left; simp [hh]
    · right; simp [hh]
  have hb : 0 ≤ ((oddLabels P).card:ℝ)/(d:ℝ) := by positivity
  have h := mul_le_mul_of_nonneg_left
    (binary_tv _ _ t hx hb (hbt d hd') ht) (hw d hd')
  nlinarith only [h]

/-- Exact terminal cofactor interval injection. Two integer candidates
in the same residue class cannot give distinct labels inside [0,P]. -/
theorem terminal_interval_unique (k g N P r s i j : ℤ)
    (hk : 0 < k) (hg : 0 < g) (hi0 : 0 ≤ i) (hiP : i ≤ P)
    (hj0 : 0 ≤ j) (hjP : j ≤ P) (hspan : P < k*g)
    (hr : k*r+i=N) (hs : k*s+j=N) (hc : g ∣ r-s) : r=s := by
  obtain ⟨z,hz⟩ := hc
  have hprod : k*g*z=j-i := calc
    _ = k*(r-s) := by rw [hz]; ring
    _ = _ := by nlinarith only [hr,hs]
  have hkg : 0 ≤ k*g := mul_nonneg hk.le hg.le
  rcases lt_trichotomy z 0 with hneg | hzero | hpos
  · have hz1 : z ≤ -1 := by omega
    have hm := mul_le_mul_of_nonneg_left hz1 hkg
    rw [hprod] at hm
    exfalso
    nlinarith only [hm,hi0,hiP,hj0,hjP,hspan]
  · rw [hzero,mul_zero] at hz
    omega
  · have hz1 : 1 ≤ z := by omega
    have hm := mul_le_mul_of_nonneg_left hz1 hkg
    rw [hprod] at hm
    exfalso
    nlinarith only [hm,hi0,hiP,hj0,hjP,hspan]

end Goldbach.M23RoughCollision
#print axioms Goldbach.M23RoughCollision.prime_weight_nonneg
#print axioms Goldbach.M23RoughCollision.squarefree_kernel
#print axioms Goldbach.M23RoughCollision.signed_squarefree_kernel
#print axioms Goldbach.M23RoughCollision.count_le_one
#print axioms Goldbach.M23RoughCollision.binary_tv
#print axioms Goldbach.M23RoughCollision.high_modulus_tv

#print axioms Goldbach.M23RoughCollision.terminal_interval_unique
