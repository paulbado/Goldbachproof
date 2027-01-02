import Goldbach.M23RowCount
open scoped BigOperators
open Finset

namespace Goldbach.M23DoubleCharge
open Goldbach.M23RowCount

noncomputable def g (h s0 s : ℝ) : ℝ :=
  if s ≤ s0 then s/2-h/3 else 0

noncomputable def pairCharge (h s0 : ℝ) : List ℝ → ℝ
  | [] => 0
  | a::xs => (xs.map (fun b => g h s0 (a+b))).sum + pairCharge h s0 xs

noncomputable def deficit (h : ℝ) (xs : List ℝ) : ℝ :=
  (xs.map (fun x => x-min x h)).sum

noncomputable def highTail (h s0 : ℝ) : List ℝ → ℝ
  | [a,b] => if s0 < a+b then min a h + min b h - h else 0
  | _ => 0

/-- Exact low-pair charge, with separate contribution for true double rows.
No probabilistic or distribution hypothesis. -/
theorem row_budget (xs : List ℝ) (K h s0 : ℝ)
    (hlen : xs.length ≤ 3) (hw : ∀ x ∈ xs, (1/2 : ℝ) ≤ x)
    (hsum : xs.sum ≤ K) (hh : 0 ≤ h)
    (hc : K-1/2 ≤ s0) (hd : s0 ≤ 4*h/3) :
    xs.sum ≤ h + deficit h xs + pairCharge h s0 xs + highTail h s0 xs := by
  rcases xs with _ | ⟨a,xs⟩
  · simpa [deficit,pairCharge,highTail] using hh
  rcases xs with _ | ⟨b,xs⟩
  · simp [deficit,pairCharge,highTail] <;> linarith [min_le_right a h]
  rcases xs with _ | ⟨c,xs⟩
  · by_cases hab : a+b ≤ s0
    · simp [deficit,pairCharge,highTail,g,hab,not_lt_of_ge hab] <;>
        linarith [min_le_left a h,min_le_left b h]
    · have hab' : s0 < a+b := lt_of_not_ge hab
      simp [deficit,pairCharge,highTail,g,hab,hab'] <;> linarith
  rcases xs with _ | ⟨d,xs⟩
  · have ha : (1/2:ℝ) ≤ a := hw a (by simp)
    have hb : (1/2:ℝ) ≤ b := hw b (by simp)
    have hc' : (1/2:ℝ) ≤ c := hw c (by simp)
    simp at hsum
    have hab : a+b ≤ s0 := by linarith
    have hac : a+c ≤ s0 := by linarith
    have hbc : b+c ≤ s0 := by linarith
    simp [deficit,pairCharge,highTail,g,hab,hac,hbc] <;>
      linarith [min_le_left a h,min_le_left b h,min_le_left c h]
  · simp at hlen

theorem high_prod_dvd (P n : ℕ) (hn : n ≠ 0) :
    (∏ q ∈ highFactors P n, q) ∣ n := by
  have hsub : highFactors P n ⊆ n.primeFactors := by
    intro q hq
    have hq' := (Finset.mem_filter.mp hq).2
    exact Nat.mem_primeFactors.mpr ⟨hq'.1,hq'.2.2,hn⟩
  have hd : (∏ q ∈ highFactors P n, q) ∣ ∏ q ∈ n.primeFactors, q := by
    first | exact Finset.prod_dvd_prod_of_subset _ _ _ hsub | exact prod_dvd_prod_of_subset _ _ _ hsub | exact?
  exact hd.trans (Nat.prod_primeFactors_dvd n)

noncomputable def rowWeights (P n : ℕ) : List ℝ :=
  (highFactors P n).toList.map (weight P)

/-- Actual prime-factor weights; the logarithmic row mass is bounded
by the endpoint, rather than postulating a combinatorial row model. -/
theorem rowWeights_sum_le (P n : ℕ) (hP : 1 < P) (hn : n ≠ 0) :
    (rowWeights P n).sum ≤ Real.log (n:ℝ) / Real.log (P:ℝ) := by
  let S := highFactors P n
  have hd : (∏ q ∈ S, q) ∣ n := high_prod_dvd P n hn
  have hprod : (∏ q ∈ S, q) ≠ 0 := by
    intro hz
    rw [hz] at hd
    exact hn (by simpa using hd)
  have hp : (0:ℝ) < ((∏ q ∈ S, q : ℕ):ℝ) := by
    exact_mod_cast Nat.pos_of_ne_zero hprod
  have hn0 : 0 < n := Nat.pos_of_ne_zero hn
  have hle : (((∏ q ∈ S, q : ℕ):ℝ)) ≤ (n:ℝ) := by
    exact_mod_cast Nat.le_of_dvd hn0 hd
  have hg := Real.log_le_log hp hle
  have hq : ∀ q ∈ S, (q:ℝ) ≠ 0 := by
    intro q hq
    have hpq : Nat.Prime q := (Finset.mem_filter.mp hq).2.1
    exact_mod_cast hpq.ne_zero
  have hcast : (((∏ q ∈ S, q : ℕ):ℝ)) = ∏ q ∈ S, (q:ℝ) := by push_cast; rfl
  rw [hcast,Real.log_prod hq] at hg
  have hpl : 0 < Real.log (P:ℝ) := Real.log_pos (by exact_mod_cast hP)
  change (S.toList.map (weight P)).sum ≤ _
  rw [Finset.sum_map_toList]
  unfold weight
  rw [← Finset.sum_div]
  exact div_le_div_of_nonneg_right hg hpl.le

theorem rowWeights_length_le (P n : ℕ) (hP : 1 < P) (hn : n ≠ 0)
    (K : ℝ) (hK : K < 2) (hnK : Real.log (n:ℝ) / Real.log (P:ℝ) ≤ K) :
    (rowWeights P n).length ≤ 3 := by
  have hsum := (rowWeights_sum_le P n hP hn).trans hnK
  have hhalf : ((highFactors P n).card:ℝ) * (1/2) ≤ (rowWeights P n).sum := by
    rw [rowWeights,Finset.sum_map_toList]
    calc
      _ = ∑ _q ∈ highFactors P n, (1/2:ℝ) := by simp [nsmul_eq_mul]
      _ ≤ _ := Finset.sum_le_sum (fun q hq => high_weight_half P n q hP hq)
  have hc : (highFactors P n).card ≤ 3 := by
    by_contra! h
    have h4 : (4:ℝ) ≤ ((highFactors P n).card:ℝ) := by exact_mod_cast h
    linarith
  simpa [rowWeights] using hc

/-- Uniform actual-integer version; only geometric log-height conditions. -/
theorem actual_row_budget (P n : ℕ) (K h s0 : ℝ) (hP : 1 < P)
    (hn : n ≠ 0) (hK : K < 2)
    (hnK : Real.log (n:ℝ) / Real.log (P:ℝ) ≤ K)
    (hh : 0 ≤ h) (hc : K-1/2 ≤ s0) (hd : s0 ≤ 4*h/3) :
    (rowWeights P n).sum ≤ h + deficit h (rowWeights P n) +
      pairCharge h s0 (rowWeights P n) + highTail h s0 (rowWeights P n) := by
  refine row_budget _ K h s0 (rowWeights_length_le P n hP hn K hK hnK)
    ?_ ((rowWeights_sum_le P n hP hn).trans hnK) hh hc hd
  intro x hx
  obtain ⟨q,hq,rfl⟩ := List.mem_map.mp hx
  exact high_weight_half P n q hP (by simpa using hq)

end Goldbach.M23DoubleCharge
#print axioms Goldbach.M23DoubleCharge.row_budget
#print axioms Goldbach.M23DoubleCharge.high_prod_dvd
#print axioms Goldbach.M23DoubleCharge.rowWeights_sum_le
#print axioms Goldbach.M23DoubleCharge.rowWeights_length_le
#print axioms Goldbach.M23DoubleCharge.actual_row_budget
