import Goldbach.M23DoubleCharge
namespace Goldbach.M23PolygonCharge
open Goldbach.M23RowCount Goldbach.M23DoubleCharge

def inside (a b : ℝ) : Prop :=
  a+b ≤ 131/100 ∧ max a b + min a b / 2 ≤ 997/1000

theorem small_sum_inside (a b : ℝ) (ha : (1/2:ℝ) ≤ a)
    (hb : (1/2:ℝ) ≤ b) (hs : a+b ≤ 1247/1000) : inside a b := by
  constructor
  · linarith
  · rcases le_total a b with hab | hba
    · rw [max_eq_right hab,min_eq_left hab]; linarith
    · rw [max_eq_left hba,min_eq_right hba]; linarith

theorem outside_short_cofactor_exponent (a b K : ℝ)
    (ha : (1/2:ℝ) ≤ a) (hb : (1/2:ℝ) ≤ b)
    (hK : K ≤ 168/100) (h : ¬ inside a b) :
    K-(a+b) < 433/1000 := by
  have hs : (1247/1000:ℝ) < a+b := lt_of_not_ge (fun h' => h (small_sum_inside a b ha hb h'))
  linarith

noncomputable def charge (a b : ℝ) : ℝ := by
  classical
  exact if a+b ≤ 1181/1000 then (a+b)/2-(9217/10000)/3
    else if inside a b then a+b-9217/10000 else 0

noncomputable def pairs : List ℝ → ℝ
  | [] => 0
  | a::xs => (xs.map (fun b => charge a b)).sum + pairs xs

noncomputable def tail : List ℝ → ℝ
  | [a,b] => by
      classical
      exact if inside a b then 0 else min a (9217/10000) + min b (9217/10000)-9217/10000
  | _ => 0

theorem row_budget (xs : List ℝ) (K : ℝ)
    (hlen : xs.length ≤ 3) (hw : ∀ x ∈ xs, (1/2:ℝ) ≤ x)
    (hsum : xs.sum ≤ K) (hK : K ≤ 168/100) :
    xs.sum ≤ 9217/10000 + deficit (9217/10000) xs + pairs xs + tail xs := by
  classical
  rcases xs with _ | ⟨a,xs⟩
  · norm_num [deficit,pairs,tail]
  rcases xs with _ | ⟨b,xs⟩
  · simp [deficit,pairs,tail] <;> linarith [min_le_right a (9217/10000:ℝ)]
  rcases xs with _ | ⟨c,xs⟩
  · have ha : (1/2:ℝ) ≤ a := hw a (by simp)
    have hb : (1/2:ℝ) ≤ b := hw b (by simp)
    by_cases hab : a+b ≤ (1181/1000:ℝ)
    · have hi : inside a b := small_sum_inside a b ha hb (by linarith)
      simp [deficit,pairs,tail,charge,hab,hi] <;>
        linarith [min_le_left a (9217/10000:ℝ), min_le_left b (9217/10000:ℝ)]
    · by_cases hi : inside a b
      · simp [deficit,pairs,tail,charge,hab,hi] <;>
          linarith [min_le_left a (9217/10000:ℝ), min_le_left b (9217/10000:ℝ)]
      · simp [deficit,pairs,tail,charge,hab,hi] <;> linarith
  rcases xs with _ | ⟨d,xs⟩
  · have ha : (1/2:ℝ) ≤ a := hw a (by simp)
    have hb : (1/2:ℝ) ≤ b := hw b (by simp)
    have hc : (1/2:ℝ) ≤ c := hw c (by simp)
    simp at hsum
    have hab : a+b ≤ (1181/1000:ℝ) := by linarith
    have hac : a+c ≤ (1181/1000:ℝ) := by linarith
    have hbc : b+c ≤ (1181/1000:ℝ) := by linarith
    simp [deficit,pairs,tail,charge,hab,hac,hbc] <;>
      linarith [min_le_left a (9217/10000:ℝ), min_le_left b (9217/10000:ℝ),
        min_le_left c (9217/10000:ℝ)]
  · simp at hlen <;> omega

theorem actual_row_budget (P n : ℕ) (K : ℝ) (hP : 1 < P)
    (hn : n ≠ 0) (hK : K ≤ 168/100)
    (hnK : Real.log (n:ℝ) / Real.log (P:ℝ) ≤ K) :
    (rowWeights P n).sum ≤ 9217/10000 + deficit (9217/10000) (rowWeights P n) +
      pairs (rowWeights P n) + tail (rowWeights P n) := by
  have hK' : K < 2 := by linarith
  refine row_budget _ K (rowWeights_length_le P n hP hn K hK' hnK)
    ?_ ((rowWeights_sum_le P n hP hn).trans hnK) hK
  intro x hx
  obtain ⟨q,hq,rfl⟩ := List.mem_map.mp hx
  exact high_weight_half P n q hP (by simpa using hq)

end Goldbach.M23PolygonCharge
#print axioms Goldbach.M23PolygonCharge.small_sum_inside
#print axioms Goldbach.M23PolygonCharge.outside_short_cofactor_exponent
#print axioms Goldbach.M23PolygonCharge.row_budget
#print axioms Goldbach.M23PolygonCharge.actual_row_budget
