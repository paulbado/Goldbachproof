import Goldbach.M23HyperbolaSieve

open scoped BigOperators
namespace Goldbach.M23StationarySieve
open Goldbach.M23HyperbolaSieve

/-- Explicit decomposition of the actual residue-pair locus into q=0 and q≠0.
No coprimality hypothesis on N. -/
noncomputable def rootEquiv {p : ℕ} [Fact p.Prime] (N : ZMod p) :
    {x : ZMod p × ZMod p // localRoot N x.1 x.2} ≃
      (ZMod p ⊕ {q : ZMod p // q ≠ 0}) := by
  classical
  refine {
    toFun := fun x => if h : x.val.2 = 0 then Sum.inl x.val.1
      else Sum.inr ⟨x.val.2,h⟩
    invFun := fun s => match s with
      | Sum.inl b => ⟨(b,0),(localRoot_iff N b 0).2 (Or.inl rfl)⟩
      | Sum.inr q => ⟨(N/q.val,q.val),(nonzero_q_root N (N/q.val) q.val q.property).2 rfl⟩
    left_inv := ?_
    right_inv := ?_ }
  · rintro ⟨⟨b,q⟩,hroot⟩
    by_cases hq : q = 0
    · subst q
      simp
    · have hb : b = N/q := (nonzero_q_root N b q hq).1 hroot
      subst b
      simp [hq]
  · intro s
    cases s with
    | inl b => simp
    | inr q => simp [q.property]

theorem root_card {p : ℕ} [Fact p.Prime] (N : ZMod p) :
    Nat.card {x : ZMod p × ZMod p // localRoot N x.1 x.2} = 2*p-1 := by
  classical
  letI : Fintype {x : ZMod p × ZMod p // localRoot N x.1 x.2} := Fintype.ofFinite _
  rw [Nat.card_eq_fintype_card]
  calc
    _ = Fintype.card (ZMod p ⊕ {q : ZMod p // q ≠ 0}) := Fintype.card_congr (rootEquiv N)
    _ = p + (p-1) := by
      rw [Fintype.card_sum, Fintype.card_subtype_compl (fun q : ZMod p => q = 0),
        Fintype.card_subtype_eq, ZMod.card]
    _ = _ := by omega

/-- The two active-frequency terms, before taking square roots. T=kM.
Only the elementary cardinal bounds s≤d and s≤T/J enter. -/
theorem active_square_terms {s d J T : ℝ}
    (hs : 0 ≤ s) (hd : 0 < d) (hJ : 0 < J) (hT : 0 < T)
    (hcard : s ≤ d) (hwidth : s*J ≤ T) :
    s*(T/d) ≤ T ∧ s*(J^2*d/T) ≤ J*d := by
  constructor
  · rw [← mul_div_assoc, div_le_iff₀ hd]
    exact mul_le_mul_of_nonneg_right hcard hT.le
  · rw [← mul_div_assoc, div_le_iff₀ hT]
    have h := mul_le_mul_of_nonneg_right hwidth (show 0 ≤ J*d by positivity)
    nlinarith only [h]

def RMSBand (a b e s target : ℚ) : Prop :=
  0 < e ∧ 0 < s ∧ a ≤ b ∧ s+b/3 < 1 ∧
  3*s/2+(b-1+e)/2 < 1 ∧ 2*s<1 ∧ s+2-a<1 ∧
  s<a/3 ∧ b<2*(1-e) ∧
  (1-2*e)/a ≤ target ∧ a-1-2*e^2/(1-e)-8*e/s^2 > 3/10000

theorem rms_bands :
    RMSBand (5/3) (16679/10000) (1601/100000) (43859/100000) (726/1250) ∧
    RMSBand (16679/10000) (421/250) (313/20000) (1733/4000) (726/1250) ∧
    RMSBand (421/250) (7/4) (11/1000) (9/25) (726/1250) := by
  norm_num [RMSBand]

def WeilBand (a b e s target : ℚ) : Prop :=
  0 < e ∧ 0 < s ∧ a ≤ b ∧ s+b/3 < 1 ∧ 2*s<1 ∧ s+2-a<1 ∧
  s<a/3 ∧ s/2<2*(1-e)-b ∧ (1-2*e)/a ≤ target ∧
  a-1-2*e^2/(1-e)-8*e/s^2 > 1/5000

theorem weil_bands :
    WeilBand (5/3) (166727/100000) (821/50000) (2776/6250) (5803/10000) ∧
    WeilBand (166727/100000) (8374/5000) (13/800) (8833/20000) (5803/10000) ∧
    WeilBand (8374/5000) (7/4) (703/50000) (40847/100000) (5803/10000) := by
  norm_num [WeilBand]

end Goldbach.M23StationarySieve

#print axioms Goldbach.M23StationarySieve.rootEquiv
#print axioms Goldbach.M23StationarySieve.root_card
#print axioms Goldbach.M23StationarySieve.active_square_terms
#print axioms Goldbach.M23StationarySieve.rms_bands
#print axioms Goldbach.M23StationarySieve.weil_bands
