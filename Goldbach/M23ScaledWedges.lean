import Goldbach.M23RobustDeficits
import Goldbach.M23LocalDeficits
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23ScaledWedges
open M23OwnerMoments
open WilliamsonMurII

def otherOwners (P N t i : ℕ) : Finset ℕ :=
  (ownerRows P N t).erase i

theorem ownerRows_index {P N t i : ℕ} (hi : i ∈ ownerRows P N t) :
    Index P i ∧ t ∣ N-i := by
  obtain ⟨hi',hd⟩ := Finset.mem_filter.mp hi
  obtain ⟨hir,hpr⟩ := Finset.mem_filter.mp hi'
  obtain ⟨hip,hi2⟩ := hpr
  have hiP := Finset.mem_range.mp hir
  have hi1 := hip.two_le
  exact ⟨⟨hip,by omega,by omega⟩,hd⟩

theorem otherOwners_card {P N t i : ℕ} (hi : i ∈ ownerRows P N t) :
    (otherOwners P N t i).card = ownerCount P N t-1 := by
  classical
  simp [otherOwners,ownerCount,Finset.card_erase_of_mem hi]

def scaledFragileRows (P N : ℕ) (T : Finset ℕ) (B : ℕ → ℕ) : Finset ℕ :=
  (T.filter (fun t => ownerCount P N t ≤ B t)).biUnion (ownerRows P N)

theorem scaledFragileRows_card (P N : ℕ) (T : Finset ℕ) (B : ℕ → ℕ) :
    (scaledFragileRows P N T B).card ≤ ∑ t ∈ T, B t := by
  classical
  calc
    _ ≤ ∑ t ∈ T.filter (fun t => ownerCount P N t ≤ B t), ownerCount P N t :=
      Finset.card_biUnion_le
    _ ≤ ∑ t ∈ T.filter (fun t => ownerCount P N t ≤ B t), B t :=
      Finset.sum_le_sum (fun t ht => (Finset.mem_filter.mp ht).2)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      (fun t _ _ => Nat.zero_le _)

theorem scaled_others {P N t i : ℕ} (T : Finset ℕ) (B : ℕ → ℕ)
    (ht : t ∈ T) (hi : i ∈ ownerRows P N t)
    (hgood : i ∉ scaledFragileRows P N T B) :
    B t ≤ (otherOwners P N t i).card := by
  have h : B t < ownerCount P N t := by
    by_contra hn
    apply hgood
    exact Finset.mem_biUnion.mpr ⟨t,Finset.mem_filter.mpr ⟨ht,by omega⟩,hi⟩
  rw [otherOwners_card hi]
  omega

theorem high_other_disjoint {P N q r i : ℕ}
    (hPN : P < N) (hqi : i ∈ ownerRows P N q) (hri : i ∈ ownerRows P N r)
    (hcop : Nat.Coprime q r) (hodd : (q*r)%2=1) (hbig : P-3 < 2*(q*r)) :
    Disjoint (otherOwners P N q i) (otherOwners P N r i) := by
  classical
  rw [Finset.disjoint_left]
  intro j hjq hjr
  obtain ⟨hji,hjq'⟩ := Finset.mem_erase.mp hjq
  have hjr' := (Finset.mem_erase.mp hjr).2
  obtain ⟨hi,hiq⟩ := ownerRows_index hqi
  have hir := (ownerRows_index hri).2
  obtain ⟨hj,hjq''⟩ := ownerRows_index hjq'
  have hjr'' := (ownerRows_index hjr').2
  have hdi := hcop.mul_dvd_of_dvd_of_dvd hiq hir
  have hdj := hcop.mul_dvd_of_dvd_of_dvd hjq'' hjr''
  have hg := shared_odd_gap hPN hi hj (Ne.symm hji) hodd hdi hdj
  have hiP := hi.2.2
  have hi3 := hi.2.1
  have hjP := hj.2.2
  have hj3 := hj.2.1
  omega

theorem high_pair_distinct {P N q r i j k : ℕ}
    (hPN : P < N) (hqi : i ∈ ownerRows P N q) (hri : i ∈ ownerRows P N r)
    (hcop : Nat.Coprime q r) (hodd : (q*r)%2=1) (hbig : P-3 < 2*(q*r))
    (hj : j ∈ otherOwners P N q i) (hk : k ∈ otherOwners P N r i) :
    j ≠ i ∧ k ≠ i ∧ j ≠ k := by
  refine ⟨(Finset.mem_erase.mp hj).1,(Finset.mem_erase.mp hk).1,?_⟩
  intro h
  subst k
  exact (Finset.disjoint_left.mp (high_other_disjoint hPN hqi hri hcop hodd hbig)) hj hk

theorem weighted_pair_bound {P N q r i S : ℕ}
    (hqi : i ∈ ownerRows P N q) (hri : i ∈ ownerRows P N r)
    (hcop : Nat.Coprime q r) (hPN : P < N)
    (hq : S ≤ q*(otherOwners P N q i).card)
    (hr : S ≤ r*(otherOwners P N r i).card) :
    S*S ≤ N*((otherOwners P N q i).product (otherOwners P N r i)).card := by
  obtain ⟨hi,hiq⟩ := ownerRows_index hqi
  have hir := (ownerRows_index hri).2
  have hd := hcop.mul_dvd_of_dvd_of_dvd hiq hir
  have hiP := hi.2.2
  have hpos : 0 < N-i := by omega
  have hqr : q*r ≤ N := (Nat.le_of_dvd hpos hd).trans (Nat.sub_le N i)
  change S*S ≤ N*((otherOwners P N q i) ×ˢ (otherOwners P N r i)).card
  rw [Finset.card_product]
  calc
    S*S ≤ (q*(otherOwners P N q i).card)*(r*(otherOwners P N r i).card) :=
      Nat.mul_le_mul hq hr
    _ = (q*r)*((otherOwners P N q i).card*(otherOwners P N r i).card) := by ring
    _ ≤ _ := Nat.mul_le_mul_right _ hqr

def wedgePairs (P N : ℕ) (C : Finset ℕ) (q r : ℕ → ℕ) : ℕ :=
  ∑ i ∈ C, ((otherOwners P N (q i) i).product (otherOwners P N (r i) i)).card

/-- Exact finite lower bound after summing the separate per-center products. -/
theorem weighted_wedge_lower (P N S : ℕ) (C : Finset ℕ) (q r : ℕ → ℕ)
    (hPN : P < N)
    (hdata : ∀ i ∈ C, i ∈ ownerRows P N (q i) ∧ i ∈ ownerRows P N (r i) ∧
      Nat.Coprime (q i) (r i) ∧ S ≤ q i*(otherOwners P N (q i) i).card ∧
      S ≤ r i*(otherOwners P N (r i) i).card) :
    C.card*(S*S) ≤ N*wedgePairs P N C q r := by
  unfold wedgePairs
  rw [Finset.mul_sum]
  calc
    C.card*(S*S) = ∑ _i ∈ C, S*S := by simp
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro i hi
      obtain ⟨hqi,hri,hcop,hq,hr⟩ := hdata i hi
      exact weighted_pair_bound hqi hri hcop hPN hq hr

theorem disjoint_stock_budget {P N q r i : ℕ}
    (hPN : P < N) (hqi : i ∈ ownerRows P N q) (hri : i ∈ ownerRows P N r)
    (hcop : Nat.Coprime q r) (hodd : (q*r)%2=1) (hbig : P-3 < 2*(q*r)) :
    (otherOwners P N q i).card+(otherOwners P N r i).card ≤
      (M23RowCount.oddLabels P).card-1 := by
  classical
  have hd := high_other_disjoint hPN hqi hri hcop hodd hbig
  have hsub : otherOwners P N q i ∪ otherOwners P N r i ⊆
      (M23RowCount.oddLabels P).erase i := by
    intro j hj
    rcases Finset.mem_union.mp hj with hjq | hjr
    · obtain ⟨hne,hmem⟩ := Finset.mem_erase.mp hjq
      exact Finset.mem_erase.mpr ⟨hne,(Finset.mem_filter.mp hmem).1⟩
    · obtain ⟨hne,hmem⟩ := Finset.mem_erase.mp hjr
      exact Finset.mem_erase.mpr ⟨hne,(Finset.mem_filter.mp hmem).1⟩
  have hh := Finset.card_le_card hsub
  rw [Finset.card_union_of_disjoint hd,Finset.card_erase_of_mem ((Finset.mem_filter.mp hqi).1)] at hh
  exact hh

#print axioms ownerRows_index
#print axioms otherOwners_card
#print axioms scaledFragileRows_card
#print axioms scaled_others
#print axioms high_other_disjoint
#print axioms high_pair_distinct
#print axioms weighted_pair_bound
#print axioms weighted_wedge_lower
#print axioms disjoint_stock_budget
end Goldbach.M23ScaledWedges
