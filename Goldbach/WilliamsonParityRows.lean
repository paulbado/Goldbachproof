import Goldbach.WilliamsonFirstHeight

/-! # Simultaneous parity relations on prime rows

A single set of early rows suffices for all cutoffs. Every remaining row
has a parity relation supported on itself and strictly earlier chosen rows.
When the labels are the actual prime powers, this entails both a square
product and internal sharing of every power, including the highest ones.
No height or support estimate is required for the finite construction. -/

namespace WilliamsonMurII
open Finset

/-- All prime powers occurring on at least one of the selected rows. -/
open Classical in
noncomputable def powerLabels (N : ℕ) (J : Finset ℕ) : Finset ℕ :=
  (range (N + 1)).filter fun t =>
    (∃ r a : ℕ, Nat.Prime r ∧ 0 < a ∧ t = r ^ a) ∧ ∃ i ∈ J, t ∣ N - i

/-- Each label occurs on an even number of selected rows. -/
def PowerEven (N : ℕ) (L S : Finset ℕ) : Prop :=
  ∀ t ∈ L, #{i ∈ S | t ∣ N - i} % 2 = 0

private theorem parity_count (S T : Finset ℕ) (f : ℕ → Prop) [DecidablePred f] :
    #(((S \ T) ∪ (T \ S)).filter f) + 2 * #(S.filter f ∩ T.filter f) =
      #(S.filter f) + #(T.filter f) := by
  have he : ((S \ T) ∪ (T \ S)).filter f =
      (S.filter f \ T.filter f) ∪ (T.filter f \ S.filter f) := by
    ext i
    simp only [mem_filter, mem_union, mem_sdiff]
    tauto
  have hdis : Disjoint (S.filter f \ T.filter f) (T.filter f \ S.filter f) := by
    rw [disjoint_left]
    intro x hx hx'
    exact (mem_sdiff.1 hx).2 (mem_sdiff.1 hx').1
  rw [he, card_union_of_disjoint hdis]
  have h1 := card_sdiff_add_card_inter (S.filter f) (T.filter f)
  have h2 := card_sdiff_add_card_inter (T.filter f) (S.filter f)
  rw [inter_comm] at h2
  omega

private theorem parity_size {N : ℕ} {L A : Finset ℕ}
    (hind : ∀ S ⊆ A, PowerEven N L S → S = ∅) : #A ≤ #L := by
  classical
  let v : Finset ℕ → (↥L → Fin 2) :=
    fun S t => ⟨#{i ∈ S | t.val ∣ N - i} % 2, Nat.mod_lt _ (by decide)⟩
  have hinj : Set.InjOn v (A.powerset : Set (Finset ℕ)) := by
    intro S hS T hT he
    have hsub : (S \ T) ∪ (T \ S) ⊆ A := by
      intro i hi
      rcases mem_union.1 hi with h | h
      · exact (mem_powerset.1 hS) (mem_sdiff.1 h).1
      · exact (mem_powerset.1 hT) (mem_sdiff.1 h).1
    have hzero : PowerEven N L ((S \ T) ∪ (T \ S)) := by
      intro t ht
      have hv := congrArg Fin.val (congrFun he ⟨t, ht⟩)
      change #{i ∈ S | t ∣ N - i} % 2 = #{i ∈ T | t ∣ N - i} % 2 at hv
      have hcount := parity_count S T (fun i => t ∣ N - i)
      omega
    have hnil := hind _ hsub hzero
    ext i
    have hx : i ∉ (S \ T) ∪ (T \ S) := by rw [hnil]; simp
    simp only [mem_union, mem_sdiff] at hx
    tauto
  have hc : #A.powerset ≤ #(univ : Finset (↥L → Fin 2)) :=
    card_le_card_of_injOn v (fun _ _ => mem_univ _) hinj
  apply (Nat.pow_le_pow_iff_right (by decide : 1 < (2 : ℕ))).mp
  simpa [card_powerset, Fintype.card_fun] using hc

/-- One independent set controls every initial segment of J. -/
private theorem parity_build (N : ℕ) (L J : Finset ℕ) :
    ∃ A ⊆ J, (∀ S ⊆ A, PowerEven N L S → S = ∅) ∧
      ∀ i ∈ J, i ∉ A → ∃ S ⊆ A, (∀ j ∈ S, j < i) ∧ PowerEven N L (insert i S) := by
  classical
  induction J using Finset.induction_on_max with
  | empty => exact ⟨∅, by simp, by simp, by simp⟩
  | insert i J hmax ih =>
    obtain ⟨A, hA, hind, hgen⟩ := ih
    by_cases h : ∃ S ⊆ A, PowerEven N L (insert i S)
    · refine ⟨A, fun _ hx => mem_insert_of_mem (hA hx), hind, ?_⟩
      intro x hx hxa
      rcases mem_insert.1 hx with rfl | hx
      · obtain ⟨S, hS, hpar⟩ := h
        exact ⟨S, hS, fun j hj => hmax j (hA (hS hj)), hpar⟩
      · exact hgen x hx hxa
    · refine ⟨insert i A, insert_subset_insert i hA, ?_, ?_⟩
      · intro S hS hpar
        by_cases hi : i ∈ S
        · exfalso
          apply h
          refine ⟨S.erase i, ?_, by rwa [insert_erase hi]⟩
          intro j hj
          exact (mem_insert.1 (hS (mem_erase.1 hj).2)).resolve_left (mem_erase.1 hj).1
        · refine hind S ?_ hpar
          intro j hj
          rcases mem_insert.1 (hS hj) with rfl | hja
          · exact absurd hj hi
          · exact hja
      · intro x hx hxa
        have hxi : x ≠ i := fun he => hxa (mem_insert.2 (Or.inl he))
        obtain ⟨S, hS, hlt, hpar⟩ := hgen x ((mem_insert.1 hx).resolve_left hxi)
          (fun ha => hxa (mem_insert_of_mem ha))
        exact ⟨S, fun _ hj => mem_insert_of_mem (hS hj), hlt, hpar⟩

theorem parity_anchors (N : ℕ) (L J : Finset ℕ) :
    ∃ A ⊆ J, #A ≤ #L ∧
      ∀ i ∈ J, i ∉ A → ∃ S ⊆ A, (∀ j ∈ S, j < i) ∧ PowerEven N L (insert i S) := by
  obtain ⟨A, hA, hind, hgen⟩ := parity_build N L J
  exact ⟨A, hA, parity_size hind, hgen⟩

theorem mem_powerLabels_of_dvd {N i r a : ℕ} {J : Finset ℕ}
    (hi : i ∈ J) (hlt : i < N) (hr : Nat.Prime r) (ha : 0 < a)
    (hd : r ^ a ∣ N - i) : r ^ a ∈ powerLabels N J := by
  classical
  have hle := Nat.le_of_dvd (show 0 < N - i by omega) hd
  exact mem_filter.2 ⟨mem_range.2 (by omega), ⟨r, a, hr, ha, rfl⟩, i, hi, hd⟩

/-- For a parity relation on actual powers, every occurrence has a different
witness inside that same relation. -/
theorem parity_shared {N i r a : ℕ} {J S : Finset ℕ}
    (hS : S ⊆ J) (he : PowerEven N (powerLabels N J) S)
    (hi : i ∈ S) (hlt : i < N) (hr : Nat.Prime r) (ha : 0 < a)
    (hd : r ^ a ∣ N - i) :
    ∃ j ∈ S, j ≠ i ∧ r ^ a ∣ N - j := by
  have h := he _ (mem_powerLabels_of_dvd (hS hi) hlt hr ha hd)
  by_contra hn
  have hs : S.filter (fun j => r ^ a ∣ N - j) = {i} := by
    ext j
    rw [mem_filter, mem_singleton]
    constructor
    · rintro ⟨hj, hdj⟩
      by_contra hne
      exact hn ⟨j, hj, hne, hdj⟩
    · rintro rfl
      exact ⟨hi, hd⟩
  rw [hs, card_singleton] at h
  omega

/-- The relation remains deficient at any rank containing its rows. -/
theorem parity_persistent {N Q : ℕ} {J S : Finset ℕ}
    (hS : S ⊆ J) (he : PowerEven N (powerLabels N J) S)
    (hindex : ∀ i ∈ S, Index Q i) (hlt : ∀ i ∈ S, i < N) :
    ∀ i ∈ S, Deficient Q N i := by
  intro i hi
  refine ⟨hindex i hi, ?_⟩
  rintro ⟨r, a, hr, ha, hd, hpriv⟩
  obtain ⟨j, hj, hne, hdj⟩ := parity_shared hS he hi (hlt i hi) hr ha hd
  exact hpriv j (hindex j hj) hne hdj

theorem parity_product_square {N : ℕ} {J S : Finset ℕ}
    (hS : S ⊆ J) (he : PowerEven N (powerLabels N J) S)
    (hlt : ∀ i ∈ S, i < N) : IsSquare (∏ i ∈ S, (N - i)) := by
  classical
  have hpos : ∀ i ∈ S, N - i ≠ 0 := by
    intro i hi
    have := hlt i hi
    omega
  rw [Nat.isSquare_iff_even_factorization]
  intro q hq
  rw [Nat.factorization_prod hpos, Finsupp.coe_finsetSum, Finset.sum_apply]
  have hc : ∀ i ∈ S, (N - i).factorization q = #{a ∈ Ico 1 N | q ^ a ∣ N - i} := by
    intro i hi
    apply Nat.factorization_eq_card_pow_dvd_of_lt hq (Nat.pos_of_ne_zero (hpos i hi))
    calc N - i ≤ N := Nat.sub_le _ _
      _ < 2 ^ N := Nat.lt_two_pow_self
      _ ≤ q ^ N := Nat.pow_le_pow_left hq.two_le _
  rw [sum_congr rfl hc]
  simp only [card_filter]
  rw [sum_comm, Nat.even_iff]
  apply Nat.mod_eq_zero_of_dvd
  apply Finset.dvd_sum
  intro a ha
  rw [← card_filter]
  by_cases hmem : q ^ a ∈ powerLabels N J
  · exact Nat.dvd_of_mod_eq_zero (he _ hmem)
  · have hz : S.filter (fun i => q ^ a ∣ N - i) = ∅ := by
      rw [filter_eq_empty_iff]
      intro i hi hd
      exact hmem (mem_powerLabels_of_dvd (hS hi) (hlt i hi) hq (mem_Ico.1 ha).1 hd)
    rw [hz, card_empty]
    exact dvd_zero _

/-- A single set A controls all cutoffs. Each row outside A is deficient
at its very first rank, with an internally deficient square relation on
that row and strictly earlier rows of A. -/
theorem parity_all_ranks {P N : ℕ} (hPN : P < N) (J : Finset ℕ)
    (hJ : ∀ i ∈ J, Index P i) :
    ∃ A ⊆ J, #A ≤ #(powerLabels N J) ∧
      ∀ i ∈ J, i ∉ A → ∃ S ⊆ A, (∀ j ∈ S, j < i) ∧
        PowerEven N (powerLabels N J) (insert i S) ∧
        IsSquare (∏ j ∈ insert i S, (N - j)) ∧
        ∀ Q, i ≤ Q → ∀ j ∈ insert i S, Deficient Q N j := by
  obtain ⟨A, hA, hsize, hgen⟩ := parity_anchors N (powerLabels N J) J
  refine ⟨A, hA, hsize, ?_⟩
  intro i hi hia
  obtain ⟨S, hS, hlt, he⟩ := hgen i hi hia
  have hsub : insert i S ⊆ J := by
    intro j hj
    rcases mem_insert.1 hj with rfl | h
    · exact hi
    · exact hA (hS h)
  have hlow : ∀ j ∈ insert i S, j < N :=
    fun j hj => lt_of_le_of_lt (hJ j (hsub hj)).2.2 hPN
  refine ⟨S, hS, hlt, he, parity_product_square hsub he hlow, ?_⟩
  intro Q hQ
  refine parity_persistent hsub he ?_ hlow
  intro j hj
  have hjp := hJ j (hsub hj)
  refine ⟨hjp.1, hjp.2.1, ?_⟩
  rcases mem_insert.1 hj with rfl | h
  · exact hQ
  · exact le_trans (le_of_lt (hlt j h)) hQ

#print axioms parity_anchors
#print axioms parity_shared
#print axioms parity_persistent
#print axioms parity_product_square
#print axioms parity_all_ranks

/-- Parity is preserved by symmetric difference. -/
private theorem parity_xor {N : ℕ} {L S T : Finset ℕ}
    (hS : PowerEven N L S) (hT : PowerEven N L T) :
    PowerEven N L ((S \ T) ∪ (T \ S)) := by
  intro t ht
  have hs := hS t ht
  have ht' := hT t ht
  have hc := parity_count S T (fun i => t ∣ N - i)
  omega

/-- Every prescribed pattern outside A extends to a parity relation on J. -/
theorem parity_completion (N : ℕ) (L J : Finset ℕ) :
    ∃ A ⊆ J, #A ≤ #L ∧
      ∀ X ⊆ J \ A, ∃ U ⊆ J, U \ A = X ∧ PowerEven N L U := by
  classical
  obtain ⟨A, hA, hsize, hgen⟩ := parity_anchors N L J
  refine ⟨A, hA, hsize, ?_⟩
  intro X
  induction X using Finset.induction_on with
  | empty =>
    intro _
    exact ⟨∅, by simp, by simp, by simp [PowerEven]⟩
  | @insert i X hi ih =>
    intro hsub
    have hia := mem_sdiff.1 (hsub (mem_insert_self i X))
    obtain ⟨S, hS, _, hpar⟩ := hgen i hia.1 hia.2
    obtain ⟨U, hU, hUA, he⟩ := ih (fun _ hx => hsub (mem_insert_of_mem hx))
    have hV : insert i S ⊆ J := by
      intro j hj
      rcases mem_insert.1 hj with rfl | h
      · exact hia.1
      · exact hA (hS h)
    refine ⟨_, ?_, ?_, parity_xor he hpar⟩
    · intro j hj
      rcases mem_union.1 hj with h | h
      · exact hU (mem_sdiff.1 h).1
      · exact hV (mem_sdiff.1 h).1
    · have hiu : i ∉ U := by
        intro hi'
        apply hi
        rw [← hUA]
        exact mem_sdiff.2 ⟨hi', hia.2⟩
      rw [← hUA]
      ext j
      by_cases hja : j ∈ A
      · have hne : j ≠ i := fun h => hia.2 (h ▸ hja)
        simp [hja, hne]
      · have hjs : j ∉ S := fun h => hja (hS h)
        by_cases hji : j = i
        · subst j
          simp [hja, hiu]
        · simp [hji, hjs, hja]

open Classical in
noncomputable def parityRelations (N : ℕ) (L J : Finset ℕ) : Finset (Finset ℕ) :=
  J.powerset.filter (PowerEven N L)

/-- There are exponentially many relations when there are few labels. -/
theorem parity_count_lower (N : ℕ) (L J : Finset ℕ) :
    2 ^ (#J - #L) ≤ #(parityRelations N L J) := by
  classical
  obtain ⟨A, hA, hsize, hgen⟩ := parity_completion N L J
  have hc : #(J \ A).powerset ≤ #(parityRelations N L J) := by
    apply card_le_card_of_surjOn (fun U : Finset ℕ => U \ A)
    intro X hX
    obtain ⟨U, hU, hUA, he⟩ := hgen X (mem_powerset.1 hX)
    exact ⟨U, mem_filter.2 ⟨mem_powerset.2 hU, he⟩, hUA⟩
  rw [card_powerset, card_sdiff_of_subset hA] at hc
  exact le_trans (Nat.pow_le_pow_right (by decide) (by omega)) hc

#print axioms parity_completion
#print axioms parity_count_lower
end WilliamsonMurII
