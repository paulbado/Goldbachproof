import Goldbach.WilliamsonParityRows

/-! # Disjoint equal products with exact counts at every earlier rank

The labels can include arbitrary divisors in addition to all prime powers.
A row outside a common set A has an exact signed relation involving that
row and only earlier members of A. The bound uses the actual multiplicity
of each label. The analytic estimates on these multiplicities are separate. -/

namespace WilliamsonMurII
open Finset

def SameCounts (N : ℕ) (L S T : Finset ℕ) : Prop :=
  ∀ t ∈ L, #{i ∈ S | t ∣ N - i} = #{i ∈ T | t ∣ N - i}

private def CountFree (N : ℕ) (L A : Finset ℕ) : Prop :=
  ∀ S ⊆ A, ∀ T ⊆ A, Disjoint S T → SameCounts N L S T → S = ∅ ∧ T = ∅

private theorem sameCounts_diff {N : ℕ} {L S T : Finset ℕ}
    (he : SameCounts N L S T) : SameCounts N L (S \ T) (T \ S) := by
  intro t ht
  let f : ℕ → Prop := fun i => t ∣ N - i
  letI : DecidablePred f := fun i => inferInstanceAs (Decidable (t ∣ N - i))
  have hd : ∀ X Y : Finset ℕ, (X \ Y).filter f = X.filter f \ Y.filter f := by
    intro X Y
    ext i
    simp only [mem_filter, mem_sdiff]
    tauto
  change #((S \ T).filter f) = #((T \ S).filter f)
  rw [hd, hd]
  have h1 := card_sdiff_add_card_inter (S.filter f) (T.filter f)
  have h2 := card_sdiff_add_card_inter (T.filter f) (S.filter f)
  rw [inter_comm] at h2
  have hh : #(S.filter f) = #(T.filter f) := he t ht
  omega

/-- Number of possible vectors of counts using independent bounds for their coordinates. -/
def countCapacity (N : ℕ) (L J : Finset ℕ) : ℕ :=
  ∏ t : ↥L, (#{i ∈ J | t.val ∣ N - i} + 1)

private theorem countFree_size {N : ℕ} {L A J : Finset ℕ}
    (hA : A ⊆ J) (hf : CountFree N L A) : 2 ^ #A ≤ countCapacity N L J := by
  classical
  let B : ↥L → ℕ := fun t => #{i ∈ J | t.val ∣ N - i} + 1
  let v : Finset ℕ → (∀ t : ↥L, Fin (B t)) := fun S t =>
    ⟨#{i ∈ S ∩ J | t.val ∣ N - i}, Nat.lt_succ_of_le (by
      apply card_le_card
      intro i hi
      exact mem_filter.2 ⟨(mem_inter.1 (mem_filter.1 hi).1).2, (mem_filter.1 hi).2⟩)⟩
  have hinj : Set.InjOn v (A.powerset : Set (Finset ℕ)) := by
    intro S hS T hT h
    have hs := mem_powerset.1 hS
    have ht := mem_powerset.1 hT
    have he : SameCounts N L S T := by
      intro t htl
      have hval := congrArg Fin.val (congrFun h ⟨t, htl⟩)
      change #{i ∈ S ∩ J | t ∣ N - i} = #{i ∈ T ∩ J | t ∣ N - i} at hval
      rwa [inter_eq_left.mpr (Subset.trans hs hA), inter_eq_left.mpr (Subset.trans ht hA)] at hval
    have hdis : Disjoint (S \ T) (T \ S) := by
      rw [disjoint_left]
      intro i hi hj
      exact (mem_sdiff.1 hi).2 (mem_sdiff.1 hj).1
    obtain ⟨h1, h2⟩ := hf (S \ T) (fun _ hi => hs (mem_sdiff.1 hi).1)
      (T \ S) (fun _ hi => ht (mem_sdiff.1 hi).1) hdis (sameCounts_diff he)
    ext i
    have h3 : i ∉ S \ T := by rw [h1]; simp
    have h4 : i ∉ T \ S := by rw [h2]; simp
    simp only [mem_sdiff] at h3 h4
    tauto
  have hc : #A.powerset ≤ #(univ : Finset (∀ t : ↥L, Fin (B t))) :=
    card_le_card_of_injOn v (fun _ _ => mem_univ _) hinj
  simpa [card_powerset, countCapacity, Fintype.card_pi, B] using hc

private theorem sameCounts_build (N : ℕ) (L J : Finset ℕ) :
    ∃ A ⊆ J, CountFree N L A ∧
      ∀ i ∈ J, i ∉ A → ∃ S T : Finset ℕ, i ∈ S ∧ Disjoint S T ∧
        (∀ j ∈ S ∪ T, j = i ∨ (j ∈ A ∧ j < i)) ∧ SameCounts N L S T := by
  classical
  induction J using Finset.induction_on_max with
  | empty => exact ⟨∅, by simp, by simp [CountFree], by simp⟩
  | insert i J hmax ih =>
    obtain ⟨A, hA, hf, hgen⟩ := ih
    by_cases hnew : CountFree N L (insert i A)
    · refine ⟨insert i A, insert_subset_insert i hA, hnew, ?_⟩
      intro x hx hxa
      have hxi : x ≠ i := fun h => hxa (mem_insert.2 (Or.inl h))
      obtain ⟨S, T, hs, hd, hlt, he⟩ := hgen x ((mem_insert.1 hx).resolve_left hxi)
        (fun ha => hxa (mem_insert_of_mem ha))
      refine ⟨S, T, hs, hd, ?_, he⟩
      intro j hj
      exact (hlt j hj).imp_right (fun h => ⟨mem_insert_of_mem h.1, h.2⟩)
    · refine ⟨A, fun _ hx => mem_insert_of_mem (hA hx), hf, ?_⟩
      intro x hx hxa
      rcases mem_insert.1 hx with hxi | hx
      · subst x
        unfold CountFree at hnew
        push Not at hnew
        obtain ⟨S, hs, T, ht, hd, he, hne⟩ := hnew
        have hlt : ∀ j ∈ S ∪ T, j = i ∨ (j ∈ A ∧ j < i) := by
          intro j hj
          have ha := union_subset hs ht hj
          rcases mem_insert.1 ha with h | h
          · exact Or.inl h
          · exact Or.inr ⟨h, hmax j (hA h)⟩
        by_cases hi : i ∈ S
        · exact ⟨S, T, hi, hd, hlt, he⟩
        by_cases hi' : i ∈ T
        · refine ⟨T, S, hi', hd.symm, ?_, fun t hh => (he t hh).symm⟩
          rwa [union_comm]
        have hS : S ⊆ A := fun j hj => (mem_insert.1 (hs hj)).resolve_left
          (fun h => hi (h ▸ hj))
        have hT : T ⊆ A := fun j hj => (mem_insert.1 (ht hj)).resolve_left
          (fun h => hi' (h ▸ hj))
        obtain ⟨h1, h2⟩ := hf S hS T hT hd he
        simp [h1, h2] at hne
      · exact hgen x hx hxa

private theorem product_valuation {N q : ℕ} (S : Finset ℕ)
    (hS : ∀ i ∈ S, i < N) (hq : Nat.Prime q) :
    (∏ i ∈ S, (N - i)).factorization q =
      ∑ a ∈ Ico 1 N, #{i ∈ S | q ^ a ∣ N - i} := by
  classical
  have hpos : ∀ i ∈ S, N - i ≠ 0 := by
    intro i hi
    have := hS i hi
    omega
  rw [Nat.factorization_prod hpos, Finsupp.coe_finsetSum, Finset.sum_apply]
  have hc : ∀ i ∈ S, (N - i).factorization q = #{a ∈ Ico 1 N | q ^ a ∣ N - i} := by
    intro i hi
    apply Nat.factorization_eq_card_pow_dvd_of_lt hq (Nat.pos_of_ne_zero (hpos i hi))
    calc N - i ≤ N := Nat.sub_le _ _
      _ < 2 ^ N := Nat.lt_two_pow_self
      _ ≤ q ^ N := Nat.pow_le_pow_left hq.two_le _
  rw [sum_congr rfl hc]
  simp only [card_filter]
  rw [sum_comm]

theorem sameCounts_product {N : ℕ} {L J S T : Finset ℕ}
    (hL : powerLabels N J ⊆ L) (hlt : ∀ i ∈ J, i < N)
    (hS : S ⊆ J) (hT : T ⊆ J) (he : SameCounts N L S T) :
    (∏ i ∈ S, (N - i)) = ∏ j ∈ T, (N - j) := by
  have hpos : ∀ i ∈ J, N - i ≠ 0 := by
    intro i hi
    have := hlt i hi
    omega
  apply Nat.eq_of_factorization_eq
    (prod_ne_zero_iff.mpr (fun i hi => hpos i (hS hi)))
    (prod_ne_zero_iff.mpr (fun i hi => hpos i (hT hi)))
  intro q
  by_cases hq : Nat.Prime q
  · rw [product_valuation S (fun i hi => hlt i (hS hi)) hq,
      product_valuation T (fun i hi => hlt i (hT hi)) hq]
    apply sum_congr rfl
    intro a ha
    by_cases hmem : q ^ a ∈ L
    · exact he _ hmem
    · have hz : ∀ U ⊆ J, U.filter (fun i => q ^ a ∣ N - i) = ∅ := by
        intro U hu
        rw [filter_eq_empty_iff]
        intro i hi hd
        exact hmem (hL (mem_powerLabels_of_dvd (hu hi) (hlt i (hu hi)) hq
          (mem_Ico.1 ha).1 hd))
      rw [hz S hS, hz T hT]
  · simp [Nat.factorization_eq_zero_of_not_prime _ hq]

/-- At all cutoffs at once, each non-anchor row i lies in one of two
disjoint sets of equal size and equal product. For each tracked divisor
the two counts are identical. Every other row belongs to the same common
anchor set and has smaller index. -/
theorem balanced_all_ranks {P N : ℕ} (hPN : P < N) (L J : Finset ℕ)
    (hJ : ∀ i ∈ J, Index P i) (hL : powerLabels N J ⊆ L) (hone : 1 ∈ L) :
    ∃ A ⊆ J, 2 ^ #A ≤ countCapacity N L J ∧
      ∀ i ∈ J, i ∉ A → ∃ S T : Finset ℕ, i ∈ S ∧ Disjoint S T ∧
        (∀ j ∈ S ∪ T, j = i ∨ (j ∈ A ∧ j < i)) ∧ SameCounts N L S T ∧
        #S = #T ∧ (∏ j ∈ S, (N - j)) = (∏ j ∈ T, (N - j)) ∧
        ∀ Q, i ≤ Q → ∀ j ∈ S ∪ T, Deficient Q N j := by
  obtain ⟨A, hA, hf, hgen⟩ := sameCounts_build N L J
  refine ⟨A, hA, countFree_size hA hf, ?_⟩
  intro i hi hia
  obtain ⟨S, T, hsi, hd, hlt, he⟩ := hgen i hi hia
  have hsub : S ∪ T ⊆ J := by
    intro j hj
    rcases hlt j hj with h | h
    · exact h.symm ▸ hi
    · exact hA h.1
  have hlow : ∀ j ∈ J, j < N :=
    fun j hj => lt_of_le_of_lt (hJ j hj).2.2 hPN
  have hprod := sameCounts_product hL hlow
    (fun _ hj => hsub (mem_union.2 (Or.inl hj)))
    (fun _ hj => hsub (mem_union.2 (Or.inr hj))) he
  refine ⟨S, T, hsi, hd, hlt, he, by simpa using he 1 hone, hprod, ?_⟩
  have hpar : PowerEven N (powerLabels N J) (S ∪ T) := by
    intro t ht
    have hdis : Disjoint (S.filter (fun i => t ∣ N - i)) (T.filter (fun i => t ∣ N - i)) :=
      hd.mono (filter_subset _ _) (filter_subset _ _)
    rw [filter_union, card_union_of_disjoint hdis, he t (hL ht)]
    omega
  intro Q hQ
  refine parity_persistent hsub hpar ?_ (fun j hj => hlow j (hsub hj))
  intro j hj
  have hjp := hJ j (hsub hj)
  refine ⟨hjp.1, hjp.2.1, ?_⟩
  rcases hlt j hj with h | h
  · omega
  · exact le_trans (le_of_lt h.2) hQ

/-- A maximal disjoint pair covers all but a set whose powerset fits in
the original count capacity. Both halves have every label count in common. -/
theorem balanced_partition {P N : ℕ} (hPN : P < N) (L J : Finset ℕ)
    (hJ : ∀ i ∈ J, Index P i) (hL : powerLabels N J ⊆ L) (hone : 1 ∈ L) :
    ∃ S ⊆ J, ∃ T ⊆ J, Disjoint S T ∧ SameCounts N L S T ∧ #S = #T ∧
      (∏ j ∈ S, (N - j)) = (∏ j ∈ T, (N - j)) ∧
      2 ^ #(J \ (S ∪ T)) ≤ countCapacity N L J ∧
      ∀ j ∈ S ∪ T, Deficient P N j := by
  classical
  let good : Finset (Finset ℕ) := J.powerset.filter fun U =>
    ∃ S T : Finset ℕ, U = S ∪ T ∧ Disjoint S T ∧ SameCounts N L S T
  have hne : good.Nonempty := by
    refine ⟨∅, mem_filter.2 ⟨mem_powerset.2 (empty_subset J),
      ∅, ∅, by simp, by simp, ?_⟩⟩
    intro t ht
    rfl
  obtain ⟨U, hu, hm⟩ := exists_max_image good Finset.card hne
  obtain ⟨hsub, S, T, rfl, hst, he⟩ := mem_filter.1 hu
  have hsu := mem_powerset.1 hsub
  have hs : S ⊆ J := fun _ h => hsu (mem_union.2 (Or.inl h))
  have ht : T ⊆ J := fun _ h => hsu (mem_union.2 (Or.inr h))
  have hlow : ∀ i ∈ J, i < N := fun i hi => lt_of_le_of_lt (hJ i hi).2.2 hPN
  have hf : CountFree N L (J \ (S ∪ T)) := by
    intro X hx Y hy hxy hcounts
    have hx' : X ⊆ J := fun _ h => (mem_sdiff.1 (hx h)).1
    have hy' : Y ⊆ J := fun _ h => (mem_sdiff.1 (hy h)).1
    have hd : Disjoint (S ∪ T) (X ∪ Y) := by
      rw [disjoint_left]
      intro i hi hj
      exact (mem_sdiff.1 (union_subset hx hy hj)).2 hi
    have hdx : Disjoint S X := hd.mono (fun _ h => mem_union.2 (Or.inl h))
      (fun _ h => mem_union.2 (Or.inl h))
    have hdy : Disjoint T Y := hd.mono (fun _ h => mem_union.2 (Or.inr h))
      (fun _ h => mem_union.2 (Or.inr h))
    have hbig : (S ∪ T) ∪ (X ∪ Y) ∈ good := by
      refine mem_filter.2 ⟨mem_powerset.2 (union_subset hsu (union_subset hx' hy')),
        S ∪ X, T ∪ Y, ?_, ?_, ?_⟩
      · ext i
        simp only [mem_union]
        tauto
      · rw [disjoint_left]
        intro i h1 h2
        rcases mem_union.1 h1 with h1 | h1 <;> rcases mem_union.1 h2 with h2 | h2
        · exact disjoint_left.1 hst h1 h2
        · exact disjoint_left.1 hd (mem_union.2 (Or.inl h1)) (mem_union.2 (Or.inr h2))
        · exact disjoint_left.1 hd (mem_union.2 (Or.inr h2)) (mem_union.2 (Or.inl h1))
        · exact disjoint_left.1 hxy h1 h2
      · intro t htl
        rw [filter_union, filter_union,
          card_union_of_disjoint (hdx.mono (filter_subset _ _) (filter_subset _ _)),
          card_union_of_disjoint (hdy.mono (filter_subset _ _) (filter_subset _ _)),
          he t htl, hcounts t htl]
    have hh := hm _ hbig
    rw [card_union_of_disjoint hd, card_union_of_disjoint hxy] at hh
    exact ⟨card_eq_zero.mp (by omega), card_eq_zero.mp (by omega)⟩
  refine ⟨S, hs, T, ht, hst, he, by simpa using he 1 hone,
    sameCounts_product hL hlow hs ht he,
    countFree_size (fun _ h => (mem_sdiff.1 h).1) hf, ?_⟩
  have hpar : PowerEven N (powerLabels N J) (S ∪ T) := by
    intro t htl
    have hd : Disjoint (S.filter (fun i => t ∣ N - i)) (T.filter (fun i => t ∣ N - i)) :=
      hst.mono (filter_subset _ _) (filter_subset _ _)
    rw [filter_union, card_union_of_disjoint hd, he t (hL htl)]
    omega
  exact parity_persistent hsu hpar (fun i hi => hJ i (hsu hi))
    (fun i hi => hlow i (hsu hi))

#print axioms balanced_partition
#print axioms sameCounts_product
#print axioms balanced_all_ranks

end WilliamsonMurII
