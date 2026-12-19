import Goldbach.WilliamsonBalancedRows

/-! # Simultaneous equal counts in disjoint classes

The finite obstruction is a sunflower-free family on the uncovered rows.
No quantitative estimate about sunflower-free families is assumed here.
A common label count can be witnessed in every part of the packing.
-/

namespace WilliamsonMurII
open Finset

/-- A common core and disjoint petals. At least one petal must be nonempty.
Every sunflower of at least two distinct sets has this property. -/
def RowFlower (r : ℕ) (F : Finset (Finset ℕ)) : Prop :=
  ∃ (X : Fin r → Finset ℕ) (C : Finset ℕ),
    (∀ a, X a ∈ F ∧ C ⊆ X a) ∧
    (∀ a b, a ≠ b → Disjoint (X a \ C) (X b \ C)) ∧
    ∃ a, (X a \ C).Nonempty

def RowPack {r : ℕ} (N : ℕ) (L J : Finset ℕ) (S : Fin r → Finset ℕ) : Prop :=
  (∀ a, S a ⊆ J) ∧ (∀ a b, a ≠ b → Disjoint (S a) (S b)) ∧
    ∀ a b, SameCounts N L (S a) (S b)

def packedRows {r : ℕ} (S : Fin r → Finset ℕ) : Finset ℕ :=
  univ.biUnion S

theorem mem_packedRows {r i : ℕ} {S : Fin r → Finset ℕ} :
    i ∈ packedRows S ↔ ∃ a, i ∈ S a := by
  simp [packedRows]

private theorem pack_add {r N : ℕ} {L J : Finset ℕ} {S T : Fin r → Finset ℕ}
    (hs : RowPack N L J S) (ht : RowPack N L (J \ packedRows S) T) :
    RowPack N L J (fun a => S a ∪ T a) := by
  have hd : ∀ a b, Disjoint (S a) (T b) := by
    intro a b
    rw [disjoint_left]
    intro i hi hj
    exact (mem_sdiff.1 (ht.1 b hj)).2 (mem_packedRows.2 ⟨a, hi⟩)
  refine ⟨fun a => union_subset (hs.1 a) (fun _ h => (mem_sdiff.1 (ht.1 a h)).1), ?_, ?_⟩
  · intro a b hab
    rw [disjoint_left]
    intro i hi hj
    rcases mem_union.1 hi with hi | hi <;> rcases mem_union.1 hj with hj | hj
    · exact disjoint_left.1 (hs.2.1 a b hab) hi hj
    · exact disjoint_left.1 (hd a b) hi hj
    · exact disjoint_left.1 (hd b a) hj hi
    · exact disjoint_left.1 (ht.2.1 a b hab) hi hj
  · intro a b t htl
    rw [filter_union, filter_union,
        card_union_of_disjoint ((hd a a).mono (filter_subset _ _) (filter_subset _ _)),
        card_union_of_disjoint ((hd b b).mono (filter_subset _ _) (filter_subset _ _)),
        hs.2.2 a b t htl, ht.2.2 a b t htl]

private theorem pack_of_flower {r N : ℕ} {L R : Finset ℕ} {F : Finset (Finset ℕ)}
    (hr : F ⊆ R.powerset)
    (he : ∀ X ∈ F, ∀ Y ∈ F, SameCounts N L X Y) (hf : RowFlower r F) :
    ∃ T : Fin r → Finset ℕ, RowPack N L R T ∧ (packedRows T).Nonempty := by
  obtain ⟨X, C, hx, hd, a, i, hi⟩ := hf
  refine ⟨fun b => X b \ C, ⟨?_, hd, ?_⟩, i, mem_packedRows.2 ⟨a, hi⟩⟩
  · intro b j hj
    exact mem_powerset.1 (hr (hx b).1) (mem_sdiff.1 hj).1
  · intro b c t htl
    have hsplit : ∀ d, #{j ∈ X d \ C | t ∣ N - j} + #{j ∈ C | t ∣ N - j} =
        #{j ∈ X d | t ∣ N - j} := by
      intro d
      have hd' : Disjoint ((X d \ C).filter (fun j => t ∣ N - j))
          (C.filter (fun j => t ∣ N - j)) := by
        rw [disjoint_left]
        intro j hj hk
        exact (mem_sdiff.1 (mem_filter.1 hj).1).2 (mem_filter.1 hk).1
      rw [← card_union_of_disjoint hd', ← filter_union, sdiff_union_of_subset (hx d).2]
    exact Nat.add_right_cancel ((hsplit b).trans
      ((he _ (hx b).1 _ (hx c).1 t htl).trans (hsplit c).symm))

/-- The largest count fiber on R has size at least 2^|R| divided by the
count capacity on J. -/
private theorem large_count_fiber (N : ℕ) (L J R : Finset ℕ) (hR : R ⊆ J) :
    ∃ F ⊆ R.powerset, (∀ X ∈ F, ∀ Y ∈ F, SameCounts N L X Y) ∧
      2 ^ #R ≤ countCapacity N L J * #F := by
  classical
  let B : ↥L → ℕ := fun t => #{i ∈ J | t.val ∣ N - i} + 1
  let v : Finset ℕ → (∀ t : ↥L, Fin (B t)) := fun X t =>
    ⟨#{i ∈ X ∩ J | t.val ∣ N - i}, Nat.lt_succ_of_le (by
      apply card_le_card
      intro i hi
      exact mem_filter.2 ⟨(mem_inter.1 (mem_filter.1 hi).1).2, (mem_filter.1 hi).2⟩)⟩
  let allV := (univ : Finset (∀ t : ↥L, Fin (B t)))
  let fiber := fun b => R.powerset.filter (fun X => v X = b)
  have hne : allV.Nonempty := ⟨v ∅, mem_univ _⟩
  obtain ⟨b, _, hmax⟩ := exists_max_image allV (fun x => #(fiber x)) hne
  refine ⟨fiber b, filter_subset _ _, ?_, ?_⟩
  · intro X hX Y hY t htl
    obtain ⟨hx, hx'⟩ := mem_filter.1 hX
    obtain ⟨hy, hy'⟩ := mem_filter.1 hY
    have hval := congrArg Fin.val (congrFun (hx'.trans hy'.symm) ⟨t, htl⟩)
    change #{i ∈ X ∩ J | t ∣ N - i} = #{i ∈ Y ∩ J | t ∣ N - i} at hval
    rwa [inter_eq_left.mpr (Subset.trans (mem_powerset.1 hx) hR),
         inter_eq_left.mpr (Subset.trans (mem_powerset.1 hy) hR)] at hval
  · have hs : ∑ x ∈ allV, #(fiber x) = 2 ^ #R := by
      simp only [fiber, card_filter]
      rw [sum_comm]
      simp [allV]
    rw [← hs]
    calc
      _ ≤ ∑ _x ∈ allV, #(fiber b) := sum_le_sum hmax
      _ = countCapacity N L J * #(fiber b) := by
        simp [allV, countCapacity, Fintype.card_pi, B]

/-- A maximal r-way packing has a large sunflower-free count fiber on its
remainder. This finite statement separates the extremal input. -/
theorem row_packing_obstruction (r N : ℕ) (L J : Finset ℕ) :
    ∃ S : Fin r → Finset ℕ, RowPack N L J S ∧
      ∃ F ⊆ (J \ packedRows S).powerset, ¬ RowFlower r F ∧
        2 ^ #(J \ packedRows S) ≤ countCapacity N L J * #F := by
  classical
  let good := J.powerset.filter (fun U =>
    ∃ S : Fin r → Finset ℕ, U = packedRows S ∧ RowPack N L J S)
  have hne : good.Nonempty := by
    refine ⟨∅, mem_filter.2 ⟨mem_powerset.2 (empty_subset _), fun _ => ∅,
      by ext i; simp [mem_packedRows], ?_⟩⟩
    simp [RowPack, SameCounts]
  obtain ⟨U, hu, hm⟩ := exists_max_image good Finset.card hne
  obtain ⟨_, S, rfl, hs⟩ := mem_filter.1 hu
  obtain ⟨F, hF, he, hcard⟩ := large_count_fiber N L J (J \ packedRows S)
    (fun _ h => (mem_sdiff.1 h).1)
  refine ⟨S, hs, F, hF, ?_, hcard⟩
  intro hf
  obtain ⟨T, ht, i, hi⟩ := pack_of_flower hF he hf
  let V := fun a => S a ∪ T a
  have hv : RowPack N L J V := pack_add hs ht
  have hv' : packedRows V ∈ good := by
    refine mem_filter.2 ⟨mem_powerset.2 ?_, V, rfl, hv⟩
    intro j hj
    obtain ⟨a, ha⟩ := mem_packedRows.1 hj
    exact hv.1 a ha
  have hlt : packedRows S ⊂ packedRows V := by
    refine ⟨?_, ?_⟩
    · intro j hj
      obtain ⟨a, ha⟩ := mem_packedRows.1 hj
      exact mem_packedRows.2 ⟨a, mem_union.2 (Or.inl ha)⟩
    · intro hsub
      obtain ⟨a, ha⟩ := mem_packedRows.1 hi
      exact (mem_sdiff.1 (ht.1 a ha)).2
        (hsub (mem_packedRows.2 ⟨a, mem_union.2 (Or.inr ha)⟩))
  exact (not_lt_of_ge (hm _ hv')) (card_lt_card hlt)

/-- For any two classes the products agree, as do their sizes. -/
theorem rowPack_products {r N : ℕ} {L J : Finset ℕ} {S : Fin r → Finset ℕ}
    (hs : RowPack N L J S) (hl : powerLabels N J ⊆ L) (hone : 1 ∈ L)
    (hlt : ∀ i ∈ J, i < N) (a b : Fin r) :
    #(S a) = #(S b) ∧ (∏ i ∈ S a, (N - i)) = ∏ j ∈ S b, (N - j) := by
  exact ⟨by simpa using hs.2.2 a b 1 hone,
    sameCounts_product hl hlt (hs.1 a) (hs.1 b) (hs.2.2 a b)⟩

/-- Every tracked divisor on a covered row occurs on at least r distinct
rows of the packing, one in each class. -/
theorem rowPack_witnesses {r N i t : ℕ} {L J : Finset ℕ} {S : Fin r → Finset ℕ}
    (hs : RowPack N L J S) (hi : i ∈ packedRows S) (ht : t ∈ L)
    (hd : t ∣ N - i) :
    ∃ f : Fin r → ℕ, Function.Injective f ∧ ∀ a, f a ∈ S a ∧ t ∣ N - f a := by
  obtain ⟨b, hb⟩ := mem_packedRows.1 hi
  have hpos : 0 < #{j ∈ S b | t ∣ N - j} := card_pos.2 ⟨i, mem_filter.2 ⟨hb, hd⟩⟩
  have hw : ∀ a, ∃ j, j ∈ S a ∧ t ∣ N - j := by
    intro a
    have h : 0 < #{j ∈ S a | t ∣ N - j} := by rwa [hs.2.2 a b t ht]
    obtain ⟨j, hj⟩ := card_pos.1 h
    exact ⟨j, mem_filter.1 hj⟩
  choose f hf using hw
  refine ⟨f, ?_, hf⟩
  intro a c he
  by_contra hne
  exact disjoint_left.1 (hs.2.1 a c hne) (hf a).1 (he.symm ▸ (hf c).1)

/-- With at least two classes every covered row has all its prime powers
shared at the original rank. -/
theorem rowPack_deficient {r P N : ℕ} {L J : Finset ℕ} {S : Fin r → Finset ℕ}
    (hs : RowPack N L J S) (hr : 2 ≤ r) (hPN : P < N)
    (hJ : ∀ i ∈ J, Index P i) (hL : powerLabels N J ⊆ L) :
    ∀ i ∈ packedRows S, Deficient P N i := by
  intro i hi
  obtain ⟨b, hb⟩ := mem_packedRows.1 hi
  have hiJ := hs.1 b hb
  have hiP := hJ i hiJ
  refine ⟨hiP, ?_⟩
  rintro ⟨q, e, hq, he, hd, hpriv⟩
  have ht := hL (mem_powerLabels_of_dvd hiJ (lt_of_le_of_lt hiP.2.2 hPN) hq he hd)
  obtain ⟨f, hf, hw⟩ := rowPack_witnesses hs hi ht hd
  have hall : ∀ a, f a = i := by
    intro a
    by_contra hne
    exact hpriv (f a) (hJ _ (hs.1 a (hw a).1)) hne (hw a).2
  have hh := hf ((hall ⟨0, by omega⟩).trans (hall ⟨1, by omega⟩).symm)
  have : (0 : ℕ) = 1 := congrArg Fin.val hh
  omega

#print axioms row_packing_obstruction
#print axioms rowPack_products
#print axioms rowPack_witnesses
#print axioms rowPack_deficient

end WilliamsonMurII
