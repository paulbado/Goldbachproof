import Mathlib
open scoped BigOperators
set_option autoImplicit false
namespace Goldbach.M23PeelingCore

/-- Simultaneous deletion, not independent row-level robustness. Each
modulus is charged at most once; all remaining witness fibers are internal. -/
theorem peel_core_aux {α β : Type*} [DecidableEq α] [DecidableEq β]
    (own : β → Finset α) (B : β → ℕ) (n : ℕ)
    (S : Finset α) (T : Finset β) (hT : T.card ≤ n) :
    ∃ C ⊆ S, S.card ≤ C.card + ∑ t ∈ T, B t ∧
      ∀ t ∈ T, (C ∩ own t).card = 0 ∨ B t < (C ∩ own t).card := by
  classical
  induction n generalizing S T with
  | zero =>
    have hnil : T = ∅ := Finset.card_eq_zero.mp (by omega)
    subst T
    exact ⟨S,by simp,by simp,by simp⟩
  | succ n ih =>
    by_cases hgood : ∀ t ∈ T, (S ∩ own t).card = 0 ∨ B t < (S ∩ own t).card
    · exact ⟨S,by simp,by omega,hgood⟩
    · push_neg at hgood
      obtain ⟨t,ht,hpos,hsmall⟩ := hgood
      let S' := S \ own t
      have he : (T.erase t).card ≤ n := by
        rw [Finset.card_erase_of_mem ht]
        omega
      obtain ⟨C,hC,hcount,hrest⟩ := ih S' (T.erase t) he
      have hsub : S' ⊆ S := Finset.sdiff_subset
      have hsplit : S'.card+(S ∩ own t).card=S.card := by
        exact Finset.card_sdiff_add_card_inter S (own t)
      have hsum : (∑ u ∈ T.erase t, B u)+B t = ∑ u ∈ T, B u :=
        Finset.sum_erase_add _ _ ht
      refine ⟨C,hC.trans hsub,by omega,?_⟩
      intro u hu
      by_cases hut : u=t
      · subst u
        left
        apply Finset.card_eq_zero.mpr
        apply Finset.eq_empty_iff_forall_notMem.mpr
        intro x hx
        obtain ⟨hxC,hxown⟩ := Finset.mem_inter.mp hx
        exact (Finset.mem_sdiff.mp (hC hxC)).2 hxown
      · exact hrest u (Finset.mem_erase.mpr ⟨hut,hu⟩)

theorem peel_core {α β : Type*} [DecidableEq α] [DecidableEq β]
    (S : Finset α) (T : Finset β) (own : β → Finset α) (B : β → ℕ) :
    ∃ C ⊆ S, S.card ≤ C.card + ∑ t ∈ T, B t ∧
      ∀ t ∈ T, (C ∩ own t).card = 0 ∨ B t < (C ∩ own t).card :=
  peel_core_aux own B T.card S T le_rfl

#print axioms peel_core_aux
#print axioms peel_core
end Goldbach.M23PeelingCore
