import Mathlib.Data.Fintype.Card
import Mathlib.Data.Rat.Defs
import Mathlib.Logic.Equiv.Basic

namespace SemiprimeDiscussion

/-! Finite acceptance counts for a supplied rank-to-candidate bijection.
    Candidates are distinct elements of the supplied type: auxiliary
    witness multiplicities are not silently identified. No construction
    of the equivalence, unranking algorithm, or random generator is checked
    by these statements. -/

/-- Restricting an explicit unranking equivalence to accepted elements
    gives an equivalence of the two accepted subtypes. -/
def acceptedRanksEquiv {C : Type*} {Z : ℕ}
    (unrank : Fin Z ≃ C) (verified : C → Prop) :
    {r : Fin Z // verified (unrank r)} ≃ {c : C // verified c} :=
  unrank.subtypeEquivOfSubtype

/-- Every verified candidate is represented by exactly one accepted rank. -/
theorem ranked_verified_card
    {C : Type*} [Fintype C] {Z : ℕ}
    (unrank : Fin Z ≃ C) (verified : C → Prop) [DecidablePred verified] :
    Fintype.card {r : Fin Z // verified (unrank r)} =
      Fintype.card {c : C // verified c} :=
  Fintype.card_congr (acceptedRanksEquiv unrank verified)

/-- The supplied equivalence also checks the total number of candidates. -/
theorem ranked_candidate_card
    {C : Type*} [Fintype C] {Z : ℕ} (unrank : Fin Z ≃ C) :
    Fintype.card C = Z := by
  simpa using (Fintype.card_congr unrank).symm

/-- Normalized accepted-rank count. Its interpretation as a uniform finite
    probability requires Z > 0 and an actually uniform choice of rank.
    At Z = 0, rational division gives zero by convention. -/
def rankedAcceptanceFraction
    {C : Type*} {Z : ℕ} (unrank : Fin Z ≃ C)
    (verified : C → Prop) [DecidablePred verified] : ℚ :=
  (Fintype.card {r : Fin Z // verified (unrank r)} : ℚ) / (Z : ℚ)

/-- The finite uniform law k/Z, stated as an equality of normalized counts.
    No independence or repeated-attempt probability is asserted. -/
theorem ranked_acceptance_fraction
    {C : Type*} [Fintype C] {Z : ℕ}
    (unrank : Fin Z ≃ C) (verified : C → Prop) [DecidablePred verified] :
    rankedAcceptanceFraction unrank verified =
      (Fintype.card {c : C // verified c} : ℚ) / (Z : ℚ) := by
  unfold rankedAcceptanceFraction
  rw [ranked_verified_card unrank verified]

/-- Equivalently, normalize the accepted-candidate count by the size of
    the candidate set itself. -/
theorem ranked_acceptance_candidate_fraction
    {C : Type*} [Fintype C] {Z : ℕ}
    (unrank : Fin Z ≃ C) (verified : C → Prop) [DecidablePred verified] :
    rankedAcceptanceFraction unrank verified =
      (Fintype.card {c : C // verified c} : ℚ) / (Fintype.card C : ℚ) := by
  rw [ranked_acceptance_fraction unrank verified, ranked_candidate_card unrank]

/-- The first a ranks of Fin (a+b) form precisely a Fin a block. This is
    the elementary cardinality invariant of a binary unranking split. -/
def rankedLeftBlockEquiv (a b : ℕ) :
    {r : Fin (a + b) // r.val < a} ≃ Fin a where
  toFun r := ⟨r.val.val, r.property⟩
  invFun r := ⟨Fin.castAdd b r, r.isLt⟩
  left_inv r := by
    apply Subtype.ext
    apply Fin.ext
    rfl
  right_inv r := by
    apply Fin.ext
    rfl

theorem ranked_left_block_card (a b : ℕ) :
    Fintype.card {r : Fin (a + b) // r.val < a} = a := by
  simpa using Fintype.card_congr (rankedLeftBlockEquiv a b)

#print axioms acceptedRanksEquiv
#print axioms ranked_verified_card
#print axioms ranked_candidate_card
#print axioms ranked_acceptance_fraction
#print axioms ranked_acceptance_candidate_fraction
#print axioms ranked_left_block_card

end SemiprimeDiscussion
