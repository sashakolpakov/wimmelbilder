import Mathlib.GroupTheory.SpecificGroups.Cyclic

namespace Wimmelbilder.CyclicQuotientCount

variable {G Q : Type*} [Group G] [Group Q] [Fintype G]

/-- Every fiber of a surjective group homomorphism has the cardinality of its kernel. -/
theorem card_preimage (f : G →* Q) (hf : Function.Surjective f)
    (s : Finset Q) [DecidableEq Q] :
    (Finset.univ.filter (fun x : G => f x ∈ s)).card = s.card * Nat.card f.ker := by
  classical
  rw [← Finset.sum_card_fiberwise_eq_card_filter Finset.univ s f]
  apply Finset.sum_const_nat
  intro q _
  have h := Nat.card_congr (MonoidHom.fiberEquivKerOfSurjective hf q)
  change Nat.card {x : G // f x = q} = _ at h
  simpa only [Nat.card_eq_fintype_card, Fintype.card_subtype] using h

/-- The preimage of the nongenerators in a cyclic quotient of order `r` has
cardinality `(r - φ(r)) * |ker f|`. -/
theorem card_nongenerator_preimage [Fintype Q] [IsCyclic Q] (f : G →* Q)
    (hf : Function.Surjective f) :
    (Finset.univ.filter (fun x : G => orderOf (f x) ≠ Fintype.card Q)).card =
      (Fintype.card Q - (Fintype.card Q).totient) * Nat.card f.ker := by
  classical
  let s := Finset.univ.filter (fun q : Q => orderOf q ≠ Fintype.card Q)
  have htotal := Finset.card_filter_add_card_filter_not
    (s := (Finset.univ : Finset Q)) (fun q => orderOf q = Fintype.card Q)
  rw [IsCyclic.card_orderOf_eq_totient (α := Q) dvd_rfl, Finset.card_univ] at htotal
  have hs : s.card = Fintype.card Q - (Fintype.card Q).totient := by
    dsimp only [s]
    exact Nat.eq_sub_of_add_eq (by simpa only [Nat.add_comm] using htotal)
  simpa only [s, Finset.mem_filter, Finset.mem_univ, true_and] using
    (card_preimage f hf s).trans (congrArg (· * Nat.card f.ker) hs)

end Wimmelbilder.CyclicQuotientCount
