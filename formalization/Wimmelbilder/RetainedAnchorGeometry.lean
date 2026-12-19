import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

namespace SemiprimeDiscussion.RetainedAnchorGeometry

open scoped BigOperators

variable {G J F : Type*} [Field F]

/-- Total first-admission mass over a finite set of geometries and images. -/
def admissionMass (S : Finset G) (I : Finset J) (w : G → F) (a : G → J → F) : F :=
  ∑ g ∈ S, w g * ∑ j ∈ I, a g j

/-- Conditioning on first admission gives total mass one. -/
theorem posterior_sum (S : Finset G) (I : Finset J) (w : G → F) (a : G → J → F)
    (h : admissionMass S I w a ≠ 0) :
    (∑ g ∈ S, ∑ j ∈ I, w g * a g j / admissionMass S I w a) = 1 := by
  simp only [div_eq_mul_inv, ← Finset.sum_mul, ← Finset.mul_sum]
  exact mul_inv_cancel₀ h

/-- Number of images with positive probability for a nonnegative mass function. -/
noncomputable def imageCount (I : Finset J) (a : J → F) : ℕ := by
  classical
  exact (I.filter fun j => a j ≠ 0).card

/-- At a retained geometry each supported image contributes one copy of its retry cost
after multiplying by its first-admission mass. -/
theorem weighted_retry_sum (I : Finset J) (a : J → F) (b : F) :
    (∑ j ∈ I, a j * (b / a j)) = (imageCount I a : F) * b := by
  classical
  calc
    _ = ∑ j ∈ I, if a j ≠ 0 then b else 0 := by
      apply Finset.sum_congr rfl
      intro j _
      by_cases hj : a j = 0
      · simp [hj]
      · simp [hj, div_eq_mul_inv, mul_left_comm]
    _ = _ := by rw [← Finset.sum_filter]; simp [imageCount]

/-- The retained-pair cost averaged over the first-admission posterior. Here
`b g` is the mean cost of one repeat and the split rate on image `j` is `a g j / 2`. -/
theorem posterior_retry_cost (S : Finset G) (I : Finset J) (w b : G → F)
    (a : G → J → F) :
    (∑ g ∈ S, ∑ j ∈ I,
      (w g * a g j / admissionMass S I w a) * (2 * b g / a g j)) =
      (∑ g ∈ S, w g * (imageCount I (a g) : F) * (2 * b g)) /
        admissionMass S I w a := by
  let δ := admissionMass S I w a
  change (∑ g ∈ S, ∑ j ∈ I, w g * a g j / δ * (2 * b g / a g j)) = _
  calc
    _ = ∑ g ∈ S, (w g * ∑ j ∈ I, a g j * (2 * b g / a g j)) / δ := by
      apply Finset.sum_congr rfl
      intro g _
      simp only [Finset.mul_sum, div_eq_mul_inv, Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro j _
      ring
    _ = _ := by
      simp_rw [weighted_retry_sum]
      simp only [← mul_assoc, div_eq_mul_inv, ← Finset.sum_mul, δ]

/-- Adding the first-admission cost to the posterior retry cost allows a distinct
mean cost for a fresh geometry and for a repeat at that geometry. -/
theorem total_cost (S : Finset G) (I : Finset J) (w fresh repeatCost : G → F)
    (a : G → J → F) :
    (∑ g ∈ S, w g * fresh g) / admissionMass S I w a +
      (∑ g ∈ S, ∑ j ∈ I,
        (w g * a g j / admissionMass S I w a) * (2 * repeatCost g / a g j)) =
      (∑ g ∈ S, w g * (fresh g + (imageCount I (a g) : F) * (2 * repeatCost g))) /
        admissionMass S I w a := by
  rw [posterior_retry_cost, ← add_div]
  simp only [mul_add, ← mul_assoc, Finset.sum_add_distrib]

#print axioms posterior_sum
#print axioms weighted_retry_sum
#print axioms posterior_retry_cost
#print axioms total_cost

end SemiprimeDiscussion.RetainedAnchorGeometry
