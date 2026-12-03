import Mathlib.LinearAlgebra.Pi
import Mathlib.Algebra.Order.Field.Rat

/-! Exact coefficient-space Schur elimination. All inverse positivity and
pivot identities are explicit hypotheses. No arithmetic source, phase,
class-group, rate, or complexity theorem is asserted. -/

namespace PositiveSchur

set_option autoImplicit false

variable {ι κ ν W : Type*} [AddCommGroup W] [Module ℚ W]

def Nonneg {α : Type*} (v : α → ℚ) : Prop := ∀ i, 0 ≤ v i

variable (E : (ι → ℚ) →ₗ[ℚ] W) (F : (κ → ℚ) →ₗ[ℚ] W)
  (G : (ν → ℚ) →ₗ[ℚ] W) (π : W →ₗ[ℚ] (κ → ℚ))
  (A : (κ → ℚ) ≃ₗ[ℚ] (κ → ℚ))

def correction (z : ν → ℚ) : κ → ℚ := -A.symm (π (G z))

def reduced (z : ν → ℚ) : W := G z + F (correction G π A z)

/-- The pivot equation forces the eliminated coefficients uniquely. -/
theorem forced_pivot_coeff
    (hE : ∀ u, π (E u) = 0) (hF : ∀ x, π (F x) = A x)
    (u : ι → ℚ) (x : κ → ℚ) (z : ν → ℚ)
    (h : E u + F x + G z = 0) : x = correction G π A z := by
  have hp := congrArg π h
  simp only [map_add, map_zero, hE u, hF x, zero_add] at hp
  have hax : A x = -π (G z) := eq_neg_of_add_eq_zero_left hp
  calc
    x = A.symm (A x) := (A.symm_apply_apply x).symm
    _ = A.symm (-π (G z)) := congrArg A.symm hax
    _ = correction G π A z := by simp only [correction, map_neg]

/-- Exact Schur kernel equivalence, before imposing coefficient signs. -/
theorem kernel_schur_iff
    (hE : ∀ u, π (E u) = 0) (hF : ∀ x, π (F x) = A x)
    (u : ι → ℚ) (x : κ → ℚ) (z : ν → ℚ) :
    E u + F x + G z = 0 ↔
      x = correction G π A z ∧ E u + reduced F G π A z = 0 := by
  constructor
  · intro h
    have hx := forced_pivot_coeff E F G π A hE hF u x z h
    refine ⟨hx, ?_⟩
    simpa only [reduced, hx, add_assoc, add_comm, add_left_comm] using h
  · intro h
    obtain ⟨hx, hsum⟩ := h
    simpa only [reduced, hx, add_assoc, add_comm, add_left_comm] using hsum

/-- Nonzero nonnegative kernels are preserved in both directions.
`hInv` and `hG` are the inverse-positivity and nonpositive-pivot premises;
the arithmetic triangular-birth argument supplying them is external. -/
theorem nonnegative_kernel_iff
    (hE : ∀ u, π (E u) = 0) (hF : ∀ x, π (F x) = A x)
    (hInv : ∀ v, Nonneg v → Nonneg (A.symm v))
    (hG : ∀ z, Nonneg z → Nonneg (-(π (G z)))) :
    (∃ u x z, Nonneg u ∧ Nonneg x ∧ Nonneg z ∧
      (u ≠ 0 ∨ x ≠ 0 ∨ z ≠ 0) ∧ E u + F x + G z = 0) ↔
    (∃ u z, Nonneg u ∧ Nonneg z ∧
      (u ≠ 0 ∨ z ≠ 0) ∧ E u + reduced F G π A z = 0) := by
  constructor
  · intro h
    obtain ⟨u, x, z, hu, hxpos, hz, hn, hsum⟩ := h
    obtain ⟨hx, hred⟩ := (kernel_schur_iff E F G π A hE hF u x z).mp hsum
    refine ⟨u, z, hu, hz, ?_, hred⟩
    by_cases hu0 : u = 0
    · right
      intro hz0
      have hx0 : x = 0 := by simpa only [correction, hz0, map_zero, neg_zero] using hx
      obtain hnu | hnx | hnz := hn
      · exact hnu hu0
      · exact hnx hx0
      · exact hnz hz0
    · exact Or.inl hu0
  · intro h
    obtain ⟨u, z, hu, hz, hn, hred⟩ := h
    have hc : Nonneg (correction G π A z) := by
      have hh := hInv (-(π (G z))) (hG z hz)
      simpa only [correction, map_neg] using hh
    refine ⟨u, correction G π A z, z, hu, hc, hz, ?_, ?_⟩
    · obtain hnu | hnz := hn
      · exact Or.inl hnu
      · exact Or.inr (Or.inr hnz)
    · exact (kernel_schur_iff E F G π A hE hF u
        (correction G π A z) z).mpr ⟨rfl, hred⟩

end PositiveSchur

#print axioms PositiveSchur.forced_pivot_coeff
#print axioms PositiveSchur.kernel_schur_iff
#print axioms PositiveSchur.nonnegative_kernel_iff
