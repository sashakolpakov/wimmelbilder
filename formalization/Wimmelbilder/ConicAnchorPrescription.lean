import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace SemiprimeDiscussion.ConicAnchorPrescription

variable {F : Type*} [Field F]

/-- The rational coordinates at parameter `s` satisfy the conic equation. -/
theorem conic_coordinates (u v s : F) (hs : 1 - v * s ^ 2 ≠ 0) :
    let x := u * s ^ 2 / (1 - v * s ^ 2)
    let y := u * s / (1 - v * s ^ 2)
    y ^ 2 = x * (u + v * x) := by
  let t := 1 - v * s ^ 2
  have ht : t ≠ 0 := hs
  have hsum : u + v * (u * s ^ 2 / t) = u / t := by
    apply (eq_div_iff ht).2
    rw [add_mul, mul_assoc, div_mul_cancel₀ _ ht]
    dsimp [t]
    ring
  change (u * s / t) ^ 2 = u * s ^ 2 / t * (u + v * (u * s ^ 2 / t))
  rw [hsum, div_pow, div_mul_div_comm, pow_two t]
  ring

/-- At a residue field of the anchor, `c₀ = 0`. For degree `2 * (k + 1)`,
calibrating the given scaled derivative `D` is equivalent to prescribing
a square root of the inverse twisted residue `R * u`. -/
theorem derivative_calibration_iff
    {d k : ℕ} (hd : d = 2 * (k + 1))
    {D c₀ c₁ c₂ u v R : F} (hc₀ : c₀ = 0) (hu : u ≠ 0)
    (hv : v ≠ 0) (hR : R ≠ 0)
    (hD : D = u ^ (d - 1) * (c₁ ^ 2 - 2 * c₀ * c₂ - (d : F) * v * c₀ ^ 2) / v ^ d) :
    D = R⁻¹ ↔ (u ^ k * c₁ / v ^ (k + 1)) ^ 2 = (R * u)⁻¹ := by
  have hdeg : d - 1 = k * 2 + 1 := by omega
  have hden : v ^ d = (v ^ (k + 1)) ^ 2 := by
    rw [hd, Nat.mul_comm 2 (k + 1), pow_mul]
  have hfactor : D = u * (u ^ k * c₁ / v ^ (k + 1)) ^ 2 := by
    rw [hD, hc₀, hdeg, pow_succ, pow_mul, hden, div_pow, ← mul_div_assoc]
    apply (div_left_inj' (pow_ne_zero _ (pow_ne_zero _ hv))).2
    ring
  rw [hfactor]
  constructor
  · intro h
    apply mul_left_cancel₀ hu
    rw [h]
    field_simp [hu, hR]
  · intro h
    rw [h]
    field_simp [hu, hR]

#print axioms conic_coordinates
#print axioms derivative_calibration_iff

/-- Two public square residues may determine the helper product while its
global square certificate returns a root of the second residue. -/
theorem two_square_readout {A : Type*} [CommRing A]
    (R S W P y : A) (hW : R * W = 1) (hP : R * P = S)
    (hy : y ^ 2 = W * P) : (R * y) ^ 2 = S := by
  calc
    (R * y) ^ 2 = R * (R * y ^ 2) := by ring
    _ = R * ((R * W) * P) := by rw [hy]; ring
    _ = S := by rw [hW, one_mul, hP]

#print axioms two_square_readout

/-- A known quadratic factor of a norm identity persists under adding a
multiple of that factor to its first coordinate. -/
theorem quadratic_cofactor_completion {A : Type*} [CommRing A]
    (L P k H M D : A) (h : L ^ 2 - P = k * H) :
    (M * L + D * H) ^ 2 - M ^ 2 * P =
      (k * M ^ 2 + 2 * M * L * D + H * D ^ 2) * H := by
  calc
    _ = M ^ 2 * (L ^ 2 - P) + (2 * M * L * D + H * D ^ 2) * H := by ring
    _ = _ := by rw [h]; ring

#print axioms quadratic_cofactor_completion

end SemiprimeDiscussion.ConicAnchorPrescription
