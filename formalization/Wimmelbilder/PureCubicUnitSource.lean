import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace PureCubicUnitSource

set_option autoImplicit false

private theorem adjugate_identity {R : Type*} [CommRing R]
    (A B x y u v w : R)
    (hx : x ^ 2 = A * y) (hxy : x * y = A * B) (hy : y ^ 2 = B * x) :
    (u + v * x + w * y) *
      (u ^ 2 - A * B * v * w + (B * w ^ 2 - u * v) * x +
        (A * v ^ 2 - u * w) * y) =
      u ^ 3 + A ^ 2 * B * v ^ 3 + A * B ^ 2 * w ^ 3 - 3 * A * B * u * v * w := by
  linear_combination
    (B * v * w ^ 2 - u * v ^ 2) * hx +
      (A * v ^ 2 * w - u * w ^ 2) * hy +
      (A * v ^ 3 + B * w ^ 3 - 2 * u * v * w) * hxy

/-- The displayed integral beta has the supplied integer numerator A. -/
theorem theta_beta {R : Type*} [CommRing R]
    (A B k x y : R) (hB : B = A * k ^ 3 - 1)
    (hx : x ^ 2 = A * y) (hxy : x * y = A * B) :
    (A * k - x) * (A * k ^ 2 + k * x + y) = A := by
  linear_combination (-k) * hx - hxy - A * hB

private theorem theta_cube {R : Type*} [CommRing R]
    (A B k x y : R) (hB : B = A * k ^ 3 - 1)
    (hx : x ^ 2 = A * y) (hxy : x * y = A * B) :
    (A * k - x) ^ 3 = A ^ 2 * (1 - 3 * k ^ 2 * x + 3 * k * y) := by
  linear_combination (3 * A * k - x) * hx - A * hxy - A ^ 2 * hB

/-- An explicit integral inverse proves that the source atom is a unit. -/
theorem source_unit_inverse {R : Type*} [CommRing R]
    (A B k x y : R) (hB : B = A * k ^ 3 - 1)
    (hx : x ^ 2 = A * y) (hxy : x * y = A * B) (hy : y ^ 2 = B * x) :
    (1 - 3 * k ^ 2 * x + 3 * k * y) *
      (1 + 9 * A * B * k ^ 3 + 3 * k ^ 2 * (3 * B + 1) * x +
        3 * k * (3 * B + 2) * y) = 1 ∧
      IsUnit (1 - 3 * k ^ 2 * x + 3 * k * y) := by
  have hn := adjugate_identity A B x y 1 (-3 * k ^ 2) (3 * k) hx hxy hy
  have hinv : (1 - 3 * k ^ 2 * x + 3 * k * y) *
      (1 + 9 * A * B * k ^ 3 + 3 * k ^ 2 * (3 * B + 1) * x +
        3 * k * (3 * B + 2) * y) = 1 := by
    calc
      _ = 1 - 27 * A ^ 2 * B * k ^ 6 + 27 * A * B ^ 2 * k ^ 3 +
          27 * A * B * k ^ 3 := by
            convert hn using 1 <;> simp only [hB] <;> ring
      _ = 1 := by linear_combination (27 * A * B * k ^ 3) * hB
  exact ⟨hinv, IsUnit.of_mul_eq_one _ hinv⟩

/-- In the field application, the original theta and the new unit have
exactly the square factor beta squared; no unit-root hypothesis is supplied. -/
theorem source_unit_squareclass {R : Type*} [CommRing R] [IsDomain R]
    (A B k x y : R) (hA : A ≠ 0) (hB : B = A * k ^ 3 - 1)
    (hx : x ^ 2 = A * y) (hxy : x * y = A * B) :
    (1 - 3 * k ^ 2 * x + 3 * k * y) * (A * k ^ 2 + k * x + y) ^ 2 =
      A * k - x := by
  have hc := theta_cube A B k x y hB hx hxy
  have hb := theta_beta A B k x y hB hx hxy
  apply mul_left_cancel₀ (pow_ne_zero 2 hA)
  calc
    A ^ 2 * ((1 - 3 * k ^ 2 * x + 3 * k * y) *
        (A * k ^ 2 + k * x + y) ^ 2) =
        (A ^ 2 * (1 - 3 * k ^ 2 * x + 3 * k * y)) *
          (A * k ^ 2 + k * x + y) ^ 2 := by ring
    _ = (A * k - x) ^ 3 * (A * k ^ 2 + k * x + y) ^ 2 := by rw [← hc]
    _ = (A * k - x) * ((A * k - x) * (A * k ^ 2 + k * x + y)) ^ 2 := by ring
    _ = (A * k - x) * A ^ 2 := by rw [hb]
    _ = A ^ 2 * (A * k - x) := by ring

#print axioms theta_beta
#print axioms source_unit_inverse
#print axioms source_unit_squareclass

end PureCubicUnitSource
