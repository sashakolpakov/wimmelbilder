import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.NormNum

namespace FrequencyEnergyCompleteDescent

/-- Finite small-value moment comparison after clearing exponent denominators. -/
theorem small_moment_le_energy {ι : Type*} (s : Finset ι) (w : ι → ℚ)
    (δ : ℚ) (m r : ℕ) (hw : ∀ i ∈ s, 0 ≤ w i ∧ w i ≤ δ) :
    (∑ i ∈ s, w i ^ (m + r)) ≤ (∑ i ∈ s, w i ^ m) * δ ^ r := by
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum (fun i hi => ?_)
  rw [pow_add]
  exact mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (hw i hi).1 (hw i hi).2 _) (pow_nonneg (hw i hi).1 _)

#print axioms small_moment_le_energy

def T : ℚ := 24
def κ : ℚ := 13
def b : ℚ := 117 / 25
def ε : ℚ := 47 / 100
def a : ℚ := 362 / 25
def q : ℚ := 41 / 10
def R : ℚ := 211 / 100
def v : ℚ := 258 / 25

/-- Strict inequalities for the rational parameter tuple. -/
theorem source_margins :
    T < 4*ε*κ ∧ 8*ε*κ + T*(3*κ+6) < 6*a*κ ∧
    a < b*(q-1) ∧ T*(κ+3) < 3*b*κ*R ∧
    R + 2*q < v ∧ R < 8*b ∧ R*b + 2*(a+b) < 11*b^2 ∧
    3*2 < κ ∧ 4 < q ∧ 12 < q*(κ-7/2) := by
  norm_num [T, κ, b, ε, a, q, R, v]

/-- Squared recognizer bounds and the strict budget for each shape attempt. -/
theorem recognition_margins :
    (21/10 : ℚ)^2*T < (33/20 : ℚ)^2*(3*κ) ∧
    (21/10 : ℚ)^2*T < (41/50 : ℚ)^2*(3*κ*q) ∧
    b+2*κ/3+33/20 < 15 := by
  norm_num [T, κ, b, q]

def setupCost : ℚ := max (8/3) (max (b+2) (3*b))
def shapeCost : ℚ := b + 2*κ/3 + 33/20
def rawCost : ℚ := b+v
def quotaCost : ℚ := b+2*q+1/100+41/50

/-- The maxima of the charged leading coefficients with and without the quota. -/
theorem epoch_maxima :
    max (max setupCost shapeCost) (max rawCost quotaCost) = 15 ∧
    max (max setupCost shapeCost) (rawCost+41/50) = 791/50 ∧ 3*b < 15 := by
  norm_num [setupCost, shapeCost, rawCost, quotaCost, b, v, q, κ, max_def]

/-- Cubing the proposed upper bound clears the cube root of the degree scale. -/
theorem scaled_bound_cubed : (15:ℚ)^3 < T*(521/100)^3 := by
  norm_num [T]

#print axioms source_margins
#print axioms recognition_margins
#print axioms epoch_maxima
#print axioms scaled_bound_cubed

end FrequencyEnergyCompleteDescent
