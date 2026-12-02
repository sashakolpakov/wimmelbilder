import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace SievedBoxCompleteDescent

def s : ℚ := 61 / 20
def q : ℚ := 401 / 100
def σ : ℚ := 81 / 40
def T : ℚ := 121 / 25
def κ : ℚ := 6
def b : ℚ := 203 / 100
def ε : ℚ := 101 / 500
def a : ℚ := 61 / 10
def R : ℚ := 1
def v : ℚ := 509 / 100

/-- Positive slack for the coefficient law, value envelope, cutoff, and densities. -/
theorem source_margins :
    4*ε - T/κ = 1/750 ∧ s*a - 8*ε - T*(3+s/κ) = 13/1500 ∧
    b*(q-1)-a = 103/10000 ∧ R - T*(1+s/(2*κ))/(3*b) = 17/5220 ∧
    v-R-s*q/3 = 79/6000 := by
  norm_num [s, q, T, κ, b, ε, a, R, v]

/-- Lower-sieve exponent, rational environment, internal spacing, and mean tests. -/
theorem sieve_and_environment :
    2 < σ ∧ σ < 3 ∧ s-1-σ = 1/40 ∧ 3 < s ∧ 4 < q ∧
    s/κ < 1 ∧ s/(2*κ) < 1/2 ∧
    (2*s-4)*b-R = 3263/1000 ∧
    q*(κ-7/2)-2*s = 157/40 ∧ 2*s < q*(κ-7/2) ∧
    (2*s-1)*b-R-s*(a+b)/(3*b) = 1072109/203000 ∧
    5 < (1072109/203000 : ℚ) ∧ 0 < 2*s-1-s/(3*b) ∧
    s*(1+a/b) < 13 := by
  norm_num [σ, s, q, T, κ, b, R, a]

/-- Square both recognition-cost comparisons before checking the rational margins. -/
theorem recognizer_margins :
    (21/10 : ℚ)^2*T < (109/100 : ℚ)^2*(3*κ) ∧
    (21/10 : ℚ)^2*T < (109/200 : ℚ)^2*(3*κ*q) := by
  norm_num [T, κ, q]

/-- The rational exponent bounds for all five epoch costs in this schedule. -/
theorem epoch_costs :
    max (max (3*b) (max (8/3) (b+2)))
        (max (b+2*κ/3+109/100) (max (b+v) (b+s*q/3+1/100+109/200)))
        = 178/25 ∧
    b+2*κ/3+109/100 = 178/25 ∧ b+v = 178/25 ∧
    b+s*q/3+1/100+109/200 = 39971/6000 := by
  norm_num [s, q, κ, b, v, max_def]

/-- Cubic comparisons certify rounding to 4.209187 and the strict improvement. -/
theorem scaled_comparisons :
    T*(8418373/2000000 : ℚ)^3 < (178/25 : ℚ)^3 ∧
    (178/25 : ℚ)^3 < T*(8418375/2000000 : ℚ)^3 ∧
    (47/4 : ℚ)*(178/25 : ℚ)^3 < T*(263/25 : ℚ)^3 := by
  norm_num [T]

/-- A raw cost at least `b + z` cannot scale to 3 under these strict margins. -/
theorem raw_cost_above_three (b z T : ℚ) (hb : 0 < b) (hz : 4 < z)
    (hT : T < b*z) : 27*T < (b+z)^3 := by
  have hzpos : 0 < z := by linarith
  have hprod : 0 < b*z := mul_pos hb hzpos
  have hzscale : 4 * (b*z) < z * (b*z) := mul_lt_mul_of_pos_right hz hprod
  have hid : 4*(b+z)^3 - 27*b*z^2 = (2*b-z)^2*(b+4*z) := by ring
  have hnonneg : 0 ≤ (2*b-z)^2*(b+4*z) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  nlinarith only [hT, hzscale, hid, hnonneg]

#print axioms source_margins
#print axioms sieve_and_environment
#print axioms recognizer_margins
#print axioms epoch_costs
#print axioms scaled_comparisons
#print axioms raw_cost_above_three

end SievedBoxCompleteDescent
