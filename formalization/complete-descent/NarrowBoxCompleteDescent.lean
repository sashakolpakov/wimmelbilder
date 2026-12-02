import Mathlib.Tactic.NormNum

namespace NarrowBoxCompleteDescent

def s : ℚ := 41 / 10
def q : ℚ := 41 / 10
def T : ℚ := 47 / 4
def κ : ℚ := 8
def b : ℚ := 7 / 2
def ε : ℚ := 37 / 100
def a : ℚ := 54 / 5
def R : ℚ := 141 / 100
def v : ℚ := 351 / 50

/-- Coefficient spread, value height, floor placement and rational density. -/
theorem source_margins :
    4*ε - T/κ = 9/800 ∧ s*a - 8*ε - T*(3+s/κ) = 77/1600 ∧
    b*(q-1)-a = 1/20 ∧ R - T*(1+s/(2*κ))/(3*b) = 47/11200 ∧
    v - R - s*q/3 = 1/150 := by
  norm_num [s, q, T, κ, b, ε, a, R, v]

/-- Positive same-level margins and the actual conductor and endpoint bounds. -/
theorem environment_margins :
    (2*s-4)*b - R = 1329/100 ∧
    (2*s-1)*b - R - s*(a+b)/(3*b) = 38233/2100 ∧
    18 < (38233/2100:ℚ) ∧ 0 < 2*s-1-s/(3*b) ∧
    4 < s ∧ s < 6 ∧ 4 < q ∧ s/κ < 1 ∧ s/(2*κ) = 41/160 ∧
    12 < q*(κ-7/2) ∧ s*(1+a/b) < 18 := by
  norm_num [q, T, κ, s, b, R, a]

/-- The two per-call square-root bounds after squaring positive constants. -/
theorem recognizer_margins :
    (21/10:ℚ)^2*T < (147/100:ℚ)^2*(3*κ) ∧
    (21/10:ℚ)^2*T < (73/100:ℚ)^2*(3*κ*q) := by
  norm_num [T, κ, q]

/-- Each term includes the multiplicity of its calls. -/
theorem epoch_costs :
    max (max (3*b) (max (8/3) (b+2)))
        (max (b+2*κ/3+147/100) (max (b+v) (b+s*q/3+1/100+73/100)))
      = 263/25 ∧ 3*b = 21/2 ∧ b+v = 263/25 ∧
    b+2*κ/3+147/100 < 1031/100 ∧ b+s*q/3+1/100+73/100 < 985/100 := by
  norm_num [b, κ, s, q, v, max_def]

/-- Cubing certifies the reported rounding and comparison with the previous bound. -/
theorem scaled_comparisons :
    T*(9254787/2000000:ℚ)^3 < (263/25:ℚ)^3 ∧
    (263/25:ℚ)^3 < T*(9254789/2000000:ℚ)^3 ∧
    24*(263/25:ℚ)^3 < T*15^3 := by
  norm_num [T]

#print axioms source_margins
#print axioms environment_margins
#print axioms recognizer_margins
#print axioms epoch_costs
#print axioms scaled_comparisons

end NarrowBoxCompleteDescent
