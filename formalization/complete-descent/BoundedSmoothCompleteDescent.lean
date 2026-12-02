import Mathlib.Tactic.NormNum

namespace BoundedSmoothCompleteDescent

def h : ℕ := 385
def T : ℕ := h^3
def κ : ℕ := 4504
def b : ℕ := 6969
def ε : ℕ := 3169
def a : ℕ := 28550210
def q : ℕ := 4098
def R : ℕ := 2733
def v : ℕ := 10931

/-- Integer certificates for the hypotheses on the arithmetic source. -/
theorem source_margins :
    T < 4 * ε * κ ∧ 8 * ε * κ + T * (3 * κ + 6) < 6 * a * κ ∧
    a < b * (q - 1) ∧ T * (κ + 3) < 3 * b * κ * R ∧
    R + 2*q < v ∧ R < 8*b ∧
    (1000 + R)*b + 2*(a+b) < 11*b^2 ∧
    3*1471 < κ ∧ 4097 ≤ q ∧ 12*375*2 < 2*κ-7 := by
  decide

/-- Squared bounds for the coordinate and algebraic recognition costs. -/
theorem recognition_margins :
    16*T < 260^2 * (3*κ) ∧ 16*T < 5^2 * (3*κ*q) := by
  decide

def r : ℚ := (b : ℚ) + 1
def s : ℚ := r + 2 * (κ : ℚ)/3 + 10

theorem epoch_maximum :
    max (max (3*r) (r+2)) (max 28 (max (s+260) (s+v+5))) = 62756/3 := by
  norm_num [r, s, κ, b, v, max_def]

theorem complete_coefficient :
    (62756:ℚ)/3/h = 62756/1155 ∧ (62756:ℚ)/1155 < 5434/100 := by
  norm_num [h]

#print axioms source_margins
#print axioms recognition_margins
#print axioms epoch_maximum
#print axioms complete_coefficient

end BoundedSmoothCompleteDescent
