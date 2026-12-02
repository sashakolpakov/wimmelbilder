import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace GentryHarmonicCompleteDescent

def s : ℚ := 301 / 100
def q : ℚ := 401 / 100
def σ : ℚ := 401 / 200
def T : ℚ := 303 / 50
def κ : ℚ := 8
def b : ℚ := 243 / 100
def ε : ℚ := 19 / 100
def a : ℚ := 731 / 100
def Renv : ℚ := 1
def Rraw : ℚ := 833 / 1000
def v : ℚ := 243 / 50

/-- A canonical planted divisor cancels out of the raw mass at an eligible point. -/
theorem canonical_point_mass (c ell w V : ℚ) (hw : w ≠ 0) (hV : V ≠ 0) :
    (c / w) * ((ell * w) / (64 * V^2)) = c * ell / (64 * V^2) := by
  field_simp [hw, hV]

/-- Coefficient spread, height, floor, environment density, sampled density and raw cap. -/
theorem source_margins :
    4*ε-T/κ = 1/400 ∧ s*a-8*ε-T*(3+s/κ) = 921/40000 ∧
    b*(q-1)-a = 43/10000 ∧ Renv-T*(1+s/(2*κ))/(3*b) = 2399/194400 ∧
    Rraw-T/(3*b) = 419/243000 ∧ v-Rraw-s*q/3 = 109/30000 := by
  norm_num [s, q, T, κ, b, ε, a, Renv, Rraw, v]

/-- The sieve, spacing, and original rational-environment tests at the new tuple. -/
theorem environment_margins :
    2 < σ ∧ σ < 3 ∧ s-1-σ = 1/200 ∧ 3 < s ∧ 4 < q ∧ s/κ < 1 ∧
    q*(κ-7/2)-2*s = 481/40 ∧ (2*s-4)*b-Renv = 19543/5000 ∧
    (2*s-1)*b-Renv-s*(a+b)/(3*b) = 26160197/3645000 ∧
    (7:ℚ) < 26160197/3645000 ∧ 0 < 2*s-1-s/(3*b) ∧ s*(1+a/b) < 13 := by
  norm_num [σ, s, q, T, κ, b, Renv, a]

/-- Squaring two positive upper estimates for the recognition coefficients. -/
theorem recognizer_costs :
    (1056/1000:ℚ)^2 - (21/10:ℚ)^2*T/(3*κ) = 1611/1000000 ∧
    (528/1000:ℚ)^2 - (21/10:ℚ)^2*T/(3*κ*q) = 109971/100250000 := by
  norm_num [T, κ, q]

/-- The private-shape term includes all raw attempts at coefficient 4κ/9. -/
theorem five_epoch_terms :
    3*b = 729/100 ∧ max (8/3) (b+2) = 443/100 ∧
    b+4*κ/9+1056/1000 = 31687/4500 ∧ b+v = 729/100 ∧
    b+s*q/3+1/100+528/1000 = 209741/30000 ∧
    max (max (3*b) (max (8/3) (b+2)))
        (max (b+4*κ/9+1056/1000) (max (b+v) (b+s*q/3+1/100+528/1000)))
        = 729/100 := by
  norm_num [b, κ, s, q, v, max_def]

/-- Cubing gives both rounding to ten decimal places and a strict margin below four. -/
theorem scaled_coefficient :
    T*(79971145327/20000000000:ℚ)^3 < (729/100:ℚ)^3 ∧
    (729/100:ℚ)^3 < T*(79971145329/20000000000:ℚ)^3 ∧
    T*4^3-(729/100:ℚ)^3 = 419511/1000000 := by
  norm_num [T]

#print axioms canonical_point_mass
#print axioms source_margins
#print axioms environment_margins
#print axioms recognizer_costs
#print axioms five_epoch_terms
#print axioms scaled_coefficient

end GentryHarmonicCompleteDescent
