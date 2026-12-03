import Mathlib.LinearAlgebra.Pi
import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-! Finite real inequalities for the acquired full-word reset. The arithmetic
source, its ideal identity, and the number of reset steps are external. -/

namespace FullWordResetMargin
open scoped BigOperators

variable {ι : Type*} [Fintype ι]

def oneNorm (x : ι → ℝ) : ℝ := ∑ i, |x i|
def pairing (x b : ι → ℝ) : ℝ := ∑ i, x i * b i

theorem coordinate_le_oneNorm (x : ι → ℝ) (i : ι) : |x i| ≤ oneNorm x := by
  exact Finset.single_le_sum (fun j _ => abs_nonneg (x j)) (Finset.mem_univ i)

theorem sign_pairing (x : ι → ℝ) :
    (∑ i, (if 0 ≤ x i then (1 : ℝ) else -1) * x i) = oneNorm x := by
  unfold oneNorm
  apply Finset.sum_congr rfl
  intro i _
  by_cases h : 0 ≤ x i
  · simp [h, abs_of_nonneg h]
  · simp [h, abs_of_neg (lt_of_not_ge h)]

theorem refinement_oneNorm_le (κ : ι → Type*) [∀ i, Fintype (κ i)]
    (x : ι → ℝ) (z : (i : ι) → κ i → ℝ) (k : ι → ℝ)
    (hk : ∀ i, 0 < k i) (hcount : ∀ i, (Fintype.card (κ i) : ℝ) ≤ k i)
    (hchild : ∀ i j, |z i j| ≤ |x i| / k i) :
    (∑ i, oneNorm (z i)) ≤ oneNorm x := by
  apply Finset.sum_le_sum
  intro i _
  calc
    oneNorm (z i) ≤ ∑ _ : κ i, |x i| / k i :=
      Finset.sum_le_sum (fun j _ => hchild i j)
    _ = (Fintype.card (κ i) : ℝ) * (|x i| / k i) := by simp [nsmul_eq_mul]
    _ ≤ k i * (|x i| / k i) :=
      mul_le_mul_of_nonneg_right (hcount i) (div_nonneg (abs_nonneg _) (hk i).le)
    _ = |x i| := by field_simp [ne_of_gt (hk i)]

theorem child_pairing_le (z b : ι → ℝ) (L M : ℝ) (hM : 0 ≤ M)
    (hz : ∀ i, |z i| ≤ M) (hb : oneNorm b ≤ L) : pairing z b ≤ L * M := by
  calc
    pairing z b ≤ ∑ i, M * |b i| := by
      apply Finset.sum_le_sum
      intro i _
      calc
        z i * b i ≤ |z i * b i| := le_abs_self _
        _ = |z i| * |b i| := abs_mul _ _
        _ ≤ M * |b i| := mul_le_mul_of_nonneg_right (hz i) (abs_nonneg _)
    _ = M * oneNorm b := by simp [oneNorm, Finset.mul_sum]
    _ ≤ M * L := mul_le_mul_of_nonneg_left hb hM
    _ = L * M := mul_comm _ _

theorem reset_pairing_eq (z b v : ι → ℝ) (e : ℝ) :
    pairing z (fun i => b i - 2 * e * v i) = pairing z b - 2 * e * pairing z v := by
  unfold pairing
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem reset_margin (L e M old refined value : ℝ) (hL : 0 ≤ L)
    (he : e = L+1) (hmax : M ≤ old) (href : refined ≤ old)
    (hvalue : value ≤ L*M - 2*e*old) :
    value ≤ -(2*e-L)*refined := by
  have h1 := mul_le_mul_of_nonneg_left hmax hL
  have h2 := mul_le_mul_of_nonneg_left href (show 0 ≤ 2*e-L by linarith)
  linarith

theorem coefficient_bound (b v e L : ℝ) (he : 0 ≤ e) (hb : |b| ≤ L)
    (hv : |v| ≤ L) : |b - 2*e*v| ≤ L + 2*e*L := by
  have h2e : 0 ≤ 2*e := by positivity
  calc
    |b - 2*e*v| ≤ |b| + |2*e*v| := abs_sub _ _
    _ = |b| + 2*e*|v| := by rw [abs_mul, abs_of_nonneg h2e]
    _ ≤ L + 2*e*L := add_le_add hb (mul_le_mul_of_nonneg_left hv h2e)

theorem normalized_margin (L e refined value : ℝ) (hL : 0 < L)
    (he : e = L+1) (href : 0 < refined)
    (hv : value ≤ -(2*e-L)*refined) :
    value / (refined * (L*(1+2*e))) ≤ -((2*e-L)/(L*(1+2*e))) := by
  have hp : 0 < L*(1+2*e) := mul_pos hL (by linarith)
  apply (div_le_iff₀ (mul_pos href hp)).2
  calc
    value ≤ -(2*e-L)*refined := hv
    _ = -((2*e-L)/(L*(1+2*e))) * (refined*(L*(1+2*e))) := by
      field_simp [ne_of_gt hL, ne_of_gt (show 0 < 1+2*e by linarith)]

theorem margin_constant (L e : ℝ) (hL : 0 < L) (he : e = L+1) :
    0 < 1/(2*L) ∧ 1/(2*L) ≤ (2*e-L)/(L*(1+2*e)) := by
  have h1 : 0 < 2*L := by positivity
  have h2 : 0 < L*(1+2*e) := mul_pos hL (by linarith)
  refine ⟨div_pos zero_lt_one h1, (div_le_div_iff₀ h1 h2).2 ?_⟩
  rw [he]
  nlinarith

theorem reset_strict_negative (L e refined value : ℝ) (hL : 0 ≤ L)
    (he : e = L+1) (href : 0 < refined) (hv : value ≤ -(2*e-L)*refined) :
    value < 0 := lt_of_le_of_lt hv (mul_neg_of_neg_of_pos (by linarith) href)

theorem normalize_oneNorm (z : ι → ℝ) (h : 0 < oneNorm z) :
    oneNorm (fun i => z i / oneNorm z) = 1 := by
  change (∑ i, |z i / oneNorm z|) = 1
  simp only [abs_div, abs_of_pos h]
  simp only [div_eq_mul_inv, ← Finset.sum_mul]
  simpa only [oneNorm, div_eq_mul_inv] using div_self (ne_of_gt h)

theorem normalize_coordinate (x B : ℝ) (hB : 0 < B) (hx : |x| ≤ B) :
    |x / B| ≤ 1 := by
  rw [abs_div, abs_of_pos hB, div_le_iff₀ hB, one_mul]
  exact hx

theorem normalize_pairing (z F : ι → ℝ) (a b : ℝ) :
    pairing (fun i => z i / a) (fun i => F i / b) = pairing z F / (a*b) := by
  unfold pairing
  simp only [div_mul_div_comm]
  simp only [div_eq_mul_inv, Finset.sum_mul]

end FullWordResetMargin

#print axioms FullWordResetMargin.coordinate_le_oneNorm
#print axioms FullWordResetMargin.sign_pairing
#print axioms FullWordResetMargin.refinement_oneNorm_le
#print axioms FullWordResetMargin.child_pairing_le
#print axioms FullWordResetMargin.reset_pairing_eq
#print axioms FullWordResetMargin.reset_margin
#print axioms FullWordResetMargin.coefficient_bound
#print axioms FullWordResetMargin.normalized_margin
#print axioms FullWordResetMargin.margin_constant
#print axioms FullWordResetMargin.reset_strict_negative
#print axioms FullWordResetMargin.normalize_oneNorm
#print axioms FullWordResetMargin.normalize_coordinate
#print axioms FullWordResetMargin.normalize_pairing
