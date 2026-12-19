import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.ZMod.Basic

namespace Wimmelbilder.RetainedAnchorParity

open scoped BigOperators

variable {I J : Type*} [Fintype J]

/-- The exponent of the common anchor is the parity of the row weight. -/
def rowParity (e : I → J → ℕ) (i : I) : ℕ := (∑ j, e i j) % 2

/-- More rows than columns supply a nonempty selection whose column totals are even. -/
theorem exists_even_columns [Fintype I] (e : I → J → ℕ)
    (hsize : Fintype.card J < Fintype.card I) :
    ∃ s : Finset I, s.Nonempty ∧ ∀ j, 2 ∣ ∑ i ∈ s, e i j := by
  classical
  let F (x : I → ZMod 2) (j : J) := ∑ i, x i * (e i j : ZMod 2)
  have hc : Fintype.card (J → ZMod 2) < Fintype.card (I → ZMod 2) := by
    simpa only [Fintype.card_fun, ZMod.card] using
      (Nat.pow_lt_pow_right (by decide : 1 < 2) hsize)
  obtain ⟨x, y, hxy, hF⟩ := Fintype.exists_ne_map_eq_of_card_lt F hc
  let s := Finset.univ.filter (fun i => x i ≠ y i)
  refine ⟨s, ?_, ?_⟩
  · by_contra! hs
    apply hxy
    funext i
    by_contra hi
    exact (Finset.notMem_empty i) (hs ▸ (show i ∈ s by simp [s, hi]))
  · intro j
    apply (ZMod.natCast_eq_zero_iff _ _).mp
    have hj := sub_eq_zero.mpr (congrFun hF j)
    change (∑ i, x i * (e i j : ZMod 2)) - (∑ i, y i * (e i j : ZMod 2)) = 0 at hj
    rw [← Finset.sum_sub_distrib] at hj
    rw [Nat.cast_sum, Finset.sum_filter]
    convert hj using 1
    apply Finset.sum_congr rfl
    intro i _
    rw [← sub_mul]
    split_ifs with hi
    · have hone : x i - y i = 1 := by
        have hd : x i - y i ≠ 0 := sub_ne_zero.mpr hi
        exact (show ∀ z : ZMod 2, z ≠ 0 → z = 1 by decide) _ hd
      rw [hone, one_mul]
    · simp [not_not.mp hi]

/-- Vanishing of each column sum modulo two also kills the common anchor bit. -/
theorem sum_rowParity_even (s : Finset I) (e : I → J → ℕ)
    (h : ∀ j, 2 ∣ ∑ i ∈ s, e i j) :
    2 ∣ ∑ i ∈ s, rowParity e i := by
  have hcols : 2 ∣ ∑ j, ∑ i ∈ s, e i j := Finset.dvd_sum fun j _ => h j
  rw [Finset.sum_comm] at hcols
  have hdecomp :
      (∑ i ∈ s, rowParity e i) + 2 * (∑ i ∈ s, (∑ j, e i j) / 2) =
        ∑ i ∈ s, ∑ j, e i j := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => Nat.mod_add_div _ _
  omega

/-- Halving the column totals and the total row parity gives an explicit root. -/
theorem product_anchor_square {G : Type*} [CommMonoid G] (Q : G) (g : J → G)
    (s : Finset I) (e : I → J → ℕ) (h : ∀ j, 2 ∣ ∑ i ∈ s, e i j) :
    (∏ i ∈ s, Q ^ rowParity e i * ∏ j, g j ^ e i j) =
      (Q ^ ((∑ i ∈ s, rowParity e i) / 2) *
        ∏ j, g j ^ ((∑ i ∈ s, e i j) / 2)) ^ 2 := by
  rw [Finset.prod_mul_distrib, Finset.prod_pow_eq_pow_sum, Finset.prod_comm,
    mul_pow, ← Finset.prod_pow]
  congr 1
  · rw [← pow_mul, Nat.div_mul_cancel (sum_rowParity_even s e h)]
  · apply Finset.prod_congr rfl
    intro j _
    rw [Finset.prod_pow_eq_pow_sum, ← pow_mul, Nat.div_mul_cancel (h j)]

/-- Dividing the product of admitted row roots by the explicit anchor root
recovers a root of the product of their remaining factors. -/
theorem product_row_root {G : Type*} [CommGroup G] (Q : G) (g : J → G)
    (s : Finset I) (e : I → J → ℕ) (x z : I → G)
    (h : ∀ j, 2 ∣ ∑ i ∈ s, e i j)
    (hz : ∀ i ∈ s, (z i) ^ 2 = x i * (Q ^ rowParity e i * ∏ j, g j ^ e i j)) :
    ((∏ i ∈ s, z i) / (Q ^ ((∑ i ∈ s, rowParity e i) / 2) *
      ∏ j, g j ^ ((∑ i ∈ s, e i j) / 2))) ^ 2 = ∏ i ∈ s, x i := by
  rw [div_pow, ← Finset.prod_pow, Finset.prod_congr rfl hz, Finset.prod_mul_distrib,
    ← product_anchor_square Q g s e h, mul_div_cancel_right]

end Wimmelbilder.RetainedAnchorParity
