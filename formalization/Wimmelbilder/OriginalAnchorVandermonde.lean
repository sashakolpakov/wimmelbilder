import Wimmelbilder.SharedDeterminantProduct
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Order.Interval.Finset.Fin

namespace Wimmelbilder.OriginalAnchorVandermonde

open scoped BigOperators

/-- The signed differences from every selected node supply one common square. -/
theorem directed_difference_product {R : Type*} [CommRing R] {k : ℕ}
    (a : Fin k → R) :
    (∏ i, ∏ j ∈ Finset.univ.filter (fun j => j ≠ i), (a j - a i)) =
      (-1 : R) ^ (k * (k - 1) / 2) *
        (∏ i, ∏ j ∈ Finset.univ.filter (fun j => i < j), (a j - a i)) ^ 2 := by
  classical
  let w (i j : Fin k) := a (max i j) - a (min i j)
  have hsym : ∀ i j, w i j = w j i := fun i j => by
    simp only [w, max_comm i j, min_comm i j]
  have hrow (i : Fin k) :
      (∏ j ∈ Finset.univ.filter (fun j => j ≠ i), (a j - a i)) =
        (-1 : R) ^ (i : ℕ) * ∏ j ∈ Finset.univ.filter (fun j => j ≠ i), w i j := by
    let s := Finset.univ.filter (fun j => j ≠ i)
    have hsgn : ∏ j ∈ s, (if j < i then (-1 : R) else 1) = (-1 : R) ^ (i : ℕ) := by
      rw [← Finset.prod_filter]
      have hset : s.filter (· < i) = Finset.Iio i := by
        ext j
        simp [s, and_iff_right_of_imp (fun h : j < i => ne_of_lt h)]
      rw [hset, Finset.prod_const, Fin.card_Iio]
    rw [← hsgn, ← Finset.prod_mul_distrib]
    apply Finset.prod_congr rfl
    intro j _
    by_cases hj : j < i
    · simp [w, hj, max_eq_left hj.le, min_eq_right hj.le]
    · simp [w, hj, max_eq_right (le_of_not_gt hj), min_eq_left (le_of_not_gt hj)]
  simp_rw [hrow, Finset.prod_mul_distrib]
  have hcount : (∑ i : Fin k, (i : ℕ)) = k * (k - 1) / 2 :=
    (Fin.sum_univ_eq_sum_range (fun x : ℕ => x) k).trans (Finset.sum_range_id k)
  rw [Finset.prod_pow_eq_pow_sum, hcount,
    SemiprimeDiscussion.shared_symmetric_offdiagonal_product w hsym]
  congr 2
  apply Finset.prod_congr rfl
  intro i _
  apply Finset.prod_congr rfl
  intro j hj
  have hij := (Finset.mem_filter.mp hj).2.le
  simp only [w, max_eq_right hij, min_eq_left hij]

/-- A unit Vandermonde normalizes the product of row roots to a root of the sign. -/
theorem normalized_row_roots {R : Type*} [CommRing R] {k : ℕ}
    (a z : Fin k → R) (u : R)
    (hz : ∀ i, z i ^ 2 = ∏ j ∈ Finset.univ.filter (fun j => j ≠ i), (a j - a i))
    (hu : (∏ i, ∏ j ∈ Finset.univ.filter (fun j => i < j), (a j - a i)) * u = 1) :
    ((∏ i, z i) * u) ^ 2 = (-1 : R) ^ (k * (k - 1) / 2) := by
  rw [mul_pow, ← Finset.prod_pow, Finset.prod_congr rfl (fun i _ => hz i),
    directed_difference_product a, mul_assoc, ← mul_pow, hu, one_pow, mul_one]

#print axioms directed_difference_product
#print axioms normalized_row_roots

/-- An even number of rows absorbs a common scalar by its integral half-exponent. -/
theorem normalized_twisted_row_roots {R : Type*} [CommRing R] {k : ℕ}
    (hk : 2 ∣ k) (a z : Fin k → R) (c u : R)
    (hz : ∀ i, z i ^ 2 = c * ∏ j ∈ Finset.univ.filter (fun j => j ≠ i), (a j - a i))
    (hu : (c ^ (k / 2) * ∏ i, ∏ j ∈ Finset.univ.filter (fun j => i < j),
      (a j - a i)) * u = 1) :
    ((∏ i, z i) * u) ^ 2 = (-1 : R) ^ (k * (k - 1) / 2) := by
  let V := ∏ i, ∏ j ∈ Finset.univ.filter (fun j => i < j), (a j - a i)
  let sign := (-1 : R) ^ (k * (k - 1) / 2)
  have hprod : (∏ i, z i) ^ 2 = c ^ k * (sign * V ^ 2) := by
    rw [← Finset.prod_pow, Finset.prod_congr rfl (fun i _ => hz i),
      Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin,
      directed_difference_product a]
  have hc : c ^ k = (c ^ (k / 2)) ^ 2 := by
    rw [← pow_mul, Nat.div_mul_cancel hk]
  calc
    ((∏ i, z i) * u) ^ 2 = c ^ k * (sign * V ^ 2) * u ^ 2 := by rw [mul_pow, hprod]
    _ = sign * ((c ^ (k / 2) * V) * u) ^ 2 := by rw [hc]; simp only [mul_pow]; ac_rfl
    _ = sign := by rw [show (c ^ (k / 2) * V) * u = 1 from hu, one_pow, mul_one]

#print axioms normalized_twisted_row_roots

end Wimmelbilder.OriginalAnchorVandermonde
