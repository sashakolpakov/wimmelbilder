import Wimmelbilder.CyclicQuotientCount

/-!
For a positive exponent depending on a point of a finite cyclic group, how
many points can it annihilate while sharing a bounded gcd with a given integer?
-/
namespace Wimmelbilder.AdaptiveOrderCapture

open Finset

variable {G : Type*} [Group G] [Fintype G]

theorem card_order_filter [IsCyclic G] (P : ℕ → Prop) [DecidablePred P] :
    (univ.filter fun x : G => P (orderOf x)).card =
      ∑ d ∈ (Fintype.card G).divisors.filter P, d.totient := by
  classical
  rw [card_eq_sum_card_fiberwise (f := orderOf)
    (t := (Fintype.card G).divisors.filter P) (fun x hx => by
      exact mem_filter.mpr ⟨Nat.mem_divisors.mpr ⟨orderOf_dvd_card, Fintype.card_ne_zero⟩,
        (mem_filter.mp hx).2⟩)]
  apply sum_congr rfl
  intro d hd
  obtain ⟨hdC, hPd⟩ := mem_filter.mp hd
  have fiber :
      (univ.filter fun x : G => P (orderOf x)).filter (fun x => orderOf x = d) =
        univ.filter (fun x : G => orderOf x = d) := by
    ext x
    simp only [mem_filter, mem_univ, true_and]
    exact ⟨And.right, fun h => ⟨h ▸ hPd, h⟩⟩
  rw [fiber, IsCyclic.card_orderOf_eq_totient (Nat.mem_divisors.mp hdC).1]

variable [DecidableEq G]

theorem adaptive_count_le [IsCyclic G] (e : G → ℕ) (he : ∀ x, 0 < e x) (R H : ℕ) :
    (univ.filter fun x : G => x ^ e x = 1 ∧ (e x).gcd R ≤ H).card ≤
      ∑ d ∈ (Fintype.card G).divisors.filter (fun d => d.gcd R ≤ H), d.totient := by
  rw [← card_order_filter (G := G) (fun d => d.gcd R ≤ H)]
  apply card_le_card
  intro x hx
  obtain ⟨hxpow, hgcd⟩ := (mem_filter.mp hx).2
  have hdiv : (orderOf x).gcd R ∣ (e x).gcd R :=
    Nat.dvd_gcd ((Nat.gcd_dvd_left _ _).trans (orderOf_dvd_of_pow_eq_one hxpow))
      (Nat.gcd_dvd_right _ _)
  exact mem_filter.mpr ⟨mem_univ x,
    (Nat.le_of_dvd (Nat.gcd_pos_of_pos_left _ (he x)) hdiv).trans hgcd⟩

/-- The positive selector `orderOf` attains the bound. -/
theorem order_count_eq [IsCyclic G] (R H : ℕ) :
    (univ.filter fun x : G => x ^ orderOf x = 1 ∧ (orderOf x).gcd R ≤ H).card =
      ∑ d ∈ (Fintype.card G).divisors.filter (fun d => d.gcd R ≤ H), d.totient := by
  simpa only [pow_orderOf_eq_one, true_and] using
    card_order_filter (G := G) (fun d => d.gcd R ≤ H)

/-- An adaptive hit missing the quotient order lies above a nongenerator. -/
theorem missed_quotient_count_le {Q : Type*} [Group Q] [Fintype Q] [IsCyclic Q]
    (f : G →* Q) (hf : Function.Surjective f) (e : G → ℕ) :
    (univ.filter fun x : G => x ^ e x = 1 ∧ ¬Fintype.card Q ∣ e x).card ≤
      (Fintype.card Q - (Fintype.card Q).totient) * Nat.card f.ker := by
  rw [← CyclicQuotientCount.card_nongenerator_preimage f hf]
  apply card_le_card
  intro x hx
  obtain ⟨hhit, hmiss⟩ := (mem_filter.mp hx).2
  refine mem_filter.mpr ⟨mem_univ x, fun hgen => hmiss ?_⟩
  rw [← hgen]
  exact (orderOf_map_dvd f x).trans (orderOf_dvd_of_pow_eq_one hhit)

#print axioms adaptive_count_le
#print axioms order_count_eq
#print axioms missed_quotient_count_le

end Wimmelbilder.AdaptiveOrderCapture
