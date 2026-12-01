import Mathlib.Algebra.Ring.Hom.Defs
import Mathlib.Tactic.Ring

namespace SemiprimeDiscussion

set_option autoImplicit false

/-! A numerator certificate for an injective ring extension constructs
the extended evaluation after its denominator becomes a unit.  No
normality, order-enlargement algorithm, or complexity claim is asserted. -/

/-- Additivity, the denominator-scaled product law, and restriction of
the numerator function all follow from the actual embedding equation. -/
theorem denominator_step_numerator_laws
    {A B : Type*} [CommRing A] [CommRing B]
    (i : A →+* B) (hi : Function.Injective i) (p : A) (num : B → A)
    (hnum : ∀ b, i (num b) = i p * b) :
    (∀ b c, num (b + c) = num b + num c) ∧
      (∀ b c, num b * num c = p * num (b * c)) ∧
      (∀ a, num (i a) = p * a) := by
  refine ⟨?_, ?_, ?_⟩
  · intro b c
    apply hi
    simp only [map_add, hnum]
    ring
  · intro b c
    apply hi
    simp only [map_mul, hnum]
    ring
  · intro a
    apply hi
    simpa only [map_mul] using hnum (i a)

/-- The explicit inverse gives an actual ring homomorphism extending
the old evaluation; no homomorphism laws for its formula are assumed. -/
theorem denominator_step_evaluation_extension
    {A B R : Type*} [CommRing A] [CommRing B] [CommRing R]
    (i : A →+* B) (hi : Function.Injective i) (p : A) (num : B → A)
    (hnum : ∀ b, i (num b) = i p * b)
    (f : A →+* R) (v : R) (hv : v * f p = 1) :
    ∃ phi : B →+* R,
      (∀ b, phi b = v * f (num b)) ∧ (∀ a, phi (i a) = f a) := by
  obtain ⟨hadd, hmul, hbase⟩ :=
    denominator_step_numerator_laws i hi p num hnum
  have hzero : num 0 = 0 := by
    simpa only [map_zero, mul_zero] using hbase 0
  have hone : num 1 = p := by
    simpa only [map_one, mul_one] using hbase 1
  let phi : B →+* R :=
    { toFun := fun b => v * f (num b)
      map_zero' := by rw [hzero, map_zero, mul_zero]
      map_one' := by rw [hone]; exact hv
      map_add' := by
        intro b c
        rw [hadd, map_add, mul_add]
      map_mul' := by
        intro b c
        have hproduct : f (num b) * f (num c) = f p * f (num (b * c)) := by
          simpa only [map_mul] using congrArg f (hmul b c)
        calc
          v * f (num (b * c)) = (v * f p) * (v * f (num (b * c))) := by
            rw [hv, one_mul]
          _ = v ^ 2 * (f p * f (num (b * c))) := by ring
          _ = v ^ 2 * (f (num b) * f (num c)) := by rw [hproduct]
          _ = (v * f (num b)) * (v * f (num c)) := by ring }
  refine ⟨phi, fun _ => rfl, ?_⟩
  intro a
  change v * f (num (i a)) = f a
  rw [hbase, map_mul, ← mul_assoc, hv, one_mul]

#print axioms denominator_step_numerator_laws
#print axioms denominator_step_evaluation_extension

end SemiprimeDiscussion
