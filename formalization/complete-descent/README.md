# Finite checks for the complete descent

The [Gentry–harmonic descent](../../notes/gentry-harmonic-complete-descent.md) bounds expected bit work for each fixed input. The Lean files in this directory check its finite arithmetic and that of the intermediate estimates. The number-field estimates, sampling probabilities and running-time analysis are proved in the linked mathematical notes.

From the repository root with its pinned Lean and Mathlib dependencies, run

```sh
for file in formalization/complete-descent/*.lean; do
  lake env lean "$file" || exit 1
done
```

The five sources check 26 theorems and print their axioms. Two rational inequalities use `propext` alone. The other 24 theorems report `propext`, `Classical.choice` and `Quot.sound`. These standalone proofs use Lean 4.35.0 and the repository’s Mathlib revision.

| Source | Finite statements |
| --- | --- |
| [BoundedSmoothCompleteDescent.lean](BoundedSmoothCompleteDescent.lean) | Small-prime recognizer margins and complete cost maximum |
| [FrequencyEnergyCompleteDescent.lean](FrequencyEnergyCompleteDescent.lean) | Moment, parameter and work inequalities |
| [NarrowBoxCompleteDescent.lean](NarrowBoxCompleteDescent.lean) | Search-box and expected-work inequalities |
| [SievedBoxCompleteDescent.lean](SievedBoxCompleteDescent.lean) | Sieve, field-height and work margins |
| [GentryHarmonicCompleteDescent.lean](GentryHarmonicCompleteDescent.lean) | Canonical point mass, proposal and environment margins, recognizer costs, the five-term maximum and the scaled coefficient |
