# ROOT whole-file review: joint polynomial torus tilts

Reviewed the entire final LOCAL source `/tmp/joint-polynomial-tilts-of-native-residual-norm-tori-discussion.md`, 12135 bytes, SHA-256 `1ba4547a78563ac757d210191c55a11138a7a149ffe8322445ce8e6c465727ba`.

The Gauss reduction is valid at every odd prime power: a primitive frequency pair kills every nonunit quadratic multiplier, and the product of the two unit Gauss factors has the stated multiplier-independent sign. The first Kloosterman parameter is a unit. I checked the all-modulus bound directly in [Iwaniec–Kowalski, Corollary 11.12](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=14), and the discrepancy interface directly in [Gunturk, Theorem 3.5](https://math.nyu.edu/~gunturk/thesis_CSG.pdf#page=25).

Trial stripping through the charged frequency cutoff makes every retained nonzero mode primitive and gives the stated divisor bound at arbitrary multiplicities. The Legendre kernel, derivative/variation bounds, and explicit large-input gate provide a relative Gram comparison for every polynomial coefficient vector. Tensoring at fixed operand count gives the exact rational rejection sampler and its stated cost. The complementary finite enumeration branch is polynomial in the charged degree and input data, with exponent depending on the fixed number of operands.

The accepted finite tuple is completed before lifting. The final text correctly keeps that tuple alongside a factor-or-lift outcome and makes no assertion about its conditional law after a later factor exit. The final idempotent is explicitly in the residual quotient modulo N. Neither an unknown rational-point law nor a weighted-normalizer oracle enters this construction.

The density-envelope and local fiber counts give the stated limitation for the specific trace and norm-gcd events. The exact univariate trace selector has numerical degree proportional to N on balanced squarefree inputs. These are scoped statements, not impossibility claims about all joint operations or all factoring algorithms.

Result: PASS. This is a genuine acquired joint sampler, but it does not close the useful-incidence requirement for all-input expected L[1/4,O(1)] factoring. Review used static mathematics and primary sources only; no executable mathematical tests, experiments, archive edits or Git operations.
