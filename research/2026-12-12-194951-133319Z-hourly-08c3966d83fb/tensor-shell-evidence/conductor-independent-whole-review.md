# Independent whole manuscript, algorithms and replay

December 12, 2026. I reviewed all 9,390 bytes of `binary-tensor-powers-of-shifted-quadratic-characters.md`, SHA-256 `cc75234f73b002fd8ed7cb41b1a7e9ecb2a155ed2ca945049aa6e01ba7350b6b`, and the two public Python modules and three checkers.

For the endpoint-pair algorithm, conditioning on the pairs leaves the endpoint choices independent and fair. The mask is uniform on an affine translate of the span of the endpoint differences, since all fibers of the corresponding binary linear map have the same cardinality. Connectivity is a stopping condition on the pairs alone. Once it holds, the differences span the even subspace, and every fixed sequence of remaining endpoint flips moves its uniform law to the same final parity class. The merger bound follows by maximizing the sum of squares of component sizes at fixed total size and fixed number of components. This gives at most K times the (K−1)st harmonic number in expected pair draws.

The second mask construction correctly removes the constant and parity eigenfunctions of the uniform-flip walk. The remaining character sum bounds every pointwise relative error. The binary probability gate therefore leaves a nonnegative, exactly computable residual, and its exponentially small probability pays for the recurrence in the numerical degree. Both constructions cover degree zero and one-coordinate banks.

Conditionally independent masks together with a single native parity query reproduce the reports' joint law on one shared bank, including the shared zero fill. The fair-bank comparison has the same shared-bank dependence. Products of the signed powers retain Walsh coefficient absolute sum at most one. Applying the squarefree character bound to their nonconstant parities and Cauchy–Schwarz over the report words gives the stated joint variation bound.

The reference implementation eliminates dependent rows before opening its native ticket. At least-prime band j the chance of finding that prime is the minimum of one and K times the number of possible basis words divided by 2 to the power floor(j/2). Subtracting the closed-branch uniform mass from the doubled field census and renormalizing gives exactly the native parity probabilities. I checked the bookkeeping of dependent rows, twist signs, per-site zero fills and the constant-row exit. The executable uses bounded trial search and field enumeration on its paid branch. The paper prices the faster arithmetic backend through its cited earlier theorem.

All three standard-library commands reproduced the registered JSON outputs byte for byte. The ordered-word checker examined 26,219 words, 434 mask counts and 112 stationary corrections. The independent connectivity recurrence compared 70 mask probabilities, and the largest stopped draw among 128 seeded trials with a 1,025-bit degree used 61 pairs. The finite native checker compared eight row configurations over 72 complete gate tickets with a separate known-prime grading routine. The executable then made 72 two-report calls using bare composite inputs. The eight calls on the 92-bit input all used the public reference branch, with maximum trial bound 16,383. These runs verify the listed finite laws and do not benchmark the asymptotic least-divisor and point-counting routines.

Replayed results by SHA-256

* `check.py` — `3519b0fefa1ca302e4e237fc9287d355efee2c6938c8344a85334bae218622f1`
* `connectivity_check.py` — `8adcc4613c655d56a7dac67d7d6995186eafc1d095fa3212849b915394f4e820`
* `native_check.py` — `0058427ff226128f3c1b5d00d28a4f7ab704facd8f8f53e4aab3c9f41879843e`
