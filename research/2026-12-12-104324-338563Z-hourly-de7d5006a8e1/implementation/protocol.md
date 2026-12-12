# Prespecified independent Fejer-aligned implementation checks

Written before running the new implementation or checks, 2026-12-12.

Implement the planted likelihood-averaged bit-target law from
`/tmp/semiprime-raw-aligned-bins/canonical-bins-of-an-aligned-quadratic-evaluation.md`
(18840 bytes, SHA-256 f8b8b449114d02e216578c914bb5bf10577c9a4424f75a0f859a19042a85aacb).
Inputs are an odd distinct-prime semiprime n, a public Jacobi-minus unit g,
a positive row count h, and bandwidth 1<=D<=q, where q is the negative
prime of g. The routine is not given the factors. It returns only the full
S bank and the independently Fejer-noised Y bank. The semiprime and D<=q
conditions are promises, not conditions certified by a routine which
usually does not factor n.

The implementation uses standard-library exact rational arithmetic,
including a lazy elementary sine coin. Default randomness is SystemRandom;
seeded streams in these checks are reproducible finite exercises only.

Frozen deterministic controls:

1. For p=3,5,7 and h=1,2, enumerate the local polynomial/parent prior,
   with the equal-target law at the plus site and the bit-averaged law at
   the minus site. Compare the exact S marginal and conditional plus-type
   odds to the implementation's formulas. Compare the full retained
   (S,Y) tables, including the common parent for h=2.
2. For (p,q)=(3,5),(5,7), enumerate all two-ticket pairs, including zero
   tickets, and verify that the accepted minus gate has mass 1/(q-1).
3. For odd n=3,5,9,15,21 and every 1<=D<=n, compare the independent
   triangular Fourier expression for Fejer masses against rational sine
   enclosures at requested widths. Verify rational envelope domination
   and mass <=4. Use cyclotomic reduction to prove that convolving the
   Fejer law with each progression is exactly uniform for D<=q for
   the two semiprime pairs. Test the boundary D=q and D=q+1 separately.
4. Test lazy-coin accept/reject branches with scripted dyadic uniforms
   away from the threshold, and test exact shortcuts D=1,D=n,e=0 and
   the zero numerator. Do not claim finitely many stream tests prove a
   distribution law.
5. Seeded smoke draws at n=15,35,77, h=1,2,5, all valid D in {1,2,q};
   exercise both gate outcomes. Compare a small empirical joint table
   with an independently computed exact table at n=15,h=1,D=3; this is
   descriptive, not the exactness proof or a performance benchmark.
6. Exercise a larger public semiprime fixture only at D=1 to check the
   no-noise fast path, without searching for or accepting factor input.

All factorization used to build exact reference tables belongs to these
declared tiny fixtures. The sampler accepts no factor table and performs
only ticket-triggered gcd work and the rare zero-ticket trial branch.
Record source, checker and JSON hashes. No Git, publication or target-sized
factoring experiments are authorized by this protocol.
