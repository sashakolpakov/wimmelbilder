# Research discussion: physical parity of the two mixed CRT roots

This is a proof-only discussion receipt, not a new claimed arithmetic supplier or a publication manuscript. No arithmetic fixture, factoring target, Git command or archive queue operation was run for this discussion.

Let n=pq for distinct odd primes, and let e and e' be its two nontrivial canonical idempotents. Then e+e'=n+1, so their parities agree. For a fresh uniform choice R from {e,e'} define m(b)=E[(-1)^[R+b]_n] for requested integers b. Its values belong to {-1,0,1}. The same hidden pair is used at all requested shifts.

Put g(b)=(-1)^b m(b) on 0<=b<=n. The endpoints satisfy g(0) in {-1,1} and g(n)=-g(0). If neither root wraps between b and b+1, both canonical parities flip and g remains unchanged. Thus any adjacent change identifies a root R=[-b-1]_n. Binary search retaining a half whose endpoint g values differ finds such an adjacent pair in O(log n) queries; monotonicity is unnecessary. Its recovered R gives a proper gcd with n. Uniform absolute mean error <1/4 permits rounding every m(b). An exact conditional parity-bit sampler therefore suffices using O(log n log(log n/delta)) independent draws for overall failure probability at most delta.

For physical two-hit labels, choose public shifts 0,-1 and uniform x mod n. The unordered event that the two shifts hit the two different native primes consists exactly of e,e', with unconditional mass 2/n. Its raw signed parity mean after translation is (2/n)m(b). Consequently a constant-accuracy CONDITIONAL mean is not supplied by a constant-accuracy unconditional histogram: the latter requires absolute accuracy O(1/n). Observing the original x on this rare event already yields a factor by gcd. General shifts a_i,a_j give the oriented root [-a_j+(a_j-a_i)e]_n when the difference is a unit.

This specializes existing conditional canonical-bit and hidden-root interval receivers. It avoids their Fourier decoding and padding because the supplied mean here is uniform over a held complementary pair, at adaptively requested additive shifts. It does not replace their weaker average-input/noisy contracts. The two named source files below already separate receiver cost from acquiring the required marked signal. A separate manuscript would duplicate that distinction.

There is an actual paid root-character summand. With Q(x)=x(x-1), let Z_t(b)=sum_{x=0}^{n-1} (-1)^[x+b]_n exp(2*pi*i*t*Q(x)/n), t uniform mod n. Then E Z_t(b)=(-1)^[b]_n+(-1)^[b+1]_n+2m(b). Splitting at the canonical wrap gives at most two incomplete quadratic exponential sums. Hiary Theorem 1.1 at weight zero evaluates each to absolute epsilon in poly(log n+log(1/epsilon)) bit work, including guard precision. This prices each addressed summand, not its signed average over t. The saved parity and real-part variance notes prove Omega(n) variance for the corresponding iid sample-mean estimator at b=0; that is an estimator-specific statement, not a general lower bound. No new quarter-time aggregate or conditional-bit supplier has been located.

Primary contractor reference: https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf (Theorem 1.1, printed p. 860).

Independent check: conductor_release checked the parity endpoint argument, the adjacent-wrap readout, and the distinction between conditional and raw means. The preceding affine half-window variant was also checked, but is unnecessary for this simpler reduction.

## Source bindings

- `semiprime-recovery-2026-12-01/constant-error-canonical-bit-receiver.md`: 9817 bytes; SHA-256 `51bf9db6d9f738ae9018ec5ac59283e58633bcbfbb8bb45037cdcc42cc36da22`.
- `factoring-from-one-interval-bit-of-a-hidden-elliptic-root.md`: 8899 bytes; SHA-256 `8cbfc9c12b806ba5c9ce3f02a7959b01e26b725613fcce81c2d82f0d31ba6248`.
- `semiprime-recovery-2026-12-01/parity-contractions-of-untagged-idempotent-sums.md`: 8567 bytes; SHA-256 `44f36e2514d7d1fb10056f91bb4f014154aa33d9012ca373128c8c97ffeafc5f`.
- `semiprime-recovery-2026-12-01/real-part-variance-of-the-idempotent-parity-contraction.md`: 3846 bytes; SHA-256 `9e5fc1589a24b551e4fd9d21f54ff95fcc82b30dbb1a3312183e591b6509d15e`.
