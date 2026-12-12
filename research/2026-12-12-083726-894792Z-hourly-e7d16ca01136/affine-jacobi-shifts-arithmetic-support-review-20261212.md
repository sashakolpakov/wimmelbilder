# Independent mathematical review

Reviewed the entire workspace manuscript `affine-jacobi-shifts-and-prediction-of-long-prefix-means.md`, 11258 bytes, SHA-256 `a11e478e2a4b3428fbf1a9f864afa80c3d4a5008573c5d46a5caf580adc728c3`.

**PASS.** The review was by proof; no arithmetic target run or finite fixture was executed.

The unnormalized affine transfer identity has the correct sign and evaluation point. At a prime, the constant and character basis sums are respectively `−chi(h)` and `−chi(a)`, giving evaluation at `h/a`. The two-shift cubic term is minus the elliptic trace. Uniform-unit normalization divides by `phi(N)`.

The directly acquired predictor `1+J(r)/sqrt(N)` has exactly the stated first and second error moments. For the sparse span, nonempty symmetric differences retain a simple root at both primes after the gcd guards. Restoring common-factor zeros costs only the displayed root count. The hidden-character correlation at the exceptional singleton `{0}` is exactly zero. The Gram eigenvalue estimate, bounded projection of the hidden sign, and dual absolute-error inequality permit arbitrary real coefficients. The conditioning argument for repeated powers preserves the leading lower bound, including the additional small hidden-sign cross moment.

For a fixed full transcript, the conditional-median formula follows from `Y=XJ` and `a+bJ>=0`. Independent fair filling preserves every signed monomial moment. The Walsh Cauchy–Schwarz bound and the explicit probability of a genuine zero yield the stated range `t<log2(N)` with a fixed proportional margin.

For adaptive trees, each binary leaf fixes its own shift list, and its projector expansion has total coefficient weight one. Summing over leaves is legitimate. Before the first genuine zero, all possible nodes belong to the binary tree; the unconditional union over those nodes gives the displayed zero-event bound. This proves the narrower depth range `t<(1/2)log2(N)` with a fixed proportional margin. The theorem does not condition on an uncharged successful gcd, permit shifts chosen from other information about the actual integer `r`, or claim a bound for general arithmetic predictors.

The complete multiplicative-character estimate was also checked against Fu–Wan, *A Class of Incomplete Character Sums*, corrected arXiv:1303.3650v3, Theorem 4.5, specialized to extension degree one and a nonsquare product of distinct linear factors.
