# One-prime Legendre prefix means in the identity class

For an odd composite integer \(N\), a prime of \(O(\log N)\) bits can be sampled in expected polynomial bit work so that its ordinary Legendre prefix mean, after subtracting the exact number of squares, detects the least prime divisor of \(N\). The row has one known prime conductor and zero complete mean. This is an acquired source and an exact identification of the remaining signed aggregate; evaluating that aggregate at classical \(L_N[1/4,O(1)]\) cost is not proved.

## The analytic input and the actual source

We use the effective estimate
\[
 \sup_{\substack{q\le z\\(a,q)=1}}
 \left|\pi(z;q,a)-\frac{\operatorname{li}(z)}{\varphi(q)}\right|
       \le C z^{11/12}\log z,\qquad z\ge2,                 \tag{1}
\]
with an absolute effective constant. The primary reference is OpenAI, *The Quasi-Riemann Hypothesis*, October 5, 2026, Corollary 1.2, printed page 2, at [commit 231fff3d84657fd4e36282e32c099d048bbe6b68](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/The-Quasi-Riemann-Hypothesis-October-5-2026/paper2.pdf). The PDF is 784503 bytes, SHA-256 `f919b57829b178c8e60e7c17b018cf773e7907cf642ef5a3347d8a826e8dbf18`. The [existing prime-supplier note](https://github.com/sashakolpakov/wimmelbilder/blob/eac92e5c4c8bb4cbf28caef80cd3792d5e67da29/research/2026-12-10-054846-270062Z-hourly-fd83f29e59bd/prime-suppliers-from-a-fixed-zero-free-half-plane.md) audits this consequence and its effective constants. The present proof uses that named analytic theorem; it does not reprove its underlying zero-free result or replace it by a classical ineffective prime-progression estimate.

Put \(Q=4N\), \(X=\lfloor\sqrt N\rfloor\), and
\[
                         Y=A(N+2)^{48},                   \tag{2}
\]
where \(A\) is a sufficiently large absolute effective integer, chosen below. Sample uniformly among integers \(s\in(Y,2Y]\) congruent to one modulo \(Q\), and reject until a deterministic polynomial-time primality test accepts. The returned \(s\) is exactly uniform among the primes in this progression and interval. Subtracting (1) at \(Y,2Y\) gives
\[
 n_Q:=\pi(2Y;Q,1)-\pi(Y;Q,1)
                   \gg\frac{Y}{\varphi(Q)\log Y}.         \tag{3}
\]
There are at most \(2Y/Q\) proposed integers, so acceptance is \(\gg1/\log Y\). Sampling the progression index and testing primality cost polynomial bit work in \(\log N\); neither factoring \(N\) nor computing \(\varphi(Q)\) is required. A draw therefore has expected polynomial bit cost. We have \(s>X\) and \(s\equiv1\pmod4\).

## The all-integer mean and its absolute error

Write \(\operatorname{sf}(x)\) for the positive squarefree kernel of \(x\), and define the proof quantity
\[
             m_N(x)={\bf1}_{\operatorname{sf}(x)\mid\operatorname{rad}(N)}.
                                                               \tag{4}
\]
No factorization is used to evaluate a row: the actual reading is just the Legendre symbol \((x/s)\), at the known prime \(s\).

For every integer \(1\le x\le X\), let \(d=\operatorname{sf}(x)\), and let \(D=d\) when \(d\equiv1\pmod4\), otherwise \(D=4d\). The primitive real character of fundamental discriminant \(D\) has value \((d/s)=(x/s)\). If \(d\mid N\), reciprocity and \(s\equiv1\pmod{4N}\) make this value exactly one. This includes every square, with no unit-density correction.

Otherwise that character has mean zero among the unit lifts of \(1\bmod Q\) to modulus \(M=\operatorname{lcm}(Q,D)\). If \(d\) has an odd prime not dividing \(N\), its free quadratic coordinate gives cancellation. If it has no such prime, then \(2\mid d\); the two lifts \(1,5\bmod8\) of \(1\bmod4\) have opposite \((2/\cdot)\) signs, while all odd native factors are fixed. This is the reason for using \(4N\), rather than \(8N\), for an unmasked all-integer row.

There are \(\varphi(M)/\varphi(Q)\) such lifts. Apply (1) to each lift and subtract the endpoints. Their main terms cancel. Dividing by (3), and using \(M\le QD\le16N^{3/2}\), proves uniformly for these external kernels
\[
 \left|\mathbb E_s(x/s)\right|
       \le C_1 N^{3/2}Y^{-1/12}\log^2Y.                    \tag{5}
\]
All conductors in this proof are at most \(Y\), as required by (1). The constant \(C_1\) is absolute and effective. Thus for every fixed real mark \(v_x\), independent of the prime draw and satisfying \(|v_x|\le1\),
\[
 \left|\mathbb E_s\sum_{x=1}^{X}v_x(x/s)
                       -\sum_{x=1}^{X}v_xm_N(x)\right|
       \le C_1 N^2Y^{-1/12}\log^2Y <\frac1{16}.           \tag{6}
\]
One absolute effective \(A\) makes the final inequality and (3) hold for every \(N>1\): after (2) the upper bound is at most a constant times
\(A^{-1/12}(N+2)^{-2}[\log A+48\log(N+2)]^2\), whose supremum tends to zero as \(A\) grows. Increasing \(A\) also absorbs the fixed initial range. Only its binary constant size, not numerical height \(Y\), is charged to a sample.

## The standalone signed-prefix target

For \(0\le y\le X\), put
\[
 A_s(y)=\sum_{x=1}^{y}(x/s),\qquad
 F_N(y)=\mathbb E_s A_s(y)-\lfloor\sqrt y\rfloor.         \tag{7}
\]
The baseline is deterministic and polynomial-time computable. Equation (6) places \(F_N(y)\) within \(1/16\) of the integer
\[
 C_N(y)=\#\{x\le y:x\text{ is not a square},\
                      \operatorname{sf}(x)\mid\operatorname{rad}(N)\}.
                                                               \tag{8}
\]
For odd composite \(N\) with least prime divisor \(p\), this integer is zero for \(y<p\) and positive for every \(p\le y\le X\). Indeed a nonsquare kernel supported on native primes is at least \(p\), and \(x=p\) contributes one. This includes repeated prime factors and unbalanced inputs. Consequently a uniformly valid additive \(1/8\) evaluator of the expectation in (7), at the stated source law, would locate \(p\) by \(O(\log N)\) threshold queries and ordinary integer bisection, followed by division verification. Randomized answers can be amplified to cover these queries. Primality and even-input exits are polynomial-time operations.

Writing \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\) for sufficiently large \(N\), the unresolved sufficient operation is therefore precise: approximate \(\mathbb E_s A_s(y)\) under the stated prime law, to fixed absolute error, in \(\exp(O(Q_N))\) expected bit work uniformly over the binary endpoints. Each independent prime draw supplies one ordinary Legendre row. Computing the prefix on a supplied realized prime is a different task; estimating the ensemble mean from such readings also requires pricing their number. A polynomial-time row draw and a polynomial-time addressed Legendre evaluation do not perform this signed summation.

For clarity, its complete Fourier data have no unknown conductor or DC term. With \(e(z)=\exp(2\pi iz)\) and the negative-exponent normalized transform on \(\mathbb Z/s\mathbb Z\), the quadratic Gauss identity gives
\[
 \widehat\chi_s(0)=0,\qquad
 \widehat\chi_s(k)=\frac{(k/s)}{\sqrt s}\ (k\ne0),\qquad
 A_s(y)=\frac1{\sqrt s}\sum_{k=1}^{s-1}(k/s)
                                     \sum_{x=1}^{y}e(kx/s). \tag{9}
\]
Every supplied frequency coefficient is computable at prescribed bit precision in polynomial work in that precision and \(\log N\). Equation (9) does not price its entire signed sum, its ensemble mean, or a near-zero frequency contribution at the target cost.

The closest earlier acquired source is [the single factored identity-class numerator](https://github.com/sashakolpakov/wimmelbilder/blob/8483ba2841959c6f14bee3181d81fb7ec4fecde5/research/2026-12-12-080406-318231Z-hourly-9551260808a4/a-single-factored-jacobi-numerator-in-the-identity-class.md), whose elementary finite-period argument uses a composite \(Rs\), odd physical addresses, and a unit-density square baseline. Here the stronger named prime-distribution input buys a single prime, all integer addresses, and the exact ordinary-square baseline. The earlier fixed-class prime supplier already acquires \(s\); the additional conclusion is the uniform native-kernel mean (6) and its one-Legendre formulation. No arithmetic experiments or target factorizations are used in this proof.
