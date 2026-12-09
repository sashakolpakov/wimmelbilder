# Factorization from one scaled five-square shell

This identifies a fixed-rank uniform-shell operation sufficient for the all-input factorization target. It is not a supplier for that operation. The four-unit-square source and its power-of-two extension do not cover the unknown odd coefficient below.

For odd \(n\ge3\), put \(T=2n^2+1\) and
\[
 \mathcal H_n=\{(z,x)\in\mathbb Z\times\mathbb Z^4:
                              z^2+n\|x\|^2=T\}.                \tag{1}
\]
Its Gram matrix is \(\operatorname{diag}(1,n,n,n,n)\). A primitive point is supplied without factoring: take \(z=1\) and any four-square representation of \(2n\). The [published full four-square source](primitive-seeds-and-uniform-four-square-conditionals.md), 11557 bytes / SHA256 75887683cb40a4185471ed506adf54e9790ba6aa2ad9267bd967da8582b1e053, prices this in expected polynomial bit work. All entries, the target and the seed have \(O(\log n)\) bits.

An exact uniform sample from (1) gives a proper factor, by \(\gcd(z-1,n)\), with probability at least
\[
                         \frac1{48(1+\log(2n))}                \tag{2}
\]
whenever \(n\) has at least two distinct prime factors. Conversely, supplied complete factors of \(n\) give an exact uniform sampler for (1) in expected polynomial bit work. Thus an all-input uniform sampler for this single family at expected \(L_n[1/4,O(1)]\) cost gives complete all-input factorization at that scale, and such a factorization algorithm supplies the uniform family. These are classical randomized reductions with ordinary written outputs.

## 1. The actual factor probability

Every output has \(z^2\equiv1\pmod n\). At an odd prime power \(p^a\), the only roots are \(+1,-1\), because \(\gcd(z-1,z+1)\) divides two. CRT gives \(R=2^{\omega(n)}\) roots. Exactly two are globally \(+1,-1\); each other root gives a proper gcd.

For a canonical root \(a\in[0,n)\), every possible physical lift is \(z=a+kn\), with \(k\in\{-2,-1,0,1\}\), since \(T<4n^2\). There are at most four valid slots per root, tested by \(z^2\le T\). Put
\[
                         m_z=(T-z^2)/n.
\]
This is an integer at most \(2n\). It is positive: for odd \(n\), \(T\equiv3\pmod8\) is not a square. A valid lift has \(r_4(m_z)\) signed ordered completions.

Exactly one of \(a,a-n\) is even. This lift has \(|z|<n\), its residual \(m_z\) is odd, and \(n\le m_z\le2n\). Jacobi therefore gives \(r_4(m_z)=8\sigma_1(m_z)\ge8n\), separately in every root class.

For any positive \(m=2^v o\le2n\), with \(o\) odd,
\[
 r_4(m)=8c_v\sigma_1(o),\qquad c_0=1,\quad c_v=3\ (v>0).
\]
Since \(\sigma_1(o)/o=\sum_{d\mid o}d^{-1}\le1+\log o\),
\[
                         r_4(m)\le48n(1+\log(2n)).
\]
Thus each root class has shell mass between \(8n\) and \(192n(1+\log(2n))\). The mixed classes have at least \(8n(R-2)\) mass. Consequently
\[
 \Pr_{\mathcal H_n}(\text{proper gcd})
       \ge\frac{1-2/R}{24(1+\log(2n))},
\]
which implies (2) for \(\omega(n)\ge2\). No distribution hypothesis about the roots' canonical representatives is used.

Total variation error at most \(1/[96(1+\log(2n))]\) still leaves proper-factor probability at least that amount. This specifies an adequate approximate-sampling contract, not its acquisition.

## 2. Exact sampling with supplied factors

Choose the sign independently and fairly at every supplied prime power and combine by CRT, drawing a uniform root without enumerating \(R\) roots. Draw one of the four slots uniformly; reject unless \(z^2\le T\). Let
\[
                 \ell=\lceil\log_2(2n+1)\rceil+1,\qquad W=2n.
\]
For a retained lift write \(m_z=2^v o\), with \(o\) odd. Draw \(j\) uniformly in \(0,\ldots,\ell-1\) and \(D\) uniformly in \([2^j,2^{j+1})\). Require \(D\mid o\), then accept with rational probability
\[
                         \frac{c_vo}{3W}\frac{2^j}{D}.         \tag{3}
\]
This is at most one, and every divisor of \(o\le2n\) occurs in the bands. The mean acceptance is
\[
 \frac{c_vo}{3\ell W}\sum_{D\mid o}D^{-1}
                          =\frac{r_4(m_z)}{24\ell W}.           \tag{4}
\]
On acceptance use the frozen uniform four-square terminal for \(m_z\) and return the full point.

Every valid lift has proposal probability \(1/(4R)\). After (4) and uniform completion, every full point has identical one-attempt probability \(1/(4R\cdot24\ell W)\), proving exact uniformity. For the even lift in each root class, \(m_z\) is odd and at least \(n\), so (4) is at least \(1/(6\ell)\). At least one of four slots per root has this property. Total acceptance is at least \(1/(24\ell)\).

All CRT, ticket, output and rational-coin arithmetic has polynomial bit cost. Completion is invoked only after acceptance and has norm at most \(2n\). The expected work is polynomial in \(\log n\), without evaluating either \(\sigma_1(m_z)\) or the shell count. Random attempt work can depend on acceptance; the usual renewal identity still bounds total expected work by one-attempt expected work divided by success probability.

The algorithm also gives the \(z\)-marginal with weights \(r_4((T-z^2)/n)\). A supplier for that marginal already suffices for (2). An arbitrary modular root, such as the known root one, does not provide the needed distribution or mixed-root probability.

## 3. All-input reduction and the missing operation

Strip powers of two, test primality and proper perfect powers, and use (1) only on remaining odd composites. Every such composite has at least two distinct prime factors. Independent calls and verified gcds split it in \(O(\log n)\) expected calls. Recurse on the proper factors, keeping multiplicities. There are polynomially many expected calls and other operations in the original bit length. All query data have a constant multiple of the current input bit length, so these repetitions and recursion preserve \(L[1/4,O(1)]\). There is no balanced-semiprime promise. In the reverse direction, factor \(n\) and apply Section 2; this is an explicit reduction, not a factor oracle hidden inside a claimed source.

The [flatness source](flatness-and-uniform-shells-with-four-free-squares.md) handles an arbitrary supplied lattice followed by four unit squares. In (1) all four completing squares instead have the odd input coefficient \(n\). The [affine congruence-chart extension](scaled-four-square-summands-on-affine-congruence-charts.md) acquires powers of two with specified small covers. It does not acquire the full root set of \(z^2\equiv1\pmod n\) at an unfactored odd input. A primitive supplied point does not acquire that normalized root law.

This family removes variable rank, seed search, unknown real-domain geometry and fine absolute counting from the desired further operation. Its arithmetic selection remains unacquired. No sampler for (1), and no completed all-input factorization bound, is asserted. ROOT derived the finite weighted-root reduction and the factor-supplied Jacobi sampler. No arithmetic target, simulation or lattice experiment was run.
