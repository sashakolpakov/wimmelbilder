# Fractional self-displacement tilts of projective lines

Let \(n\ge3\) be odd, let \(a\in(\mathbb Z/n)^*\) be supplied, and put \(L=\lceil\log_2(2n)\rceil\). A projective line is represented by a primitive column \(z=(x,y)^T\), meaning \(\gcd(x,y,n)=1\), with unit multiples identified. Define
\[
 J_a=\begin{pmatrix}0&-a\\1&0\end{pmatrix},\qquad
 D_a(z)=\gcd(x^2+a y^2,n)=\gcd(\det[z,J_a z],n).       \tag{1}
\]
The gcd is invariant under changing the primitive generator. For a written rational \(0<\delta\le1\), there is an exact sampler of the line law proportional to \(D_a^{1-\delta}\). It returns a uniformly chosen primitive generator of the selected line. Its expected bit work is
\[
 \exp\!\left(O\!\left(\delta^{-2}\log(2/\delta)\right)\right)
                 \operatorname{poly}(L,\operatorname{bits}(\delta)). \tag{2}
\]
Every fixed \(\delta>0\) therefore has polynomial expected work on every odd input, without a prime-count or factorization promise. Some rare branches find large prime factors; their work is charged. The center in (1) is the image of the sampled line itself, not a supplied fixed center. At exponent one, a separately supplied sampler of this correlated law, with a fresh uniform unit \(a\), factors every composite after primality and perfect-power reductions with constant success per call. Source (2) does not include exponent one or a fine normalizer.

## Exact local counts

At \(p^e\parallel n\), write \(j=v_p(D_a)\), clipped at \(e\). There are \(p^{e-1}(p+1)\) projective lines. If \(-a\) is a nonsquare modulo \(p\), the form in (1) is anisotropic on nonzero vectors modulo \(p\); every primitive line has \(j=0\).

If \(-a\) is a square, choose \(\lambda^2=-a\bmod p^e\). The eigenvectors \((\lambda,1)^T,(-\lambda,1)^T\) form an invertible basis. Writing \(z=s(\lambda,1)^T+t(-\lambda,1)^T\) gives \(x^2+a y^2=4a st\); at least one of \(s,t\) is a unit. The depth counts are consequently
\[
 c_{p,e}(0)=(p-1)p^{e-1},\quad
 c_{p,e}(j)=2(p-1)p^{e-j-1}\ (0<j<e),\quad c_{p,e}(e)=2. \tag{3}
\]
For \(j>0\), the two equal summands are disjoint neighborhoods of the eigenlines. A neighborhood at \(j<e\) is represented uniquely by \((s,t)=(1,p^j v)\), with \(v\in U(p^{e-j})\), or by its coordinate swap. At \(j=e\) there are the two eigenlines.

Divide \(c_{p,e}(j)p^{(1-\delta)j}\) by \(c_{p,e}(0)\). At a split prime the relative weights are
\[
 1,\quad 2p^{-\delta j}\ (0<j<e),\quad
                   \frac{2p}{p-1}p^{-\delta e}.           \tag{4}
\]
Let \(W_p\) sum the positive-depth weights and put \(\rho_p=W_p/(1+W_p)\). At a nonsplit prime put \(\rho_p=0\). At a split prime,
\[
 \frac23p^{-\delta}\le\rho_p\le3p^{-\delta},\qquad
                    1-\rho_p\ge\frac1{2e+2}.             \tag{5}
\]
Indeed \(W_p\ge2p^{-\delta}\). For \(r=p^{-\delta}\), all positive coefficients are at most three, so \(W_p\le3r/(1-r)\) and \(\rho_p\le3r/(1+2r)\le3r\). Also \(W_p\le2(e-1)+3\). The lower bound uses \(2r/(1+2r)\ge2r/3\).

## Acquiring the whole line law

Apply exact prime selection to the independent probabilities \(\rho_p\). At a named prime, division finds its full exponent, the Legendre symbol of \(-a\) decides the case, and (4) evaluates its probability. The envelope \(3p^{-\delta}\) and complement guard in (5) give (2). The result is the complete selected-prime list, not a freely conditioned nonempty list. [Exact prime selection, second envelope](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md#two-envelopes)

At each selected \(p^e\), draw a positive depth using (4), find a root \(\lambda\bmod p\), and Hensel-lift it. At a named odd prime, random nonresidue search and Tonelli–Shanks have polynomial expected bit cost. Choose the sign fairly, use the neighborhood in (3), and multiply its representative by a uniform unit modulo \(p^e\). This is the exact conditional uniform primitive generator. Root finding occurs only at selected, named primes.

Let \(C\) be the cofactor after removing their whole powers. Leave \(C\) unfactored, even if the selection routine discovered additional primes. Draw \((x,y)\bmod C\) uniformly, rejecting until
\[
                              \gcd(x^2+a y^2,C)=1.        \tag{6}
\]
The local acceptance is \((1-1/p)^2\) at a split prime and \(1-p^{-2}\) at a nonsplit prime, with higher digits unrestricted. Hence acceptance is at least
\[
           \prod_{p\mid C}(1-1/p)^2\ge(L+1)^{-2}.         \tag{7}
\]
Order the distinct primes, use the \(i\)-th at least \(i+1\), and telescope \(p/(p-1)\) for the last bound. Passing (6) implies primitivity and gives the uniform depth-zero generator law on this entire cofactor. For \(C=1\) use its unique pair.

Combine the coordinates by CRT. Each projective line has exactly \(\varphi(n)\) primitive generators, since the unit action is free by Bezout. The independent local depths and conditional generators therefore give precisely the asserted global weighted line law. No normalizer, eigenline, or square root on \(C\) is evaluated.

The finite probabilities have polynomial absolute-precision cost. Each sum has at most \(L+1\) terms, whose logarithmic heights are \(O(L)\) since \(\delta\le1\). Every positive incidence is at least \(2/(3n)\), and its complement is at least \(1/(2L+2)\). These supply the guards for prime selection and the positive-depth categorical draw. Certified enclosures against fresh fair-bit tapes have geometric ambiguity tails. Uniform units, CRT, and the output coordinates also have polynomial expected bit cost. Long work occurs only in the charged prime searches.

For \(\delta=1/2\) there is also a direct implementation. For \(R=2^v\), open the prime range \([R,2R)\) with dyadic probability \(h_R=\min(1,6L\,2^{-\lfloor v/2\rfloor})\). This dominates its occupancy bound \(3L/\sqrt R\), capped at one, and is \(O(L/\sqrt R)\). A complete factorial-tree search on an open range costs \(O(\sqrt R\operatorname{poly}(L))\); then choose a nonempty configuration with its true probability divided by \(h_R\), otherwise choosing the empty configuration. The gate pays this search. This is an expected-work construction, not a uniform runtime cap. [Complete range search and rare-work accounting](semiprime-recovery-2026-12-01/fractionally-tilted-quaternion-ideal-intersections.md#3-revealing-factors-only-on-rare-opened-ranges)

## General trace-zero actions and the supplied ideal lift

Let \(U\in M_2(\mathbb Z/n)\) have trace zero and unit determinant \(a\). For depth \(\gcd(\det[z,Uz],n)\), companion coordinates are acquired without local eigenlines. Draw \(v\) until \(B=[v,Uv]\) has unit determinant. Over each residue field the separable characteristic polynomial \(T^2+a\) gives exactly the split or nonsplit acceptance counts in (7). Cayley–Hamilton then gives
\[
                              B^{-1}UB=J_a.               \tag{8}
\]
This search has polynomial expected work. Invertible basis changes preserve primitivity and multiply the depth determinant by a unit. Sample in companion coordinates and map back.

For a quaternion application retain a supplied cyclic norm-\(n\) Hurwitz ideal \(I_0\), and a supplied trace-zero \(u\in\mathcal O\) of norm prime to \(n\). The SNF construction from \(I_0\) acquires \(\Phi:\mathcal O/n\mathcal O\simeq M_2(\mathbb Z/n)\). Cyclic ideals are primitive row lines; right multiplication by \(u\) acts by \(\Phi(u)\). Transpose to use (8). The sum of two primitive lines has index equal to the gcd of their determinant; the matrix left ideal has the square of that index. Thus the sampled ideal satisfies the correlated depth identity
\[
                    \operatorname N(I+Iu)=D_{\operatorname{Nm}(u)}(z). \tag{9}
\]
The HNF inverse coordinate map lifts the sampled line in polynomial bit work. Adding \(n\mathcal O\) to \(Iu\) does not change its sum with \(I\). This ideal extension retains its supplied-seed hypothesis; the native projective theorem has none. [Acquired global matrix coordinates](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md#1-acquiring-the-global-matrix-coordinates)

## The critical exponent and the fixed-center distinction

At exponent one, draw \(a\) uniformly in \(U(n)\) and suppose a line draw proportional to \(D_a\) is supplied. At each prime, \(-a\) is independently square with probability \(1/2\). At a split site (4) with \(\delta=0\) gives positive-depth probability at least \(2/3\); at an inert site it is zero. For any distinct prime bases \(p,q\), the event that \(p\) is split, \(q\) is inert, and \(p\mid D_a\) has probability at least
\[
                              \frac14\cdot\frac23=\frac16. \tag{10}
\]
It forces \(1<D_a<n\), regardless of other bases or exponents. Primality and perfect-power preprocessing, fresh repetitions, and recursion give full factoring from this critical sampler with polynomial overhead. Conversely, supplied factors let (3) sample that law in polynomial expected work. This is an all-input receiver for the critical law, not an implementation of it.

For \(0<\delta\le1\), take \(p\) to be the least prime of a residual with at least two bases. The same event and (5) give
\[
                    \Pr(1<D_a<n)\ge\frac16p^{-\delta}
                                      \ge\frac16 n^{-\delta/2}. \tag{11}
\]
Fresh repetition has the upper invoice \(n^{\delta/2}\exp(O(\delta^{-2}\log(2/\delta)))\) times polynomial written work. Rare factor searches remain charged inside each draw; conditioning on a useful output does not preserve its unconditional cost. These bounds do not furnish all-input \(L_n[1/4,O(1)]\) factoring.

Fixed-center reflection cannot simply be imported. Its identity \(c(j)p^{2j}=p^e c(e-j)\) fails at the endpoints of (3), and inert components have no positive-depth line. Even on all-split inputs, completing full reflected depth needs a stable eigenline. A primitive full-depth vector has unit \(y\), so \(x/y\) is a square root of \(-a\bmod n\). Uniform completion chooses all local signs, not merely one supplied global root and its negative. A fixed stable center and its conjugate therefore do not implement independent CRT choices. The fixed-center HNF terminal is not being invoked with an unknown moving eigenline.

The local counts, factor receiver, and global completion were checked in discussion with ROOT. The exact prime-selection theorem supplies the fractional law. No arithmetic experiment or hidden \(p\)-Frobenius operation is used.
