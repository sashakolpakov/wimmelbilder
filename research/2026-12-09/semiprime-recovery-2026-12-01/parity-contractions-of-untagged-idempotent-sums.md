# Parity contractions of untagged idempotent sums

Let \(N>1\) be odd, \(\mathrm e_N(z)=\exp(2\pi i z/N)\), and \(g_N(x)=(-1)^{[x]_N}\), using the least nonnegative representative. Put \(Q(x)=x(x-1)\) and
\[
 C(N)=\sum_{Q(x)=0\bmod N}g_N(x).
\]
The untagged parity sum \(C(N)\) is the mean of one publicly evaluable quadratic sum per draw. On distinct odd semiprimes, the independent sample average requires \(\Omega(N)\) draws for fixed mean-square error. The contraction gives no evaluator for the input-specific canonical tagged bit.

## One quadratic sum for the whole parity kernel

For uniform \(t\bmod N\) put
\[
 Z_t=\sum_{x=0}^{N-1}(-1)^x \mathrm e_N(tQ(x)).
\]
Orthogonality gives \(\mathbb E Z_t=C(N)\). The linear and quadratic phase coefficients are \(1/2-t/N\) and \(t/N\), reduced modulo one. Hiary's Theorem 1.1 at weight zero evaluates \(Z_t\) to error \(0<\epsilon\le1/2\) in bit work polynomial in \(\log N+\log(1/\epsilon)\). Taking the internal tolerance to be a sufficiently small fixed power of \(\epsilon/N\) absorbs the theorem's polynomial error prefactor, with a constant factor for the remaining small sizes. Rounding either phase coefficient to \(O(\epsilon/N^3)\) changes the sum by \(O(\epsilon)\), by summing the linear and quadratic phase errors. Sampling \(t\) by binary rejection, writing its phase arguments, and accumulating the approximations are charged. Evaluating each of \(m\) readings to error \(\epsilon/2\), then accumulating their dyadic outputs exactly and rounding the average to error \(\epsilon/2\), adds at most \(\epsilon\) deterministic error. Each summand has modulus one, so accumulation requires only \(O(\log m+\log N)\) extra integer bits. [Hiary, Theorem 1.1, printed page 860](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

For each \(u\bmod N\), let \(A(u)=\sum_{Q(x)=u}g_N(x)\). Orthogonality and independence give
\[
 \mathbb E|Z_t|^2=\sum_u A(u)^2,
 \qquad
 \mathbb E\left|\frac1m\sum_{j=1}^m Z_{t_j}-C(N)\right|^2
 =\frac{\sum_u A(u)^2-C(N)^2}{m}.
\]
An upper bound valid with repeated prime factors is \(\sum_u A(u)^2\le 2^{\omega(N)}N\). Fix \(x\) in a nonempty fiber and write \(r=2x-1\). At \(p^a\parallel N\), put \(b=v_p(r)\), truncated at \(a\). If \(2b<a\), all matching \(r'\) lie in the two classes \(\pm r\bmod p^{a-b}\). After division by \(p^{2b}\), the quotient of the corresponding unit square roots has square one modulo \(p^{a-2b}\) and hence is \(1\) or \(-1\) there. If \(2b\ge a\), the matching class is \(0\bmod p^{\lceil a/2\rceil}\). CRT followed by \(x'=(r'+1)/2\) expresses the fiber as at most \(2^{\omega(N)}\) disjoint residue classes modulo a common divisor \(D\mid N\). A class with representative \(x_0\in[0,D)\) has \(N/D\) lifts and alternating sum \((-1)^{x_0}\), since both \(D\) and \(N/D\) are odd. A fiber with \(c\) classes contributes at most \(c^2\le 2^{\omega(N)}c\). The sum of all class counts is at most \(N\).

## Exact semiprime second moment

Suppose \(N=pq\) with distinct odd primes \(p<q\). For each root \(v^2=1\bmod N\), set \(R_v(x)=(1-v)/2+vx\) modulo \(N\) and write
\[
 B_v=N^{-1}\sum_x g_N(x)g_N(R_v(x)).
\]
The two ordinary roots give \(NB_1=N\) and \(NB_{-1}=N-4\). In the second expression \([1-x]_N=N+1-x\) for \(2\le x<N\), so only \(x=0,1\) give opposite signs. The two remaining roots \(v,-v\) have equal \(B_v\). Since \(R_{-v}=R_{-1}\circ R_v\), the only difference arises when \(R_v(x)=0\) or \(1\). These preimages are the complementary mixed idempotents \(R_v(0)\) and \(R_v(1)\), because \(R_v\) is an involution. They have equal parity and the two differences cancel.

Every pair \(Q(x)=Q(y)\) is obtained by picking the sign of \(2x-1\) independently at \(p,q\) to get \(2y-1\). When \(2x-1\) is a unit the four \(R_v(x)\) are distinct. A zero component at exactly one prime duplicates each of the two images. Both images have the parity of \(x\) because they form the ordinary reflection pair away from \(0,1\). There are \(p+q-2\) such \(x\), each causing excess 2 in the permutation sum. At the sole \(x\) with \(2x-1=0\bmod N\) the one image is counted four times, causing excess 3. Thus, for either mixed root \(v\),
\[
 \sum_u A(u)^2=2N-2p-2q-3+2NB_v.\tag{1}
\]

Use the convention \(\widehat g_N(k)=N^{-1}\sum_x g_N(x)\mathrm e_N(-kx)\). The geometric sum gives
\[
 \widehat g_N(k)=\frac{2}{N(1+\mathrm e_N(-k))},
 \qquad |\widehat g_N(k)|\le \frac{1}{|N-2k|}\quad (0\le k<N).
\]
The inequality follows from \(\sin(\pi u/(2N))\ge u/N\) for \(0\le u\le N\). Thus the squared Fourier norm outside \(|N-2k|\le K\) is \(O(1/K)\) for \(K\ge1\). Modes divisible by \(p\) have total squared norm \(p^{-2}\), since \(\widehat g_N(pj)=p^{-1}\widehat g_q(j)\) and \(g_q\) has normalized squared norm one. The same holds with \(p,q\) exchanged. Composition with \(R_v\) is unitary and permutes frequencies by multiplication by \(v\), with phases of modulus one, so all nonunit modes contribute at most \(p^{-2}+q^{-2}\) in magnitude to \(B_v\).

Among unit modes the band \(|N-2k|\le\lfloor q/3\rfloor\) is disjoint from its image under multiplication by a mixed \(v\). For paired indices \(k,k'\), put \(d=N-2k\) and \(d'=N-2k'\). Then \(d'\equiv vd\pmod N\) with \(d\) a unit. Thus \(d'\ne d,-d\) because \(v\ne 1,-1\pmod N\). At \(q\), one of \(d'-d,d'+d\) is divisible by \(q\), contradicting that it is nonzero and has magnitude below \(q\). Splitting the unit modes into the band and its complement, the band-to-band term vanishes. Cauchy–Schwarz and the squared tail norm \(O(1/q)\) bound the remaining unit correlation by \(O(q^{-1/2})\). Consequently
\[
 |B_v|\le p^{-2}+q^{-2}+O(q^{-1/2}).\tag{2}
\]
Equations (1) and (2) imply \(\sum_u A(u)^2\asymp N\) with absolute constants for sufficiently large distinct odd semiprimes, uniformly in the smaller prime. For the lower bound use \(2-2/p-2/p^2\ge10/9\) and \(q\to\infty\). Since \(|C(N)|\le4\), fixed mean-square error for the exact independent sample average requires \(m=\Omega(N)\). This bound concerns that sample average and gives no success-probability bound for arbitrary processing of the draws.

## Single-term Salié sampling

Write \(U_N(k)=\sum_{Q(x)=0}\mathrm e_N(kx)\), \(G_N=\sum_x\mathrm e_N(x^2)\), and let \(\chi_N\) be the Jacobi character extended by zero. For unit \(k\) at any odd \(N\), orthogonality and completion give
\[
 U_N(k)=\frac{\mathrm e_N(k/2)}{\chi_N(k)G_N}
 \sum_{z\in(\mathbb Z/N)^\times}\chi_N(z)\mathrm e_N\bigl((k/4)(z+z^{-1})\bigr).
\]
All divisions in phase arguments are modulo \(N\). Expand the indicator of \((2x-1)^2=1\) and set \(r=2x-1\). The inner quadratic sum with quadratic coefficient \(u\) vanishes for nonunit \(u\) by translating \(r\) by \(N/p\) for a prime \(p\mid\gcd(u,N)\), since its linear coefficient \(k/2\) is a unit. At a unit \(u\) the Gauss factor is \(\chi_N(u)G_N\) and the square-completion phase is \(\mathrm e_N(-k^2/(16u))\). Substitute \(u=-(k/4)z\) and use \(G_N^2=\chi_N(-1)N\). The unit-coefficient Gauss identities follow by CRT and the odd-prime-power recursion \(G_{p^a}(u)=pG_{p^{a-2}}(u)\) for \(a\ge2\), with the prime Gauss identity at \(a=1\). The distinct-semiprime unit trace is already in the [earlier Salié continuation](alpha-priority-2026-12-02/salie-source-continuation.md).

Each normalized summand has modulus \(N^{-1/2}\). Drawing a single unit \(z\) with probability \(s_z>0\) and dividing its normalized summand by \(s_z\) has second moment at least \(\phi(N)^2/N\) by Cauchy–Schwarz. Uniform units attain the bound. This fixes the least second moment within this family of importance estimators. [Uniform-residue estimator in the earlier trace audit](alpha-priority-2026-12-02/evidence/e218e3c0c77d-salie-operator-acquisition-audit.md)

## Which bit the sum contains

For distinct odd \(p,q\) and a unit \(\alpha\) with Jacobi symbol \(-1\), the canonical fold idempotent \(E_N(\alpha)\) is one of the two mixed idempotents. They have equal parity, and the ordinary idempotents 0 and 1 cancel in \(C(N)\). Thus \(C(N)=2g_N(E_N(\alpha))\) on that subset of queries. For general odd moduli the fold idempotent depends on \(\alpha\) at each prime-power component. At a padded modulus the untagged sum also ranges over idempotents that are 1 on the padding primes, even when the canonical input is constrained to be square there and its idempotent is 0 there. These contractions supply no acquisition rate for the required general tagged bit. [Canonical bit receiver and padded inputs](canonical-idempotent-bits-by-crt-padding.md)
