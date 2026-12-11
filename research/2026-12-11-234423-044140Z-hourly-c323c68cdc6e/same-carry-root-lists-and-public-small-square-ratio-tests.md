# Same-carry root lists and public small-square-ratio tests

Local discussion, 11 December 2026. Static mathematics only; no arithmetic experiments, publication edits, or new all-input factoring claim. Write \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). The target is expected \(\exp(O(Q_N))\) work on every input.

The exact marked-prime source used below is `/tmp/marked-prime-neighbors-and-exactly-conditioned-prime-tuples-at-all-native-supports.md`, 20095 bytes, SHA-256 `b8b5fe54960fb1aefead36274a892cfea75b4133d08a9c9bd5b3a40a2797deb8`. Its Section 1 supplies uniform numerical neighbors in a held genus cell and independent Haar native roots conditional on the public edge. This note does not assume that the root remains Haar after revealing a carry computed from it. The related local note `/tmp/canonical-roots-over-a-held-prime-and-small-carry-receivers.md`, 8564 bytes, SHA-256 `1acc050024b506cb4f2521ccb51374b6b950aca3a3a3a833c2ed4da47cb3644a`, prices small canonical carries and short additive shifts. Here the new operation is a complete bounded list at a fixed carry, and the new restriction concerns collisions between different native root sheets anywhere in that list.

## 1. A complete bounded list from the carry alone

Let \(N\) be odd, let \(r,t\) be distinct known primes coprime to \(N\), and suppose

\[
 T\le r,t\le2T,\qquad T=\lfloor\sqrt N/16\rfloor.
\]

Fix an integer height \(H<N\). A root \(X^2=r/t\pmod N\) and a vector in its determinant-\(N\) lattice give

\[
 a\equiv Xb\pmod N,\qquad
 t a^2-r b^2=kN,\qquad |a|,|b|\le H.                 \tag{1}
\]

Ordinary two-dimensional lattice reduction gives a nonzero vector with \(H=O(\sqrt N)\); larger written bounds \(H=\lceil\sqrt N E\rceil\) are allowed and charged. If a nonzero coordinate is not a unit modulo \(N\), its gcd is already a proper factor because its absolute value is below \(N\). A zero coordinate is treated separately: (1) forces the other coordinate's square to vanish modulo \(N\), so either the vector is zero or that nonzero coordinate gives a proper gcd. On the remaining branch both coordinates are units. Also \(k\ne0\), because distinct primes \(r,t\) have nonsquare ratio over the rationals. The carry has height

\[
                         |k|\le 2T H^2/N.              \tag{2}
\]

Given only \((N,r,t,k,H)\), all integer pairs satisfying (1)'s exact equation and height bound can be listed in

\[
 O\!\left((1+H/r)(1+H/t)\,
       \operatorname{poly}(\log N+\log(H+2)+\log(|k|+2))\right)       \tag{3}
\]

expected bit work. Indeed solve the two congruences at the known primes

\[
 a'^2=kN\,t^{-1}\pmod r,\qquad
 b'^2=-kN\,r^{-1}\pmod t.                              \tag{4}
\]

Each has at most two root classes, including the one-class zero case. Enumerate their representatives in \([-H,H]\), take the Cartesian product, and check the exact equation. Known-prime square roots cost expected polynomial bit work; all range endpoints and subsequent checks are integral. In particular (3) is \(O(E^2\operatorname{poly}(\log N+\log(E+2)))\) at the stated scale. No factorization of the carry or of \(N\) is used.

Among native-unit pairs, choose one and compare every other ratio to it, using

\[
 \gcd(a'b-ab',N),\qquad \gcd(a'b+ab',N).                \tag{5}
\]

This detects a factor if the complete list contains roots not related by one global sign. Comparing to one reference suffices; a quadratic scan of the list is unnecessary. At every odd native prime power the two roots differ by a sign, so the statement also holds for repeated native powers. It is an exact deterministic receiver after the finite list has been constructed.

There is no automatic one-half success probability for comparing a selected list member to the original sampled mark: the revealed \(k\) was computed from that mark and can encode its native orientation. Completeness of (3), rather than an unsupported conditional independence claim, is the positive output.

## 2. Every mixed collision at the same carry has a public small witness

Suppose two native-unit pairs \((a,b),(a',b')\), each of height at most \(H\), have the same carry. By (4), independently replacing \(a'\) and \(b'\) by their negatives permits

\[
 a'=a+ir,\qquad b'=b+jt,\qquad
 |i|,|j|\le I_1:=\lceil 2H/T\rceil.                    \tag{6}
\]

Independent coordinate sign changes multiply the ratio by a global sign and therefore preserve whether the two roots have mixed native signs. Subtracting the exact equations and dividing by \(rt\) gives

\[
             2(ia-jb)=j^2t-i^2r.                       \tag{7}
\]

At a native prime \(p\) where the two aligned ratios agree, (6) gives
\(irb-jta=0\pmod p\). Multiplying by \(a\) and using \(ta^2=rb^2\pmod p\) yields

\[
                   rb(ia-jb)=0\pmod p.
\]

Here \(r,b\) are units, so (7) implies \(p\mid D_{ij}\), where

\[
                         D_{ij}=i^2r-j^2t.             \tag{8}
\]

In fact the statement is exact at full native precision. Put \(X=a/b\) and \(X'=a'/b'\) modulo \(N\). The identity \(rb(ia-jb)=a(a'b-ab')\pmod N\), together with (7), gives

\[
 D_{ij}=-2ab'r^{-1}(X'-X)\pmod N,\qquad
 \gcd(D_{ij},N)=\gcd(X'-X,N).                           \tag{9}
\]

Every coefficient multiplying \(X'-X\) is a unit. Thus a mixed collision gives a proper gcd without any numerical bound on \(D_{ij}\). Also \(D_{ij}=0\) forces \(i=j=0\), since \(r/t\) is not a rational square; that case gives the same aligned pair and cannot be mixed. All possible mixed collisions, for every carry and every rule for choosing the original lattice vector, are covered by \(O(I_1^2)=O(E^2)\) public gcd tests depending only on the written pair \((r,t)\). The carry can be omitted from this necessary-condition test entirely.

This is a one-way implication. A public gcd test can split without there being a bounded same-carry collision. Searching over unwritten prime labels \(r\) is not included in the \(O(E^2)\) invoice; it prices the tests at one supplied numerical neighbor.

## 3. Bounded rational square ratios between carries

The same public test covers a larger operation. Suppose \(k,k'\ne0\) and

\[
                  v^2k'=u^2k,\qquad 1\le u,v\le S,    \tag{10}
\]

with both associated pairs bounded by \(H\). First check that \(u,v\) are units modulo \(N\). For the range \(S<N\), failure already gives a proper gcd. On the unit branch, signs can be aligned at the known primes, now as

\[
 va'=ua+ir,\qquad vb'=ub+jt,\qquad
 |i|,|j|\le I:=\lceil2SH/T\rceil.                       \tag{11}
\]

Subtracting the equations scaled by \(v^2,u^2\) gives

\[
                   2u(ia-jb)=j^2t-i^2r.                \tag{12}
\]

The complete identity is now

\[
 D_{ij}=-2uvab'r^{-1}(X'-X)\pmod N,\qquad
 \gcd(D_{ij},N)=\gcd(X'-X,N).                           \tag{13}
\]

Indeed \(irb-jta=v(a'b-ab')\), so \(rb(ia-jb)=av(a'b-ab')\pmod N\), and (12) supplies the factor \(-2u\). If \(i=j=0\), the ratios are identical globally. Otherwise \(D_{ij}\ne0\). Thus any mixed collision satisfying (10) is found by one of the \(O(I^2)=O(S^2E^2)\) gcd tests (8), without requiring \(|D_{ij}|<N\). This holds for either common sign of the carries and includes repeated native prime powers.

For the additional short-coordinate exit bound in Section 4, impose the readily checked height guard

\[
                             2T I^2<N.                 \tag{13a}
\]

The literal output list is also paid at this scale: enumerate \(u,v\le S\), retain the integral \(k'=u^2k/v^2\), and apply (3). Duplicated ratios can be removed but do not change the upper bound. Comparing all returned ratios to the original one detects every mixed collision involving that carry. Alternatively the public tests (8) are cheaper to describe and cover all carries simultaneously. If \(S,E=\exp(O(Q_N))\), both the list and tests fit the target budget and (13a) holds for sufficiently large \(N\).

## 4. Exact rate under the acquired held-prime law

Now take balanced \(N=pq\), with distinct odd primes in a common dyadic interval, so \(T<\min(p,q)\). Assume \(I<\min(p,q)\), as holds for the target-sized bounds above. The cases \(i=0\) or \(j=0\) in (8) cannot give a factor: the nonzero index is smaller than either native prime and \(r,t\) are units. Signs of indices are irrelevant. For each \(1\le i,j\le I\), divisibility by \(p\) requires

\[
                          r=t(j/i)^2\pmod p.           \tag{14}
\]

There is at most one integer in the prime pool interval satisfying (14), and likewise at most one for \(q\). Thus, for every fixed held \(t\), at most \(2I^2\) numerical prime labels can pass any test (8). This counts all tests, not just a preselected carry, and it is independent of the sampled native root.

If the held cell contains \(n_C\) rational primes and a completed neighbor is uniform there, the probability of any mixed collision covered by (10), or even of any successful public test (8), is at most

\[
                             2I^2/n_C.                 \tag{15}
\]

The repeated label \(r=t\), excluded from the arithmetic theorem, adds at most \(1/n_C\) if tested by comparison with its public roots. For \(M\) adaptive uses of fresh neighbors, the union bound is therefore \(M(1+2I^2)/n_C\). Rules for choosing a carry, lattice vector or bounded square ratio may inspect the entire sampled mark; (15) remains valid because its exceptional set of numerical labels was fixed before that mark was examined.

On this balanced squarefree branch, short-coordinate gcd exits are covered as well. If a nonzero pair of height at most \(H\) satisfies the native congruence and \(p\mid b\), then \(p\mid a\). Write \((a,b)=p(\alpha,\beta)\). Neither coordinate vanishes: a zero coordinate would force both to be multiples of \(N\), impossible below \(N\). We have \(|\alpha|,|\beta|\le H/p<I\), and
\(q\mid t\alpha^2-r\beta^2\). This integer is nonzero, since \(r/t\) is nonsquare over the rationals, and its absolute value is below \(N\) by (13a). Consequently the public test with indices \((|\beta|,|\alpha|)\) gives a proper gcd. Thus the coordinate guards in the list operation do not create an uncounted success on balanced inputs. A separate gcd of the carry \(k\), or an operation on its factorization, is not covered by this paragraph.

In Section 1 of the cited marked-prime source, the initial seed is uniform in the whole pool of size \(P\), so a cell has mass \(n_C/P\). If \(g\) is the number of occupied cells across the two helpers, averaging yields

\[
                  \Pr(\text{covered success in }M\text{ uses})
                   \le \frac{M(1+2I^2)g}{P}.            \tag{16}
\]

For balanced semiprimes \(g\) is bounded and \(P\asymp\sqrt N/\log N\). Hence target-sized \(M,S,E\) give an upper bound \(N^{-1/2}\exp(O(Q_N))\). Public adaptive choice of the next parent inside the initial cell does not change this argument, since the fresh child remains uniform in that same cell and the label bound is uniform in the chosen parent.

The actual affine-seed law in Section 2 has mass \(e_t/\mathcal E\), with \(e_t\le n_C(t)\), \(\mathcal E\asymp T^2/(\log N)^3\). For fresh unrestricted held neighbors its averaged bound is

\[
                       M(1+2I^2)P/\mathcal E,           \tag{17}
\]

again \(N^{-1/2}\exp(O(Q_N))\). The same bound holds for the restricted one-sided affine rows, replacing \(n_C(t)\) by their count \(d_t\) and using \(e_t\le d_t\). These are bounds for the named seed laws, not for an arbitrarily concentrated supplied denominator.

For more general native support, after the elementary index-gcd exits the corresponding pointwise label bound is
\(I^2\sum_{p\mid N}(1+\lfloor T/p\rfloor)\). The balanced specialization is what makes it small uniformly. The deterministic list and extraction statements of Sections 1–3 do not require balanced or squarefree input.

## 5. Scope of the result

The fixed-carry list is an acquired positive arithmetic operation, and it can discover a second root orientation when such an orientation occurs in that finite list. Bounded rational-square carry comparisons enlarge the operation at fully charged target cost. For the actual held-prime law on balanced inputs, however, every successful comparison of these kinds is contained in a small public exceptional set already detected by (8). This is stronger than treating the chosen carry as an independent latent variable, which it is not.

No claim is made about unbounded square multipliers, different carry squareclasses combined through further arithmetic, cross-neighbor relations with different prime labels, or a new method that preferentially acquires the exceptional labels. Nor does the argument bound all possible operations on a factored carry. Those remain distinct supplier questions. It does not establish an all-input quarter-scale factoring algorithm.
