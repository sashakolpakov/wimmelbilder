# How often the fixed critical unit is a global square

Let \(n\) be an odd nonsquare composite and \(L=\lceil\log_2(2n)\rceil\). Use the unpadded native parameters \(d=2k,\ k\asymp(L/\log(2L))^{1/4}\). Choose the least even \(s\ge2\) with \(b^k\ge n\), where \(b=s(s+1)\). Put \(C=2s+1,\ c=C^2=4b+1,\ P(X)=X^2-CX\). Fix the admissible degree-\(d\) binary reduction of the consecutive-evaluation construction. Every field below is a monic irreducible integer polynomial \(F\) with this reduction and the two exact evaluations
\[
                       F(-b)=n,\qquad 4^dF(-c/4)=1 .
\]
For any fixed \(h\ge7\) and height \(H=b^{h+o(1)}\), at most \(n^{h-7/2+o(1)}\) such fields split after substitution of \(P\). With height slack for the unit plant, their fraction in the uniform law is **\(n^{1/2-h+o(1)}\)**. At \(h=7\) this is \(n^{-13/2+o(1)}\). The same rate holds with the real-place tests, a prescribed pack of local norm tests within the guards below, and the prescribed random clean prime. Each global split in the clean law yields a proper divisor of the original \(n\). The estimates concern the uniform law even when the exact critical-unit condition is supplied. [Unit sampler and planted support](norm-one-units-in-consecutive-evaluation-fields.md) · [Packing with a varying critical square](counting-global-splits-after-a-critical-square-and-local-norm-tests.md)

## The third prescribed value strengthens the lattice bound

Any global split has monic factors \(G(X),G(C-X)\) of degree \(d\). Write \(G=A(P)+XB(P)\) with \(A\) monic of degree \(k\) and \(\deg B\le k-1\). Then
\[
 F(Y)=A(Y)^2+CA(Y)B(Y)-YB(Y)^2 .
\]
Fix the two signed integers \(G(s)=U,\ G(s+1)=V\) and the sign of \(2^dG(C/2)\). Since \(UV=n\) and the latter evaluation is \(1\) or \(-1\), the number of choices is at most \(4\tau(n)=n^{o(1)}\). For two such polynomials the difference is divisible in \(\mathbb Z[X]\) by
\[
    (X-s)(X-s-1)(2X-C)=(P(X)+b)(2X-C).
\]
Indeed this primitive polynomial has three distinct rational roots, all shared by the difference. Gauss's lemma gives the integral divisibility.

For \(1\le j<k\) let \(\beta,\beta'\) be the roots of \(P(X)=j\), and put \(m_j=b+j,\ \Delta_j=C^2+4j\). Eventually \(C^2<\Delta_j<(C+1)^2\). The two values \(x=G(\beta),\ y=G(\beta')\) determine \(A(j),B(j)\). All candidates with the fixed signed data lie in a translate of the two real embeddings of \(m_j(2\beta-C)\mathbb Z[\beta]\). Its determinant is \(m_j^2\Delta_j^{3/2}\): the embedding of \(\mathbb Z[\beta]\) has determinant \(\sqrt{\Delta_j}\), and the norm of the multiplier has absolute value \(m_j^2\Delta_j\). Every nonzero difference satisfies \(|\Delta x\,\Delta y|\ge m_j^2\Delta_j\).

The integer \(xy=F(j)\) is nonzero with absolute value at most \(T_*=(d+1)Hk^d=b^{h+o(1)}\). Both embeddings and their reciprocals in absolute value have logarithms bounded above by \(O(d\log(C+H+d+3))\). For example all roots of \(G\) have modulus at most \(C+\sqrt{1+H}\) by their image under \(P\); then use \(|xy|\ge1\). Partition by signed dyadic bins \(\xi\le|x|\le2\xi\), of which there are \(b^{o(1)}\). Scaling \(x\) by \(\sqrt{T_*}/\xi\) and \(y\) by its reciprocal places the points in a square of side \(S=4\sqrt{T_*}\), conserving determinant and difference products. Its shortest lattice vector has length \(\lambda\ge m_j\sqrt{\Delta_j}\). With two or more points one has \(\lambda\le\sqrt2 S\). Lines parallel to that primitive vector have spacing \(m_j^2\Delta_j^{3/2}/\lambda\), so the count is at most
\[
 O\!\left(1+\frac{\sqrt{T_*}}{m_j\sqrt{\Delta_j}}
           +\frac{T_*}{m_j^2\Delta_j^{3/2}}\right).
\]
This follows by multiplying the number of lines meeting the square by the maximum number of points per line, also bounding the singleton case. Since \(m_j\asymp b,\ \Delta_j\asymp b\), this gives at most \(b^{h-7/2+o(1)}\) choices per site, uniformly for \(j<k\). The product across sites determines \(A,B\) once their two values at \(-b\) are fixed by \(U,V\). Summing over the signed data gives the asserted \(n^{h-7/2+o(1)}\) upper bound, using \(\log b=(\log n)/k+O(1)\).

## Counting all fields in the sampled law

Write \(q=1\) or take an eligible clean prime \(q\asymp L^4\). Allow auxiliary distinct odd primes of product \(D\), coprime to \(qn\), with \(D=1\) permitted. Put \(Q=qD\) and assume \(H\ge1000d b c Q,\ H\ge100b^3\). The field law can keep the full local norm identities at those primes and require that \(C^2+4\alpha\) have a square root at every real embedding of \(\mathbb Q(\alpha)\), \(F(\alpha)=0\). When implementing a specific source also impose its public height and prime guards. [Sequential coefficient ranks and real test](real-place-square-tests-on-consecutive-evaluation-fields.md) · [Complete local norms](complete-local-norms-on-a-critical-square-integer-field.md)

Let \(R=d-2\). For the fixed positive root \(t=1\) write \(F=F_1+2(Y+b)(c+4Y)Z\), with a public particular solution \(F_1\) and \(\deg Z<R\). An upper count for the binary fiber is \(\lceil(2H+1)/(2bc)\rceil^R=n^{2h-4+o(1)}\), by exposing the lowest \(R\) coefficients of \(F\) in order. Each determines one coordinate of \(Z\); the other two free coefficients are then determined. Only one positive root enters this count.

For the lower count, fix any eligible clean class compatible with the prescribed critical value if \(q>1\). At each auxiliary \(p\mid D\), interpolate \(J(s)=u,\ J(s+1)=n/u,\ J(C/2)=2^{-d}\) in \(\mathbb F_p\). The three sites are distinct, yielding \((p-1)p^{d-3}\) monic polynomials of degree \(d\) as \(u\) varies. A local field polynomial \(F_p\) can arise at most \(2^{2d}\) times, by counting the monic divisors of \(F_p(P)\). Hence at least \(p^R(1-1/p)2^{-2d}\) choices exist, each meeting both evaluation conditions and the local norm test. A tuple fixes \(Z\bmod Q\), by division by the quadratic kernel and CRT. For each low row in any preceding history the number of coefficient choices in \([-H,H]\) is \((H/(bcQ))(1+O(1/d))\) with rounding loss at most one. In the final low row, restrict \(f_{R-1}\le-7H/8\), retaining an absolute fraction.

For completeness these rows also admit the last coefficients and the real test at the fixed root. With \(a=n/b^R\le b^{2-k}\), \(v=1/(16c^R)\), let \(S(x)=F(-x)/x^R\); its values at \(b,b+1/4\) are \(a,v\). The two-coefficient bounds in the sequential source apply because \(v\le H/(16b)\) and \(a\le b^2\). On the stated final-row slice its second derivative satisfies \(S''(x)\ge2\) for \(x\ge b\). Integrating over the quarter interval gives \(S'(b+1/4)\ge4(v-a)+1/4>0\) for \(k\ge4\) and \(b\ge6\). Thus \(S(x)>0\) for \(x\ge b+1/4\). These choices pass the actual height and real-place checks.

Summing distinct polynomials over the tuples gives at least a constant times
\[
         \left(\frac{H}{bcq}\right)^R\prod_{p\mid D}\big[(1-1/p)2^{-2d}\big].
\]
Since \(\log D=O_h(\log b)\), the elementary bound \(\omega(D)!\le D\) gives \(d\omega(D)=o(\log n)\). Also \(d\log q=o(\log n)\). The fully conditioned count is consequently \(n^{2h-4+o(1)}\), also valid for intermediate tests between this law and the unrestricted binary fixed-unit fiber. This denominator and the global numerator give the probability upper bound for each eligible prime.

## Many distinct global fields with the same unit

Fix one nontrivial positive split \(UV=n\). Take \(q=1\), or a clean prime good for the unit plant at this split. The unit construction gives a planted \(G=A(P)+XB(P)\) with \(\|A\|_\infty\le K q b^{7/2}\) and \(\|B\|_\infty\le K q b\) for an absolute \(K\). In the root adjustment, the bounded change of the \(B\) coordinate is possible by using either zero or the single monomial \(Y^{k-2}\) for the required parity correction. Good clean primes have proportion \(1-O(L/Y_0)\) in the prescribed prime distribution, with \(Y_0\asymp L^4\). Take \(H\ge K_0(k+1)^3(2Y_0)^2 b^7\) with a sufficiently large absolute \(K_0\) to give the plant height slack, also when \(q=1\). This allows \(H=b^{7+o(1)}\) and every stated larger fixed exponent.

Perturb \(G\) by the integer polynomial
\[
 2q(P+b)(2X-C)\big[A'(P)+XB'(P)\big],
 \qquad \deg A'\le k-2,\quad\deg B'\le k-3 .
\]
It vanishes at all three prescribed sites, and preserves monicity, binary data and the clean reduction. In trace coordinates the changes to \(A,B\) are \(2q(Y+b)(-CA'+2YB')\) and \(2q(Y+b)(2A'+CB')\). Put \(K_H=\sqrt{H/(k+1)}\). Choose all coefficients independently in centered integer intervals of respective radii
\[
       \left\lfloor\frac{K_H}{100q(b+1)C}\right\rfloor,\qquad
       \left\lfloor\frac{K_H}{100q(b+1)C^2}\right\rfloor .
\]
The changes have heights at most \(K_H/16,\ K_H/(16C)\), respectively, by the triangle inequality. The chosen slack makes the final heights at most \(K_H/2,\ K_H/(2C)\). The coefficient bound \((k+1)(\|A\|_\infty^2+C\|A\|_\infty\|B\|_\infty+\|B\|_\infty^2)\) for \(F\) then fits within \(H\). Different coefficient vectors give distinct \(G\) by uniqueness of the trace decomposition; at most two can give the same \(F\), by rational factorization and irreducibility of \(F\). All these global fields pass every local and real test regardless of the auxiliary primes.

The two radii are \(b^{h/2-3/2+o(1)}\) and \(b^{h/2-2+o(1)}\), and the respective numbers of coefficients are \(k-1,k-2\). Thus at least \(n^{h-7/2-o(1)}\) distinct fields split, including the clean class of this plant. Dividing by the upper count for all fixed-unit fields gives the matching probability lower bound at each clean prime good for the chosen split. Averaging over the clean prime, or omitting that prime altogether, gives the claimed exponent.
