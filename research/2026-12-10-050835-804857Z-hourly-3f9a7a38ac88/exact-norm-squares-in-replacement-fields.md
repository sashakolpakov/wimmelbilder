# Exact norm squares in an eligible replacement-field family

This note constructs a replacement field with an exact rational square norm of \((A-b\alpha)/(a-\alpha)\), while preserving the prescribed values, a simple inherited root and its local square, and irreducibility modulo two. An optional signed lift also retains positivity at every real embedding. These are necessary-condition repairs; a global field square and a useful modular comparison are not asserted.

The inputs and basic interpolation are those of [the two-value constructor](monic-radix-replacement-fields-with-two-prescribed-values.md) and [the local-square source](local-squares-and-specialization-in-replacement-fields.md). The final finite support is handled by [the exact conditional compiler](finite-support-conditioning-and-squareclass-tests-for-replacement-fields.md). The CRT and parity repairs were independently checked with norm-one; no arithmetic experiments are used.

## 1. Two public global-square checks

Let \(d\) be even, \(F(a)=qt\), \(q\nmid t\), \(V=A-ba=qk\) with \(q\nmid bk\), and \(F'(a)\not\equiv0\pmod q\). Assume both distinguished norms have \(q\)-valuation one. At the degree-one \(q\)-adic embedding,
\[
 \eta_q\bmod q=b+kF'(a)/t,\qquad
 \operatorname{Norm}(\eta)\bmod q=b^{d-1}\eta_q.            \tag{1}
\]
If \(\eta\) is a global square, both quantities in (1) are squares. Since \(d-1\) is odd, \(b\) must be a square modulo the known prime \(q\). This is an exact necessary condition on the whole field family, checked by Euler's criterion. Its occurrence under an inherited parent law is not supplied here.

There is also a factor-free check on \(t\). At any prime ideal above a rational prime \(\ell\nmid V\), the numerator and denominator of \(\eta\) cannot both vanish, because
\[
                 (A-b\alpha)-b(a-\alpha)=V.
\]
A square ratio therefore forces every denominator ideal exponent there to be even, and hence \(v_\ell(F(a))\) to be even. As \(q\mid V\), every odd-valuation prime divisor of \(t\) must divide \(V\). Compute the part of \(t\) coprime to \(V\) by repeatedly dividing the current integer by its gcd with \(|V|\), until the gcd is one. There are at most \(O(\log t)\) divisions. This remaining part must be a perfect square, checked by an exact integer square root. Failure proves that the fixed-\(a,t,V\) family's global-square predicate is EMPTY. Passing is only necessary.

## 2. Explicit eligible parents and a modified cofactor

Supply odd \(N>1\), even \(d\ge6\), \(m=\lceil N^{1/d}\rceil\), \(N<m^d\), and \(m\ge4d\). Supply an odd prime \(q\ge5\), \(q\nmid N\), a primitive row \((A,b)\), and an integer \(a\), with
\[
 b>0,\quad A/b<m,\quad a\ge2m,\quad s=a-m\text{ odd},\quad
 U=A-bm,\quad V=A-ba=qk,
\]
\[
 q\nmid bsk,\quad \gcd(b,s)=1,\quad
 b\equiv1\pmod8,\quad A\equiv a\pmod8,\quad
 b\in\mathbb F_q^{\times2}.                               \tag{2}
\]
Here \(q\nmid U\), because \(U=V+bs\). Primitivity gives \(\gcd(b,UV)=1\). Also \(U\) is odd and \(8\mid k\). These are explicitly supplied eligibility conditions; failure of a construction guard is not automatically a global impossibility.

Choose \(t\) by
\[
 qt\equiv N\pmod{|sU|},\qquad qt\equiv1\pmod b,\qquad t\equiv1\pmod2.
                                                               \tag{3}
\]
Modulus one imposes no constraint. The moduli are compatible and coprime in their displayed CRT groups. The combined modulus for \(t\) is \(P_t=2bs|U|\), and \(q\nmid P_t\). Take the least representative \(t\ge s\); if \(q\mid t\), add \(P_t\) once. Thus
\[
                   s\le t<s+2P_t,\qquad q\nmid t.          \tag{4}
\]
This changes the earlier source's cofactor rule explicitly. In particular, \(t<5s\) is no longer claimed. The full product \(sU\) in (3) is needed: merely using \(\operatorname{lcm}(s,U)\) would not in general supply the divided difference used below.

Uniformly draw a monic irreducible binary \(h\) of degree \(d\). Perform the same radix interpolation, binary lift, and local-\(q\) derivative repair with these values \(N,qt\). Choose the least \(z\in\{1,2\}\) with \(z^2\ne b\bmod q\), and obtain a base \(F\) with
\[
 F(m)=N,\quad F(a)=qt,\quad F\bmod2=h,\quad
 F'(a)\equiv D_q=t(z^2-b)/k\ne0\pmod q.                    \tag{5}
\]
The new \(t\) changes only the size bound: in the radix-\(a\) interpolation, the top coefficient is at most \(qt/(s a^{d-2})+2a^2/s+1\) in absolute value. For example, the public bound
\[
 C_F=m+(m+1)(qt+4a+2)+(1+4q)(ma+m+a+1)                   \tag{6}
\]
dominates every coefficient after the binary and local repairs. It has the required logarithmic size.

## 3. An exact square congruence with the correct \(q\) and parity

Acquire a square root \(\beta^2=b\bmod q\) by the prime-field Las Vegas algorithm, in expected polynomial bit work in \(\log q\), and choose its smaller representative, so the output is independent of that algorithm's internal randomness. Put
\[
 M=|Uk|,\qquad \epsilon=h'(a)\bmod2,\qquad
 R_q=b^{d/2-1}\beta z\bmod q.
\]
Then \(8\mid M\), and \(q,b,M\) are pairwise coprime. Choose the least nonnegative integer \(R\) satisfying
\[
 R\equiv b^{d/2}+\epsilon M/2\pmod M,\quad
 R\equiv A^{d/2}\pmod b,\quad R\equiv R_q\pmod q.          \tag{7}
\]
This gives \(0<R<qbM=|bUV|\), since \(R_q\ne0\).

Let \(G(X)=(F(X)-qt)/(X-a)\), and homogenize it to degree \(d-1\). Since
\[
 G(m)=(qt-N)/s,\qquad U\mid G(m),
\]
evaluation at \(A=bm+U\) shows \(U\mid G(A,b)\). The exact identity
\[
 F(A,b)=b^dqt+qkG(A,b)                                   \tag{8}
\]
then proves divisibility of \(qtR^2-F(A,b)\) by \(qUk\), using \(R^2\equiv b^d\bmod Uk\). Modulo \(b\), monicity gives \(F(A,b)\equiv A^d\), while (3) and (7) give the same target residue. Thus the difference is divisible by \(\Delta=bUV\).

The factor two is not automatic. Because \(8\mid M\), the half-modulus shift in (7) gives
\[
               (R^2-b^d)/M\equiv\epsilon\pmod2.
\]
Since \(U,b\) are odd and \(A\equiv a\pmod2\),
\[
               G(A,b)/U\equiv G(a)=h'(a)=\epsilon\pmod2.
\]
Dividing (8)'s target difference by \(qUk\), its parity is
\(t(R^2-b^d)/(Uk)-G(A,b)/U=0\); signs of \(Uk\) do not matter modulo two. Hence \(2\Delta\) divides the difference.

Finally the \(q\)-residue in (7) gives
\[
 R^2\equiv b^{d-1}z^2\pmod q.
\]
The Taylor identity from (5) shows that \(qtR^2\) and \(F(A,b)\) agree modulo \(q^2\). Because \(v_q(\Delta)=1\), we have proved the complete integral congruence
\[
                2q\Delta\ \bigm|\ qtR^2-F(A,b).           \tag{9}
\]
Prescribing \(R\equiv b^{d/2}\) modulo the undivided \(UV\) instead would force \(F'(a)=0\bmod q\) in the exact target. Dividing out the inherited \(q\) before choosing its separate residue is essential.

## 4. Acquired integer coefficient lift

Put \(e=d-3\) and \(W=(qtR^2-F(A,b))/(2q\Delta)\). Extended gcd supplies integers \(c_0,c_e\) with
\[
 c_0b^e+c_eA^e=1.
\]
Define \(H(X)=W(c_0+c_eX^e)\), and
\[
                      F_1=F+2q(X-m)(X-a)H.                \tag{10}
\]
The degree of the correction is at most \(d-1\). Homogenizing (10) to degree \(d\), its old-row increment is \(2q\,bUV\,H(A,b)\). Therefore
\[
 F_1(m)=N,\quad F_1(a)=qt,\quad F_1(A,b)=qtR^2,\quad
 F_1\bmod2=h,\quad F_1'(a)=D_q\bmod q.                    \tag{11}
\]
All assertions are exact, including the rational norm
\(\operatorname{Norm}((A-b\alpha)/(a-\alpha))=R^2\).

The ratio is in fact square in EVERY completion above \(q\). The simple root \(a\bmod q\) gives the unique local branch on which \(a-\alpha\) is nonunit; its ratio has the prescribed square residue \(z^2\). At every other branch \(a-\alpha\) is a unit, and
\(\eta=b+qk/(a-\alpha)\) has the square residue \(b\). The supplied \(b\in\mathbb F_q^{\times2}\) remains a square in any residue-field extension, and odd-prime Hensel lifting applies, including if that branch is ramified. This is a local conclusion in the newly constructed field; it requires no unreported factor labels and is not a global-square test.

The extended-gcd coefficients can be bounded by \(2H_v^e\), where \(H_v=\max(2,|A|,b)\). Every intermediate has polynomial bit length. With \(q=O(m)\), \(a=O(m^2)\), and \(H_v=\operatorname{poly}(\log N)\), (4), (7), and (6) imply
\[
 \log t,\log R=O(\log m+\log H_v),\qquad
 \log(1+\|F_1\|_\infty)=O(\log m+d\log H_v).               \tag{12}
\]
Thus construction is polynomial bit work and exhaustive binary-\(h\) selection is \(2^d\operatorname{poly}(S)\). At \(d\asymp(\log N/\log\log N)^{1/4}\), with polynomial-bit supplied descriptions, this is within the quarter-scale budget. Integer norm factorization is not used.

If \(\gcd(sU,N)=1\), the unit-derivative gate at \(m\) can also be restored without changing (11). Test the derivative; a proper gcd is a factor. If it is zero modulo \(N\), add
\[
                   2q(X-m)(X-a)(bX-A).
\]
Its derivative at \(m\) is \(2qsU\), a unit modulo \(N\); it vanishes at the old row, \(m\), and \(a\), and changes the derivative at \(a\) by a multiple of \(q^2\). Whole-\(N\) gcds with \(sU\) do not authorize this optional repair. The new term has degree three and the same logarithmic coefficient budget.

## 5. Retaining the real and dyadic repairs as well

After (10) and the optional gate, take a uniform public coefficient bound \(C\). Put \(\ell=A/b<m\), \(M_0=\max(a,|A|)\), and
\[
 B_*=(X-m)^2(a-X)(bX-A)^2(1+X^2)^{(d-6)/2}.
\]
It has degree \(d-1\), is nonnegative on \([\ell,a]\), and vanishes doubly at both \(m,\ell\). Set
\[
 D_m=d(d+1)C(m+1)^{d-1},\quad
 D_\ell=d(d+1)C(H_v+1)^{d-1},
\]
\[
 \delta_m=\min(1,N/(2D_m)),\qquad
 \delta_\ell=\min(1,qt/(2b^dD_\ell)).
\]
Near \(m\) the polynomial is positive by the derivative bound. Near \(\ell\), use its exact value \(qtR^2/b^d\ge qt/b^d\) and the corresponding derivative bound. Near \(a\), namely \(x\ge(a+m)/2\), both \(x-m\) and \(x-\ell\) are at least \(s/2\), so
\[
 B_*(x)\ge (b^2s^4/16)(a-x)(a/2)^{d-6}.
\]
At all other points, writing \(w=\sqrt{1+x^2}\),
\[
 B_*(x)\ge\delta_m^2b^2\delta_\ell^2(s/2)w^{d-6}.
\]
Thus a positive multiple \(\lambda\) of \(8q\), strictly exceeding
\[
 2^{d-2}d(d+1)Ca^5/(b^2s^4),\qquad
 2(d+1)C(1+M_0^2)^3/(\delta_m^2b^2\delta_\ell^2s),
\]
makes \(F_2=F_1+\lambda B_*\) strictly positive throughout \([\ell,a]\), with the optional gate included in the base if used. This repeats the derivative/ratio proof of the [signed-lift source](positive-signed-lifts-for-locally-square-replacement-fields.md), with one additional protected positive value.

The coefficient norm of \(B_*\) is at most \((m+1)^2(a+1)(|A|+b)^2 2^{(d-6)/2}\). The inverse \(\delta_m\) has polynomial size in \(m,d,C\) by the ceil convention. Also
\(\log\delta_\ell^{-1}=O(\log C+d\log H_v+\log d)\), using \(qt\ge1\). Consequently \(\log\|F_2\|_\infty=O(\log m+d\log H_v)\) at (12)'s scale. All exact values, the old norm, the derivative at \(m\), and the designated \(q\)-data survive. Conditions (2) give \(\eta\equiv1\bmod8\) in the unramified two-adic field, independent of these coefficient changes. Every real root lies outside \([\ell,a]\), where the ratio is positive.

## 6. Actual source scope

The only random input is uniform irreducible binary \(h\). Canonical square-root choices and least CRT representatives fix all other tie rules. The map remains injective modulo two, so the full new source and any nonempty public predicate fiber can be enumerated and sampled exactly at the preceding cost. This is not the former field law conditioned on its norm being square. Changing \(t\), applying the residue gates, or selecting a new parent changes the source and must be accounted for.

For each eligible parent every \(h\) produces the exact norm square and the stated local/real repairs, or a verified factor at an explicitly optional gate. A private saved-root law is preserved only conditional on the same fixed public parent and independence of the fresh \(h\), as in the compiler. The public EMPTY tests in Section 1 remain valid and can reject the entire fixed-value global-square search. Exact rational norm squareness, all Archimedean squares, and the two specified local squares do not establish a global square in the field, nonempty useful support, or a new modular root with a mixed CRT sign.
