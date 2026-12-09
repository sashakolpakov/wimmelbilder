# Cyclic binomial traces and quadratic torus tests

Let \(n=pq\) with distinct odd primes \(p<q\), given by their product. Put \(K(z,X)=2(1+z)+(1-z)(X+X^{-1})\). Let \(S_m(z)\) denote the constant coordinate of \(K(z,X)^n\) after reduction by \(X^m=1\), for an integer \(m\ge1\). At any scalar \(z\bmod n\), cyclic convolution and binary powering compute this coordinate exactly modulo \(n\) in \(O(m^2\log n)\) residue operations. The grids of lengths one, two and five give factorizations on explicit local order conditions.

The ordinary Laurent constant term is \(F_n(z)=\sum_{j=0}^n\binom{2j}{j}\binom{2(n-j)}{n-j}z^j\). Indeed the generating series in the exponent is
\[
 \operatorname{CT}_X(1-tK(z,X))^{-1}
 =\big((1-2(1+z)t)^2-4(1-z)^2t^2\big)^{-1/2}
 =((1-4t)(1-4zt))^{-1/2}.
\]
The first equality follows by expanding the terms with equal counts of \(X\) and \(X^{-1}\). In the cyclic calculation every Laurent exponent divisible by \(m\) contributes. This distinction affects the interior coefficients even for the shortest grids.

## The adjacent grids of lengths one and two

The values of \(K\) at \(X=1,-1\) give the integer polynomial identities
\[
       S_1=4^n,\qquad 2S_2=4^n(1+z^n).
\]
Thus \(\gcd(2(S_2-S_1),n)=\gcd(z^n-1,n)\). Draw \(z\) uniformly among units modulo \(n\) by rejection. Its components at the two primes are independent uniform units. For \(r=p,q\) the probability \(e_r\) of local vanishing is \(\gcd(n,r-1)/(r-1)\), by cyclicity. The probability of a proper gcd is \(e_p(1-e_q)+e_q(1-e_p)\). If \(q=kp+1\), then \(e_p=1/(p-1)\) and \(e_q=1/k\). For \(q=2p+1\) the split probability is exactly \(1/2\).

All interior coefficients of \(S_2\) are identically zero. For every odd composite \(n\), at least one interior coefficient of \(F_n\) is nonzero modulo \(n\), and any such address yields a proper gcd with \(n\). Thus the modular-power split above uses a cyclic value which has already lost the entire interior support of interest. [True coefficient support of the reflected binomial product](factoring-from-failures-of-a-reflected-binomial-product.md)

## The primitive fifth-root contribution

Use a homogeneous parameter \((a,b)\) with \(A=2(a+b)\), \(B=b-a\), and let \(S_m[a,b]\) be the constant coordinate of \((A+B(X+X^{-1}))^n\) on the \(m\)-grid. This can be computed for every \(b\), including nonunits. For unit \(b\) it equals \(b^n S_m(a/b)\). Pretest \(\gcd(n,5)\) and return any proper factor. In the remaining case \(2\) and \(5\) are units modulo \(n\).

For \(\zeta\) a primitive fifth root, \(u=\zeta+\zeta^{-1}\) satisfies \(u^2+u-1=0\). Let \(\bar u=-1-u\), \(\alpha=A+Bu\), \(\bar\alpha=A+B\bar u\), and \(D=\alpha\bar\alpha=A^2-AB-B^2\). At the five roots, the kernel values are \(4b,\alpha,\alpha,\bar\alpha,\bar\alpha\). The sum over the roots keeps precisely the Laurent exponents divisible by five, with weight five. Hence
\[
      T_n=\frac{5S_5[a,b]-(4b)^n}{2}=\alpha^n+\bar\alpha^n .
\]
For a supplied positive integer \(M\), set \(V_0=2,V_1=T_n\) and \(V_{j+2}=T_n V_{j+1}-D^n V_j\). Then \(V_M=\alpha^{nM}+\bar\alpha^{nM}\). Compute \(V_M\) by binary powering the two-dimensional recurrence, and take
\[
            \gcd\big(V_M^2-4D^{nM},n\big).
\]
This tests \((\alpha^{nM}-\bar\alpha^{nM})^2\) at polynomial bit cost in \(\log n\) and the written bit length of \(M\). The test is a Lucas order test in a quadratic algebra, here obtained from two cyclic grid values. [Williams, *A \(p+1\) method of factoring*, §§2–3](https://doi.org/10.1090/S0025-5718-1982-0658227-7)

## Exact projective probabilities

Draw \(a,b\) independently and uniformly modulo \(n\) until \(\gcd(D,n)=1\). One may return any proper gcd during this guard. The following probabilities are for the accepted draws, or equivalently with every rejected draw discarded. The condition already implies that at each \(r\mid n\) at least one of \(a,b\) is nonzero. The change of coordinates \((a,b)\mapsto(A,B)\) has determinant \(4\), so \(\alpha\) is uniform in the quadratic algebra \(E_r=\mathbb F_r[u]/(u^2+u-1)\) before the guard, and is uniform on \(E_r^\times\) afterwards. The Chinese remainder theorem gives independence at \(p,q\) both before and after conditioning. The local acceptance probabilities are \((1-1/r)^2\) in the split case and \(1-1/r^2\) in the field case. Thus the guard needs a constant expected number of draws.

Write \(\chi_r=(5/r)\) for the Legendre symbol and \(g_r=r-\chi_r\). The ratio \(\rho=\alpha/\bar\alpha\) is uniform on the cyclic group of norm-one elements, of order \(g_r\). When the algebra splits, \(\alpha=(s,t)\) gives \(\rho=(s/t,t/s)\). In the field \(\mathbb F_{r^2}\), the map is \(\alpha\mapsto\alpha^{1-r}\) with kernel \(\mathbb F_r^\times\) and image of order \(r+1\). In both cases the fibers are exactly the nonzero scalar multiples, giving a uniform projective parameter among the unit lines.

The local algebra is reduced. Consequently the scalar tested by the gcd vanishes at \(r\) exactly when \(\rho^{nM}=1\). For the accepted draw the two local probabilities and the split probability are
\[
     t_r=\frac{\gcd(nM,g_r)}{g_r},\qquad
     \Pr(\text{proper gcd})=t_p(1-t_q)+t_q(1-t_p).
\]
If exactly one of \(g_p,g_q\) divides \(nM\), the split probability is at least \(1/2\). The algorithm needs only \(n,M\). The acquisition cost of a suitable \(M\) is separate. If \(q=kp-1\), \((5/q)=-1\), and \(M=1\), then \(g_q=q+1=kp\) and \(t_q=1/k\). Since \(g_p=p\pm1<q\), one has \(t_p=1/g_p\). In particular \(q=2p-1\) with this character gives split probability \(1/2\). These are conditional families. The displayed probabilities apply without knowing \(k\) and make no density assumption on the primes.

## A fifth-grid test on Carmichael numbers

A second reviewer in the research discussion contributed the following use of the same grid. Let \(n\) now be a squarefree Carmichael number coprime to \(5\). Thus \(r-1\mid n-1\) for every prime \(r\mid n\), and \(a^n=a\bmod n\) for every scalar \(a\). Suppose \(n\) has a prime divisor \(p\) with \((5/p)=1\) and another \(q\) with \((5/q)=-1\). Assume \(k=(n-1)/(q-1)\) is neither zero nor one modulo \(q+1\).

Draw \(A,B\) independently uniformly modulo \(n\). Compute the constant coordinate \(H_n\) of \((A+B(X+X^{-1}))^n\) modulo \(X^5-1\) and take \(\gcd(n,H_n-A)\). This uses only \(n\). At \(p\), all five kernel values belong to \(\mathbb F_p\) and raising to the \(n\)-th power fixes each one. Their average is consequently \(H_1=A\) modulo \(p\).

At \(q\), \(\alpha=A+Bu\) is uniform in \(\mathbb F_{q^2}\) and the scalar \(A+2B\) is fixed under the \(n\)-th power. Conditional on \(\alpha\ne0\), put \(w=\alpha^{q-1}\), uniform in the norm-one group of order \(q+1\). Now \(\bar\alpha=\alpha w\), so \(\alpha^n=\alpha w^k\) and \(\bar\alpha^n=\alpha w^{1-k}\). The fifth-grid identity gives \(H_n=A\bmod q\) exactly when
\[
       w^k+w^{1-k}=1+w
       \quad\Longleftrightarrow\quad
       (w^k-1)(w^{k-1}-1)=0 .
\]
The two root subgroups are proper. Their union occupies at most \(2/3\) of a cyclic group. To see this, enlarge each to a maximal proper subgroup. If the maximal subgroups coincide their fraction is at most \(1/2\). Otherwise their distinct prime indices \(a,b\) give union fraction \(1/a+1/b-1/(ab)\le2/3\). Hence with probability at least \((1-q^{-2})/3\), the gcd contains \(p\) and excludes \(q\), regardless of the other primes. More precisely the probability of excluding this \(q\) is
\[
  (1-q^{-2})\left(1-
  \frac{\gcd(k,q+1)+\gcd(k-1,q+1)-1}{q+1}\right),
\]
since the two root subgroups intersect only at the identity, and \(\alpha=0\) gives equality. For instance \(561=3\cdot11\cdot17\), and \(2,10,16\) all divide \(560\). The discriminant \(5\) is a square modulo \(11\) and a nonsquare modulo \(17\), while \(560/16=35\equiv17\bmod18\). Thus this fifth-grid gcd can split \(561\) even though every scalar comparison \(a^{561}=a\bmod561\) holds.
