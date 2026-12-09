# Coverage of mixed square-norm witnesses on balanced semiprimes

Write \(N=pq\) for a product of distinct odd primes. Consider positive integers satisfying
\[
x^2-cNy^2=z^2,\qquad \gcd(x,y,z)=1.
\]
A witness with \(z\) invertible modulo \(N\) is mixed if \(x/z\) equals \(+1\) at one input prime and \(-1\) at the other. Such a witness gives a proper divisor by \(\gcd(x-z,N)\). All proportions below refer to the inputs themselves. No distribution of a continued fraction or of its period is assumed.

## The search and its cost

Choose integer caps \(B,K,T\ge1\). For each \(1\le c\le B\), the target bounds are \(z^2\le K\sqrt{cN}\) and \(y\le 2^T\). The established primitive phase-window enumeration covers small norms. The following elementary version for a search starting at the origin works for every nonsquare \(D=cN\), including all residue classes modulo eight. A square \(D\) with \(N\) squarefree requires \(N\mid c\), in which case \(B\) pays trial division.

Set \(\alpha=\sqrt D\) and let \(v_i=(p_i,q_i)\) be its simple continued-fraction convergents, with \(v_{-1}=(1,0)\). The equation gives \(\gcd(x,y)=1\) by primitivity and
\[
y^2|x/y-\alpha|={z^2\over x/y+\alpha}\le K.
\]
Take the last \(i\) with \(q_i\le y\). The standard convergent error bound gives
\[
|\det(v_i,(x,y))| < y/q_{i+1}+Kq_i/y.
\]
If \(y\le2(K+1)q_i\), expansion in the unimodular basis \(v_i,v_{i-1}\) has both coefficients bounded in absolute value by \(3K+4\). Indeed the coefficient of \(v_{i-1}\) is bounded by \(1+K\), and the denominator coordinate bounds the other one. If \(y>2(K+1)q_i\), then \(y>q_{i+1}/2\). Otherwise the displayed determinant has absolute value less than one and primitivity would give \(y=q_i\). In this second case expand in \(v_i,v_{i+1}\). The other determinant is bounded by \(y/q_{i+2}+Kq_{i+1}/y<1+2K\).

Enumerating those coefficient pairs up to the first convergent denominator exceeding \(2^T\) therefore covers the target. Check the original equation by integer square root, check the caps exactly, and compute the gcds on each retained triple. The numerical cost per helper is at most \(O((T+1)(K+1)^2)\) pairs, including unsuccessful ones. Fibonacci growth bounds the number of steps. The partial quotients of \(\sqrt D\) are at most \(2\lfloor\sqrt D\rfloor\) after the initial term, so even the last denominator has \(O(T+\log(2D))\) bits. Standard exact quadratic continued-fraction arithmetic and the integer tests give total bit cost polynomial in \(B,K,T,\log(2N)\). For \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), caps \(B,K,T=\exp(O(Q_N))\) pay \(L_N[1/4,O(1)]\) for this recognition step.

## How many inputs admit a witness at bounded numerical height?

Let \(X\) be large. Count balanced semiprimes with both factors in \([\sqrt X,\sqrt{2X})\). There are \(\asymp X/\log^2 X\) such inputs by the prime number theorem. Let \(\mathcal A(B,Y,Z)\) count distinct ones admitting a primitive triple with \(c\le B\) squarefree, \(\gcd(c,N)=1\), \(1\le y\le Y\), and \(1\le z\le Z\). For \(Z\le\sqrt X\),
\[
\mathcal A(B,Y,Z)\ll
 Z\sqrt{BX}\log(2B)\log^2(2Y)
 +BY\log(2B)\log(2Y).                                      \tag{1}
\]
The estimate includes triples having the same sign at both primes.

Indeed \(\gcd(x,z)=1\). A prime dividing both would have its square dividing \(cNy^2\), and squarefreeness of \(cN\) would force it to divide \(y\). Also \(\gcd(z,cy)=1\), since any common prime would divide \(x\). For fixed \(c,y\), put \(m=cy^2\). The pair \((x,z)\) lies in a lattice \(x\equiv\rho z\bmod m\) where \(\rho^2=1\bmod m\). There are at most \(2\tau(c)\tau(y)\) such residue classes by the local counts at odd prime powers and at powers of two. This includes \(m=1\).

Here \(0<x\le L=\sqrt{3cX}\,y\). In any one lattice, the rectangle \([0,L]\times[0,Z]\) has at most \(1+2LZ/m\) primitive positive points. Order them by slope. Every two adjacent rays bound a triangle of area at least \(m/2\), since their determinant is a nonzero multiple of \(m\). The triangles have disjoint interiors. Distinct primitive positive points give distinct rays. Each pair fixes \(N=(x^2-z^2)/m\). Summing the rectangle bound proves (1) using \(\sum_{j\le U}\tau(j)\ll U\log(2U)\) and partial summation.

For \(B,K=\exp(O(Q_X))\) the search bound implies \(Z\le (2BX)^{1/4}\sqrt K=X^{1/4}\exp(O(Q_X))\). At \(Y=X^{3/4}\exp(O(Q_X))\), (1) gives an upper proportion \(X^{-1/4+o(1)}\). More generally the proportion tends to zero whenever \(Y\le X^{1-\epsilon}\) for fixed \(\epsilon>0\). These conclusions also hold for arbitrary positive helpers up to \(B\). Eventually all are coprime to both input primes. Write \(c=s^2u\) with \(u\) squarefree, replace \(y\) by \(sy\), and divide out the common content. That content divides \(s\) by primitivity and valuation at each prime of \(\gcd(x,z)\). The new \(z\) is at most \(Z\) and the new \(y\) at most \(\sqrt B\,Y\), which preserves the stated exponents. The bound on \(y\) here is numerical. The earlier search admits a much larger \(y\) specified by its bit length.

## Sharp lower bound with separated factors

For all sufficiently large \(X\), at least \(\gg X^{3/4}/\log^2X\) distinct inputs in that balanced range admit a mixed witness with \(c=3\), \(y=4\), \(z<X^{1/4}\), and \(q/p=4/3+O(X^{-1/4})\).

Put \(S=\sqrt X\), \(h=\sqrt S/16\), and \(t\in[1.01S,1.04S]\). Count primes \(p\in(t-h,t]\) and \(q\in(4(t-h)/3,4t/3]\). Zaccagnini's mean-square theorem for prime counts on \([s,2s]\) implies that for lengths of order \(\sqrt s\), a set of starting endpoints of measure \(o(s)\) accounts for all failures of the lower bound \(\gg\sqrt s/\log s\). Apply it to the right endpoints \(t\) and \(4t/3\) and the corresponding fixed lengths \(h\) and \(4h/3\). The union of their two exceptional sets has measure \(o(S)\). Integrating the product of the prime counts therefore gives \(\gg S h^2/\log^2 S\). Each pair contributes at most \(h\) in this integral. Both primes lie in the required balanced range, with \(p<q\), so distinct pairs give distinct inputs. [Zaccagnini, *Primes in almost all short intervals*, main theorem, p. 225](https://bibliotekanauki.pl/articles/1390756.pdf#page=1).

For each pair set
\[
x=4p+3q,\qquad z=|4p-3q|.
\]
Then \(0<z\le4h\), \(x^2-48N=z^2\), and \(x\) is odd, so the triple with \(y=4\) is primitive. The two integers \(x\pm z\) are \(8p,6q\) in some order. Also \(0<x-\sqrt{48N}=z^2/(x+\sqrt{48N})<1\). Hence the single public test \(x=\lceil\sqrt{48N}\rceil\) followed by a square test and a gcd factors this whole subclass in polynomial bit cost. This is a scaled Fermat test. The short-interval argument proves its coverage without a simultaneous-primes conjecture or a restriction on \(3N\bmod8\). Together with (1), this gives the exponent \(-1/4+o(1)\) for the proportion admitting mixed witnesses, for example through \(y\le X^{3/4}\), \(3\le B=\exp(O(Q_X))\) and \(1\le K=\exp(O(Q_X))\).

## An infinite family already at unit norm

There is a fixed, effectively specifiable list of at most 1,225 pairs \((c,y)\) with \(c>1\) squarefree and \(c\equiv1\bmod8\), and a fixed \(\delta>0\), such that for every sufficiently large \(X\) at least
\[
\gg \frac{\sqrt X}{(\log X)^{50}}
\]
distinct semiprimes \(N=pq\le X\) with \(1+\delta\le q/p<\sqrt2\) and \(p,q\equiv1\bmod8\) have \(1+cNy^2=x^2\) with mixed signs for some pair on the list. This count is cumulative.

The input from prime-distribution theory is the unconditional quantitative Maynard–Tao–Polymath theorem for 50 admissible affine forms, as stated in Kim's Lemma 5. The difference-divisibility construction and the identity for two successful primes are already in Kim's Lemmas 6–8, with earlier provenance in Remark 9. We use a congruence refinement to obtain the specified real quadratic orders. [S. Kim, *Two Remarks on the Largest Prime Factors of \(n\) and \(n+1\)*, §§2–3](https://cs.uwaterloo.ca/journals/JIS/VOL23/Kim/kim22.pdf#page=4).

Construct 50 distinct positive slopes \(a_i\) such that every pairwise difference divides both slopes and every slope is a square in \(\mathbb Q_2\). Start with \(\{1\}\). For a current set with least common multiple \(M\), choose \(L\) to be \((8M)^2\) times an integer square, with \(L>100\max_i a_i\). Replace the set by \(\{L\}\cup\{L+a_i\}\). An old difference divides \(L\) and both translated slopes. The new differences from \(L\) are the old slopes and divide \(L\). Further, \(L\) is a square and \(L+a_i=a_i(1+L/a_i)\), where the second factor is \(1\bmod8\) and is a square in \(\mathbb Q_2\). The final maximum-to-minimum slope ratio is below \(1.01\). All constants can be fixed before the factoring input arrives.

The forms \(8a_i r+1\) are admissible because \(r=0\) avoids zero for every prime modulus. Apply Kim's Lemma 5 with prime-value ceiling \(\sqrt X\). It gives \(\gg\sqrt X/(\log X)^{50}\) positive integers \(r\) for which some \(i<j\) give distinct primes \(p=8a_i r+1,\ q=8a_j r+1\) with \(a_i<a_j\). For that pair set \(\Delta=a_j-a_i,\ s=a_i/\Delta\). Then
\[
(s+1)p-sq=1,\quad x=(s+1)p+sq,\quad x-1=2sq,\quad x+1=2(s+1)p .
\]
The squarefree part \(c\) of \(s(s+1)=ch^2\) is greater than one since \(s^2<s(s+1)<(s+1)^2\). The product \(s(s+1)=a_i a_j/\Delta^2\) is a square in \(\mathbb Q_2\), hence \(c\) is odd and \(c\equiv1\bmod8\). Take \(y=2h\). We obtain \(x^2-cNy^2=1\). The two signs at \(p,q\) are opposite, and for large \(r\) both primes exceed every helper. For a fixed pair, the smaller prime determines \(r\), so each \(N\) has at most \(\binom{50}{2}\) preimages. The finitely many distinct limiting ratios \(a_j/a_i>1\) give the claimed uniform separation for large \(r\).

For these inputs \(D=cN\) is squarefree and \(1\bmod8\). The unit \(\eta=x+y\sqrt D>1\) is totally positive. Write it as \(\epsilon^k\) for the maximal order's least totally positive unit \(\epsilon>1\). The ramified residue maps at \(p,q\) send a norm-one unit to signs. Since \(\eta\) is mixed, \(k\) is odd and \(\epsilon\) has the same mixed signs. Also \(\log\epsilon\le\log\eta<\log(2x)=\tfrac12\log N+O(1)\). A finite list of square tests on \(1+4s(s+1)N\) and gcds thus gives polynomial bit cost on this family. Nothing in the argument requires computing a fundamental unit.

At fixed \(B,Y\) and \(z=1\), there are also only \(O_{B,Y}(\sqrt X)\) such inputs up to \(X\), since each \(c,y\) permits \(O_{B,Y}(\sqrt X)\) choices of \(x\) and \(x\) then determines \(N\). Thus the cumulative exponent \(1/2\) is sharp for this fixed list. Infinitude holds for at least one of the pairs by pigeonholing. Identifying a particular such pair remains open in this argument.

## The remaining large-height question

For squarefree \(D\), factor \(x^2-z^2=Dy^2\). Since \(\gcd(x,z)=1\), \(g=\gcd(x-z,x+z)\) is 1 or 2. The two factors divided by \(g\) are coprime. When \(g=2\), the equation and squarefreeness give \(2\mid y\). Splitting their squarefree parts gives, up to their order and the sign of \(z\),
\[
\kappa x=d_1u^2+d_2v^2,\quad
\kappa z=d_1u^2-d_2v^2,\quad
\kappa y=2uv,\qquad
d_1d_2=D,\quad \kappa=2/g.
\]
The two terms on the right are coprime. The modular signs are opposite exactly when \(p,q\) divide different \(d_i\). A productive short norm therefore requires a small represented value in one of these particular diagonal forms. In fact, for \(\alpha=\sqrt{d_2/d_1}\),
\[
v^2\left|\alpha-u/v\right|
=\frac{\kappa |z|}{\sqrt D\,(1+u/(v\alpha))}.
\]
On balanced inputs at the stated cap this is less than \(1/2\) for large \(X\). Thus \(u/v\) is a convergent to this hidden \(\alpha\). The usual lower error bound for a convergent implies its next partial quotient exceeds \(\sqrt D/(2Z)-2\).

There is also a sufficient bound at the same scale. Take a split separating the two input primes and suppose \(1\le Z<\min(p,q)\). Suppose a positive convergent \(u/v\) satisfies \(2uv\le Y\) and its next partial quotient \(a'>4\sqrt D/Z\). Then
\[
v^2|\alpha-u/v|<1/a',\qquad
u/(v\alpha)<1+1/(a'\alpha v^2)<1+Z/(4d_2v^2)<5/4.
\]
The nonzero integer \(E=|d_1u^2-d_2v^2|\) is consequently less than \(Z\). Taking \(x=d_1u^2+d_2v^2,\ y=2uv,\ z=E\) and dividing out the common content gives a primitive triple in the bounds. Both original primes exceed \(E\), so the two local signs are defined and opposite and survive division by the content.

The public search uses only \(N\) and its trial helper. The hidden split and its partial quotient express precisely what an existence proof could supply. At \(Z=(cN)^{1/4}\sqrt K\) the relevant partial quotient has size of order \((cN)^{1/4}/\sqrt K\). Whether every remaining input admits a useful split reaching that scale within the allowed bit length of \(y\) is open. The prevalence bounds above stop at a cap on numerical \(y\).
