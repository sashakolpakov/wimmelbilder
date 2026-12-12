# Shared large primes in small translates of a reduced ideal

Let \(N=pq\) be a product of two different primes greater than three, \(D=sN\) for \(s=2\) or \(6\), \(O=\mathbb Z[\sqrt{-D}]\), and \(G=\mathrm{Cl}(O)\). Set \(X=\sqrt D\), \(L=\log N\) and \(Q=L^{1/4}(\log L)^{3/4}\). Use the canonical reduced integral ideal in each proper class. Its norm is at most \(2X/\sqrt3\). Assume first that \(h=|G|\ge X/L^{c_0}\) for a fixed \(c_0\). The last section removes the need to identify such an order from the input.

Draw a Haar class \(g\). For every integral ideal \(C\) of norm at most \(U=\exp(aQ)\), including the identity, let \(I_C\) be the canonical ideal of \(g[C]\). For fixed \(a>0\) there is a constant \(K(a)>0\) with the following property except on an event of probability \(O(e^{-Q})\). For **every pair** \(C,E\), if a prime \(r>Z=\exp(K(a)Q)\) divides both reduced norms, then the principal ideal
\[
                         I_C\,E\,\overline C\,\overline {I_E}           \tag{1}
\]
has a rational integer generator. Consequently \(I_C\) and \(I_E\) agree at **every prime ideal over rational primes above \(U\)**. Conversely, for pairs with a nonrational generator of (1), the two norms have no common prime above \(Z\). The claim allows an algorithm to choose its two translates after inspecting \(g\) and any of these reduced ideals. It covers only translates of the stated norm.

This addresses a way to reuse a split prime deliberately: translate the same class and compare its reduced norms. A shared large prime can indeed persist, including in several known multiples that are already reduced. The rational-generator test identifies when the entire large-prime part persists with its original orientations. The estimate below bounds a *change* of that part accompanied by a shared large prime. It uses no independence assumption between the two translates.

## A norm equation for an actual pair

Fix \(C,E\), put \(B=\mathrm{Nm}(C)\mathrm{Nm}(E)\le U^2\), and write \(m=\mathrm{Nm}(I_C)\), \(n=\mathrm{Nm}(I_E)\). The class of (1) is trivial. Its two generators are \(\pm(x+y\sqrt{-D})\) with \(x,y\in\mathbb Z\). Then
\[
 x^2+Dy^2=Bmn,\qquad |x|\ll X\sqrt B,\qquad |y|\ll\sqrt B .             \tag{2}
\]
If \(y=0\), take local valuations of (1) at conjugate primes over any split rational prime \(\ell>U\). A rational principal ideal has equal valuations there. Hence the signed exponent (the difference between the two oriented valuations) is the same in \(I_C\) and \(I_E\). Both reduced ideals are primitive, so at a split prime each uses at most one orientation. At an inert prime both have exponent zero. At a ramified prime primitivity restricts both exponents to zero or one, and their sum in a rational ideal must be even. Thus the two local ideals agree at all rational primes above \(U\). One can test \(y=0\) from Hermite forms by testing whether the integral ideal (1) is a rational integer multiple of \(O\).

For \(y\ne0\) and a shared prime \(r>Z\) we have \(r^2\mid x^2+Dy^2\). As \(D\) is squarefree, a prime dividing \(D\) and exceeding \(|y|\) cannot satisfy this congruence. Every other such \(r\) gives at most two possible residues of \(x\bmod r^2\) for each fixed \(y\), by simple-root lifting. In these bounds take \(K(a)\) large enough that \(Z\gg U\).

## Counting the nonrational cases

For all ideals \(C\) in the menu remove the event that \(\tau(m)>V=\exp(vQ)\), where \(v=2a+6\). Each translate separately is Haar. The number of reduced ideals of any norm \(m\) is at most \(\tau(m)\), by the local splitting types. The elementary estimate \(\sum_{m\le T}\tau(m)^2\le\sum_{m\le T}\tau_4(m)\ll T(1+\log T)^3\) follows from \((e+1)^2\le\binom{e+3}3\) at prime powers and three harmonic sums. Therefore the probability removed per translate is \(\ll L^{c_0+3}/V\). The total number of translates is at most \(\sum_{j\le U}\tau(j)\le U(1+\log U)\). The total removed probability is \(o(e^{-Q})\).

For an actual remaining solution of (2), \(\tau(Bmn)\le B V^2\). Thus a fixed triple \(x,y,r\) yields at most \(B V^3\) possible original classes \(g\): there are at most \(\tau(Bmn)\) choices of \(m\), at most \(\tau(m)\le V\) canonical ideals of norm \(m\), and \(g\) is determined by \(I_C,C\). Triples with no such good realization contribute zero.

Set \(R=X^{2/3}\). Summing the two residue classes up to \(|x|\ll X\sqrt B\) gives, for \(Z<r\le R\), at most
\[
                      O(BX/Z+\sqrt B R)
\]
triples with \(0<|y|\ll\sqrt B\). For \(r>R\), put \(w=(x^2+Dy^2)/r^2\), so \(1\le w\ll B X^{2/3}\) and
\[
                             x^2-wr^2=-Dy^2 .                          \tag{3}
\]
For each \(w,y\) there are \(O(\tau(Dy^2)(1+\log(XB)))\) solutions within (2). If \(w\) is square, factor the left side into two integers. Otherwise \(x+r\sqrt w\) is an integer of \(\mathbb Q(\sqrt w)\) whose principal ideal has norm \(Dy^2\). At most \(\tau(Dy^2)\) ideals have that norm in the maximal order. Two generators of the same ideal differ by a unit. Both real embeddings have absolute value \(\ll X\sqrt B\), and their nonzero product has absolute value at least one. This bounds the range of their log absolute values by \(O(1+\log(XB))\). Absolute values above one of quadratic units are at least \((1+\sqrt5)/2\), by their integral trace and norm \(\pm1\). Hence at most \(O(1+\log(XB))\) unit multiples lie in this range, including signs. Counting all maximal-order integers is an upper bound even when \(\mathbb Z[\sqrt w]\) is nonmaximal. This is the large-square-divisor method for a quadratic polynomial; the explicit norm bound here keeps its dependence on \(D\). [Rudnick, *Squarefree values of quadratic polynomials*](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/squarefrees.pdf).

Since \(\tau(D)\le16\) and \(|y|\ll\sqrt B\), we may use \(\tau(Dy^2)\ll B\). The number of triples with \(r>R\) is \(O(B^{5/2}X^{2/3}(1+\log(XB)))\). Dividing the bounds for good classes by \(h\) and summing over all \(C,E\) gives an upper bound
\[
 \operatorname{poly}(L)\,U^2\, V^3
 \left(\frac{U^4}{Z}+U^7 X^{-1/3}\right).
\]
For instance, \(K(a)=6a+3v+5\) suffices. This proves the claimed probability after restoring the discarded event. All estimates count exact shared primes and exact reduced classes.

## What the tracked multiplication relations can recover

There is a further consequence for the actual principal relations in a menu of these translates. With probability \(1-O(e^{-Q})\), each norm \(\mathrm{Nm}(I_C)\) has a prime above \(Z\), outside \(\{2,3,p,q\}\), occurring to exponent one. To see this for a fixed translate, apply the private-prime proof for one Haar norm, with its much larger threshold \(\exp(dL^{3/4}(\log L)^{1/4})\) and with \(d\) sufficiently small in terms of \(a\). The raw exceptional probability there is \(\exp(-Q/(16d)+o(Q))\); returning to the held Haar law costs at most a polynomial in \(L\) under the stated lower bound on \(h\). A union bound includes every translate. This use of the single-word bound needs no joint Haar law for a pair. [Rankin estimate for a factored Haar norm](https://github.com/sashakolpakov/wimmelbilder/blob/bc7ee9e533b5c6ac42be4d28327f77ddb60232a7/research/2026-12-12-050333-807275Z-hourly-e0161f379805/haar-ideal-samples-private-norm-primes-and-odd-order-relations.md).

Group translates by equality of \(I_C C^{-1}\) up to multiplication by a rational number. This is an equivalence relation, testable by rational ideal arithmetic, and its pair test is exactly the rational-generator case of (1). Include \(C=O\) in the menu. Within each group the entire oriented prime part above \(U\) is identical. Each group has a prime above \(Z\) of exponent one, appearing in no other group. These assertions permit inspecting any subcollection after the sample is known.

Use one coordinate per split rational prime, with opposite signs for its two orientations, and one valuation coordinate per ramified prime. Rational principal ideals have zero split coordinates and even ramified coordinates. Write \(a_C\) for the exponent vector of \(I_C\) and \(c_C\) for that of \(C\). The tracked multiplication rows \(R_C=a_C-a_O-c_C\) are principal relations. If \(C,E\) are in the same group, \(R_C-R_E\) is the vector of a rational fractional ideal. Add the elementary rows \(2e_\ell\) for the ramified primes actually present. It now suffices to keep one \(R_C\) from each nonbase group. Their private coordinates form a signed identity minor disjoint from the ramified columns and the base group. In the saturation at two of the resulting lattice, the coefficient on each retained row must therefore already be integral. Only the individual ramified unit vectors \(e_\ell\) can add new ideal classes.

For sufficiently large \(N\), all \(\mathrm{Nm}(C)\) and \(\mathrm{Nm}(I_C)\) are less than \(N\). If a native prime occurs in a norm, its gcd with \(N\) immediately gives a factor. Otherwise the only ramified primes present divide \(s\). Their individual ideals have square generated by the corresponding positive rational prime, so their normalized native signs are synchronized. Consequently the tracked rows and any of their iterated divisions by two give no mixed sign on this event. This result concerns the information in the specified multiplication rows. Independently obtained principal relations on the very same prime atoms could have a different outcome.

## Obtaining the order and interpreting the certificate

In the two-order reduced-ideal sampler, one raw trial accepts at rate \(A_s=h_s/[(m_s+1)Y_s]\), with \(m_s\asymp L\), \(Y_s\asymp X\), and \(\max_s A_s\ge1/\operatorname{poly}(L)\). Race the two orders to \(k=\lceil cQ\rceil\) acceptances using independent trials, one per arm per round. If \(A_*=\max_s A_s\), by round \(\lceil2k/A_*\rceil\) a best arm has at least \(k\) acceptances except with probability \(e^{-\Omega(k)}\). An arm with \(A_s<A_*/16\) has fewer than \(k\) by that round with the same error bound, by the binomial tails. Choose the constant \(c\) sufficiently large. The selected field therefore meets the class-number requirement except with probability \(O(e^{-Q})\). The race takes polynomial expected bit work. Its first accepted class is Haar conditional on the entire pattern of indicators, so the estimates apply to it. The sampler also delivers the factored reduced norm of this first ideal. [Uniform trial and indicator-only race](https://github.com/sashakolpakov/wimmelbilder/blob/bc7ee9e533b5c6ac42be4d28327f77ddb60232a7/research/2026-12-12-050333-807275Z-hourly-e0161f379805/haar-ideal-samples-private-norm-primes-and-odd-order-relations.md).

The new norm in every specified translation can be computed by ideal multiplication and reduction. Its factorization does not follow from this estimate. The unconditioned proof applies even to postselection among all integral shifts of the specified size; sampling a new base class conditional on a designated large common prime, translating by that large prime itself, or using unrelated Hensel rows are different operations.
