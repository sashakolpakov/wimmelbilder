# Square-root candidates formed from one modular power

Local research discussion, December 11, 2026. Fix an odd composite \(N\) with at least two distinct prime factors. The task is to return a residue \(y\) for which \(y^2=b+is\pmod p\) at even one unknown prime \(p\mid N\) and one interval index \(0\le i<W\). A gcd checks this relation once \(y\) is in hand. The [short-interval reduction](factoring-from-any-square-root-in-a-short-random-interval.md) uses a finder that returns a square root modulo the whole modulus. Here we test a family of explicit formulas against the weaker local requirement.

Let the stride \(s\) be a fixed unit, and \(b\) a uniform residue, optionally conditioned on the progression containing a unit square modulo \(N\). Before seeing \(b\), specify \(J\) tuples \((j,E,A,B)\), with \(0\le j<W\), integer exponent \(E\) written in binary, and polynomials in two variables of total degree at most \(D\), with integer coefficients. A tuple can output
\[
 t=b+js,\qquad y=A(t,t^E)/B(t,t^E)\pmod N.
\]
A successful evaluation uses a unit denominator. A proper coefficient, input or denominator gcd already gives a split. An algorithm may choose adaptively among the specified tuples and indices. A bank depending on the sampled start in any other way needs its own analysis. A randomized choice of the whole bank independent of the start is allowed by averaging. Write \(d=2D+1\).

**Consequence.** If such a bank hits at least one prime at some index with probability \(\eta>0\), testing ordinary odd exponents on independent uniform units splits \(N\) in expected work polynomial in \(J,W,D,1/\eta\), the input bit lengths and those of the exponents. This test uses the exponents and degrees of the bank and does not require identification of a successful input or a local prime. For a promise on random banks the bank must be reproducible at the claimed cost. Applied recursively, a uniform success guarantee within the quarter budget at every composite would give the target. This observation supplies no such choice of exponents on all inputs.

### A local projection of the input distribution

For one odd \(p^e\Vert N\), the law of \(b\bmod p\) conditional on a nonempty progression gives every set \(S\subseteq\mathbb F_p\) probability at most \(2|S|/(p-1)\). Fix all other prime-power coordinates of the start and collect the indices soluble there. If this set is empty the global conditioning event has probability zero. Otherwise choose one of the surviving indices. The local unit-square probability at this index is \((p-1)/(2p)\), because odd unit squares lift at every depth. The probability that \(b\bmod p\) lies in \(S\) and the full event occurs is at most \(|S|/p\). Integrating numerator and denominator over the same eligible coordinates proves the assertion. It also holds for translated \(t\bmod p\) and every fixed unit stride. This argument was supplied during the independent review.

### Counting hits on the multiplicative graph

Fix a native prime \(p>\max(W,d,2)\). For an attempted index \(i\), put \(k=(i-j)s\bmod p\). One value \(t=0\) can be charged separately. Work on the graph \(\{(t,t^E):t\in\mathbb F_p^*\}\) inside the multiplicative two-dimensional torus over an algebraic closure. Reduce \(A,B\) modulo \(p\), and remove all common polynomial factors before forming
\[
                        F(X,Z)=A(X,Z)^2-(X+k)B(X,Z)^2.
\]
Every valid original point remains covered after cancellation because the original denominator was nonzero there. If the reduced denominator is identically zero there are no valid points. The polynomial \(F\) is nonzero because \(X+k\) has a simple zero as a rational function. It has total degree at most \(d\). On any irreducible curve component of \(F=0\) inside the torus, the reduced denominator is generically nonzero by coprimality.

For a geometric irreducible component of degree \(l\) with noncollinear monomial exponents, at most \(2l^2\) scalars \(v\in\mathbb F_p^*\) preserve the component under \((X,Z)\mapsto(vX,v^E Z)\). Indeed its defining Laurent polynomial must transform into a scalar multiple of itself, since the finite exponent support does not change. Two independent exponent differences \((a,c),(a',c')\) then require \(v^{a+cE}=v^{a'+c'E}=1\). Their nonzero determinant has size at most \(2l^2\). Every other translate intersects the component at most \(l^2\) times, by the plane Bézout bound. If the component contains \(n\) points of the multiplicative graph, count ordered pairs according to their ratio in the first coordinate. This gives \(n^2\le2l^2 n+(p-1)l^2\), so \(n\le 2l^2+l\sqrt p\). The sum of the component degrees is at most \(d\).

The remaining geometric components have equations \(X^a Z^c=\xi\) with \(\gcd(a,c)=1\), \(|a|,|c|\le d\). Indeed a polynomial with collinear support is a monomial times a single-variable Laurent polynomial in a primitive monomial and splits over the algebraic closure. A vertical component contributes at most one graph point. Otherwise parametrize \(X=\alpha u^c, Z=\gamma u^{-a}\). For \(k\ne0\), \(\alpha u^c+k\) has simple zeros at nonzero \(u\) because \(0<|c|<p\). It cannot be the square of the rational restriction of \(A/B\) along this component. For \(k=0\), a square has even valuation at zero, so \(c\) must be even and \(a\) odd. On the graph this component requires
\[
              t^{a+cE}=\xi,\qquad a+cE\text{ odd}.
\]
There are at most \(\gcd(|a+cE|,p-1)\) solutions, including when \(E\) is negative. The exponent is nonzero.

Combining the counts, every off-index hit has at most \(1+d+2d^2+d\sqrt p\) possible local starts. An on-index hit obeys the same bound plus at most \(d(p-1)\) times the largest subgroup fraction \(\gcd(|a+cE|,p-1)/(p-1)\) for the indicated small integer pairs. For the special case \(y=Ct^E\) with \(C\) a unit, there is an elementary off-index check. If \(t\) and \(vt\) both solve \(C^2t^{2E}=t+k\), then \(t(v^{2E}-v)=k(1-v^{2E})\). For \(v\ne1\) at most one \(t\) is possible. Thus the number \(n\) of nonzero local solutions satisfies \(n(n-1)\le p-2\), independently of \(E\).

### Extracting the factor

Write \(L\) for the bit length of \(N\). First test all possible small prime divisors through, for example, \(P_0=\lceil(100LJW(d+1)^2/\eta)^2\rceil\). A divisor found here splits the composite or yields a prime-power certificate. This cutoff exceeds \(W,d\). With no divisor found, summing the nonexceptional local probabilities above over at most \(LJW\) choices contributes less than \(\eta/2\), including the projection factor for nonempty starts. The remaining contribution is at most \(2LJd\) times the maximum of \(\gcd(|a+cE|,p-1)/(p-1)\) over the native primes and the publicly enumerable exponents. Consequently the maximum is at least \(\eta/(4LJd)\). Only \(O(J(d+1)^2)\) exponent pairs need be tried.

For an odd exponent \(m=|a+cE|\), a uniform unit \(U\bmod N\) has \(U^m=1\bmod p\) with probability equal to the stated fraction. At another odd prime the probability is at most one half because \(m\) is odd. Independence modulo distinct primes implies that \(\gcd(U^m-1,N)\) is proper with probability at least half the incidence at the first prime, including in the presence of prime powers. Sampling a unit can itself expose a proper factor. Choosing the exponent pair uniformly gives the promised polynomial expected cost. For independently redrawn banks, the union bound above bounds the mean maximum from below, sufficient with a fresh uniform choice of a pair each time.

This accounts for high binary exponents in formulas with one base and arbitrary bounded-degree rational postprocessing. It does not address unrelated high powers of translated bases, or algorithms whose arithmetic decisions construct new formulas from the queried start outside the stated bank.
