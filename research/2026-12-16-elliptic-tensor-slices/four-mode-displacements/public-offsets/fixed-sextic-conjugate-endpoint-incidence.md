# Incidence of fixed algebraic conjugate endpoint tests on balanced prime pairs

Let \(K\) be a fixed number field of degree \(D\), \(W=A/B\in K^\times\) have infinite multiplicative order, with \(A,B\) fixed nonzero algebraic integers, and \(V_1,\ldots,V_s\) be fixed nonzero targets in \(K\). Sample \(p,q\) independently and uniformly from the primes in \([P,2P]\), conditioning on distinctness if desired. Exclude the finite primes at which these elements or their inverses lack good reduction. The probability that some component at \(p\) satisfies
\[
W^{pq}=V_j\pmod{\mathfrak p},\qquad \mathfrak p\mid p,
\]
is \(O_{K,A,B,s}(\log P/\sqrt P)\). One can interchange the two native primes and take the union. This also controls a rank drop whose necessary condition is equality at any of the finitely many geometric components. It applies to an \(N\)-selected chart when its entire prespecified portfolio has controlled total constants. Arbitrary algebraic integers manufactured from \(N\) fall outside the fixed-element hypothesis.

For fixed \(\mathfrak p\) write \(k\) for the order of \(W\) in the residue field. The exponent \(p\) is coprime to \(k\). For any fixed target the possible \(q\)'s then occupy at most one residue class modulo \(k\), given \(p,\mathfrak p\). Counting integers rather than requiring any sieve theorem for progressions, the conditional fraction among primes is \(O_s(\log P(1/k+1/P))\). There are at most \(D\) ideals over \(p\).

For \(k\le\sqrt P\) any such \(p\) divides the nonzero rational integer \(|N_{K/\mathbf Q}(A^k-B^k)|\). Since \(W\) has infinite order this integer never vanishes. Its logarithm is at most
\[
D\log 2+k\sum_{\sigma:K\hookrightarrow\mathbf C}
  \log\max(1,|\sigma A|,|\sigma B|).
\]
It has \(O_{K,A,B}(k/\log P)\) distinct rational prime divisors in the sampling interval. Divide by \(\asymp P/\log P\) primes, multiply by the conditional progression bound and sum over the possible exact orders through \(\sqrt P\). The result is \(O_{K,A,B,s}(\log P/\sqrt P)\). For larger orders the conditional progression estimate gives the same bound directly. When \(A/B\) is a root of unity, the finite-order hypothesis changes the endpoint and must be analyzed separately. A generic positive-rate claim for a different family of pivots or intermediate states requires its own incidence analysis.

## The cyclic quadratic-by-cubic test

Let \(\sigma_2,\sigma_3\) denote the commuting generators of order 2 and 3. On a regular row set
\[
W=\frac{z\,\sigma_2\sigma_3 z}{(\sigma_2 z)(\sigma_3 z)}.
\]
Both relative norms of \(W\) are 1. At a completely inert prime \(p\) its order \(m\) divides \(\Phi_6(p)=p^2-p+1\). For the two norms, write \(p^3+1=(p+1)\Phi_6(p)\) and \(p^4+p^2+1=(p^2+p+1)\Phi_6(p)\); the remaining factors are coprime. Every Galois conjugate is a Frobenius power. Consequently the local endpoint agrees with some conjugate exactly when \(q\equiv p^a\bmod m\) for one of six indices. Modulo \(\Phi_6(p)\) the six powers have representatives \(1,p,p-1,-1,-p,1-p\), which also represent the powers modulo \(m\). For distinct odd primes \(p<q\le2p\) this forces \(m\le q+p\le3p\). The stronger premise with the full \(\Phi_6(p)\) cannot hold for any \(p<q<(p-1)^2+1\) with \(p,q\) large. Conversely a proper split can occur on a structured skew pair or through a smaller actual order.

Where the Galois action is written and the equality holds throughout a complete native algebra, iterating the relation with an order-dividing-six conjugation gives the necessary filter \(W^{N^6-1}=1\). For equality at just one prime ideal with the conjugation moving that ideal, this iteration need not hold on that component. The fixed-target incidence bound above still applies.

For the particular generator \(Y=\zeta_7+\zeta_7^{-1}\), \(X^2=d\), \(z=1+X+Y\), one may check the infinite-order premise without a discrete logarithm. The minimal polynomial of \(Y\) gives \(\prod_i(1+X+Y_i)=2d-1+(d-1)X\), hence \(N(z)=-d^3+6d^2-5d+1\). Any rational prime \(r\ne 7\) dividing this integer witnesses infinite order; for \(d=-1,-2\) use \(13,43\). The norm is odd and \(1\bmod d\), so \(r\nmid2d\). At a prime above \(r\) dividing a conjugate of \(z\), write the six nonnegative conjugate valuations as a two-by-three table. Two entries in the same column cannot both be positive since the elements differ by \(2X\). Two in the same row cannot both be positive since distinct \(Y\)-conjugates remain distinct modulo \(r\) (the cubic discriminant is \(49\)). If \(W\) were torsion, all mixed differences for adjacent columns of this table would vanish by applying the conjugates of the cross-ratio formula. The difference of the rows would be constant. They share at least one all-zero column, forcing the rows to be equal despite having disjoint, nonempty combined support.
