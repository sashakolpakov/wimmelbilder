# Coupled projections of modular lines with a common coordinate

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), \(s\ge2\), and let \(k,b\ge1\) be given in binary. Put \(P_k(X)=\prod_{j=1}^k(X-j)\). Choose a uniform tuple \((x,y_1,\ldots,y_s)\bmod n\) subject to \((y_iP_k(x))^L=0\bmod n\) for each \(i\). All the constraints use the **same** \(x\). Record \(w_i=h_i(x)+c_i y_i\) for supplied units \(c_i\bmod n\), with \(h_1(X)=X\). One can take every \(h_i(X)=X\). More generally, the \(h_i\) may be integer polynomials with algorithms for evaluating them modulo any supplied prime divisor of \(n\).

Take \(b\) independent such tuples and condition on equality of their entire ordered vectors \((w_1,\ldots,w_s)\). At \(b=k\), the common vector has an exact sampler of polynomial expected bit cost in \(s,L,\log(2k)\) and the cost of evaluating the supplied polynomials. Two independent uniform residues modulo \(n\) suffice for its prime search. Certain prescribed affine restrictions of the recorded vector also have exact samplers. The one-word law from separately constrained pairs has a different fiber at every prime above \(k\). [One-word saturated law](saturated-modular-lines-and-recorded-prime-thresholds.md#removing-the-higher-prime-power-digits) · [Sampling a single replicated projection](full-projected-words-at-square-root-replication.md)

## Local fibers and exact sampling

For \(p^e\parallel n\) the constraint is \(p\mid y_iP_k(x)\), since \(e\le L\). At a prescribed full vector each \(x\bmod p^e\) determines all \(y_i\). If \(p\le k\) the local fiber is constant. If \(p>k\), any of the \(k\) offset residues for \(x\bmod p\) works. Outside those residues all \(y_i\) must vanish modulo \(p\), so there is exactly one further choice of \(x\bmod p\) on the event
\[
 I_p=\{w_1\notin[1,k]\bmod p,\quad w_i=h_i(w_1)\bmod p\ (2\le i\le s)\}.
\]
Here the interval denotes the listed residues \(1,\ldots,k\). The local fiber size is \(p^{e-1}(k+\mathbf1_{I_p})\). Set \(\rho_p=\Pr_{\rm unif}(I_p)=(p-k)/p^s\). After raising the fiber sizes to the \(b\)-th power, the density relative to a uniform vector is the product of normalized factors \(1+\lambda\mathbf1_{I_p}\) over \(p>k\), where
\[
                 \lambda=(1+1/k)^b-1.
\]
In particular the only active event for two identity projections is \(w_1=w_2\bmod p\) with the common residue outside the menu. A common \(x\) gives a background of \(k\) even when the two words differ.

For each \(p\mid n,\ p>k\), the normalized local law is a mixture of the uniform vector and the uniform vector conditioned on \(I_p\), with probability
\[
                a_p=\frac{\lambda\rho_p}{1+\lambda\rho_p}
\]
of using the latter. The prime choices must be independent. Let \(R\ge1\) be a public integer such that \(\lambda\le R k^{s-2}\). Draw \(R\) independent uniform residues modulo \(n\) and factor each of their gcds with \(n\) by trial division of the changing remainder. A given prime appears among the gcds with probability \(\pi_p=1-(1-1/p)^R\), independently across primes by CRT. The inequalities
\[
  \lambda\rho_p\le R/p,\qquad (1-1/p)^{-R}\ge1+R/p
\]
give \(a_p\le\pi_p\). Independently retain each appearing prime above \(k\) with probability \(a_p/\pi_p\). At a retained prime draw \(w_1\bmod p\) uniformly outside the menu and set the other local residues by the graph. Let \(H\) be the product of the retained distinct primes, taking \(H=1\) if none were retained. For each coordinate combine its specified residues modulo \(H\) by CRT and add \(H\) times an independent uniform residue modulo \(n/H\). This samples every remaining digit with its required law, including all higher digits at retained primes. For \(k\ge n\) all coordinates are simply uniform and independent.

In one gcd search the number of trial candidates is at most one plus the largest prime divisor of that gcd, up to a constant. The expected bound is at most \(1+\sum_{p\mid n}p/p=1+\omega(n)\), and there are at most \(L\) divisions that remove a prime factor with multiplicity. One can evaluate \(a_p\) via \(t=(k/(k+1))^b\) as \((1-t)\rho_p/(t+(1-t)\rho_p)\). The denominator is at least \(\rho_p\ge p^{-s}\) when the event exists, and \(\pi_p\ge1/p\). Clipped repeated squaring on \([0,1]\) computes \(t\) to \(j\) absolute bits with \(O(j+\log(2b))\) bits of working precision. The quotient and thinning need only another \(O(sL+\log(2R))\) bits, up to an absolute constant factor. Comparing certified intervals to independent uniform binary tapes gives exact coins in polynomial expected bit time. Thus the expected total cost is polynomial in the written data and numerical \(R\). At \(b\le k\) one has \(\lambda<e-1<2\), so \(R=2\) always suffices. For \(s\ge3\), \(R=1\) suffices whenever \(b\le(s-2)k\log k\), with natural logarithm. For two words, \(R\) remains polynomial in \(L\) when \(b=O(k\log(2L))\).

## Prescribed affine relations and linear observations

One may report any public linear differences of the sampled words. A stronger operation is to impose in advance the full-modulus restrictions \(w_i=A_iw_1+B_i\bmod n\) for \(2\le i\le s\). Under the uniform vector conditioned on these equations the first word is uniform, and it determines all the others. Thus the same density product applies on a different base measure. At \(p>k\) the active event now consists of the residues \(v\) outside the menu satisfying every congruence
\[
                      h_i(v)-A_i v-B_i=0\bmod p .
\]
Assume the differences are given as explicit polynomials of degree at most \(D\ge1\) and at each \(p\mid n,\ p>k\) at least one has a coefficient nonzero modulo \(p\). A sufficient public check is that the gcd of \(n\) with all their coefficients together is 1. The number \(m_p\) of allowed roots is at most \(D\), so here \(\rho_p=m_p/p\). With \(R\ge\lambda D\) the same thinning proof works. At each exposed prime compute the gcd of the differences over the residue field and intersect its roots with those of \(X^p-X\) by modular powering and a polynomial gcd. Split the resulting squarefree product of linear factors over the field, and remove the roots in the menu. For an odd prime, a random polynomial modulo a remaining product of linear factors takes independent uniform values at its distinct roots. Classify these values as zero, nonzero squares or nonsquares by polynomial gcds and powering to \((p-1)/2\). Any two roots fall in different classes with probability at least \(1/2\), so a nontrivial split needs at most two trials on average. At \(p=2\) check both residues. These operations take expected polynomial time in \(D,L,s\). When \(m_p=0\), discard the prime. Otherwise a retained prime supplies a uniform remaining root. Lift the first word as before and compute the other words from the prescribed equations. At \(b=k\) one may take \(R=2D\). [Cantor and Zassenhaus, factoring over finite fields](https://doi.org/10.1090/S0025-5718-1981-0606517-5)

In particular for \(s=2\), \(h_2(X)=X\), and \(w_2=Aw_1+B\), the test \(\gcd(A-1,B,n)=1\) suffices. The active set at each exposed prime is empty or a single explicitly computable residue. This gives an exact full pair on an affine relation of prior probability \(1/n\) using two uniform gcd probes at \(b=k\). If \(A=1,\ B=0\), the restricted event at each prime is just \(w_1\notin[1,k]\bmod p\). The density then recovers the single common-word law. The preceding sparse-root bound requires the stated nonidentity assumption.

For the unrestricted vector, if a proposed factor test is a nonconstant linear equation modulo \(p\) with at least one unit coefficient there, its probability is at most \(1/p+a_p\). This follows by separating the activated component from the uniform one, regardless of the graph chosen. Similarly, on the affine restriction the probability of the active root event is \((1+\lambda)\rho_p/(1+\lambda\rho_p)\le(1+\lambda)D/p\). At \(b=k\), bounded-degree nonidentity polynomials therefore give vanishing local probabilities at growing primes. Making a polynomial graph coincide identically with the imposed line modulo a prime removes the degree bound there and restores the full outside-menu event. These estimates concern the specified linear and root tests.

The common-coordinate construction and the question about its linear differences arose in discussion with ROOT.
