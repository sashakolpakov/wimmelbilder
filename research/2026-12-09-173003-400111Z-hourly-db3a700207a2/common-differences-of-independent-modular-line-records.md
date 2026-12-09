# Common differences of independent modular-line records

Let \(n\ge2\), \(L=\operatorname{bitlen}(n)\), and \(j\ge1\) be a binary replication count. A record starts with a uniform triple \((x,y_1,y_2)\bmod n\) subject to \(((x-1)y_i)^L=0\bmod n\) for both indices. Write \(w_i=x+y_i\) and report the cyclic difference \(d=w_2-w_1\bmod n\). Draw \(j\) **independent triples** and condition their reported differences on being equal. Write \(\mu_{n,j}\) for the law of the common residue. [Shared-coordinate record and its local fibers](coupled-projections-of-modular-lines-with-a-common-coordinate.md#local-fibers-and-exact-sampling)

On every modulus an exact sampler uses expected bit work
\[
 (1+\min\{2^{j/2},n^{1/4}\})\operatorname{poly}(L,\log(2j)).
\]
On squarefree moduli a second exact sampler uses expected bit work
\[
 (1+\sqrt{Ln/B_*})\operatorname{poly}(L,\log(2j)),\qquad
 B_*=2^{\min(j,\lceil\log_2 n\rceil)}.
\]
Thus sampling costs polynomial work at \(j=O(\log(2L))\) and, on squarefree inputs, at \(j\ge\log_2 n-O(\log(2L))\). A supplied radical extends the second construction to arbitrary moduli. At an intermediate replication count, one full difference yields a proper gcd with constant probability on every distinct semiprime. A uniformly selected hidden replication level gives a factor readout on every composite.

## The local distribution

At \(p^e\parallel n\) the constraint only inspects reductions modulo \(p\) since \(L\ge e\). At a given word pair the choice \(x=1\bmod p\) always works. One further choice works precisely when \(w_1=w_2\ne1\bmod p\). Higher digits have constant lift multiplicity. At fixed \(d\bmod p\), summing over \(w_1\) gives weight \(c_p=2-1/p\) at \(d=0\bmod p\) relative to weight one at each nonzero residue. Independence raises this marginal weight to the power \(j\). The local zero and nonzero probabilities are
\[
 \alpha_p=\frac{c_p^j}{p-1+c_p^j},\qquad
 \nu_p=\frac{p-1}{p-1+c_p^j}.
\]
The nonzero residue is uniform conditional on being nonzero. Distinct primes are independent. All higher digits are uniform given the reductions, including at zero reductions. Known factors therefore give an exact sampler. Evaluate \(t_p=c_p^{-j}\) by clipped binary powering and use \(\nu_p=(p-1)t_p/(1+(p-1)t_p)\). The powering error is at most \(O(j)\) times the rounding unit and the derivative of the fraction is at most \(p-1\). Hence \(s+O(L+\log(2j))\) working bits suffice for \(s\) absolute output bits. Comparing successively refined enclosures to an independent uniform binary tape gives the exact coin in polynomial expected work.

For comparison, consider \(j\) pairs \((v_i,v_i+d)\) in **one** shared-\(x\) record on an affine coset. At \(d=0\bmod p\) the single graph bonus requires all \(v_i\) to have the same value outside \(\{1\}\). Its relative weight after averaging uniform \(v_i\) is \(1+(p-1)/p^j\). This is the distinction between this affine-coset observation and the independent triples above. [Full affine-coset sampler](coupled-modular-projections-on-affine-subgroups.md)

## Sampling at smaller replication counts

Put \(B=2^j\). If \(B>\sqrt n\), the first work bound follows by full factorization through a factorial-block search up to \(\lfloor\sqrt n\rfloor\) and a primality test on the remainder. Compare exponents before forming \(B\) if its expansion is long. Otherwise find all primes of \(n\) up to \(B\) by the same search through \(B\), sample their reductions by the local rule, and remove their whole powers. These searches cost \(O(\sqrt B\operatorname{poly}(L))\) in the latter case. [All small primes by factorial-block search](sampling-product-congruences-by-prime-size.md#revealing-prime-divisors-only-on-selected-ranges)

For the remaining modulus \(N>1\), draw a uniform \(U\bmod N\), compute \(P_B(U)=\prod_{i=1}^B(U-i)\bmod N\), and factor \(\gcd(P_B(U),N)\). The shifted modular product uses blocks and multipoint evaluation in \(O(\sqrt B\operatorname{poly}(L))\) bit work. A prime \(p\mid N\) appears with probability \(B/p\), independently over primes. To factor the gcd, test the current remainder for primality and find its least prime divisor by factorial-block searches with doubled bounds. Remove the entire power present in the gcd. The charge for discovering base \(p\) is at most \(O(\sqrt p\operatorname{poly}(L))\). Its presence to any positive exponent suffices. The expected sum of these charges, apart from bit factors, is at most \(\sum_{p\mid N} B/\sqrt p\le L\sqrt B\). [Shifted product and factor search on its gcd](full-projected-words-at-square-root-replication.md#charging-the-arithmetic-to-a-public-coin)

The desired reduction at \(p\) is a mixture of uniform and a point mass at zero, with point-mass probability
\[
 a_p=\frac{c_p^j-1}{p+c_p^j-1}=\frac{1-t_p}{1+(p-1)t_p}\le B/p.
\]
Independently retain each appearing prime with probability \(p a_p/B\) and assign residue zero there. The additional scale \(p/B\le n\) costs at most \(O(L)\) guard bits. Combine all assigned residues and the sampled small-base residues by CRT modulo the product \(h\) of their distinct primes. Add \(h\) times a uniform residue modulo \(n/h\). This fills the unassigned components and every higher digit, including at partially captured prime powers.

## Sampling at larger replication counts

Suppose \(n\) is squarefree. Put \(j_0=\lceil\log_2 n\rceil\). Preassign \(L\) independent uniform real tapes \(U_1,\ldots,U_L\) to the prime bases in increasing order, leaving excess tapes unused. The intended outcome at the \(i\)-th prime \(p\) is a uniform nonzero residue when \(U_i<\nu_p\), and zero otherwise. Use fresh coins for the nonzero residues. Enumerate the primes of \(n\) through \(Y_0=2j_0\) by trial division, sampling each as intended. At every subsequent level \(Y=2^hY_0\), all bases through \(Y\) have been removed. If the remainder is one, finish. **If the remainder is prime**, process it as the next base and finish.

For a composite remainder \(m\), each unseen prime \(\ell\) lies in \((Y,m/Y]\), since its cofactor has a prime exceeding \(Y\). Also
\[
 c_\ell^j\ge B_*\left(1-\frac1{2\ell}\right)^{j_0}\ge B_*/2,
 \qquad \nu_\ell\le \frac{2n}{B_*Y}.
\]
The first inequality uses the power \(\min(j,j_0)\), and Bernoulli's inequality applies since \(\ell>2j_0\). If every one of the \(L\) tapes exceeds \(\tau_Y=\min(1,2n/(B_*Y))\), impose \(d=0\bmod m\) and finish. Squarefreeness makes this exactly the outcome of every intended unseen local test. Otherwise search the remainder for all primes through \(2Y\) by factorial blocks and process them in increasing order on their assigned tapes. Advance to \(2Y\). Combine the resulting congruences by CRT. The gate conservatively checks even tapes assigned to earlier primes.

An opened search at a fixed level \(Y\) requires \(\min_{i\le L}U_i\le\tau_Y\), whether or not that level was reached. Its unconditional probability is at most \(\min(1,2Ln/(B_*Y))\). Each search costs \(O(\sqrt Y\operatorname{poly}(L))\). Summing over dyadic levels below and above \(2Ln/B_*\) gives the asserted bound. There are \(O(L)\) fixed rational thresholds. For precision, charge all the corresponding tape comparisons without conditioning on reach. Likewise, at each actual prime, charge the comparison of its fixed \(\nu_p\) to the tape at its predetermined index without conditioning on discovery. Their ordinary uniform-tape bounds cover every comparison made despite reuse at multiple gates.

Given \(r=\operatorname{rad}(n)\), sample on \(r\) and add \(r\) times a uniform residue modulo \(n/r\). This gives the full law at the squarefree search cost for \(r\) plus polynomial bit work. Without squarefreeness or a supplied radical, assigning zero modulo a whole cold remainder would fix higher digits that must remain random.

There is a further bound on the promise \(n=pq\), \(p<q\le C p\) for fixed \(C\ge1\). For sufficiently large \(n\), both primes exceed \(2j_0\) and are at most \(\sqrt{Cn}\). Return zero if both assigned tapes exceed \(\min(1,2\lceil\sqrt{Cn}\rceil/B_*)\), using a fixed integer upper bound for \(C\). Otherwise factor \(n\) and test those same tapes at the two primes. The expected bit work is \((1+n^{3/4}/B_*)\operatorname{poly}_C(L,\log(2j))\), using the deterministic \(n^{1/4}\) factorization bound. Bounded exceptional inputs can be factored outright.

## The intermediate-power readout

For \(n=pq\) with distinct primes \(p<q\), use the public \(j=\lceil\log_2\sqrt n\rceil\). Since \(j\ge\log_2 p\), Bernoulli's inequality gives
\[
 c_p^j\ge p(1-1/(2p))^{\log_2 p}\ge p(1-\log_2(p)/(2p))\ge p/2 .
\]
Thus \(\alpha_p\ge1/3\). Also \(c_q^j\le2^j\le2q\), so \(\nu_q\ge1/6\). By independence, \(\gcd(d,n)\) is proper with probability at least \(1/18\).

On any composite \(n\), choose \(j\) uniformly from \(1,\ldots,L\) **before** drawing \(d\sim\mu_{n,j}\) at that level. The level may then be discarded. For two or more distinct bases take \(p\) least and choose any other \(q\). At the menu entry \(j=\lceil\log_2 p\rceil\), the same inequalities give \(p\mid d\), \(q\nmid d\) with probability at least \(1/18\). For \(n=p^a\), \(a\ge2\), that entry gives \(p\mid d\) with probability at least \(1/3\), and conditional probability \(1-p^{1-a}\ge1/2\) of a nonzero higher part. Thus every composite gives a verified proper gcd with probability at least \(1/(18L)\) in the hidden-level experiment. For the repeated semiprime \(p^2\), the same entry equals \(\lceil\log_2\sqrt n\rceil\), so the fixed-level statement extends to all semiprimes.

Fresh independent hidden-level observations at each recursive input, primality testing and splitting give complete factorization in an expected polynomial number of observations and auxiliary bit operations. Known factors give every fixed-level law and the hidden-level mixture by the local construction. The warm and cold samplers above cover their stated replication ranges. The intermediate-power result is a receiver for supplied differences.

The independent-replica question, fixed semiprime level and hidden menu arose in discussion with ROOT.
