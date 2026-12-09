# Salié coins for same-word Menon rational marks

Let \(n>1\) be odd and squarefree, \(L=1+\lceil\log_2n\rceil\), and suppose the numerical value \(\tau(n)=2^h\) is supplied. No prime factors are supplied. The stationary Menon residue has law
\[
 \mu_n(r)=\frac{\gcd(r,n)}{\varphi(n)\tau(n)}
                {\bf1}_{\gcd(r-1,n)=1},\qquad r\bmod n.
 \tag{1}
\]
Define the actual rational transform and character
\[
 f(r)=r/(r-1)\pmod n,\qquad J(r)=\left(\frac{1-r}{n}\right).
 \tag{2}
\]
The denominator and Jacobi-symbol numerator are units on (1). Supply \(m\ge1\) cyclic integer intervals and affine marks, each applied either to \(r\) or to \(f(r)\), and let \(H(r)\in\{0,1\}\) be the product of their indicators. Affine multipliers and offsets are binary integers; they need not be units. There is an exact sampler of one bit \(B\) satisfying
\[
              \Pr(B=1)=\frac{1+\mathbb E_{\mu_n}[J(r)H(r)]}{2}
 \tag{3}
\]
in expected work
\[
                 (16L)^m\operatorname{poly}(m,L,\text{written bits}).
 \tag{4}
\]
The sampler may jointly return the actual flag \(Z={\bf1}_{r=0}\). It may instead return (3) for the law conditioned on \(r\ne0\), with at most four expected repetitions. For fixed \(m\), (4) is polynomial. A list of \(O(Q/\log L)\) marks has cost \(\exp(O(Q))\), where \(Q=(\log n)^{1/4}(\log\log n)^{3/4}\), with harmless small-input conventions.

This is one positive coin for a signed statistic involving one and the same residue and its rational transform. It is not a sampler of the pair \((r,f(r))\), their interval labels, or their labels together with \(J(r)\). The full residue is not returned. The squarefree promise and supplied divisor count are part of the input contract. The [Menon calibration](menons-normalizer-for-a-critical-unit-action.md) proves (1); the separate [stationary interval source](stationary-menon-intervals-from-a-reciprocal-divisor-count-coin.md) prices ordinary interval observations from a reciprocal-count coin, without this squarefree restriction.

## 1. An exact latent support that need not be exposed

At a prime \(p\mid n\), the local law is
\[
 \Pr(r_p=0)=\frac{p}{2(p-1)},\qquad
 \Pr(r_p=x)=\frac1{2(p-1)}\quad(x\ne0,1).
 \tag{5}
\]
It has this exact mixture: with probability \(\eta_p=1/(p-1)\) force \(r_p=0\); otherwise toss a fair activity bit, setting \(r_p=0\) on inactivity and drawing uniformly from \(\mathbb F_p\setminus\{0,1\}\) on activity. Local mixtures are independent.

The exceptional flags are acquired in polynomial expected work. Draw uniform \(U\bmod n\), factor \(\gcd(U(U-1),n)\) by ordinary trial division, and at each candidate prime retain the flag with probability \(p/[2(p-1)]\). Candidate incidences are independent and equal to \(2/p\). The expected trial work is polynomial, since it is at most
\(\operatorname{poly}(L)(1+\sum_{p\mid n}p\,{\bf1}_{p\mid U(U-1)})\)
and the expected sum is \(2h\). A named unretained candidate gets a fair activity bit; a retained flag is inactive.

All unnamed primes now have fair independent activity. If there are \(s\) unnamed primes, draw their active count from \(\operatorname{Binomial}(s,1/2)\), using \(s\le L\) fair bits. Thereafter, when a new prime is named, assign activity by the exact hypergeometric rule: if \(a\) of the \(s\) unnamed primes must be active, the newly named prime is active with probability \(a/s\). Update the two counts. This is an exact uniform subset of the specified size, with no prime labels supplied in advance. Complete bounded-prime searches, including all discovered inactive primes, are charged below. Knowing that every remaining prime is active does not provide their factors for free.

The total active count determines \(Z\) immediately. If no active primes remain unnamed, all physical values can already be sampled: use the named active primes, put zero on their unfactored complement, and apply CRT. Conditional on a fixed latent support, these are precisely the physical laws in (5). Otherwise at least one active prime remains to be discovered. No physical residue at an unnamed active prime is silently sampled or supplied.

## 2. The explicit signed local transform

For an odd prime \(q\), write \(e_q(x)=\exp(2\pi i x/q)\) and let \(\chi_q\) be its quadratic character. Put
\[
 S_q(A,B)=\sum_{t\in\mathbb F_q^\times}
                  \chi_q(t)e_q(At+B/t).
 \tag{6}
\]
For \(B\ne0\), the chosen complex value is
\[
 S_q(A,B)=\chi_q(B)\tau_q\sum_{v^2=4AB}e_q(v),\qquad
 \tau_q=\begin{cases}\sqrt q,&q\equiv1\pmod4,\\
                     i\sqrt q,&q\equiv3\pmod4.\end{cases}
 \tag{7}
\]
For \(B=0,A\ne0\), it is \(\chi_q(A)\tau_q\); for \(A=B=0\), it is zero. Thus its magnitude is at most \(2\sqrt q\), including the zero-frequency cases. Formula (7) has polynomial expected bit cost once \(q\) is known: Legendre symbols, a quadratic root when one exists, and the indicated elementary complex values suffice. A random quadratic nonresidue is found in two expected trials when sampling uniformly among nonzero residues; the usual successive-square root algorithm then has polynomial work. No factorization of \(q-1\) is required.

For completeness, (7) follows directly by Fourier transformation in \(A\). The transform of its right side at a nonzero \(t\) is
\(\chi_q(B)\tau_q\sum_v e_q(v-tv^2/(4B))
=q\chi_q(t)e_q(B/t)\),
using the ordinary quadratic Gaussian and \(\tau_q^2=\chi_q(-1)q\). At \(t=0\) it vanishes. These are exactly the transforms of (6). This is the classical Salié evaluation. [Williams, Note on Salié's sum, 1971](https://people.math.carleton.ca/~williams/papers/pdf/044.pdf) · [Kowalski, Theorem 2.19](https://people.math.ethz.ch/~kowalski/exponential-sums-elementary.pdf#page=28)

At an active \(q\), \(r_q\) is uniform on \(\mathbb F_q\setminus\{0,1\}\). With \(t=r_q-1\), its signed joint characteristic coefficient is
\[
 T_q(A,B)=\mathbb E\!\left[\chi_q(1-r_q)e_q(Ar_q+Bf(r_q))\right]
 =\frac{\chi_q(-1)e_q(A+B)S_q(A,B)-1}{q-2}.
 \tag{8}
\]
The subtracted one is exactly the forbidden \(t=-1\) term. In particular \(T_q(0,0)=-1/(q-2)\), not one. Uniformly in both coefficients,
\[
                         |T_q(A,B)|\le6/\sqrt q.
 \tag{9}
\]
Thus a frequency that vanishes at the selected prime does not create an uncontrolled term. Without the character in (8), the same calculation gives an untwisted Kloosterman coefficient; (7) would not evaluate it.

## 3. One Fourier ticket for a growing product of marks

Use the exact discrete Fourier expansion of each interval indicator on \(\mathbb Z/n\mathbb Z\). Its normalized coefficients obey
\[
 |\widehat{{\bf1}_I}(k)|\le
 \min\!\left(1,\frac1{2\min(k,n-k)}\right)\quad(0<k<n),
 \qquad |\widehat{{\bf1}_I}(0)|\le1.
 \tag{10}
\]
A zero ticket of probability one half, followed otherwise by a uniform dyadic magnitude block, a uniform magnitude and a fair sign, gives an explicit proposal with coefficient/probability ratio at most \(16L\). Out-of-range tickets contribute zero. Exact geometric-sum formulas evaluate the coefficient in polynomial bit work, with continuous limits handled at zero. There is no truncation of the finite Fourier expansion.

Sample these tickets independently for the \(m\) marks. Their affine offsets give known phases; all frequencies on \(r\) add to one coefficient and all frequencies on \(f(r)\) add to another. This remains true when a written multiplier is a nonunit or collapses to zero at a prime. Let
\[
                              \Lambda=(16L)^m.
 \tag{11}
\]
The product coefficient divided by its ticket probability has magnitude at most \(\Lambda\). No Cartesian frequency list is enumerated.

Suppose the entire active support is now named, and choose one active prime \(q\). Sample the physical residues at all other active primes, independently and uniformly in their allowed strata; the inactive complement is zero. CRT factors each sampled phase into a known contribution from these other coordinates and one phase at \(q\). Multiply their character signs and phases by (8), by the Fourier-ticket weight, and take the real part. The resulting real score \(W\) satisfies
\[
 \mathbb E W=\mathbb E[J(r)H(r)\mid\text{latent support}],
                       |W|\le6\Lambda/\sqrt q.
 \tag{12}
\]
It costs polynomial expected work in the written parameters and requested absolute bits. The chosen prime is selected from the support and search history, before drawing the other physical coordinates and Fourier tickets. Thus (12) retains the actual same-word rational relation. It does not identify an artificial scale or synchronize unrelated marginal samples.

## 4. Deferred discovery and a positive completion coin

Set \(X_0=(64\Lambda)^2\). First perform a complete bounded-prime search through \(\min(X_0,n)\), assigning all newly named activities as in Section 1. The factorial-block search, with block scans and restarts to extract every factor in range, costs
\(\sqrt{\min(X_0,n)}\operatorname{poly}(L,\log\Lambda)\).
If \(X_0\ge n\), this names all factors and already proves (4). Otherwise it costs \(\Lambda\operatorname{poly}(m,L)\). [Complete bounded-prime discovery](sampling-product-congruences-by-prime-size.md)

If all active primes have become named, sample the physical residue and the coin directly. Otherwise an active prime exceeds the current complete cutoff \(X\). For every completion of the hidden support, (12), applied to any such prime, bounds the target coin probability \(P\) by
\[
                         |P-1/2|\le3\Lambda/\sqrt X.
 \tag{13}
\]
Define \(g_X=8\Lambda/\sqrt X\), and use a single uniform tape. Outside the symmetric strip \([1/2-g_X,1/2+g_X]\), the coin is decided. If the tape remains inside, extend the complete search to \(\min(4X,n)\), assigning every newly named prime. Continue on the smaller nested strip while some active prime remains unnamed.

If the last unnamed active prime is discovered at this extension, choose one newly named active \(q>X\). All other active primes are now named. Use (12) with this \(q\), at the **previous** cutoff \(X\). Conditional on reaching that old strip, return a coin of probability
\[
                             \frac12+\frac{W}{4g_X}.
 \tag{14}
\]
It is a valid probability, since \(|W|\le6\Lambda/\sqrt q<2g_X\). Its mean is exactly \((P-(1/2-g_X))/(2g_X)\), the required conditional coin inside the old strip. This is a direct positive score completion; no rare-event rejection or linear Bernoulli factory is hidden in (14).

Before terminal disclosure, strip decisions depend only on the uniform tape and a bound valid for every remaining support assignment. Consequently the deferred hypergeometric prior remains valid. Full support disclosure is allowed only when every active prime is actually named. Merely knowing a composite product or that all remaining primes must be active is not sufficient.

The extension to \(4X\) costs \(O(\sqrt X\operatorname{poly}(L))\) and is reached with probability at most \(2g_X=16\Lambda/\sqrt X\). Each of the \(O(L)\) levels therefore costs \(\Lambda\operatorname{poly}(m,L)\) in expectation. The terminal score has polynomial expected work. Initial ticket factoring and all named inactive primes were already charged. This proves (4).

All tape comparisons, Fourier coefficients, roots, elementary phases and (14) use certified successively refined enclosures. Search cutoffs, affine data and \(\log\Lambda=O(m\log L)\) have polynomial bit length. Coin comparisons against fresh tapes have geometric precision tails. The finite dyadic ticket probabilities have polynomial logarithmic height, and (12) bounds the fully normalized score before its final division. These facts give polynomial work per requested precision and the claimed exact expected-bit invoice; exponentially small numerical probabilities are not inverted without their displayed guard.

The support count returns \(Z\) before any unresolved physical draw. By (5),
\[
 A_n:=\Pr(Z=1)=\prod_{p\mid n}\frac{p}{2(p-1)}\le\frac34.
 \tag{15}
\]
Rejecting the joint output on \(Z=1\) therefore implements the nonzero restriction at constant expected cost. No conditioning on a returned interval pattern, no continuation with further marks of the same hidden residue, and no relative normalizer for such an event is acquired. In particular two coherent coins of form (3) on the same word would introduce \(J(r)^2=1\), restoring an untwisted term not supplied by this proof.

## 5. The known baseline and adaptive-oracle elimination

The full local signed characteristic coefficient under (5), before conditioning on activity, is
\[
 \Phi_p(A,B)=\frac12+
               \frac{e_p(A+B)S_p(-A,-B)}{2(p-1)}.
 \tag{16}
\]
Its magnitude is at most one, and its distance from \(1/2\) is at most \(\sqrt p/(p-1)\). CRT and telescoping therefore bound the global coefficient's distance from \(1/\tau(n)\) by the sum of these local bounds. Applying the same interval Fourier envelopes gives, uniformly in every written affine coefficient and endpoint,
\[
 \left|\mathbb E[J(r)H(r)]-\frac{H(0)}{\tau(n)}\right|
 \le\varepsilon_n,\qquad
 \varepsilon_n=2\Lambda\sum_{p\mid n}p^{-1/2}.
 \tag{17}
\]
Thus the unconditioned coin has the explicitly known baseline mean
\((1+H(0)/\tau(n))/2\). Also
\[
 |A_n-1/\tau(n)|\le\sum_{p\mid n}\frac1{2(p-1)}.
 \tag{18}
\]
A known baseline for the joint zero flag and coin draws \(Z_0\) with mean \(1/\tau(n)\), uses coin mean \((1+H(0))/2\) on \(Z_0=1\), and a fair bit on \(Z_0=0\). Equations (17)--(18) put its total variation distance from the acquired joint output at \(O(\varepsilon_n)\). For the nonzero-conditioned coin, the fair bit is again within \(O(\varepsilon_n)\), since \(1-A_n\ge1/4\).

These estimates hold uniformly after any previous history chooses a new list of marks. For independent fresh-record calls, sequential coupling bounds the distance between an adaptive transcript and the transcript using the known baselines by \(O(\sum_t\varepsilon_{n,t})\). Conditioning both transcripts on the same event, of probability at least \(\pi\) under both laws, multiplies the bound by at most \(2/\pi\). This does not authorize new conditional draws from the latent residue.

On balanced squarefree semiprimes, when the number of calls, all their \(\Lambda\)'s and \(1/\pi\) are \(\exp(O(Q))\), the resulting distance is \(n^{-1/4+o(1)}\). Any constant-success factor algorithm using just this additional oracle can replace it by the known baselines with vanishing loss of success. Its other arithmetic remains unrestricted. This is an oracle-elimination statement, not a lower bound for factoring.

For example, on \(n=pq\),
\[
 \mathbb E J=\frac14,\qquad
 \mathbb E[J;1<\gcd(r,n)<n]=-
                    \frac{p+q}{4(p-1)(q-1)},\qquad
 \mathbb E[J\mid r\ne0]=-
                    \frac{p+q-1}{4(p-1)(q-1)-pq}.
 \tag{19}
\]
Removing the known zero branch consequently does not make this broad signed statistic a constant factor signal. Fine scalar estimation, a normalized marked law, and the full rational-pair law remain separate operations. The construction and the baseline audit were developed in joint discussion and use no arithmetic experiment.
