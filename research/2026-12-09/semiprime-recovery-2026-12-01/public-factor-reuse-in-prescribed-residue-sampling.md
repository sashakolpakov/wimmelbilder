# Public factor reuse in prescribed-residue sampling

This applies the completed prescribed-progression sampler. Supplied factors can be forced into both offsets at polynomial expected cost in the written data, preserving an existing private-root law. The actual adaptive law nevertheless makes repeated new largest primes rare. Distinct largest primes force the returned offset squareclasses to be independent. No new sampler or useful-relation lower bound is claimed.

## 1. Inputs and provenance

Fix a composite integer \(N\ge4\), a unit \(\rho\bmod N\), and positive odd integers \(A_+,A_-\), with complete prime factorizations supplied, satisfying
\[
 (A_+,A_-)=(A_+A_-,N)=1.
\]
The value one is allowed. Set
\[
 s=NA_+A_-,\qquad
 r\equiv\rho\pmod N,\quad r\equiv N\pmod{A_+},\quad
 r\equiv-N\pmod{A_-},\quad 0\le r<s.                 \tag{1}
\]
Choose a public integer \(Y\ge s^{20}\) divisible by \(s\); \(Y=s^{20}\) is the default. Define
\[
 \mathcal P=\{D:3Y\le D<6Y,\ D\equiv r\pmod s\},\quad
 M=|\mathcal P|=3Y/s,\quad L=\sqrt{7Ys}.             \tag{2}
\]
Let \(E\subseteq\mathcal P\) require a prime above \(L\) in each positive offset \(D-N,D+N\).

The following completed inputs were read in their entirety:

* `/Users/sasha/rumor/semiprime-recovery-2026-12-01/two-factored-offsets-in-a-prescribed-residue-class.md`: 9,667 bytes; SHA256 `baf55c3e6514431916c390b14c886ad7ff4402bf9f9b028420b465ac3c39c97c`.
* `/Users/sasha/rumor/semiprime-recovery-2026-12-01/uniform-moduli-with-two-factored-angular-offsets.md`: 7,578 bytes; SHA256 `f3798af25b07aec3488947827a57b61c84a4e7680127b90877ed315b4e7c40f9`.

Their exact cofactor sampler, factored-integer sampling import, and finite explicit prime estimates are retained, without a new primary-proof claim. ROOT and `shared_coefficient_joint_yield` checked the application and conditional count; the latter supplied the distinct-largest-prime lemma below and checked the cost qualification. The odd-word comparison is the old retained-root parity reader, also communicated by ROOT. These contributions are disclosed.

## 2. Exact law and finite acceptance

Every \(D\in\mathcal P\) is a unit modulo \(N\). The required source gcds are exactly
\[
 g_+=(r-N,s)=A_+,\qquad g_-=(r+N,s)=A_-.             \tag{3}
\]
For example, \((r-N,N)=1\), its gcd with \(A_+\) is all of \(A_+\), and modulo \(A_-\) it is \(-2N\), a unit. The other sign is identical. Thus no new unprovided gcd factorization is needed.

For either sign, each prime \(L<\ell\le Y/s\) selects \(M/\ell\) progression points with absolute error at most one. Such primes are coprime to \(s\); uniqueness in an offset below \(7Y\) permits adding their counts. Put
\(a=\tfrac12\log(7Ys)\), \(b=\log(Y/s)\).
The frozen source's explicit prime estimates give the marginal lower bound
\[
 F(a,b)=\log(b/a)-\frac1{2a^2}-\frac1{2b^2}
                   -\frac{1.25506}{3b}.              \tag{4}
\]
There is no nonunit deletion. At fixed \(s\), every term increases with \(\log Y\); in particular the derivative of \(\log(b/a)\) is \((\log7+2\log s)/(2ab)>0\). At \(Y=s^{20}\), (4) is precisely the source's finite expression with \(s\) replacing \(N\). Since \(s\ge4\), its established value exceeds \(0.5096\). Therefore, pointwise in all public inputs,
\[
                       |E|/M>d_0,\qquad d_0=0.019.   \tag{5}
\]

The unchanged sampler writes \(D\mp N=g_\pm c_\pm\ell_\pm\), with \(c_\pm\le B=\lfloor\sqrt{7Y/s}\rfloor\), and sets \(F=1+\lfloor\log_2B\rfloor\). Its factored dyadic-cofactor proposal has submass \(\nu(c)=1/(F2^{\lfloor\log_2c\rfloor})\). After the source's coprimality gates, the two congruences are
\[
 (s/g_\pm)t\equiv-(r\mp N)/g_\pm\pmod{c_\pm}.
\]
It selects uniformly among the \(B_0\) compatible interval solutions, checks the prime quotients, and applies the source's final coin
\[
 \frac{B_0}{\nu(c_+)\nu(c_-)}\frac{s}{13YF^2}.
\]
The source proves this is at most one. Each eligible \(D\) has a unique inverse cofactor pair and exact accepted submass \(s/(13YF^2)\). Thus the output is uniform on this particular \(E\), with both complete factorizations, and proposal success exceeds \(3d_0/(13F^2)\). All failed proposals are included in the polynomial expected bit cost; no numerical-modulus scan occurs.

Changing \(A_\pm,Y,r\) changes \(E\) and its law. This does not condition the older \(s=N\) or Fourier-weighted source for free.

## 3. Retained roots and written cost

Suppose a private unit \(Z\) has released square \(\rho=Z^2\bmod N\). Initially require that all additional public data have conditional law, given \(\rho,Z\), depending only on \(\rho\). Select later supplied factors, heights, and other controls from public history and fresh public randomness, without inspecting \(Z\) beyond its released square. Fresh sampler randomness makes every transition kernel depend only on that history. Induction shows that the complete public transcript, including failures and factor lists, leaves the original law of \(Z\) given \(\rho\) unchanged. This also applies to an original vector of roots and its released square vector. It neither manufactures an independent root per offset nor covers controls selected using hidden roots.

Let \(W_j\) bound the actual written input size of call \(j\), including supplied factorizations, \(\log(2N)\), and \(\log(2Y_j)\). A uniform fixed polynomial \(P\) bounds conditional expected work by \(P(W_j)\). The adaptive invoice is
\[
              \mathbb E\sum_{j\ {\rm called}}P(W_j),  \tag{6}
\]
plus explicitly paid control and downstream work. For \(Q_N=(\log N)^{1/4}(\log\log(3N))^{3/4}\), at most \(\exp(cQ_N)\) calls, a cap \(W_j\le\exp(cQ_N)\), and control work at most \(\exp(cQ_N)\) imply total expected \(\exp(O(Q_N))\) work, including polynomial processing of the full factor lists. The cap concerns written size, not just record count; absent that cap use (6). A first-moment bound on input length alone need not pay a higher polynomial moment.

For example, forcing an old distinguished prime \(q\) into a new \(A_+A_-\) gives \(s_{\rm new}\ge Nq\), \(Y_{\rm new}\ge(Nq)^{20}\), and new witnesses above \(\sqrt7(Nq)^{21/2}\). Long chains are not declared cheap merely from a concise control rule. Also the older averaged divisor-moment invoice for extra spatial refreshes does not automatically transfer to arbitrary supplied \(A_\pm\); those operations need separate accounting.

## 4. Deterministic largest-prime criterion

Each returned offset \(m=D\mp N\) has a distinguished prime \(q>L>\sqrt m\). It has valuation one and is the unique largest prime factor of \(m\). The two witnesses of one record are distinct, since its offsets are units modulo \(N\) and their gcd divides two.

Take a finite collection of these offsets, possibly from different heights and adaptively chosen progressions. If their distinguished primes are all distinct, their rational squareclasses are linearly independent. Indeed, if the witness \(q_v\) of \(m_v\) divides another offset \(m_w\) with different witness \(q_w\), then
\[
                       q_v\le m_w/q_w<q_w.           \tag{7}
\]
In a proposed nonempty square product choose the included offset with largest distinguished prime. By (7) that prime divides no other included offset, so its total valuation remains one. This contradicts squareness.

Forcing an old witness \(q\) into a new \(A_\pm\) makes it a factor of the new offset, but the new witness exceeds \(s_{\rm new}\ge q\). The forced edge cannot itself repeat a distinguished prime. Repetition is necessary, though not sufficient, for a square relation among the returned offsets.

## 5. Conditional collision probability

Fix public history before a new call and an old distinguished prime \(q\). If \(q\le L_{\rm new}\), it cannot be a new witness. Otherwise \(q>L_{\rm new}>s_{\rm new}\), so it is coprime to the new progression modulus. Before conditioning on \(E_{\rm new}\), each of \(q\mid D-N\) and \(q\mid D+N\) selects at most \(M_{\rm new}/q+1\) points. Uniformity on the eligible set and (5) give
\[
 \Pr(q\text{ is a new witness}\mid\text{history})
 \le \frac{2}{d_0}\left(\frac1q+\frac1{M_{\rm new}}\right). \tag{8}
\]
This bounds a repeated new witness, not the intentional presence of an old prime in a forced cofactor.

In every call, \(q>\Lambda_N:=\sqrt{7N^{21}}\) and \(M\ge3N^{19}\). For at most \(u\) calls, including a public-history stopping rule bounded by \(u\), union over the \(2(j-1)\) old witnesses before call \(j\). Duplicate terms only enlarge the bound. Consequently
\[
 \Pr(\text{some distinguished prime repeats})
 \le \min\!\left\{1,\frac{2u(u-1)}{d_0}
    \left(\Lambda_N^{-1}+(3N^{19})^{-1}\right)\right\}. \tag{9}
\]
This uses conditional counting, not independent records or uniformity over an aggregate interval. On its complementary event the complete square kernel of the at most \(2u\) individual offsets is zero by Section 4. For \(u=\exp(O(Q_N))\), the displayed upper bound is \(N^{-21/2+o(1)}\). It concerns these returned offsets under this bounded policy, not a general factoring algorithm. A policy with only an unbounded expected call count needs a separate truncation argument before using a hard-cap bound.

## 6. What the retained root would read

Suppose \(N=pq\) with distinct odd primes, \(Z\) is initially uniform among unit roots of its released \(\rho\), and that initial \(\rho\) remains fixed through all calls. Every offset is congruent to \(\rho\), so it has saved root \(Z\). If a public rule selects a square product of an odd number \(k\) of offsets, write its positive integer root as \(Y_0\) and put \(X_0=Z^k\bmod N\). Then \(Y_0^2=X_0^2=\rho^k\bmod N\). Given the whole public bank, the four roots \(Z\) retain equal conditional probabilities. Because \(k\) is odd, their \(X_0\) values traverse the four roots of \(\rho^k\). The standard gcd comparison therefore succeeds with conditional probability exactly \(1/2\). Its joint success probability is exactly half the probability of that publicly selected odd-square admission event. No independent-sign assumption is introduced. Even words do not get this inference merely by the same calculation.

This old reader identifies the missing useful rate; (9) already bounds its odd-admission event, together with every other nonempty square relation among the literal offsets. It does not bound factors found by input validation, internal source diagnostics, or unrelated routines. Adding separately calibrated prime/cofactor rows, normalized ratios with new denominator columns, or changing the output law is outside the relation claim. No new source implementation, factoring instance, experiment, build, Git operation, or historically stopped material was used.
