# Nonlinear batch corrections for unit and residue tickets

An exact coupling compares two accumulating sets of prime divisors on an unfactored modulus. In one set a prime has appeared when a Haar unit first equals one there. In the other it has appeared when a uniform residue first equals zero there. A single factor-free computation returns their signed differences under nonlinear tests at **every integer date**, even when a change in the test depends on further primes whose two clocks agree. The expected bit cost is polynomial in the input lengths. On a semiprime the time-weighted correction for a single hidden prime has mean twice that prime minus two. Its relative variance still reflects a rare prime incidence.

## Generating the shared background through its last relevant date

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). In the fast experiment take independent Haar units \(U_j\bmod n\) and set
\[
 F_t=\{p\mid n: U_j=1\bmod p\text{ for some }1\le j\le t\}.
\]
The slow experiment takes independent uniform residues \(v_j\bmod n\) and sets \(S_t=\{p\mid n: p\mid v_j\text{ for some }j\le t\}\). Both sets start empty. Only distinct prime bases are recorded, including for nonsquarefree \(n\). CRT makes the prime processes independent within each experiment. The fast and slow first-hit probabilities per trial at \(p\) are \(f_p=1/(p-1)\) and \(s_p=1/p\).

Couple the experiments by retaining each fast hit independently with probability \(s_p/f_p=(p-1)/p\) to make a slow hit. Write \(\operatorname{Geom}(a)\) for the geometric law on positive integers. The fast first hit \(T_p\sim\operatorname{Geom}(f_p)\) has a discarded first hit with probability \(1/p\), independently of \(T_p\). In that case the slow first hit is \(T_p+G_p\) for an independent \(G_p\sim\operatorname{Geom}(s_p)\). Otherwise the two first-hit times agree. This gives the two correct first-hit processes jointly for all dates. A previous coupling used such marked intervals for additive corrections to elliptic address flags. Here the rate \(1/p\) also pays for the histories of the other primes up to every date when those histories can affect a nonlinear difference. [Earlier first-hit coupling and its local corrections](https://github.com/sashakolpakov/wimmelbilder/blob/3edb6f01f56a2246146abaa72e7a2b34b1d3cab2/research/2026-12-09-214424-103565Z-hourly-6e57f60d15b0/elliptic-root-flags-and-first-hits-of-uniform-residues.md)

Draw one uniform residue \(v\bmod n\). Mark the primes in \(\gcd(v,n)\) by trial division and remove their entire prime powers from a working copy of \(n\). These are independent \(1/p\) marks. For each marked prime draw \(T_p,G_p\) with the two geometric laws above. On unmarked primes the common first-hit time still has its **fast** law. Set
\[
 B=\max_{p\ {\rm marked}}(T_p+G_p),
 \qquad B=0\ \hbox{for no marks}.
\]
Then
\[
 \mathbb E B\le\sum_{p\mid n}\frac1p\,((p-1)+p)\le2\omega(n).        \tag{1}
\]
Direct geometric trials with denominators \(p-1,p\) cost at most the same expected total number of trials. Geometric counters can be incremented with amortized linear cost, or charged an additional polynomial factor in \(L\) using their exponential tails at scale \(p\).

On the unmarked cofactor simulate **only \(B\)** independent Haar units. For each one factor the gcd of the unit minus one and that cofactor, and record each newly seen prime and its date. The empty cofactor needs no simulation. Given the marked set, this simulation uses randomness independent of \(B\). A trial factorization scans at most the largest prime discovered, up to a constant, and requires at most \(O(L)\) successful divisions. For the initial marker the expected sum of these prime bases is at most \(\omega(n)\). For each subsequent unit on any remaining cofactor \(m\), it is at most \(\sum_{p\mid m}p/(p-1)\le3\omega(n)/2\). These bounds charge even a ticket equal to zero, or a unit equal to one, and allow arbitrary native powers. Unit rejection costs polynomial expected time because \(\prod_{p\mid m}(1-1/p)\ge1/(1+\omega(m))\). Conditioning on the marked set and \(B\) and then applying (1) bounds the entire expected work.

For \(0\le t\le B\) the recorded dates specify **both complete accumulated sets**, including primes whose first hits agree. For \(t\ge B\) the sets necessarily agree, including any primes which first appear later. Consequently any specified, polynomial-time evaluable set functional \(H\) has the exact signed path \(H(F_t)-H(S_t)\) in this coupling. There are at most \(2\omega(n)\) event dates. The list permits subsequent binary or adaptive time queries, and tests chosen after seeing the list have their pathwise values in the same coupling. The expected construction work and the work of evaluating a fixed test at each change are polynomial in \(L\) and its description, for tests polynomial also in the returned prime-list length. The representation supplies the signed differences at all later dates by equality. Absolute native sets after the last stored date can have further common arrivals. The ordinary, unconditioned product-of-residues sampler has separate forward and reverse cost bounds. [Absolute product and support sampler](https://github.com/sashakolpakov/wimmelbilder/blob/5fa57a3f7e86cf1747ce16fe55b5733c95e745be/research/2026-12-09-220043-256763Z-hourly-537c92cf61c2/two-sided-sampling-of-products-of-uniform-residues.md)

## Tests from a public tag panel

Given units \(g_1,\ldots,g_d\), form at any named set \(C\) the binary matrix \(M_C\) with columns \((1-(g_j/p))/2\) for \(p\in C\), where the symbols are Legendre symbols. Binary elimination evaluates \(2^{\dim\ker M_C}\), which has \(O(L)\) bits. It also determines whether \(C\) contains the support of any nonzero relation. Both nonlinear differences are therefore available for the full sequence. If the whole matrix has a one-dimensional kernel, its weighted test \(1+\prod_{p\in J}(1-1/p)\,{\bf1}_{J\subseteq C}\) is also computable on each named \(C\): if the restricted kernel is nontrivial, its unique vector supplies \(J\), otherwise the value is one. [Native mask relations and the one-row partition](https://github.com/sashakolpakov/wimmelbilder/blob/36e7fddf2ab120d4fd46e66047aadcada2cbc4d9/research/2026-12-12-111642-587086Z-hourly-50a46c768713/partition-readings-from-a-shared-quadratic-target-mask.md)

For a singleton \(J=\{p\}\), cumulative coverage is exactly the event that at least one parent in the batch hit the hidden support. For a larger \(J\), cumulative coverage permits its different primes to be hit on different draws. A single common-parent hit requires one draw to hit every prime of \(J\) simultaneously. The nonlinear correction just proved prices cumulative coverage for that larger support.

## What a singleton path measures

For one hidden prime use the unweighted test \({\bf1}_{p\in C}\) and write \(Y_t={\bf1}_{p\in F_t}-{\bf1}_{p\in S_t}\). If \(n\) is a product of two distinct odd primes, one supplied Jacobi-minus tag selects its positive prime by the zero-column test without knowing either factor. Then
\[
 \mathbb EY_t=(1-1/p)^t-(1-1/(p-1))^t .
\]
The entire path is zero unless \(p\) was marked, an event of probability \(1/p\). At \(t=p-1\) the difference of powers is at least
\[
 \frac1p\left(1-\frac1{p-1}\right)^{p-2}\ge\frac1{ep},
\]
by factoring the difference of the two powers. Thus the largest one-date probability is of order \(1/p\). On a marked path \(Y_t=1\) precisely for \(T_p\le t<T_p+G_p\). In particular
\[
 \mathbb E\sum_{t\ge0}Y_t=1,\qquad
 \operatorname{Var}\!\left(\sum_{t\ge0}Y_t\right)=2p-2,\qquad
 \mathbb E\sum_{t\ge0}tY_t=2(p-1).                                  \tag{2}
\]
The interval length conditional on the mark is \(G_p\) with mean \(p\) and second moment \(2p^2-p\). Its weighted sum is \(G_p T_p+G_p(G_p-1)/2\). Independence and \(\mathbb ET_p=p-1\) give the last expression in (2). Both sums use only the two endpoints of a nonempty interval. A scalar supplying the final expectation to absolute error \(1/2\) identifies \(p\) by rounding after division by two and addition of one. The unconditional mean area, by contrast, is the known number one.

More generally any square-integrable statistic \(W\) of the singleton correction, allowed to inspect the prime label upon its mark but vanishing whenever that prime is unmarked, satisfies
\[
 \frac{\operatorname{Var}W}{(\mathbb EW)^2}\ge p-1
 \qquad(\mathbb EW\ne0).
\]
This is Cauchy–Schwarz on its support. For the factor-bearing time-weighted sum, replacing the value on the mark by its conditional mean \(2p(p-1)\) attains this lower bound exactly. The same mark has already named the prime with probability \(1/p\). On balanced semiprimes even a statistic using the **whole** marker list but vanishing when that list is empty has support probability at most \(1/p+1/q\). Thus summing or weighting an entire signed path does produce an exactly sampleable factor-bearing statistic. Within these zero-on-no-mark classes it cannot make the relative variance bounded at a large hidden prime. An independently computed baseline or an analytic contractor for the scalar is outside this variance statement.

## Exact finite checks

On \(n=15,45,105\) a frozen standard-library verifier generated one-step nested flags directly from all 6,240 unit/residue pairs. It propagated those flags across four steps and independently enumerated capped geometric clocks with the proposed marked-prime construction. All 3,825 complete joint accumulated-set histories agreed. Direct unit and residue marginals matched on 350 histories, and 569 nonlinear joint difference histories across the announced tag panels matched. One hundred singleton date probabilities and the closed-form area and weighted sum identities were checked using rational arithmetic. These finite computations test the complete coupled laws at the written horizons. The all-dates bit bound is given by (1).
