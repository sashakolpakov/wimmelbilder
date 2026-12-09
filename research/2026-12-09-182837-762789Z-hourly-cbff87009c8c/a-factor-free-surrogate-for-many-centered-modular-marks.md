# Punctured centered networks and an explicit surrogate

The [many-centered-mark source](many-centered-poisson-marks-with-a-supplied-prime-count.md) samples \((w,w+d_1,\ldots,w+d_j)\bmod n\), given \(h=\omega(n)\), at polynomial expected cost in its written parameters and numerical dimension \(j\). Here we acquire the full conditional law on \(d\ne0\), and on every specified zero/nonzero pattern, **without a prime count**. We also bound the distance between these observed laws and explicit inexpensive surrogates, independently of dimension. These are statements about specified sampling interfaces, not factoring lower bounds.

Let \(n\ge2\), \(0\le\lambda\le\Lambda\) for a fixed constant \(\Lambda\), and use normalized centered marks
\[
 f_i(d)=\left(\frac{(1-r_i)^2}{(1-r_i)^2+4r_i\sin^2(\pi d/n)}\right)^{m_i},
 \quad 0\le r_i<1,\quad m_i\ge1,\quad f_i(0)=1. \tag{1}
\]
Widths are rational, powers are binary, and all marks are written. Put \(F_i=\sum_d f_i(d)\). Let \(\mu\) be their independent product law and initially let \(w\) be independently uniform. The actual source reweights this base by
\[
 W(w,d)=\prod_{p\mid n}\left(1+\lambda\,
       \mathbf1_{p\mid d_1,\ldots,d_j}\mathbf1_{w\ne1\bmod p}\right). \tag{2}
\]
Write \(v_p=\lambda(1-1/p)\), \(v_S=\prod_{p\mid S}v_p\), and
\[
 Z_{\rm ref}=\prod_{p\mid n}(1+v_p/p),\qquad
 Z_1=\prod_{p\mid n}(1+v_p),\qquad U=(1+\lambda)^h. \tag{3}
\]
All sums indexed by \(S\) below range over squarefree divisors of \(n\). Higher prime-power digits remain uniform wherever (2) leaves them unspecified. The reference divisor \(S\) with law \(v_S/(S Z_{\rm ref})\), including its factors, is acquired by the source's constant number of uniform-gcd tickets and thinning. Its expected work is polynomial and \(Z_{\rm ref}\le(1+\log_2 n)^{R}\), where \(R=\max(1,\lceil\Lambda\rceil)\). No value of \(Z_{\rm ref}\) is computed.

## A first-nonzero bound and exact conditional draws

Set \(\theta=\mu\{d=0\}=1/\prod_iF_i\). For every \(S\mid n\),
\[
 \Pr_\mu(S\mid d_1,\ldots,d_j,\ d\ne0)\le(1-\theta)/S. \tag{4}
\]
Partition the nonzero vectors by their first nonzero coordinate. On either signed distance half, every positive multiple \(u\) of \(S\) ends the disjoint block \(u-S+1,\ldots,u\), whose monotone mass is at least \(S f_i(\pm u)\). Thus \(\sum_{d_i\ne0,S\mid d_i}f_i(d_i)\le(F_i-1)/S\). Multiply by the probabilities of earlier zero coordinates, bound later divisibility probabilities by one, and sum over the first index. The signed halves count the even midpoint once. This proves (4) without a dimension factor.

Specify a nonempty active set \(A\), requiring \(d_i\ne0\) exactly on \(A\). Draw its coordinates independently from their normalized punctured marks and set the others to zero. Each axis has the [paid monotone one-axis sampler](centered-poisson-marks-of-shared-coordinate-projections.md#one-dimensional-sampling-and-precision), with positive-distance buckets scaled by \(f_i(1)>0\). Draw the reference \(S\), and round the first active coordinate's signed distance outward to the next multiple of \(S\). Reject if it leaves its half; otherwise accept its endpoint mark ratio. Require \(S\mid d_i\) for every other active coordinate. After acceptance choose \(w\) uniformly outside \(1\) at selected primes and uniformly lift all remaining digits.

Each output pivot has exactly \(S\) antecedents. They cancel the reference \(1/S\), producing exactly (2) conditioned on the named pattern. The \(S=1\) component always passes, so acceptance is at least \(1/Z_{\rm ref}\). Axes are sampled separately, so constant one-axis envelope losses add work instead of multiplying rejection losses. The same proof allows only the earlier coordinates to be fixed zero and later coordinates to remain unpunctured, acquiring any named first-nonzero-index conditional.

For the all-zero pattern, propose uniform \(w\), trial-factor \(\gcd(w-1,n)\), and accept with probability \(t^{\omega(\gcd(w-1,n))}\), where \(t=(1+\lambda)^{-1}\). Its mean is
\[
 \beta=Z_1/U=\prod_{p\mid n}(1-(1-t)/p)\ge\varphi(n)/n
                 \ge(1+\log_2 n)^{-1}. \tag{5}
\]
The accepted law is precisely the all-zero conditional. Every proposal is uniform; trial factoring its gcd has expected polynomial work because the charge from a prime \(p\) is at most \(p\) up to bit factors and its incidence is \(1/p\). Neither \(U\) nor \(\beta\) is evaluated. Thus every named pattern is acquired without \(h\), without listing \(2^j\) patterns, and without their relative masses.

## The entire punctured vector, including tiny sector masses

Condition only on \(d\ne0\), without prescribing its zero pattern. For each signed half use consecutive monotone-envelope buckets starting at \(a\) and ending at \(\min(H,\lfloor(1+1/j)a\rfloor)\), and give zero height one. Let \(u_i\) be the envelope, \(E_i=\sum u_i\), \(a_i=F_i-1\), and \(e_i=E_i-1\). The level-set prefix proof in the full source gives the stronger punctured estimate \(e_i\le(1+1/j)a_i\). Consequently, by expanding only as a mathematical identity,
\[
 K_E:=\prod_i(1+e_i)-1
       \le(1+1/j)^j\left(\prod_i(1+a_i)-1\right)
       \le e K_F,\qquad K_F:=\prod_iF_i-1. \tag{6}
\]
There is no subset expansion in the algorithm. Choose the first nonzero index with weights
\[
                  e_i\prod_{\ell>i}E_\ell. \tag{7}
\]
Draw that coordinate from its punctured envelope, earlier coordinates as zero, and later coordinates independently from their full envelopes. This is exactly the product envelope conditioned off zero. Apply the coordinate mark/envelope corrections, then use the reference divisor and outward pivot procedure already proved. Each output vector has the same common scale \(1/(K_E Z_{\rm ref})\) before normalization and before the uniform first-word factor. The target punctured mass is at least \(K_F\), so success is at least \(1/(e Z_{\rm ref})\). This acquires the exact whole punctured observed vector, with no prime count.

The possibly tiny weights in (7) require a bit guard, not a relative approximation to \(K_E\). Write
\[
 e_i=f_i(1)A_i,\qquad
 A_i=\sum_{\text{signed nonzero buckets}}|B|\,
                  \frac{f_i(\text{left endpoint of }B)}{f_i(1)}.
 \tag{8}
\]
All ratios lie in \([0,1]\), and \(1\le A_i\le n-1\). Direct powered base-ratio evaluation computes \(A_i\) and its logarithm to absolute precision in polynomial bit cost. Moreover \(\log f_i(1)=m_i\log b_i\), where \(b_i\in(0,1]\) is the unpowered ratio in (1) at distance one. Computing this logarithm to an absolute error needs only \(O(\log(2m_i))\) additional guard bits. Its magnitude may be numerical in \(m_i\), but its integer part has polynomial bit length. The denominator of \(b_i\) is at least \((1-r_i)^2\), so the written width supplies the usual logarithm guard.

Compute the logarithms of (7) to, say, absolute error \(1/8\). Choose a largest approximate value as center. The exponential weights after subtracting that center are bounded above by a constant, and one is bounded below by a constant. Refine these bounded weights with lazy exact categorical comparisons. Exact ties need not be decided. Within the pivot coordinate use the scaled bucket ratios in (8); later coordinate totals satisfy \(E_i\ge1\). Thus no probability is evaluated by dividing two astronomically small approximations. Trigonometric evaluation, clipped binary powering, logarithms, and exponentiation need polynomial work in requested absolute precision and the input bit lengths. Exponentiation of a very negative centered logarithm is clipped using an absolute upper bound. Fresh binary comparison tapes give geometrically decaying refinement tails. This proves polynomial expected bit cost in \(j\), \(\log n\), the width heights, and the binary power lengths, uniformly even when the entire nonzero sector is exponentially small in a numerical power.

## An explicit surrogate and its distance

For the full law, with \(h\) supplied, replace (2) by \(\overline W(0)=U\) and \(\overline W(d)=1\) for \(d\ne0\), keeping \(w\) uniform and independent. It is an exact polynomial-cost surrogate using no hidden-prime operation. Draw from the product envelope plus one extra zero atom of weight \(U-1\), and perform only the coordinate mark corrections. Its acceptance is at least \(1/e\), since \(\prod E_i\le e\prod F_i\). All categorical denominators are at least one. It uses the supplied count to form \(U\), but no reference-divisor draw, gcd-factor search, or unknown scalar reading.

Average (2) over uniform \(w\); its multiplier is \(G(d)=\sum_{S\mid d_1,\ldots,d_j}v_S\). At nonzero vectors \(W\ge1\), so (4) bounds the unnormalized \(L^1\) difference from the surrogate by \((1-\theta)(Z_{\rm ref}-1)\). At zero \(W\le U\), and its mean is \(Z_1\), giving remaining difference exactly \(\theta(U-Z_1)\). The surrogate mass relative to the base is \(\overline Z=1-\theta+\theta U\). Normalizing positive finite measures bounds their total variation by the unnormalized \(L^1\) discrepancy divided by the larger mass, and therefore also by that discrepancy divided by \(\overline Z\). Hence
\[
 \begin{split}
 \operatorname{TV}(\mathcal P,\mathcal Q)
 &\le\min\left(1,\frac{(1-\theta)(Z_{\rm ref}-1)+\theta(U-Z_1)}{1-\theta+\theta U}\right)\\
 &\le\min\bigl(1,\max\{Z_{\rm ref}-1,1-Z_1/U\}\bigr)\\
 &\le\min\left(1,\exp\left(\Lambda\sum_{p\mid n}1/p\right)-1\right).
 \end{split} \tag{9}
\]
Here \(\mathcal P\) is the actual observed law and \(\mathcal Q\) the surrogate. The final bound uses \(v_p\le\Lambda\) and (5).

For the globally punctured law use independent marks conditioned off zero and uniform \(w\) as surrogate; the preceding envelope algorithm without reference steps samples it at cost polynomial in the same parameters. Its multiplier is at least one, and (4) bounds its mean minus one by \(Z_{\rm ref}-1\), so the distance is at most \(\min(1,Z_{\rm ref}-1)\). The same bound applies to every nonempty named pattern or named first-nonzero index, using the respective independent conditional base. For the all-zero pattern use uniform \(w\): rejection of mean \(\beta\) couples the accepted law to its first proposal with discrepancy at most \(1-\beta\). Every stated conditional therefore obeys the final bound in (9). These conditional surrogates require no count.

## Adaptive calls and the remaining interface

For balanced \(n=pq\) with \(p,q\asymp\sqrt n\), (9) is \(O_\Lambda(n^{-1/2})\), regardless of dimension. For other inputs it is a bound in the distinct prime bases, including all prime powers. Fix \(n\). An algorithm may adaptively choose dimensions, widths, binary powers, bounded \(\lambda\), and any of the conditional interfaces above from previous observed outputs. Replace each call by its specified surrogate, sharing the surrounding algorithm's ordinary randomness. Maximal coupling at each call until the first differing output gives transcript distance at most
\[
 T\min\left(1,\exp\left(\Lambda\sum_{p\mid n}1/p\right)-1\right) \tag{10}
\]
for a deterministic cap of \(T\) calls. The bound is uniform over histories. On balanced inputs a quarter-budget number of calls has negligible discrepancy. Full-law calls still take the correct supplied count; the acquired conditional calls do not. Surrogate cost is polynomial in the actual written query sizes. Equation (10) concerns returned vectors. Internal uniform-gcd tickets of the original implementation are ordinary arithmetic operations available independently of the oracle.

Pinning axes to zero deletes them. Identifying axes replaces their marks by products of centered monotone marks; the envelopes, ratio evaluations, and logarithmic scaling still apply, charging the written factors. Equations (4)--(10) continue to hold for these operations. Arbitrary postselection is different: if an event has probability at least \(a>0\) in both laws, conditional distance is at most \(2\operatorname{TV}/a\), and rejection pays its actual reciprocal probability. A separately proved contractor can avoid rejection, as the punctured and named-pattern sources do, but requires its own scope. Shifted centers and nonmonotone products of differently folded harmonics are not covered here.

For a concrete direct readout on balanced inputs, each actual law above has density at most \((1+\Lambda)^2\) relative to its independent base, since \(1\le W\le(1+\Lambda)^2\). Each named nonzero coordinate has base probability at most \(1/p\) of divisibility by \(p\), by the block bound; this holds for a full, punctured, or named-pattern base. Each named word \(w+d_i-c_i\), with \(c_i\) fixed before uniform \(w\) is drawn (it may depend on \(d\)), has base divisibility probability \(1/p\). A union bound gives \(O_\Lambda((j+1)(1/p+1/q))\) for a proper factor from these direct gcd tests. This does not cover arbitrary arithmetic on the vector.

The positive correction on \(d\ne0\) with density \(W(w,d)-1\) is not normalized by these constructions. For \(j=1\), every output from that correction satisfies \(1<\gcd(d,n)<n\). Its support is nonempty for every composite \(n\) and \(\lambda>0\), even for the flat mark \(r=0\). A target-cost normalized draw from that correction would therefore give a verified factor immediately. The full sampler and its surrogate do not acquire subtraction followed by this normalization.

These are **not factoring lower bounds**. The surrogate receives \(n\), and an algorithm using it may factor by ordinary arithmetic or another source. The conclusion is only that enlarging and adaptively changing this centered family through the listed paid operations adds at most (10) over an explicit surrogate. The positive correction identifies a missing operation, not a universal impossibility. The ownership bound, exact-pattern and punctured extensions, and normalization argument were checked in discussion with ROOT. The biased-conic reviewer independently checked the punctured envelope and log-domain selection formulas. No experiment is used.
