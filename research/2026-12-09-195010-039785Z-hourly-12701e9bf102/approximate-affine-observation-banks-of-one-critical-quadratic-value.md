# Approximate affine observation banks of one critical quadratic value

Let \(n=pq\) be a product of two distinct odd primes, with no factorization supplied, and put \(L=\lceil\log_2(2n)\rceil\). Consider the critical projective-line law with reference \((1,0)^t\), weight \(D=\gcd(v,n)\), and a uniform primitive generator \((u,v)^t\). Fix a unit \(c\bmod n\) and write \(Q=u^2-cv^2\).

After returning the full transverse coordinate \(u\), supply \(k\) affine maps and \(k\) cyclic intervals. For every rational \(0<\epsilon\le1/2\), the bank
\[
       \left(\mathbf1_{[A_iQ+B_i]_n\in I_i}\right)_{i=1}^k       \tag{1}
\]
can be sampled within total variation \(\epsilon\) of its actual joint law, with an explicit invoice below. These are observations of one original quadratic value, not independent marginal calls. The same result applies to the constant-normalization proper-transverse-divisor sector supplied by the [progression source](arithmetic-progression-observations-of-a-critical-quadratic-value.md).

For fixed \(k\), the expected bit cost is polynomial in the written data and \(1/\epsilon\). For growing \(k\), the number of patterns, the tensor Fourier envelope, and the lattice-count dimension are all charged. No all-input \(L_n[1/4,O(1)]\) factorization algorithm follows.

The [single-bit source](a-transverse-coordinate-and-one-original-quadratic-interval-bit.md) supplies \(u\) and the exceptional slope flags. Its only branch with unknown factors and an unavailable full \(Q\) is the fair proper mixed law: with \(u\) a fixed unit, \(T=v/u\) vanishes at one prime, chosen fairly, and is uniform among nonzero residues at the other. Work below concerns this law. A supplied factorization samples it exactly in polynomial bit work. All other branches can return the actual bank directly. A proper gcd of an \(A_i\) with \(n\) also supplies the factors; zero maps and constant interval marks can be removed. Thus take every retained \(A_i\) to be a unit.

## 1. One common finite Fourier envelope

Use the finite Fourier expansion on the actual cyclic grid \(\mathbb Z/n\mathbb Z\), representing each frequency by
 \[
                  -(n-1)/2\le a\le(n-1)/2.
 \]
For an interval indicator, its normalized coefficient satisfies
\[
 |\widehat f(0)|\le1,\qquad
 |\widehat f(a)|\le\frac1{n|\sin(\pi a/n)|}
                         \le\frac1{2|a|}\quad(a\ne0).           \tag{2}
\]
The same nonzero-frequency bound holds for a complemented interval. Set \(e(0)=1\), and set \(e(a)=2^{-j}\) when \(2^j\le|a|<2^{j+1}\). This is a dyadic envelope common to all intervals, complements, and patterns. Its exact mass is
\[
                   Z_1=\sum_a e(a)\le2L+1.                     \tag{3}
\]
Sampling a frequency with probability \(e(a)/Z_1\) costs polynomial work: choose its dyadic block using its rational mass, then a uniform signed member. The last block is truncated at \((n-1)/2\). No numerical scan through the grid is used.

For \(\sigma\in\{0,1\}^k\), let \(f_\sigma(x)\) be the indicator that the \(k\) affine marks of \(x\) have pattern \(\sigma\). Expand each interval or complement before substituting its affine phase. For \({\bf a}=(a_1,\ldots,a_k)\), write
\[
 C_\sigma({\bf a})=
       \prod_{i=1}^k \widehat f_{i,\sigma_i}(a_i)e_n(a_iB_i),
 \qquad h({\bf a})=\sum_i A_i a_i\bmod n,\qquad Z=Z_1^k .
\]
Under the common product proposal
\[
              \pi({\bf a})=\prod_i e(a_i)/Z,                   \tag{4}
\]
one has \(|C_\sigma({\bf a})/\pi({\bf a})|\le Z\) for every pattern. The same proposal, independent of the pattern, will be used for the factor tickets and all scores.

Let \(M(h)=\mathbb E e_n(hQ)\) for the fair mixed law. The uniform scalar \(Y\bmod n\) has coefficient \(\mathbf1_{h=0}\). A unit-frequency quadratic Gauss sum gives
\[
              |M(h)|\le 3/\sqrt{\min(p,q)}
                          \quad\text{when }(h,n)=1.            \tag{5}
\]
This is the same coefficient bound used in the [exact two-axis source](two-affine-interval-marks-of-one-critical-quadratic-value.md). At nonunit frequencies use only \(|M(h)|\le1\). After factorization every coefficient is computable with polynomial bit precision from the two local quadratic Gauss formulas.

The common proposal's proper-frequency rate is the unknown number
\[
          \rho=\Pr_{{\bf a}\sim\pi}\{1<(h({\bf a}),n)<n\}.       \tag{6}
\]
Every such ticket actually exposes a verified factor. The rate is neither estimated nor assumed small after unsuccessful tickets.

## 2. Separate the unit correction from the omitted part

Put \(w_\sigma=\Pr(f_\sigma(Q)=1)\) and \(s_\sigma=\Pr(f_\sigma(Y)=1)\). The global-zero frequencies cancel against this same affine uniform-grid baseline. Hence
\[
 w_\sigma=s_\sigma+\Delta_\sigma+R_\sigma,\qquad
 \Delta_\sigma=\sum_{(h({\bf a}),n)=1}C_\sigma({\bf a})M(h({\bf a})).
                                                                    \tag{7}
\]
The remainder contains exactly the proper-frequency terms. Consequently
\[
 |\Delta_\sigma|\le\frac{3Z}{\sqrt{\min(p,q)}},\qquad
 |R_\sigma|\le Z\rho,\qquad \sum_\sigma\Delta_\sigma=0.          \tag{8}
\]
The last identity follows by summing all Boolean patterns: their product functions sum to one, whose tensor coefficients vanish except at the all-zero tuple. That tuple is not in the unit-frequency sum.

There is an exact bounded score for \(\Delta_\sigma\) once factors are known. Draw (4); return zero unless \(h\) is a unit; otherwise return
\[
           \operatorname{Re}\!\left[
                  \frac{C_\sigma({\bf a})}{\pi({\bf a})}M(h)
                              \right].                        \tag{9}
\]
Its absolute value is at most \(3Z/\sqrt{\min(p,q)}\). Frequency generation, coefficient evaluation, and a Bernoulli coin with a constant-guarded affine function of (9) have polynomial bit cost. The arithmetic precision also charges \(\log Z\), the written coefficients, and the requested error guards.

All \(s_\sigma\) can be counted exactly without factors. For a pattern, choose an unwrapped lift of each cyclic interval or complement; the count is the number of integer points
\[
 0\le x<n,\qquad
 a_i\le A_i x+B_i-nz_i<a_i+h_i\quad(1\le i\le k).               \tag{10}
\]
Each allowed \(x\) has exactly one quotient vector. The polytope is bounded and has dimension \(k+1\). Apply the [uniform growing-dimension lattice terminal](growing-dimension-traces-and-sampling-of-affine-rational-products.md), with its full dimension invoice, to each of the \(2^k\) patterns.

Discard patterns with count zero and retain their original labels on the rest; write \(B\le2^k\) for the remaining number. This does not change (7) or the zero-sum identity. Indeed, an empty pattern is identically zero on the scalar grid. Grouping its tensor coefficients by the combined frequency \(h\) gives the zero cyclic Fourier coefficient at every \(h\); thus its unit correction and proper-frequency remainder separately vanish. If \(B=1\), the bank is deterministic and no further work is needed.

## 3. A positive approximate law with an exact sampler

Set \(\eta=\epsilon/2\). Search deterministically for prime factors through
 \[
     \min(H_0^2,\lfloor\sqrt n\rfloor),\qquad
                       H_0=\left\lceil64BZ/\eta\right\rceil .
 \]
The Pollard--Strassen factorial-block search costs
 \(\min(H_0,n^{1/4})\operatorname{poly}(S)\), where \(S\) is the input-size parameter specified below. If it finds a factor, return the true bank. Otherwise both primes exceed \(H_0^2\), and define on the retained patterns
\[
 \mu_{0,\sigma}=(1-\eta)s_\sigma+\eta/B,\qquad
 q_\sigma=(1-\eta)(s_\sigma+\Delta_\sigma)+\eta/B.               \tag{11}
\]
These sum to one. Equations (8) and the choice of \(H_0\) give
 \[
          |(1-\eta)\Delta_\sigma|<\mu_{0,\sigma}/4.
 \]
Thus \(q\) is a positive probability law on genuine scalar-grid patterns.

Propose a pattern with law \(\mu_0\): mix a uniform scalar's pattern with a uniform retained pattern. Accept it with probability
\[
       a_\sigma=\frac12+
                    \frac{(1-\eta)\Delta_\sigma}{2\mu_{0,\sigma}} .
                                                                    \tag{12}
\]
The acceptance probability averaged over the proposal is exactly \(1/2\), and accepted patterns have law \(q\). It remains to acquire (12), rather than assume its scalar value is supplied.

For each required coin take \(H_j=2^jH_0\) and
\[
                          g_j=\frac{4BZ}{\eta H_j}\le1/16.     \tag{13}
\]
After a failed factor search through \(H_j^2\), equations (8)--(9) certify \(|a_\sigma-1/2|\le g_j\). Draw one uniform tape and compare it with the nested interval
 \([1/2-2g_j,\,1/2+2g_j]\). Outside that interval the coin is decided. If still inside, perform the next search, stopping no later than the scale that searches through \(\sqrt n\).

The search at \(H_{j+1}\) is reached with probability at most \(4g_j\). Since its cost is \(H_{j+1}\operatorname{poly}(S)\), its unconditional contribution is \(O(BZ/\eta)\operatorname{poly}(S)\). There are \(O(L)\) relevant levels. Once a factor is found, use the previously certified \(H_j\). Conditional on the remaining uniform interval, the desired success probability is
\[
             \frac12+
                   \frac{(1-\eta)\Delta_\sigma}{8\mu_{0,\sigma}g_j}.
                                                                    \tag{14}
\]
Replace \(\Delta_\sigma\) by the actual score (9) and toss this coin. The resulting random probability lies in \([1/4,3/4]\), has the correct mean, and has polynomial bit cost. Factors found on this path can be cached; later coins use the same bounded score directly.

Crucially, discovering factors inside this procedure does **not** switch its requested output from \(q\) to the true bank. It continues to sample (11). This preserves the distribution used in the next section. The expected two proposal attempts, nested-search work, and lazy absolute-precision comparisons therefore give an exact sampler for \(q\) with cost polynomial in \(BZ/\epsilon\) and \(S\). No normalized rare pattern is supplied.

## 4. The error guarantee is unconditional

Before invoking the \(q\) sampler, independently draw
\[
                         T=\left\lceil BZ/\epsilon\right\rceil \tag{15}
\]
common frequency tickets (4). If any has a proper gcd in (6), use the discovered factorization and a fresh random draw of the **true** bank. If none does, run the exact \(q\) sampler from §3 with independent randomness. The initial deterministic small-prime search may be performed before these tickets; if it succeeds the output is exact.

From (7), (8), and (11),
\[
                     \|q-w\|_{\rm TV}
                      \le\eta+\tfrac12 BZ\rho.                \tag{16}
\]
The no-ticket-hit probability is exactly \((1-\rho)^T\), independent of the subsequent \(q\) sample. Hence the final unconditioned word law \(\widetilde w\) satisfies
\[
 \|\widetilde w-w\|_{\rm TV}
 \le \eta+\tfrac12 BZ\rho(1-\rho)^T
 \le \eta+\frac{BZ}{2(T+1)}
 <\epsilon.                                                   \tag{17}
\]
The elementary middle bound follows by maximizing \(x(1-x)^T\) on \([0,1]\). It requires no knowledge of \(\rho\).

This is not a certificate that the conditional law after no ticket hit is accurate: its error can be larger. The failure event's actual probability pays that error in (17). Nor may a factor discovered later during the \(q\) sampler cause an unaccounted change of output law. All factor discoveries are valid arithmetic information, but the bank guarantee refers to the stated unconditioned algorithm.

The bounds hold for every supplied unit \(u\) and every after-\(u\) choice of the written marks. Integrating over the acquired transverse law, and including the branches where a full actual \(Q\) is already available, proves the same total-variation statement for the joint output with \(u\).

## 5. Size, precision, and remaining scope

Let \(S\ge2\) bound the total ordinary input bit length, \(k+L\), and the bit length of the rational \(\epsilon\). The uniform-count work is
\[
                  2^k S^{O((k+1)\log(k+2))}.                  \tag{18}
\]
All other expected work is polynomial, with an absolute fixed exponent, in \(S\) and
\[
                  \frac{BZ}{\epsilon}
                    \le\frac{(4L+2)^k}{\epsilon}.             \tag{19}
\]
The tensor proposal is sampled one coordinate at a time; its numerical mass \(Z\), rather than a list of \(n^k\) frequencies, appears in the work bound. The bit length of its exact dyadic normalization is polynomial in \(kL\). The unit-score comparisons require only logarithmic guards in \(B,Z,1/\epsilon\) in addition to the ordinary input precision. Successively refined intervals against fresh uniform tapes have geometric precision tails, which pay the polynomial arithmetic. There is no exact algebraic equality comparison on a random tape.

For \(S=\operatorname{poly}(L)\), this lies in \(\exp(O(Q_L))\), \(Q_L=L^{1/4}(\log L)^{3/4}\), whenever
\[
       k\log(k+2)\log L+\log(1/\epsilon)=O(Q_L).
\]
This is a supplier invoice, not factor visibility. A growing bank outside that explicit regime has not been priced here. Repeated approximate banks do not preserve a single unreturned quadratic value across calls, and conditioning a returned pattern or adaptively refining it is a different operation with its own normalization cost.

The common-envelope omission test and positive smoothing law were developed with ROOT. The exact two-axis source provides a separate all-precision result; the present proof allows more axes by giving an explicit unconditioned approximation guarantee.
