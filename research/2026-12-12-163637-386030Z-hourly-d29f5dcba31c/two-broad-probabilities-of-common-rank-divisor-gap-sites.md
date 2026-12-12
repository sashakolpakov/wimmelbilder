# Two broad probabilities of common-rank divisor-gap sites

Alexander Kolpakov — Thanksgiving 2026

Let \(n\) be composite and coprime to 6. Write \(p\) for its least prime factor, \(q=n/p\), and \(s=(p-1)/2\). A single interval on the unpadded input and a single rectangle on the input \(n^2\) have probabilities
\[
 \Pi_1(n)=\frac12-\frac2n-\frac{2}{n(p-1)},\qquad
 \Pi_2(n,n)=\frac{n-3}{4n}\left(1+\frac pn\right).
\]
Both events have macroscopic probability and use public integer linear forms of two sites taken at the same rank. Ordinary absolute error \(1/(16n)\) on the second probability determines \(p\). For the first probability, an absolute-error guarantee \(O(N^{-1-\delta})\) for any fixed \(\delta>0\), valid on all admissible \(N\), suffices after raising the input to a fixed power. We also give an exact sampler with polynomial expected bit cost for the full second coordinate of the rectangle together with a label from a written partition in the first coordinate. This separates two requests on the same distribution, by specifying the cost of a draw and the precision needed for its mean.

## The shared rank

For any native composite \(m\) with least prime \(p\), coprime to 6, put \(Q=m/p\). The two gap sites at address \(m-1\), for the moduli \(m\) and \(3m\), are
\[
 x=Q+\lfloor(m-Q)U\rfloor,\qquad
 y=3Q+\lfloor(m-3Q)U\rfloor,
\]
where the same \(U\) is uniform on \([0,1)\). These intervals are between consecutive divisors. For the second one, divisors of \(3m\) below \(m\) have complementary divisors larger than 3, of which \(p\) is the least. Use \([z]_b\) for the least nonnegative residue. Put \(D=y-x\), \(W=x+sD-m\). The joint law has \(W=I-J\) with independent uniform integers \(0\le I\le s-2,\ 0\le J\le s-1\). Given \(W\), the variable \(D\) is uniform on \(2Q\) consecutive integers. Consequently \(T=[-D]_Q\) is uniform and independent of \(W\), and
\[
 [3x-y]_m=[pT+2W]_m.                                             \tag{1}
\]
Indeed \(x=m+W-sD\), so \(3x-y=2m+2W-pD\). The triangular law follows by partitioning the common rank into the \(Q\) equal outer intervals and then the \(2s\) equal inner intervals of each. The two lifts of the inner index modulo \(s\) fill both parities of the conditional range of \(D\). The full proof includes both signed endpoints. [Triangular coordinate and integer joint law](https://github.com/sashakolpakov/wimmelbilder/blob/0f52164f0fb80982e4c29a03dd5610a230938c34/research/2026-12-12-154449-018095Z-hourly-e002bb4d0d53/a-triangular-coordinate-for-two-common-quantile-divisor-gap-sites.md).

## One interval without padding

Take \(m=n\), \(A=[3x-y]_n\), and \(Z=[A+1]_n\). Replacing \((I,J,T)\) by \((s-2-I,s-1-J,[-T]_q)\) preserves its law and sends \(Z\) to \([-Z]_n\). The integer \(2W+1\) is odd with absolute value at most \(p-4\). Thus \(Z\ne0\) since its residue modulo \(p\) is \(2W+1\). Exactly one half of the mass has \(1\le Z\le(n-1)/2\). The mass at \(Z=1\) requires \(W=0\) and \(T=0\); there are \(s-1\) diagonal pairs \(I=J\). Removing this single site gives
\[
 \Pr\{1\le A\le(n-3)/2\}=\frac12-\frac1{qs}=\Pi_1(n).           \tag{2}
\]
The public baseline \(1/2-2/n\) already attains absolute error \(2/[n(p-1)]\). For any integer trial bound \(H\ge2\), divide up to \(H\). This either finds \(p\) or certifies error at most \(2/(nH)\) for the baseline. A trial bound equal to the quarter-time budget therefore gives the corresponding improvement at scale \(1/n\).

There is also an unbiased arithmetic estimator. Draw independent uniform integers \(u\) from \([0,n)\) until the first \(u\ge q\), and let \(G\) count the attempts. Reject zero immediately. For positive \(u\), the acceptance test is that no integer \(2\le d\le\lfloor(n-1)/u\rfloor\) divides \(n\). The mean number of divisions in one trial is at most the harmonic sum through \(n\), and the success probability is \(1-1/p\). Then \(1/2-2G/n\) is unbiased for (2), with variance \(4p/[n^2(p-1)^2]\). This calculation prices the expected work to produce one signed estimate.

Suppose that, at every admissible composite \(N\), an algorithm supplies (2) with absolute error at most \(cN^{-1-\delta}\) for fixed \(c,\delta>0\). Choose a fixed positive integer \(e>1/\delta\) and call the algorithm on \(N=n^e\). The least prime stays \(p\). Multiplication of the difference between the public baseline and the returned value by \(N/2\) gives an estimate of \(1/(p-1)\) with error at most \(c/(2n^{e\delta})\), hence at most \(1/(8n)\) for sufficiently large \(n\). Since \((p-1)^2<n\), inversion changes \(p-1\) by less than \(1/2\). Round, add one, and verify by division. Finite small cases permit direct division. The bit length of the call grows by a constant factor. A call costing \(L_N[1/4,O(1)]\) therefore preserves \(L_n[1/4,O(1)]\). Remove 2 and 3 first, test primality, and recurse on proper splits; at most \(O(\log n)\) nodes are needed. A randomized supplier with uniform constant success probability permits fresh retries and verified splits. Conversely, full factorization gives (2) exactly in polynomial additional time.

## One rectangle on a square input

Choose an odd \(C\ge5\) such that \(m=nC\) has the same least prime \(p\). The public choice \(C=n\) always works. Use the native sites on \(m,3m\) and define
\[
 A=[3x-y]_m,\qquad B=[n(x-y)]_m.
\]
By (1), \(T\) is uniform modulo \(qC\), \(B=n[T]_C\), and for every prescribed \(v=B/n\) the conditional representation is \(T=v+Cj\) with uniform \(0\le j<q\) independent of \(W\). If \(1\le v\le(C-3)/2\), then \(0<pv+2W<pC/2\) for every \(W\). Thus exactly \((q+1)/2\) of the points \(pv+2W+pCj\) lie below \(m/2\), as \(q\) is odd. Unconditioning gives
\[
 \Pr\{2A<m,\ n\le B<n(C-1)/2\}
    =\frac{C-3}{4C}\left(1+\frac1q\right)=\Pi_2(n,C).          \tag{3}
\]
For \(C=n\), a value within \(1/(16n)\) of (3) yields \(p\) by rounding \(4n^2\widehat\Pi_2/(n-3)-n\). Its error before rounding is at most \(n/(4(n-3))<1/2\). This one public rectangle works for repeated prime factors as well. The probability is a rational with denominator dividing \(4n^2\).

## Sampling the whole second coordinate and first-coordinate labels

For binary signed \(k,\ell\) with \(\gcd(k,n)=1\), consider the report consisting of the full \(B\) and the bin of \([kA+\ell B]_m\) at \(K\) written canonical integer cuts. The following algorithm also works with any prescribed attainable \(B\), even a singleton of arbitrarily small probability. If unrestricted, first draw \(v\) uniformly from \([0,C)\). With fixed \(v,w\), put \(z=kpv+2kw+\ell n v\). Since multiplication by \(k\) permutes residues modulo \(q\), the conditional count below an integer cutoff \(t\in[0,m]\) is
\[
 N_w(t)=\left\lceil\frac{t-z}{pC}\right\rceil
              -\left\lceil\frac{-z}{pC}\right\rceil.              \tag{4}
\]
This counts the representatives in \([0,t)\) of a translate of the lattice \(pC\mathbb Z\). Dividing by \(q\) gives a CDF within \(1/q\) of \(t/m\), uniformly in \(w,v,k,\ell\).

Use one uniform binary ticket for all the cuts. If the ticket is certainly farther than \(1/\lfloor\sqrt n\rfloor\) from every reference cutoff \(t/m\), the reference bin is already exact. Decide the public test with an initial ticket prefix of \(2\operatorname{bitlength}(n)+\operatorname{bitlength}(K+1)+8\) bits, treating any ambiguous prefix as requiring repair. The repair probability is \(O(K/\sqrt n+K2^{-b})\), where \(b\) is the initial prefix length. On repair, find \(p\) by ascending trial division. For each cut average (4) with multiplicities
\[
 h(w)=\min(s-1,s-2-w)-\max(0,-w)+1,\qquad 1-s\le w\le s-2,
\]
using denominator \(q s(s-1)\). Finish the comparison with the same ticket, revealing further bits when necessary. Exact rational endpoints have polynomial bit length. The expected additional ticket work is polynomial, also accounting for proximity to the \(K\) endpoints by the union bound. One repair costs \(O((K+1)\sqrt n)\) arithmetic steps before comparison. The total expected bit cost is polynomial in \(K\) and the bit lengths of the written integers. Fixing the second coordinate consumes the same work as drawing it. The rare repair can take order \(\sqrt n\) steps on a particular draw.

Equations (2) and (3) name concrete scalar computations sufficient for the target. The probability in (3) differs from its public baseline by \((C-3)/(4Cq)\). A draw from the sampler supplies a realized event and the second coordinate. An algorithm evaluating (3) to \(1/(16n)\) with quarter-time work on every input remains to be found.

## Two unit rows at one rank

A single coarsening of two individually samplable rows tests the remaining joint information. Let \(C=n^2\) and \(m=nC\). At any prescribed \(v\), split the circle into eight half-open equal arcs, using the integer cutoffs \(\lceil i m/8\rceil\) on canonical residues. Request both bin labels at the same rank, for \(A\) and \([(1+n)A]_m\). Both multipliers are coprime to \(n\) and each marginal is covered by (4). The difference of the two bin midpoints estimates the following angle to circular error at most \(1/8\):
\[
             \frac{A}{C}\bmod1=\frac{pv+2W}{C}\bmod1.              \tag{5}
\]
For \(j=1,\ldots,\operatorname{bitlength}(\lfloor\sqrt n\rfloor)\), prescribe \(v_j\) to be a nearest integer to \(C/2^j\). Equation (5) differs from \(p/2^j\) by at most \(3\sqrt n/(2C)\), which together with the bin error is strictly below \(1/4\) for \(n\ge25\). Given the preceding \(j-1\) low bits of \(p\), its two possible next phases are half a turn apart. The nearer phase gives the next bit for every possible returned pair of bins. The list of prescribed residues is fixed in advance. One joint draw at each listed residue suffices, and different residues may use different ranks.

There is a constructive joint sampler near rational values of \(v/C\) when the corresponding residue of \(p\) is known. Let \(a,d\) be written integers, \(d\ge1\), and let \(r=p\bmod d\) be known. For example, take \(d=2,r=1\). Write \(e=v-aC/d\). On the circle the second angle lies within
\[
                 \eta=\frac{(|e|+1)\lceil\sqrt n\rceil}{C}
\]
of the first angle plus the public shift \(ar/d\), by (5) and \(|2W|<p\). To couple both to a public uniform angle \(V\), represent the first exact angle as
\[
 \theta=\big(\lfloor qV\rfloor+[pv+2W]_{pC}/(pC)\big)/q .
\]
Given \(v,W\), this is exactly the required first-angle law and its circular distance from \(V\) is at most \(1/q\). The exact second angle is \(\theta+(pv+2W)/C\) modulo one. Use the same public ticket for the two reference angles \(V,V+ar/d\). Outside the boundary collars of radii \(1/\lfloor\sqrt n\rfloor\) and \(1/\lfloor\sqrt n\rfloor+\eta\), both reference labels agree with the true labels for every \(W\). Inside, find \(p\) by trial division and generate \(I,J\) independently, then use the same retained \(V\) to complete both labels. The second label now uses the exact common angle \(\theta\). A finite initial binary prefix and exact rational refinement work as in (4). For the fixed eight-bin partitions the expected cost is
\[
 O\!\left(\left[1+\min\{\sqrt n,(|e|+1)n/C\}\right]\operatorname{poly}(\text{input bits})\right).
\]
This includes the whole central neighborhood \(|v-C/2|=O(C/n)\), using only the public parity of \(p\). The bit receiver above uses centers of increasing binary denominator. Extending this joint sampler to those centers without already knowing the requested residue of \(p\) would suffice for all-input factorization.

## A single unconditioned joint report

Return to \(C=n\) and \(m=n^2\). Suppose one unconditioned draw returns the full \(v=B/n\) together with the eight-bin labels for \(A\) and all the rows \([(1+n2^j)A]_m\), for \(0\le j\le L=\operatorname{bitlength}(n)\). Every label uses the same pair of sites. There is a polynomial-expected-work algorithm that extracts a verified proper divisor from this one report.

Put \(r=[A]_n\). Subtracting the base bin midpoint gives an approximation \(z_j\) within circular distance \(1/8\) of \(2^j r/n\). Work downwards starting at \(z_L\). At each step take the one of the two preimages under doubling closest to the next reported midpoint difference. The correct preimage lies within \(1/16+1/8<1/4\) of that difference; the other is half a turn away. This halves the propagated error at every step. At level zero the error is at most \(2^{-L}/8\), so rounding after multiplication by \(n\), modulo \(n\), recovers \(r\) exactly.

Write \(S=\lfloor\sqrt n\rfloor\). By (5), \(p\) is among the integers \(2\le d\le S\) with \([dv-r+S]_n<2S+1\). One can count the candidates below any endpoint by summing
\[
 \left\lfloor\frac{dv-r+S}{n}\right\rfloor-
 \left\lfloor\frac{dv-r-S-1}{n}\right\rfloor .
\]
Each arithmetic floor sum takes polynomial bit time by the Euclidean algorithm. Bisect only intervals with positive count and verify candidates by division. For each fixed \(d\ne p\), admission requires that \((d-p)v\) have circular distance at most \(2S\) from zero modulo \(n\), since \(|2W|<p\). Uniform \(v\) puts \((d-p)v\) uniformly on the multiples of \(g=\gcd(d-p,n)\), with \(g\le S\). Its admission probability is at most \((4S+g)/n\). Summing shows that the expected list size, including \(p\), is at most 6. The postprocessing depends polynomially on input bits times the list size. It can also stop and request a fresh report when the list exceeds a fixed multiple of 6, with constant expected requests. This supplies a factoring reduction to one unconditioned vector of individually samplable coarse observations. Acquiring their dependence across the written rows is the outstanding step.

## Finite controls

Independent enumeration started from the two physical floor functions on 13 native composites, including prime powers. It tested 5,308 unpadded constant-rank atoms, 1,410,588 atoms on the square pads, and 5,834 conditional \((v,W)\) fibers. Every rational mass agreed with (2), (3) and the interior conditional count. These counts are finite checks of the identities.


An executable implementation of the one-row sampler was compared with direct physical counts on 65,028 floor atoms, 8,372 full conditional CDF profiles and 4,438 offset fibers. Of 432 sampled calls, 128 cleared the public gate and 304 required repair. Separately, the power and rectangle receivers passed 130 exact tests with perturbed scalar readings. On a 239-bit native input all 32 public half-label tickets cleared and agreed with an independently known exact probability.

A second registered check compared 2,691 prescribed binary-center fibers with their decoded bit and exercised 608 joint half-turn draws, including 495 repairs. The unconditioned bank receiver extracted verified divisors from 448 simulated common-rank reports, including 64 from the 239-bit fixture. The reports for those receiver tests were generated using known native factors. The code for the half-turn sampler accessed trial division only on the repair branch.
