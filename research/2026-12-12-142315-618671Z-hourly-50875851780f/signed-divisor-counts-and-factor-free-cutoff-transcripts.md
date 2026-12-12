# Exact joint comparisons of first divisor cutoffs on semiprimes

Alexander Kolpakov — Thanksgiving 2026

Let \(J(w)=\tfrac12\min_{de=w}(d+e)\) for positive integers \(d,e\). Intersections of three secants of this function at publicly chosen prime multiples suffice for factor recovery given an adaptive comparison oracle. We give two unconditional operations. On a semiprime we compile a written batch into a short list containing its joint transcript. We can also answer an individual Boolean question exactly when one answer occupies few searchable divisor windows. These operations distinguish detecting a crossing in a narrow interval from determining which side of its midpoint contains the crossing. For arbitrary inputs we give a separate elimination theorem for nonadaptive queries about a fixed packet. [Adaptive recovery theorem](https://github.com/sashakolpakov/wimmelbilder/blob/fabd8cf8503e0b2cd55a9b2b98bd93cb637d12a0/research/2026-12-12-140238-380371Z-hourly-c5cb2580b5a6/factor-recovery-from-comparisons-of-first-cutoff-secants.md).

## Compiling exact comparisons

Suppose \(n=pq\) with distinct primes \(p<q\). For each positive multiplier \(k\) we use its written divisor list and \((n,k)=1\). A shared prime from its supplied factorization already gives a split. Let \(u\) range over integers \(2\le u\le\lfloor\sqrt n\rfloor\), restricting the range if a balance promise is supplied. All the formulae below agree with the physical measurements at \(u=p\).

When both native primes are on the same side, the pairs are \((bn,k/b)\) for \(b\mid k\). When they are on opposite sides they are \((bu,(k/b)n/u)\) for \(b\mid k\) at \(u=p\). The side containing \(p\) fixes the orientation in the latter enumeration. Every physical unordered pair occurs once. Multiplication by \(u>0\) makes every candidate for \(2J(nk)\) a polynomial of degree at most two. The pure minimum \(K_k=\min_{b\mid k}(bn+k/b)\) is public.

Set \(v=u^2/n\). In taking a mixed minimum attach the smaller multiplier divisor \(b\le\sqrt k\) to the larger native operand. Reversing this assignment increases the sum by \((n/u-u)(k/b-b)\ge0\). The mixed minimum, multiplied by \(u/n\), is
\[
                    L_k(v)=\min_{b\mid k,\ b\le\sqrt k}
                              \{b+(k/b)v\}.
\]
Adjacent sorted \(b<b'\) switch at \(v=bb'/k\). These crossings are strictly increasing and comparing any two lines gives the same product rule. Include the pure branch by comparing \(K_k u\) with \(nb+(k/b)u^2\) on each mixed interval.

Alternatively a measurement may count unordered pairs with \(d+e\le2j\) for integral \(j\). For \(j\ge0\) and \(j^2\ge nk\), set \(a=\lfloor\sqrt{j^2-nk}\rfloor\). The count is the public pure count plus
\[
                   \sum_{b\mid k}1_{\{j-a\le bu\le j+a\}}.                 \tag{1}
\]
Otherwise it is zero. Use all divisors \(b\) in (1). The rounding is exact for integral \(bu,j\), and \(nk\) is nonsquare. The virtual integers need neither divide \(n\) nor lead to distinct virtual pairs.

**Batch theorem.** Supply finitely many queries that ask for signs of rational affine combinations of \(2J(nk)\) and counts (1). There is a deterministic algorithm polynomial in the written queries, divisor inventory and \(\log n\) that lists consecutive integer intervals labeled by their entire response vectors. The interval containing \(p\) has the physical response vector.

Merge the envelope boundaries, pure/mixed switches and count endpoints. On each resulting integer interval, multiplying a query by \(u\) gives one rational polynomial of degree at most two. Clear positive denominators. Split at integer zeros and sign transitions, including double roots. For instance the first difference of a quadratic is linear, so there are at most two monotone integer runs before binary search. Identically zero polynomials have zero sign throughout the interval. Overlay all query transitions, retaining singletons. The number of input boundaries and the number of extra splits on each cell are polynomial. This proves the stated bit and output bounds.

A bounded algorithm that uses such a prewritten batch and proposes a verified factor can run once for each distinct response vector. Fix its random tape across these simulations. The true branch is present and every returned divisor is checked. This eliminates the batch oracle with polynomial overhead in the inventory and client cost, preserving an \(L_n[1/4,O(1)]\) bound if both client and total divisor inventory fit that budget. The same holds for adaptive reads from a dictionary whose whole inventory has been supplied within budget. Fresh batches in successive rounds can require branching anew at each round. The adaptive bisections in the recovery theorem do not give a short dictionary of all their probes.

## Answering the cheaper side

Assume \(v\in[1/R,1]\) for fixed \(R>1\). Give a Boolean rule on the response labels that can be evaluated within the stated budget. The compiler partitions the parameter range between the two answers. For one side, search every aligned unknown-divisor window needed to cover its intervals. A verified proper divisor supplies the true answer by direct evaluation. Exhausting the cover proves the other answer. For \(s\) real \(v\)-intervals of total length \(\mu\), the cost in addition to compilation is
\[
                         O_R((s+n^{1/4}\mu)\operatorname{poly}(\log n)).   \tag{2}
\]
Indeed \(du/dv=O_R(\sqrt n)\). The aligned blocks in dyadic band \([2^j,2^{j+1})\) have length comparable to \(2^{j^2/L}\asymp_R n^{1/4}\) on this range, where \(L=\operatorname{bitlength}(n)\). Both endpoints and exact singletons cost \(O(1)\) windows per piece; round outward and verify any returned roots. Alternatively compute the total search inventory on the two unions of integer runs and select the cheaper one. [Short-window proof and root verification](https://github.com/sashakolpakov/wimmelbilder/blob/fa309b4d85d958fbde13b849f7432894c2406210/research/2026-12-12-125800-076127Z-hourly-6601bf54ace4/first-alias-counts-after-removing-a-supplied-factor.md).

Let two secants have finite crossing \(Z(v)\). On a piece where the four mixed minimizers are fixed, \(Z\) is a ratio of affine functions of \(v\) since the common factor \(n/u\) cancels. Constant pieces can have positive measure. Equivalently classify a proposed crossing bin by the signs at its two endpoints, keeping endpoint equalities, parallel and coincident lines explicit. Partition a promised finite range into \(B\) disjoint bins, half-open except at the last outer endpoint. For a uniformly chosen bin the expected measure of its preimage is at most \((1-1/R)/B\), including all plateaus. Only the two endpoints of the chosen bin enter compilation. Equally spaced rational bins can be indexed in \(O(\log B)\) bits in addition to the range description. With polynomial inventories and \(\log B=O(\log n)\), (2) gives polynomial expected search work if \(B\ge n^{1/4}\). The probability that this bin contains the physical crossing is \(1/B\). A single cheap membership bit does not supply the crossing's index.

## One packet on an arbitrary input

Fix six abscissae, two distinct points per band. The difference between any two of the three extrapolated secants is an affine function of the interrogation point \(z\). For \(T\) prewritten probes of this difference, sort their positions. The sign string is all zero, all positive, all negative, or crosses once with either orientation. Include a zero shared by repeated probes at an exact crossing. The \(O(1+T)\) strings can be listed without evaluating any height. For the three pairs the product has \(O((1+T)^3)\) strings. Overcounting is harmless for a verified client. This argument applies to any six common heights and does not depend on a promise on the prime factors of \(n\).

The same polynomial bound on the number of strings holds for arbitrary prewritten compensated coefficient vectors on the six abscissae. They annihilate the constant and linear functions and span dimension at most four. Their signs are signs of homogeneous linear forms in at most four variables. Normalize a largest coordinate of a nonzero vector to \(+1\) or \(-1\), and include the zero vector separately. In each of at most eight charts the \(T\) rational planes cut a box of dimension at most three into \(O((1+T)^3)\) faces of all dimensions. Insert planes successively and count the lower-dimensional arrangements induced on each new plane, including the boundaries of the box. Incremental cell splitting and fixed-dimensional rational linear feasibility enumerate the strings, including ties, in polynomial bit work. This assumes a single common height vector. Each additional unknown packet must be charged, as must a client's ability to split using the list.

## One unknown crossing for two distinct prime bases

The adaptive recovery problem also simplifies on a good packet from the cited construction. Write \(D\) for its compact factored front, \(S=n/D\), and \(x=\ell/S\). The three secants in this event are genuine lines \(nD/e_i+S e_i x\), with \(e_i\mid nD\), separated slopes, and both physical operands smaller than \(n\). Put \(e_i=s_i d_i\) with \(s_i\mid D\) and \(d_i\mid n\); then \(1<d_i<n\). For any two of them
\[
                       z_{ij}=\frac{D^2}{s_i s_j d_i d_j}.        \tag{3}
\]
If \(n=pq\), at least two of the three \(d_i\)'s are the same prime \(r\). Guess the pair and enumerate the two front divisors. On a correct guess (3) gives \(r=D/\sqrt{s_i s_j z_{ij}}\). The crossings stay in a fixed compact subset of \((0,1)\), so a relative interval of width \(O(\rho)\) for \(z_{ij}\) gives one of width \(O(\rho)\) for \(r\); if necessary reflect it to the smaller native divisor. On the wide front the source theorem pays for bisection to \(\rho=n^{-1/4}\operatorname{poly}(\log n)\) from comparisons with normalized margin \(C n^{3/4}\). The resulting divisor windows cost polynomial bit work. If the two attached primes differ, (3) is already \(D^2/(s_i s_j n)\). One cannot assume in advance which guess supplies the physical unknown.

More generally suppose \(n=p^a q^b\) has two distinct prime bases. Extract perfect powers first. On the remaining input \((a,b)=1\). Write \(d_i=p^{r_i}q^{t_i}\). For at least one of the three pairs, with \(U=r_i+r_j,\ V=t_i+t_j\), one has \(bU-aV\ne0\). In fact if all three pair sums of \(br_i-at_i\) vanish, each individual integer vanishes. Primitivity of \((a,b)\) would then force each \((r_i,t_i)\) to be \(0\) or \((a,b)\), contradicting \(1<d_i<n\). Enumerate \(a,b,U,V=O(\log n)\), the front labels, and the choice of pair. For a correct guess put \(g=D^2/(s_i s_j z_{ij})\). Then
\[
                      p^{\,bU-aV}=g^b/n^V .
\]
Name \(p\) the smaller base. The relative error in the recovered \(p\) is \(O((\log n)\rho)\) for the stated small \(\rho\), since the nonzero integer exponent has magnitude at least one. Interval endpoints can be rounded outward with rational powers and integer root tests at polynomial precision. When \(a+b\ge3\) the short front gives \(\rho=n^{-1/4+1/200}\operatorname{poly}(\log n)\). Here \(p\le n^{1/3}\); the largest dyadic window-count coefficient \(2^{j-j^2/L}\) for \(2^j\le n^{1/3}\) is \(O(n^{2/9})\). This pays for the interval and the exponent loss. On every guess, including responses from an inaccurate packet, intersect the crossing bracket with its fixed positive compact range. Clip the smaller-base interval to \([2,n^{1/3}]\) in the short-front case, and to \([2,\sqrt n]\) after reflection in the wide case; skip empty intervals and enforce the public width and work caps. All proposed outputs are verified.

Thus on such inputs one may sample the six primes, choose just one of their three band pairs uniformly, and use adaptive queries on its four heights. Conditional on a packet satisfying the original simultaneous accuracy and true-line assumptions, the probability of choosing an informative pair is at least \(1/3\). Listing the front and exponent guesses costs polynomial work and needs no oracle. The requirement that remains is to locate that pair's crossing from the four heights at the stated accuracy on sufficiently many packets.

## A signed count on an arbitrary input

Write \(C=nD\) for a supplied factored front \(D\) coprime to \(n\). Orient each pair for \(C\ell_i\) by attaching the coprime prime tag \(\ell_i\) to the second side. At threshold \(T_i\) a divisor \(e\mid C\) contributes when \(C/e+\ell_i e\le T_i\). This is one interval \(I_i\) obtained by quadratic clipping. One may impose the two further bounds \(C/e<n\) and \(\ell_i e<n\) by interval intersection. Assume they are imposed or hold on every admitted pair. Any contributing \(e\mid C\) then exposes a proper native gcd.

For the four extrapolation coefficients \(c_i\) of a difference of two secants, form the public region
\[
                          \mathcal S=\{e:\sum_i c_i1_{I_i}(e)\ne0\}.
\]
For each divisor \(b\mid D\) search the intervals of \(\mathcal S/b\) for native divisors, reflecting through \(n/v\) above \(\sqrt n\). A genuine hit gives a verified factor; exhaustion proves the signed count zero by exchanging two finite sums. The same factor-or-zero rule holds if each sample count is replaced by its indicator of positivity. To prove the latter, remove zero coefficients. With four nonzero weights any proper nonempty zero mask consists of a cancelling pair and has a cancelling complement. Two distinct overlapping zero pairs would force all four magnitudes equal. Before common positive normalization the first two weights sum to \(1\), and the last two to \(-1\). Equal magnitudes would force \(z\) to be the midpoint of both pairs, impossible for disjoint bands. With at most three nonzero entries only the empty and full masks have weight zero. Thus the zero masks are closed under union. In the absence of a hit the union of all physical masks also has signed weight zero.

Integration over the level leaves a concrete sum to acquire. Set \(S=n/D\) and \(x=\ell/S\). For adjacent divisors \(e_j<e_{j+1}\) of \(C\), the lower envelope \(F(x)=\min_{e\mid C}(C/e+Sex)\) switches at \(t_j=D^2/(e_j e_{j+1})\). Comparing adjacent lines shows that each is active between its neighboring switches. In increasing \(x\) the slope jump is \(-S(e_{j+1}-e_j)\). Consequently
\[
                  \sum_i c_iF(x_i)=
                     -S\sum_j(e_{j+1}-e_j)\sum_i c_i(x_i-t_j)_+ .
\]
Indeed a piecewise-linear function is an affine function plus the sum of its slope jumps times the positive-part kernels. The affine term cancels. For \(x_1<x_2<z<x_3<x_4\) the inner kernel, regarded as a function of \(t_j\in[x_2,x_3]\), is a positive multiple of \(t_j-z\). Its support extends between the outer nodes. The single-level search has no established quarter bound across this full range of adjacent divisor gaps.

## Exact controls and open acquisition

The fixed balanced 239-bit input and its prime probes were compiled using public data. The three band pairs gave 334, 343 and 320 pieces, with 57, 60 and 55 distinct constant crossing values. For 45 pairs of nearby probes, the sign-change preimages comprised 3 through 232 candidate integers per test, 2,954 checks counting repetitions. Exact division found no native factor in any preimage and proved all 45 change indicators false. This did not determine the individual signs at the endpoints. At one central probe per band pair all eight sign vectors occurred across 279 consecutive integer runs. Independent grading with the actual primes gave \((+,+,-)\). The three active slopes in that grading were \(501239p,352495p,164021q\). Sixteen bins partitioned the entire virtual integer domain. Smaller fixtures checked 1,071 virtual signs and 51 physical responses independently and exercised equality and pure/mixed switches.

The replay package has separate public inputs, grading data, and manifest SHA-256 39b6582589e72cd00204401332c588a380dd4f4115f6f307433adc9ae8cd74f2. The all-input \(L_n[1/4,O(1)]\) target still requires an affordable source of informative signs on successive fresh probes, an affordable selection of the physical transcript, or a verified recovery algorithm that succeeds on one of a bounded list of compiled transcripts.
