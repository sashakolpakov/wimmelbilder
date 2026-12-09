# Retaining the address and the signs of Fourier readings

Let \(N=pq\) be the product of distinct odd primes and \(J(x)=(x/N)\). Extend every character by zero on nonunits of its conductor. Choose three public offsets \(s_0,s_1,s_2\) with pairwise unit differences. A proper gcd in this test gives a factor. A fresh public setup names \(p\) by \(\chi_p(d)=1\), where \(J(d)=-1\). With probability exactly \(1/2\) the same setup gives **all nine signed readings**

\[
   (K,M_{ij}(K)),\qquad M_{ij}(K)=\chi_p(K+s_i)\chi_q(K+s_j),
   \qquad 0\le i,j<3,
\]

at an exactly uniform numerical \(K\bmod N\), repeatedly, in expected polynomial bit work in \(\log N\). The good setup event is unobserved. For \(a_{ij}=(s_i\bmod p,s_j\bmod q)\) in CRT coordinates, \(M_{ij}(K)=J(K+a_{ij})\). Under the unitary negative-exponent Fourier transform of \(J(x)e_N(-a_{ij}x)\), this sign is the coefficient at \(K\) divided by the known unit Gauss phase. Here \(e_N(x)=\exp(2\pi i x/N)\). The earlier two-anchor construction used one ratio. Three anchors require two ratios at the same address. [Two-anchor source](four-hidden-modulations-power-sampling.md) · [Primitive Gauss sums](https://kconrad.math.uconn.edu/blurbs/gradnumthy/Gauss-Jacobi-sums.pdf#page=17)

For offsets \(0,h,2h\), put \(a=(h\bmod p,0\bmod q)\) and \(G_h(k)=J(k+a)\). Entries \(M_{10}(K)\) and \(M_{21}(K)\) give **\(G_h(K)\) and \(G_h(K+h)\) for this one signal**. The displacement is specified before the draw. The absolute address comes with the draw. A single base setup on \(0,1,2\) also serves every unit \(h\) on the same named prime by taking \(K'=hK\) and multiplying every entry by \(J(h)\). Independent base draws give independent addresses. Reusing a base draw instead couples the addresses by that exact dilation. [Executable sampler](three-anchor-fourier-sampler.py)

An independently prescribed displacement \(\ell\) in this same signal usually entails four sites \(0,h,\ell,h+\ell\). Two other acquired laws describe the distinction. With \(h,\ell,h-\ell,h+\ell\) all units, a public elliptic orbit gives paired signs at numerical addresses on that orbit. Alternatively, a uniform midpoint gives all symmetric sign products at once, retaining the modular square of its address. Neither result supplies an arbitrary displacement on a uniform, fully indexed pair. [Elliptic-orbit law](fourier-paired-bin-elliptic-orbit.md) · [Squared-midpoint law](reflected-fourier-bin-pairs.md)

## What an individual reference reading exposes

Add the public Jacobi signal as a reference. Compare \(f_h+J\) and \(f_h-J\), where \(f_h(x)=J(x)e_N(-ax)\), and keep the branch label \(b=\pm1\). Send both branches through the same four cyclic filters. After summing over the four filter outputs, the power in branch \(b\) at \(k\) is proportional to

\[
    S(k)\,|G_h(k)+bJ(k)|^2,\qquad S(k)=\sum_{i=1}^4|A_i(k)|^2 .
\]

Here \(A_i\) is the filter transfer function. Without a reference, retaining the filter index \(i\) gives \(|A_i(k)|^2 |G_h(k)|^2\), which loses the sign. With the reference, the common \(S(k)\) cancels in the conditional branch law at every bright bin. On unit sites for both signs exactly one branch is bright. Its label is

\[
 D_h(k)=G_h(k)J(k)=\chi_p(k(k+h))\,\mathbf1_{q\nmid k}.
\]

If one sign is zero, the two branches have equal power. If both are zero, the bin is dark. Equivalently the difference of the two raw powers, divided by \(4S(k)\) in the displayed normalization, gives \(D_h(k)\) even at the zeros. The sampler supplies this **signed difference** at a uniform numerical \(K\) and at \(K+h\) on its common good setup. It computes from \(N\) the arithmetic outcomes in this specific reference experiment. The reference is an extra measurement choice. [Original four-filter near-flat bound](paired-frequency-readings-and-cyclic-masks.md#what-a-near-flat-scan-preserves-at-arbitrary-cyclic-lengths)

The signed difference isolates a factor-bearing period. In the normalized Fourier **power distribution of \(D_h\)**, the probability of drawing a frequency \(\xi\) whose gcd with \(N\) is proper is exactly

\[
  1-\frac1q-\frac{1-2/q}{p(p-2)}.
\]

Indeed the \(p\)-component has sum \(-1\) and squared norm \(p-2\), so its zero-frequency mass is \(1/[p(p-2)]\). The \(q\)-component has sum and squared norm \(q-1\), so its zero-frequency mass is \(1-1/q\). CRT makes the two local power draws independent. Exactly one zero coordinate gives a proper gcd. A uniform signed sample of \(D_h\) and a numerical draw from its Fourier power have different laws. The second operation would factor with the stated probability.

There is also a paid simulation of a paired power experiment. Define its joint law on \(k,b,c\) to be proportional to the product of the branch powers at \(k,b\) and \(k+h,c\). This definition selects matched addresses from the outset. From a uniform signed record, propose independent fair \(b,c\) and accept with probability

\[
 |G_h(k)+bJ(k)|^2 |G_h(k+h)+cJ(k+h)|^2/16 .
\]

The acceptance per proposed record on a good setup is \((q-2)(4p-7)/(16N)\). Summing the branches gives the \(q\)-site count \(q-2\), and the four products of \(p\)-unit indicators sum to \(4p-7\). Conditional on acceptance the resulting law omits only \(S(k)S(k+h)\). If \(1-\epsilon_N\le S(k)/(4N)\le1+\epsilon_N\) uniformly, including those factors changes total variation by at most \(((1+\epsilon_N)/(1-\epsilon_N))^2-1\). The original bound makes the cumulative difference \(o(1)\) across \(L_N[1/4,O(1)]\) fresh records. Sampling the four filter indices individually would require their relative powers. The executable's --reference-gap option draws this paired law before the filter reweighting and reports both numerical addresses and both reference-arm labels.

For this reference experiment the signed branch product, averaged *without* its address and before applying \(S\), has the exact mean

\[
    \mathbb E[bc]=-\frac{4(1+\chi_p(-1))}{4p-7}.
\]

The \(p\)-sum in the numerator is \(\sum_x\chi_p(x)\chi_p(x+h)^2\chi_p(x+2h)=-1-\chi_p(-1)\). Both numerator and denominator have the same \(q-2\) factor. This gap statistic has magnitude at most \(8/(4p-7)\). The matched addresses above therefore do not yield the order-one cosine in the fixed-bin decoder merely by multiplying and averaging the two branch labels. [Required decoder statistic](fixed-bin-factor-bit-readings.md#two-translated-bin-readings-suffice-at-a-random-address)

## Why the sampler is uniform

Write \(c=(s_2-s_1,s_0-s_2,s_1-s_0)\). Both \(\sum c_i\) and \(\sum c_i s_i\) vanish. The base conic \(\sum c_i X_i^2=0\) contains the point \(P=(1,1,1)\). Choose a denominator index \(t\) uniformly in \(\{0,1,2\}\). Its chart will own \(K\) exactly when \(t\) is the first index for which \(K+s_t\) is a unit. Such an index always exists since each prime can exclude at most one of the three.

Use the existing sampled norm construction in the free quadratic tower with radicands \(-1,c_0,c_1,c_2\), drawing a norm \(d\) of Jacobi sign \(-1\). Adjoin \(\sqrt d\) and draw a second norm \(e\) of Jacobi sign \(+1\). Retain the two norm inputs. Locally each unit norm is uniform because the algebra splits as a product of finite fields with surjective unit norms. On the probability-\(1/2\) good event \(e\) is a nonsquare at both primes. The masks \(1,d,e,de\) then represent all four CRT squareclasses. Small-factor screening through 128 and the original norm sampler pay for setup. [Norm construction and relative norm certificates](uniform-paired-character-readings.md)

The denominator coordinate has mask \(A_t=1\). Choose independent uniform masks for the other two coordinates. The program maps the base conic invertibly to \(\sum c_i A_i X_i^2=0\). For one coefficient twist by \(\sigma\in\{d,e\}\), let \(b,c\) be the two complementary coefficients. A retained relative norm gives \(r^2+bcv^2=\sigma\). Indeed \(-bc\) is a formal monomial radicand times a known square, using the earlier \(d\) in the tower when twisting by \(e\). The transformation on the complementary coordinates is

\[
 (Y,Z)\longmapsto(rY-cvZ,bvY+rZ).
\]

It multiplies \(bY^2+cZ^2\) by \(\sigma\) and has unit determinant \(\sigma\). Keeping the other coordinate fixed gives the single-coefficient twist. To twist two coefficients together, twist their complement first and then multiply that complementary coordinate by \(\sigma\). This gives the desired form since its value on the new vector is \(\sigma\) times the intermediate form value. Perform the \(d\) and \(e\) operations in that order.

For raw residues \(u,v\), take \(W=(u,v,0)\) and the base projective point \(Q(W)P-2B(P,W)W\), with \(B\) the bilinear form of \(Q(X)=\sum c_i X_i^2\). Over either prime, each projective line through \(P\) meets the conic in one further point counted with multiplicity, with the tangent giving \(P\) itself. The line direction in the plane \(X_2=0\) is unique. Hence each pair of local projective points has exactly \(\varphi(N)\) raw preimages, before or after the invertible twists. Directions vanishing locally cannot give an accepted denominator.

Require the transformed \(X_t\) to be a unit. For the remaining indices \(i,j\), set \(x_i=A_i(X_i/X_t)^2\) and likewise for \(j\). The conic relation is the line on which

\[
 x_i=(K+s_i)/(K+s_t),\qquad x_j=(K+s_j)/(K+s_t).
\]

Require \(x_i-1\) to be a unit, recover \(K=(s_i-s_t)/(x_i-1)-s_t\), and enforce chart ownership. At a fixed owned \(K\), each of the two ratios has, summed across its four masks, four square-root preimages. This count includes zeros by CRT. All 16 ordered mask-root choices thus give the same combined mass at every \(K\). Each trial assigns it \(\varphi(N)/(3N^2)\), for total acceptance \(\varphi(N)/(3N)\). Redraw the chart, both masks and both raw residues after rejection.

On the other setup event the density relative to that raw mass is \(1+u_0u_1+u_0u_2+u_1u_2\), where \(u_i=\chi_p(K+s_i)\). In fact the two mask factors for an owned bin are \(1+u_i u_t,1+u_j u_t\), and \(u_t^2=1\). Each off-diagonal pair has complete local sum \(-1\), by the bijection \(z\mapsto(z+s_i)/(z+s_j)\) off its pole. The bad-mode total acceptance is \(\varphi(N)(1-3/p)/(3N)\). Both costs are bounded after the small-prime screen.

On the good setup, for a unit ratio \(x=A z^2\) the mask gives its two local signs. If \(x=0\bmod N\), both vanish. A proper nonunit gives the factors, permitting both signs to be evaluated in the comparison process. Multiplying the \(p\)-ratio at \(i\), the \(q\)-ratio at \(j\), and \(J(K+s_t)\) gives \(M_{ij}(K)\). An implementation may return a verified divisor immediately. All distribution claims describe the process that continues through these optional exits.

The program caps a call at 1,000 raw trials by default and reports a timeout explicitly. On a good setup every accepted trial has the same bin law, including when conditioned on a return within the cap. Retrying a timeout on the same setup recovers the uncapped geometric law. To use all nine readings for a fixed complex coefficient matrix \(C\), score a draw by \(|\sum C_{ij}M_{ij}|^2/(9\|C\|_F^2)\). This lies in \([0,1]\). For nonzero \(C\), its mean is at least \((1-3/p)(1-3/q)/9\), since the two local three-column Gram matrices are \(I-\mathbf1\mathbf1^{\mathsf T}/p\) and \(I-\mathbf1\mathbf1^{\mathsf T}/q\). Thus rejection supplies a numerical bin with the normalized power law of the chosen superposition on the same good setup. One record can also score several coefficient matrices, in which case their scores share the same bin.

## Bounded tests without guessing the setup

There is also a direct unbiased estimate for **any** specified real score \(F(K,M(K))\in[-1,1]\) on one fresh record. It works for any existing naming unit \(d\) and arbitrary triples with unit differences, even when the next triple is selected using prior estimates. It uses one raw uniform address and three independent unrestricted square draws. It does not require the auxiliary \(e\).

At a given \(k\), if a proper nonunit is discovered, use the known factors and put the score entirely in a constant term \(b_0(k)\). Otherwise ignore a globally zero anchor's row and column, which are zero, and select a unit anchor \(t\). The matrix is determined by at most two bits \(r_i=\chi_p((k+s_i)/(k+s_t))\), since the other prime's sign of a unit ratio is its Jacobi symbol times the first prime's sign. Evaluate \(F\) for each candidate pair of bits and take its Walsh expansion. Each nonconstant monomial is the local character of a **single ratio**: the product of the two bits is \(\chi_p((k+s_i)/(k+s_j))\). A ratio and its inverse have the same sign. Thus, with coefficients of magnitude at most one and with unused coefficients zero,

\[
 F(k,M(k))=b_0(k)+\sum_{i<j}b_{ij}(k)\,\chi_p((k+s_i)/(k+s_j)).
\]

Use each ratio term only where both endpoint anchors are units. The coefficient computation uses four calls to the public score at most.

For the raw uniform \(K_0\), score \(b_0(K_0)-\sum_{i<j}b_{ij}(K_0)\). For each pair draw independently \(X=d^B R^2\), with a fair bit \(B\) and unrestricted uniform \(R\bmod N\). Its mass at \(x\) is \((1+\chi_p(x))/N\), including at the zeros. If \(X,X-1\) are units, add \(b_{ij}((s_i-s_j)/(X-1)-s_j)\), otherwise add zero. The fractional linear map is bijective onto the two-unit domain. Its constant mass restores the subtracted baseline and its character mass supplies the required monomial. The resulting sum has exactly the desired expectation and absolute value at most seven. At most 16 evaluations of the supplied score are needed across four addresses. Independent repetitions therefore price an additive error \(\epsilon\) at \(O(\epsilon^{-2}\log(1/\delta))\) records for failure probability \(\delta\). The executable exposes this operation as bounded_score_estimate. The good-setup requirement applies to drawing the simultaneous labels themselves.

## How much the signed examples identify

Even one entry of each fresh good-setup record gives \(K,G_h(K)=J(K+a)\). The address carries essential information. For any finite list of public offsets, the unconditional law of the signs alone, \( (J(K+a+t_i))_i\), is identical for every shift \(a\), by translating the uniform \(K\). Retaining \(K\) changes the conclusion.

For a candidate shift \(b\ne a\), let \(g=\gcd(b-a,N)\). The exact probability that \(J(K+a)=J(K+b)\) is

\[
 \begin{cases}
 ((p-2)(q-2)+5)/(2N), &g=1,\\
 1/p+(1-1/p)(q-3)/(2q),&g=p,\\
 1/q+(1-1/q)(p-3)/(2p),&g=q .
 \end{cases}
\]

In the first case, there are two common zeros, \((p-2)(q-2)\) simultaneously nonzero sites, and complete product sum \((-1)(-1)=1\). In the second, all addresses vanishing at the shared \(p\)-coordinate agree. At each remaining \(p\)-coordinate exactly \((q-3)/2\) of the \(q\) sites agree, by the two-shift prime correlation. The third case interchanges the primes. Every wrong candidate therefore survives one record with probability at most \(2/3\). The chance any wrong candidate survives \(m\) independent records is at most \((N-1)(2/3)^m\). In particular \(O(\log N+\log(1/\delta))\) records identify the shift with probability \(1-\delta\) on the good setup. The singleton argument already uses all the needed information from one signed entry. The extra entries give simultaneous scores and paired readings.

The explicit decoder scans the \(N\) shifts and checks the samples against each public \(J(K+b)\). For a unit \(h\), the true \(a\) gives \(\gcd(a,N)=q\). Thus acquisition and sample size are polynomial in \(\log N\), while this particular search still costs \(O(Nm\,\operatorname{poly}(\log N))\). The result concerns classical random examples. The known quantum hidden-shift algorithm uses coherent queries. [Van Dam, Hallgren and Ip](https://www.cse.psu.edu/~sjh26/shift.pdf)

One entirely public attempt at a faster decoder makes the cost visible. A unit frequency \(v\) has \(D_v=\sum_k J(k)e_N(vk)\), a publicly determined Gauss sum of magnitude \(\sqrt N\). The matched linear statistic

\[
   Z_v=N G_h(K)e_N(vK)/D_v
\]

has mean \(e_N(-va)\) and exact complex variance \(\varphi(N)-1\), since \(K+a\) is a unit with probability \(\varphi(N)/N\). At independent draws its sample mean has variance \((\varphi(N)-1)/m\). A constant-accuracy mean-square guarantee through this estimator costs order \(N\) readings. That invoice concerns this estimator alone. Finding the shift from the indexed sign records within \(L_N[1/4,O(1)]\), or acquiring the fixed-bin signs for the named-prime strip, remains open. [Fixed-bin bit decoder](fixed-bin-factor-bit-readings.md)

## Keeping part of the address

There is an explicit comparison when the observer records a coarse address together with the two individual signs. Let \(\ell\) be a unit. The true record contains \(K,J(K+a),J(K+a+\ell)\). For comparison, draw independent uniform \(K,Z\) and return \(K,J(Z),J(Z+\ell)\). These experiments have exactly the same marginal sign packet.

Suppose the address is reported only as one of \(B\) public cells, each a cyclic interval or a cyclic arithmetic progression with a unit step. Write \(\gamma=1/p+1/q\). The total variation between the two reported laws is bounded by

\[
   \frac{6B(2+\log N)}{\sqrt N}+8\gamma .
\]

To see this, fix any event in the reported record. At each \(k\) expand its indicator on the two unit-site signs in the basis \(1,S_1,S_2,S_1S_2\). Each coefficient \(w(k)\) has magnitude at most one and is constant on each cell. Extend this multi-affine polynomial to zero signs by averaging over the missing signs. In each experiment the extension can change the mean by at most \(2\gamma\), since a zero in either symbol requires a prime divisor of one of the two sites. Even allowing arbitrary scores in \([-1,1]\) gives at most \(8\gamma\) total error in comparing the two experiments.

With normalized additive Fourier coefficients, each cell indicator has Fourier absolute sum at most \(2+\log N\), by the geometric series, the bound \(1/|\sin(\pi r/N)|\le N/(2r)\) for \(1\le r\le N/2\), and permutation of frequencies by a unit step. Therefore \(\sum_v|\widehat w(v)|\le B(2+\log N)\). The two single-sign spectra are bounded in magnitude by \(1/\sqrt N\). The product spectrum is bounded by \(4/\sqrt N\), uniformly in the shift. Indeed \(J(x)J(x+\ell)\) splits by CRT. At a prime \(r\) its unnormalized zero-frequency sum is \(-1\), and its nonzero-frequency sum has magnitude at most \(2\sqrt r\). The latter follows by parametrizing \(z^2=x(x+\ell)\) by \(2x+\ell-2z=t\), \(2x+\ell+2z=\ell^2/t\), then applying the Kloosterman bound. The zero-frequency term of each weighted comparison cancels against the independent experiment. Summing the three bounds proves the estimate. [Local character-sum calculation](dilated-conic-correlation-and-character-test.md) · [Weil bound, Theorem 1](https://www.renyi.hu/~gharcos/weil.pdf#page=1)

On odd \(N\), the ordinary residues of the integer representative of \(K\) modulo \(2^b\) form such a partition with at most \(2^b\) cells. On balanced inputs, retaining \(O((\log N)^{1/4}(\log\log N)^{3/4})\) low address bits plus the two signs therefore gives total variation \(N^{-1/2+o(1)}\). The bound persists over \(L_N[1/4,O(1)]\) fresh draws by conditional coupling and a union bound, including when each partition and lag is chosen from the reported history and satisfies the same limits. Keeping the full address or choosing an irregular address score such as \(J(K+b)\) uses different information.

## Checks

The sampler's self-test counted every raw direction in 192 local conic and mask cases, then checked all nine signs on 26,880 accepted tapes modulo 35 covering both prime orientations and every bin. It also checked 6,720 reference-branch weights across 48 orientations and gap choices. Exhaustive integration of the bounded-score code gave \(-1/7\) for one naming and \(-11/70\) for the other, in each auxiliary setup mode. Independent enumeration checked 656 wrong-shift counts against the three formulas above and 15 unit-frequency mean/variance pairs against the Gauss calculation. Direct transforms verified the proper-gcd power formula for \(D_h\) on 24 small cases.

A small end-to-end check used \(N=17947\), offsets \(0,1,2\), Python random seed 560521, and immediate exit on any proper gcd during sampling. Each record kept both adjacent signs. Scanning all candidate shifts left respectively 4,354, 1,056, 266, 54, 11, 3 and 1 candidates after seven records. The survivor was \(3014\), with \(\gcd(3014,17947)=137\). This run used its first setup without testing its mode, and reached the shift check before any sampler factor exit. The scan accounts for the dominant work in this example.
