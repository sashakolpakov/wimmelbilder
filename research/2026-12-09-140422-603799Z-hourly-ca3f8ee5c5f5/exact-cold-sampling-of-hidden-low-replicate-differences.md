# Exact sampling of replicate differences at a hidden low

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), and \(m\ge1\) be written in binary. Draw a uniform hidden unit \(u\bmod n\), then two conditionally independent \(J_1,J_2\) from the common normal high-digit law at equality power \(m\) and low \(u\). Its weights at \(J\) are \(\big|\sum_{z^2=1\bmod n^2}e_{n^2}((u+nJ)z)\big|^{2m}\), where \(e_b(x)=\exp(2\pi i x/b)\). We sample the full modular difference
\[
                           W=[\,2(J_1-J_2)\,]^{\rm signed}_n.
\]
One may reduce this output modulo any further written modulus. The signed representative is taken after subtraction modulo \(n\). Absolute positions, or subtraction in \(\mathbb Z\) of canonical lifts, are separate observables. [Two-replicate experiment and its factor-recovering powers](factoring-from-two-finite-temperature-replicates-at-a-hidden-low.md)

**Theorem.** An exact sampler on every such \(n,m\) costs
\[
       [1+\min\{n^{1/4},\,\sqrt n/m^{1/4}\}]
              \operatorname{poly}(L,\log(2m))                               \tag{1}
\]
in expected bit work. In particular the sampler takes polynomial expected work whenever \(m\ge n^2/\operatorname{poly}(L)\). There is a second algorithm for a supplied integer bound \(S\ge\sum_{D=p^e\parallel n}D^2\), where the sum runs over whole prime powers. If \(F(n)\) bounds the expected work of a verified full factorization, its expected work is
\[
       \operatorname{poly}(L,\log(2m),\log(2S))+
                      O(\min\{1,S/m\})F(n).                                 \tag{2}
\]
One may take \(S=n^2\), since the sum of squares of pairwise coprime integers at least three is at most the square of their product. On \(n=pq,\ p\le q\le Rp\) with distinct primes one may take \(S=\lceil(R+1)n\rceil\). Neither algorithm requires the number of prime bases.

## Quantiles that certify a zero contribution

At \(D=p^e\parallel n\), let \(P=n/D\) and let \(r\) be the least signed representative of \(2P^{-2}u\bmod D\). The different \(r\)'s are independent uniform signed units. Given \(r\), each local digit \(k\in[-(D-1)/2,(D-1)/2]\cap\mathbb Z\) has weight
\[
  R(k)=\left[\frac{\cos(\pi(k+r/D)/D)}{\cos(\pi r/D^2)}\right]^{2m}.
\]
Here \(R(0)=1\), and \(2(J_1-J_2)\equiv\sum_D P(k_{1,D}-k_{2,D})\bmod n\). Thus only the local differences are needed. Let \(Q\) be uniform on \([0,1)\) and take its quantile in the increasing list of signed units to select \(r\). Write \(y=\min(Q,1-Q)\), \(g=D-2|r|\), and \(\alpha=m/D^2\). The \(j\)-th site from the nearer endpoint has \(g\ge2j-1\), and \(j\ge\varphi(D)y\). Hence
\[
                         g/D\ge (2/3)y .
\]
These claims hold off quantile boundaries of probability zero. When \(\alpha\ge1\), integration of \(\tan z\ge z\) gives \(R(k)\le\exp[-\pi^2\alpha(k^2+2kr/D)]\). The two \(k=\pm1\) terms are each at most \(e^{-\pi^2\alpha g/D}\). The sum for \(|k|\ge2\) is at most \(2e^{-2\pi^2\alpha}/(1-e^{-4\pi^2\alpha})\). Since \(g/D\le1\), this proves
\[
            \Pr(k\ne0\mid Q)\le4e^{-\pi^2\alpha g/D}
                                    \le4e^{-\alpha y}.                      \tag{3}
\]

Conceptually order the components by increasing prime **base**. Assign independent uniform tapes \(Q_i,U_{i1},U_{i2}\) to positions \(i=1,\dots,L\), ignoring surplus positions. Given \(r_i\) from \(Q_i\), when \(m\ge D^2\) use \(U_{ij}\) for the \(j\)-th digit's inverse CDF, listing all nonzero signed sites in increasing order and putting zero last. Thus \(U_{ij}>\Pr(k\ne0\mid Q_i)\) forces that digit to zero. When \(m<D^2\), define its two digits from fresh independent tapes using the known-factor local sampler at \(r_i\). The \(U_{ij}\) at such positions take part in the public cutoff only.

Obtain dyadic lower bounds \(y_0,v_0\) satisfying
\[
 y_0\le\min_i\min(Q_i,1-Q_i)<2y_0,\qquad
 v_0\le\min_{i,j}U_{ij}<2v_0 .
\]
The first nonconstant binary prefix at an endpoint, or first 1 bit for a positive uniform, determines the corresponding dyadic range. Set \(A=4/(y_0v_0)\). If \(D\le\sqrt{m/A}\), then \(\alpha\ge A\) and (3) is bounded by \(4/(\alpha y_0)\le v_0\). Both digits at every such unknown component are exactly zero on these tapes.

Set \(H=\lceil n\sqrt{A/m}\rceil\), using integer square comparisons. Find all prime divisors through \(\min(H,\lfloor\sqrt n\rfloor)\), removing whole powers. If the search reaches \(\lfloor\sqrt n\rfloor\), the remaining cofactor is 1 or prime. Otherwise test whether the remainder is a prime power by integer root extraction and primality testing. If so, its base is also known. If at least two prime bases remain, each remaining whole power \(D\) satisfies \(n/D>H\) because there is another unseen prime base greater than \(H\). Thus all its digits vanish by (3). The known bases constitute the initial segment in the tape order. Compute their local differences from the very same tapes and use the modular sum above. Selection by the tapes changes which factors are sought, while the returned word is pointwise equal almost surely to the complete conceptual draw.

All prime divisors through \(Y\le\sqrt n\) can be found in \(O(\sqrt{Y}\operatorname{poly}(L))\) bit operations by the factorial-block method of Pollard and Strassen. Batched evaluation of the consecutive block products locates the first block with a nonunit product. Scan this block, remove the first prime divisor found with its full exponent and repeat. There are at most \(L\) restarts. Partial final blocks may be checked directly. [Detailed small-prime search](sampling-product-congruences-by-prime-size.md)

The two minima in the cutoff use independent groups of uniforms. For \(s\) independent uniforms, \(\Pr(\min U_i<x)\le sx\); the corresponding bound for distance from the nearer endpoint is \(2sx\). Integrating gives \(\mathbb E[(\min U_i)^{-1/4}]=O(s^{1/4})\), also for endpoint distance. Dyadic rounding changes this bound by a constant, giving \(\mathbb E A^{1/4}=O(\sqrt L)\). All fixed moments of the bit lengths of \(y_0,v_0\) are polynomial in \(L\), by the same tail bound. The search therefore has the expected cost in (1). Compute the capped integer cutoff first, so the search arithmetic itself uses only \(O(L)\)-bit integers.

## Recovering a digit from its original random tape

Given \(p,e\), the signed unit selected by \(Q_i\) follows by binary search, counting multiples of \(p\) in each integer prefix. A component with \(m<D^2\) always exceeds \(\sqrt{m/A}\) and must already have been identified. Its two fresh-tape draws use the shifted-cosine rejection sampler at the chosen signed unit. This costs polynomial expected work uniformly in the low and the binary power. [Exact local sampler and its bit guards](equality-powers-of-centered-digits-and-physical-differences.md#exact-full-draws-with-binary-exponent-and-known-factors)

For every other component \(\alpha\ge1\). To compute its CDF cuts to absolute error \(2^{-B}\), take \(s=B+C(L+1)\) for an absolute sufficiently large \(C\). Outside \(|k|\le 2+2\sqrt s\), each relative weight is at most \(\exp[-\pi^2\alpha(|k|^2-|k|)]\), so the whole omitted mass is at most \(D2^{-2s}\). Sum the retained weights in the requested prefix and in the full range, then divide by the latter sum, which includes \(R(0)=1\). Evaluating each retained relative weight to \(2^{-2s}\) uses polynomially many bits in \(s,L,\log(2m)\): every positive cosine is separated from zero by at least \(1/D^2\), and subtracting the modal log weight before exponentiating permits an absolute exponential cutoff. This takes polynomial work at each precision independently of the numerical grid size.

Use binary search on the CDF cuts, with refining precision whenever a cut comparison with \(U_{ij}\) remains undecided. At precision \(B\), the union of the \(O(D)\) true cut neighborhoods has measure \(O(D2^{-B})\) conditional on \(Q_i\). The \(Q_i\)-quantile of the signed unit has the same bound for its rational cuts. Starting at \(B=3L+10\) and increasing by one bit, this gives polynomial expected total work for every conceptual digit, even with \(O(\log D)\) binary search steps per refinement. Uniform bits already used for the cutoff are retained and extended. For the expected-cost bound, dominate the work of the adaptively needed inversions by doing every inversion on its original unrestricted tapes with the true factors supplied. Thus the ambiguity estimate never assumes uniforms conditional on having found a factor. This completes (1).

## Paying for full factorization with a bound on the sum of squares

For \(m<128S\), draw the full factorization and use the exact factored sampler. Its cost is covered by (2) with an absolute constant. For \(m\ge128S\), draw \(N_0\sim\operatorname{Poisson}(128S/m)\). If \(N_0=0\), return zero immediately. Otherwise factor \(n\) with independent randomness. For each of the \(N_0\) tickets assign exactly one label, giving \(D\) probability \(D^2/S\) and an unused label the remaining probability. Independent Poisson splitting means that the local open gates (at least one ticket at \(D\)) are independent and have probabilities
\[
               G_D=1-\exp(-128/\alpha),\qquad \alpha=m/D^2\ge128.
\]
This includes the conceptual gates on the empty branch. The probability of factoring is \(1-e^{-128S/m}\le128S/m\).

At a closed local gate return zero local difference. At an open one we need the mass of the original two-replicate law off the pair \((0,0)\), integrated over its own common local low. For a signed-unit quantile \(Q\), set
\[
 H_D(Q)=1-\Big(\sum_k R(k)\Big)^{-2},\quad
 b_D(Q)=\frac{32}{(1+\alpha\min(Q,1-Q))^2},\quad
 I_D=\int_0^1 b_D(q)\,dq=\frac{32}{1+\alpha/2}.
\]
The union bound and (3) give \(H_D(Q)\le8e^{-\alpha y}\le b_D(Q)\). Also \(I_D\le64/\alpha\le G_D\), using \(1-e^{-x}\ge x/2\) on \([0,1]\). Draw \(Q\) with density \(b_D/I_D\), and accept with probability
\[
                           \frac{H_D(Q)I_D}{G_D b_D(Q)} .
\]
On rejection return zero locally. On acceptance draw the two normal digits independently at this same \(Q\), restarting the pair until at least one digit is nonzero, and return their difference. Multiplying the gate, proposal density and acceptance gives exactly \(H_D(Q)\,dQ\). The repeat loop supplies the true pair conditional on this event. The complementary mass gives the pair \((0,0)\). Independence of the local gates and subsequent draws proves the exact modular law after multiplying by the respective \(P_D\)'s and summing. No hidden low has to be generated on an inactive component.

All probabilities here have finite-bit implementations. For the initial Poisson law the mean is at most one. Inverse CDF using \(\exp(-128S/m)\) and the factorial series costs polynomial expected work: at precision \(B\) truncate beyond \(O(B+1)\), where the tail is at most \(2^{-B}\), and guard the \(O(B+1)\) earlier cuts. The ticket probabilities are rational. The symmetric density for \(Q\) has a rational inverse on each half. If \(w\) is a fresh uniform, its sampled endpoint distance is \(y=w/(2+\alpha-\alpha w)\), with an independent fair choice of endpoint. The density is \(O(1+\alpha)\), so the rational-cut guard for determining \(r\) costs only \(O(\log(2m)+L)\) additional initial bits. The cold relative-weight sums above determine \(H_D(Q)\) to absolute precision. In the acceptance ratio \(G_D\gg1/m\) and \(b_D(Q)\gg(1+m)^{-2}\), so a lazy comparison with an independent uniform requires polynomial expected bit work, including evaluation of the smooth density on the retained \(Q\) tape.

At every fixed \(Q\) the known-factor digit sampler costs polynomial expected work uniformly in \(r\). The conditional repeat loop has expected cost at most that polynomial divided by \(H_D(Q)\), by renewal on independent pair trials. Its unconditional entry measure is exactly \(H_D(Q)\,dQ\). Integration cancels the divisor, giving polynomial expected sampling overhead per prime power, even if some conditional retry costs are large. This proves (2). [Uniform cost of the exact binary-power digit sampler](equality-powers-of-centered-digits-and-physical-differences.md#exact-full-draws-with-binary-exponent-and-known-factors)

At the factor-recovering power \(m\asymp L D_*^2\) of the companion result, \(D_*\) is the largest whole prime power. For balanced semiprimes \(m\asymp_R Ln\), (1) still charges a numerical power of \(n\), and (2) with the displayed balanced bound charges order \(F(n)/L\). The polynomial regime proved here therefore leaves the acquisition needed by that all-input receiver open. The partial-factorization cutoff, the cold-coordinate inversion and the sum-of-squares bound were developed in joint discussion.
