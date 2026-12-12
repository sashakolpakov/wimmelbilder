# Two unit-row bins with a bounded rotation at any prescribed address

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6, with least prime \(p\), \(q=n/p\) and \(s=(p-1)/2\). Supply \(C\ge n\) such that \(m=nC\) has the same least prime, and prescribe any integer \(0\le v<C\). Use the common-rank divisor gaps at address \(m-1\) on \(m,3m\), and the physical forms \(A=[3x-y]_m,\ B=[n(x-y)]_m\). The address condition is \(B=nv\). The broad-probability study introduced the unit-row sampler and a receiver from differences of neighboring rows at one rank. Here we sample **two** rows at their actual common rank for each of two choices of their relative multiplier. The golden-ratio choice works for every address with a fixed carrier; a continued fraction at the supplied address gives nearly aligned rows. [Single-row sampler and neighboring-row bit receiver](https://github.com/sashakolpakov/wimmelbilder/blob/1f4aae3c42b8ce78497a709e948263b3d288360b/research/2026-12-12-163637-386030Z-hourly-d29f5dcba31c/two-broad-probabilities-of-common-rank-divisor-gap-sites.md).

At fixed \(v\) the physical law is
\[
 A=[p(v+Cj)+2W]_m,\qquad
 j\sim{\rm Unif}\{0,\ldots,q-1\},\qquad W=I-J,
\]
where \(I,J\) are independent uniform integers on \([0,s-1),[0,s)\), and \(j\) is independent of both. For any signed \(k\) coprime to \(n\), and any written integer \(c\), put
\[
       \theta=[kA]_m/m,\qquad
       \theta'=[(k+nc)A]_m/m
              =\{\theta+c(pv+2W)/C\}.                             \tag{1}
\]
Conditional on \(W\), the first angle is a translate of a uniform \(q\)-point grid since \(k\) permutes the windings modulo \(q\). Both output bins refer to the same \(j,W\).

## A fixed pair at every address

Set \(\alpha=(\sqrt5-1)/2\), and let \(c=\operatorname{round}(C\alpha/2)+u\), with \(u\) a supplied integer. Given a written canonical interval partition for each row in (1), there is an exact all-input sampler for the two labels. Its expected bit work is bounded by a polynomial in the written lengths and numbers of bins times
\[
                         1+\frac{(1+|u|)n}{C}.                    \tag{2}
\]
Thus \(u=0\) and \(u=1\) give two individual high-carrier pair samplers at every \(v\). They have the low Fourier relation \((k+nc)-k=nc\); their proof uses cancellation of its harmonics after averaging \(W\). Exact generation of the two bins uses a public reference with independent uniform angles.

Here is a uniform discrepancy bound. For every consecutive block of \(N\) integers and any circle interval, the number of phases \(j\alpha\) inside the interval differs from \(N\) times its length by at most \(16(\operatorname{bitlen}(N)+1)\). For a Fibonacci denominator \(F\) of \(\alpha\), its convergent \(a/F\) is reduced and \(|\alpha-a/F|\le F^{-2}\); this follows from the continued fraction with all partial quotients equal to one, or from the Fibonacci recurrence. In a block of \(F\) consecutive integers, absorb its initial phase as a translation. Each remaining angle is within \(1/F\) of its translated regular-grid point. At most three such grid points lie within \(1/F\) of either endpoint, and the regular-grid count differs from its interval length times \(F\) by at most one. Eight bounds the error for one block. Greedily subtracting the largest Fibonacci number decomposes \(N\) into at most \(2(\operatorname{bitlen}(N)+1)\) such blocks, since every second Fibonacci denominator at least doubles. Both the bound and the argument are uniform in the initial phase.

Take \(N=s-1\ge p/5\) and fix \(J\). The varying phase in \(\theta'-\theta\) is \((2c/C)I\) plus a translation. Its distance from the rotation by \(\alpha I\) is at most \((1+2|u|)N/C\). Expanding or contracting a circle interval by this amount at both ends bounds the discrepancy of \(\theta'-\theta\) from Haar by
\[
 D_0=\frac{16(\operatorname{bitlen}(N)+1)}{N}
               +\frac{2(1+2|u|)N}{C}.                            \tag{3}
\]
Averaging over \(J\) preserves the bound. The initial translation, even at an adversarially prescribed \(v\), has no effect.

For any pair of canonical intervals \(R,S\), at fixed \(W\) the first grid must lie in \(R\cap(S-\Delta)\), with \(\Delta=c(pv+2W)/C\bmod1\). This is a union of at most two intervals, so replacing the \(q\)-grid by one uniform angle costs at most \(2/q\). For each value of that uniform angle in \(R\), (3) compares \(\Delta\in S-\theta\) with the length of \(S\). It follows that the joint box mass is within \(2/q+D_0\) of \(|R||S|\). In lexicographic bin order a cumulative boundary consists of a first-coordinate prefix and at most one additional box, so its discrepancy is at most \(3/q+D_0\).

Draw one uniform binary ticket, with an initial enclosure of width at most \(1/(128n(K+1))\) for \(K\) bin pairs. At dyadic \(H=4,8,\ldots\), test new integers in ascending order through \(\min(H,\lfloor\sqrt n\rfloor)\) for divisibility. On a miss, \(p>H\). In (3) and in the prefix bound one can then use the explicit majorant
\[
 \frac{180(\operatorname{bitlen}(H)+1)}{H}
       +\frac{3(1+2|u|)(\lfloor\sqrt n\rfloor+1)}{C}.
\]
Indeed \(q\ge p\) and \((\operatorname{bitlen}(p)+1)/p\le 2(\operatorname{bitlen}(H)+1)/H\). A ticket enclosure farther from every independent-reference cumulative boundary than this majorant determines the exact pair of bins. Otherwise advance the height.

If the first native divisor \(p\) appears, compute the actual masses on the original ticket. For each of the fewer than \(p\) possible offsets \(w\) use multiplicity \(\min(s-1,s-2-w)-\max(0,-w)+1\). The physical first-row residues are precisely the class of \(k(pv+2w)\bmod pC\) in \([0,m)\). Intersect its first bin with the second bin translated by \(-nc(pv+2w)\bmod m\); split at zero and count its progression points by two integer ceilings per interval. Sum, divide by \(q s(s-1)\), and finish the retained ticket at the exact rational boundaries. This is polynomial written work per offset. Refinement at a true boundary has geometric unconditional tail in the number of extra bits.

To reach a dyadic height \(H\) the initial ticket must have approached a preceding boundary within \(O((1+\log H)/H+(1+|u|)\sqrt n/C)\), plus its enclosure width. There are fewer than \(K\) boundaries. Multiplying by stage cost \(O(H)\) and summing up to \(H\le 2p\) gives polynomial work times (2). The \(O(p)\)-offset repair is incurred on the same last-stage event. This proves an expected bound on all inputs, including repeated factors; a single repair can take numerical \(p\) work.

## A pair selected for its address

There is also an exact sampler targeting strong positive dependence. Write \(H_0=\lceil\sqrt C\rceil\). Continued fractions of the written rational \(v/C\) give a public \(1\le c\le H_0\) with \(|cv|_C\le H_0\), where \(|z|_C\) is circular distance from zero modulo \(C\). Take the last convergent with denominator at most \(H_0\); if the rational is reached, the remainder is zero, and otherwise the next denominator exceeds \(H_0\), giving \(\|cv/C\|<1/H_0\). Computation is by the Euclidean algorithm.

The displacement in (1) is now within \(2pH_0/C\) of zero, uniformly over \(W\). Couple the first angle to a uniform \(Z\) by taking
\[
        \theta=\frac{\lfloor qZ\rfloor+[k(pv+2W)]_{pC}/(pC)}q.
\]
Compare both reference bins at that **same** \(Z\). Away from a collar of radius \(1/\lfloor\sqrt n\rfloor+2\lceil\sqrt n\rceil H_0/C\) around both sets of cuts, including zero, these are the true two bins. On the collar find \(p\), draw \(W\) independently, and use the retained \(Z\) to compute the actual pair via (1). A finite initial ticket enclosure and the usual refinement for \(\lfloor qZ\rfloor\) suffice. The expected work is polynomial in the written data times \(1+n/\sqrt C\); it is polynomial at \(C=n^2\) for every prescribed address. This sampler chooses its carrier **after** the address is known. At \(v\) near a dyadic target it supplies an almost aligned pair, while the fixed unit difference below carries the bit.

## Two neighboring high carriers

The high rows with coefficients \(1+nc\) and \(1+n(c+1)\), \(c=\operatorname{round}(C\alpha/2)\), are each covered with the base row by the first theorem. Requesting just their two eight-bin labels **at the same rank as each other** is a stronger observation. Subtracting their numerical bin midpoints gives a circular approximation to \(A/C=(pv+2W)/C\bmod1\) within \(1/8\). With \(v\) nearest to \(C/2^j\), the last angle lies within \(3\sqrt n/(2C)\) of \(p/2^j\bmod1\). Thus for \(C=n\) and \(n>144\), or for \(C=n^2\) and all the stated inputs, the total error is less than \(1/4\). The two possible next phases given the preceding \(j-1\) binary digits are a half turn apart. The nearer one recovers the next digit for every admissible response. The prescribed list of \(j\)'s through \(\operatorname{bitlen}(\lfloor\sqrt n\rfloor)\) is nonadaptive. This applies the neighboring-row receiver to two rows whose respective joints with the base are already priced. Independent calls to those two samplers use different ranks.

## Exact controls

The standard-library suite compared 1,890 complete conditional bin masses against a separate enumeration of \(I,J\) and the physical winding at small native inputs. All 210 retained small tickets used the exact repair. At a 239-bit balanced input, eight fresh calls used the public discrepancy test and were also certified against its known-prime bound. Their combined scan made 6,324,192 trial divisions; one call accounted for 4,194,300. The small and large controls exercise different parts of the same algorithm. Further checks cover 1,560 finite Fibonacci-block counts and 548 neighboring-row digit comparisons on the larger pad, giving 24 reconstructed factor sequences across six fixtures including repetitions.

The adaptive implementation separately checked all 25,805 prescribed addresses on five small inputs. Its 200 graded common-ticket calls comprised 34 public clearances and 166 repairs, and another 32 calls at a 239-bit native input cleared without invoking the native search. Finally, at the stronger pad \(C=n\), the neighboring-row receiver passed 2,122 exhaustive small fibers and 2,032 sampled fibers over 144 binary centers. These receiver controls use grading factors to generate the requested joint row labels. They do not supply those labels on an unfactored input.
