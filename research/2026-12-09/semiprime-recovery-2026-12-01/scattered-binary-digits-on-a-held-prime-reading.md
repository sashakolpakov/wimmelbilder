# Prescribing scattered digits while preserving an arithmetic record

Fix \(N=pq\) for distinct odd primes. Hold an arbitrary unit \(x\bmod N\) and two previously acquired pivot primes \(c_1,c_2\) from a good two-tag table. One can produce a factored representative \(V=cW\equiv x\bmod N\) with a specified binary prefix, odd suffix, and \(r\) additional bits in **arbitrary distinct interior positions**. Here \(c\in\{1,c_1,c_2\}\) and \(W\) is prime. At the bit lengths specified below, the construction costs \(O(F)\) expected primality tests on \(F+1\) bits. All requests may depend on the held record and bank. A supplied conductor label at \(x\) gives that label at \(W\) by multiplying by the known label at \(c\).

For comparison, consider a fresh uniform prime in a chosen prefix and suffix cell. A decision tree that reads at most \(r\) more binary digits, choosing the next position from the answers so far, gains at most \(O(2^{r-U})\) absolute tag correlation over the best of the four existing suffix masks. The comparison uses the same bit-length condition as the construction. These are distinct sampling laws. The former allows deliberate control of a reading, and the latter quantifies what an observation of naturally selected digits reveals.

Prescribed digits of primes have an extensive literature. Bourgain obtains asymptotics with a positive proportion of prescribed positions in an ambient binary interval. Here the required additional conditions are a fixed input residue at a growing odd modulus, the multiplier \(c\) on the constrained digits, and uniform expected cost in that residue. We use the established input-record construction and two classical prime estimates. [Bourgain](https://arxiv.org/abs/1307.0398) · [Held-record sampler](prime-readings-that-preserve-the-original-record.md) · [Fresh prime law](labeled-primes-with-prescribed-binary-digits.md)

## Sizes and the prime estimate

Write \(M=2^b,\ b\ge3,\ Q=NM\). The pivots are \(1\bmod M\), coprime to \(N\), and their two tag vectors are linearly independent. Let \(B\) bound their bit lengths, \(H\ge N\) be the existing candidate bound, and \(g\) be the prefix length immediately after the leading one. Use a common shell \([2^F,2^{F+1})\). Choose the integer
\[
 U=64\left(B+g+\lceil\log_2(2QH)\rceil
               +(r+10)\lceil\log_2(4F+16)\rceil+10\right)
\]
and an integer \(F\) sufficiently large that
\[
 16^{r+1} U\le t_*=\lfloor\eta\sqrt F\rfloor,\qquad
 F\ge 4(B+1)+C(\lceil\log_2(2QH)\rceil+g+1)^3.
 \tag{1}
\]
Here \(C\) is sufficiently large and \(\eta>0\) is sufficiently small, both absolute. The same choices work on shortening any request to at most \(r\) positions. One can double \(F\) until the inequalities hold. If \(B,b,g,\log H\) are polynomial in \(\log N\) and \(r=O(q_N)\), with \(q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), then an \(F=\exp(O(q_N))\) suffices. For example \(\log F=O(r+\log(2+B+g+\log(2QH)))\) suffices with large absolute multipliers and an additive constant. Thus polynomial bit work in \(F\) is within the stated quarter budget.

Let the untrimmed prefix interval be \([A,A+D)\), \(D=2^{F-g}\), and \(a\bmod M\) the requested odd suffix. For a given \(c\), count primes \(W\) with \(cW\) in this interval and in the specified interior-bit cell, \(W\equiv x/c\bmod N,\ W\equiv a/c\bmod M\). We claim that **some pivot choice** has at least
\[
             \gg \frac{2^{-r}D}{c\,\varphi(Q) F}
 \tag{2}
\]
such primes. Each prime being counted exceeds \(H\). No knowledge of which pivot works enters the sampler.

Number positions below the leading bit by their depth \(F-i\), where the bit of weight \(2^i\) has index \(i\). Among the \(r+1\) disjoint bands \([16^jU,16^{j+1}U)\), \(0\le j\le r\), choose one with no prescribed interior position. Denote its lower endpoint by \(u\). The bits of depth \(<u\) are constant on aligned intervals of length \(2^{F-u}\). The prefix is a union of such intervals since \(u>g\). If \(r_h\) high bits are prescribed, the intervals meeting them have total length exactly \(2^{-r_h}D\), and there are at most \(2^u\) of them. Each remaining bit has depth \(\ge16u\). Let \(r_l=r-r_h\) and \(P(v)\in\{0,1\}\) be the indicator of these remaining prescriptions. Its period divides \(2^{F-16u+1}\).

Set \(t=16u\). Average \(P\) on residue classes modulo \(2^t\) in a common dyadic period to obtain \(P_0\). This is exactly its Fourier projection onto frequencies of reduced denominator at most \(2^t\). It takes values in \([0,1]\). Its mean over any class \(v\equiv a\bmod M\), sampled uniformly in a common dyadic period, equals \(2^{-r_l}\), since all interior positions are distinct from the suffix. For \(W\) in any retained high interval divided by \(c\), count the weight \(P_0(cW)\) using the **common modulus** \(N2^{t_*}\). Multiplication by odd \(c\) permutes the dyadic subclasses. Thus after summing over compatible dyadic residues the ordinary main term is
\[
     \frac{2^{-r_l}}{\varphi(Q)}\int_{\mathcal J}\frac{dy}{\log y},
\]
where \(\mathcal J\) is the interval in \(W\). If there is an exceptional character, its dyadic component factors modulo 8 and thus has the same value on every subclass of \(a/c\bmod M\). Its odd component is one nontrivial word in the two tags, since real dyadic characters alone have no exceptional real zero. By independence of the two pivot vectors, for at least one \(c\) the full character evaluated on the prescribed class of \(W\) is \(-1\). For that \(c\) the exceptional density adds a nonnegative term in every interval. In the absence of an exception, all three choices work. The effective PNT in progressions gives an absolute count error per interval and subclass \(O((2^F/c)e^{-c_0\sqrt F})\) with an absolute \(c_0>0\). This uses \(c\le 2^B\), the endpoint range \([2^F/c,2^{F+1}/c]\), and \(\log(N2^{t_*})\) sufficiently small compared with \(\sqrt F\). Endpoint rounding is absorbed. [Montgomery and Vaughan, Corollary 11.20](https://ndl.ethernet.edu.et/bitstream/123456789/23715/1/Hugh%20L.%20Montgomery.pdf#page=400) · [Common-modulus calculation and the dyadic characters](one-middle-block-of-a-labeled-prime-reading.md)

It remains to price the replacement of \(P\) by \(P_0\). The normalized Fourier coefficient absolute sum of a periodic indicator of one specified bit is at most \(C_1(1+F)\), by the geometric sum on a half-interval and the harmonic series. Lifting to a common dyadic period preserves that sum. Multiplication convolves coefficients, giving \(\|\widehat P\|_1\le [C_1(1+F)]^r\); the same bound holds for the omitted coefficients. For every remaining mode of \(P-P_0\), its reduced denominator \(d\) lies in
\[
                 2^{16u}<d\le 2^{F-16u+1}.
\]
Replacing \(v\) by \(cW\) preserves \(d\). Impose the two residue requirements by expanding their indicators into additive characters, each expansion of coefficient absolute sum one. The suffix phase preserves the exact dyadic denominator since \(d>M\). The odd denominator after adding the other phase divides \(N\), so the full reduced denominator \(d'\) lies in \([d,Nd]\).

Write \(Y=2^F/c\). The upper bound on \(d\) and (1) give \(d'\le Y\). Vaughan's estimate on primes at an exact rational frequency, followed by partial summation, bounds each unweighted exponential sum on any \(\mathcal J\subset[Y,2Y]\) by
\[
  O\!\left(Y(1+F)^3\big[2^{-8u}+Y^{-1/5}
                               +\sqrt{2Nc}\,2^{-8u}\big]\right).
\]
This is an absolute endpoint bound, including for short intervals. Summing over at most \(2^u\) intervals and the stated coefficient mass, then dividing by \(D/(c\varphi(Q)F)\), gives \(O(2^{-2u})\). Indeed the remaining factors are bounded by \(2^g Q(1+F)^4[C_1(1+F)]^r\), and \(\sqrt{2Nc}\) is also absorbed by the definition of \(U\) for sufficiently large \(F\). The accumulated progression-count error after the same division is \(O(2^{u+t_*+g}QF e^{-c_0\sqrt F})=O(2^{-2u})\) on reducing \(\eta\). The favorable main integral summed over high intervals is \(\gg 2^{-r}D/(c\varphi(Q)F)\). Since \(u\ge U\gg r\), this proves (2). All exponential numbers of intervals and modes enter estimates only. [Prime exponential-sum estimate, Lemma 3.13](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/plms.12520)

## Drawing a candidate with every bit already correct

At each attempt choose \(c\) uniformly among the three pivots, counting \(1\) as a choice. Find a longest unprescribed run of \(k\) interior bits. Then \(k\ge(F-g-b-r)/(r+1)\), and (1) ensures \(2^k\ge2cN\) for sufficiently large \(F\). With the run temporarily zeroed, select all other free bits uniformly to give \(V_0\). If the run begins at index \(i\), write \(V=V_0+2^i z\). The requirements \(V\equiv0\bmod c\) and \(V\equiv x\bmod N\) give one \(z_0\bmod cN\). The suffix was fixed when constructing \(V_0\). Draw \(j\) uniformly from \(0,\ldots,\lceil2^k/(cN)\rceil-1\). If \(z=z_0+cNj\ge2^k\), redraw all free bits and \(j\) for this same pivot. Each admissible \(V\) now has precisely one preimage of equal probability. The overflow retry succeeds with probability at least \(\lfloor 2^k/(cN)\rfloor/\lceil2^k/(cN)\rceil\ge2/3\).

The number of admissible candidates lies between \(2^{F-g-b-r-k}\lfloor2^k/(cN)\rfloor\) and the corresponding bound with a ceiling. Therefore it is \(\asymp2^{-r}D/(cQ)\). Test \(W=V/c\) for primality, restarting with a fresh pivot after a nonprime. By (2) a favorable pivot gives prime probability \(\gg Q/(\varphi(Q)F)\). The average trial succeeds with probability \(\gg1/F\) uniformly in the held input. Repeating preserves its law exactly on the good-table branch. Each operation, including primality testing, costs polynomial bit work in \(F\). The per-prime point mass in the completed mixture is \(O(FQ\,2^{g+B+r-F})\), by dividing the maximum single-attempt mass by the full success probability. The mutual Legendre-symbol graph construction thus also applies to these scattered-bit requests, with this new atom bound in its large-sieve estimate. A prescribed graph and individual positions can both be realized on the same held inputs. [Mutual symbols, cost and distribution](mutual-legendre-readings-on-held-records.md)

## Observing a sequence of digits on a fresh prime

Use the fresh uniform-prime experiment at bit length \(F+1\), with the same \(N,M,F\) in all cells. Choose the prefix and suffix before the fresh row. A deterministic observation tree in a cell may query at most \(r\) bit positions, branching on their values. Randomized trees with independent coins follow by conditioning. Redundant queries and queries to already known bits can be removed. Each leaf is specified by at most \(r\) distinct interior constraints. Repeat the band argument on that leaf with \(c=1\) in the trimmed prefix interval of the fresh sampler. Intersect high intervals with its trimmed ends. The upper error bounds persist. Use the same modulus \(N2^{t_*}\) on every leaf, even though the band \(u\) may change.

To weigh a leaf by a nontrivial tag \(\chi_s(W)\), sum its projected count over all odd-modulus unit residues with weight \(\chi_s\). The ordinary term vanishes. The exceptional term only survives if its odd component equals \(\chi_s\); then its sign everywhere is \(-\psi(a)\) with \(\psi\) the dyadic component. All projected weights are nonnegative. The progression error acquires at most an extra factor \(N\), absorbed by (1). For the residual, one may likewise sum the preceding fixed-residue bounds over at most \(N\) residues. In the preceding explicit bound the factor \(2^{-8u}\) allows this additional \(N\) while still giving \(O(2^{-2u})\); alternatively use the primitive Gauss expansion of \(\chi_s\), of coefficient absolute sum at most \(\sqrt N\). Normalize by the actual prime count, \(\asymp D/(\varphi(M)F)\), as in the single-block proof.

Consequently each regular tag has signed mass of absolute value \(O(2^{-2U})\) on each leaf. For the exceptional tag, each mass \(m_\ell=\mathbb E[\chi_s(W)\mathbf1_\ell\mid a,j]\) satisfies \(\psi(a)m_\ell\le O(2^{-2U})\). Hence
\[
 \sum_\ell |m_\ell|
 \le -\psi(a)\mathbb E[\chi_s(W)\mid a,j]+O(2^r2^{-2U}).
\]
This is the bound relevant to a predictor, even when the magnitude of its exceptional density varies inside the interval. Average over the originally chosen cells. For every nontrivial tag, the best absolute correlation of a bounded score using the tree and the two ends exceeds that of the best of the four real characters of the suffix modulo 8 by at most \(O(2^{r-U})\). A tree may always use the suffix mask alone. For \(r=O(q_N)\), (1) permits quarter-size representatives and makes the displayed error smaller than \(\exp(-Aq_N)\) for every fixed \(A\) as \(N\) grows.

The control and prediction results concern these particular large representatives. Prescribing public digit values while retaining \(x\) does not supply a missing conductor sign at \(x\). Arbitrary computations on the whole integer, and the resolving sign conditional on a selected Fourier bin, remain outside the bit-observation comparison.
