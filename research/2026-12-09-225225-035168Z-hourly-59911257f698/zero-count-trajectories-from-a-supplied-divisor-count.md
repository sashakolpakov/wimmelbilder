# Zero-count trajectories from a supplied divisor count

Let \(n>1\) be odd, let \(J\ge1\) be a binary integer, and supply the numerical value of \(\tau(n)\). Choose a single uniform divisor \(m\mid n\). Conditional on that divisor, consider \(J\) independent words on the Menon grid. A word is \((n/m)u\), with \(u\) uniform modulo \(m\) subject to \(\gcd((n/m)u-1,n)=1\). Write \(C_j\) for the number of zeros in the first \(j\) words. Its underlying independent Bernoulli trials have rate \(1/B_m\), where
\[
 B_m=m\prod_{\substack{p\mid m\\p\nmid n/m}}(1-1/p).
\]
This includes \(B_1=1\). [Grid size and count law](factoring-from-a-binary-zero-count-on-one-menon-grid.md#recovering-a-factor-from-the-count)

There is an exact initializer for the entire trajectory \(C_0,\ldots,C_J\) in implicit form, with expected bit cost
\[
 {\cal E}(J+2)\operatorname{poly}(\log(2n),\log(2J)),\qquad
 {\cal E}(t)=\exp\!\left(O\!\left((1+\log(2t))^{2/3}
                              (1+\log\log(3t))^{1/3}\right)\right).
\]
It returns the full count \(C_J\) and can return the factored grid divisor \(m\) whenever \(C_J>0\). The initializer supports any subsequent polynomial number of queries at binary horizons \(0\le j\le J\), in any adaptive order, with polynomial expected additional work in the number and written sizes of those queries. Each reply belongs to the same sequence of Bernoulli trials. The proof also works with the prior uniform on the proper divisors \(1<m<n\) whenever that set is nonempty. On a promised product of two distinct primes the numerical count needed by the initializer is the known value four.

## Choosing a divisor only when the path can move

Put \(L=1+\lceil\log_2 n\rceil\) and \(\beta_m=\min(1,J/B_m)\). The elementary inequality
\[
 m/B_m\le\prod_{p\mid m}\frac p{p-1}\le 1+\omega(m)\le L
\]
follows by ordering the prime bases and bounding the \(i\)-th one below by \(i+1\). A base \(p\mid m\) contributes either \(p^j\) or \(p^{j-1}(p-1)\) to \(B_m\), where \(p^j\parallel m\). In either case \(B_m\ge p-1\).

Generate a scalar \(U\) uniformly on \((0,1)\) by first selecting its dyadic interval \([1/s,2/s)\), \(s=2,4,8,\ldots\), with probability \(1/s\). This takes a geometric number of bits. Generate further digits only as needed. At fixed \(U\) the aim of this step is to select each divisor satisfying \(U<\beta_m\) with probability exactly \(1/\tau(n)\) and to return a default otherwise. Every eligible divisor has \(m\le LJs\) and all its prime bases are at most \(1+Js\).

If \((LJs)^2\ge n\), factor \(n\) by repeated independent bounded searches through \(\lceil\sqrt n\rceil+1\), dividing out certified prime powers and testing the residual for primality. One list that contains all the primes through this bound suffices for complete verification. Draw a uniform divisor from the factorization and keep it only if \(U<\beta_m\); otherwise return the default. We use the small-prime search of Lenstra, Pila and Pomerance, which supplies all prime divisors below a cutoff \(v\) with probability at least \(1/2\) in \({\cal E}(v+2)\operatorname{poly}(L)\) bit operations. Every name used below is checked by primality testing and division. [Corollary 1.2, p. 397](https://math.dartmouth.edu/~carlp/hyperI.pdf) · [Verified-list interface](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list)

Otherwise \(LJs<\sqrt n\) and every eligible divisor is strictly below \(\sqrt n\). Make three independent searches through \(2+Js\). Keep verified bases at most \(1+Js\), include their full valuations in \(n\), and let \(G\) be the product of the resulting prime powers. For a fixed divisor \(d\) supported on bases through \(1+Js\) write \(a_d=\Pr(d\mid G)\), at this fixed band. The success guarantee gives \(a_d\ge7/8\).

* If \(G<n\), open with probability \(2\tau(G)/\tau(n)\). On opening draw a uniform divisor of \(G\) by independent uniform prime exponents. Return the default on failure to open. Because \((G,n/G)=1\) and \(n/G>1\), the opening probability is valid.
* If \(G=n\), draw a uniform divisor \(e\mid n\) and propose \(\min(e,n/e)\).

Discard a proposal \(d\) if \(d^2\ge n\) or \(U\ge\beta_d\). In the second branch each \(d<\sqrt n\) has exactly two antecedents. In the first branch the mass at each divisor of \(G\) before discarding is \(2/\tau(n)\). Thus for fixed \(U\), each eligible \(d\) has proposal probability \(2a_d/\tau(n)\).

For a proposed eligible \(d\), generate the coin \(1/(2a_d)\). A fresh three-search trial gives an \(a_d\)-coin by checking \(d\mid G'\), always rerunning the original rule on the original input at this band. Race a \(1/2\)-coin against this coin by choosing a side fairly until one side succeeds. The odds of a first-side win are \(1/(2a_d)\le4/7\). The fixed-gap odds factory implements the desired probability with a bounded expected number of these races. Return the default on a zero, and otherwise keep the known factored \(d\). The post-correction probability of each eligible divisor is exactly \(1/\tau(n)\). [Fixed-gap odds factory](succinct-interval-labels-of-a-nonzero-semiprime-product.md#correcting-a-verified-search-at-fixed-rank)

Integrating \(U\) gives mass \(\beta_m/\tau(n)\) at each retained \(m\). The same \(U\) is used in the large-band branch. Within a band it is uniform on the interval of length \(1/s\), independent of the search lists. Comparing it to the rational \(\beta_d\) to \(k\) additional bits beyond the band has ambiguity probability at most \(2^{1-k}\) for each proposed \(d\). Endpoints have zero measure. There is no call to a divisor-count oracle on a smaller input.

## Producing and retaining the count

The default returns the all-zero **count** trajectory. A retained divisor with \(J\ge B_m\) has \(\beta_m=1\); draw \(C_J\sim\operatorname{Bin}(J,1/B_m)\). With \(J<B_m\), draw
\[
 K^*=1+\operatorname{Bin}(J-1,1/B_m)
\]
and keep \(C_J=K^*\) with probability \(1/K^*\), returning the zero count otherwise. For \(k>0\), the binomial mass identity gives
\[
 \Pr(K^*=k)/k=(B_m/J)\Pr(\operatorname{Bin}(J,1/B_m)=k).
\]
In both branches, after the preceding selection the joint mass at each \((m,C_J=k)\) with \(k>0\) is precisely its target mass. The remaining probability belongs to the zero trajectory, so a zero can be returned without identifying its hidden grid. Disclose \(m\) only on positive counts. These draws and comparisons cost polynomial expected bit work in the written sizes, including when \(J\) is numerical-exponential. [Exact binary-sized binomial sampling](binary-count-conditions-on-shared-elliptic-roots.md#sampling-a-binary-sized-binomial-count)

Conditional on \(C_J=k\), the success positions form a uniform \(k\)-subset of the \(J\) indices. Start with this one interval and its known count. A new horizon splits the interval containing it. For an interval of length \(b\) with \(a\) successes and a left piece of length \(c\), draw its left count \(v\) with masses \(\binom{c}{v}\binom{b-c}{a-v}/\binom b a\). Store both resulting counts. A repeated horizon uses its stored prefix total. This preserves uniform positions inside each piece conditional on everything returned. The normalized hypergeometric masses have a monotone successive ratio and admit exact dyadic rejection using polynomial-precision log-factorials. Thus the work of a sequence of queries is polynomial in its length and the bit lengths, with no scan of the \(J\) positions. [Exact conditional split](factor-recovery-from-periodic-menon-counts-at-varying-horizons.md#a-single-retained-count-trajectory)

## Expected work and the proper-divisor version

In a band \(s\), the small-list searches and their odds correction cost at most \({\cal E}(O(LJs+1))\operatorname{poly}(L,\log(2J),\log s)\) in expectation. The same bound holds in the complete-factor branch since \(\sqrt n\le LJs\) there. The cutoff is bounded by a constant multiple of \(n\) whenever the finder is actually run. For \(s\le J+2\), \({\cal E}(O(L(J+2)^2))\le{\cal E}(J+2)\operatorname{poly}(L)\) after increasing the absolute exponent constant. This follows by separating \(J+2\ge L\) from \(J+2<L\). For \(s>J+2\), subpower growth gives \({\cal E}(O(LJs+1))\ll\sqrt{LJs}\). Summing its product with \(1/s\) on the dyadic tail costs polynomial work in \(L,\log(2J)\), even with the indicated powers of \(\log s\). This proves the stated cost. In particular, with \(L_n[\alpha,c]=\exp(c(\log n)^\alpha(\log\log n)^{1-\alpha})\), horizons \(J\le L_n[3/8,O(1)]\) have \(L_n[1/4,O(1)]\) expected initialization cost.

For the proper-divisor prior replace \(\tau(n)\) by \(\tau(n)-2\) and sample uniform proper divisors when the full factorization is present. In the incomplete branch open with probability \(2(\tau(G)-1)/(\tau(n)-2)\), using a uniform nonidentity divisor of \(G\) on opening. This probability is at most one, and is zero at \(G=1\). Uniform proper divisors of \(n\) and uniform nonidentity divisors of \(G\) can be drawn by rejecting the excluded exponent tuples with bounded mean retries. Complementation preserves the proper-divisor set, including the possible central fixed point which is ineligible in the small bands. The proposal and correction give each eligible proper divisor mass \(1/(\tau(n)-2)\) at fixed \(U\).

The cost depends on the binary horizon through \({\cal E}(J+2)\), while each later query costs polynomial bit work. At \(J=n\) on a balanced semiprime the displayed cost is larger than \(L_n[1/4,O(1)]\). The critical-period factor receiver uses horizons on that numerical scale.
