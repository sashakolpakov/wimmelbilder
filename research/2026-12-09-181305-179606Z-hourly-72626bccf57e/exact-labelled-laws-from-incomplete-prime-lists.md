# Exact labelled laws from incomplete prime lists

A randomized algorithm may find all the prime bases in a prescribed interval with high probability while certifying only the primes it returns. Suppose that sampling a configuration is cheap once a list is given. The procedure below repairs the distribution of the *entire configuration*. Its coordinates may interact, and its atom probabilities and normalizing constant may be unknown. The cost depends logarithmically on a bound for the number of possible labels.

## A finite-law repair

Write \(P_*\) for the true list. A batch returns a verified subset \(F\subseteq P_*\), with unknown failure probability \(e=\Pr(F\ne P_*)\le1/32\). Batches are independent. A separate algorithm obtains the complete list in at most \(T\) expected bit operations. Once \(P_*\) is cached, checking whether a fresh batch missed anything takes polynomial time in the list encoding. Write \(\mu_A\) for a distribution with a supplied exact sampler on any union \(A\) of returned batches, and \(\mu=\mu_{P_*}\). The following assumptions specify the label costs.

- Labels can be compared for equality and \(|\operatorname{supp}\mu|\le N\).
- There is a supplied dyadic integer \(B\ge16\) such that \(\mu_A(y)\le (B/16)\mu(y)\) for every possible union and label. For example, supported partial labels and a lower bound \(2^{-h}\) for every positive full atom allow \(B=2^{h+4}\).
- Each batch, each given-list sampler (including the full-list sampler), comparison and list operation has expected cost at most \(W\), uniformly over its indicated inputs. The bounds \(N,T\) may be rounded up to powers of two.

The output is exactly distributed as \(\mu\), in expected bit time \(O((1+W)\operatorname{poly}(\log(2BNT)))\), also allowing the written input length in the polynomial. The algorithm uses independent draws from the known-list samplers. It does not evaluate their atom probabilities.

Choose a dyadic \(0<\delta\le1/(2\max(1,T,N))\) within a factor two of that upper bound, and let \(R=\lceil\log_2(B/\delta)\rceil\). On the branch of probability \(1-\delta\), make \(R\) batches, take their union \(A\), and return a single \(\mu_A\)-draw. If any batch is complete so is the union. Conditional on all batches being incomplete, write \(\nu\) for the mean of their union laws \(\mu_A\). Thus the ordinary output law is
\[
                    (1-e^R)\mu+e^R\nu.
\]
The union can be complete even on the conditioning event. If \(e=0\), terms multiplied by \(e^R\) are interpreted as zero.

On the branch of probability \(\delta\), find and cache \(P_*\). Generate \(R\) independent \(2e\)-coins, stopping on a failure. If they all succeed, pass one further independent test of probability
\[
               \beta={(1-\delta)(B-1)\over\delta\,2^R}\le1.
\]
The probability of passing all these tests is \(\pi=(1-\delta)(B-1)e^R/\delta\). If any test fails return a \(\mu\)-draw. On passing, draw \(R\) fresh batches independently conditional on each being incomplete, by rejection against \(P_*\). For their union \(A\), return a draw from
\[
                        K_A={B\mu-\mu_A\over B-1}.
\]
This is a probability law by the domination assumption. The rare branch has law \((1-\pi)\mu+\pi(B\mu-\nu)/(B-1)\). Multiplication by \(\delta\) and addition of the ordinary contribution cancel the two occurrences of \(\nu\) exactly.

## Implementing the coins and the complement law

Given a coin of mean \(z=x/(1+x)\), for \(0\le x\le1/16\), one can simulate an \(x\)-coin with a uniform constant expected number of source flips and constant expected auxiliary bit work. The construction walks on positive integer exponents with target \((C_j x)^i\) and stops at exponent zero or at a failed stage test. Its bounded-drift and bit-cost proof includes \(x=0\). [Odds conversion in the partial-prime-list coin proof](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list)

For \(x=2e\), each race round chooses a fresh incompleteness test with probability \(2/3\) or an immediate zero with probability \(1/3\). A positive incompleteness test returns one and a negative test restarts the race. The resulting mean is \(2e/(1+2e)\), in at most three expected rounds. Thus the first tests on the rare branch cost \(O(R)\) batches. For \(e>0\), the additional conditional batches there cost at most \(\pi R/e\le R(2e)^R/e\le2R\) expected batches, averaged over reaching that branch's tests. At \(e=0\) this additional search is never entered.

For \(K_A\), propose \(y\sim\mu\) and reject with probability \(x_y=\mu_A(y)/(B\mu(y))\le1/16\). To get its odds coin, choose the two race arms with equal probability. In the first arm, independently thin by \(1/B\), then draw from \(\mu_A\) and test equality to \(y\). A match returns one. In the second arm draw from \(\mu\) and a match returns zero. All unsuccessful tests restart the race. The two rates are \(\mu_A(y)/(2B)\) and \(\mu(y)/2\), so this yields \(x_y/(1+x_y)\) using at most \(2/\mu(y)\) expected rounds. Convert its odds and make the rejection decision. Averaging the work over the proposed \(y\) costs \(O(N)\) given-list samples per proposal, since
\[
                   \sum_{y:\mu(y)>0}\mu(y){1\over\mu(y)}
                      =|\operatorname{supp}\mu|.
\]
The acceptance probability is \(1-1/B\), and the accepted law is \(K_A\). This average cost bound holds for every \(A\). The outer branch probability pays both \(\delta N\le1\) and \(\delta T\le1\). Conditional on each prospective sampler call being reached, its fresh cost obeys the bound \(W\), including when its cost is correlated with its output. The ordinary \(R\) batches and the binary lengths of the rational tests give the stated total. There is no loop over the label space.

## A fixed number of interacting primes in one interval

In a written interval contained in \([2,v]\), let \(P_*\) consist of the prime bases dividing the unfactored integer \(n\). Write \(L=\lceil\log_2(2n)\rceil\), take \(1\le s\le L\), and prescribe positive integer vertex weights \(w(p)\) and nonnegative integer transition weights \(u(p,q)\) evaluable at given primes, all bounded by a written \(M\ge1\). Give an increasing \(s\)-tuple the weight
\[
                  \prod_{i=1}^s w(p_i)\prod_{i=1}^{s-1}u(p_i,p_{i+1}).
\]
Zero transitions exclude tuples. If there is a positive tuple, the complete normalized labelled tuple has an exact sampler of expected cost \({\cal L}_{v+2}[2/3,O(1)]\operatorname{poly}(L,\log(2M))\), including the cost of the written weight functions as a polynomial factor. This includes weighted sampling of a fixed number of distinct primes by taking \(u=1\). It uses no prime count or supplied valid tuple.

Use five independent Lenstra–Pila–Pomerance bounded searches through \(v\), retaining the union of verified primes in the interval as one batch. This gives \(e\le1/32\). Take \(2\le v\le n\), clipping larger bounds to \(n\). Direct trial division and primality tests give a complete fallback with \(\log T=O(\operatorname{poly}(L))\). [Small-prime list guarantee, Corollary 1.2](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1)

On a known list, a suffix table stores total continuation weight for each last selected prime and number of remaining slots. The base entry for zero remaining slots is one. With \(j>0\) slots sum over all larger listed \(q\) the products \(u(p,q)w(q)\) times the \(j-1\) entry at \(q\). The initial choice has only the factor \(w(q)\). This computes the partition sum and permits exact successive weighted choices in \(O(sL^2)\) arithmetic operations of \(O(L+2s\log(2M))\) bits. A tuple keeps its weight when primes outside it are removed, because the transitions refer to successive *selected* primes. There are at most \(2^L\) tuples and each positive weight is an integer between one and \(M^{2s-1}\).

Augment the full law with a dummy label of mass \(1/2\) and halve its tuple masses. Do the same on a partial list when its partition sum is positive. A deficient list with zero partition sum returns the dummy with certainty. Every partial label is now supported by the augmented full law, whose smallest positive atom is at least \(1/(2^{L+1}M^{2s-1})\). Choose \(N=2^L+1\) and a dyadic \(B\) at least \(16\cdot2^{L+1}M^{2s-1}\) and less than twice that value. Apply the repair and retry independently after the dummy, at mean two draws on the nonempty promise. No claim of an emptiness certificate is needed. At a large search endpoint \(v\) the cost still depends on \(v\), since a fixed-cardinality law can require the selection of a large prime with certainty. [Independent sparse selections over many prime-size intervals](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md)
