# Succinct product observations with a supplied total prime multiplicity

Let \(n>1\) be odd and \(t\ge1\) a binary integer. Let \(X\) be the product of \(t\) independent uniform words modulo \(n\), conditioned on \(X\ne0\). Supply the integer
\[
                 k=\Omega(n)=\sum_{p\mid n}v_p(n).
\]
A written feature routine takes a canonical word \(z\in[0,n)\) and returns its label \(F(z)\) and the endpoints of the maximal constant run containing \(z\). Suppose the routine costs polynomial written bit time. With only \(n,t,k\) and the routine, there is an exact sampler for \(F(X)\) of expected bit cost
\[
 {\cal E}(K+2)\operatorname{poly}(D),\qquad
 {\cal E}(x)=\exp\!\big(c(1+\log(2x))^{2/3}(1+\log\log(3x))^{1/3}\big),
\]
where \(K\) is the number of runs, \(D\) accounts for the written input and the polynomial routine cost, and \(c\) is an absolute constant. The sampler does not need \(K\). It applies to prime powers and arbitrary products with repeated prime bases. In particular \(F(z)=\lfloor Bz/n\rfloor\) for any binary \(1\le B\le n\) has \(K=B\). The [semiprime succinct-label source](succinct-interval-labels-of-a-nonzero-semiprime-product.md) gives the common-rank construction and run-location algorithm for a joint list of affine interval bits. Here supplying the total multiplicity allows a search for all factors or a certificate about the largest prime.

## A common rank and the probability of changing its label

Put \(L=\lceil\log_2(2n)\rceil\), let \(p_*\) be the largest prime dividing \(n\), and write \(w_q\) for the probability that \(q\) is the largest surviving base, conditional on nonzero product. A base survives when its component modulo the whole prime power is nonzero. We use two bounds from the [nonzero-product interval law](interval-observations-of-a-nonzero-product-of-uniform-residues.md):
\[
     3\sum_q w_q/q\le128 L^2/p_*,
       \qquad |G(h)-h/n|\le3/q.                                      \tag{1}
\]
In the second bound choose the largest survivor \(q\), fix the other components under that choice and fix the valuation \(j<e=v_q(n)\) of the surviving component. Then \(G(h)\) is its physical prefix CDF. The allowed sites form a single arithmetic progression minus one subprogression, with \(\varphi(q^{e-j})\) remaining sites, all equiprobable. Their \(G(h)\) is an integer floor count divided by this number. This describes the same mixture for all choices of run labels.

Draw an independent uniform probability tape \(V\). At fixed \(V\) denote by \(P_V\) the label law obtained by drawing the latent data above and using site rank \(\lfloor V\varphi(q^{e-j})\rfloor\) in increasing order. With the factors supplied a draw costs polynomial expected bit time: choose the largest survivor by log-normalizing its weights, draw valuations using the capped negative-binomial tables and fill the other components by CRT. Invert the remaining arithmetic-progression count by integer bisection. This costs polynomial in \(\log(t+1)\) even when the probability of a nonzero product is extremely small, by the log-weight bounds in the interval law. Averaging \(P_V\) over \(V\) recovers the requested law.

Compute \(i_0=F(\lfloor nV\rfloor)\). For a constant feature return this label. Otherwise let \(\eta\) be the distance of \(V\) to the nearest interior run endpoint in probability units \(h/n\), using only the endpoints of its current run. Take \(R=\min(n,2^j)\) at the first \(j\ge1\) such that \(2^j\ge n\) or \(3/2^j<\eta\). If \(R<n\), a grid at any \(q>R\) has label \(i_0\) by (1). For \(b=P_V(F\ne i_0)\) this gives
\[
                     b\le\Pr(q\le R)\le
                     R\sum_q w_q/q\le \frac{128L^2R}{3p_*}.            \tag{2}
\]
The latent largest survivor has a distribution independent of \(V\), and its cutoff \(R\) is set by that tape. At \(R=n\) the algorithm below just completes the factorization.

One finite representative of \(V\) can be used throughout, including for repeated draws with the same rank. All its comparisons concern rationals of denominator at most \(2n^2\): physical endpoints, ranked-site boundaries with denominator \(\varphi(q^{e-j})\le n\), or \(h/n\pm3/2^j\) before the cap. Starting with \(16L+20\) bits, extend the tape until its closed dyadic cell contains none of these small-denominator rationals, testing the stronger condition for *all* denominators up to \(2n^2\). Any such rational would be a continued-fraction convergent of the midpoint by Legendre's criterion. The midpoint then preserves every comparison, including in a stopped sequence of draws. The probability of needing more than \(h\) bits is \(O(n^4 2^{-h})\). [Finite common-rank guard](succinct-interval-labels-of-a-nonzero-semiprime-product.md#rank-precision-and-expected-work)

## Using the supplied count

Set \(S=\min(n,1024L^2R)\). Start with cofactor \(m=n\) and remaining multiplicity \(k'=k\). Whenever \(m>1\) and \(m\le S^{k'}\), it has a prime factor at most \(S\), since \(m\) is the product of \(k'\) prime factors counted with repetitions. Repeat a bounded-time small-prime search on \(m\) through \(S+1\) until a prime \(p\le S\) is verified by primality and divisibility. Each attempt succeeds with probability at least \(1/2\). Strip \(p^e\parallel m\) and subtract \(e\) from \(k'\). The integer power test uses \(O(L^2)\) bits. There are at most \(L\) discoveries, and the expected cost is \({\cal E}(S+2)\operatorname{poly}(D)\). We use Lenstra, Pila and Pomerance's bounded-time result for *all* prime factors below the cutoff; fixed small cases can be tested directly. [Corollary 1.2 of *A hyperelliptic smoothness test I*](https://math.dartmouth.edu/~carlp/hyperI.pdf#page=1)

If \(m=1\), the full factors are known. Draw \(P_V\) and finish. Otherwise \(m>S^{k'}\) certifies a prime factor larger than \(S\); in particular \(p_*>S\) and \(S=1024L^2R<n\). We now describe an exact correction to \(i_0\). This correction uses whole-input searches, even when earlier steps have exposed some primes.

## Selecting the largest-prime band

Partition the integers above \(S\) into bands \((Q,2Q]\) with \(Q=2^j S,\ j\ge0,\ Q<n\), clipping the final band at \(n\). For each band independently open a gate of probability \(g_Q=S/(4Q)=2^{-j-2}\). On an open gate make three fresh independent bounded-time searches on the original \(n\) through \(2Q+1\). Retain verified primes and their full powers. Proceed only if their product gives a complete factorization and its largest prime belongs to this band. All other outcomes contribute no label. On the unique true band the verification probability \(a\) is at least \(7/8\); every other band has verification probability zero. The test only uses the supplied cutoff and checks on the reported prime factors.

On successful verification, (2) implies \(b\le S/(24p_*)<S/(24Q)=g_Q/6\). Simulate a bit of probability \(b/(g_Q a)\) with the following race. In a round choose two sides fairly. On the first, draw \(P_V\) and succeed if its label differs from \(i_0\). On the second, toss a fresh \(g_Q\)-coin and only on a head run the same three-search verification from scratch. On a round failure retry. The bit that the first side wins has mean \(z=b/(b+g_Q a)\). A race costs at most \(2/(g_Q a)\) mean rounds and at most \(1/a\) mean three-search verifications: the chance of invoking a verification at a round is \(g_Q/2\). Its odds \(z/(1-z)=b/(g_Q a)\le4/21\) have an exact fixed-gap coin conversion with constant mean race count and finite expected auxiliary bit work. This includes \(b=0\). [Explicit odds-walk and its bit bound](succinct-interval-labels-of-a-nonzero-semiprime-product.md#correcting-a-verified-search-at-fixed-rank)

On a head of that odds coin, draw independent labels from \(P_V\) at the *same* rank until one differs from \(i_0\), and return it. If all bands end without a return, output \(i_0\). The sole possible return band selects a changed label with overall probability \(g_Q a\cdot b/(g_Q a)=b\). The label then has the conditional changed law. For \(b>0\) its \(1/b\) mean draw count is multiplied by \(b\); for \(b=0\) this loop is never entered. Thus the answer has law \(P_V\) for each fixed rank, and the procedure never divides by an off-band probability.

## Work and the role of the multiplicity

The expected charge of a band, at a fixed rank represented with \(h\) bits, is at most \((1+g_Q{\cal E}(2Q+2))\operatorname{poly}(D,h)\), before the final changed-label draw just accounted for. Indeed the outer gate pays for the \(O(1/g_Q)\) ordinary rounds on a verified band, while the race uses only \(O(1)\) mean finder calls. Each band with \(Q\le(S+2)^2\) fits \({\cal E}(S+2)\) with an enlarged absolute constant in the bound. Above this range use \({\cal E}(2Q+2)\ll\sqrt Q\), so \(g_Q{\cal E}(2Q+2)\ll S/\sqrt Q\ll1\). There are \(O(L)\) bands. Since \(S\le1024L^2 R\), this bounds the whole fixed-rank cost by \({\cal E}(R+2)\operatorname{poly}(D,h)\) after a further absolute-constant adjustment: for \(R\ge1024L^2\) one has \(S\le R^2\), and for smaller \(R\) the argument \(S\) is polynomial in \(L\).

For each dyadic threshold \(R'>2\) the chance of reaching \(R'\), before clipping, is at most \(\min(1,12K/R')\), by a union bound for the nearest interior endpoint. Over \(R'\le(K+2)^2\) absorb \({\cal E}(R'+2)\) in \({\cal E}(K+2)\); over higher thresholds use \({\cal E}(R'+2)\ll\sqrt {R'}\). For representative lengths \(h=O(L)\) this proves the claimed bound after \(O(L)\) dyadic levels. Above a sufficiently large multiple of \(L\), the worst conditional expectation is at most \(O(n)\operatorname{poly}(D,h)\); summing it against the stated precision tail is polynomial. In particular the expected-work proof requires neither a list of \(K\) endpoints nor independence between the rank precision and search cutoff.

For a **verified factoring reduction** making such calls at one fixed input \(n\), an unknown total can be tried by running the receiver for guesses \(k=1,\ldots,L\) in parallel and accepting only verified proper divisors. If the correct run has polynomial expected work for a trial with inverse-polynomial success, independent restarts give a correct run with polynomial expected time to a verified split. One can give every guess successively doubled time budgets, keeping its previous simulation state and restarting its receiver when a trial ends without a split. By the first budget exceeding the correct simulation’s actual time to a split, all guesses together have used at most \(O(L)\) times that time. A wrong guess can leave a prime search running indefinitely. This argument removes the supplied multiplicity only from a receiver with a checkable output; it does not select an exact observation from the several guesses.

The largest-prime band correction and the use of the cofactor's remaining multiplicity were developed in joint discussion.
