# Interval banks at any supplied depth count of a ramified line

Let \(M\ge3\) be odd and squarefree, supply \(h=\omega(M)\), and put \(n=M^3\). Use the critical projective line of weight \(\gcd(v,n)\), two independent uniform primitive generators on it, and outputs
\[
             Q_i=u_i^2+M c_i v_i^2\pmod n,
             \qquad \gcd(M,c_1c_2(c_1-c_2))=1.
\]
Condition on unit outputs and on exactly \(r\) depth-zero prime bases, where \(0\le r\le h\) is supplied. There is an exact sampler of the output pair and any written finite bank of interval bits of one common unit-affine image of the actual relative scale \(T=\lambda^2\pmod n\). Its expected bit work is polynomial in the written data and bank size, uniformly in \(r\). It does not enumerate \(\binom hr\) prime subsets or return their hidden labels.

As in the single-outside source, the initial conditional pair is directly two independent uniform square units modulo \(n\). The square-bank likelihood is constant on every line with \(u\) a unit, and this chart is forced by a unit output. Hence there is no rejection into the stated depth sector. [All-input ramified bank](ramified-quadratic-banks-on-an-unfactored-critical-line.md) · [Exact single-outside posterior and lift source](interval-banks-in-the-single-outside-sector-of-a-ramified-line.md)

Write \(R=Q_2/Q_1\pmod n\). If \(\mathcal S\) is the set of outside prime bases, its conditional law is
\[
 \Pr(\mathcal S)\ \propto\ \prod_{p\in\mathcal S}w_p,
 \qquad |\mathcal S|=r,\qquad
                       w_p=\frac{p-1}{3p-2}.                \tag{1}
\]
The product of all positive-depth local masses cancels, leaving these same odds. The case \(r=0\) gives \(T=R\) deterministically and will be set aside. The supplied prime count remains an explicit assumption.

## An implicit exact weighted subset

Put
\[
                  \varepsilon_p=\frac1{3p-2},\qquad
                  w_p=\tfrac13(1-\varepsilon_p).
\]
Generate independent \(\varepsilon_p\)-flags over the prime bases of \(M\). One uniform residue modulo \(M\), followed by factoring its gcd ticket, exposes each prime independently with probability \(1/p\). At an exposed prime retain its flag with probability \(p/(3p-2)\). The retained set \(E\) is fully factored and has exactly the required independent flag law. Its expected discovery cost is polynomial by the uniform-gcd ticket calculation.

Accept this flag set with probability
\[
                 \frac{\binom{h-|E|}{r}}{\binom hr},         \tag{2}
\]
using value zero if \(h-|E|<r\). On rejection redraw the flags. These binomial coefficients have polynomial bit length. Conditional on an accepted \(E\), retain a **latent uniform \(r\)-subset of the unflagged prime bases**. This subset need not be named or enumerated.

For a fixed \(r\)-subset \(\mathcal S\), the joint procedure has weight
\[
 \frac1{\binom hr}\sum_{E:E\cap\mathcal S=\varnothing}\Pr(E)
       =\frac1{\binom hr}\prod_{p\in\mathcal S}(1-\varepsilon_p).
                                                                  \tag{3}
\]
After normalization this is precisely (1). The acceptance probability in (2), averaged over the flags, is at least
\[
           \prod_{p\mid M}(1-\varepsilon_p)
                    \ge\prod_{p\mid M}(1-1/p)
                    \ge\frac1{h+1}.                         \tag{4}
\]
For the last elementary bound, order the distinct primes and use \(p_j\ge j+1\). Thus the repeated flag procedure has polynomial expected work. Correlation between an attempt's cost and its acceptance causes no problem: independent attempts have expected total cost equal to the expected cost per attempt divided by its acceptance probability.

The latent subset is revealed only at prime bases already supplied by the ticket or later trial division. Mark every prime of \(E\) unselected. Maintain the number \(H\) of unassigned unflagged prime bases and a remaining selected quota \(r'\). On discovering a new unflagged prime, declare it selected with exact probability \(r'/H\), then decrement \(H\), and decrement \(r'\) on selection. This is ordinary sampling without replacement. Conditional on \(E\), the unassigned labels are exchangeable, so the procedure is valid for an adaptive discovery order as well. A discovered prime is never assigned twice. No operation asks for the value of an undiscovered selected prime.

## The scale given the outside product

Let \(D=\prod_{p\in\mathcal S}p\). On the complement of \(D\), positive depth gives \(T=R\pmod{(M/D)^3}\). On \(D^3\), the common slope \(t\) is uniform among units, and
\[
             T=R\frac{1+M c_1t^2}{1+M c_2t^2}\pmod {D^3}. \tag{5}
\]
The output likelihood is constant on these slopes. For each \(t_0\in(\mathbb Z/D\mathbb Z)^\times\), write \(t=t_0+Dv+D^2z\). The derivative of (5) is \(D\) times a unit modulo \(D^2\), because \(M/D\), \(2t_0\), and \(c_1-c_2\) are units modulo \(D\). The second derivative is divisible by \(D\). Consequently the lifts give exactly \(D\) equally weighted values, a coset modulo \(D^3\) with step \(D^2\). CRT with the complementary fixed value gives a \(D\)-point arithmetic progression of spacing \(n/D\) on the full grid.

A common unit-affine map \(Y=[AT+B]_n\) preserves this spacing. For any cyclic interval \(I\), exact floor counts on the progression have discrepancy at most \(1/D\) from \(s(I)=|I|/n\). Average over the \(\varphi(D)\) unit classes \(t_0\). This defines the actual conditional probability \(F_D(I)\), and gives
\[
                         |F_D(I)-s(I)|\le1/D.               \tag{6}
\]
If \(D\) is known, the exact rational probability can be computed in \(O(D\operatorname{poly}(\log n))\) work by enumerating integers through \(D\), retaining unit classes by gcd tests and counting their progressions. This needs no factorization of the complementary modulus. Even the factorization of \(D\) is unnecessary for this enumeration. All counts and rational denominators have polynomial bit length.

## Exact interval bits without exposing all selected labels

After the accepted flags and the latent subset have been initialized, generate a fresh uniform comparison tape \(U\in[0,1]\). Use cutoffs \(S=2,4,8,\ldots\). At each cutoff trial-divide the unprocessed remainder of \(M\) through \(S\), assign the newly found primes by the deferred rule, and update the product of known selected bases. This costs \(O(S\operatorname{poly}(\log n))\) per stage. Already known large primes do not require numerical enumeration at this point.

If all selected bases have been assigned, their product \(D\) is known. Whenever \(D\le S\), compute the exact \(F_D(I)\), compare \(U\) with it, and finish. If \(D\) is known but exceeds \(S\), defer this computation. If the product is still unknown, at least one selected prime has not been found; all such primes exceed \(S\). Thus in either deferred case the actual product satisfies \(D>S\).

In a deferred case, (6) certifies that the actual conditional probability lies in \([s(I)-1/S,s(I)+1/S]\). If the tape lies below this interval return one; if above it return zero. Otherwise refine the cutoff with the same latent subset and the same tape. The subset remains a legitimate fixed random object throughout this procedure; its deferred assignments merely reveal already sampled membership decisions.

Reaching the next stage implies that the tape lay in the preceding strip, of length at most \(2/S\). This is true even conditional on a fixed latent subset, since the tape is independent of it. The next \(O(S\operatorname{poly}(\log n))\) search therefore has polynomial expected cost. A terminal class enumeration occurs only when \(D\le S\), so its \(O(D\operatorname{poly}(\log n))\) work is covered by the same bound. There are \(O(\log M)\) stages, because \(D\le M\). Every early decision agrees with \(U<F_D(I)\); the terminal exact comparison does too. Averaging over the exact implicit subset law proves the desired physical interval law.

The rational hypergeometric choices and terminal CDF have polynomial bit lengths. Uniform-tape comparisons, including comparisons to strip endpoints, have polynomial expected precision by the dyadic-distance bound. Together with (4), this gives the complete expected bit invoice. Numerical work on a rare path is paid by its actual reach probability, not suppressed from the analysis.

## Coherent finite banks and higher ambient powers

For a written list of cyclic intervals of the same \([AT+B]_n\), sort their endpoints and take the resulting canonical cells. If there are \(b\) cells, a deferred stage compares the one tape to the uniform cumulative boundaries, with strips of radius \(1/S\). Outside their union every comparison to the actual conditional CDF is certified. Return the one cell and all its interval bits. Otherwise refine. Once \(D\le S\) is known, enumerate the same unit slope classes once and calculate the exact cumulative vector for all cells. The unresolved union has length at most \(2b/S\), and the class work is \(O(bD\operatorname{poly}(\log n))\). Thus the expected invoice is polynomial in \(b\), including a single coherent categorical observation.

This does not acquire successive arbitrary queries to one retained physical scale at a cost depending only on the length of the path. Such queries condition the old comparison tape. A written decision tree is covered by charging the union of all its possible endpoint cuts. Several unrelated affine masters can likewise require a numerical number of common canonical cuts; the theorem does not replace that inventory by the number of masters.

An ambient common power \(M^a\), \(a\ge3\), is also allowed when the observed scale is reduced modulo \(M^3\). Use the full unit-square outputs modulo \(M^a\), reduce their ratio for (5), and replace the odds by
\[
  w_{p,a}=\frac{p-1}{a(p-1)+1}
       =\frac1a\left(1-\frac1{a(p-1)+1}\right).
\]
The new flag probabilities are still at most \(1/p\); the fixed-cardinality factor \(a^{-r}\) cancels. The entire rejection and deferred-subset construction therefore applies verbatim. Positive-depth components are frozen after reduction to \(p^3\); outside slopes remain uniform on their reduced unit classes. The numerical ambient input length is charged. None of these extensions requires a supplied list of the outside primes.

## Retaining the support across fresh records

The accepted flags and deferred subset state may be retained across calls. On each additional call draw fresh independent unit-square outputs and use a fresh comparison tape. The resulting records have independent physical lines and generator scales conditional on the one retained outside subset. The interval bank and its common affine master may be chosen after earlier returned observations. This shares the outside prime support, not the slopes, generators, or relative scale of the different records.

To justify the deferred posterior, consider a call that returns before the subset has been fully revealed. Conditional on its retained assignments, every remaining possible subset has outside product exceeding the cutoff. Its early returned cell is determined by the fresh comparison tape and already known data, and the strip certificate holds for every remaining subset. The call has performed no test that distinguishes their unassigned labels. The remaining subset therefore stays uniform with its remaining quota, conditional on the retained internal state. If a call reaches full disclosure, that state instead contains the exact selected product and assignments. Both cases permit subsequent calls with the same correct latent subset.

For each fixed subset, the additional-call reach bound is still at most \(2b/S\), because its new tape is independent and uniform. A previously known but large product is again deferred until its numerical enumeration is paid by this bound. Thus each additional call has polynomial expected work uniformly in the fixed subset and the earlier retained state, with its written bank size charged. Adaptive choices of fresh-record marks preserve that invoice. This corollary does not provide continued interrogation of one old relative scale, nor does it return the retained subset to the caller.

The supplier is a new exact joint contraction of weighted hidden prime subsets with an interval law, on the stated supplied-count squarefree/common-power family. It is not a source for the full relative scale, the hidden subset itself, or the all-input \(L_M[1/4,O(1)]\) factorization objective. The sparse-flag rejection and cutoff refinement were developed in discussion with ROOT; the single-outside source remains a separate deterministic-CDF construction.
