# Exact selection of prime divisors from interval occupancy coins

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\). At each distinct prime \(p\mid n\), prescribe an independent mark with probability \(a_p\). A supplied prime and its exponent in \(n\) suffice to compute \(a_p\) to absolute error \(2^{-h}\) in \(\operatorname{poly}(B+h)\) bit operations, where \(B\ge L\) bounds the description and arithmetic parameters. Allow \(a_p=0\) and assume \(1-a_p\ge2^{-B}\). The output is the **list of marked prime divisors**, with their exponents if desired. Write
\[
 E(P)=\exp\!\bigl(c(1+\log(2P))^{2/3}
                     (1+\log\log(3P))^{1/3}\bigr).
\]
The constant \(c\) can be enlarged by an absolute factor throughout.

Use bands \((P,2P]\), \(P=1,2,4,\ldots<n\), clipped at \(n\). Let \(R\in(0,1]\) be a written dyadic upper bound on each band's probability of containing a mark, with bit length at most \(B\). A band known to have zero occupancy needs no draw. For instance, a uniform bound \(h_P\) on \(a_p\) in the band permits rounding \(\min(1,Lh_P)\) upwards.

**Theorem.** The independent marks have an exact sampler with expected bit work
\[
                  \operatorname{poly}(B)\left(1+\sum_P R E(2P)\right).
                  \tag{1}
\]
The \(E\) bound uses the bounded-time small-prime finder of Lenstra, Pila and Pomerance through its published Corollary 1.2. Exactness uses a correction for the primes omitted from a partial list. Alternatively, if a deterministic complete band search costs \(D(P)\operatorname{poly}(B)\), opening the band with probability \(R\), listing it and choosing a conditional nonempty configuration with the additional correct probability gives (1) with \(D(P)\) in place of \(E(2P)\) for the explicit local laws below. [Exact correction of a verified partial prime list](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#an-exact-coin-from-a-verified-partial-prime-list)

## Identifying every occupied site

For a written subinterval \(I\) define \(q_I=1-\prod_{p\mid n,\,p\in I}(1-a_p)\). Reserve slack by replacing \(R\) with \(\min(1,2R)\), at most doubling (1). If \(R<1\), then \(q_I/R\le1/2\). At \(R=1\), \(1-q_I\ge2^{-BL}\). In the linked correction substitute this public scale for its band envelope. A verified partial list gives a lower estimate of the scaled probability. The list-miss guard uses the displayed lower bound on its complement, and division by the scale adds at most the written bit length of the scale to the absolute-precision budget. These are the only uses of the particular envelope in that proof. This gives an exact coin of mean \(q_I/R\) at cost \(E(2P)\operatorname{poly}(B)\), also for empty intervals. An independent \(R\)-gate converts it into an ordinary \(q_I\)-coin. Calls use fresh randomness.

At the root use the \(R\)-gate and the scaled coin. Split an occupied nonsingleton \(I\) into contiguous halves \(I_l,I_r\). Repeat a trial that chooses a side fairly. A left trial succeeds with the scaled coin \(q_l/R\). A right trial succeeds with the product of an ordinary no-occupancy coin \(1-q_l\) and an independent scaled coin \(q_r/R\). A left winner makes the left child occupied; draw the right child's occupancy independently with probability \(q_r\). A right winner makes only the right child occupied. Recurse on occupied children, and output the singleton leaves reached. The two first-success weights before division by \(R\) are \(q_l\) and \((1-q_l)q_r\), of sum \(q_I\). These are the alternatives “left occupied” and “only right occupied”. The right child retains its independent unconditioned law under the first alternative. Given the occupancy bits, the child configurations are conditionally independent. Induction proves the claimed product law.

An interval \(I\) is reached with probability \(q_I\). Conditional on a visit, the race succeeds with probability \(q_I/(2R)\) per trial. Fresh trials have expected total cost equal to their mean cost divided by their success probability, even when cost is correlated with success. Hence a nonsingleton capable of being occupied charges \(O(R E(2P)\operatorname{poly}(B))\) in unconditional expected work, including the tests on its empty children. The extra right-child draw and node bookkeeping fit this bound since \(q_I\le R\). At most \(L\) nodes per depth can contain an input prime. The depth is \(O(1+\log(2P))\). The root test costs \(O(\operatorname{poly}(B))+R E(2P)\operatorname{poly}(B)\). This proves (1).

## Two envelopes

If \(a_p\le Ck/p\), with fixed \(C\) and binary integer \(k\ge1\), use \(R\le\min(1,4CkL/P)\) after rounding and reserving slack. For \(P\le(k+2)^2\), \(E(2P)\le E(k+2)\) with a larger constant on the right. For larger \(P\), \(E(2P)\ll\sqrt P\) and \(R E(2P)\ll_C L\). There are \(O(L)\) bands, giving total \(E(k+2)\operatorname{poly}_C(B)\).

If \(a_p\le t p^{-\delta}\), \(t\ge1\) an integer and \(0<\delta\le1\) rational, round \(\min(1,2tL\,2^{-\lfloor \delta\log_2 P\rfloor})\) up to a dyadic probability and cap at one. Then (1) gives
\[
        t\exp\!\left(O\!\left(\delta^{-2}\log(2/\delta)\right)\right)
                         \operatorname{poly}(B).                 \tag{2}
\]
Indeed, write \(y=1+\log(2P)\), \(y_0=C_0\delta^{-3}\log(2/\delta)\). For a sufficiently large absolute \(C_0\), the decrease of \((1+\log y)/y\) ensures that \(\log E(2P)\le\delta y/2\) for \(y\ge y_0\). For \(y\le y_0\) the same logarithm is at most \(O(\delta^{-2}\log(2/\delta))\). This bounds \(P^{-\delta}E(2P)\) throughout. At fixed positive \(\delta\) the expected work on every modulus is polynomial in the numerical parameter \(t\) and in \(B\). For \(\delta>1\) use the estimate at one.

For example, consider \(h\ge1\) product congruences \(c_jX=t_j\bmod n\), \(X=\prod_{i=1}^u x_i\), on \(3\nmid n\), with positive operands coprime to three weighted by \(\prod_i x_i^{-s}\). Put \(\delta=s-h>0\). The probability that some operand is divisible by \(p\mid n\) satisfies \(a_p\le u p^{-\delta}\) and \(1-a_p\ge(1-p^{-\delta})^u\). The latter gives a polynomial bit guard in \(u\) and the written length of rational \(\delta\). Finite valuation sums and a negative-binomial tail evaluate \(a_p\) at a supplied prime. Given the marked bases, draw their positive valuation compositions, the parts coprime to \(3n\), and the uniform congruence-label lifts as in the original sampler. Its other numerical parameter costs are retained. Equation (2) now yields the exact joint law at every fixed \(s-h>0\) on every allowed modulus. [Local probabilities and completion for product congruences](sampling-product-congruences-by-prime-size.md)

## A whole triple with one marked difference

In the common-coordinate experiment record \(w_1,w_2,w_3\), and put \(d_1=w_2-w_1\), \(d_2=w_3-w_1\bmod n\). Replicate the entire triple with \(\lambda=(1+1/k)^b-1\le Ck\), and weight by a centered Poisson profile of \(d_2\). The profile may have any supplied rational width \(0\le r<1\) and any positive binary power. First draw \(d_2\) by its exact marginal sampler in \(E(k+2)\operatorname{poly}_C(B)\) work, where \(B\) includes the written replication and profile parameters. After integrating \(w_1\), the two-difference multiplier is
\[
       \prod_{\substack{p\mid n,\ p>k\\p\mid d_1,\ p\mid d_2}}
                       (1+v_p),\qquad v_p=\lambda(1-k/p).
\]
Only the primes \(p>k\) dividing \(\gcd(n,d_2)\) require attention in the conditional law of \(d_1\). [Exact all-width marginal](exact-sampling-of-one-poisson-marked-difference-without-the-factor-list.md#removing-the-unknown-residual-normalization) · [Local two-difference law](factoring-from-poisson-marked-differences-of-three-projections.md#local-weights-and-the-unmarked-source)

At the relevant primes use \(a_p=v_p/(p+v_p)\), and put \(a_p=0\) elsewhere. These satisfy \(a_p\le Ck/p\) and \(1-a_p\ge1/(1+C)\). Given the selected list, draw \(d_1\) uniformly among the multiples of its squarefree product modulo \(n\). At each relevant prime, mixing a uniform residue with the selected zero gives relative weight \(1+v_p\) at zero compared with any nonzero residue. All higher digits are uniform. This gives the normalized conditional law, including at \(d_2=0\).

To restore \(w_1\), find the active bases dividing both differences. Remove all powers of the selected primes from \(\gcd(n,d_1,d_2)\) and trial-factor the remainder. Given \(d_2\) and the selected set, every unselected prime still divides the fresh \(d_1\) with probability \(1/p\). Trial factoring \(g\mid n\) takes \(O((1+\sum_{p\mid g}p)\operatorname{poly}(L))\) bit work, since trial divisors through the largest prime present suffice and at most \(L\) factors are removed counting multiplicity. Thus this search costs polynomial expected work even conditional on \(d_2\) and the selected set. At each common active prime choose \(w_1\bmod p\) inside or outside \([1,k]\) with masses \(k\) and \((p-k)(1+\lambda)\), uniformly within the chosen region. Uniformly lift these residues to a word modulo \(n\), thereby filling the other primes as well. Return \((w_1,w_1+d_1,w_1+d_2)\bmod n\).

This samples the exact full marked triple at expected cost \(E(k+2)\operatorname{poly}_C(B)\), as for the marginal. In particular, \(k\le L_n[3/8,O(1)]\) gives \(L_n[1/4,O(1)]\) expected sampling cost for polynomial written parameters, where \(L_n[\alpha,c]=\exp(c(\log n)^\alpha(\log\log n)^{1-\alpha})\) for large \(n\). For the gcd readout at \(r=1-1/(16n)\), mark power one and \(k\le \lambda\le Ck\), a threshold between one quarter and one half of the least prime gives constant split probability on inputs with two distinct prime bases. For balanced semiprimes this can require \(k\) of order \(\sqrt n\), outside the quarter-cost range. [Threshold requirement for the gcd readout](factoring-from-poisson-marked-differences-of-three-projections.md#one-centered-mark-and-a-gcd-of-the-other-difference)

The scaled-coin repair, interval selection and full-triple sampler were developed in joint discussion.
