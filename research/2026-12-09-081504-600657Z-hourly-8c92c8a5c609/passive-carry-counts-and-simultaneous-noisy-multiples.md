# Factoring semiprimes from batches of passive binomial window counts

Let \(n=pq\) for distinct odd primes \(p<q\), let \(L=\lceil\log_2(n+1)\rceil\), and set \(S=300L+1\). Each independent record chooses \(s,r\) uniformly and independently from \(\{0,\ldots,S-1\}\). It supplies \(s,r\), a uniform start \(0\le z<W=2^s\), and an estimate of the fraction of the \(H=2^r\) sites \(y=(z+i)\bmod W,\ 0\le i<H\), for which \(n\mid\binom{2y}{y}\). One may restrict the public menu to \(128H\ge\sqrt n\). All uniform choices are discrete.

For \(2\le k\le\sqrt L\) put \(B=4\lceil L/k\rceil+4k+100\). Suppose each density estimate has absolute error at most \(2^{-B}/128\), with exceptions of probability at most \(2^{-120}/S^2\) over the record law. Independent repetitions include independent estimation randomness. With dyadic estimates of \(O(L+B)\) bits, the factors can be recovered with \(2^{O(k)}\operatorname{poly}(L)\) expected records and bit operations beyond producing the estimates. A factor is verified by division. The one-count method allows absolute count error \(n^{1/4}\operatorname{poly}(L)\) with polynomial expected work. Here several records resolve the common divisor when the error in each count can be much larger. [One-count method and its binomial carry bounds](passive-single-window-counts-for-semiprime-binomial-divisibility.md)

In particular \(k\asymp\log L\) permits \(O(L/\log L)\) fractional bits with polynomial expected overhead. For \(k\asymp L^{1/4}(\log L)^{3/4}\) the required precision is \(O((L/\log L)^{3/4})\) fractional bits, with expected overhead \(\exp(O(L^{1/4}(\log L)^{3/4}))\). The cost of acquiring readings of the stipulated precision is separate.

## One distribution of switches for every prime ratio

Choose the dyadic scales \(q^{100}\le W<2q^{100}\) and \(q/64\le H<q/32\). They belong to both menus. Their definition using \(q\) proves that one public bin works. Trial division through a sufficiently large absolute constant handles small \(p\). In the complete block \(0\le z<q^{100}\) write \(z=qm+i\). Let \(A\) be the event that
\[
 (q+1)/2-H/2\le i<(q+1)/2,\qquad
 \text{all 99 base-}q\text{ digits of }m\text{ lie in }[0,(q-3)/2].
\]
Conditional on \(A\), the digits are independent uniforms on that interval, independent of \(i\). As in the one-count method,
\[
 \Pr(A)=\frac{H}{2W}\left(\frac{q-1}{2}\right)^{99}\ge2^{-108}.
\]
The \(q\)-divisibility bit switches upward at \(x=qm+(q+1)/2\). The low \(q\)-digit crosses the onset of a carry there, while on the earlier side no digit causes a carry. There is no wrap within this window, either at \(W\) or in the low \(q\)-digit. Put \(j=2m+1\), so \(2x-1=qj\). Conditional on \(A\) and the other digits of \(m\), the low digit ranges over \((q-1)/2\) successive integers. Multiplication by 2 is invertible modulo \(p\). Consequently
\[
           \sup_{u\bmod p}\Pr(j=u\bmod p\mid A)
                     \le 1/p+2/(q-1)\le4/p.
\]

We show that with probability at least \(\Pr(A)/32\) the full binomial bit has the same single upward switch on \(A\). For \(q\ge p^{5/4}\), the two successive high base-\(p\) digit blocks in the one-count proof fail to guarantee a \(p\)-carry throughout the window on a set of unconditional probability \(<2^{-118}\) in this bin. Subtracting that probability suffices.

For \(q<p^{5/4}\), it is enough that \(\{x/p^2\}\) belongs to \(I=[0.51,0.99]\), with braces denoting fractional part. Every site within \(H\) of \(x\) then has its residue modulo \(p^2\) above \(p^2/2\), since \(H/p^2\le p^{-3/4}/32\). The factorial valuation formula gives a \(p\)-carry there. Write \(J=(q-1)/2\). Two elementary counts give \(\Pr(\{x/p^2\}\in I\mid A)\ge1/32\).

- If \(q\ge1.1p\), vary the low digit of \(m\) and freeze all others. The \(J\) points are a translated progression of step \(\Delta=q/p^2\le p^{-3/4}\) on the unit circle. Its unrolled length \(u=J\Delta\) exceeds \(0.60\) for sufficiently large \(p\). A real interval of length \(0.60<u<1\) meets the periodic copies of \(I\) in length at least \(u-0.52\). For \(u\ge1\) the intersection length is at least \(0.48\lfloor u\rfloor\ge0.24u\). Replacing length by \(\Delta\) times the point count costs at most \(2(\lceil u\rceil+1)\Delta\), by counting each component separately. The resulting fraction exceeds \(1/32\).
- If \(p<q<1.1p\), vary the next digit of \(m\) and freeze all others. Now the step modulo one is \(\Delta=(q^2-p^2)/p^2\), with \(4/p\le\Delta<0.21\). There are at least \(T=\lceil1/\Delta\rceil\) points since \(J\Delta>1\). Any \(T\) consecutive points have all circular gaps at most \(\Delta\). Thus at least \(0.48/\Delta-1\) of them lie in \(I\), a fraction at least \((0.48-\Delta)/(1+\Delta)>1/5\). Disjoint full blocks of \(T\) cover at least half the indices.

At the useful scale pair, the conditional probability of a bad density reading is at most \(2^{-120}\). This follows by dividing the unconditional exception allowance by the probability of this pair, which is at least \(S^{-2}\). Let \(G\subseteq A\) be the event of both the preceding \(p\)-carry guarantee and an accurate reading. It has probability at least \(\Pr(A)/40\). Conditioning can increase the atom bound by at most \(\Pr(A)/\Pr(G)\), giving
\[
                 \sup_{u\bmod p}\Pr(j=u\bmod p\mid G)\le160/p.
\]
All probabilities in this paragraph are within the useful scale bin. The construction allows errors concentrated on particular starts or digits. Independent input records remain independent after conditioning each record on its own event \(G\).

## Recovering the common prime by lattice reduction

Try all public pairs with \(H\le W\), taking \(k\) fresh records in each bin. A record in a chosen bin costs at most \(S^2\) expected input records by rejection on the public exponents. Round \(H\) times each estimate to the nearest integer \(c_i\) and clip to \([0,H]\). On an accurate reading, the resulting absolute count error is at most \(2H\,2^{-B}/128\), since rounding to a nearest integer at most doubles the distance to an integer target. For an upward switch with true count \(C_i\), its site equals \(z_i+H-C_i\). Form the ordinary integers \(a_i=2(z_i+H-c_i)-1\). On \(G_i\) we have
\[
                   |a_i-qj_i|\le H\,2^{-B}/32 .
\]

Set \(P=n/(32H)\), \(\delta=2^{-B}\), and take the rational lattice of rank \(k+1\) consisting of
\[
 \left(\frac{t}{P},\frac{t a_1/n-b_1}{\delta},\ldots,
                    \frac{t a_k/n-b_k}{\delta}\right),
                 \qquad t,b_i\in\mathbb Z .
\]
Clear a common denominator to apply LLL and then restore the scale. The basis consists of the coordinate columns for the integer variables. Its bit length is polynomial in \(L\). At the useful bin \(p<P\le2p\). Conditional on all \(G_i\), the choice \(t=p,\ b_i=j_i\) gives length at most \(\sqrt{k+1}\), by \(H<q/32\). The first LLL vector has length at most \(R=2^{k/2}\sqrt{k+1}\le2^{2k}\). It has \(t\ne0\) because any nonzero purely vertical vector has length at least \(1/\delta>R\). Also \(|t|\le RP\le2Rp<n\) since \(q\ge\sqrt n\), for sufficiently large \(L\) in the stated range of \(k\).

For every such vector, the estimates imply
\[
                 \left\|\frac{t j_i}{p}\right\|_{\mathbb R/\mathbb Z}
               \le R\delta+\frac{|t|}{n}|a_i-qj_i|\le2R\delta.
\]
For a fixed nonzero \(t\bmod p\), multiplication permutes residue classes, so the probability of these inequalities for all \(i\), conditional on all \(G_i\), is at most \([160(4R\delta+1/p)]^k\). Union over just \(p-1\) residues, since these necessary inequalities involve only the residues of \(t\) and \(j_i\). The resulting bound is less than \(1/4\). Indeed, it is at most the larger of \(p(1280R\delta)^k\) and \(p(320/p)^k\). The first is \(<1/8\) by the choices of \(B,R\) and \(p\le2^L\). The second is \(<1/8\) for \(k\ge2\) after constant trial division. Thus with conditional probability at least \(3/4\) the LLL vector has \(p\mid t\), and \(0<|t|<n\) gives a proper gcd.

One traversal of the public bins succeeds with probability at least \((3/4)(2^{-108}/40)^k\). The per-traversal expected record count is at most \(kS^4\), and lattice reduction and the final gcd tests use polynomially many bit operations per bin. Independent traversals give the claimed expected total bounds, with every candidate checked. The computation uses an upper bound on the conditional residue probabilities at the useful bin. It takes fresh records with the reported counts and their public addresses as its only oracle data.
