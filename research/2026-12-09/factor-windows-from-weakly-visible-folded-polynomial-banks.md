# Factor windows from weakly visible folded polynomial banks

Let \(N\) be an odd composite of bit length \(L\), \(B=2^L\), \(M=4B^2\), and consider the odd inverse graph \(xy=N\bmod M\) on \(1\le x,y<M\). At the folded label \(c=[x+By]_M\) each odd integer \(1\le c<M\) occurs once. A proper true pair \(x=q,\ y=p,\ pq=N,\ p,q>1\) has
\[
 c=q+Bp,\qquad \lfloor c/B\rfloor=p,\qquad 3\le p,q\le N/3<B/3.
\]
Here \(p\) can be any divisor. A supplied row \(v(c)\) of complex-rational polynomials of degree at most \(d\) is weighted by a common nonnegative scalar \(w(c)\). Suppose \(w\) is given by a product of absolute values of written real rational-coefficient polynomials raised to signed binary integer powers, without a pole on any occupied label. For a label set \(I\) put \(G(I)=\sum_{c\in I}w(c)v(c)^*v(c)\), counting only the odd labels. The result also applies whenever the positive support can be partitioned into a paid list of monotone runs on this grid. [Global Gram and sampling construction](semiprime-recovery-2026-12-01/global-polynomial-banks-on-folded-inverse-sums.md) · [Even-slope indexing](even-slopes-and-physical-sums-on-the-dyadic-inverse-graph.md)

There is a deterministic procedure with bit work polynomial in the written inputs, all numerical polynomial degrees and \(L\). It either returns a verified proper divisor or establishes the following simultaneous inequalities. Write \(I_h\) for the labels with \(2^h\le\lfloor c/B\rfloor<2^{h+1}\), \(0\le h<L\), and \(T_h\subset I_h\) for the labels of proper true pairs. With \(W_h=2^{\lfloor h^2/L\rfloor}\),
\[
 G(T_h)\ \preceq\ \frac{C(d+1)^2}{B}
       \min\!\left(1,\frac{L}{W_h}\right)G(I_h)
 \tag{1}
\]
for an absolute constant \(C\). A direction exceeding this bound forces the search to succeed, even if its coefficients are unknown. No numerical dependence on the reciprocal of the true energy fraction enters the search. Each band uses its own bound, and the total true Gram can also be bounded by summing the right sides.

## Endpoint tests

Partition the occupied odd labels in each band into contiguous positive-support runs on which \(w\) is monotone. For the written product, split at roots of its active polynomials and of the numerator of \((\log w)'\) after clearing their product denominator. The degrees involve the sum of the factor degrees; the binary exponents multiply coefficients. Real root isolation and comparison with the grid produce the runs in polynomial bit cost. Treat an occupied zero by its weight, omit zero-weight sites, and choose either endpoint on a constant run. Roots strictly between grid sites can also be used as cuts. This construction retains both ends of each clipped run even on a short band.

For a run in band \(h\) let \(c_e\) be an odd site at the heavier end, and take
\[
 K_h=\max(1,\lfloor BW_h/4\rfloor).
\]
Search every integer \(p\) in the exact band obtainable as \(\lfloor c/B\rfloor\) from a label of the run within \(K_h\) odd-grid steps of \(c_e\). It suffices to enclose this range by rounding the two physical endpoints \(c_e\pm2K_h\) and clipping to the band. The interval contains \(O(W_h)\) integers, hence meets only \(O(1)\) aligned windows of length \(W_h\). Search them by the small-root divisor-window algorithm and check properness by integer division. This prices every endpoint, including unsuccessful ones. If \(w\) has no positive labels in a band, its Gram is zero. [Uniform divisor-window construction, §2](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof)

We use a second consequence of that window proof. A length-\(W_h\) window in this band contains \(O(L)\) *actual divisors* of \(N\), regardless of primality. For \(W_h<8\) this follows directly. Otherwise the proof partitions the window into eight residue classes modulo eight. On each, all divisor candidates are roots of one nonzero univariate polynomial of degree less than \(4L\); the divisibility argument only requires that the target divide \(N\). A fixed multiple of \(W_h\) has the same bound up to an absolute constant after clipping to the band. The cost and the cardinality assertions serve different purposes here.

## Energy after all endpoint tests fail

On a string of \(K\ge1\) consecutive, equally spaced real grid sites, any complex polynomial \(P\) of degree at most \(d\) satisfies
\[
 |P(z_0)|^2\le\frac{C_0(d+1)^2}{K}\sum_{z\ {\rm on\ string}} |P(z)|^2
\]
at every site \(z_0\). Indeed apply the first-derivative Markov inequality to the real polynomial \(|P|^2\) of degree at most \(2d\) on the interval between the extreme sites. If \(K\) exceeds a sufficiently large constant times \((d+1)^2\), a subinterval containing order \(K/(d+1)^2\) sites has values at least half the continuous maximum. For smaller \(K\) the single summand at \(z_0\) suffices after increasing \(C_0\). [Markov's inequality, Theorem 1](https://www.ms.uky.edu/~larry/paper.dir/markov.baks/markov.pdf#page=1)

Fix a coefficient column \(a\) and write \(P(c)=v(c)a\). If the endpoint tests found no divisor, every positive-weight proper target in a run starts a string of \(K_h\) sites extending toward its heavier endpoint. Every site in the string has weight at least the target weight. Apply the preceding inequality at the target and multiply by its weight. A site in the run can belong only to target strings whose labels differ from it by at most \(2K_h\). Their \(p=\lfloor c/B\rfloor\) lie within an interval of \(O(W_h)\) integers in the band. There is at most one proper true label per \(p\), so the small-root cardinality bound gives overlap \(O(L)\). Summing the inequalities over targets and runs gives the \(L/W_h\) term of (1).

All these strings can instead be shortened to \(K_0=\max(1,\lfloor B/4\rfloor)\) sites. Distinct target labels differ by more than \(B\) since their odd \(p\)'s differ by at least two and their \(q\)'s are below \(B/3\). The short strings in each run are disjoint; different runs have disjoint sites. The same summation with unit overlap proves the other term. The algorithm works independently of \(a\), establishing (1) in Loewner order.

For example, on a balanced dyadic band with \(p\) comparable to \(\sqrt N\), \(W_h\) is of order \(N^{1/4}\) up to fixed constants. The bound after a failed search is then \(O((d+1)^2 L/(B N^{1/4}))\). This is a conditional method for recovering factors from a specified visible bank. Finding an input-dependent bank whose true-pair energy exceeds the band bound on every composite remains a separate problem.
