# Negative-binomial grade intervals on narrow mode ranges

A finite grade interval containing interior modes can be summed to relative accuracy, and sampled exactly, at a cost controlled by the range of modes on the supplied operand domain. On a balanced angular interval of width \(\Delta\), the number of curvature blocks for relative error \(\varepsilon\) is \(O(1+\sqrt{E/\varepsilon}\,\Delta)\). Integer feasibility can also skip gaps in the set of modes.

Use the lattice sites of a written convex rational polygon intersected with \(2\le x\le y<N,\ xy\ge N\). For binary integers \(E>F\ge0\), \(v=x\) or \(y\), and \(g\ge0\), set
\[
 a_g(x,y)=\binom{E+g-1}{g}v^F y^{-2E}(1-x/y)^g,\qquad 0^0=1 .
\]
The requested mass is \(\sum_{z}\sum_{g=l}^u a_g(z)\) for binary \(0\le l\le u\). At each supplied grade the lattice sum on additional rational halfspaces has a deterministic relative evaluator, and the site weights have a samplable vertical envelope of known compact dyadic volume within a constant factor of their sum. These operations include the binomial scale. Integer feasibility detects empty support. [Single-grade evaluator](semiprime-recovery-2026-12-01/beta-mixture-of-convex-affine-queries.md) · [Envelope and monotone-grade construction](monotone-grade-sums-for-canonical-product-powers.md)

## One curvature block

A singleton uses the single-grade source. On a longer block \([i,j]\), for \(x<y\) write \(d_g=\log(a_{g+1}/a_g)\). Then
\[
 d_g=\log(1-x/y)+\log((E+g)/(g+1)),\qquad
 d_g-d_{g+1}=\log\!\left(1+\frac{E-1}{(g+1)(E+g+1)}\right).
\]
For \(g\ge i\) the difference lies between zero and \(D_i=(E-1)/[(i+1)(E+i+1)]\). First take the words with \(d_{j-1}\ge0\), then the remaining words with \(d_i\le0\). Use the affine comparison \((E-1)y\ge(E+g)x\) for a nonnegative log ratio and its reverse for a nonpositive one. The diagonal belongs to the decreasing side, including when every grade in the block vanishes. Strict comparisons are integer affine halfspaces. Each of the two pieces is monotone in its indicated direction. On the residual angular slab \(d_i>0>d_{j-1}\), which implies \(|d_g|\le (j-i)D_i\) throughout the block and
\[
 \big|\log(a_g/a_i)\big|\le D_i(j-i)^2\qquad(i\le g\le j).
\]
For \(E=1\) all words are decreasing and the residual is empty.

Choose \(\eta=\varepsilon/16,\ 0<\varepsilon\le1/2\). If \(D_i(j-i)^2\le\eta\), use \((j-i+1)a_i\) on the residual slab. Its ratio to the exact sum there lies in \([e^{-\eta},e^\eta]\). On each monotone piece, order ranks from the heaviest end and group \(1+\lfloor\eta s\rfloor\) consecutive ranks starting at rank \(s\), shortening the final group. Use the first grade of each group with its integer multiplicity. Every initial segment of ranks of length \(t\) is overcounted by at most \(\eta t\). Integration over level sets gives a factor between \(1\) and \(1+\eta\) for every word. Each monotone piece needs \(O((1+\log(j-i+1))/\eta)\) anchors. When the residual slab has no lattice sites, the same monotone computation covers a block of any length. Summing positive anchor masses evaluated to relative error \(\eta\), and allowing another relative \(\eta\) for numerical accumulation, gives relative error below \(\varepsilon\) for the entire inventory. All comparisons defining the slabs and the curvature block lengths use rational data.

For an exact joint draw of \((g,z)\), use the same construction with the fixed \(\eta=1/16\). For each monotone rank group assign every grade a copy of its heaviest grade's vertical envelope on that piece. On the residual assign every grade a copy of the lower endpoint envelope with heights multiplied by two. It covers \(a_g\) pointwise since \(e^\eta<2\). The residual proposal volume is at most \(2e^\eta\) times the single-grade envelope constant times its true total. The monotone groups together have the corresponding constant times \(1+\eta\) overhead. Choose each group with probability proportional to its known volume including its grade multiplicity, choose a uniform grade in the group, and draw a site and height from the assigned envelope. Accept a point in the required domain when its height is at most \(a_g(z)\). Accepted volume at each address is exactly its weight. Zero-volume groups are omitted, and a zero total is reported directly. The cited envelope construction prices the exact dyadic choice among groups with disparate exponents and lazy height comparisons at a binary grade. Doubling the heights just shifts their binary exponent. Global rejection has constant expected repetitions.

## Finding the blocks

For \(E>1\), let \(\mu=(E-1)(y/x-1)\). The largest integer mode of the word is \(m=\lfloor\mu\rfloor\), since \(d_g\ge0\) exactly when \(g+1\le\mu\) off the diagonal. This convention includes integral ties and the mode zero on the diagonal. A block with a nonempty residual has a realized \(m\) in its interior. In particular an interval with no realized modes costs only the two monotone pieces, whatever its length.

One may restrict curvature tiling to the intersection of \([l,u]\) with a given enclosing mode interval, treating the two exterior grade intervals as whole monotone tails. Starting at its first grade \(i\), use blocks of
\[
 1+\left\lfloor\sqrt{\eta(i+1)(E+i+1)/(E-1)}\right\rfloor
\]
grades, always clipping the final block. This formula gives singletons automatically at fine tolerances. An exact enclosing interval can be computed by testing the domain. For integer \(a\le b\), existence of a word with \(a\le m\le b\) is feasibility on the same domain with the two extra guards
\[
 ax\le(E-1)(y-x)<(b+1)x .
\]
They are rational halfspaces and can be closed integrally. The bound \(0\le m<EN\) and bisection give the extremal realized modes in polynomial bit work. An empty domain is handled first.

Alternatively, starting at the smallest uncovered grade, find the first realized mode in the remaining interval by the same feasibility test and bisection. Process the gap before it as one mode-free interval and start a curvature block at the realized mode. Repeat after that block. An empty remaining mode set finishes the range as one last gap. Thus \(K\) occupied curvature blocks generate at most \(K+1\) gaps, with \(O((K+1)(1+\log(u+2)))\) fixed-dimensional feasibility calls. For either choice of tiling the number of anchor calls is \(O((K+1)(1+\log(u+2))/\eta)\), taking \(K\) to be the number of central blocks in the first choice. The remaining arithmetic and relative evaluations cost polynomial work per call in the written polygon, \(\log N,\log(E+1),\log(u+2)\), and \(1/\varepsilon\), with logarithmic guard bits for the number of calls. Sampling uses the fixed tolerance above, and expected polynomial work in the resulting inventory and written sizes. An infinite upper interval can instead finish from \(\max(l,1+\max m)\) with the previously priced decreasing tail and its exact geometric envelope. [Infinite monotone tail](monotone-grade-sums-for-canonical-product-powers.md)

In particular suppose \(1+c\le y/x\le C\) on the domain for fixed \(c>0,C<\infty\), and \(\log(y/x)\) lies in an interval of width \(\Delta\). The integer mode range has diameter \(O(1+E\Delta)\), by the mean-value theorem. For \(E\ge2\) its grades satisfy \(i+1=\Theta(E)\), and each unclipped central block has \(\Omega(\max(1,\sqrt{\eta E}))\) grades. Hence \(K=O(1+\min(E,\sqrt{E/\varepsilon})\Delta)\). For exact sampling take \(\varepsilon\) constant in this inventory. The domain and its ratio bounds may depend on \(N\). Rational linear guards on \(y/x\) suffice, or the extrema can be discovered on the actual sites as above. These costs apply to the supplied domain. A search that first selects a domain containing a desired factor also incurs that selection cost.
