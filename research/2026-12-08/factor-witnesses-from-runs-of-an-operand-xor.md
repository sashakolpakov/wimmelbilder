# Recovering a factor from runs of the operand XOR

Suppose \(N\) is odd and the two sought operands \(x,y\) are positive odd integers below \(2^n\), padded to a supplied common width. Given an \(n\)-bit mask \(h\), the task is to find a proper divisor from a pair satisfying both \(xy=N\) and \(x\mathbin{\mathrm{XOR}} y=h\), or certify that this mask supplies none. All costs include testing unsuccessful prefixes. A mask describing a genuine pair is an additional input to this algorithm.

If bit zero of \(h\) is one, there is no pair. If \(h=0\), test the integer square root. If \(h=2^n-2\), every eligible pair has \(x+y=2^n\), so solve the integer quadratic with that sum and product \(N\). In both cases verify the bounds, proper divisibility and original mask. For the other even masks define
\[
 v_- = \min\{j\ge1:h_j=1\},\qquad v_+=\min\{j\ge1:h_j=0\},\qquad w=\max(v_+,v_-).
\]
These minima use positions below \(n\). For every odd pair of this mask, \(v_2(x-y)=v_-\) because the two words first differ there. Also \(v_2(x+y)=v_+\). Bit zero starts a carry, every following complementary pair propagates that carry and produces a zero sum bit, and the first equal pair produces a one sum bit.

## Initial square congruence

Let \(\sigma=1\) when \(w=v_-\), and \(\sigma=-1\) otherwise. The valuation of \(y-\sigma x\) is exactly \(w\). Modulo \(2^{w+1}\), the product condition and oddness of \(x\) imply
\[
 y\equiv \sigma x+2^w,\qquad x^2\equiv \sigma(N-2^w).
\]
List all odd square roots to this precision by trying both children of each root at each width. There are at most four roots at every width. Indeed, for two odd roots the product of their sum and difference vanishes modulo the current power of two. At width at least three one of these two factors has valuation one, so the roots agree up to sign modulo the preceding power. The first two widths are immediate. For each candidate prefix of \(x\), compute the matching prefix of \(y\) by XOR and check the original product congruence. This supplies at most four initial prefixes in polynomial bit work. If it reaches width \(n\), test the full integer products directly.

## Lifting a constant run

Partition the bits remaining above width \(w+1\), starting at index \(w+1\), into maximal runs of constant mask bit. For a run with positions \([a,b)\), let \(r,s\) be the fixed low \(a\)-bit prefixes of \(x,y\). Write \(\epsilon=1\) on a zero run and \(\epsilon=-1\) on a one run. Through width \(b\) one has
\[
 y\equiv \epsilon x+C\pmod{2^b},\qquad
 C=\begin{cases}s-r&\epsilon=1,\\s+r-2^a&\epsilon=-1.\end{cases}
\]
For either sign use \(F(z)=\epsilon z^2+Cz-N\). For two candidate extensions \(z,z'\) of \(r\), the divided difference of this polynomial is \(\epsilon(z+z')+C\). Modulo \(2^a\) this equals \(s+\epsilon r\), with known valuation \(v=v_+\) on a zero run and \(v=v_-\) on a one run. Since \(v<a\), the divided difference has exactly this valuation. Thus any two roots at an intermediate width \(a\le j\le b\) in this prefix agree modulo \(2^{j-v}\). There are at most \(2^{\min(v,j-a)}\) such roots among the extensions of \(r\). Trying both children at each bit and retaining the roots gives polynomial work per tested prefix, including when every child fails.

On the final run one may instead solve a single **integer** quadratic for each incoming prefix. The exact intercept is \(s-r\) on a zero run and \(s+r+2^n-2^a\) on a one run. The latter follows by complementing the upper \(n-a\) bits. Test the at most two integer roots against the prefix, full mask, product, bounds and properness. With \(\ell_j\) the lengths of the remaining nonterminal runs and \(v_j\) their corresponding valuations, the resulting bit work is at most
\[
 2^{\sum_j\min(v_j,\ell_j)}\operatorname{poly}(n,\log(N+1)).
\]
The constant number of initial roots and the linear total number of lifting levels are included. The sum is empty when the initialization leaves at most one run.

## Acquisition and the factor chart

For example, fix \(h=2^n-2^m\) with \(1<m<n\). Initialization and at most one final run suffice, even for \(m\) close to \(n/2\). On the affine chart imposing this XOR and oddness alone, each individual operand still ranges over all odd \(n\)-bit words with leading zeros permitted. The joint relation gives a polynomial witness test for this mask.

More generally a written affine chart with two affine operand readouts supplies an affine image for their bitwise XOR by Gaussian elimination. If its dimension is \(d\), enumerate its \(2^d\) masks. A cap \(K\) on the displayed run sum can be checked before each lift and expensive masks skipped. One actual proper pair whose mask meets the cap suffices for success, including when unrelated pairs sharing a mask also pass divisibility verification. Total work is at most \(2^{d+K}\operatorname{poly}(n,\log(N+1),\text{written size})\), plus acquisition of the chart. Alternatively one may enumerate all even masks with at most a given number of changes and charge that inventory. No uniform theorem puts the dimension, run cost and chart construction in the required factoring budget on every composite.
