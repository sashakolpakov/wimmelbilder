# Exact prefix signs from nonzero digit weights

**Result.** A program accepts a pair of nonzero signed integer weights at each binary digit and reports one bit, whether the resulting weighted sum is strictly positive. Given a bound on the size of the original weights, **exactly \(k+1\) queries suffice in the worst case** to determine the strict sign predicate on a prefix of \(k\) bits. The construction works for any \(k\) specified positions. The matching lower bound allows arbitrary signed input populations and already holds when a single input weight equals \(+1\) or \(-1\).

This is a finite measurement result from the December 7 peer discussion. The sibling workspace's signed-window algorithm uses restricted sums to obtain a witness. Here the question is how to implement one such restriction when the program accepts only nonzero digit weights. [Signed-window proof](../morerumor/SIGNED_ROOT_WINDOW_SELECTION.md)

## Inputs and cost

Let \(w_x\) be rational weights on a finite set of binary addresses. At each address the desired restriction fixes the values of \(k\) specified digits. For \(S\subseteq\{1,\ldots,k\}\), let \(a_S\) be the total of the weights at addresses differing from the requested values at exactly the positions in \(S\), after clearing a common positive denominator. Thus the \(a_S\) are integers. Assume a supplied integer bound \(H\ge\sum_S |a_S|\). A bound on the sum of absolute cleared input weights also suffices. The desired answer is \(1\{a_\varnothing>0\}\).

One query gives \(1\{\sum_x w_x\prod_i u_i(x_i)>0\}\) for supplied pairs of nonzero signed integers \(u_i(0),u_i(1)\). Unspecified positions use weight one. Additional fixed nonzero digit weights may be absorbed into the original \(w_x\) if their effect is included in \(H\).

## Construction

Take an integer \(B>\max(1,H)\). Use nodes \(x_j=2j\) for \(0\le j\le k\) and poles \(y_i=2i-1\) for \(1\le i\le k\). In query \(j\), digit \(i\) receives weight \(B|x_j-y_i|\) for a match and \(\operatorname{sgn}(x_j-y_i)\) for a mismatch. Return true exactly when all \(k+1\) bits are true.

After division by the positive product of all match weights and multiplication by the common denominator, the queried sum at node \(x_j\) equals \(L(x_j)\), where

\[
L(x)=\sum_S \frac{a_S}{B^{|S|}\prod_{i\in S}(x-y_i)} .
\]

If \(a_\varnothing>0\), then \(a_\varnothing\ge1\). At every node, \(|L(x_j)-a_\varnothing|\le H/B<1\), so every bit is true. To prove the converse, multiply \(L(x)\) by \(D(x)=\prod_i(x-y_i)\). The coefficient of \(x^k\) in the resulting polynomial is \(a_\varnothing\). Lagrange interpolation at the \(k+1\) nodes gives

\[
a_\varnothing=\sum_{j=0}^k \mu_j L(x_j),\qquad
\mu_j=\frac{\prod_i(x_j-y_i)}{\prod_{m\ne j}(x_j-x_m)}>0 .
\]

The numerator and denominator each have exactly \(k-j\) negative factors. Hence all bits being true certifies \(a_\varnothing>0\), including when some of the original weights cancel. This implication holds for every positive \(B\). The size bound on \(B\) ensures that every positive target is accepted.

The program needs only the signs. The interpolation weights appear in the proof. For \(k\ge1\) every added weight has magnitude at most \(B(2k-1)\). Writing the \(k\) active weight pairs in each of \(k+1\) queries takes \(O(k^2\log(2Bk))\) bits overall, apart from position labels or a required full-length query format. The running time also includes every evaluation of the underlying weighted sum at these integer sizes. For \(k=0\), one query with unit weights suffices.

## Matching lower bound

Take an address consisting of just the \(k\) specified digits, with the requested address encoded by the empty mismatch set. The input consists of one unknown signed weight at one unknown mismatch set \(S\). Its total absolute weight is one. Compare every experiment to the reference input \(+1\) at the requested address.

On the reference path of an adaptive procedure, form an \(r\)-by-\(k\) binary matrix \(M\) from its first \(r\) queries. An entry is one when that query assigns opposite signs to the two values at that digit. Relative to the reference responses, a singleton at \(S\) flips the bit vector by \(M\mathbf1_S\) over \(\mathbb F_2\). A negative singleton also flips every bit. All these singleton readings are nonzero because every digit weight is nonzero.

Suppose the procedure stops with \(r\le k\) on the reference, for \(k\ge1\). If \(M\) has rank below \(k\), a nonempty \(S\) in its kernel gives an indistinguishable positive singleton. If it has rank \(k\), then \(r=k\) and the solution of \(M\mathbf1_S=\mathbf1\) gives an indistinguishable negative singleton at a nonempty \(S\). In both cases the procedure receives the same responses and follows the same adaptive path, yet the required predicate is false. This proves the lower bound. For a randomized zero-error procedure the same argument holds almost surely on the reference path, by simultaneous correctness on the finite family of singleton inputs. For \(k=0\), distinguishing a positive and a negative weight requires one query.

An exact-arithmetic check of the interpolation identity and the strict predicate covered all 6,654 tables with weights in \(\{-1,0,1\}\) for \(0\le k\le3\).

The negative singleton in the full-rank case matters. With a promise that the total weight is nonnegative, the positive-singleton argument alone gives a lower bound of \(k\). If all available digit weights must instead be strictly positive, every positive singleton gives the same positive sign on every query, regardless of its address.

## Relation to witness search

Suppose the original population is nonzero, its total is nonnegative, and the cleared sum of absolute weights is at most \(H_0\). For \(D\ge1\), put independent uniform integer weights from \(1\) to \(4D\) on the one-bit values and unit weights on the zero-bit values. The tilted sum evaluates a nonzero multilinear polynomial, so it is nonzero with probability at least \(3/4\). Queries with opposite overall signs identify a nonzero result and its sign. Repeating this test \(O(\log(1/\eta))\) times bounds the probability of missing a nonzero source by \(\eta\).

Starting with a strict sign, test one child at each level for that same sign. If the child fails, its sibling has the parent's strict sign. The positive tilts preserve each leaf's sign. If the resulting leaf has negative weight, its siblings along the path partition its complement, whose untilted total is positive. Test these siblings for positive total, then follow positive children to a positive leaf.

Each restricted sign takes at most \(D+1\) full queries by the construction above. The complete search takes \(O(D^2+\log(1/\eta))\) sign queries and requires no zero digit weights. For the tilted stages one may use the bound \(H_0(4D)^D\). All calls must support the resulting signed integer sizes. A positive witness found this way is genuine. An identically zero source always gives zero, and an empty report after a finite random initial test has the stated one-sided error.

The arithmetic interval problem in the main workspace has a different input interface. The exact sign of a full signed weighted sum at the required cost is still an additional hypothesis there. [Arithmetic search status](semiprime-recovery-2026-12-01/progression-jacobi-interval-search.md#the-interval-theorem-still-missing)
