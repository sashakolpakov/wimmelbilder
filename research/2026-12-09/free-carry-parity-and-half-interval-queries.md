# Free carry parity and a half-interval comparison

Four queries on a single multiplication chain with both endpoint carries free determine the exact number of divisors in a supplied odd-address interval. The input mark reads one parity bit. The output mark compares twice the outgoing carry with the address. Both are inexpensive to evaluate on an acquired record. The remaining arithmetic question is how to evaluate their **joint signed sum over addresses** within the desired work bound.

Let \(N\) be odd and composite, \(L\) its bit length, \(H=2^L>N\), and \(I\) an interval of odd addresses between \(3\) and \(X=\lfloor\sqrt N\rfloor\). Each public word \(0\le v<2H\) is written to the same width \(L+1\). For odd \(a\in I\), the actual block relation is
\[
                   2H D+v=C+ab,\qquad 0\le C,D<a,\qquad 0\le b<2H .
\]
Each incoming carry \(C\) has one outgoing carry \(D_v(C)=[(2H)^{-1}(C-v)]_a\), with one selector \(b\) and a unique internal trajectory. Here \([\cdot]_a\) denotes the canonical residue. [Written block and free-state sampling law](wimmelbilder/notes/carry-prefix-pools.md)

## Four actual words

Set \(f(x)=(-1)^x\) on the canonical carry values and define \(g_a(D)\) to be \(+1\) when \(2D<a\) and \(-1\) otherwise. Since \(a\) is odd, \(g_a(D)=f([2D]_a)\). The requested sum is
\[
 Z_I(v)=\sum_{a\in I}\sum_{C=0}^{a-1} f(C)g_a(D_v(C)).
\]
The comparison can be evaluated by an ordinary binary comparator on the physical digits of \(a,D\), including in a least-significant-digit traversal via a subtraction borrow. The first sign is a literal input carry bit. Equivalently, \((-1)^C=(-1)^{v+b}\) uses the lowest selector bit and a known public sign.

For \(0\le v<H\) put \(S=[H^{-1}(C-v)]_a\). The two output marks for \(v,v+H\) are \(f(S)\) and \(f([S-1]_a)\). They sum to \(2\mathbf1_{S=0}\) because the canonical parity alternates except at the single wrap on an odd cycle. Summing their products with \(f(C)\) over the incoming carry gives \(2f([v]_a)\). Applying the same wrap identity at \(v=N,N-1\) proves
\[
 \#\{a\in I:a\mid N\}=\tfrac14\{Z_I(N)+Z_I(N+H)+Z_I(N-1)+Z_I(N-1+H)\}.
\]
All four words lie in \([0,2H)\), including when \(N=H-1\). Absolute errors strictly below \(1/2\) per signed sum suffice to recover the count by rounding. More generally it suffices to control the absolute error of their **sum** strictly below two.

### The midpoint contributes the entire signal

The highest selector bit is one exactly when \(2HD+v\ge Ha\). For \(v<H\) its sign agrees with \(g_a(D)\). For \(H\le v<2H\), \(g_a(D)\) exceeds that sign by two at \(D=(a-1)/2\) and agrees elsewhere. At this distinguished output the incoming carry equals \([v-H]_a\). Replacing the comparator by the highest selector sign would therefore delete exactly \(4\mathbf1_{a\mid N}\) from the four-query sum at address \(a\). Indeed the replacement signs cancel within each pair \(v,v+H\) even at fixed \(C\), since \(b=[a^{-1}(v-C)]_{2H}\) changes by \(H\) modulo \(2H\). This identifies the arithmetic information lost by that simplification.

## An alternative with two literal parity marks

For \(M=N-1,N,N+1\), join a word-\(M\) chain and a zero-word chain at the same address and **same free output**. Use a common power-of-two radix \(K>N+1\). Their inputs are \([KD+M]_a\) and \([KD]_a\). As \(D\) varies, the second input runs over every canonical residue. The two input parities hence have unnormalized correlation
\[
 U_a(M)=\sum_{A=0}^{a-1}f(A)f([A-M]_a)=(-1)^r(a-2r),\qquad r=[M]_a.
\]
Autocorrelating the identity \(f(A)+f([A-1]_a)=2\mathbf1_{A=0}\) gives \(U_a(N-1)+2U_a(N)+U_a(N+1)=4\mathbf1_{a\mid N}\). Thus three joined-chain queries suffice with literal parity at both free inputs. With \(q=\lfloor M/a\rfloor\) fixed, \(r=M-qa\) is affine in \(a\) and its parity is fixed over odd \(a\). Each constant-quotient interval can be summed exactly in polynomial bit work. All quotient intervals visited have to be counted.

## What is already priced

An interval containing no eligible address has count and signed sum zero. The sampling statement below assumes at least one eligible address.

The existing free-state pool samples \((a,D)\) uniformly from the \(V_I=\sum_{a\in I} a\) legal pairs. For each sampled pair, modular reduction computes both marks of either construction in polynomial bit work. This supplies an unbiased bounded sample of the desired correlation **divided by \(V_I\)**. In the four-query identity one can also couple the two pairs by subtracting one from the incoming carry modulo \(a\) for the words based at \(N-1\). The four actual signs then sum pointwise to \(4\mathbf1_{C=0}\mathbf1_{a\mid N}\). Under this particular joint sampling scheme a nonzero record occurs with probability \(\#\{a\in I:a\mid N\}/V_I\). [Counting and unranking](wimmelbilder/notes/carry-prefix-pools.md#3-exact-unranking-and-the-width-convention)

For any supplied \(a\), the single-chain sum also has an exact Euclidean evaluation. Write \(n=(a+1)/2\) and \(Y_j=2Hj+v\). The sum is
\[
  2(-1)^v\left[n-2\sum_{0\le j<n}\lfloor Y_j/a\rfloor+4\sum_{0\le j<n}\lfloor Y_j/(2a)\rfloor\right]-1.
\]
Indeed \(f([Y_j]_a)=(-1)^{v+\lfloor Y_j/a\rfloor}\), and over the entire output range the incoming sign sums to one. Each of the two floor sums costs polynomial bit work at that address. Summing this expression over an interval presents the variable denominators \(a,2a\). The saved polynomial-time aggregate for one free selector interval uses a fixed dyadic denominator. [Floor-sum scope](wimmelbilder/notes/carry-mask-composition.md#2-a-genuine-aggregate-over-unknown-a-with-free-incoming-state)

## Small output for a factoring receiver

The same identities hold modulo the odd integer \(m=2L+1\), where four is invertible. Partition the eligible addresses into dyadic bands. The band containing the least prime factor \(p\) has upper endpoint below \(2p\), so every divisor of \(N\) in it is a prime. Its positive count is at most \(L\), hence nonzero modulo \(m\). An interval with nonzero count modulo \(m\) has a child with nonzero count modulo \(m\). Scanning bands and descending thus returns a singleton, verified by division. Only polynomially many interval queries are needed. A uniformly reliable source can also be used with its failure probabilities and retry work charged. [Least-prime band and small-residue receiver](semiprime-recovery-2026-12-01/small-residue-moments-for-exact-factor-rectangles.md)

An all-input evaluator for the indicated residues in total expected \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) bit work over the attempt would suffice. The proof identifies the required observable, provides its exact pointwise evaluation and normalized sampler, and leaves its unnormalized interval residue at that cost open.
