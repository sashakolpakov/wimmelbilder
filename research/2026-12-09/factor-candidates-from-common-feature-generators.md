# Factor candidates from common feature generators

A short list of actual operand words suffices whenever a true word escapes the integer span of the false features. The list can be built before specifying which words are true. This gives both a search procedure for a supplied bank and a bound on how many different target integers one common bank can detect.

## Generators drawn from actual words

Let \(\mathcal W\) be a finite legal domain of binary words of length \(n\), with a written guard that can be run in the feature program's digit order. Each word has a feature \(f(w)\in\mathbb Z^p\) given by a written layered integer matrix product. Put \(\Lambda=\operatorname{span}_{\mathbb Z} f(\mathcal W)\), \(k=\operatorname{rank}\Lambda\), and \(K=\max(1,\max_{w,j}|f_j(w)|)\) for a nonempty bank and domain. Any upper bound on \(K\) suffices. For \(k=0\) return an empty list and put \(H=1\). Otherwise write \(H=k^{k/2}K^k\).

For each prefix, compute the integer lattice of the features of its legal completions by propagating row lattices through the matrices and guard, adding incoming images at each state and taking Hermite normal forms. Only the legality guard is used. A prefix lattice is the sum of its two child lattices, so for any subgroup \(S\) a parent escaping \(S\) has a child escaping it. The same property holds for rational subspaces. Descending to a singleton gives an actual word with feature outside \(S\). The bit lengths of the canonical bases are polynomial in the written input, since actual prefix entries have polynomial bit length and their minors bound the bases. [Reachability and bit bounds](finding-factor-pairs-by-the-integer-span-of-false-readings.md)

First descend \(k\) times to collect rationally independent actual rows. Their integer span \(L_0\) has finite index \(I=[\Lambda:L_0]\le H\). Indeed, projection to columns of a nonzero \(k\)-minor is injective on their rational span. The projected \(L_0\) has index equal to that absolute minor in \(\mathbb Z^k\), and the projected \(\Lambda\) lies between the two. Hadamard's inequality gives the bound. Next descend for an actual word outside the current integer span until it equals \(\Lambda\). Each enlargement divides the remaining index by an integer at least two. Hence the list contains at most
\[
                         k+\lfloor\log_2 I\rfloor
                  \ \le\ k+\lfloor\log_2 H\rfloor
\]
words. Each descent takes \(O(n+1)\) lattice computations, including its initial containment test. The total bit work is polynomial in the written matrices, the explicit guard size and \(n\), including output. The index bound is used for analysis. Termination is tested by containment.

Rank alone cannot bound the size of an actual generating list. On \(a\ge2\) words choose distinct primes \(p_1,\ldots,p_a\) and the scalar features \(f(w_i)=\prod_{j\ne i}p_j\), given by a table. Every feature except \(f(w_i)\) is divisible by \(p_i\), so every generating list uses all \(a\) words. Their magnitudes enter the stated bound.

## How many target products can one bank detect?

For any truth predicate, if all listed words were false, their features would lie in the false lattice and so would every feature. Thus an escaping feature guarantees at least one true listed word. Testing the predicate on every list member recovers a witness, even when no separator or false-word test was supplied during list construction. A miss rules out escape for this bank and can still leave true words elsewhere.

Fix a common domain, a common decoding \(w\mapsto(X(w),Y(w))\), and one common bank. For each target \(N\), assign truth by \(X(w)Y(w)=N\). All the targets with an escaping word belong to the single list of **products** of the generators just constructed. Consequently there are at most \(k+\lfloor\log_2 H\rfloor\) such targets. The separating linear combination and its output modulus may be chosen separately for every \(N\). A finite menu of banks gives the union of their lists, charging every bank needed to construct that union.

For a full dyadic target band \(2^{L-1}\le N<2^L\), the proper-operand guard \(2\le X,Y<N\) can be replaced by the common guard \(2\le X,Y\le2^{L-1}-1\), using \(L\)-bit registers with leading zeros. Every proper factor pair survives because its operands are at most \(\lfloor N/2\rfloor\). The common guard is a subset of every original guard in the band, so removing its excluded words can only shrink the false lattice. This preserves any preexisting escape for the same feature map and otherwise common constraints. Other input-dependent intervals, pins, or decoding rules require a separate common representation.

If a bank is drawn from a target-independent distribution, let \(S\) be its set of listed products. For any finite target set \(\mathcal T\),
\[
       \sum_{N\in\mathcal T}\Pr(\text{escape for }N)
           \le \mathbb E|S\cap\mathcal T|\le\mathbb E|S|.
\]
Thus success by escape with probability at least \(\gamma\) for each target requires \(\mathbb E|S|\ge\gamma|\mathcal T|\). This includes a prescheduled random menu by taking the union. It is a statement about target-independent preparation and the escape guarantee. A bank constructed from \(N\), or another way to find a factor of \(N\), has a different premise.

## Shared parameters and specialization

More generally suppose one can acquire integer features \(c(w)\) on the common domain such that each specialized bank is \(f_\theta(w)=A_\theta c(w)\) for an additive map on the coefficient lattice. Any integral relation among the \(c(w)\) persists after applying \(A_\theta\). One generating list for \(c\) therefore works simultaneously for all specializations, even if \(\theta\) is selected from \(N\) or the rank of \(A_\theta\) drops at exceptional values. A varying legality test can be incorporated when its zero-one indicator multiplied by the specialized features has such a common representation. In the common domain every illegal word then has feature zero, and listed words are checked for both legality and equality.

For example take a written common-order matrix program over \(\mathbb Z[t_1,\ldots,t_a]\) whose **final feature polynomials** on legal words have total degree at most \(D\). Use their coefficients as the common vector, with at most \(p\binom{D+a}{a}\) coordinates. Compute the program in the monomial basis through degree \(D\), truncating after each multiplication. Higher-degree terms cannot contribute to a lower-degree monomial, so a supplied formal final-degree bound suffices even if intermediate degrees are higher. Multiplication by each input polynomial matrix becomes a written integer linear transition on these coefficient arrays. All monomial slots, matrix sizes, input coefficients and construction work are charged. For explicitly written polynomial entries, let \(E_i\ge1\) bound the coefficient \(\ell_1\)-norm of each entry in layer \(i\) and \(W_i\ge1\) its input width, including the initial and final maps. The bit height of every actual coefficient is \(O(1+\sum_i\log_2(W_i E_i))\) by the triangle inequality for polynomial products. This gives polynomial bit work in the expanded representation. The degree hypothesis refers to formal polynomials on each word before specialization.

Evaluation works at integer, rational or algebraic parameter values wherever the stated bank is defined. A common nonvanishing denominator may be cleared on a rational chart. If a specialization lies at a pole, an independently justified extension or another chart is needed. A smaller supplied coefficient basis with priced multiplication tables can replace the full monomial array. The width-one product \(\prod_{i:w_i=1}t_i\prod_{i:w_i=0}(1-t_i)\), evaluated at a binary parameter vector, selects exactly that word. With all binary words permitted these point indicators are linearly independent, so any common rational linear coefficient representation for this entire bank family has dimension at least \(2^n\). The list bound measures the common representation actually acquired.
