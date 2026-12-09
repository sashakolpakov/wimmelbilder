# Empirical hit profiles for dyadic divisor labels

Fix odd \(N>1\) and \(M=2^m\), \(m\ge1\). Suppose independent draws from one specified law on labels are available. From each draw \(Z\), compute a set \(C(Z)\) of possible residues of the designated operand, such as the operand multiplied by the slope in a folded reading. Assume \(C(Z)\) is a disjoint union of at most two dyadic cylinders. A cylinder of period \(S\mid M\) is the set of residues \(p=r\bmod S\). Intersect with oddness and remove duplicate or contained cylinders before counting incidences. For the modular-label decoder the occupied cylinders in one draw have a common period \(S(Z)\). Different draws may have different periods and slopes. Include the costs of producing each draw and decoding its cylinders. [Modular labels, root compression and completion](semiprime-recovery-2026-12-01/factor-recovery-from-modular-label-hits.md) · [A source with a sampled common slope](averaging-a-common-slope-in-joint-dyadic-readings.md)

Define the individual hit rate \(h(p)=\Pr\{p\in C(Z)\}\) and its empirical frequency \(\widehat h(p)\) from \(n\) draws. The argument supplies a simultaneous estimate on every hypothetical residue. It also gives a shorter test when the required output is a factor or a statistical upper bound on all proper divisors' individual rates.

## Estimating all rates with one trie

A dyadic cylinder fixes a prefix when bits are read from least significant to most significant. Insert the at most \(2n\) cylinder nodes into this binary trie of depth \(m\). For each candidate residue, its entire vector of incidences with the \(n\) labels is determined by the deepest marked ancestor on its path, including its leaf if marked. If there is no marked ancestor the vector is zero. Thus there are at most \(2n+1\) distinct vectors. For three labels this is at most seven, so the class of events on samples \(Z\) indexed by \(p\) has VC dimension at most two.

For \(0<\eta,\gamma<1,\ 0<\epsilon\le1/2\), there is an absolute constant such that
\[
 n=O\!\left(\frac{\log(2/\eta)+\log(2/\gamma)}
                  {\epsilon^2\eta}\right)
\]
independent draws suffice to ensure, with probability at least \(1-\gamma\), that
\[
       |\widehat h(p)-h(p)|\le\epsilon\max\{h(p),\eta\}
                    \qquad\text{for every }p.                         \tag{1}
\]
This is the relative VC sampling theorem. Its finite uniform formulation also gives the assertion for any law on this finite collection of possible cylinder sets. Duplicate points according to an arbitrarily accurate rational approximation of the masses, without changing the incidence bound. Increasing all multiplicities makes sampling a fixed \(n\) without replacement arbitrarily close to independent sampling. Applying the uniform result with \(\epsilon/2\) leaves slack to pass to the original law. [Har-Peled and Sharir, Theorem 2.11(ii)](https://www.math.tau.ac.il/~michas/relativefin.pdf#page=8)

Store a counter at each inserted node. The sum of counters on a path equals \(n\widehat h(p)\), because the cylinders of each draw are disjoint. A depth-first traversal carries these counts down the tree, using a constant profile on each missing subtree. The trie uses \(O(1+nm)\) nodes and can be built with \(O(1+nm)\) node operations with polynomial-bit counters and addresses. This stores the empirical function implicitly, including residues never hit.

## Completing the heavy classes

Fix \(0<\theta<1\), supplying the integer cutoff \(\lceil\theta n\rceil\) or computing it from written rational parameters. Keep the first node on each descending path at which the count reaches \(\theta n\), then skip its descendants. These nodes give disjoint cylinders whose union is exactly \(\{\widehat h\ge\theta\}\). Every selected node has a positive local counter, so there are at most \(2n\) of them. Their periods \(S_h\) satisfy
\[
 \sum_h \frac1{S_h}
 \ \le\ \frac1{\theta n}\sum_{i=1}^n
                 \ \sum_{C\ \mathrm{in\ draw}\ i}\frac1{S(C)}
 \ \le\ \frac{2}{\theta n}\sum_{i=1}^n\frac1{S_i}.                  \tag{2}
\]
Use the last bound for draws of common period \(S_i\), setting \(1/S_i=0\) for an empty draw. To prove the first inequality, average the counts over all \(M\) residues, assigning even residues count zero. A cylinder has measure \(1/S\) in this normalization. Counts are at least \(\theta n\) throughout the selected union.

For each selected node, the progression-completion algorithm searches its class across every proper divisor length at cost \((1+N^{1/4}/S_h)\) times a polynomial in the input bit lengths. It checks any returned divisor by exact division. Therefore the expected total cost of these completions for at most two common-period cylinders per draw is at most
\[
          O\!\left(n+\frac{N^{1/4}}{\theta}
                           \mathbb E\!\left[\frac1{S(Z)}\right]\right)
                    \operatorname{poly}(\text{input bit lengths}).
\]
Add the \(n\) source and decoding costs and the trie work. The sample-specific bound (2) remains available before running the completions. This pooling can avoid repeated searches of overlapping classes. It supplies no general improvement over direct trials aimed at finding any successful label. [Guaranteed search of one divisor progression](divisor-search-in-an-affine-lattice-with-unfactored-period.md)

Take \(\theta=(1-\epsilon)\eta\). On event (1), every residue with \(h(p)\ge\eta\) is in the completed union. If the only output required is a factor or the statement “every proper divisor has \(h(p)<\eta\),” it suffices to take
\[
                 n\ge \frac{2\log(1/\gamma)}{\epsilon^2\eta}.       \tag{3}
\]
Whenever the statement is false, designate one proper divisor \(p_*\) with \(h(p_*)\ge\eta\) before sampling. Its empirical count is binomial, and the multiplicative Chernoff bound puts the probability that it falls below \(\theta n\) at most \(\exp(-\epsilon^2\eta n/2)\). On every other outcome the completion finds a factor. The algorithm does not need to know \(p_*\). This bounds the probability of returning a false negative statement over the experiment for each fixed input and source. Equation (1) is the stronger claim about the displayed profile itself.

## Combining the two operand orientations

On odd residues the map \(\iota(p)=[N/p]_M\) is an involution. It takes an odd cylinder \(p=r\bmod S\) bijectively to the cylinder with residue \([N/r]_S\) at the same period. Thus replacing \(C(Z)\) by \(C(Z)\cup\iota(C(Z))\), followed by removal of duplicate or contained cylinders, measures the rate that **either operand** of a pair is hit by the original oriented label. For an actual proper \(p\mid N\), the partner's residue is precisely \(\iota([p]_M)\). Squares and residues fixed by the involution are counted once. The trie now has at most \(4n\) marked nodes and \(4n+1\) distinct incidence vectors. Its VC dimension is at most four, so (1) has the same asymptotic price. Replace the two by four in the width bound (2) for common-period draws. The designated-divisor proof (3) still applies.

For example, let a supplied nonempty set \(T\) of odd residues contain at least one residue of a proper divisor. With the two-orientation profile, compute \(\widehat m=\min_{r\in T}\widehat h(r)\) if intersections of \(T\) with trie cells are affordable. For a written union of cylinders this takes polynomial merging work in the two tries. On event (1), \(h(r)\ge\max(0,(\widehat m-\epsilon\eta)/(1+\epsilon))\) for every \(r\in T\). This uses \(\widehat h(r)\le(1+\epsilon)h(r)+\epsilon\eta\), so it also gives a lower bound for the hit probability of some actual pair under the stated containment premise.

The probability that a label hits *some* proper pair is the probability of a union over proper pairs. It can be spread among many pairs even when every individual hit rate is small. The negative output bounds the individual rates for the chosen orientation convention. Obtaining a useful source law or a supplied set with the stated containment and a positive empirical lower bound remains an arithmetic requirement.
