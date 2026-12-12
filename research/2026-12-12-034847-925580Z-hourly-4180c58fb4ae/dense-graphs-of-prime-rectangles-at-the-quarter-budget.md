# Dense graphs of prime rectangles at the quarter budget

Alexander Kolpakov — Thanksgiving 2026

Let \(L=\lceil\log_2(2N)\rceil\) and \(Q=(L(\log_2(2L))^3)^{1/4}\). For every sufficiently large odd \(N\) an algorithm of expected bit cost \(\exp(O(Q))\) constructs a connected graph whose vertices are distinct triples of primes in \((N^2/2,N^2]\). All triples have the same horizontal step \(2s^2\) and the same ordered residues modulo \(4N\). Every edge joins two triples at a vertical step \(4Nv^2\) for an explicitly known integer \(v\), and comes with rational points on all three ordinary conics of the resulting rectangle. The graph has minimum degree \(\exp(\Omega(Q))\) using the 2026 power-saving bound for square-difference-free sets. Green and Sawhney's earlier bound gives minimum degree \(\exp(\Omega(\sqrt Q))\) for the very same algorithm. The common residue is selected by the algorithm. The claim gives many related verified conics on one common residue class; the implications for finding a factor depend on the arithmetic of their points.

The argument uses the prime-row count and sign calculation from the six-prime rectangle construction. For \(T=N^2\), that count supplies \(D\gg T/\log T\) distinct pairs \((b,s)\) with \(1\le s\le(\log T)^a\) for an absolute \(a\). Each of \(b-2s^2,b,b+2s^2\) is a prime in \((T/2,T]\) equal to 3 modulo 8, and the three symbols \((N/\ell)\) agree. Only this count is used; the collection witnessing it need not be found in advance. [Six-prime rectangle construction](https://github.com/sashakolpakov/wimmelbilder/blob/fd2b5e513e5f3889dc8b00caa2e9347f904f834a/research/2026-12-12-034144-513875Z-hourly-1820f8783c43/prime-rectangles-with-two-square-gaps-for-an-unfactored-modulus.md)

## Finding a dense block with no density constants as inputs

Use integers \(q\asymp Q\), \(t=\lceil q^{1/3}\rceil\), \(M=2^q\), \(S=2^t\) and \(\delta=2^{-2t}\). For instance take \(q\) to be the smallest positive integer with \(q^4\ge L\lceil\log_2(2L)\rceil^3\). For all large \(N\), \(S\ge(\log T)^a\), \(4NM=o(T)\), and \(4S^2<4N\).

For each \(1\le s\le S\) and residue \(b\bmod 4N\), split the possible centers in the interval into consecutive blocks of \(M\) positions in that arithmetic progression. Pad the last block by empty positions. A valid center satisfies the three primality, range, congruence and common-symbol tests above. Any block containing fewer than \(\delta M\) valid centers is called sparse. The total number of valid center/step pairs in sparse blocks is at most
\[
           S(T+4NM)\delta=O(T2^{-t})=o(T/\log T).
\]
For fixed \(s\) there are at most \(T\) positions and at most \(4N\) partially filled blocks. By the row count, \(\gg T/\log T\) valid center/step pairs survive in the other blocks.

Draw \(b\) and \(s\) uniformly from their respective intervals. Test the row. If it is valid, generate the complete block containing the sampled center and test all its positions. Accept if its count is at least \(\delta M\). The probability per attempt is \(\gg 1/(S\log T)\). Computing the block uses integer division; the algorithm never lists the other residue classes. A full block costs \(M\operatorname{poly}(L)\) bit operations. This selection favors dense blocks by their number of valid centers.

## Extracting a connected component of certified minimum degree

Make a graph on the valid positions in the accepted block, joining positions whose absolute difference is a nonzero square. Let \(V\ge\delta M\) be its number of vertices, and let \(r(M)\) denote the largest cardinality of a square-difference-free subset of \([1,M]\). Every independent set has size at most \(r(M)\). Let \(k\) be the greatest minimum degree of any nonempty induced subgraph. Successively deleting a vertex of minimum current degree, and reversing that order, gives a proper coloring with at most \(k+1\) colors. Therefore
\[
                     k+1\ge V/r(M)\ge\delta M/r(M).
\]
The largest degree at a deletion step is exactly \(k\) when one records the degree of the vertex deleted. At that step every remaining vertex has degree at least \(k\). Retain any connected component of the remaining graph. Its minimum degree is certified by its explicit adjacency lists, independently of the value of any analytic constant.

The fixed-power estimate \(r(M)\le C M^{1-c}\) gives \(k\ge 2^{cq-O(q^{1/3})}/C-1\). The bound \(r(M)\le C M\exp(-c\sqrt{\log M})\) instead gives \(k\ge\exp(c\sqrt{q\log2}-O(q^{1/3}))/C-1\). In either case the algorithm is unchanged. [2026 power-saving theorem](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/A-power-saving-for-square-difference-free-sets-September-24-2026/paper.pdf) · [Green and Sawhney, Theorem 1.1](https://arxiv.org/abs/2411.17448)

For each position test the positive square increments through \(M-1\) against the block bitmap. This constructs all edges with \(O(M^{3/2})\) bit operations up to polynomial factors in \(L\). Standard degree updates in a heap give the above deletion order within the same bound up to logarithmic factors. Distinct rows in one block have centers at distance at least \(4N>4s^2\), so their prime triples are disjoint. The two-color common-symbol test and the ordered residues ensure that every edge has the three conic certificates proved in the rectangle construction. All its coefficient factorizations are given by the prime labels. Returning primitive solutions for every edge costs \(M^{3/2}\operatorname{poly}(L)\) in expectation. The output graph and its points therefore fit the stated budget.

For a fixed upper bound on the number of distinct native primes one can also start with the separately priced circle sampler of the rectangle theorem. It gives equal ticket mass to eligible first rows having one full native quadratic profile. With a horizontal gap cap \(2S^2\) and the full center interval, this mass is \(\gg1/(TS^2)\) per row before the block test. The sparse-block loss applies unchanged to this subset, since profiles are fixed by the residue class. A lower row and any other valid row in its block have identical native addresses. Testing primality on further rows does not inspect the private roots retained at the original ticket. The time bound remains \(\exp(O(Q))\).

A connected graph allows comparisons around its cycles. Connectivity and high minimum degree alone permit the same choices of square roots at every vertex. A factor-producing discrepancy along an edge or a cycle still requires a proof about those choices or about the integral conic points. The result supplies the entire input to such a test at the target cost.
