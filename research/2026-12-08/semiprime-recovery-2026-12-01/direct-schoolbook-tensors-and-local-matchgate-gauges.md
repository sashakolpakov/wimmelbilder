# Direct schoolbook tensors and local matchgate gauges

The weighted wire coefficient has a polynomial-size Boolean tensor network. Two direct contraction rules for the unreduced schoolbook realization retain large costs. Trivalent input copies and partial-product ANDs have incompatible local matchgate gauges in odd characteristic. Full binary edge tables on a graph decomposition also have linear width in the input bit length.

## The weighted tensor input

Let \(N>1\) and \(n=\lceil\log_2(N+1)\rceil\). For the [weighted wire coefficient](weighted-input-coefficients-and-wire-elimination.md), use \(n\)-bit unsigned inputs \(x,y\), and use the standard multiplication array with all \(p_{ij}=x_i y_j\) computed by binary AND gates. A deterministic bounded-arity adder network sums the shifted partial products into the exact \(2n\)-bit result. Pin the result to \(N\) with unary tensors on those output legs. Keep the pins as separate tensors, so every partial-product AND remains unconditioned as a local tensor. This is an unreduced realization, before propagating any consequence of the pins into a gate table.

A gate tensor is its truth-table indicator, and every occurrence of a wire has a binary edge index. Enforce common wire values with equality tensors. In particular, distribute each input bit to its \(n\) partial-product occurrences with a tree of trivalent equality tensors for \(n\ge3\); smaller bit lengths are direct cases. Attach a unary tensor \((1,1+2^j S)\) on an additional tree leg for input bit \(x_j\). This gives a polynomial-size network over the integers. Once \(x,y\) are chosen, every intermediate wire has a unique extension, and only \(xy=N\) survives. Its full contraction is
\[
   \sum_{xy=N}\prod_{j:x_j=1}(1+2^jS).
\]
The coefficient of \(S\) is exactly \(\sigma(N)\). This representation can also be contracted over a finite field, then the same scalar coefficient taken there. The small-prime CRT setup described for the weighted wire coefficient applies.

## Incompatible gauges on AND input edges

Work over a field of characteristic different from two. An edgewise gauge is an invertible \(2\times2\) matrix \(G\) on one end of an edge and \(G^{-\mathsf T}\) on its other end, so the contraction is preserved. Each edge may have a different gauge. In standard binary coordinates, put \(D=\operatorname{diag}(1,-1)\). A nonzero tensor supported on one parity class is an eigenvector of \(D^{\otimes d}\). This condition is necessary for a standard planar matchgate signature. [Cai and Gorenstein, §2, parity condition and Theorem 2.2](https://theoryofcomputing.org/articles/v010a007/v010a007.pdf#page=6)

Suppose a ternary tensor \(T\) is a sum of two decomposable tensors and the two factor lines on each leg are independent. Its unordered pair of decomposable summands is intrinsic up to their scalar conventions. Indeed, flatten along the first leg. In bases given by the factor pairs on the second and third legs, the two-dimensional image is the space of diagonal \(2\times2\) matrices. The two rank-one projective lines in this image are exactly the two summand lines. Once those lines are chosen, the corresponding first-leg lines are also determined by the same flattening. Thus if a product of three invertible maps sends \(T\) to \(\pm T\), every leg map preserves the unordered pair of lines on that leg.

The ternary COPY and AND tensors have the decompositions
\[
\begin{aligned}
  C&=e_0^{\otimes3}+e_1^{\otimes3},\\
  A&=(e_0+e_1)\otimes(e_0+e_1)\otimes e_0+
       e_1\otimes e_1\otimes(e_1-e_0).
\end{aligned}
\]
The two lines on every leg are independent. Here the first two legs of \(A\) are the inputs. Suppose adjacent \(C\) and \(A\) were both parity tensors after the gauges. Transport their parity involutions back to the original coordinates of the shared edge. If \(G\) is used at \(C\), the involutions there and at \(A\) are \(P=G^{-1}DG\) and \(P^{\mathsf T}\). The COPY symmetry forces \(P\) to preserve \(\{\langle e_0\rangle,\langle e_1\rangle\}\). The AND symmetry forces \(P^{\mathsf T}\) to preserve \(\{\langle e_0+e_1\rangle,\langle e_1\rangle\}\). Hence \(P\) preserves the two annihilator lines \(\{\langle e_0-e_1\rangle,\langle e_0\rangle\}\). The two unordered pairs for \(P\) share exactly one line, so it must fix that line and then fix each of the other two. A nonscalar invertible linear map in dimension two cannot fix three projective lines. But \(P\) is conjugate to \(D\), which is nonscalar in odd characteristic. This is a contradiction.

In the realization above, every partial-product AND has two direct input edges to trivalent COPY tensors. Because the output pins are kept separate, the argument applies to all \(2n^2\) such edges. Every one of them must have at least one nonparity endpoint under any gauges. One tensor covers at most three of these edges, so at least \(\lceil 2n^2/3\rceil\) tensors are nonparity. This follows without a planarity assumption and also over the rational function field in the weight marker. If pins are first propagated or tensors grouped, the count applies only to those direct COPY-to-AND-input edges whose original unconditioned tensors remain.

## Width of the unreduced graph

Write \(G\) for the tensor graph, whose edges carry the binary indices. Delete the adder network and pins, contract each input-copy tree, and then contract one input edge of each two-legged partial-product vertex. The resulting minor is \(K_{n,n}\). This graph has a \(K_{n+1}\) minor, with \(n-1\) paired branches \(\{x_i,y_i\}\) and the two singleton branches on the remaining inputs. Thus \(G\) has treewidth at least \(n\).

For a decomposition using binary edge variables, the scope graph is the line graph \(L(G)\), since each local tensor uses its incident edges. An edge-variable decomposition with at most \(k+1\) indices per bag induces a vertex decomposition of \(G\) by replacing each edge by its two endpoints in every bag. This gives at most \(2(k+1)\) vertices per bag. Bags for a fixed vertex are connected because the edge-index subtrees for incident edges pairwise meet. Therefore \(k\ge(n-1)/2\). A method materializing full binary tables on all its bags visits at least \(2^{(n+1)/2}\) entries at some bag. Its literal table budget exceeds \(L_N[1/4,O(1)]\).

These statements concern the displayed input network and two direct contraction methods. They leave open earlier arithmetic elimination, a different encoding, grouped or higher-dimensional changes of basis, and compressed contractions of an individual scalar. The remaining weight coefficient has no established quarter-cost evaluation here.
