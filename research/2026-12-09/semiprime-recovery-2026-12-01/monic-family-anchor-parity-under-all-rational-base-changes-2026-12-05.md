# Anchor square classes under arbitrary rational base changes

Use the rational map \(g\) of the [monic norm-two family](monic-family-rational-base-change-and-anchor-parity-2026-12-05.md), with distinct anchors \(a_i\), degree \(d=2s+2\), and \(s\) sufficiently large. For every nonconstant rational change of parameter \(T=\phi(U)\) over \(\mathbb Q\), the classes of \(-1,2,X-a_1,\ldots,X-a_s\) remain independent on the nonlinear component of \(g(X)=\phi(U)\). This includes every geometrically irreducible change of parameter and the single degree-\(d-1\) factor when there is also a linear factor. There is no pole-order condition on \(\phi\).

If there is a linear factor \(X=\psi(U)\), its anchor relations have rank at most two. The possible individual square relations there are classified below. Thus the full generic product algebra gains no new square relations from this set of generators.

## Monodromy of the double cover for an anchor word

Work first over \(k=\overline{\mathbb Q}\). Fix a nonempty set \(I\) of anchors and let \(A(X)=\prod_{i\in I}(X-a_i)\). The smooth projective curve with function field \(k(X)(\sqrt{A(X)})\) is connected because \(A\) has a simple zero. Its composite map to the \(T\)-line has degree \(2d\). The geometric sheets come in \(d\) blocks of size two, the two signs above each sheet of the \(X\)-cover.

The previous critical-value proof gives \(b=3s+1\) distinct finite branch values of \(g\), each with one simple critical point. Each anchor and infinity on the \(X\)-line maps to infinity on the \(T\)-line. The double cover is therefore unramified at every point above a finite \(T\)-value. A small loop about a finite branch value acts on the \(2d\) sheets as a signed swap of the two blocks exchanged by the associated transposition. More explicitly, writing \(e_i\) for a coordinate vector in \(\mathbb F_2^d\), this permutation is
\[
                   r_{ij}(\lambda)=\bigl(\lambda(e_i+e_j),(ij)\bigr),
                   \qquad \lambda\in\{0,1\}.                            \tag{1}
\]
The fixed blocks have no sign flips, and the swap has order two, so its two exchanged blocks have the same sign label \(\lambda\). Transporting from the small loop to a common basepoint preserves these properties. The finite loops generate the entire monodromy, since the infinity loop is the inverse of their product. Thus the group lies in
\[
      V\rtimes S_d,\qquad V=\{v\in\mathbb F_2^d:\ \textstyle\sum_i v_i=0\},
\]
where \(S_d\) permutes the coordinates.

The transpositions of the block cover have a connected graph by its monodromy \(S_d\). Choose a spanning tree of edges from the finite loops. Relabel the two signs at each vertex so the tree-edge labels become zero. This is possible because relabeling by a vector \(u\) changes the label of edge \(ij\) by \(u_i+u_j\). The pure tree swaps generate the pure \(S_d\) subgroup. If every finite loop then had label zero, the group on the \(2d\) sheets would preserve the two sets defined by the sign label. That would contradict connectedness of the degree-\(2d\) cover. Thus some edge has label one. Multiplying its swap by the corresponding pure swap gives \(e_i+e_j\). Conjugating by \(S_d\) supplies all weight-two vectors, which span \(V\). The geometric monodromy is consequently exactly \(G=V\rtimes S_d\), for every nonempty \(I\).

## What a rational parameter line can remove

Write \(E/k(T)\) for the splitting field of the degree-\(2d\) cover, and put \(L=k(U)\) with the embedding \(T=\phi(U)\). The restriction image of \(\operatorname{Gal}(EL/L)\) in \(G\) is the subgroup \(D=\operatorname{Gal}(E/E\cap L)\). Its fixed field \(E\cap L\) has genus zero. Indeed any curve whose function field lies in \(k(U)\) receives a finite map from the projective line, so Riemann–Hurwitz excludes positive genus. Let \(B=D\cap V\). Conjugation by an element of \(D\) acts on \(V\) by its block permutation, so \(B\) is invariant under the projection of \(D\) to \(S_d\). This projection is the geometric monodromy subgroup of the base-changed \(X\)-cover. It is either \(S_d\) or a point stabilizer \(S_{d-1}\), by the [previous base-change classification](monic-family-rational-base-change-and-anchor-parity-2026-12-05.md#intermediate-quotient-curves-of-the-splitting-field).

We first show that \(B\) contains a nonconstant vector. For any finite branch value, the inertia generator (1) has conjugacy class consisting of all \(2\binom d2\) signed swaps. Pure permutations move the exchanged pair as desired. Conjugating by an even vector supported at one endpoint and one outside coordinate reverses the label, and conjugating any signed swap still gives a signed swap. If \(B\subseteq\{0,\mathbf1\}\), then \(D\) contains at most one of the two swaps for any pair: their product is the nonconstant vector \(e_i+e_j\), since \(d\ge8\). Thus at most half of the conjugacy class lies in \(D\).

Put \(r=[G:D]\). On the \(r\) cosets of \(D\), the inertia element fixes the fraction of its conjugacy class lying in \(D\), by counting conjugating elements. Under the hypothesis above, at least \(r/2\) cosets are moved in pairs. This contributes at least \(r/4\) to ramification for each of the \(b\) finite branch values. The correction at infinity is nonnegative. Riemann–Hurwitz would give
\[
             2g(E^D)-2\ \ge\ -2r+br/4>0,
\]
since \(b>8\). This contradicts genus zero. Hence \(B\) contains a nonconstant vector. [Stacks Project, Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B)

If the block projection is \(S_d\), choose unequal coordinates of a vector in \(B\). Adding the vector to its image under the transposition of those coordinates gives \(e_i+e_j\in B\). Permutation invariance then gives all \(V\). In particular the sign sheets above the whole block orbit form one orbit of \(D\). Thus the double cover remains connected over the unique component of the base change.

In the split case, the block projection is the point stabilizer. Its larger orbit has \(d-1\) members. An even vector constant on these \(d-1\) coordinates is also constant on the full set, since \(d-1\) is odd and parity forces the remaining coordinate. Our nonconstant vector in \(B\) therefore has unequal coordinates within the larger orbit. Applying the transposition argument there gives a two-coordinate flip in \(B\), and invariance gives such flips for every pair in that orbit. The sign sheets above the larger orbit again form a single orbit of \(D\). Thus the double cover stays connected over the residual degree-\(d-1\) factor, regardless of what happens over the single block.

For a quadratic cover, the connectedness just proved means that \(A(X)\) stays nonsquare in the relevant field over \(k\). Over \(\mathbb Q\), multiplying a word with a selected anchor by a nonzero rational constant cannot change this conclusion, because constants are squares over \(k\). A word using only \(-1\) and \(2\) remains nonsquare unless trivial, since the nonlinear factor is geometrically integral and its \(\mathbb Q\)-function field has constant field \(\mathbb Q\). Applying the result to each nonempty \(I\) proves independence.

## Exact possibilities on the linear factor

The previous classification identifies the unique linear factor, when it exists, as \(X=\psi(U)\) with \(\phi=g\circ\psi\). Its function field is \(\mathbb Q(U)\). Here \(\psi\) is nonconstant and has rational coefficients. For a word \(c\prod_{i\in I}(X-a_i)\) with \(c\in\{1,-1,2,-2\}\), the complete possibilities are as follows.

- With no selected anchors, the word is square exactly for \(c=1\).
- For one anchor \(a\), all square cases have \(\psi=a+h^2/c\) with nonconstant \(h\in\mathbb Q(U)\), and the square is \(h^2\).
- For two anchors \(a,b\), all square cases have \(\psi=a+c(a-b)/(h^2-c)\) for nonconstant \(h\in\mathbb Q(U)\). Indeed a square root \(y\) gives \(h=y/(\psi-a)\), so \(h^2=c(\psi-b)/(\psi-a)\). Solving gives the formula, and conversely the root is \(h(\psi-a)\).
- For \(j\ge3\) selected anchors, a square would define a nonconstant rational map from the projective \(U\)-line to the smooth projective double cover \(y^2=c\prod_{i\in I}(X-a_i)\). The branch count is \(j\) plus one if \(j\) is odd, so its genus is \(\lfloor(j-1)/2\rfloor\ge1\). Riemann–Hurwitz excludes the map.

On this linear factor the relation space projects injectively to the anchor exponents, because the constant classes are independent in \(\mathbb Q(U)\). Every nonzero projection has weight at most two. If the projection has dimension \(u\ge1\) and \(v\) active coordinates, each active coordinate contributes one on half of the vectors. Thus \(v2^{u-1}\le2(2^u-1)\), so \(v<4\). Dimension three would require \(v=3\) and hence contain the vector of weight three, a contradiction. The relation space has rank at most two. This bound is attained for any two distinct anchors \(a,b\): set \(r=(U+(b-a)/U)/2\), \(s=(U-(b-a)/U)/2\), and \(\psi=a+r^2=b+s^2\). Then both singleton words with coefficient one square. No such relation holds in the full product, where the nonlinear factor retains independence.

This result concerns generic square classes in the specified family of rational covers. It supplies no probability estimate for the joint matching and saved-root event in the original factoring source. The all-input quarter-exponent bound remains open.
