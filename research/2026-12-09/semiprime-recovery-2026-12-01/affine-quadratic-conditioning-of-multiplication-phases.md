# Quadratic pieces and sparse support of multiplication phases

A binary quadratic phase has an exact polynomial-time exponential sum. This gives a positive counting algorithm whenever a cubic phase admits a sufficiently small partition into affine subspaces on which it is quadratic. For the particular multiplication-circuit phase in the [Artin–Schreier encoding](artin-schreier-packing-of-integer-multiplication.md), every such affine piece has codimension at least the input bit length. Thus enumerating these pieces does not meet the required \(L_N[1/4,O(1)]\) budget. This statement concerns that decomposition method and that phase.

## Exact sums on supplied quadratic pieces

Let \(q:\mathbb F_2^t\to\mathbb F_2\) be a polynomial function of degree at most two, given by its coefficients. Put \(c=q(0)\), and let
\[
B(u,v)=q(u+v)+q(u)+q(v)+c
\]
be its alternating polar form, of rank \(r\). Binary elimination produces a symplectic basis for its nonsingular part and a basis of its radical in polynomial bit work in \(t\). In these coordinates \(q\) is a sum of \(r/2\) terms \(u_iv_i+\alpha_i u_i+\beta_i v_i\), a linear form on the radical, and the constant \(c\). A nonzero radical linear term makes the sum zero. Otherwise
\[
\sum_x(-1)^{q(x)}
=(-1)^{c+\sum_i\alpha_i\beta_i}2^{\,t-r/2},
\tag{1}
\]
since each two-variable block has sum \(2(-1)^{\alpha_i\beta_i}\). The integer answer has at most \(t+2\) bits. This is also the quadratic-form mechanism behind the point counts for curves \(Y^2+Y=XR(X)\) with binary linearized \(R\). [Blache–Pierre, Proposition 2.8 and Section 3](https://arxiv.org/pdf/2112.02860#page=5)

For a supplied cubic polynomial \(F\) on \(\mathbb F_2^M\), a supplied affine basis for a subspace permits polynomial-time substitution, verification that the cubic coefficients vanish, and evaluation by (1). A supplied disjoint partition into \(K\) such pieces therefore evaluates the whole exponential sum in \(K\operatorname{poly}(M,L)\) bit work, where \(L\) charges the written polynomial and partition descriptions. Fixing \(k\) independent affine linear coordinates is one way to obtain a partition with \(K=2^k\). Its total cost includes constructing and verifying those coordinates; small \(k\) is a sufficient algorithmic parameter only when such data can actually be obtained.

## The full partial-product trilinear restriction

Use the exact schoolbook circuit from the encoding, with \(n=\lceil\log_2(N+1)\rceil\). Its phase is
\[
F(w,\lambda)=\sum_j\lambda_jG_j(w).
\]
Each partial product \(x_i y_j\) has a distinct multiplier \(\lambda_{ij}\), and its constraint contains the cubic monomial \(\lambda_{ij}x_i y_j\). Let \(X,Y\) be the \(n\)-dimensional direction spaces supported on the input bits, and let \(Z\) be the \(n^2\)-dimensional direction space of all partial-product multipliers. They are disjoint coordinate spaces; put \(S=X\oplus Y\oplus Z\). The cubic part restricted to \(S\) is
\[
F_3(x,y,z)=\sum_{i,j}z_{ij}x_i y_j.
\tag{2}
\]
All other gate multipliers vanish on \(S\). Gate-output terms are quadratic, and the prescribed output bits of \(N\) contribute only linear terms. Define \(\Delta_uF(v)=F(v+u)+F(v)\). The third derivative of a cubic Boolean polynomial is independent of its base point and depends only on its cubic part.

Suppose \(F\) restricts to a quadratic function on one affine subspace \(v+U\), where \(U\) has codimension \(k\) in the full phase domain. Set \(V=U\cap S\), \(C=V\cap Z\), and let \(W\) be the projection of \(V\) onto \(X\oplus Y\). Put
\[
c=n^2-\dim C,\qquad d=2n-\dim W.
\]
The kernel of this projection is \(C\), so rank-nullity gives
\[
c+d=\operatorname{codim}_S V\le k.
\tag{3}
\]

Let \(A=W\cap X\) and \(B=W\cap Y\), each of dimension at least \(n-d\) when \(d<n\). For \(a\in A\) and \(b\in B\), choose lifts \((a,0,z_a)\) and \((0,b,z_b)\) in \(V\). For any \(z\in C\), the third derivative in these two lift directions and \((0,0,z)\) equals
\[
\sum_{i,j}z_{ij}a_i b_j.
\]
The additional \(Z\)-coordinates in the first two directions contribute zero, because the third direction has neither an \(X\)- nor a \(Y\)-coordinate. This derivative vanishes since all three directions belong to \(U\). Therefore \(A\otimes B\), as a space of binary matrices, lies in \(C^\perp\). Its dimension is \(\dim A\,\dim B\), whereas \(\dim C^\perp=c\). If \(d<n\), equations (2) and (3) give
\[
k\ge c+d\ge(n-d)^2+d\ge n,
\tag{4}
\]
using the integer inequality \(t^2\ge t\) for \(t=n-d\ge1\). If \(d\ge n\), (3) gives \(k\ge n\) directly. This proves the codimension bound for every affine piece, not only fibers of a common map. It survives unused padding bits and every invertible binary affine packing, because those preserve dimensions and transport the direction spaces and third derivatives.

## Consequence and scope

Each affine piece on which this phase is quadratic has at most \(2^{M-n}\) points. Any collection covering the whole phase domain therefore needs at least \(2^n\) pieces, even if the pieces overlap. In particular a literal affine-quadratic partition followed by evaluation of all its sums cannot have only \(\exp(O(Q_N))\) pieces, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\).

## Sparse support after affine packing

There is a separate support bound for the same cubic phase. Pack its bits, including any unused padding, into \(b\) coordinates over \(\mathbb F_q\), where \(q=2^h\), by any invertible binary affine map. If an \(s\)-monomial polynomial \(P\) satisfies \(\operatorname{Tr}P=F\) on every packed point, then
\[
                         hs\ge n^2/3.                       \tag{5}
\]
No ordinary-degree restriction on \(P\) is needed.

First reduce every coordinate exponent to its canonical representative in \(\{0,\ldots,q-1\}\), retaining a positive representative for every positive exponent modulo \(q-1\). This does not increase the number of terms. Frobenius squaring rotates the \(h\) binary digits of each positive exponent. In particular, exponent \(q-1\), represented by all ones, stays fixed. Thus all canonical terms contributed by the trace of one monomial have the same total binary digit weight.

The canonical polynomial representing the binary cubic function \(F\) has total digit weight at most three in each monomial. To see this, expand each affine binary coordinate using its linearized trace expression and expand products of at most three such coordinates. Each resulting monomial starts with at most three powers of two. Equal positions merge by carrying to the next binary position, cyclically at position \(h\), without increasing the number of units. Canonical reduction therefore leaves digit weight at most three, including \(q=2\).

Canonical polynomial representations are unique, since their degree in each variable is less than \(q\). Consequently the trace contributions of the terms of \(P\) whose canonical weight exceeds three cancel separately. Discard those terms. The remaining polynomial still has at most \(s\) terms and represents the same trace, but each monomial involves at most three field coordinates. It uses at most \(3s\) coordinates in total. Translation in the unused coordinates preserves \(F\), so its space of binary translation periods has codimension at most \(3hs\).

On the other hand, consider the binary linear map taking a direction \(v\) to the bilinear form
\[
             (a,b)\longmapsto\Delta_v\Delta_a\Delta_bF,
             \qquad a\in X,\quad b\in Y.
\]
Every matrix unit occurs by choosing \(v\) to toggle the corresponding partial-product multiplier. The map therefore has rank \(n^2\). Every translation period of \(F\) belongs to its kernel, so the period space has codimension at least \(n^2\). This proves (5); affine packing only transports these spaces.

For the [direct sparse Dwork algorithm](direct-sparse-dwork-sums-at-fixed-precision.md), put \(L=hs\). The specified exact-recovery precision has \(\nu=g+r+2n\ge n^2\), since the circuit already has \(n^2\) partial-product constraints. Its literal enumeration has
\[
\binom{L+4\nu-1}{L}\ge
\binom{2m}{m}\ge2^m,\qquad m=\lfloor n^2/3\rfloor,
\tag{6}
\]
because both \(L\) and \(4\nu-1\) are at least \(m\). Thus that enumeration requires \(2^{\Omega(n^2)}\) tuples for every affine packing of this phase. This concerns the displayed enumeration, including its prescribed precision. Skipping zero coordinate weights, cancellation across terms, symbolic contraction and different phase encodings are outside the conclusion.

Neither (4) nor (6) bounds all algorithms for the exponential sum. They leave open aggregating quadratic answers without visiting every affine piece, non-affine decompositions, identities involving overlapping full-domain phases, different arithmetic encodings, and other direct scalar traces. In particular, fixing all multipliers still gives valid individual quadratic sums; the unresolved operation is their exact aggregate, not the evaluation of one sum.
