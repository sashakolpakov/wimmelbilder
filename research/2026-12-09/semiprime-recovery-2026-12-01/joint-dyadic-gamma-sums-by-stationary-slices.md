# Joint dyadic Gamma sums through affine stationary slices

For a positive integer \(\nu\) in binary, positive rational \(c\), dyadic modulus \(d=2^e\), odd integer \(r\), and accuracy integer \(b\ge1\), define
\[
 \mathcal S_{d,r,\nu}(c)=\sum_{n\ge1}\sigma_1(n)\operatorname{Kl}_d(r,n)H_\nu(cn),
 \quad \operatorname{Kl}_d(r,n)=\sum_{z\in U(d)}e_d(rz+nz^{-1}).                 \tag{1}
\]
Here \(H_\nu\) is the [binary-order Gamma terminal](binary-order-gamma-radial-terminals.md), and \(\operatorname{Kl}_1=1\). This entire sum is acquired to absolute error \(2^{-b}\) in
\[
 (1+\sqrt d)\operatorname{poly}(b,\log(\nu+1),\operatorname{bits}c,
                                      \log d,\operatorname{bits}r).         \tag{2}
\]
The numerical square-root-modulus inventory is explicit. The improvement is a joint contraction of the actual divisor convolution, not a quarter-time factoring claim. The change of stationary variable was checked in the current root discussion. Its dependencies are the [complete stationary formula](complete-character-batches-for-a-dyadic-affine-feature.md) and the [polynomially marked quadratic-phase polygon terminal](quadratic-phases-at-the-integer-energy-scale.md). Every interpolation degree is charged numerically.

## 1. Tail and whole dyadic rectangles

Let \(H\ge2\) bound the whole binary input length apart from \(b\). For sufficiently large absolute constants choose
\[
 B=b+C(H+\lceil\log_2(b+2)\rceil+1),\qquad
 M=\lceil C'c^{-1}B(\nu+B)\rceil\ge1.                                     \tag{3}
\]
The elementary Gamma split at \(G=2(\nu+\sqrt\xi)\) gives
\[
 H_\nu(\xi)\le2\exp[-\tfrac14\min(\xi/\nu,\sqrt\xi)].                     \tag{4}
\]
Indeed the upper Gamma tail is at most \(e^{-\sqrt\xi}\), while on the lower event \(\xi/G\ge\tfrac14\min(\xi/\nu,\sqrt\xi)\). With \(\sigma_1(n)\le n^2\) and \(|\operatorname{Kl}_d|\le d\), integral comparison with the linear-exponential and square-root-exponential envelopes bounds the tail \(n>M\) by \(2^{-b-6}\), after increasing the constants in (3). The logarithms of the integral prefactors are \(O(H+\log(B+2))\). Thus \(\log(M+2)=O(H+\log(B+2))\), although \(M\) may be numerically enormous.

Expand \(\sigma_1(n)=\sum_{xy=n}x\). Retain the disjoint integer rectangles
\[
 \mathcal R_{i,j}=[2^i,2^{i+1}-1]\times[2^j,2^{j+1}-1],
 \qquad i,j\ge0,\quad2^{i+j}\le M.                                        \tag{5}
\]
Their union \(\mathcal D\) contains every positive pair with \(xy\le M\), and lies in \(xy<4M\), \(1\le x,y<2M\). Every omitted pair has \(xy>M\). Extra terms in crossing rectangles remain legitimate terms of (1); no hyperbola clip is requested. There are \(O(\log^2(M+2))\) rectangles. Even if only some divisor pairs of a product are retained, the omitted absolute divisor weight is at most \(\sigma_1(n)\), so the same tail certificate applies.

## 2. Exact stationary slices

For \(e\ge2\), put \(R=2^{\lfloor e/2\rfloor}\), \(Q=2^{\lceil e/2\rceil}\), so \(d=RQ\). The existing formula is
\[
 \operatorname{Kl}_d(r,n)=R\sum_{\substack{z\bmod Q\ \mathrm{odd}\\rz^2\equiv n\ (R)}}
                                      e_d(rz+nz^{-1}).                    \tag{6}
\]
Since \(r\) is odd, even \(n\) has no stationary units. Thus contributing products have odd \(x,y\). At a stationary address, the phase is invariant under \(z\mapsto z+Qt\): \(Q^2\) is divisible by \(d\), and its change is \(Qt(r-nz^{-2})\), divisible by \(QR\). For each odd \(x\), multiplication by \(x\) permutes units modulo \(Q\). Substitute \(z\equiv xw\pmod Q\), and use the permitted lift \(z=xw\). This proves
\[
 \operatorname{Kl}_d(r,xy)=R\sum_{\substack{w\bmod Q\ \mathrm{odd}\\y\equiv rxw^2\ (R)}}
                                    e_d(rxw+y\bar w),\quad x,y\ \mathrm{odd}, \tag{7}
\]
where \(\bar w\) is an inverse modulo \(d\). The retained sum therefore equals
\[
 R\sum_{\substack{0\le w<Q\\w\ \mathrm{odd}}}
 \sum_{\substack{(x,y)\in\mathcal D\\x\ \mathrm{odd}\\y\equiv rxw^2\ (R)}}
                    xH_\nu(cxy)e_d(rxw+y\bar w).                          \tag{8}
\]
Here odd \(y\) follows from \(R\ge2\). For fixed \(w\), the domain is the single affine lattice
\(x=1+2u,\ y=rw^2(1+2u)+Rv\), with an injective full-rank map. A physical rectangle pulls back to a rational parallelogram in \((u,v)\), and the phase is linear. All map and phase heights are polynomial in the input. No inverse of a varying physical coordinate remains within a slice. There are exactly \(Q/2=O(\sqrt d)\) labels.

At \(d=1\), use the constant phase on all positive pairs. At \(d=2\), use \(\operatorname{Kl}_2(r,xy)=(-1)^{r+xy}\), a rational bilinear character. The same approximation and polygon terminal below handle these cases without a stationary-label loop.

## 3. Real-node polynomial acquisition on each box

The Gamma integral shows that \(H_\nu(\xi)\) is holomorphic on \(\Re\xi>0\), with \(|H_\nu(\xi)|\le1\), uniformly in the order. Dominated differentiation on compact subsets justifies holomorphy; even at \(\nu=1\), \(e^{-\Re\xi/G}\) controls every negative power of \(G\) near zero. Only positive real rational values are acquired numerically.

On a dyadic rectangle \([A,2A]\times[C,2C]\), subdivide each coordinate into 64 equal intervals. Around each subrectangle center take complex radii \(A/4,C/4\). There \(\Re x\ge3A/4\), \(\Re y\ge3C/4\), \(|\Im x|\le A/4\), \(|\Im y|\le C/4\). Thus \(\Re(xy)\ge AC/2>0\), and \(H_\nu(cxy)\) is bounded by one on the entire polydisk.

Use tensor interpolation of degree \(D\) per coordinate at equally spaced rational nodes. In one coordinate, Cauchy's interpolation formula bounds the remainder by \(2(2/31)^{D+1}\): the node-product numerator is at most \((A/64)^{D+1}\), and its denominator on the radius-\(A/4\) circle is at least \((31A/128)^{D+1}\). The Lagrange Lebesgue norm is at most \((2e)^D\le6^D\). Two successive interpolation operators therefore give exact-node error at most
\[
                     4(12/31)^{D+1}\le4\,2^{-D}.                          \tag{9}
\]
Node-error amplification is at most \(36^D\). Taking
\[
 D=b+\lceil\log_2(d+1)\rceil+3\lceil\log_2(M+1)\rceil+30                  \tag{10}
\]
and \(b+6D+O(\log(d+1)+\log(M+2))\) bits for each positive-real Gamma call makes the uniform radial error smaller than
\(2^{-b-10}/[d(M+1)^3]\). Fixed additional slack pays rational rounding. All interpolation node heights, coefficient heights and coefficient norms are polynomial in the input and \(D\). No degree depends numerically on \(\nu\) or \(M\).

Multiply by the physical mark \(x\), raising total degree by one. Assign integer sites to unique left-closed, right-open subintervals, using ceilings for their integer bounds; discard empty pieces. The analytic approximation is on the closed intervals, so this ownership rule creates no analytic boundary issue. Each summation domain is an explicit affine-lattice rectangle. The cited polynomially marked phase theorem, with zero energy, acquires its linear or bilinear character sum. Its numerical-degree and coefficient-height costs are charged.

For an error bound, \(\mathcal D\) has fewer than \(4M^2\) sites and \(x<2M\). Multiplying uniform radial error by the coefficient \(R\), the \(Q/2\) labels and this marked mass gives less than \(2^{-b-6}\). The small moduli have a smaller bound. Allocate the separate phase-terminal error over all written labels and pieces, including the factor \(R\); the extra precision uses only \(O(\log d+\log\log(M+2))\) bits and the already charged coefficient heights. The affine-lattice period \(R\) costs its binary length, not a class scan. Together with the omitted tail this proves (2).

A prescribed positive argument scale such as \(c=4\pi^2v/d^2\) is also allowed via certified rational approximation. The Gamma integral gives
\[
 \left|\frac{\partial H_\nu(\xi)}{\partial\log\xi}\right|
       =\mathbb E[(\xi/G)e^{-\xi/G}]\le1/e.                               \tag{11}
\]
Relative error in \(c\) therefore creates a uniform absolute node error, independent of the product and order. Use the same pointwise budget, and form the tail cutoff from a certified positive lower bound for \(c\). This charges no numerical \(\nu\) factor.

## 4. Normalized jets and what remains unsummed

In the normalized dyadic divisor-jet formula, the conductors are \(d\mid q\), with dyadic \(q\). Their inventories satisfy
\[
 \sum_{d\mid q}(1+\sqrt d)=O(\log(q+2)+\sqrt q).                           \tag{12}
\]
Hence the whole radial part, including its written prefactors, costs \((1+\sqrt q)\operatorname{poly}(H,b)\). Prefactor logarithms and final signed cancellation require polynomial guard bits in that normalization. The original sieve-and-individual-terminal route may instead be used if its cutoff \(M\) is smaller, giving the combined bound \((1+\min(M,\sqrt q))\operatorname{poly}(H,b)\), with logarithmic conductor overhead absorbed. Rescaling later to \((v+r)^sF_{s;q,r}(v)\) still charges its separate precision budget; that requirement is unchanged.

This operation sums the actual divisor convolution on all retained boxes. It does not merely replace the radial weight by a polynomial and assume the resulting divisor sum acquired. It does not combine the \(Q/2\) affine slices for free. Substituting \(y=rxw^2+R\ell\) in (8) would leave phase \(2rxw+R\ell\bar w\) and the canonical bounds on \(y\). A joint contraction over this varying inverse and the resulting carry is outside the two-dimensional quadratic-phase polygon terminal used here. No lower bound on other methods is asserted.

For a first-residue target \(r<q\), when \(q\) is on the numerical scale of the input integer, the square-root-modulus cost is still numerical. No all-input \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) factorization follows. The paid improvement removes the numerical dual-address and numerical-order inventory in favor of the explicit half-modulus stationary inventory.
