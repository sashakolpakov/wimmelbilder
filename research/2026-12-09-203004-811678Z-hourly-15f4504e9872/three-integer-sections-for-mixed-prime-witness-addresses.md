# Three integer directions for witness addresses at mixed prime powers

Let \(n=p^a q^b\), where \(p\equiv1\pmod4\), \(q\equiv3\pmod4\) are sufficiently large primes and \(a,b\ge1\). Given just \(n\), one can draw a seed and repeatedly sample addresses \(x\bmod n\) for which \(x,x+1,x+2\) have the same three unit square classes as at that seed. With probability at least \(c/(1+\log n)\) over the seed parameter, its sampler is exactly uniform on **all** such addresses. Each draw, including initialization, takes polynomial expected bit work in \(\log n\). The sampler draws its own classes. The probability estimate covers arbitrarily unequal prime sizes and exponents.

## The three sections

Write \(f(t)=t^3-t\). Sample \(u\bmod n\) uniformly and set
\[
 r=\frac{1-u^2}{1+u^2},\qquad s=\frac{2u}{1+u^2},\qquad
 t=\frac{2r^2-1}{3},\qquad d=f(t).
\]
Retry if the denominator, \(r,s\), or \(d\) is a nonunit. The excluded equations have bounded degree and exclude only a bounded number of residues per prime. We have \(r^2=(1+3t)/2,\ s^2=(1-3t)/2\). Define
\[
 h_1=\frac{1-t}{1+3t},\qquad h_2=-\frac{1+t}{1-3t}.
\]
Substitution gives \(f(h_1)=d/r^6,\ f(h_2)=d/s^6\). On \(E_d:Y^2=X^3-d^2X\) use
\[
 P_0=(dt,d^2),\qquad P_1=(dh_1,d^2/r^3),\qquad P_2=(dh_2,d^2/s^3).
\]
This rational conic construction comes from the rank-three twist family of Rubin and Silverberg. We prove simultaneous generation in the finite groups that determine the address law. [Rubin and Silverberg, Theorem 4.5](https://arxiv.org/pdf/math/0010056#page=10)

The seed address is \(t-1\). Put \(G=E_d(\mathbb Z/n)\) and \(K=\langle2P_0,2P_1,2P_2\rangle\). Draw a point uniformly on \(P_0+K\) by taking three independent integer indices with uniform reductions modulo \(\#G\). The unknown-period algorithm supplies the indices by a wide interval and a rare exact correction. Complete projective addition is available over the composite ring. Retry until the point reduces to an affine point of nonzero ordinate at both primes, then return \(X/d-1\). Doubling preserves the required three classes under translation. At every seed the retry succeeds with probability at least \(1/4\). Indeed at each prime the bad index set is empty or a subgroup coset omitting the origin. A character separates any such coset from zero. The product of at most two character differences vanishes on both bad sets, is nonzero at zero, and has Fourier support of size at most four. Fourier inversion and Cauchy–Schwarz bound its support fraction below by \(1/4\). When \(K=2G\), each eligible address has exactly four lifts in the coset, from the independent ordinate signs at the two primes. [Unknown-period indices and the address correspondence](exact-elliptic-orbits-of-a-three-square-class-witness.md) · [Projective arithmetic](gaussian-elliptic-orbits-of-a-three-square-class-witness.md) · [The coset acceptance argument](two-rational-sections-and-a-fixed-three-class-address.md#sampling-with-a-bounded-number-of-prime-bases)

## Distribution on odd quotients

Fix one residue prime \(v\) and prescribe the square classes of \(t-1,t,t+1\), represented by units \(a_0,b_0,c_0\) in \(\mathbb F_v\). Put \(\eta=1/(a_0b_0c_0)\). Over the \(t\)-line let \(C\) be the smooth projective curve adjoining \(r,s\) above and \(w^2=\eta f(t)\). These independent square classes over the geometric function field give degree eight. The six branch points \(-1/3,1/3,-1,0,1,\infty\) have inertia two, so \(C\) has genus five. On the fixed curve \(D_\eta:y^2=\eta f(x)\) the three maps are
\[
 \phi_0=(t,w),\qquad \phi_1=(h_1,w/r^3),\qquad \phi_2=(h_2,w/s^3).
\]
They are the images of our points under \((X,Y)\mapsto(X/d,wY/d^2)\). Each map has degree four, since its abscissa generates the rational function field of \(t\). The two involutions that flip \(r\) or \(s\) give the three maps distinct sign characters. Hence \(\phi_{i*}\phi_j^*=0\) on Jacobians for \(i\ne j\), since the homomorphism equals its negative and has connected image. The three diagonal compositions are multiplication by four. In particular \(\Phi=(\phi_{0*},\phi_{1*},\phi_{2*})\) from \(J(C)\) to \(D_\eta^3\), composed with the sum of the three pullbacks, equals \([4]\) on \(D_\eta^3\).

Let \(W\) instead adjoin \(r,s\) and square roots of \((t-1)/a_0,t/b_0,(t+1)/c_0\). The five square classes are geometrically independent by their distinct finite branch sites. The degree is 32, each of the same six sites has inertia two, and the genus is 17. The product of the last three roots gives \(w\) and a degree-four map to \(C\). On the good locus \((r,s)\) determines \(u=s/(1+r)\). Every eligible \(u\bmod v\) with the prescribed signs has exactly eight rational lifts to \(W\). All omitted points above the excluded parameter values, including poles, are bounded in number independently of \(v\). Hasse–Weil gives each prescribed triple probability \(1/8+O(v^{-1/2})\) under the accepted parameter law.

Give the two signs of \(w\) equal probability in the proof. Simultaneous negation of all three images at one prime preserves every generation test. Conditional on the prescribed triple, for every additive quotient \(D_\eta(\mathbb F_v)^3\to H\) of odd order and every value \(e\in H\),
\[
 \Pr[(\phi_0,\phi_1,\phi_2)\mapsto e]=|H|^{-1}+O(v^{-1/2}).                 \tag{1}
\]
For completeness, divide the Lang isogeny \(F-1\) on \(D_\eta^3\) by the kernel of the given quotient in its group of rational points. Pull the resulting étale \(H\)-cover back to \(C\) along the three maps translated by a rational lift of \(e\). A disconnected geometric pullback would yield a trivial prime-order quotient of its monodromy, hence a lift through an odd-prime-degree isogeny. The universal property of the Jacobian would then factor \(\Phi\), and thus \([4]\) on \(D_\eta^3\), through this isogeny. Its prime degree cannot divide \(4^6\). The connected Galois cover remains connected after the degree-four base change to \(W\). Its genus is \(1+16|H|\). The Lang equation makes Frobenius translate the fiber over a rational point by its quotient value minus \(e\). Consequently division of the upstairs point count by \(|H|\) counts the matching points downstairs. Hasse–Weil, removal of the bounded exceptional set, and normalization prove (1) with an absolute constant. [Lang pullback and rational fiber count](https://epiga.episciences.org/13900/pdf#page=4) · [Two-section version of the quotient argument](two-elliptic-sections-generating-witness-addresses-at-inert-semiprimes.md#counting-the-reductions-of-the-two-sections)

## Choosing the split twist

Write \(M_v=2D_\eta(\mathbb F_v)\), of order \(\#D_\eta(\mathbb F_v)/4\). Both torsion coordinates are rational. At the inert prime \(q\), pairing \(x,-x\) gives \(\#D_\eta(\mathbb F_q)=q+1\). Its smaller invariant factor divides both \(q+1\) and \(q-1\), hence is two and \(M_q\) is cyclic. At the split prime \(p\), each of the two twists has odd-prime ranks at most two. For each twist take the product of the distinct odd primes \(\ell\) at which its rank is two. At least one of these products is at most \((4p)^{1/4}\).

Indeed the two twists have orders \(p+1-T,p+1+T\). Full rational \(\ell\)-torsion forces \(\ell\mid p-1\) by the Weil pairing and \(\ell^2\mid p+1\mp T\) by its cardinality. The sets of such odd primes on the two twists are disjoint, as their traces would have to agree with both \(2\) and \(-2\) modulo \(\ell\). Moreover \(T^2-4p\equiv(p-1)^2\equiv0\pmod{\ell^2}\). Hasse's bound and primality of \(p\) give \(0<|T^2-4p|\le4p\). Thus the square of the product over both sets is at most \(4p\). Fix a twist attaining the smaller product for the proof. The initialization samples this twist by a class pattern of positive probability, as shown below. [Frobenius trace and Hasse's bound](https://math.mit.edu/classes/18.783/2025/LectureNotes8.pdf#page=2)

## The binary rank

Use the local signs \(A=\chi(t-1), B=\chi(t), C_0=\chi(t+1), D=AB C_0\), and write \(e=\chi(-1), k=\chi(2)\). In the two descent coordinates \((\chi(X),\chi(X-d))\) on \(E_d/2E_d\), the three sections give respectively
\[
 (DB,DA),\qquad (DekA,DekB),\qquad (DekC_0,DA).
\]
Here \(h_1-1=-2t/r^2\) and \(h_2-1=(t-1)/s^2\). The two rational torsion generators have signs \((e,eD),(D,k)\), using the usual extension of the descent coordinates at their roots. Division by the image of these two generators gives \(2E_d/4E_d\). A minus sign denotes a one in a binary row. [Full two-torsion descent coordinates](exact-elliptic-orbits-of-a-three-square-class-witness.md)

At \(p\), choose \(D\) to be the twist from the preceding section. When \(D=-1\), the rational two-torsion spans both descent coordinates and there is no binary row. When \(D=+1\) and \(p\equiv5\bmod8\), prescribe \(A=B=C_0=+1\). The first descent signs give the row \(011\). When \(D=+1\) and \(p\equiv1\bmod8\), prescribe \((A,B,C_0)=(-,+,-)\). The two rows are \(011,101\), spanning the even-weight plane. At \(q\equiv3\bmod8\), \((q+1)/4\) is odd. At \(q\equiv7\bmod8\), take \(A=B=C_0=-1\). The surviving second coordinate has signs \((-A,B,-A)\), giving \(010\). In every case the combined rows are independent. Choose any signs when the test is empty, consistent with the chosen split twist. Each selected triple has probability \(1/8+O(v^{-1/2})\) and the two sites are independent. Condition on these triples for the rest of the proof.

## Odd ranks at two primes

Set \(U=\min(p,q)\) and \(z=c_1\log U\), where \(c_1>0\) is small enough that \(k_* =\prod_{\ell\le z,\ \ell\text{ odd prime}}\ell\le U^{1/64}\) by Chebyshev's estimate. For each \(v\) retain the exact residues of the three doubled sections in every quotient \(M_v/\ell M_v\) in this range. Write \(b_v\le k_*^6\) for the number of combined tuples at \(v\). Each tuple has probability \(b_v^{-1}(1+O(b_v/\sqrt v))\) by (1), since doubling surjects onto \(M_v\) and the distinct primary quotients can be jointly prescribed. The total rank \(d_\ell=\dim(M_p/\ell M_p)+\dim(M_q/\ell M_q)\) is at most three. The proportion of uniform retained tuples generating at every retained prime is
\[
   \prod_{2<\ell\le z,\ \ell\text{ prime}}
          \prod_{j=0}^{d_\ell-1}(1-\ell^{j-3})
       \gg (1+\log n)^{-1}.
\]
The factors with inverse squares or cubes have product bounded away from zero. Ordering the primes with a factor \(1-1/\ell\) bounds that product below by \(1/(1+\omega(\#M_p\#M_q))\). The relative estimate on each tuple gives the same lower bound for the sections.

Fix a successful pair of retained tuples. At any other odd prime \(\ell\) a prescribed value of \(j\) independent linear coordinates of the section tuple at \(v\) has conditional probability at most
\[
                    \ell^{-j}+O(b_v/\sqrt v).                       \tag{2}
\]
Apply (1) to the combined quotient of size \(b_v\ell^j\) and divide by the retained tuple's probability. The two local parameter laws are still independent. Use arbitrary bases for the local vector spaces and put the three section vectors into the columns of a matrix.

A local rank-one site fails to span when its one row vanishes, of probability at most \(\ell^{-3}+O(b_v/\sqrt v)\). For rank two at \(p\), some nonzero functional on its two rows must vanish on all three columns for failure. The \(\ell+1\) projective choices give the bound \((\ell+1)(\ell^{-3}+O(b_p/\sqrt p))\). At such a prime \(\ell\le(4p)^{1/4}\) by the twist choice. The sum of the leading local bounds for \(\ell>z\) is \(O(1/z)\) by summing inverse squares. Their error sum is
\[
 O\left(b_p \log p\,p^{-1/4}+ b_q\log q\,q^{-1/2}\right)=o(1)
\]
uniformly as \(U\) grows, since \(b_v\le U^{6/64}\).

For a shared \(\ell>z\), first fix a full-rank split matrix of rank \(j=1\) or 2. The extra failure is the inert row lying in its span in \(\mathbb F_\ell^3\), a codimension \(3-j\) test by (2). The sum of its error terms is \(O(b_q\log q/\sqrt q)\). The sum of the leading terms is bounded by \(\sum 1/\ell=O(\log U/(z\log z))=o(1)\) over the shared primes, since their product divides the smaller site's group order, which is \(O(U)\). Thus conditional on any successful retained tuples, all residue-field odd tests pass with probability \(1-o(1)\).

## Formal digits and the cross-prime test

At either site \(v\) let \(h_v=\#D_\eta(\mathbb F_v)\). The four rational two-torsion points and the bound \(h_v<2v\) give \(v\nmid h_v\) for large \(v\). At exponent \(e\ge2\) the reduction kernel is cyclic of order \(v^{e-1}\). In an odd formal parameter at the identity, \([v]T=vT+O(T^3)\) with integral coefficients, so valuation one generates every higher digit. Choose a lift of \(\eta\) and fix a sign of \(w\bmod v\), lifting via \(w^2=\eta f(t)\). This identifies the varying points with sections of one fixed smooth \(D_\eta\) over that disk. The first digits of \([2h_v]\phi_i\) give the row detecting generation of the formal group modulo \(v\). Fixing the residue of \(u\) leaves one independent uniform next digit. Its image in these three coordinates is uniform on an affine line by first-order variation of the three maps. Its direction is nonzero because \(dt/du=-16ru/(3(1+u^2)^2)\) is a unit on the good locus, \(w\ne0\), and multiplication by \(2h_v\) has unit differential. The row thus vanishes with probability at most \(1/v\). [Formal reduction and the first digit test](two-elliptic-sections-generating-witness-addresses-at-inert-semiprimes.md#two-prime-powers)

Let \(v=\min(p,q)\), \(V=\max(p,q)\). The larger prime cannot divide \(\#M_v=h_v/4<v\). A cross-prime test arises only when the smaller prime occurs to exponent at least two and divides \(\#M_V\). Fix the smaller site's residue and sign and denote its formal direction by \(d_0\ne0\). Conditional only on the previously retained tuples, if the larger site has rank one at \(v\), its row lies in \(\langle d_0\rangle\) with probability at most \(v^{-2}+O(b_V/\sqrt V)\) by (2). Otherwise its span meets the affine line in at most one point. Rank two at the larger site requires that site to be split and \(v\le(4V)^{1/4}\). If those two rows are dependent or their plane contains \(d_0\), both are killed by some projective functional vanishing on \(d_0\). There are \(v+1\) such functionals, and each imposes two independent scalar equations on the larger site's three-column tuple. The bad probability is at most \((v+1)(v^{-2}+O(b_V/\sqrt V))=o(1)\). For every other pair of rows the plane meets the formal line in at most one point. The independent new smaller-site digit therefore costs at most a further \(1/v\), and the larger site's own formal zero-row test costs at most \(1/V\). These enter the union bound given the retained tuples, before conditioning on any large-prime rank tests.

Generation in a finite abelian group follows from generation modulo each of its prime divisors. The binary patterns have constant probability, the retained odd tuples pass with probability \(\gg(1+\log n)^{-1}\), and conditional on each such tuple the remaining losses sum to \(o(1)\). Hence \(K=2G\) with the claimed seed probability. All twist choices, bases, and local signs in this count are used to analyze the sampler. Its input consists solely of \(n\).
