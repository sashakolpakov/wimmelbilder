# Moderate torsion divisibility in the random quintic family

For a prime \(p>5\), let \(f\) be uniform among the squarefree polynomials of degree five over \(\mathbb F_p\), allowing either a fixed nonzero leading coefficient or all nonzero leading coefficients. Let \(C_f\) be the smooth projective curve with affine equation \(y^2=f(x)\) and \(J_f\) its Jacobian. Uniformly for integers \(2\le d\le p^{1/20}\),
\[
   \Pr\big(d\mid\#J_f(\mathbb F_p)\big)
      \ll\frac{\tau(d)}d+\frac{d^3}{\sqrt p}.
\tag{1}
\]
The same upper bound holds when each squarefree model is weighted by its number of affine rational points. The proof counts the points of a finite torsion cover of one-parameter pencils. It does not use an upper bound for any exact Jacobian order fiber.

## Geometric monodromy of the pencils

Consider \(f=a(h(x)+t)\) for fixed \(a\ne0\), where \(h\) is monic of degree five with zero constant term. Say \(h\) is Morse when its four critical points and four critical values are distinct over the algebraic closure. The good parameter space for a Morse \(h\) is a projective line minus five geometric points, the four negatives of the critical values and infinity. Multiplying by \(a\) is a constant quadratic twist and leaves the geometric monodromy unchanged.

First work over the complex numbers. The monic Morse polynomials of degree five with constant term zero form a nonempty Zariski open subset of \(\mathbb C^4\), which is path connected. The four deleted finite parameters move continuously as an unordered set along a path in this space and stay distinct. Isotopy of these moving punctures, fixing infinity, identifies the punctured parameter lines along the path. The maps to the configuration of five unordered simple roots of \(h(x)+t\) then give a homotopy of the corresponding maps on each such line. Thus their geometric braid images, and their images on integral homology, are conjugate. This argument can be made along finitely many local trivializations of the punctured-line bundle on the path. It does not require a global ordering of critical values on the coefficient space.

For \(h=x^5-5x\), use \(t=0\) as base parameter. The five roots consist of zero and \(5^{1/4}\omega\) for \(\omega^4=1\). The critical point \(\omega\) has value \(-4\omega\), and the discriminant parameter is \(4\omega\). On the path \(t=r\omega\) for \(0\le r\le4\), the two roots on the positive \(\omega\)-ray have the form \(\omega s\) with \(s^5-5s+r=0\), and they coalesce at \(s=1\). They are the only two roots on the segment joining zero to \(5^{1/4}\omega\) prior to the collision. Thus the vanishing arc at the base parameter is that radial segment. A based meridian at the simple discriminant point gives a half twist along the arc. The four arcs form an embedded spanning tree on the five roots. Half twists on the edges of an embedded tree generate the disk braid group, so the geometric braid image in this pencil is \(B_5\). [Salter, Lemma 4.5 and its spanning-tree step](https://nsalter.science.nd.edu/research/CImonodromy.pdf#page=17)

On the integral homology of the double cover branched at these five roots and infinity, the image of \(B_5\) contains the principal level-two subgroup of \(\operatorname{Sp}_4(\mathbb Z)\), by A’Campo’s odd-strand monodromy theorem. One may identify this action with that on the double cover of a disk branched at five points, since capping its one boundary does not change its first homology. The principal level-two subgroup has index at most \(|\operatorname{Sp}_4(\mathbb F_2)|=720\). Thus the characteristic-zero image on homology has index at most 720. [A’Campo, Theorem 1(2)](https://www.e-periodica.ch/cntmng?pid=com-001%3A1979%3A54%3A%3A28) · [Odd-strand homology representation and image](https://par.nsf.gov/servlets/purl/10282515#page=8)

For a Morse \(h\) over \(\mathbb F_p\), lift the four coefficients to integers. Its critical-value discriminant stays nonzero, hence the lift is a complex Morse polynomial. Over a strictly henselian trait above \(p\), the four finite punctures extend to disjoint sections by Hensel lifting, and are disjoint from infinity. The smooth projective curves over the complement give a relative Jacobian, whose \(d\)-torsion is finite étale since \(d<p\). Its geometric monodromy group on each fiber is contained in \(\operatorname{GL}_4(\mathbb Z/d\mathbb Z)\), so its order is at most \(d^{16}<p\). The prime-to-\(p\) specialization isomorphism for a smooth proper curve with a relative normal-crossings boundary therefore identifies the compatible geometric images at level \(d\). Here the prime-to-\(p\) condition is on the order of the entire image, not merely the cover degree or the fact that \(d\) is invertible. The characteristic-zero image comes from reducing the homology image just computed, by comparison for finite étale covers. [SGA 1, Exposé XIII, Corollaire 2.12](https://jcreinhold.github.io/sga/i/13-cohomological-properness.html)

## The torsion-vector cover

The integral symplectic group acts on \((\mathbb Z/d\mathbb Z)^4\) with one orbit for each additive order \(s\mid d\). To see this directly, a vector of order \(s\) is \(d/s\) times a primitive vector modulo \(s\). Such a residue vector has a primitive integer lift. Choose lifts of the first three coordinates with at least one nonzero and let \(g\) be their positive gcd. For a prime dividing both \(g\) and \(s\), primitivity forces the last coordinate to be a unit at that prime. For each of the other primes dividing \(g\), the last coordinate can be chosen in its residue class modulo \(s\) to avoid zero at that prime, by the Chinese remainder theorem. Hence the four lifts can have gcd one. A primitive integer vector extends to a symplectic basis by choosing an integral partner pairing to one and splitting off their unimodular plane. This proves transitivity on each additive order without requiring a general reduction-surjectivity theorem.

The subgroup of index at most 720 has at most 720 orbits inside each of these orbits. By the specialization step, the finite étale cover of the good parameter line by the \(d\)-torsion vectors has at most \(720\tau(d)\) geometric components and total degree \(d^4\). A component of degree \(n_i\) has a smooth projective compactification over the algebraic closure of genus \(g_i\). Its map to the projective line is tame at all five punctures, because its geometric Galois closure has group of order prime to \(p\). Tame Riemann–Hurwitz gives
\[
   2g_i-2\le -2n_i+5(n_i-1),\qquad \sum_i g_i=O(d^4).
\]
Only Frobenius-stable components can contribute rational points. Those components and their smooth compactifications are defined over \(\mathbb F_p\). The Weil bound, summed over them, gives at most \(720\tau(d)(p+1)+O(d^4\sqrt p)\) rational points of the torsion-vector cover. Dividing by the number of good parameters, which is at least \(p-4\), gives the uniform pencil estimate
\[
 \mathbb E_t |J_f(\mathbb F_p)[d]|\ll \tau(d)+d^4/\sqrt p.
\tag{2}
\]
For any finite abelian group \(G\), if \(d\mid|G|\) then \(|G[d]|\ge d\). Indeed for \(\ell^e\parallel d\) the sum of the exponents of the cyclic primary factors is at least \(e\), and truncating each exponent at \(e\) leaves their sum at least \(e\). Markov's inequality applied to (2) proves (1) within every Morse pencil.

## Full polynomial and affine-point laws

The non-Morse pencils lie in the zero set of a bounded-degree polynomial in the four coefficients of \(h\), namely the discriminant in \(t\) of the discriminant in \(x\) of \(h(x)+t\). This discriminant has the expected degree in \(t\) since \(p>5\). The test is nonzero as a polynomial in those coefficients because \(x^5-5x\) remains Morse for \(p>5\). Thus non-Morse pencils have relative frequency \(O(1/p)\). Conditioning on squarefreeness increases that frequency by at most a bounded factor since every Morse pencil has at least \(p-4\) good parameters. On the bad pencils use the upper bound one for the event in (1), adding only \(O(1/p)\). Averaging over the leading coefficients, when required, leaves the bound unchanged.

Every smooth quintic has \(p+O(\sqrt p)\) affine rational points, uniformly. Its probability under the affine-point-weighted law is therefore at most \(1+O(p^{-1/2})\) times its probability under the unweighted law. This proves (1) for both. In particular, independently uniform \(x_0,y_0,f_1,\ldots,f_5\) with \(f_0=y_0^2-\sum_{i=1}^5 f_i x_0^i\), conditional on degree five and squarefreeness, yields exactly this weighted polynomial law and a uniform affine point conditional on \(f\). Each affine point on each model has exactly one such tuple. The theorem is a probability bound for this already defined finite-field law, with no instance or additional sampling algorithm used.

## Consequence for scalar-relation tests

Equation (1) supplies hypothesis (6) of the [fixed-curve point-law note](genus-two-jacobian-point-law-2026-12-05.md#a-finite-symplectic-bound-and-its-conditional-consequence), with \(A_0=3\), \(c=1/2\) and \(\rho=1/20\). The stated smooth-divisor estimate and the affine coset bound there give an unconditional upper for quarter-scale lists of relations on these random models. Specifically, for \(Q_p=(\log p)^{1/4}(\log\log p)^{3/4}\), any \(\exp(O(Q_p))\) tests with one nonzero coefficient supported on primes up to \(\exp(O(Q_p))\) in each relation have success probability at most
\[
   \exp[-\Omega((\log p)^{3/4}(\log\log p)^{1/4})].
\]
The marks must be independent and uniform affine points conditional on the curve, and the relations must be selected independently of the marks conditional on the curve. The curve itself may be used to select the relations within their stated size and support conditions. This excludes a source of positive probability for those tests. It does not bound exact order fibers or settle the all-input \(L_N[1/4]\) objective.
