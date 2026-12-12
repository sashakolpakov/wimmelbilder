# Gauss capture of informative short norm-conic certificates

Alexander Kolpakov — Thanksgiving 2026

A two-dimensional lattice computation can exhaust a particular three-dimensional factoring readout. On a semiprime whose smaller prime exceeds the quartic threshold below, it finds a factor whenever any lattice-primitive isotropic vector in a prescribed certificate's Hermite ball has a nonunit native denominator. The computation does not factor the helper coefficient or enumerate the ball. A genuine prime-rectangle fixture shows that varying every helper orientation need not produce such a denominator.

## The supplied certificate and its short ball

Let \(N=pq\) with distinct odd primes \(p<q\). The algorithm is supplied only \(N\), a positive integer \(C\) coprime to \(N\), a sign \(\kappa\in\{1,-1\}\), and roots
\[
 h^2\equiv C\pmod N,\qquad v^2\equiv\kappa N\pmod C.
 \tag{1}
\]
The second condition is vacuous when \(C=1\). Define
\[
 \begin{split}
 \Lambda&=\{(E,W,D)\in\mathbb Z^3:E\equiv hD\pmod N,
                       \ E\equiv vW\pmod C\},\\
 Q(E,W,D)&=E^2-\kappa NW^2-CD^2,\\
 G(E,W,D)&=E^2+NW^2+CD^2.
 \end{split}
 \tag{2}
\]
The symmetric bilinear form for \(Q\) is divisible by \(NC\) on \(\Lambda\). Consequently \(Q/(NC)\) modulo 2 is additive there. Its kernel \(\Lambda_2\) has index at most \(2NC\) in \(\mathbb Z^3\), and \(Q\) is divisible by \(2NC\) throughout this parity certificate lattice.

An isotropic vector means a nonzero vector with \(Q=0\). “Lattice-primitive” means it is not an integer multiple of another vector of \(\Lambda_2\). Its three ordinary integer coordinates may have common content. That distinction is essential: native common content is exactly what can reveal a factor.

Every isotropic vector with \(G\le2NC\) obeys
\[
                         0<|D|\le\sqrt N.                 \tag{3}
\]
For \(\kappa=1\), isotropy gives \(G=2E^2\) and \(CD^2\le E^2\). For \(\kappa=-1\), it gives \(G=2CD^2\). If \(D=0\), the remaining equation is either a square equal to \(N\) times a square, or a sum of two positive squares, so the vector would be zero.

There is in fact an isotropic shortest vector in this ball. In weighted Euclidean coordinates the parity lattice has covolume at most \(2(NC)^{3/2}\). The three-dimensional Hermite constant \(2^{1/3}\) gives a nonzero minimum \(G\le2NC\). Below the boundary, divisibility of \(Q\) forces isotropy. At equality the lattice attains its Hermite bound, and its minimal vectors must span the ambient space: otherwise a determinant-preserving expansion of their span increases its minimum. For \(\kappa=1\), a nonisotropic boundary vector with \(Q=G\) would have \(W=D=0\) and \(NC\mid E\), impossible at \(G=2NC\). The remaining nonisotropic minima would all lie in \(E=0\). For \(\kappa=-1\), the \(Q=-G\) axis would have \(E=W=0\) and \(N\mid D\), again impossible since \(N>2\); all other nonisotropic minima would lie in \(D=0\). Either proper-plane conclusion contradicts the spanning property. This proves existence without factoring \(N\) or \(C\). The parity-lattice and shortest-vector mechanism is classical; the argument above supplies the signed boundary and written-power details used here. [Cremona–Rusin, §2.6, pp.15–16](https://johncremona.github.io/papers/conics.pdf#page=15)

## Capture by one helper-lattice direction

**Theorem.** Assume
\[
 p>\sqrt2\,N^{1/4}\quad\text{if }\kappa=1,
 \qquad p>N^{1/4}\quad\text{if }\kappa=-1.                 \tag{4}
\]
There is a deterministic algorithm polynomial in the written bit lengths of \(N,C,h,v\) that produces a proper factor whenever some lattice-primitive isotropic vector of \(\Lambda_2\) with \(G\le2NC\) has \(1<\gcd(D,N)<N\). It reconstructs at most two candidate primitive lattice rays from one shortest vector of
\[
             \Lambda_v=\{(a,b)\in\mathbb Z^2:a\equiv vb\pmod C\}
 \tag{5}
\]
with squared metric \(a^2+Nb^2\).

To prove the theorem, let \((E,W,D)\) be such an informative vector. By (3), \(q>\sqrt N\) cannot divide \(D\). Thus its native denominator gcd is \(p\). Isotropy first implies \(p\mid E\), and then \(p\mid W\), because \(N\) is squarefree and \(C\) is a native unit. Since \(p\) is also a unit modulo \(C\),
\[
             r=(E/p,W/p)\in\Lambda_v.
\]
For \(\kappa=1\), its squared metric is at most \(2NC/p^2<C\sqrt N\). For \(\kappa=-1\), the sharper identity \(E^2+NW^2=CD^2\) bounds it by \(CN/p^2<C\sqrt N\).

The covolume of the weighted lattice (5) is \(C\sqrt N\). Let \(s\) be any shortest nonzero helper vector, obtained by exact two-dimensional Gauss reduction. If \(s\) and \(r\) were independent, their weighted determinant would have magnitude at least \(C\sqrt N\). But it is at most the product of their lengths, hence at most the squared length of \(r\), strictly smaller than that value. Therefore every shortest helper vector lies on the same rational line as \(r\). The algorithm need not know \(p\) to find this line.

Divide the integer coordinates of \(s\) by their gcd to obtain a primitive pair \((A,B)\). Form
\[
                    \delta=\frac{A^2-\kappa NB^2}{C}.
 \tag{6}
\]
A captured isotropic ray requires \(\delta>0\) to be a rational square. Reduce the fraction and test its numerator and denominator by exact integer square roots. If this fails, there was no informative ray under the theorem's premises. Otherwise write \(\sqrt\delta=d_0/e_0\) in lowest positive terms and form the primitive integer triples
\[
                   (a,b,d)=(e_0A,e_0B,\pm d_0).           \tag{7}
\]
Both signs are needed. For each, the least positive multiplier placing it in the certificate lattice is
\[
 m=\operatorname{lcm}\!\left(
       \frac{N}{\gcd(N,a-hd)},\frac{C}{\gcd(C,a-vb)}
                         \right).                         \tag{8}
\]
The parity condition is automatic because \(Q=0\). Test \(G(ma,mb,md)\le2NC\) and compute \(\gcd(md,N)\). A proper value is the requested factor.

Formula (8) describes the entire integer intersection of this ray with \(\Lambda_2\). The original vector, being lattice-primitive, is exactly this least multiple up to overall sign. Thus an informative input ray cannot be missed. Conversely every reported gcd is verified. The capture conclusion is about lattice-primitive vectors; an arbitrary larger multiple can introduce an artificial native gcd even when the primitive lattice ray has unit denominator.

All operations have polynomial bit cost. The helper basis \((C,0),(v,1)\) and metric \(\operatorname{diag}(1,N)\) have written-size entries. Gauss reduction uses exact integer scalar products, and (6)–(8) use gcds, integer square roots and bounded-size products. No root enumeration modulo a hidden factor is performed. A supplied bank of helper orientations incurs linear overhead in its written size. In particular any informative isotropic shortest vector is covered, since a shortest vector is automatically lattice-primitive.

For an elementary positive certificate example, take \(N=77,C=93,\kappa=-1,h=59,v=4\). Both congruences (1) hold. The helper shortest direction is \((4,1)\), so (7) gives \((4,1,\pm1)\). For the positive sign (8) gives \(m=7\), yielding \((28,7,7)\), with \(G=9114\le2NC=14322\) and denominator gcd 7. This checks the reconstruction; it is not a source-success claim or an example sampled from a prime rectangle.

## A genuine rectangle where all helper orientations fail

The known high-first prime-rectangle edge has coefficients \(U,L\), where \(U-L=Nk^2\), and an ordinary point satisfying \(Ux^2-Ly^2=\kappa z^2\). Its norm identity is
\[
 (Ux-Ly)^2-\kappa N(kz)^2=UL(x-y)^2.                     \tag{9}
\]
Thus its helper coefficient is \(C=UL\), and the readily supplied native certificate is \(h=L\) or the one global opposite sign. A different root of \(C\) at \(N\) already gives a root of one after division by \(L\), and hence a factor if its signs are mixed. Auxiliary roots \(v\) can be enumerated from the known helper primes. The existence of several such choices does not force any native gcd.

This last limitation is witnessed by the first all-unit rectangle in the original \(N=4087=61\cdot67\) supplementary census. Its two rows are
\[
 (269484707,269484779,269484851),\qquad
 (274781459,274781531,274781603),
\]
with common color \(\kappa=-1\). The finite check uses all three vertical channels and the outer crossed channel. Each vertical helper coefficient has two distinct prime factors and four square-root orientations. The crossed coefficient has four distinct prime factors and sixteen orientations. All 28 certificate lattices were enumerated through the complete bound \(G\le2NC\), identifying opposite vectors. They contain 148 vectors with orientation multiplicity. Every enumerated vector is isotropic and every denominator is a native unit. Negating the inherited certificate is handled by \((E,W,D)\mapsto(-E,-W,D)\), so this also covers the other global native sign.

The primary enumeration uses exact rational Gram–Schmidt bounds. An independent replay reconstructs each certificate basis and uses PARI's Gauss/LLL preprocessing and robust short-vector enumeration at 128-digit precision; it checks every returned vector by integer arithmetic and matches all 148 against the exact enumeration. A default-precision preliminary call failed before returning counts and was retried with the robust implementation. The fixture, failed-call qualification and both implementations are retained. This is an exhaustive certificate-ball check for one fixed selected rectangle, not an estimate of the distribution on growing inputs. [Original supplementary census](https://github.com/sashakolpakov/wimmelbilder/tree/494925d6c4a674fb2208e5ecd6433a2a48f85a2f/research/2026-12-12-034420-885038Z-hourly-33b9f171fe9f)

The accompanying reproducibility files are `check_rectangle_short_norm_orientations.py/.json` and `check_rectangle_short_norm_orientations_pari_independent.py/.json`; the publication evidence index records their pins and the additional arithmetic verifier. The PARI replay accepts the primary JSON path as an optional argument, defaults to a sibling fixture, and finds `gp` on PATH. It requires no unpublished research file.

The theorem turns any useful short certificate in the stated range into a paid two-dimensional readout. The actual fixed rectangle shows that a useful certificate need not occur among all helper orientations. Neither the height bound nor a unit right-hand side proves the input-uniform success probability still required for an all-input quarter-scale factoring algorithm.
