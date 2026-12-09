# Two elliptic sections generating witness addresses at inert semiprimes

Let \(n=p^\alpha q^\beta\) for two distinct sufficiently large primes \(p,q\equiv3\bmod4\) and arbitrary positive exponents. Using only \(n\), one can sample a seed \(x_0\) and, at that seed, repeatedly sample admissible addresses for its three square classes in polynomial expected bit time. With probability at least \(c/(1+\log n)\) over the seed parameter, the conditional address law is exactly uniform on **every** address with those three classes. The primes can have different sizes. The algorithm draws its own classes and requires no test of whether the parameter has this coverage. The proof counts points on unramified covers of a genus-two curve. We first prove coverage for \(n=pq\) with both primes \(3\bmod8\), then treat higher digits and the binary rank test at primes \(7\bmod8\).

## The two points and their address law

Write \(f(t)=t^3-t\). Choose \(s\) uniformly modulo \(n\) subject to \(s(s^2+1)(s^2-2)(2s^2-1)\) being a unit, by ordinary rejection. At most seven residues per prime are excluded. Define
\[
 t=(2s^2-1)/3,\quad h=(2-s^2)/(3s^2),\quad d=f(t),\quad x_0=t-1.
\]
Here \(h=t(1/s)\) when \(t\) is viewed as a function of \(s\). Direct substitution gives \(f(h)=d/s^6\). On \(E_d:Y^2=X^3-d^2X\) we thus have two points
\[
                  P=(dt,d^2),\qquad S=(dh,d^2/s^3).
\]
The desired classes are represented by \(t-1,t,t+1\). Rational changes of parameter that give independent points on twists of a fixed elliptic curve are also used by Rubin and Silverberg. Here we need generation after reduction at both input primes. [Rubin and Silverberg](https://arxiv.org/pdf/math/0010056)

Put \(G=E_d(\mathbb Z/n)\) and \(K=\langle 2P,2S\rangle\). Draw independent uniform additive indices modulo \(\#G\), form \(P+2aP+2bS\), and retry if it reduces to infinity or to a point with zero ordinate at either prime. At a good point the address is \(X/d-1\) in affine coordinates. Exact additive indices with this unknown period use the wide uniform interval and rare correction from the one-point sampler, independently for each index. Complete projective addition computes both multiples and their sum even when a chart degenerates at just one prime. The point before the goodness test is uniform on \(P+K\). [Unknown-period additive index and square-class correspondence](exact-elliptic-orbits-of-a-three-square-class-witness.md) · [Projective implementation over the composite ring](gaussian-elliptic-orbits-of-a-three-square-class-witness.md)

For either prime \(v\), cancellation of \(X\) with \(-X\) in the quadratic character sum gives \(\#E_d(\mathbb F_v)=v+1\). The smaller invariant factor divides \(v-1\) and \(v+1\), and full rational two-torsion makes it two. Hence \(2E_d(\mathbb F_v)\) is cyclic of odd order \(m_v=(v+1)/4\). The image of \(K\) there has at least three elements because \(2P\ne0\). The local coset therefore contains a proportion at most \(1/3\) of two-torsion points, since the difference of two of them cannot be a nonzero element of an odd group. A union bound gives acceptance at least \(1/3\) for each seed, which pays for the retries. The square-class correspondence places every output in the required classes. When \(K=2G\), every admissible address has four good points above it, from the independent choices of ordinate sign at the two primes. Projection is then uniform. [Finite-field invariant factors, equations (3) and (4)](https://doi.org/10.1017/S0004972700035048)

## Counting the reductions of the two sections

Fix a prime \(v>3\), \(v\equiv3\bmod8\), and let \(\eta\) range over 1 and a nonsquare in \(\mathbb F_v\). The smooth projective model of \(C_\eta:w^2=\eta f(t(s))\) has genus two. Its degree-six polynomial has distinct roots with squares \(1/2,2,-1\). Off the excluded values of \(s\), exactly one \(\eta\) admits two choices of \(w\). For the proof, give the two choices equal probability. Conditional on the resulting \(\eta\), this samples uniform good rational points of \(C_\eta\). The excluded part of each projective curve has bounded cardinality independent of \(v\).

On \(D_\eta:Y^2=\eta f(X)\) the two maps of \(C_\eta\) are
\[
              \phi_1=(t,w),\qquad \phi_2=(h,w/s^3).
\]
The isomorphism \(E_d\to D_\eta\) is \((X,Y)\mapsto(X/d,wY/d^2)\), carrying \(P,S\) to \(\phi_1,\phi_2\). Changing \(w\) negates both and preserves their local span and global generation. Each map has degree two. For the first, the quadratic equation for \(s\) gives the upper bound, and the involution \(s\mapsto-s,\ w\mapsto w\) fixes the image. For the second use the automorphism \((s,w)\mapsto(1/s,w/s^3)\). The first involution fixes \(\phi_1\) and negates \(\phi_2\). Thus \(\phi_{1*}\phi_2^*=\phi_{2*}\phi_1^*=0\) on Jacobians, since each homomorphism equals its negative and a connected curve has constant image in two-torsion. Also \(\phi_{i*}\phi_i^*=[2]\). Consequently the induced map
\[
 \Phi=(\phi_{1*},\phi_{2*}):J(C_\eta)\longrightarrow A=D_\eta^2
\]
composed with \((U,V)\mapsto\phi_1^*U+\phi_2^*V\) equals multiplication by two on \(A\). These are equal-dimensional abelian varieties, so \(\Phi\) is an isogeny of degree dividing 16.

For any quotient \(\pi:A(\mathbb F_v)\to H\) of odd order, write \(\phi=(\phi_1,\phi_2)\). Uniform good \(c\in C_\eta(\mathbb F_v)\) satisfies, for every \(e\in H\),
\[
       \Pr[\pi\phi(c)=e]=|H|^{-1}+O(v^{-1/2}).                 \tag{1}
\]
The constant is absolute, including when \(|H|\) is large. To see this, factor the Lang isogeny \(F-1:A\to A\) through \(A/\ker\pi\), where \(F\) is Frobenius and \(\ker\pi\) is inside the constant group \(A(\mathbb F_v)\). The remaining isogeny has constant kernel \(H\) and is étale since \(F-1\) has invertible differential. Choose a rational lift \(a_e\in A(\mathbb F_v)\) of \(e\) and pull this remaining isogeny back under \(\phi-a_e\). Over a rational \(c\), Frobenius translates a lift by \(\pi(\phi(c)-a_e)\), by the defining Lang equation. Thus the number of rational points upstairs equals \(|H|\) times the wanted number downstairs on the complete curve. [The Jacobian Lang-cover construction](https://epiga.episciences.org/13900/pdf#page=4)

The pullback is geometrically connected. Otherwise its geometric monodromy would be a proper subgroup of the abelian group \(H\). Some quotient of prime order \(\ell\mid |H|\) would have trivial monodromy, giving a lift of the geometric curve through the corresponding degree-\(\ell\) isogeny to \(A\). Subtracting the image of a basepoint, the universal property of the Jacobian would factor \(\Phi\) through that isogeny. This contradicts its degree dividing 16. The connected étale cover has genus \(1+|H|\) by Riemann–Hurwitz. Hasse–Weil, followed by division by \(|H|\), gives \((v+1)/|H|+O(\sqrt v)\) points downstairs. Removing the bounded exceptional set and normalizing by \(v+O(\sqrt v)\) proves (1). [Hasse–Weil and Riemann–Hurwitz, Theorems 1.6 and 2.2](https://www.math.colostate.edu/~pries/Preprints/00DecPreprints/05VIGRE.pdf#page=3)

## Simultaneous generation

Conditional on the two twists \(\eta_p,\eta_q\), the local curve points are independent by CRT. We may choose a generator of each cyclic doubles group for this proof and write \(V_v\) for the row of two coefficients of \((2\phi_1,2\phi_2)\) in \((\mathbb Z/m_v)^2\). Each quotient tested on this row is the image of \(A(\mathbb F_v)\), so (1) applies. For example, at a single prime the failure probability is at most \(\sum_{\ell\mid m_v,\ \ell\ {\rm prime}}\ell^{-2}+O(\log(v)/\sqrt v)\), by testing the zero row modulo each \(\ell\). The issue at two primes is linear dependence at a shared \(\ell\). Generation modulo all prime divisors of the finite group order implies generation of the entire group, by applying the prime-index subgroup test to the quotient by the generated subgroup.

Put \(u=\min(p,q)\), \(z=c_0\log u\), and let \(k\) be the product of the shared prime divisors of \(m_p,m_q\) up to \(z\). Choose the absolute \(c_0>0\) small enough that \(k\le u^{1/16}\). The elementary bound \(\sum_{\ell\le z,\ \ell\ {\rm prime}}\log\ell=O(z)\) follows by bounding the product of primes in a dyadic interval by a central binomial coefficient. For each exact row modulo \(k\), (1) gives probability \(k^{-2}(1+O(k^2/\sqrt v))\). Under independent uniform rows, the fraction giving independent rows at all these primes is
\[
             \prod_{\ell\mid k,\ \ell\ {\rm prime}}(1-\ell^{-2})(1-\ell^{-1})
                  \gg (1+\log n)^{-1}.
\]
Indeed the product of \(1-\ell^{-2}\) is bounded below, while ordering the prime divisors gives \(\prod_{\ell\mid k}(1-\ell^{-1})\ge1/(1+\omega(k))\), with the product here over primes. The relative estimate on each exact pair of rows preserves this lower bound.

Fix any such successful pair modulo \(k\). For each \(\ell\nmid k\) dividing \(m_v\), the conditional probability of a prescribed codimension-\(j\) affine subspace of \(V_v\bmod\ell\), \(j=1,2\), is at most
\[
                    \ell^{-j}+O(k^2/\sqrt v).                    \tag{2}
\]
Here and below \(\ell\) denotes a prime. Apply (1) to the joint quotient of order \(k^2\ell^j\) and divide by the probability of the prescribed row modulo \(k\). Independence between the primes persists under this conditioning. If \(\ell\) divides only one order, the failure is a zero row, with leading probability \(\ell^{-2}\). The sum of these leading probabilities is at most \(2\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}<1/2\). For a shared \(\ell>z\), first test the row at \(p\) for zero. Given any nonzero row, the row at \(q\) must avoid its span. The combined failure bound from (2) is \(\ell^{-2}+\ell^{-1}+O(k^2/\sqrt p+k^2/\sqrt q)\). The sum of the leading terms for these shared primes is \(O(\log u/(z\log z))=o(1)\), since their product divides \(m_u\). The sum of all errors is
\[
          O\!\left(k^2\frac{\log p}{\sqrt p}
                 +k^2\frac{\log q}{\sqrt q}\right)=o(1)
\]
as \(u\) grows, uniformly even if the larger prime grows much faster. Thus every successful small-residue pair extends to full generation with probability bounded below by an absolute constant. This proves the asserted seed probability after averaging over the twists and the auxiliary signs.

## Counting seeds with prescribed classes

There is a stronger conditional count. Fix any three unit classes represented at \(v\) by \(a,b,c\), and condition the parameter on \((t-1)/a,t/b,(t+1)/c\) all being squares. Replace \(C_\eta\) with the smooth projective curve \(W\) obtained by adjoining their three square roots to the rational function field of \(s\). Their pairs of simple roots are disjoint, so the degree-eight multiquadratic cover is geometrically connected. Its six geometric branch points have inertia two, and infinity is unramified. Riemann–Hurwitz gives genus five. With \(\eta=1/(abc)\), the product of the three roots gives a map \(W\to C_\eta\) of degree four. A connected odd-degree Galois Lang pullback over \(C_\eta\) remains connected after this base change, by coprimality of the two extension degrees. The pullback over \(W\) is étale of degree \(|H|\) and has genus \(1+4|H|\). This proves (1) again for the two sections on \(W\), with a uniform absolute constant. Every eligible good \(s\) has eight rational lifts and its selected \(w\) takes either sign equally often. In particular every prescribed class triple occurs with probability \(1/8+O(v^{-1/2})\) at each prime, and conditional on the prescribed classes at both primes the same full-generation lower bound holds. This counts the parameters satisfying a named class constraint. The implemented sampler tests the unit condition on \(s\) and computes the classes that result.

The argument for imposing the three classes by a genus-five cover was contributed during independent review.

## Two prime powers

The same probability and sampler hold for \(n=p^\alpha q^\beta\), with arbitrary positive exponents and the same two sufficiently large primes \(3\bmod8\). Choices of square classes and the goodness test use only the residue fields. The exact index sampler and projective formulas already operate over the full ring. It remains to verify generation at each new prime dividing the local group order.

Write \(v^e\parallel n\), with \(e\ge2\). The kernel of \(E(\mathbb Z/v^e)\to E(\mathbb F_v)\) is cyclic of order \(v^{e-1}\). Indeed smoothness gives one free digit at each step. In the parameter \(T=-X/Y\) at the identity of the short Weierstrass model, formal multiplication by \(v\) has integral coefficients, linear term \(vT\), and no even terms because negation sends \(T\) to \(-T\). On a parameter of positive valuation its terms of degree at least three have strictly greater valuation than \(vT\). Thus a point of parameter valuation one generates the kernel. The quotient has order \(v+1\), prime to \(v\). Multiplication by \(v+1\) kills the prime-to-\(v\) part and is a unit on the kernel. In particular the local doubles group is cyclic of order \(m_vv^{e-1}\). [Reduction kernel and formal parameter](https://www.monnerat.info/publications/anomalous.pdf#page=3)

Fix a good \(s\bmod v\), a lift of \(\eta\) to a unit and one sign of \(w\bmod v\). Hensel lifting \(w^2=\eta f(t(s))\) gives the isomorphism to the same smooth \(D_\eta\) throughout this residue disk. Consider the two formal first digits of \([2(v+1)]\phi_i\), in \(v\mathbb Z/v^2\simeq\mathbb F_v\). Under the uniform change \(s\mapsto s+vj\bmod v^2\) they form a uniform point on an affine line in \(\mathbb F_v^2\). Indeed the first-order variation of each regular map is linear in \(j\). For the first map the abscissa has derivative \(4s/3\ne0\), and \(w\ne0\) makes that abscissa a local parameter. Multiplication by \(2(v+1)\) has invertible differential modulo \(v\). Hence the first coordinate of the direction is nonzero. This row is zero with probability at most \(1/v\), and it detects generation of the whole local \(v\)-primary part.

Take \(p<q\). The only new cross-prime rank condition occurs if \(\alpha\ge2\) and \(p\mid m_q\). Conditional on the successful small rows modulo \(k\), fix the seed and its auxiliary sign at \(p\) modulo \(p\). By (2) the residue row at \(q\) modulo \(p\) lies in the fixed direction space of the formal line with probability at most \(1/p+O(k^2/\sqrt q)\). This includes the zero row. Otherwise its span meets the formal affine line at just one point, which costs another \(1/p\) at most. The independent \(q\)-lift can fail its own formal test with probability at most \(1/q\) if \(\beta\ge2\). These are additional terms in the earlier conditional union bound, all \(o(1)\). This proves the claim for arbitrary exponents. The same argument applies under the three prescribed unit classes, which impose no condition on higher digits.

## The other inert residue class

The unconditioned full-generation result extends to **any two distinct sufficiently large prime bases \(p,q\equiv3\bmod4\)**, with arbitrary positive exponents. For a base \(v\equiv7\bmod8\), the cyclic group of doubles has even order. All preceding odd-order quotient counts still apply. The elliptic group has order \(v+1\) and smaller invariant factor two, and the two maps of the genus-two curve induce the same isogeny of 2-power degree. The only additional test is the rank of the two coefficients modulo two at the sites with even doubles order.

Write \(\chi\) for the local quadratic character and put \(A_0=\chi(t-1), B_0=\chi(t), C_0=\chi(t+1)\) and \(D=A_0B_0C_0\). In \(E_d(\mathbb F_v)/2E_d(\mathbb F_v)\) use the two signs \((\chi(X),\chi(X-d))\), with the root extensions of the square-class homomorphisms. At \((0,0)\) these signs are \((-, -D)\), and at \((d,0)\) they are \((D,+)\) since \(\chi(2)=+1\). They generate the image of rational two-torsion. Quotienting by that image gives \(2E_d/4E_d\) via multiplication by two. At a higher prime power its value is unchanged because the formal kernel has odd order.

The sign pairs of \(P\) and \(S\) are \((A_0C_0,B_0C_0)\) and \((-B_0C_0,-A_0C_0)\), respectively. Here \(h=-(t-1)/(2s^2)\) and \(h-1=-2t/s^2\). If \(D=-1\), the second sign detects the quotient, so the row of the two generators is \((-A_0,B_0)\). If \(D=+1\), the two-torsion image is diagonal and the product of signs detects the quotient, giving row \((A_0B_0,A_0B_0)\). In each row a minus denotes the nonzero binary coefficient. For prescribed classes, full generation requires that these rows at the \(7\bmod8\) sites be linearly independent over \(\mathbb F_2\). When they are, the preceding odd-order conditional estimates give the same full-generation lower bound. For the unconditioned theorem choose \(D=-1\) at each such site. Every binary row can then be prescribed. Choose a nonzero row at one site or a basis at two sites. The genus-five count gives these sign patterns constant joint probability. All choices here are for the proof and impose no condition on higher parameter digits.

At an arbitrary seed the uniform-good-point update is efficient here as well. On the two index variables modulo \(\#G\), failure at each prime means \(2P+4aP+4bS=0\) in the reduced group. Each nonempty solution set is a subgroup coset that omits the origin. For each nonempty bad set there is a character \(\xi_v\) of the index group which is constant \(c_v\ne1\) there and equals one at the origin. The product of the at most two factors \(\xi_v-c_v\) is nonzero at the origin, vanishes on both bad sets and has at most four Fourier coefficients. Fourier inversion, Cauchy–Schwarz and Parseval imply that a nonzero function with at most four Fourier coefficients has support on at least a quarter of the group. This uniformly pays for the retry.
