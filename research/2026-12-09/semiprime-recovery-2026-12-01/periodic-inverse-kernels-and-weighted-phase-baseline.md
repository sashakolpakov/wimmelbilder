# Periodic inverse kernels and a weighted phase baseline

Let \(M=2^m\ge8\), let \(N\) be odd, and write \(e_q(u)=\exp(2\pi i u/q)\). Let \(U(q)=\{1,3,\ldots,q-1\}\) and let \(b\ge0\) be an integer accuracy parameter. All phase inverses are modulo the displayed modulus. Put
\[
 P_{s,q}(x)=\sum_{v\in\mathbb Z}(x+vq)^{-s},\qquad
 T(q)=\sum_{x\in U(q)}P_{4,q}(x)P_{2,q}([N/x]_q),\quad s=2,4.
\]
There is a deterministic \(O(\sqrt M\,\operatorname{poly}(\log M,\operatorname{bitlen}N,b))\) algorithm for absolute error \(2^{-b}\) in \(T(M)\). This is a numerical-modulus baseline, not the all-input \(L_N[1/4,O(1)]\) target. The [complete inverse-permutation receiver](../divisor-sums-on-the-complete-dyadic-inverse-permutation.md) uses a scaled version; its scaling requires only additional logarithmic precision bits. No target runs or numerical fixtures are used here.

## Exact Fourier and character inventories

For \(0\le a<q/2\),
\[
 \sum_{x\in U(q)}P_{s,q}(x)e_q(-ax)=\pi^s A_s(a/q),\qquad
 A_2(t)=\tfrac14-t,\quad A_4(t)=\tfrac1{48}-\tfrac12t^2+\tfrac23t^3. \tag{1}
\]
The transforms change sign under \(a\mapsto a+q/2\). The left side sums \(e(-an/q)/n^s\) over all nonzero odd integers; subtracting the even terms from the Bernoulli Fourier series proves (1). Thus the half-grid degrees are three and one. [DLMF 24.8.3](https://dlmf.nist.gov/24.8.E3)

Multiplicative orthogonality gives the same-character identity
\[
 T(M)=\frac4{\varphi(M)}\sum_{\chi\bmod M,\ \chi(-1)=1}
            \overline{\chi(N)}L(4,\chi)L(2,\chi).             \tag{2}
\]
Here is its precise primitive-conductor transformation. For primitive even \(\chi\bmod q\), \(q\ge8\) dyadic, set
\(B_s(\chi)=\sum_{a\in U(q)}\overline{\chi(a)}B_s(a/q)\) and
\(\tau(\chi)=\sum_{a\in U(q)}\chi(a)e_q(a)\). The Bernoulli series and primitive Gauss identity give
\[
 L(2,\chi)=\frac{\pi^2\tau(\chi)}q B_2(\chi),\qquad
 L(4,\chi)=-\frac{\pi^4\tau(\chi)}{3q}B_4(\chi).
\]
Imprimitive Gauss sums at these moduli vanish. Hence, defining
\(K(A,B;q)=\sum_{x\in U(q)}e_q(Ax+Bx^{-1})\), even-character orthogonality implies
\[
 \sum_{\chi\ {\rm primitive,even}}\tau(\chi)^2\overline{\chi(t)}
 =\frac{\varphi(q)}2\{K(1,t;q)+K(1,-t;q)\}.
\]
The primitive moment \(\sum_\chi\overline{\chi(N)}L(4,\chi)L(2,\chi)\) is therefore
\[
 -\frac{\pi^6\varphi(q)}{6q^2}
 \sum_{a,b\in U(q)}B_4(a/q)B_2(b/q)
               \{K(1,Nab;q)+K(1,-Nab;q)\}.                  \tag{3}
\]
Induction from a nonprincipal dyadic primitive conductor leaves these \(L\)-values unchanged; the principal term is \(\pi^6/768\). Conductor decomposition has \(O(\log M)\) levels but does not by itself price their weighted outer sums. The induction and Gauss conventions are [DLMF 25.15.4–6](https://dlmf.nist.gov/25.15); the finite identities above also follow directly from the absolutely convergent Bernoulli series.

## The paid square-root inventory

Write
\[
 R_q=\sum_{\substack{0<a,b<q/2\\a,b\ {\rm odd}}}
                     A_4(a/q)A_2(b/q)K(a,Nb;q).
\]
Odd-grid Fourier inversion and common two-adic valuation grouping give
\[
 T(M)=\frac{\pi^6}{96M}
       +\sum_{q=8,16,\ldots,M}\frac{4\pi^6}{Mq}R_q.          \tag{4}
\]
The inversion prefactor is \(4\pi^6/M^2\). Two zero frequencies give the constant; a single zero gives a vanishing Ramanujan sum. Unequal nonzero valuations give a vanishing reduced Kloosterman sum. A common valuation factor \(g\) leaves \(q=M/g\) and multiplicity \(g\). The \(q=4\) term vanishes because \(A_2(1/4)=0\).

At one level put \(R=2^{\lfloor(\log_2q)/2\rfloor}\), \(Q=2^{\lceil(\log_2q)/2\rceil}\), so \(q=RQ\). Expanding \(x=z+Qt\) yields
\[
 K(a,Nb;q)=R\!\sum_{\substack{z\in U(Q)\\az^2\equiv Nb\ (R)}}
                           e_q(az+Nbz^{-1}).                 \tag{5}
\]
The complete \(t\)-sum is orthogonality modulo \(R\), and \(Q^2\) is divisible by \(q\). This is the acquired operation in [complete dyadic character batches](complete-character-batches-for-a-dyadic-affine-feature.md#evaluate-one-complete-odd-coset). Classical complete dyadic formulas appear in [Gurak, §3, printed pp.78–79](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C17D49BB776E751D07113FE0B67C5BCF/S0008439500007153a.pdf/polynomials_for_kloosterman_sums.pdf#page=8).

Enumerate the \(Q/2\) odd values of \(z\). Split the original frequency rectangle exactly as
\[
 a=a_0+Ru,\quad b=b_0+Rv,\qquad
 0<a_0,b_0<R\ {\rm odd},\quad0\le u,v<Q/2.
\]
The high-digit ratios are \(e_Q(z)\) and \(e_Q(Nz^{-1})\). Apply \((w\partial_w)^j\), \(0\le j\le3\), to \((1-w^{Q/2})/(1-w)\) to acquire the finite polynomial-weighted geometric sums. Both ratios are primitive \(Q\)-th roots, with nonzero denominators at least \(4/Q\) in magnitude; their fixed-degree evaluation needs only logarithmic guard bits. Thus \(R_q\) is \(R\) times the sum over \(z\) of expressions
\[
 \sum_{\substack{0<a_0,b_0<R\\a_0,b_0\ {\rm odd}\\Nb_0\equiv a_0z^2\ (R)}}
 H_z(a_0,b_0)e_q(a_0z+Nb_0z^{-1}),                            \tag{6}
\]
where \(H_z\) has total degree at most four and computable complex coefficients.

For fixed \(z\), this is a marked linear phase on an explicit affine lattice coset. With \(\beta=[N^{-1}z^2]_R\), use
\((a_0,b_0)=(1,\beta)+u(2,2\beta)+v(0,R)\); pulling back the rectangle gives a rational polygon with polynomial-bit data. Compute its short rational generating function, apply the at-most-four Euler derivatives for the mark, and evaluate at the specified roots of unity. Removable poles are resolved by a generic rational exponential perturbation and the constant Laurent coefficient. Denominator order is bounded in fixed dimension, and a nonzero root-of-unity denominator has magnitude at least \(4/q\). Thus term counts, coefficient heights and required working precision are polynomial in the input bits and accuracy. This directly specializes [Barvinok–Woods, Theorem 1.7 and §2, printed pp.5–9](https://arxiv.org/pdf/math/0211146#page=5). It uses a supplied affine coset, not a nonlinear point set.

All geometric coefficients, site counts and the factor \(R\) are bounded by fixed powers of \(q\). Use \(b+O(\log M+\operatorname{bitlen}N)\) accuracy bits plus the terminal's polynomial guards and accumulate the \(Q/2\) calls. The sum of \(\sqrt q\) over dyadic levels is \(O(\sqrt M)\), proving the baseline. No relative accuracy for a small signed intermediate is asserted.

## Exact reorderings and their retained carry

For odd \(u\) and \(q\ge8\), Fourier inversion gives
\[
 \sum_{\substack{0<a<q/2\\a\ {\rm odd}}}A_s(a/q)e_q(au)
 =\frac{q}{4\pi^s}\{P_{s,q}(u)-P_{s,q}(u+q/2)\}.
\]
Since \(K(a,Nb;q)=K(1,Nab;q)\), reversing the summations gives
\[
 R_q=\frac{q^2}{16\pi^6}\Delta T(q),\qquad
 \Delta T(q)=4T(q)-2T(q/2).                                  \tag{7}
\]
Here \(\Delta T(q)=\sum_{u\in U(q)}[P_{4,q}(u)-P_{4,q}(u+q/2)][P_{2,q}(N/u)-P_{2,q}(N/u+q/2)]\), with periodic arguments understood. Define \(C(q)=\sum_{u\in U(q)}P_{4,q}(u)P_{2,q}(N/u+q/2)\). Pairing the two inverse lifts gives \(T(q/2)=T(q)+C(q)\), while expanding the differences gives \(\Delta T(q)=2T(q)-2C(q)\). Substitution in (4) telescopes to an identity: \(T(4)=\pi^6/384\) cancels the constant. This does not supply a new boundary value.

The generating identity behind the fixed polynomial moments is
\[
 G_q(w)=\sum_{\substack{0<a<q/2\\a\ {\rm odd}}}w^a
       =\frac{w(1-w^{q/2})}{1-w^2},
\]
\[
 \sum_{\substack{0<a,b<q/2\\a,b\ {\rm odd}}}U^aV^bK(a,Nb;q)
 =\sum_{x\in U(q)}G_q(Ue_q(x))G_q(Ve_q(N/x)).                 \tag{8}
\]
Applying \(A_4((U\partial_U)/q)A_2((V\partial_V)/q)\), then setting \(U=V=1\), gives \(R_q\). At these nodes \(G_q(e_q(x))=2e_q(x)/(1-e_q(2x))\): the resulting derivatives are again inverse-variable cotangent/cosecant sums, not complete polynomial Gauss sums.

Nor can (6) be made affine just by adding \(z\) as another coordinate. The joint set satisfies
\[
 Nb_0-a_0z^2=Rh,\qquad b_0=[N^{-1}a_0z^2]_R,
\]
and the phase retains exactly
\[
 e_q(a_0z+Nb_0z^{-1})=e_q(2a_0z)e_Q(hz^{-1}).                 \tag{9}
\]
The high-digit coefficients also retain \(e_Q(Nz^{-1})\). Orthogonality for the quadratic congruence alone does not remove these factors or the canonical quotient in \(h\). The terminal's rational-polytope theorem does not acquire this cubic equality set. Standard parametric Barvinok likewise assumes fixed matrices in \(Ax\ge Bp+c\); it does not allow a parameter multiplying another unknown. [Verdoolaege–Seghir–Beyls, Eq.(1), p.2](https://icps.u-strasbg.fr/upload/icps-2004-128.pdf#page=2)

## Representation-dependent scope

For \(M\ge64\) the normalized scalar \((M/\pi)^6T(M)\) has degree \(M/8\), and Galois automorphisms change \(N\) to \(a^2N\), as proved in the [inverse-permutation note](../divisor-sums-on-the-complete-dyadic-inverse-permutation.md#exact-degree-of-the-normalized-trigonometric-sum). Universal elements for the mod-eight squareclasses therefore describe the conjugates, but a short evaluable expression for each universal element is still needed. Large degree is not a circuit or numerical-evaluation lower bound: the usual cyclotomic generator itself has a short description.

The inspected interfaces charge a supplied representation. Fieker's sparse model stores monomial lists; Theorem 1 charges addition by their total term count and multiplication by the product, up to a logarithm. It does not acquire this inverse sum's sparse list. [Fieker, §2 and Theorem 1, pp.2–3](https://magma.maths.usyd.edu.au/users/claus/pub/cyclo.pdf#page=3) GAP's `GaloisCyc` acts on given basis coordinates, and its internal implementation uses a conductor-length list. [GAP §§18.5–18.6](https://gap-system.github.io/gap/doc/ref/chap18.html#SECT005) A small real error in one embedding is not an algebraic representation: \(2-\zeta_M-\zeta_M^{-1}=O(M^{-2})\) has order-one conjugates.

Inverse-Bernoulli expressions also occur as Cochrane sums. The inspected Wang–Xu–Jia Theorems 1.1–1.2 give a bound and a multiplier-averaged mean-square asymptotic at prime modulus, not an individual fine dyadic evaluator. [Primary paper, printed p.30184](https://www.aimspress.com/aimspress-data/math/2023/12/PDF/math-08-12-1542.pdf#page=3) These statements concern the inspected contracts and exact reorderings, not a lower bound on other aggregate algorithms. The paid baseline remains (4)–(6); sharing its canonical-quotient-dependent contributions at the target cost remains unacquired.
