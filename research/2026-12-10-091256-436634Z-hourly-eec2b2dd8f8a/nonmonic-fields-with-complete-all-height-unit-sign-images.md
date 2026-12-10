# A nonmonic field family with a complete all-height unit-sign search

For every sufficiently large odd integer \(N>1\), this note acquires an explicit integral order with reflection and computes the entire image of its relative norm-one units in \(\mathbb Z/N\mathbb Z\). There is no height restriction on the units whose image is covered. At native degree the expected work is \(L_N[1/4,O(1)]\). A mixed sign gives a verified factor; the note does not prove that a mixed sign occurs. Squarefreeness of \(N\), its prime factorization, a fundamental unit, and generators of a maximal order are not inputs.

ROOT proposed the nonmonic interpolation family and its odd slopes. The implicit-source, parameter and archive reviewers contributed the order, logarithmic rank, finite-field supplier and all-height reduction. The bounded enumeration uses the existing [complete norm listing theorem](listing-integral-norm-residues-on-clean-field-planes.md#a-listing-theorem-for-squarefree-monic-quotients). This is a distinct unit source, not a change to a previously frozen norm plane.

## 1. The exact order and its written units

Let \(h\ge7\) be odd, \(m=h-1\), \(b_i=2i-1\) for \(1\le i\le m\), and define
\[
 P(v)=\prod_{i=1}^{m}(1-b_i^2v),\qquad
 R_c(v)=v^h+(N+cv)P(v),\qquad
 a=1+c\prod_i b_i^2.                                      \tag{1}
\]
An irreducible residue class for \(c\) will be acquired below. Every positive integer lift in that class is allowed; its bit length is charged. Because \(m\) is even, \(a\) is the leading coefficient of \(R_c\). Its constant is \(N\), and
\[
                  R_c(b_i^{-2})=b_i^{-2h}.                \tag{2}
\]
Require \(R_c\) irreducible over \(\mathbb Q\), as supplied in Section 3. Put \(F=\mathbb Q(v)\), \(R_c(v)=0\). Its degree is \(h\), and
\[
                  \mathrm N_{F/\mathbb Q}(v)=-N/a<0.
\]
Consequently \(v\) is not a square in \(F\). Thus \(K=F(w)\), \(w^2=v\), has degree \(D=2h\), with involution \(\iota(w)=-w\).

Set \(U=(1+w)/(1-w)\). Its polynomial
\[
 \mathcal H(X)=(X+1)^{2h}
       R_c\!\left(\frac{(X-1)^2}{(X+1)^2}\right)             \tag{3}
\]
is integral, monic and irreducible of degree \(D\), with constant one. Monicity and the constant follow from \(R_c(1)=1\), the \(i=1\) instance of (2). Define the actual order \(\mathcal O=\mathbb Z[U]\). Its involution is \(U\mapsto U^{-1}\), which preserves this order because \(U\) is a unit.

For each \(i\), the element
\[
 V_i=\frac{1+b_iw}{1-b_iw}
     =\frac{iU-(i-1)}{i-(i-1)U}                            \tag{4}
\]
is an integral unit of \(\mathcal O\), with \(V_iV_i^\iota=1\). Both integer linear factors in the second ratio have absolute norm one. For \(i>1\), evaluate (3) at \((i-1)/i\) or \(i/(i-1)\), and apply (2); \(i=1\) gives numerator \(U\) and denominator one. Their inverses in \(\mathbb Z[U]\) are obtained by integer polynomial Bézout identities with resultant one. All coordinate bit lengths are polynomial in \(h,\log N,\log c\). The individual factors \(1\pm b_iw\) are not asserted integral: their field norms are \(1/a\).

Finally,
\[
 \mathcal H(1)=2^{2h}N,\qquad
 \mathcal O/(U-1,N)\simeq\mathbb Z/N\mathbb Z.              \tag{5}
\]
Write \(\phi(g(U))=g(1)\bmod N\) for this exact public quotient. Every \(V_i\) maps to one. If \(u\in\mathcal O\) satisfies \(uu^\iota=1\), then \(\phi(u)^2=1\bmod N\). For odd \(p^e\parallel N\) its reduction is \(+1\) or \(-1\bmod p^e\). Taking \(\gcd(\phi(u)-1,N)\) returns a proper divisor exactly when both signs occur. The quotient \(\mathcal O/(U-1)\) itself is \(\mathbb Z/(2^{2h}N)\), not \(\mathbb Z/N\).

## 2. Signature and an explicit logarithmic basis

All conclusions in this section hold uniformly for every \(c>0\) once
\[
             B=(16h)^{16h},\qquad N>B^{100}.              \tag{6}
\]
The constants are deliberately loose. In particular, the required threshold has logarithm \(O(h\log h)\), independent of \(c\).

Put \(\beta_i=b_i^{-2}\) and
\[
 \rho_i=\frac{\beta_i^m}{P'(\beta_i)}
       =-\frac{1}{b_i^4\prod_{j\ne i}(b_i^2-b_j^2)}.
 \tag{7}
\]
The nonzero \(\rho_i\), the \(\beta_i\), their pairwise gaps, and their inverses where applicable have magnitude between \(\exp(-O(h\log h))\) and \(\exp(O(h\log h))\); each lower bound may safely be replaced by \(B^{-1}\). For the signature a simpler real bracket suffices. Put \(\varepsilon=N^{-1/2}\). The intervals \([\beta_i-\varepsilon,\beta_i+\varepsilon]\) are positive and disjoint. At either endpoint,
\[
 |P(v)|\ge\varepsilon(8h^2)^{-(h-2)},\qquad v^h\le2.
\]
The factor \(N+cv\) is at least \(N\). Thus at the endpoint where \(P<0\), the value of \(R_c\) is negative, while \(R_c(\beta_i)>0\). This proves a real root \(v_i\) satisfying
\[
                         |v_i-\beta_i|\le N^{-1/2}.
 \tag{8}
\]
For the first interval use its left endpoint: \(P'(1)>0\), so the root near \(\beta_1=1\) is below one. All the others are also below one. The remaining root is real and negative, by the degree and the product of roots \(-N/a\). Counting all \(h\) roots makes them simple. Thus \(F\) is totally real, with \(m\) positive values of \(v\) and one negative value. The field \(K\) has \(2m\) real embeddings and one complex conjugate pair. The bracket estimates already follow from the weaker explicit guard \(\sqrt N>(32h^2)^{3h}\), which is implied by (6).

Choose \(w_j=\sqrt{v_j}>0\). The matrix of real logarithms of the \(m\) units (4) has
\[
 \log|V_j(w_j)|\ge\tfrac12\log N-\log(4h^2),\qquad
        0<\log|V_i(w_j)|\le\log(8h^2)\quad(i\ne j).        \tag{9}
\]
Indeed \(|b_jw_j-1|\le4h^2/\sqrt N\); for different indices the unperturbed denominator has magnitude at least \(1/h\), and the perturbation leaves at least \(1/(2h)\). These estimates are uniform for every \(c>0\). Strict diagonal dominance under (6) proves independence.

All logarithm vectors of relative norm-one units lie in an \(m\)-dimensional real space: the two real embeddings over \(v_j>0\) give opposite logarithms, and the complex pair over the negative root has absolute value one. The \(m\) vectors in (9) are therefore a basis of this entire space. This is the only rank statement needed below. No unit-group index, regulator computation or saturation is being assumed.

## 3. Acquiring an irreducible positive parameter

The following supplier is part of the construction, not an assumption that some sampled field is irreducible. Consider the rational function
\[
 f_N(v)=-\frac{v^m}{P(v)}-\frac{N}{v}
       =-\frac{v^h+NP(v)}{vP(v)}.                         \tag{10}
\]
It has degree \(h\), simple poles at \(0,\beta_1,\ldots,\beta_m\), and is unramified at infinity for sufficiently large \(N\). The fiber \(f_N(v)=c\) is \(R_c(v)=0\).

Here is an explicit uniform Morse argument. Partial fractions give
\[
 v^m/P(v)=a_\infty+\sum_i\rho_i/(v-\beta_i).
\]
In the scaled coordinate \(s=\sqrt N(v-\beta_i)\), the critical equation divided by \(N\) is
\[
 \frac{1}{(\beta_i+s/\sqrt N)^2}
       +\frac{\rho_i}{s^2}
       +\frac1N\sum_{j\ne i}
          \frac{\rho_j}{(\beta_i-\beta_j+s/\sqrt N)^2}=0.  \tag{11}
\]
Its limit has the two simple roots \(s=\pm\beta_i\sqrt{-\rho_i}\). Their moduli lie between \(B^{-2}\) and one. On circles of radius \(B^{12}/\sqrt N\) around them, the limiting expression has modulus at least one fourth of that radius, while the perturbation in (11) is at most \(B^4/\sqrt N\). These circles are disjoint and avoid all displayed poles under (6). Rouché gives exactly two simple critical points near each \(\beta_i\). Their critical values are
\[
 -N b_i^2
       \ \pm\frac{2\sqrt{-\rho_i}}{\beta_i}\sqrt N
       +O(B^{18}).                                       \tag{12}
\]
The difference of the two main terms in a pair has modulus at least \(\sqrt N/B\). Different pairs have centers separated by at least \(N\), with errors at most \(O(B\sqrt N+B^{18})\). Thus all critical values are distinct under (6). At infinity the first inverse-coordinate coefficient is \(-(N+\sum_i\rho_i)\ne0\). These are all \(2h-2\) critical points, proving the uniform Morse assertion.

The rational cover is geometrically irreducible because its numerator and denominator are coprime and the parameter enters linearly. Its simple branch cycles are transpositions; transitivity and generation by the inertia groups give geometric group \(S_h\).

All good-reduction tests can be computed exactly. Put \(A_0=v^h+NP\), \(B_0=vP\), and
\[
 W=A_0'B_0-A_0B_0',\qquad
 D_N(C)=\operatorname{Res}_v(W,A_0+CB_0).
\]
The preceding proof shows \(\deg W=\deg_C D_N=2h-2\) and \(\operatorname{disc}_C D_N\ne0\). Form a nonzero integer \(\Gamma_N\) containing \(N\), the leading coefficients, \(\operatorname{disc}(B_0)\), \(\operatorname{disc}(W)\), \(\operatorname{Res}(A_0,B_0)\), \(\operatorname{Res}(W,B_0)\), and \(\operatorname{disc}(D_N)\) as factors. Its bit length is \(O(h^2L+h^3\log h)\), \(L=\log(2N)\), by determinant bounds. At any prime \(q>2h\) not dividing \(\Gamma_N\), the same degree, simple poles and distinct simple branch values persist.

Choose such a prime in \([Y,2Y]\), with
\[
 Y\ge64h^2(h!)^2,\qquad Y\ge(2+h+\log(2N))^{C_2},         \tag{13}
\]
where a fixed sufficiently large \(C_2\) dominates the elementary bound on \(\log|\Gamma_N|\). Enumerating the interval and testing primality and the displayed divisibilities is paid. There are only polynomially many excluded primes, and the prime number theorem supplies an eligible one. Small inputs can use a fixed enlarged threshold.

The geometric and arithmetic groups modulo \(q\) are \(S_h\). The cover is tame, the Galois closure has degree \(h!\), at most \(2h-2\) branch values, and genus at most \(h\,h!\). The finite-field twist count therefore gives at least
\[
 \frac{q+1-2h\,h!\sqrt q}{h}-(2h-1)\ \ge\ \frac{q}{2h}
 \tag{14}
\]
irreducible affine fibers, with a harmless enlargement of the absolute lower bound in (13) if required. The one fiber with vanishing leading coefficient cannot contribute an irreducible degree-\(h\) polynomial. Uniform \(c_0\bmod q\) and exact irreducibility testing acquire a class in expected \(O(h)\) trials. Every integer \(c>0\) with \(c\equiv c_0\bmod q\) has the same irreducible degree-\(h\) reduction and is irreducible over \(\mathbb Q\). The integer polynomial is primitive: a common prime of its coefficients would divide \(N\), its linear coefficient would then force \(c=0\) at that prime, and its leading coefficient would be one there, a contradiction. [Kosters, Theorem 1.2 and Corollary 1.3, printed page 3](https://arxiv.org/pdf/1404.6345v2#page=3)

This count invokes the stated finite-field theorem; the elementary large-\(N\) critical-point proof supplies its actual geometric hypothesis. It is not an inference from irreducibility over a rational function field alone.

## 4. One finite list covers the entire sign image

Set
\[
             B_{\mathcal H}=1+\|\mathcal H\|_1,\qquad
             C_{\mathcal H}=h(B_{\mathcal H}+1).
 \tag{15}
\]
Every conjugate of each linear numerator and denominator in (4) has modulus at most \(C_{\mathcal H}\). Its absolute norm is one, so each modulus is also at least \(C_{\mathcal H}^{-(D-1)}\). Consequently every conjugate logarithm of \(V_i\) has absolute value at most \(D\log C_{\mathcal H}\). The exact polynomial representatives can be computed by the same Bézout identities, but no numerical logarithm computation is used for this cap.

For any \(u\in\mathcal O\) with \(uu^\iota=1\), express its logarithm vector in the real basis (9), and subtract integer multiples of that basis so the coefficients lie in \([0,1)\). Algebraically this means that some
\[
                    u'=u\prod_iV_i^{-n_i}\in\mathcal O
\]
has every conjugate of absolute value at most \(C_{\mathcal H}^{mD}\le C_{\mathcal H}^{2h^2}\). This is an existence argument for bounded representatives; the algorithm need not find the real coefficients or the integers \(n_i\). Since all \(V_i\) map to one, \(\phi(u')=\phi(u)\) exactly.

The inverse Vandermonde bound for the monic squarefree polynomial \(\mathcal H\) gives the sufficient coefficient cap
\[
                    H_*=D!B_{\mathcal H}^{D^2}C_{\mathcal H}^{2h^2}.  \tag{16}
\]
Indeed the Vandermonde determinant has modulus \(\sqrt{|\operatorname{disc}\mathcal H|}\ge1\), and its cofactors satisfy the displayed root-bound estimate. Apply the complete bounded-norm theorem to \(\mathbb Z[U]\) with numerical norm bound one and height \(H_*\). Keep exactly \(uu^\iota=1\), evaluate every survivor at \(U=1\bmod N\), and deduplicate. The resulting finite set is precisely
\[
       \{\phi(u):u\in\mathcal O,\ uu^\iota=1\},                       \tag{17}
\]
with no omitted high units. All returned elements are verified, and every value in (17) has a representative covered by (16).

The bound concerns the unit group of the explicitly written order \(\mathbb Z[U]\). It does not claim to enumerate the unit-sign image of an unspecified larger order. Nor does it claim uniformity on the infinite unit group. If (17) contains a mixed sign the gcd test factors \(N\); otherwise the output certifies that this entire unit family, at every height, has only the two global signs. This is stronger than failure of one height-truncated search but is not a statement about other fields or orders.

## 5. Work, input range and remaining incidence

Put \(L=\log(2N)\), and choose odd
\[
              h\asymp(L/\log(2L))^{1/4},\qquad
              Q=(L\log^3(2L))^{1/4}.
\]
Then \(\log Y=O(h\log h+\log L)=O(Q)\). Condition (6) holds at native degree for all sufficiently large inputs, independently of the positive lift of \(c\). Finitely many smaller inputs may be factored directly; alternatively the degree can first be reduced until (6) holds.

Write \(\ell_c=\log(c+1)\). The coefficients of \(R_c,\mathcal H\), the exact inverses in (4), and the binary cap (16) have bit length polynomial in \(h,L+\ell_c\); specifically \(\log H_*=O(h^2[L+\ell_c+h\log h])\). Thus, after the expected \(\exp(O(Q))\) setup, the complete sign-image call has cost
\[
                   \exp\bigl(O(h\log(h+L+\ell_c))\bigr).
 \tag{18}
\]
For every fixed constant \(B_0\), the range \(\ell_c\le L^{B_0}\) gives the asserted quarter-scale bound. Arbitrarily larger binary parameters retain the explicit bound (18), not an uncharged quarter bound in \(N\). The parameter can depend on the public input and earlier public results while keeping the acquired congruence and its charged bit cap. No factorization of \(N\), \(a\), a discriminant, or an integer norm is an input.

The successful factor condition is now exact and contains no hidden height parameter: the unit-sign image (17) must contain a mixed sign. The source acquires that entire image but supplies no theorem forcing it to be larger than the two global signs, either on each input or at a positive rate over the acquired parameters. In particular, irreducibility, full logarithmic rank, and the presence of many explicit units do not by themselves settle this last arithmetic condition.
