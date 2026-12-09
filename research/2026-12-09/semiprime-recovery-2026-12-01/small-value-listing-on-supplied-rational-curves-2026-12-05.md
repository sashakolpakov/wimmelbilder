# Listing simultaneous small values on a supplied rational curve

Let \(F_1,\ldots,F_k\) be integral homogeneous forms in \(k\) variables, of positive degrees \(d_i\), with no common nonzero zero over \(\overline{\mathbb Q}\). Let \(\Gamma=(\Gamma_1,\ldots,\Gamma_k)\) be a supplied nonconstant projective parametrization by integral binary forms of a common positive degree \(e\), with no common projective zero. For a rational parameter, use the primitive integer representative of its projective image, with a fixed sign convention. Given positive rational bounds \(A_i\), the task is to list all images whose representatives \(p\) satisfy \(|F_i(p)|\le A_i\) for every \(i\).

The theorem gives a complete list on \(\Gamma(\mathbb P^1(\mathbb Q))\). It needs no parameter height bound. Its count and running time depend on a computable binary resultant and a fixed integer that bounds the content removed from the parameter images. A shorter bound holds when a common residue zero lifts to a primitive parameter on this parametrization. By itself the [multivariate evaluation rank bound](multivariate-small-values-and-evaluation-rank-2026-12-05.md) does not supply either a parametrization or that lift.

## Choosing two coprime binary forms from several restrictions

We use the following elementary selection step twice. Given integral binary forms \(J_i\) of one positive degree \(L\) with no common projective zero, choose any nonzero member \(J\). Some members may be zero. One can form a coprime partner \(J'=\sum_i c_iJ_i\) with \(c_i\in\{0,\ldots,L\}\), by polynomially many rational gcd computations.

Indeed, start with \(J'=0\) and add one member at a time. At step \(i\), choose \(c_i\) to minimize the number of distinct projective common zeros of \(J\) and \(J'+c_iJ_i\). Inductively the common zeros before that step are exactly the zeros of \(J\) where all previously incorporated members vanish. Such a zero with \(J_i=0\) remains for every choice. For any other zero of \(J\), at most one coefficient choice makes \(J'+c_i J_i\) vanish there. Since \(J\) has at most \(L\) distinct projective zeros, one of the \(L+1\) choices adds none of the unwanted zeros. Minimizing the count therefore retains precisely the desired set. For the count, compute the degree of the squarefree part of the dehomogenized gcd and check separately for the common zero at infinity. This includes a zero candidate for \(J'\). At the end the common zero set is empty. The resulting coefficient bound is independent of the heights of the \(J_i\).

## The fixed content bound

Apply the selection step to \(\Gamma_i\) themselves. For the resulting coprime pair \(J,J'\), put \(\Delta=|\operatorname{Res}(J,J')|\ge1\). The homogeneous Sylvester adjugate identities express both \(\operatorname{Res}(J,J') S^{2e-1}\) and \(\operatorname{Res}(J,J') T^{2e-1}\) as integral polynomial combinations of \(J,J'\). These are the identities used in the [binary projective listing theorem](projective-resultant-count-and-complete-listing-2026-12-05.md#a-computable-height-limit-and-a-complete-listing).

For a primitive integer parameter pair \((s,t)\), let \(h=\gcd_i\Gamma_i(s,t)>0\). All the \(\Gamma_i(s,t)\) cannot vanish. The integer \(h\) divides the values of both \(J\) and \(J'\). The two identities then give \(h\mid \Delta s^{2e-1}\) and \(h\mid\Delta t^{2e-1}\). Since \(s,t\) are coprime, \(h\mid\Delta\). This covers parameters at infinity and does not require factoring \(\Delta\). The earlier [quadratic conic parametrization](positive-cone-character-source-2026-12-04/evidence/b76b0198646c-supplied-point-norm-conic-parametrization-and-box-count.md) gave a determinant content bound in its specific model. The present bound applies to the supplied homogeneous tuple of any degree.

## Binary values and exact listing

Set \(\lambda=\operatorname{lcm}(d_1,\ldots,d_k)\), \(D=e\lambda\), and form the binary polynomials and bounds
\[
        H_i=(F_i\circ\Gamma)^{\lambda/d_i},\qquad
        B_i=\Delta^{\lambda}A_i^{\lambda/d_i}.                       \tag{1}
\]
All nonzero \(H_i\) have degree \(D\). They have no common projective zero, because \(\Gamma\) is defined at every projective parameter and the original forms have no common zero there. If a primitive projective image satisfies the desired bounds, then homogeneity and \(h\mid\Delta\) give \(|H_i(s,t)|\le B_i\). For equal ambient degrees \(d_i=d\), (1) uses \(D=ed\), and the inflation is just \(\Delta^d\) in each value bound.

Use the binary selection step on the \(H_i\). Write the result as \(F=H_j\) and \(G=\sum_i c_iH_i\), with \(0\le c_i\le D\). Put
\[
        A_0=B_j,\qquad B_0=\sum_i c_iB_i,\qquad R=\operatorname{Res}(F,G),
        \qquad X=\left(\frac{A_0^D B_0^D}{|R|}\right)^{1/D^2}.       \tag{2}
\]
The positive bound \(B_0\) and the nonzero resultant follow from coprimality and the fact that both forms have positive degree. Every desired image has a primitive parameter in the binary list \(|F|\le A_0, |G|\le B_0\). The [global binary theorem](projective-resultant-count-and-complete-listing-2026-12-05.md) bounds the number of its projectively distinct parameters by
\[
         2D-1+256\exp(1)X
\]
and provides a complete listing in \((1+D+X)\) times a polynomial in the written input length of the two forms and bounds. For each parameter, compute \(\Gamma(s,t)\), divide by its actual content and normalize its sign, then test the original \(F_i\) bounds and deduplicate. This is complete for the rational parameter images even if several parameters give one image. The rational points of the image curve that have no rational parameter are outside this statement.

The composition, coefficient selection and normalization take polynomial bit work in the supplied dense input length and numerical expanded degree \(D\), in addition to the binary listing. For example the coefficient heights after taking powers are bounded using submultiplicativity of the coefficient \(\ell^1\)-norm, and the selected coefficients are at most \(D\). The bounds in (1) have written bit length polynomial in those quantities. When the least common multiple is large, its numerical size enters the work through \(D\). The cost depends on the enlarged binary list, even when few elements survive the final filters.

## A shared residue zero on the parameter line

Suppose a primitive parameter residue modulo \(q\ge2\) is supplied on which every \(H_i\) vanishes. Here primitive means that the two coordinates and \(q\) have no common divisor. Then \(F\) and \(G\) vanish there. Evaluating both adjugate identities for \(R\) gives \(R s^{2D-1}\equiv R t^{2D-1}\equiv0\pmod q\). At every prime dividing \(q\) one coordinate is a unit, so \(q\mid R\). In particular
\[
              \binom{2D}{D} A_0^D B_0^D<q                           \tag{3}
\]
implies that the enlarged binary list has at most \(2D-1\) parameters. There is then polynomial written listing work. The condition uses the inflated bounds of (1) and (2). A common primitive residue zero of the ambient forms alone does not give a common zero of the pullbacks. It must have a parameter on the supplied map with the stated raw vanishing property.

For example, let \(k\) be fixed, \(n=\log q\), \(D\le n^{1/2-\epsilon}\) for fixed \(\epsilon>0\), and \(\max_i\log_+ B_i=O(\sqrt{n\log n})\). Then \(\log_+ A_0+\log_+ B_0=O(\sqrt{n\log n})\), since \(c_i\le D\), and the logarithm of the left side of (3) is \(o(n)\). The finite list bound therefore applies for sufficiently large \(q\), provided the content cost and parameter residue hypothesis actually hold.

This supplies exact listing on a given rational parametrization. It leaves the acquisition of relevant curve components, their parameter residue lifts and the original same-draw matching and saved-root probability open. The all-input quarter-exponent goal remains unproved.
