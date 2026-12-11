# Comparing two public compressions of one native determinant

This LOCAL note records an actual comparison operation for the [partial-glue and factored-line compiler](/tmp/partial-hermitian-gluing-and-factored-short-line-support-discussion.md), 19749 bytes, SHA256 `4cf88b6a2084968dfaca45f02ac76eb39b032052313181fdee7b93d3fdbc9f7f`. Two runs start from the SAME written projective native O-module. Their metrics, public random choices and acquired bases may differ. The original determinant class is not principalized. The resulting relative determinant comparison is already acquired; extra successful class comparisons can provide genuine factor-bank relations, and a precise parity test identifies when the saved records provide a public half of an original source word. No acceptance probability is asserted.

## 1. Literal comparison through the saved wedge maps

Let D be the original determinant ideal in a fixed K-basis, where O=Z[theta], theta^2=-n, n=2M, M=N or 17N, and N is preprocessed prime to 34. For run j let R_j be the final residual determinant ideal. The compiler's saturated line, finite glue and N-repair records supply an exact equality of invertible fractional ideals

    R_j = (alpha_j) D F_j.                            (1)

Here alpha_j is the saved nonzero K-scalar from the wedge maps, and F_j is a product of actually acquired factored-support ideals and the explicit helper ideals. Initial principal theta-shifts are absorbed in alpha_j. Every N-repair is included with its correct R_N^(-1) exponent; R_N=(N,theta) is converted to the known helper representative using R_N R_(n/N)=(theta). All orientation and basis changes retain their scalar. This equality is available before any comparison of the two outputs.

Thus two runs give, literally,

    R_1 F_2 (R_2 F_1)^(-1) = (alpha_1/alpha_2).       (2)

No factorization of Norm(D), Norm(R_1) or Norm(R_2) is needed. Products, quotients, HNF comparisons and the displayed scalar acquire the actual isomorphism. This is stronger than knowing merely that two classes differ by some small-support class, but its original-D incidence is zero.

If a written R_j or an intervening rank-one module fails the native multiplier/invertibility check, return its certified proper conductor factor instead. On the remaining branch all comparisons take place in the original O. The work is polynomial in the full written records; a compact power-product certificate is retained rather than promising small expanded coordinates for arbitrarily large binary exponents.

## 2. Additional collisions that can actually be tested

Proper binary-form reduction in the fixed imaginary quadratic order tests equality of any two supplied invertible ideal classes in polynomial written work. On equality it also acquires the principal generator of their ratio by the tracked change of basis. Thus the following are genuine tests, not equality or principalization oracles on an unspecified class:

* If R_1=(beta)R_2, combine this witness with (2) to obtain a principal relation on F_1/F_2.
* If R_1 R_2=(beta), obtain D^2 F_1 F_2=(beta/(alpha_1 alpha_2)).
* If R_j=(beta), obtain D F_j=(beta/alpha_j).
* More generally compare R_j with any written word in the original classes and the acquired bank, and record the principal identity when the test succeeds.

The first case may add a genuine relation to a factor-bank presentation even though D cancels. The second can contribute certified finite torsion; it is not automatically useless. The existing [finite-image and 2-torsion receiver](/tmp/gcd-free-native-ideal-banks-and-their-certified-vertex-relations-discussion.md) can inspect the acquired presentation. Neither case alone is an odd-incidence private-half certificate. The third case expresses D in the acquired factor bank, but taking a half of that bank word remains a separate condition. These distinctions concern the records actually obtained, not their frequency under independent compression choices.

A supplied finite batch is processed by reducing the residuals, their inverses and any requested comparison words to canonical proper reduced forms. Equality groups and principal members are therefore acquired with polynomial additional work in the written batch; all returned witnesses are verified as literal ideal identities. A target-sized batch stays within that budget. There is no assumption that two independent runs have colliding residual classes.

## 3. A sufficient incidence test with an explicit half

Refine the acquired factored-support bank to common compatible ideals B_1,...,B_s and write F_j=product_l B_l^(e_lj), retaining principal corrections from any representative changes. Suppose an additional certified principal record has the form

    product_j R_j^(u_j) product_l B_l^(v_l) = (beta).

Substitution of (1) gives the acquired record

    D^E product_l B_l^(f_l) = (gamma),
    E=sum_j u_j,   f_l=v_l+sum_j e_lj u_j,
    gamma=beta/product_j alpha_j^(u_j).              (3)

If E is odd and every f_l is even, the public class represented by

    H = D^(-(E-1)/2) product_l B_l^(-f_l/2)          (4)

satisfies [H]^2=[D]. The literal verification is H^2=(gamma^(-1))D, so its principal cochain is already supplied. Known principal bank relations may be combined with (3) before testing parity. Given any finite list of certified rows, finding a combination with E odd and all bank exponents even is finite-dimensional linear algebra over F_2; use the resulting zero/one row coefficients in the integer records and verify (3) exactly. No relation-lattice saturation or unknown class order is used.

For independent canonical private-half inputs C_i, let D=product_i C_i^(d_i). If some d_i is odd, (4) gives the half of a nonempty odd-incidence source word. Reduce d_i modulo two and remove its known even powers explicitly. The existing [certified odd-incidence receiver](/tmp/factoring-from-a-few-certified-odd-power-captures-discussion.md) then compares the public modular square root with the independent private-root product. All compressor choices and row selection must use only the public transcript. Repeated powers of a single hidden row are counted by their combined parity, not as fresh independent roots. A word with all d_i even supplies no such independence.

The same calculation works with a full incidence vector in place of E when a comparison uses a written original source word. For example, a tested equality between a residual determinant and one of the original classes can leave a nonempty subset of distinct source rows after substitution. Its correction exponents must still pass the even-bank test, or have an independently acquired public square root. This is a concrete sufficient receiver for actual comparisons, not a guarantee that it accepts.

All identities (2) generated solely by comparing the two saved compression maps have E=0 and zero residual bank exponent after substitution. Simple equality collisions of residuals have E=0; inverse collisions have E=2. Combinations of only these two collision types therefore do not meet the odd-E condition. Their possible bank and finite-torsion contributions remain available as described above.

## 4. What resets and inverse-pair padding preserve

A new diagonal selfdual metric on a written invertible pseudo-basis changes no underlying module or determinant. It contributes the identity determinant record. In particular, an explicitly acquired Steinitz splitting O^(k-1) direct-sum J permits a diagonal metric with known norm-one vectors in the principal summands. Every subsequent integral partial glue still contains these vectors with norm one. On the invertible branch their saturated ideals have norm dividing one, hence are principal; a failed multiplier test retains its factor exit. Thus this reset can expose cheap principal short lines while leaving the original determinant in J; there is no automatic new original-class relation.

Adjoining a written inverse pair P direct-sum P^(-1) changes the module determinant only by its known principal identification P P^(-1)=O. With the canonical diagonal selfdual metrics this is another actual paid input. It may change the geometry and the observed comparisons, but (1) still has the same exponent one on D. If P comes from a new public source row, its two occurrences cancel in the incidence ledger. No additional independent hidden root is created by writing the inverse of that same row.

Known-prime lattice modifications or scalar resets must instead include their actual determinant correction in F_j and their principal scalar in alpha_j; they are not omitted merely because their support is factored. This retains the exact comparison (2). A joint mark, a successful additional class equality, or some other acquired principal record may change the ledger and can be tested by (3)-(4). The present calculation does not establish an all-input rate for any such event.

The paid output is the relative ideal isomorphism, all successful tested collision witnesses, and an exact parity receiver on their recorded incidences. It neither forgets the residual determinant nor equates zero original incidence with absence of useful factor-bank relations. No experiments, executable mathematical tests, archive changes or Git operations were used.

## 5. Acquired phase-rotation loops and their scalar record

There is an exact check for the [known-support phase rotations](/tmp/known-support-phase-reflections-of-a-partially-glued-hermitian-lattice-discussion.md). Work in one fixed positive Hermitian K-space, allowing conformal scalar resets of its metric. A supplied short vector v of norm t and acquired principal carrier kappa define

    lambda=kappa/bar(kappa),
    U_(v,kappa)(x)=x+(lambda-1)v h(v,x)/t.

Write s_a for the real orthogonal reflection in a nonzero vector a. On the real plane Kv, in the coordinate with v corresponding to 1, its formula is z mapped to -(a/bar(a))bar(z). Both reflections below fix the perpendicular complement. Consequently

    U_(v,kappa)=s_(kappa v) s_v,
    spinor_norm(U_(v,kappa))=t^2 Nm(kappa)
                             mod Q*^2.               (5)

Thus its real spinor norm is the known Norm(kappa) squareclass, independent of the saturated line ideal. This is an equality of actually acquired operators, not an assumption about arbitrary unitary transports.

For a written word of these rotations retain each principal determinant scalar lambda_i and the public field element kappa_total=product_i kappa_i. If the word has K-determinant one, which is checked directly and holds in particular for an identity loop, then

    kappa_total/bar(kappa_total)=1,
    kappa_total=r in Q*,
    product_i Nm(kappa_i)=r^2.                        (6)

The rational square root r is already written and verified. The actual principal ideal record is product_i (kappa_i)=(r), while the determinant cochain is product_i lambda_i=r/bar(r)=1. These records contain no original D column. This identifies the cochain explicitly; zero original incidence is not inferred merely from the numerical spinor norm. The principal carrier records already license these same ideal identities.

Conformal metric scaling changes neither the projector nor the real reflection. In a fixed initial metric, any apparent extra norm factors from a scalar reset occur twice and are rational squares. In contrast, a diagonal metric replacement need not preserve the real quadratic space, and a maximalization inclusion is not an isometry. Neither is silently inserted as an orthogonal comparison in (5)-(6). Arbitrary non-K-linear transports and additional independently acquired class records are outside this phase-loop calculation. The reflection formula and scalar cochain were checked independently with the quadratic reviewer.
