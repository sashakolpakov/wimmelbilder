# Binary dyadic core grids with physical integer long shells

9 December 2026. This acquires a new exact joint law at a prescribed rational short height. The dyadic denominator is charged only through its written bit length; a separate explicit long-radius hypothesis pays the geometry. No transported state is presumed to have this law, and no factor-success or mixing probability is asserted. No arithmetic experiment was used.

Let r>=8 be a multiple of four. Identify Z^r with r/4 ordinary integer-coordinate quaternions. Supply a written power of two D=2^e, an integer T>=0, and odd N satisfying

    N >= 2^20 (r+1)^6 (D^2+T).                           (1)

Put h=1+T/D^2, which need not be an integer. For H(z,U)=sum_j conjugate(z_j)U_j, the target is the uniform law on

    Omega(D,T,N)={ (z,U,x): z,U in Z^r, x in Z^4,
       |z|^2=T, H(z,U)=0 modD coordinatewise,
       |U|^2+|H(z,U)/D|^2+|x|^2=N }.                    (2)

The core gamma=z/D is dyadic rational, while

    alpha=(-H(z,U)/D,U,x)

is an ordinary integer norm-N vector. We acquire ALL of (2) in expected

    (r+1)^(O(r+1)) poly(log(N+2),log(T+2),log(D+1))       (3)

bit work. There is no numerical D inventory. In particular the hypothesis(1), not a hidden loop through D residues, is the restriction on large denominators.

We use [the modulus-four joint shell and global mixture](small-modulus-four-square-completions-and-quaternionic-affine-shells.md), 16303 bytes, SHA256 `711d28d2a75d180b4d0751133785a734f21d950bbfca1db710b082576d12633c`; [the four-free-square basis-cell source](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md), 16782 bytes, SHA256 `5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa`; and [the Hurwitz-core predecessor](hurwitz-cores-with-physical-long-shells.md), 11441 bytes, SHA256 `2f1b5eb7ad275e8c2832c1ad8be4b75d6edb09d1c0368a2416b868b598230cd8`. The new step is a finite content-and-modulo-four classification of the physical prefix index, followed by a weighted global short mixture. Unlike the predecessor, the allowed grid includes arbitrary dyadic coordinates, not only Hurwitz blocks.

## 1. A bounded primitive image obstruction at two

Let w in Z^r have at least one odd coordinate, and let M_w be the 4-by-r integral matrix U to H(w,U). Choose a quaternion block q of w with an odd coordinate. Elementary parity gives

    v2(|q|^2) <=2:                                      (4)

one or three odd coordinates give valuation0, two give valuation1, and four give valuation2. The block of M_w is left multiplication by conjugate(q). Multiplication by q shows that its image over Z_2 contains |q|^2 Z_2^4, hence contains4 Z_2^4. Its determinant is |q|^4. Therefore the full image J_w=M_w Z_2^r satisfies

    4 Z_2^4 subset J_w subset Z_2^4,
    c_w=[Z_2^4:J_w] <=16.                              (5)

All Smith invariant valuations of this image are at most2. In particular c_w is determined exactly by M_w modulo4, hence by w modulo4. If a=w mod4, compute the finite image size of M_a over Z/4 by ordinary Smith form; then

    c_a=4^4/|im(M_a mod4)|=c_w.                         (6)

This uses a 4-by-r matrix of small integers, not a scan over domain residues. For every ell>=2,

    |im(M_w mod2^ell)|=2^(4ell)/c_a.                   (7)

At ell=1 the required image size is instead obtained directly from M_a modulo2. These conclusions remain true when q has nontrivial odd norm factors: only its two-adic image is being used.

## 2. Disjoint short charts with constant physical-prefix index

For each actual z define

    L_z={U in Z^r:H(z,U)=0 modD},
    j_z=[Z^r:L_z]=|im(M_z modD)|.                       (8)

Assume first T>0. Partition the short sphere into the following disjoint strata.

* For 0<=v<e with 4^v dividing T, write z=2^v w, where w has an odd coordinate and |w|^2=T/4^v. Subdivide by every a=w mod4 with at least one odd coordinate. There are fewer than4^r such charts at each v. Put ell=e-v. Equations(6)–(7), or the depth-one binary image calculation, give one exact value j(v,a) for the ENTIRE chart.
* The remaining stratum is z=Dw. It exists only if D^2 divides T, is the unrestricted integer sphere |w|^2=T/D^2, and has j_z=1. It includes all larger coordinate contents, without another valuation decomposition.

The number of charts is O((e+1)4^r). Since D is written in binary, e is part of its input length. No prime factorization occurs. Empty charts will be removed by the acquired shell terminal; no presumed local-to-global implication is used.

For a primitive modulo-four chart, write the first r-4 coordinates of w as4u+a_prefix. The last quaternion is a four-square completion in the written residue a_last modulo4 of

    F(u)=T/4^v-|4u+a_prefix|^2.                         (9)

This is precisely the numerical-modulus4 joint source. For the final unrestricted stratum use modulus1 and residual T/D^2-|u|^2. All charts are processed by its disjoint flatness tree, including exact finite components and empty fibers. Use one common Jacobi parameter L_s sufficient for all positive residuals, whose bit lengths are at most that of T. The charts are injective in z and collectively exhaustive.

## 3. The weighted short mixture

Recall the existing global mixture: a thick leaf has rational weight W Ehat, a ticket point has weight W_point, and a finite block of H actual points has weight H/(24L_s). With E/Ehat correction and one Jacobi completion attempt, each full short point has one-attempt probability1/(24L_s Z), where Z is the total weight. Every nonempty component has inverse-polynomial success in L_s,r and the numerical modulus, uniformly in the residual scale.

Here divide EVERY component's rational weight by the known j(v,a) of its chart, or by1 on the final stratum. Let Z be the new total weight. Within each selected component use exactly the original attempt, with one unconditional four-square draw and residue test; failures restart the whole chart mixture. The per-point identity becomes

    Pr(one short attempt outputs z)=1/(24L_s Z j_z).    (10)

For a finite block the adjusted weight H/(24L_s j_z) and uniform choice among its H points give the same identity. Thus no representation number or per-chart normalizer is requested. The conditional success probability within a component has not changed when its mixture weight is divided by j_z. The entire weighted short mixture consequently still has inverse-polynomial acceptance. Rational weights have polynomial written bit height: 1<=j_z<=D^4.

At T=0 the only short point is z=0 and j_z=1; use that point directly. All conclusions below hold without a short rejection stage. The T>0 short sphere is nonempty by four squares.

## 4. A uniformly certified physical long attempt

Let gamma=z/D and stack its left-multiplication blocks into C_gamma. As before,

    A_gamma=[-C_gamma^t;I_r],
    G_gamma=I_r+C_gamma C_gamma^t,
    det G_gamma=(1+|gamma|^2)^4=h^4.                    (11)

The lattice L_z in(8) is acquired by Smith/Hermite normal form applied to M_z U=Dq. It contains D Z^r. A column Hermite basis E_z therefore has each diagonal dividing D and every reduced off-diagonal entry smaller than its corresponding diagonal. Each entry is at most D in absolute value, so each column has Euclidean length at most D sqrt(r). This assertion uses the full kernel lattice, not only its evident sublattice D Z^r.

The matrix A_gamma E_z is integral by definition of L_z. Since the largest eigenvalue of G_gamma is h, its centered basis-cell radius obeys

    mu_z <= (r^(3/2)/2) D sqrt(h)
         = (r^(3/2)/2) sqrt(D^2+T),
    covol(A_gamma L_z)=j_z h^2.                         (12)

Equation(1) gives mu_z<=sqrt(N)/(128r), uniformly in z. The four-free-square certified cell clause therefore supplies one thick long attempt with odd residual constant N and four free physical x coordinates. Let

    C_N=vol B_r(sqrt(N)(1+1/(128r))),
    L_N=ceil(log_2(N+1))+1.

Each particular acceptable (U,x) has one-attempt probability

    j_z h^2/(24 L_N N C_N),                             (13)

and the long success probability is at least1/(96L_N r), uniformly over all the short charts. Exact projection, rounding, volume coins and finite-bit guards are those of the cited source. All basis and rational Gram heights are polynomial in the written data.

Run ONE attempt(13) following each successful short attempt(10), restarting the ENTIRE construction on long failure. Their product is

    h^2/(576 L_s L_N N C_N Z),                          (14)

independent of every physical output tuple. This proves exact uniformity on(2). Both conditional acceptance lower bounds are uniform, so their product pays the full retries; the potentially enormous variation of j_z costs no rejection factor. The chart inventory and existing flatness work give(3). For T=0 use the ordinary long shell directly.

For any supplied z, the normalized physical long conditional is also acquired by repeating its long attempt. The reverse conditional at a fixed physical long vector is still a constrained quaternionic sphere in z. Its costs are not inferred from the forward mixture.

## 5. Transport and law boundaries

If additionally h=4^a for a supplied nonnegative integer a, the dyadic quaternion compiler used in the Hurwitz-core predecessor applies to beta=(1,z/D)/2^a. It aligns the known short quaternion line, then integralizes the remaining selected long core while fixing x. Exactly as there, deleting four zero coordinates produces a physical norm-N vector in four fewer coordinates, with an exactly specified pushforward law and synchronized inherited odd-N identification.

For a general rational h, this particular alignment argument is not claimed: normalizing by a four-square quaternion of norm h can introduce odd denominator support whose further high-rank integralization has its own invoice. The joint source(2) itself needs no such normalization or alignment.

In particular the construction accepts a prescribed dyadic rational short height whenever D^2(h-1) is a nonnegative integer and(1) holds. It does not assert that a transported retained core satisfies that radius inequality, that its full denominator is dyadic, or that a previously acquired state has the new uniform joint law. It neither estimates the real short-shell mass in a fixed long kernel nor supplies a favorable discriminant comparison. These remain separate requirements for the all-input classical quarter-exponent factoring target.

The author, ROOT, and independent dyadic-affine reviewer each whole-read the complete 10584-byte predecessor, SHA256 `beb806b0927b59a496f7011c246a291fec37893af360df591ed22d912b806887`. All three passed the primitive image bound, disjoint content charts, reciprocal-index component weights, exact long-cell invoice, and one-attempt cancellation with the stated rational-height restrictions. Publication changes only draft status and this receipt.
