# Positive-semidefinite two-row Hurwitz conditionals

9 December 2026. Publication manuscript. The positive-determinant two-row frame supplier extends to every positive-semidefinite integral binary Hurwitz Gram matrix by the following exact rank-one terminal. It uses no determinant factorization and has expected polynomial bit cost. This prices a degenerate block conditional when BOTH columns may change; it does not infer mixing or a useful factor statistic. No arithmetic experiment was used.

The positive-determinant case is supplied by [Dyadic lattice trees and full binary Hurwitz frames](dyadic-lattice-trees-and-full-binary-hurwitz-frames.md),13659 bytes,SHA256 `0d8bb3f56328baf3fa69993db979721298f3b1e6f76a5a45c9a1fdf9af1dc798`. The only sphere input below is [Exact uniform integer-sphere sampling in variable dimension](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md),11158 bytes,SHA256 `9726a03973ed647340925a2f457cb2026370237c6392becfac12e5b8198df6ee`, specialized to dimension eight. Hurwitz conventions and ideal arithmetic are those of [the frozen two-row source](two-row-hurwitz-gram-completions.md).

## 1. The full Hurwitz eight-sphere

For every binary n>=0 there is an exact uniform sampler for

    {(x_1,x_2) in O^2: |x_1|^2+|x_2|^2=n}.             (1)

At n=0 return zero. Otherwise draw a uniform integral eight-square representation from the cited source, view it as two Lipschitz quaternions, and multiply each quaternion on the left by an independent uniform one of the24 Hurwitz units.

For any target pair let k be the number of its quaternion coordinates with odd norm. An even-norm Hurwitz quaternion is integral, since four strictly half-integral coordinates have odd norm. All24 inverse unit phases of an even-norm quaternion are integral. Exactly8 of the24 inverse phases of an odd-norm quaternion are integral, by the odd-shell phase lemma in the [four-square source](semiprime-recovery-2026-12-01/primitive-seeds-and-uniform-four-square-conditionals.md),Section4. This includes the zero coordinate in the even case. Therefore a target pair has exactly

    F=8^k 24^(2-k)                                    (2)

preimages among integral source points and phase pairs. Accept it with the exact rational probability64/F, which lies between1/9 and1. Every retained target has the same probability. Repeating gives the full uniform law(1), with at most nine expected attempts. This proof does not assume that the uncorrected phase pushforward is uniform when n is even.

## 2. Rank-one Gram data as a principal left ideal

Let

    G=[[A,q],[conjugate(q),B]], A,B>=0,
    AB=|q|^2, and first assume A>0.                    (3)

Write r=q/A. For any frame C=(u,v) with Gram G,

    |v-u r|^2=B-|q|^2/A=0.

Thus v=u r. Its rows are integral exactly when each quaternion u_i belongs to the LEFT ideal

    I={x in O: x r in O}
      ={x in O: x q in A O}.                          (4)

An integer congruence kernel computes I in a Hurwitz basis; it contains A O and has rank four. The Euclidean principal-left-ideal algorithm gives a generator d with I=O d, without factoring A. Put D=|d|^2. Equivalently [O:I]=D^2, which is verified by HNF. Every frame is now uniquely of the form

    row_i(C)=(x_i d,x_i d r), x_i in O,
    |x_1|^2+|x_2|^2=A/D.                              (5)

The second coefficient d r is integral by(4). Conversely every pair in(5) has Gram G: the first norm is A, cross product is A r=q, and second norm is A|r|^2=B. The chosen generator d is kept fixed, so there is no unit-fiber ambiguity in this bijection.

The quotient A/D is always a nonnegative integer for integral data(3). Here is a local proof used only for correctness, not as an instruction to factor. At an odd p, put a=v_p(A), b=v_p(B), and let alpha<=beta be the two Smith valuations of q in the split matrix algebra. They are nonnegative and alpha+beta=a+b. The congruence xq in p^a M_2 forces the two column divisibilities, hence

    v_p(D)=max(a-alpha,0)+max(a-beta,0)<=a.             (6)

At2 the division valuation satisfies v_Pi(q)=a+b, while A has Pi-valuation2a. Thus

    v_2(D)=max(a-b,0)<=a.                              (7)

These formulas also follow directly from local principal ideals. If q=0, then B=0 and I=O,D=1, so no valuation of zero is needed. Equations(6)--(7) prove D|A. The algorithm computes D from the written ideal and performs the exact integer division; it never uses the local factors.

Acquire(1) with n=A/D and apply(5). The map is a bijection, so the resulting frame is exactly uniform over ALL rank-one frames with Gram G. All ideal and matrix operations have fixed dimension and polynomial bit height. Output coordinates and the fixed factors d,d r have polynomial bit length; the ideal generator may be obtained by the usual norm-Euclidean reductions. The sphere call has norm at most A. Thus the complete expected bit work is polynomial in the input length.

If A=0, positive semidefiniteness forces q=0. The first column is zero and the second is a uniform Hurwitz eight-sphere of norm B. If also B=0, the unique frame is zero. This completes every rank-deficient case, with no hidden no-solution branch.

## 3. The actual block conditional

In the uniform finite global Hurwitz frame law with fixed two-column Gram, condition on every row outside a named pair. The residual binary Gram is positive semidefinite. If it is positive definite, use the separate full-frame completion source; if its determinant is zero, use Section2. The resulting normalized law is exactly the full conditional of that two-row block, including all degenerate fibers. The operation may change both columns and has a uniform polynomial expected bit invoice in the written residual data.

This statement gives a genuine heat-bath kernel. It does not give a mixing time, a stationary initialization for a different law, preservation of a physical Lipschitz restriction, or a useful arithmetic comparison. The positive-definite raw ticket and this normalized boundary terminal are distinct contracts; no new common raw boundary count is asserted.

Review receipt: author, ROOT and independent primary-supplier whole reads passed the complete6175-byte draft, SHA256c19c9831f3150a560c268e45bf83ccd770479bfd49b52a5866ddb41824df89dd. The exact positive-definite dependency insertion was independently diff-checked to6318 bytes,SHA256b1b955530498be3519509f772c8f60209f3e1a87c8a9d296b6a6ababd7f5f779. The author read the entire11158-byte sphere dependency. Publication changes only the opening status and this receipt. The complete final bytes were read back and links checked. This separate boundary corollary does not change the frozen positive-determinant manuscript.
