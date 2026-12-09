# Four short quaternionic columns sharing one completing block

9 December 2026. This acquires an exact joint law, both Gibbs conditionals, and a rank-neutral dyadic transport. It gives neither a mixing bound nor a useful discriminant-sign probability. No arithmetic experiment was used.

Let k>=64 be a multiple of four, put r=k-4, and let h=2^(2e), R=2^e satisfy R>=64k^3. Let N be odd and N>=4096k^6h. The dependencies are [the direct joint-shell source](uniform-joint-orthogonal-shells-with-a-primitive-short-core.md) (9369 bytes, SHA256 `b7f592476f095e3cc2f1e91a34a7deab03459d47414f7dfd05951c1459644ea2`), [sparse orthogonality shells](sparse-orthogonality-shells-with-four-free-coordinates.md) (9855 bytes, SHA256 `2d8c9e1960ac762419ee0a0a7af7f3476131f71c186b7b31dee37c8a87647e87`), and [the general four-free-square theorem](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md) (16782 bytes, SHA256 `5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa`). The latter explicitly supplies affine starting cosets and emptiness detection, as well as its certified basis-cell clause.

## A saturated quaternionic core

Identify consecutive four-coordinate blocks with integer quaternions. Let L(q) denote the integral matrix of left multiplication by q in the ordered basis 1,i,j,k; then L(q)^t L(q)=||q||^2 I_4. Given c in Z^r, stack its r/4 quaternion multiplication matrices into C, of size r by 4, and put

    D=1+||c||^2,        B=[I_4; C].

Thus B^tB=DI_4. Its four-column module is saturated, because its first four rows are I_4. The orthogonal kernel has the full integer basis

    A_c=[-C^t; I_r],       G_c=A_c^t A_c=I_r+CC^t.

The determinant lemma gives det G_c=D^4, so the kernel covolume is D^2. Each basis column has l1 norm at most 1+2||c||. Consequently its centered basis-cell radius is at most

    (r/2)(1+2||c||) <=2kR                    if D<=h.     (1)

Our finite joint law is uniform on the written tuples c,u in Z^r and x,y in Z^4 satisfying

    D+||y||^2=h,
    ||A_c u||^2+||x||^2=N.                              (2)

Write a=A_c u. In the core, x-block, y-block ambient space set

    alpha=(a,x,0),       V=[B; 0_(4 by 4); L(y)].          (3)

Then alpha is orthogonal to all four columns of V and V^tV=hI_4. A SINGLE quaternion y completes all four columns. This is uniformity on (2), not on every short four-frame. The fixed first quaternion block 1 is part of the source.

## Exact radial acquisition

Put mu=sqrt(r)/2, R_+=R+mu, and A_rad=1+mu. Draw Y in B_r(R_+) with density 1/(Z||Y||^4), where

    Z=[r/(r-4)] vol(B_r(R_+))/R_+^4.

No volume is evaluated: take Y=R_+ U^(1/(r-4))G/||G|| from a uniform U and independent standard-normal direction G. Round to c, reject unless D<=h, and accept with probability

    ||Y||^4/[A_rad^4 D^2].                              (4)

This is at most one because ||Y||<=||c||+mu<=A_rad sqrt(D). Every feasible cell lies wholly inside the proposal ball. Density and coin cancel, so this particular c has one-attempt probability 1/(A_rad^4 Z D^2), including c=0.

For m=h-D apply the direct Jacobi ticket, with L_h=ceil(log_2(h+1))+1. Its probability is r_4(m)/(8L_h h), including r_4(0)=1. Uniform four-square completion then gives each particular (c,y) probability

    1/[8L_h h A_rad^4 Z D^2].                           (5)

The direct radial source's parity-cell calculation gives at least vol(B_r(R_+))/8 even-sum prefixes within radius R sqrt(1-1/(2r)). Their residual m=h-1-||c||^2 is odd and at least h/(2r)-1>=h/(4r). Their total radial acceptance is at least 1/(16A_rad^4), since D^2<=R^4 and (r-4)/r>=1/2. Their Jacobi acceptance is at least 1/(4L_h r). Hence the short stage succeeds with probability at least 1/(64A_rad^4 L_h r). No primitivity rejection is needed.

Now run exactly ONE long-shell attempt on A_c Z^r with the four free x coordinates. Equation (1) and sqrt(N)>=64k^3R certify the cell radius at most sqrt(N)/(128r). There is one thick leaf. The residual polynomial has odd constant N, so its valuation parameter W equals N. Put T=sqrt(N), T_+=T(1+1/(128r)), C_N=vol(B_r(T_+)), and L_N=ceil(log_2(N+1))+1. The existing basis-cell formula assigns every (u,x) probability

    D^2/[24 L_N N C_N],                                 (6)

with acceptance at least 1/(96L_N r), uniformly in c. The rational physical projection is I_k-BB^t/D; the projected-Gaussian construction and rounding in A_c implement this directly.

Multiplying (5) and (6) gives every tuple in (2) the constant one-attempt probability

    1/[192 L_h L_N h N A_rad^4 Z C_N].                   (7)

Every failure restarts the entire construction; in particular the long attempt is not internally repeated. Whole-attempt acceptance is at least

    1/[6144 A_rad^4 L_h L_N r^2].                       (8)

Thus acquisition is exactly uniform with polynomial expected bit cost. Both four-square completions may be delayed until all decisions not requiring them have passed.

For finite random bits the changed radial density causes no new singular tail. Since r>5 its maximum coordinate marginal, at zero, is

    [(r-4)/(r-5)] Gamma(r/2)/[sqrt(pi)Gamma((r-1)/2)R_+]
       <=C sqrt(r)/R_+.

The union of rounding-boundary strips has probability O(r^(3/2)epsilon). Guarded logarithm/exponential evaluates U^(1/(r-4)); the extra coin uses a fresh uniform stream. The existing exact-bit proof therefore has the same exponentially decreasing undecided tail. Rational projection, inverse Gram matrices, and all scalar heights are polynomial in k,log N,log h. No shell count, volume oracle, or factorization is requested.

## Both conditionals and their actual stationary law

Given c,y, repeating the long attempt gives the uniform conditional (u,x) at polynomial expected cost, uniformly in that short state.

Conversely, retain the actual long vector a=(a_0,u) and x. Its relation to c is

    C(c)^t u=-a_0,                                      (9)

four INTEGRAL LINEAR equations in c. The current c is a witness when updating a state from (2). Smith form finds an integral affine parametrization c=c_0+T_0 z of every solution, or certifies none. Its heights are polynomial in the written a. The reverse energy is

    1+||c_0+T_0 z||^2+||y||^2=h.                        (10)

The four y coordinates are completely free. The supplied affine-coset shell theorem gives the exact uniform law on (10), including emptiness detection, in (k+1)^(O(k)) poly(log N,log h) expected bit work. No primitive filter is needed because the first quaternion block remains 1. The rank can drop, and the zero-dimensional case is already included in the theorem.

The coordinate u of an actual long vector is fixed independently of c: it is simply its last r core coordinates. Thus neither conditional silently changes the labels of the other state. Alternating these two exact conditionals preserves precisely the uniform law (2). Initialization is already paid above; a prescribed finite stationary run has the corresponding linear expected-work invoice. Every reachable reverse state is nonempty by its current witness. This proves neither mixing from an arbitrary long vector nor any favorable statistic of a trajectory.

## Saturation and the discriminant actually supplied

If alpha has coordinate content greater than one, that content is a proper factor of N. On the primitive branch the FIVE-column normal frame [alpha,V] is saturated. At primes dividing h, pairing with alpha kills its coefficient and the I_4 pivot kills the remaining four. At primes dividing N, pairing with V kills their coefficients, then primitivity kills alpha's coefficient. Outside Nh its Gram matrix is invertible. Hence the perpendicular lattice K has

    rank K=k+3,       det Gram(K)=N h^4,
    D(K) isomorphic to Z/N direct-sum (Z/h)^4.             (11)

The full discriminant is NOT cyclic. Its distinguished order-N part is cyclic, with pairing -1/N on its marked generator. Smith form chooses z with z.alpha=1 and z.V=0; H=Nz-alpha belongs to K and H/N generates that component. An actual automorphism still gives the usual verified square root of one modulo N. No mixed action is guaranteed.

## Dyadic removal of all four columns

We use an elementary denominator reduction. Write a dyadic rational unit vector w as b/2^s with b integral and b^2=4^s. If s>0, the number of odd entries of b is a multiple of four. Partition them into four-entry blocks. Choose signs D_0 on each block making the signed sum zero modulo four, and apply H_4 D_0/2, where

    H_4=[1 1 1 1; 1 1 -1 -1; 1 -1 1 -1; 1 -1 -1 1].

Every row sum is zero modulo four, so every transformed entry in the block is even. The unselected entries were even already. Divide the integer representative by two and lower its denominator exponent by one. After at most s stages the vector is an integer unit vector; a signed permutation sends it to a chosen axis. Other vectors being transported may remain dyadic. No integrality of those other vectors is assumed during this reduction.

Apply this to the four orthonormal columns V_j/2^e, sequentially, within the core-plus-y coordinates. The x-block stays untouched. Previous columns have become coordinate axes; all subsequent columns vanish there by orthogonality, so every subsequent operation fixes these axes. A common denominator exponent E grows to at most 2E while one column is reduced. After four columns it is at most 16e, with at most 15e stages of block operations. All written heights and work are polynomial.

The long vector now vanishes on those four axes. Its x-block is still x, and its remaining k-dimensional core gamma is dyadic with integer squared norm ||a||^2. Clear its power-of-two denominator, beta=2^s gamma. Then beta^2=4^s||a||^2. On ONLY these remaining k coordinates use the same reduction for s stages. Before each required stage the integer norm is divisible by four, so the parity argument applies even if ||a||^2 is even. The zero vector is immediate. This integralizes the long core while fixing all four frozen axes AND the x-block.

Deleting the four frozen axes gives

    alpha'=(a',x) in Z^(k+4),       ||alpha'||^2=N.        (12)

The effective long dimension equals the initial k+4. These are explicit dyadic orthogonal maps, and the law of (12) is their exact deterministic pushforward of (2). It is not asserted uniform on a sphere or stationary under another application of the construction. The physical x block remains unchanged.

The original K and the final alpha'-complement are related rationally, with lattice discrepancies supported only at two; their determinants differ by h^4. They are not asserted integrally isometric. At every odd prime of N, transport and rescaling of the short axes are integral and invertible and send alpha to alpha'. The inherited N-discriminant identification therefore has synchronized positive sign. Primitive alpha remains primitive: odd content is excluded by local invertibility, and even content by the odd norm.

## Cost and remaining readout

Let L=bitlength(N). Take k of order (L/log(L+2))^(1/4), rounded to a multiple of four at least 64, and e=8 ceil(L/k). All hypotheses hold for sufficiently large inputs. Independent acquisition and transport are polynomial-bit operations. The reverse Gibbs conditional and complete comparison in rank k+3 cost exp(O(L^(1/4)(log L)^(3/4))) times polynomial factors. The comparison invoice is [the sourced whole-isometry theorem, section 4](semiprime-recovery-2026-12-01/high-rank-short-pairs-and-cyclic-discriminant-readout.md) (8312 bytes, SHA256 `6287d9ac206d1918084a9efbde15fec0e048ccec1ec0ca5780fe728a14ca48a0`).

Four added coordinates have completed four columns; eliminating them is rank neutral. This removes the one-vector construction's net increase of three effective coordinates. It does not reduce N or rank, prove a mixed-sign event, or identify a useful stationary trajectory.

For s>4 columns completed in one four-dimensional block, the identity hI_s-B^tB=Y^tY forces rank(hI_s-B^tB)<=4 and an exact h-eigenspace of the core Gram of dimension at least s-4. This extra core constraint is not acquired by the present radial construction. This is a scoped limitation, not a general impossibility theorem. The all-input expected classical quarter-exponent factoring goal remains unproved.

## A one-shot source with no added completing block

There is also a direct construction of the y=0 family, without rejecting to that event from (2). Draw c uniformly on ||c||^2=h-1 in r=k-4 coordinates by [the uniform integer-sphere source](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md) (11158 bytes, SHA256 `9726a03973ed647340925a2f457cb2026370237c6392becfac12e5b8198df6ee`). Its four-square completion is internal to c. Now D=h is fixed, and B=[I_4;C] is a saturated hI_4 frame wholly within the original k-core. There is no ambient y-block.

Run exactly one long-shell attempt on ker B^t, with the free x block, restarting c on failure. The short sphere is uniform, and (6) now has the constant numerator h^2. Therefore this gives the exact uniform law on

    ||c||^2=h-1,       ||A_c u||^2+||x||^2=N

in polynomial expected bit work. The per-attempt success is at least 1/(96L_N r); no sphere cardinality is evaluated. On the primitive-alpha branch its five-column normal frame in Z^(k+4) has complement rank k-1 and determinant Nh^4, with the same distinguished cyclic N-part.

Apply the same dyadic alignment to B/2^e, now within the k-core, and integralize the remaining (k-4)-dimensional long core while preserving x. Deleting four axes produces an integer norm-N vector in dimension k: this one-shot source lowers the initial effective dimension by four. Its inherited odd-N action remains synchronized, and its output law is only the exact stated pushforward.

The reverse conditional is different from (10): it imposes the four affine equations (9) together with ||c||^2=h-1, with no additional free y block. The four coordinates used internally by the sphere sampler are generally coupled by (9). The cited four-free-square theorem therefore does not supply this reverse conditional. Reserving a quaternion block by fixing the corresponding four coordinates of u to zero would leave four c coordinates free, but would also give the initial long vector four known zero coordinates. The final dimension k would then equal its initial effective support dimension. Thus neither a repeated rank-decreasing Gibbs operation nor a new factor-success event follows from this one-shot variant.

The author and ROOT independently identified the shared quaternionic completion. Fixing the first quaternion block to 1 gives the saturation and radial covolume cancellation. ROOT and the independent structured-frame reviewer checked the affine reverse conditional, whole-read the base construction, and reviewed the complete subsequent additions including the one-shot appendix. All dependency byte/hash pins were verified. The author and that reviewer separately verified the dyadic alignment and the long-core integralization. Only the selected long vector is integralized; no simultaneous integrality of additional quaternionic companions is claimed.
