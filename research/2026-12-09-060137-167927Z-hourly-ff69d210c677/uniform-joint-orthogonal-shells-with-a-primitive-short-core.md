# A direct uniform sampler for two orthogonal shells with a primitive short core

This is a direct joint sampler, not a transition retaining a supplied long vector. It supplies no factor visibility or mixing conclusion. Let k>=8, let h be a positive integer, and let N be an odd positive integer, with

    sqrt(h) >= 64 k^3,       N >= 4096 k^6 h.

Write alpha=(a,x,0) and v=(b,0,y) in a shared k-coordinate core and two disjoint four-coordinate blocks. There is an exact uniform sampler on the finite set

    J={ (a,x,b,y): a,b in Z^k, x,y in Z^4,
          a dot b=0, ||a||^2+||x||^2=N,
          ||b||^2+||y||^2=h, gcd(b_1,...,b_k)=1 }

with expected bit cost polynomial in k, log N and log h. Neither N nor h is factored. All signs and coordinate positions are retained. The primitive-core restriction is part of the assertion.

The inputs are the direct thick-leaf sampler in [sparse orthogonality shells](sparse-orthogonality-shells-with-four-free-coordinates.md) (9855 bytes, SHA256 2d8c9e1960ac762419ee0a0a7af7f3476131f71c186b7b31dee37c8a87647e87), and the four-square and lattice-ball mechanisms in [uniform sphere sampling in variable dimension](semiprime-recovery-2026-12-01/uniform-integer-sphere-sampling-in-variable-dimension.md) (11158 bytes, SHA256 9726a03973ed647340925a2f457cb2026370237c6392becfac12e5b8198df6ee). No arithmetic experiment was used.

## The radial proposal

Put R=sqrt(h), mu=sqrt(k)/2, R_+=R+mu and A=1+mu. Draw a continuous point Y on the k-ball B_k(R_+) with density

    1/(Z ||Y||),       Z=integral_(B_k(R_+)) ||Y||^(-1) dY
                       = [k/(k-1)] vol(B_k(R_+))/R_+.

No value of Z or a volume is computed. To draw Y, take a uniform direction from k independent standard normals and an independent uniform U in (0,1), and set

    Y=R_+ U^(1/(k-1)) G/||G||.

Round each coordinate of Y to the nearest integer, obtaining b. Reject unless b is nonzero, primitive, and ||b||<=R. Otherwise accept this stage with probability

    ||Y||/(A ||b||).

It is a valid probability: on the rounding cell of b, ||Y||<=||b||+mu and ||b||>=1. The entire unit cell of every feasible b lies in B_k(R_+). Density and acceptance therefore cancel inside that cell, giving the exact one-attempt probability

    Pr(the radial stage emits b)=1/(A Z ||b||).                 (1)

This is an unnormalized attempt. Rejections restart the whole joint construction; there is no hidden conditioning by a representation count.

## Enough primitive parity-good points

Choose the parity class sum b_i opposite to h and put R_0=R sqrt(1-1/(2k)). The parity lattice has covolume two and covering radius at most sqrt(k). Its cells prove that the number of points of this class inside B_k(R_0) is at least vol(B_k(R_0-sqrt(k)))/2. The same explicit comparison as in the variable-dimension sphere source gives

    #parity-good inner points >= (13/64) vol(B_k(R_+)).         (2)

Indeed R>16 k sqrt(k), and (R_0-sqrt(k))/(R+mu)>=1-19/(32k); Bernoulli's inequality gives (2). Each point in (2) has odd residual h-||b||^2 >= h/(2k).

Here is a dimension-uniform primitive correction. Write V=vol(B_k(R)). For any integer d>=2, rounding cubes bound the number of points in d Z^k intersected with B_k(R) by vol(B_k(R/d+mu)). For 2<=d<=R/(k mu), this is at most e V/d^k. Summing these terms gives at most

    e V sum_(d>=2) d^(-k)
       <= 3 V 2^(-k)(1+2/(k-1)).

For larger d, a nonzero multiple is d z with 0<||z||<k mu. There are at most (2k mu+1)^k <= (2k^(3/2))^k possible z, and at most R choices of d for each. Since V>=(2R/sqrt(k))^k, this contribution divided by V is at most

    R (k^2/R)^k <= 64^(1-k) k^(3-k) < 1/512.

For k>=8 the sum of the last two upper bounds is less than 1/32. Zero is included in the small-d bound (already at d=2); it is excluded from the large-d enumeration. Thus the union of zero and the nonprimitive points in B_k(R) has size at most V/32. Subtracting from (2), at least

    (1/8) vol(B_k(R_+))                                      (3)

primitive, parity-good inner points remain. This deliberately uses loose constants.

For each point in (3), (1) is at least 1/(A Z R). Their total radial-stage probability is at least

    vol(B_k(R_+))/(8 A Z R) >= 1/(16 A).                       (4)

All counting bounds are proofs of acceptance; no points, d-values, or residue classes are enumerated.

## The two one-attempt shell tickets

Let L_h=ceil(log_2(h+1))+1. After the radial stage, put m=h-||b||^2. Apply the standard Jacobi ticket, whose probability is r_4(m)/(8 L_h h): choose j uniformly in {0,...,L_h-1}, D uniformly in [2^j,2^(j+1)); require D|m and 4 not dividing m/D, then accept with probability (m/h)2^j/D. For m=0 use probability 1/(8 L_h h). For positive accepted m, draw y uniformly from its full four-square shell. Thus every full short vector (b,y), with b primitive, has one-attempt probability

    1/(8 L_h h A Z ||b||).                                   (5)

On the points in (3), m is odd and at least h/(2k), so the ticket probability is at least 1/(2 L_h k). Equations (3)--(4) give probability at least 1/(32 A L_h k) of reaching a short vector.

Now, for that b, run exactly ONE direct large-shell attempt from the sparse-orthogonality source, including its ticket and eventual uniform four-square completion. Do not internally repeat until a long vector is accepted. The primitive b has norm at most sqrt(h), so the supplied hypothesis N>=4096k^6h certifies its small kernel cell. Since N is odd, the minimum 2-adic valuation of the residual polynomial's coefficients is zero, and its W is exactly N. The kernel covolume is ||b||. Put r=k-1 and

    C_N=vol(B_r(sqrt(N)(1+1/(128r)))),
    L_N=ceil(log_2(N+1))+1.

The sparse theorem's one-attempt probability of each particular full long vector (a,x) perpendicular to b is exactly

    ||b||/(24 L_N N C_N).                                    (6)

Its success probability is at least 1/(96 L_N(k-1)), uniformly in b. Multiplying (5) and (6) shows that every point of J has exactly the same probability in one whole attempt:

    1/(192 L_h L_N h N A Z C_N).                             (7)

A failure at any stage starts a fresh radial proposal. The probability of success is at least

    1/(3072 A L_h L_N k(k-1)).                               (8)

Uniformity and polynomial expected attempt count follow. Both four-square completions can be delayed until all earlier decisions that do not need them have passed. At either position their expected cost is polynomial in log h or log N, uniformly over the residual. No volume, joint normalizer, or small-shell orthogonality count occurs in the algorithm.

## Finite random bits

The radial modification preserves the finite-bit implementation of the sphere source. Use paired Box--Muller streams, retaining one complete Gaussian pair in G. At stage t, guard the logarithmic streams and U away from 0 and 1 by 2^(-t). The failure probability is O(k 2^(-t)); outside the guard, all scalar derivatives in the formula for Y have size 2^(O(t)) times a polynomial-height factor, and interval enclosures of width 2^(-t) cost poly(k,log h,t) bits and work. The root U^(1/(k-1)) is computed as exp(log U/(k-1)).

A coordinate marginal of this radial density has its maximum at zero. By slicing and polar integration its value there is

    [(k-1)/(k-2)] [Gamma(k/2)/(sqrt(pi) Gamma((k-1)/2))]/R_+
       <= C sqrt(k)/R_+.

Hence the probability of distance at most epsilon from any coordinate rounding boundary is O(k^(3/2) epsilon), because only O(R_+) boundaries occur in each coordinate. This gives an exponentially decaying undecided-stage tail exactly as for the uniform-ball source. The extra acceptance coin is evaluated against an independent uniform stream: once its probability has enclosure width epsilon, the chance that this comparison is still ambiguous is at most epsilon. A polynomial fixed-height guard and O(t) further bits therefore certify rounding and the radial coin in polynomial expected bit work. Boundary ties and infinite refinements form null events. The subsequent integer tests and rational tickets are exact; the large-shell random-bit implementation is supplied by its source.

## What the joint law does and does not give

The marginal of the short vector is proportional to the number of compatible long vectors, and the marginal of the long vector is proportional to the number of compatible primitive short cores with their four-square completions. Those counts need not be acquired. The conditional long-vector law given the short vector is uniform. The direct algorithm gives independent exact samples from the written joint law and therefore a stationary full-refresh transition for it.

It does not sample v conditional on an arbitrary already supplied alpha, does not preserve the uniform long-sphere marginal, and does not make the deterministic-LLL-then-redraw procedure stationary. It supplies no lower bound on mixed discriminant labels or on a factor-revealing event. Such a readout or an additional useful conditional remains necessary for the requested all-input L_N[1/4,O(1)] factorization target.

The joint-shell author supplied the radial proposal and covolume cancellation. ROOT and the independent coupled-frame reviewer whole-read the proof, including the primitive census, both one-attempt scales, and the exact random-bit implementation.
