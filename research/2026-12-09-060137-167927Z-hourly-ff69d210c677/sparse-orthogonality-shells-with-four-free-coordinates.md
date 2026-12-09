# Sparse orthogonality constraints with four free completing coordinates

This gives an exact shell sampler under a supplied sparse orthogonality constraint. It does not prove a factorization or mixing theorem. It is an application of the certified basis-cell clause in [flatness and uniform shells with four free squares](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md) (16782 bytes, SHA256 5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa). No arithmetic experiment was used.

Let k>=2, let v be a supplied primitive vector in Z^k of squared norm h>=1, and let N be a positive binary integer satisfying

    N >= 4096 k^6 h.

There is an exactly uniform sampler on

    {(z,x) in Z^k x Z^4 : v dot z=0, ||z||^2+||x||^2=N}

in expected bit work polynomial in k, log N and the input heights. The numerical value h does not enter the cost. The assertion concerns the full written integer points, with their signs and coordinate positions.

## An explicit small cell

Choose i with v_i nonzero and put a=|v_i|. Projection of the kernel onto the other k-1 coordinates is the full sublattice

    Lambda_0={y in Z^(k-1): sum_(j!=i) v_j y_j=0 mod a}.

The residue map is surjective because v is primitive. Thus Lambda_0 has index a. Hermite form gives a basis with every entry of absolute value at most a: positive diagonal entries multiply to a, and the reduced off-diagonal entries are bounded by their corresponding diagonal. Lift each column y uniquely by z_i=-(sum v_j y_j)/v_i. Since a<=sqrt h, the other coordinates have magnitude at most sqrt h; the lifted coordinate has magnitude at most (k-1)sqrt h. Each resulting kernel basis vector therefore has length at most k sqrt h. Its centered basis parallelepiped has radius at most

    mu_cell <= (1/2)(k-1)k sqrt h <= k^2 sqrt h/2.

Call the lifted physical kernel lattice Lambda. Its Euclidean covolume det(Lambda) is sqrt h; the projected lattice Lambda_0 instead has covolume a. All operations are integral kernels, Hermite forms and exact divisions at polynomial bit cost. Put r=k-1 and R=sqrt N. The displayed hypothesis implies mu_cell <= R/(128r). Squared rational bounds suffice for this certificate; no covering radius or shortest-vector computation is needed.

## Direct thick-leaf sampling, with no rank-exponential wrapper

Let A be the k-by-r kernel basis just constructed. Write m(u)=N-||Au||^2 in the integral Mahler basis 1,u_i,binom(u_i,2),u_i u_j. Let a_2 be the minimum 2-adic valuation of its nonzero coefficients and W=N/2^a_2. The quadratic is nonconstant, so a_2 is finite. On writing u_i=epsilon_i+2 eta_i modulo four, m(u)/2^a_2 modulo two is a nonzero multilinear Boolean polynomial of degree at most two in the epsilon and eta bits. At least one quarter of the 4^r residue classes therefore has exact residual valuation a_2. This is a counting proof; the classes are not enumerated.

Put R_+=R(1+1/(128r)) and R_0=R sqrt(1-1/(2r)). Every coset of 4 Lambda has centered cells of radius at most 4 mu_cell. Counting its cells that meet the radius-(R_0-4 mu_cell) ball proves that the number of good inner lattice points is at least

    vol(B_r(R_0-4 mu_cell))/(4 det(Lambda)) >= E/16,
    E=vol(B_r(R_+))/det(Lambda).

Indeed (R_0-4 mu_cell)/R_+ >= 1-69/(128r), and Bernoulli's inequality gives the displayed lower bound. These points have m>=N/(2r)>0 and v_2(m)=a_2. In particular an integer residual at least 2^a_2 exists, so W>=1. This excludes a hidden small-W branch. Neither E nor a volume is evaluated by the algorithm.

For one attempt draw a continuous uniform physical point Y in B_r(R_+) in v-perp, and round the coordinates of A^+Y componentwise to the nearest integers, returning the prefix z=Au. Here A^+=(A^tA)^(-1)A^t is rational. Every centered basis cell whose lattice point lies in B_r(R) is wholly inside B_r(R_+). It has volume det(Lambda), so each feasible prefix occurs with exactly probability 1/E in one attempt. Reject if m=N-||z||^2 is negative. Do not retry inside the ball proposal.

Set L=ceil(log_2(N+1))+1. For m>0 write m=2^t o with o odd and set c_t=1 if t=0, and c_t=3 otherwise. Choose j uniformly from 0,...,L-1, choose D uniformly in [2^j,2^(j+1)), and reject unless D divides o. On divisibility accept with rational probability

    (c_t o/(3W)) (2^j/D).

This is at most one because t>=a_2 and o<=W. Its mean is r_4(m)/(24LW) by Jacobi's formula r_4(m)=8 c_t sigma(o). For m=0 use the coin 1/(24LW), and output the zero completion. On a positive accepted residual, call the exact uniform four-square terminal from the dependency. Every full shell point consequently has one-attempt probability 1/(24LWE), independent of the point. On each good inner prefix, the ticket accepts with probability at least 1/(6Lr); there are at least E/16 such points. Thus one attempt succeeds with probability at least 1/(96Lr), proving exact uniformity and an inverse-polynomial acceptance bound.

There is only one thick leaf. The volume-selection coin of the general source cancels out and is not used. There is no flatness tree, shortest-vector computation, closest-vector routine, or Voronoi-vector list.

## Exact random bits at variable rank

For completeness the continuous proposal can avoid a matrix square root. Draw k independent standard normals g in R^k and two further independent normals U,V. Project g rationally by g_0=g-v(v dot g)/h and form

    Y=R_+ g_0/sqrt(||g_0||^2+U^2+V^2).

In an orthonormal basis of v-perp, g_0 is a standard r-dimensional Gaussian. The usual Gaussian-ball identity makes Y uniform in the required ball. Paired Box--Muller streams supply all normals. Reserve one independent pair for U,V, so U^2+V^2 is -2 log u for its independent uniform stream u. At precision stage t, guard all logarithmic streams away from 0 and 1 by 2^(-t). The probability of a failed guard is O(k 2^(-t)); outside it, the denominator is bounded below by 2^(-O(t)), all scalar ranges have polynomial bit height, and logs, sine, cosine and square roots admit certified evaluations in poly(k,log N,log h,t) work. Rational projection and A^+ have polynomial bit height by the kernel bounds and rational matrix inversion.

Rounding in the supplied basis has just r families of boundaries: the i-th coordinate of A^+Y equals an integer plus one half. If l_i is the i-th row of A^+, their physical spacing is 1/||l_i||. A one-dimensional projection of the uniform r-ball has density at most C sqrt(r)/R_+. Thus the probability of being within physical distance epsilon of any rounding boundary is at most

    C sqrt(r) epsilon sum_i (1/R_+ + ||l_i||).

The logarithm of this prefactor is polynomial in the input heights and k. Choose a fixed polynomial height guard B so that an enclosure of physical diameter at most 2^(-B-t) makes the ambiguous-boundary probability O(2^(-t)). Interval arithmetic at poly(k,log N,log h)+O(t) fractional guard bits achieves that diameter on the guarded scalar ranges. Refine until every rounded coordinate is certified; exact boundary ties have probability zero. The unresolved probability is O((k+1)2^(-t)), hence summing polynomial stage costs gives polynomial expected bit work. No hidden 2^k list occurs. All remaining rational coins and finite integer draws have polynomial expected random-bit cost.

The four-square completion is invoked only after acceptance and has norm at most N. Combining its polynomial expected cost with at most 96Lr expected attempts proves the polynomial-rank bound. If a drawn point has ambient coordinate content c>1, then c^2 divides N and c<=sqrt N. For N>1 its content is a proper factor; otherwise the vector is primitive. No estimate for primitive-rejection probability is needed for this factor-or-primitive output contract.

## A paid sparse short-vector redraw

Given an integer alpha in Z^(k+4) of squared norm N, take its first k coordinates a. If a=0, a coordinate vector supplies v of norm one. Otherwise divide a by its coordinate content and form its integral orthogonal kernel in Z^k. Its Gram determinant is at most N. The first LLL basis vector is primitive and satisfies

    h=||v||^2 <= 2^((k-2)/2) N^(1/(k-1)).

Padding v by four zeros makes alpha perpendicular to v. For k of order sqrt(log N), log h=O(sqrt(log N)), and the thick-cell hypothesis holds for all sufficiently large N. The bounded exceptional inputs are finite. If gcd(h,N) is nontrivial and h<N, it is a proper factor; otherwise the source above redraws a norm-N vector perpendicular to the same v.

Complete factorization of this auxiliary h is within the requested quarter-exponential budget by the unconditional Lenstra--Pomerance theorem: expected L_h[1/2,1+o(1)] work is exp(O((log N)^(1/4)(log log N)^(1/2))), hence L_N[1/4,O(1)]. This statement uses the primary theorem, not a smoothness assumption. [Lenstra and Pomerance, A rigorous time bound for factoring integers](https://math.dartmouth.edu/~carlp/PDF/paper85.pdf), introduction and Theorem 10.5.

The operation does not by itself preserve the uniform law of alpha. Choosing v deterministically by LLL from alpha and redrawing alpha conditional on v supplies a joint operation, not a proved stationary Gibbs update: the v-given-alpha selection law is different and must be accounted for. No lower bound for a mixed-discriminant comparison, no fixed scaled-shell acquisition, and no all-input quarter-exponential factorization conclusion is asserted. Comparisons inherited from an integral isometry of the entire ambient lattice remain synchronized on the input discriminant.

Primary read-only PDF pin: `/tmp/rumor-lenstra-pomerance-paper85-primary.pdf`, 3,116,452 bytes, SHA256 `ebf5d89ed9c89f0e4c51abbc2b49be8e52d2c9326dc8d2b347f533ceaef51e14`. The direct sampling argument was whole-read by ROOT and the independent short-vector-descent reviewer before publication.
