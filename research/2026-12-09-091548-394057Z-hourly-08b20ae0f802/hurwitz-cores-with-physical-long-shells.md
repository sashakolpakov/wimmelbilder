# Hurwitz cores with physical integer long shells

9 December 2026. This acquires a new exact joint law whose short core may have half-integer quaternion coordinates while its long vector has ordinary integer coordinates. It does not identify a transported state with this new law, supply its full reverse conditional, or prove a mixed discriminant-sign event. No arithmetic experiment was used.

Write O for the Hurwitz order, O_L=Z+Zi+Zj+Zk for its Lipschitz suborder, and identify O_L^s with Z^(4s). Thus an O quaternion has either four integer coordinates or four half-integer coordinates. Put r=4s>=8. Supply integers h>=2 and odd N with

    N >= 2^20 (r+1)^6 h.                                  (1)

All coordinates, h and N are binary inputs. The target finite set is

    Omega={ (gamma,U,x): gamma in O^s, |gamma|^2=h-1,
             U in O_L^s, x in O_L,
             H(gamma,U) in O_L,
             |U|^2+|H(gamma,U)|^2+|x|^2=N },              (2)

where H(gamma,U)=sum_j conjugate(gamma_j) U_j. The physical long vector is

    alpha=(-H(gamma,U),U,x) in O_L^(s+2).                 (3)

We acquire the exact uniform law on ALL of (2) in expected

    (r+1)^(O(r+1)) poly(log(N+2),log(h+2))                (4)

bit work. No factorization, shell cardinality, or externally supplied witness is required. The hypotheses ensure the long conditional is nonempty for every allowed gamma; the short sphere is nonempty by four squares.

The dependencies are [the constrained-four-square joint source](small-modulus-four-square-completions-and-quaternionic-affine-shells.md), 16303 bytes, SHA256 `711d28d2a75d180b4d0751133785a734f21d950bbfca1db710b082576d12633c`; [the general four-free-square source](semiprime-recovery-2026-12-01/flatness-and-uniform-shells-with-four-free-squares.md), 16782 bytes, SHA256 `5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa`; and [the quaternion-preserving dyadic compiler](quaternion-preserving-integralization.md), 15476 bytes, SHA256 `fc1d3d946fd2a3804e008288c5bd327be3353bb5a6f2157a0234840ebdb5747a`. The earlier [shared quaternion-frame source](shared-quaternion-four-frame-shells.md), 15233 bytes, SHA256 `dcadccdf1e3cb83aacdfdd9375730526385081ed3f3f58dab145761626a7cdec`, supplies the comparison point: its core is Lipschitz, so the finite parity index below is absent there.

## 1. An exact uniform Hurwitz short sphere

Let Gamma={gamma in O^s:|gamma|^2=h-1}. Set z=2gamma. Each quaternion block of z is either entirely even or entirely odd, and

    |z|^2=4(h-1).                                       (5)

For each epsilon in {0,1}^s impose z_j=epsilon_j(1,1,1,1) mod2 on block j. These 2^s charts are disjoint and exhaustive. In the first s-1 blocks write z=2v+eta, where eta is their fixed zero-one parity vector. The final four coordinates satisfy

    |z_s|^2=F_epsilon(v)=4(h-1)-|2v+eta|^2,
    z_s=epsilon_s(1,1,1,1) mod2.                         (6)

This is exactly the constrained-four-square theorem with numerical modulus2 and an integer-valued concave quadratic prefix. Its charts, flatness leaves, and finite components are acquired, including emptiness tests. Merge ALL charts' components into ONE global mixture with a common Jacobi ticket parameter L_h sufficient for residuals at most4(h-1). For a thick or ticket component use exactly one unconditional full four-square completion followed by the indicated parity test; failures restart the entire mixture. Explicit finite components use their literal counts and lists. Section3 of that dependency gives each accepted full z the same one-attempt probability 1/(24 L_h Z), where Z is the acquired rational sum of component weights. In particular we do not first choose a parity chart and repeatedly normalize its completion.

There are 2^s charts, each of dimension r-4. Their total construction and expected rejection cost is (r+1)^(O(r+1)) polynomial in log(h+2). The injective map z to gamma=z/2 therefore gives an exact uniform draw from Gamma. Its cardinality is never evaluated. One may equivalently regard this as a numerical-modulus2 application of the existing global-mixture source; no new local-density estimate is needed.

## 2. The physical long-prefix lattice has index at most two

For a supplied gamma define

    L_gamma={U in Z^r:H(gamma,U) in O_L},
    j_gamma=[Z^r:L_gamma].                              (7)

The additive quotient O/O_L has order2. If gamma_j is integral, conjugate(gamma_j)U_j is integral for every integer quaternion U_j. If gamma_j is half-integral, then, modulo O_L, multiplication by each of 1,i,j,k has the same nonzero class. Conjugation also preserves that class. Consequently the exact membership condition is

    sum_(j: gamma_j not in O_L) sum_(ell=1)^4 U_(j,ell)
       =0 mod2.                                        (8)

If every gamma block is Lipschitz, j_gamma=1. Otherwise (8) is a nonzero binary linear form and j_gamma=2. No factorization or hidden prime test occurs.

An explicit integral basis E_gamma of this lattice has Euclidean column lengths at most2. In the index1 case use the standard basis. In the index2 case choose one marked coordinate i0, use 2e_i0, and for every other i use e_i+a_i e_i0, where a_i is its coefficient in (8). These columns satisfy (8), have determinant2, and hence give the full lattice, not a sublattice.

Let C_gamma be the r-by-4 stack of the matrices of left multiplication by gamma_j, and put

    A_gamma=[-C_gamma^t; I_r],
    G_gamma=A_gamma^t A_gamma=I_r+C_gamma C_gamma^t.

Here C_gamma^t U is H(gamma,U), and C_gamma^t C_gamma=(h-1)I_4. Thus

    det G_gamma=h^4,
    covol(A_gamma L_gamma)=j_gamma h^2.                 (9)

Although A_gamma has half-integer entries, A_gamma E_gamma is an INTEGER matrix by (7). Its columns have norm at most2sqrt(h), since the largest eigenvalue of G_gamma is h. Its centered basis-cell radius is therefore at most

    mu_gamma <= r sqrt(h).                              (10)

These statements include gamma with any mixture of integral and half-integral blocks.

## 3. One long attempt and the parity-index cancellation

Put T=sqrt(N), T_+=T(1+1/(128r)), C_N=vol B_r(T_+), and L_N=ceil(log_2(N+1))+1. Equation(1) implies mu_gamma<=T/(128r). Hence the certified basis-cell clause of the four-free-square source uses one thick leaf for the lattice A_gamma L_gamma and four free physical x coordinates. The residual polynomial

    F(v)=N-|A_gamma E_gamma v|^2

is integral with odd constant N. Its valuation parameter is therefore zero, and its scale W equals N. An expanded-ball proposal, exact rounding and ONE direct Jacobi ticket/completion attempt assign each particular (U,x) with U in L_gamma the probability

    j_gamma h^2/(24 L_N N C_N).                         (11)

The success probability is at least1/(96 L_N r), uniformly in gamma. The same source prices rational projection, volume approximation/coins and all finite-random-bit guards. Its integer basis here has polynomial bit height in r and log h, and (10) explicitly certifies the required cell size.

The complete algorithm is now:

1. Draw gamma exactly uniformly from Gamma by Section1.
2. Accept it with probability1/j_gamma, a literal fair coin or certain acceptance.
3. Make exactly ONE long attempt from (11). On any failure restart at step1.

For every particular tuple in Omega, its whole-attempt probability is

    (1/|Gamma|)(1/j_gamma)
       [j_gamma h^2/(24 L_N N C_N)]
      =h^2/(|Gamma| 24 L_N N C_N).                      (12)

Thus the output is exactly uniform on (2). This calculation does not require either |Gamma| or C_N to be evaluated exactly. The probability of success after a completed uniform short draw is at least1/(192 L_N r). Combining this with the short-sphere invoice proves (4). Internal retries used to acquire the uniform short draw are paid; the long attempt is deliberately not normalized internally.

For a fixed supplied gamma, repeating only the long attempt supplies the exact uniform physical-long conditional in polynomial expected bit work. Conversely, after fixing the physical long vector, the full short conditional imposes four affine equations on gamma in O^s together with |gamma|^2=h-1. It has no four unconstrained completing coordinates in general. The present construction does not acquire that reverse conditional merely by displaying the affine equations.

## 4. Dyadic transport of the acquired law

Suppose additionally h=4^e. Write beta=(1,gamma) in O^(s+1). Then beta/2^e is a dyadic quaternionic unit vector. The dyadic part of the quaternion-preserving compiler sends it to the first coordinate unit vector in polynomial bit work, giving a quaternion-unitary R_0 with

    R_0 beta=2^e e_1.

The long core a=(-H(gamma,U),U) is orthogonal to beta, so R_0 a has zero first quaternion block. Its remaining r physical coordinates are dyadic rational and have the integer squared norm N-|x|^2. Apply the same dyadic compiler to ONLY those remaining coordinates, leaving the first zero block and the physical x block fixed. It makes this one selected long core Lipschitz. Delete the four zero coordinates. The result is an ordinary integer vector of norm N in r+4 coordinates, from an initial physical long vector in r+8 coordinates.

All written heights and transport work are polynomial in r,log h,log N. The output distribution is the exact pushforward of (2) by the chosen deterministic compilers. It is not asserted uniform on the norm-N sphere or equal to another joint-shell marginal. If the initial integer alpha has nontrivial content, that content is a verified proper divisor of N. On the primitive branch dyadic transport preserves primitivity: it is integral and invertible at every odd prime, while odd N rules out even content after integralization.

The four columns [I_4;C_gamma] have Gram hI_4 but need not be integer columns. The earlier saturated-INTEGER-frame discriminant statement therefore is not imported. One can retain the actual rational transport and compute any requested integral kernels by Smith form. At odd primes dividing N the transport is integral and invertible and carries the long vector to its image; the inherited N-primary identification is synchronized. Nothing here produces an additional mixed-sign comparison.

## 5. Exact scope

At r=O((log N/log log N)^(1/4)), the cost(4) is exp(O((log N)^(1/4)(log log N)^(3/4))) times polynomial factors. Thus replacing a newly generated Lipschitz short core by a Hurwitz core does not lose the target exponent. The finite parity index is explicitly compensated rather than ignored.

This removes the requirement that the short core of this NEW joint source already be physical. It does not repair every supplied pair, make a rational post-deletion short height integral, or prove that a previously transported pair has the distribution(2). The kernel changes when gamma changes; reconditioning an old state into this law still needs its actual mass and feasibility accounting. The all-input classical quarter-exponent factoring goal remains open.

The structured-frame author, ROOT, and the independent dyadic-affine reviewer each read the complete 11231-byte predecessor, SHA256 `0d43bd1a9283b7bc18fe6b72e4873810697026ce7075e5f2a52b4b4eb1a611f0`. All three reviews passed the global short mixture, exact parity lattice, long-ticket cancellation, dyadic transport, and stated law restrictions. Publication changes only the draft status and this receipt.
