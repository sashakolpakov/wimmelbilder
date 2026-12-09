# Rare factor corrections for conditioned convolution words

9 December 2026. Reviewed publication. The bounded centered-norm convolution has an exact classical sampler conditioned on ANY supplied nonempty canonical interval. The implementation never computes the interval normalizer and has no inverse-interval-mass charge. Its additional expected work is a stated probability times the cost of complete factorization. At the convolution strength used for the current factor receiver, this does not give the quarter-exponential target. No arithmetic experiment was used.

## 1. A conditional correction without a normalizer

Let q be an acquired probability distribution on a finite set S. Suppose a positive function h has known rational bounds 0<l<u, and becomes finely pointwise evaluable after an operation of expected cost F. The target is

    p(t)=q(t)h(t)/mu,             mu=E_q h.

Put rho=l/u and delta=1-rho. With probability rho return a fresh q draw. On the remaining branch perform the costly operation ONCE and use this rejection sampler:

1. Draw t,s independently from q.
2. Accept and return t with probability W(t,s)/C, where

    W(t,s)=h(t)-l+rho(u-h(s)),    C=(u-l)(1+rho).             (1)

Every summand in W is nonnegative, and 0<=W<=C. Since rho u=l,

    E_s W(t,s)=h(t)-rho mu,
    E_(t,s) W(t,s)/C=mu/[u(1+rho)]>=rho/(1+rho).             (2)

Thus the accepted t on this branch has probability

    q(t)(h(t)-rho mu)/(delta mu)=(p(t)-rho q(t))/delta.       (3)

Mixing the branches gives p exactly. In particular neither mu nor a table of h-values is required. With rho bounded below by a positive constant, only a constant expected number of q draws and point evaluations is used on the costly branch. If l=u, return q directly. The operation costs ordinary sampling/evaluation work plus delta F in expectation. Both t and s are redrawn after each rejection.

This is a specific positive residual construction. Earlier [spinor-kernel correction](exact-sampling-of-spinor-kernels-by-products-of-squares.md) and [genus correction](exact-mass-sampling-in-unmarked-spinor-genera.md) mix an approximate law with an exceptional exact residual computed by finite tables. Formula (1) instead obtains the normalized residual from two reference draws and point evaluations. The [physical-rectangle contractor](physical-rectangle-bounds-on-folded-label-fibers.md) uses separately acquired bounding masses and a word-fiber count. None of those normalizers or tables is an input here.

## 2. The actual centered-norm convolution

Let n>1 be odd, L=ceil(log_2(2n)), and let R>=omega(n) be a supplied positive INTEGER upper bound; R=L is always permitted. Choose a rational 0<a<=1/(16R). For each whole prime power P||n, let E_P be the CRT idempotent that is one modulo P and zero modulo n/P. Define

    g(t)=product_(P||n) (1+2a cos(4pi E_P t/n)),   t in Z/n. (4)

Only the analysis uses the prime powers before the exceptional branch. Each expanded frequency has local labels 0,+2,-2. These addresses are distinct modulo odd n, and only the all-zero address is zero. Hence n^(-1)sum_t g(t)=1.

For a=4^(-r), this is the density of the sum of r independent half-differences of two actual centered-norm high digits at prescribed low digit one. Indeed writing U=1+nj gives y=floor([U^2]_(n^2)/n)=2j mod n. For each frequency Z modulo n, let Ztilde modulo n^2 have the same local 0,+2,-2 labels on the SQUARED whole prime powers. The density of j has coefficients 2^(-b(Z))e_(n^2)(Ztilde); taking j_1-j_2 cancels phases and squares amplitudes, and convolution raises them to the rth power. Here b(Z) is the number of nonzero CRT labels. This is the physical sum law, not an independent choice of latent signs. [Centered norm and its conditional spectrum](centered-dual-norms-and-projections-of-conic-fourier-intensity.md) and [independent-digit difference](affine-interval-tests-of-independent-centered-digits.md).

Use the exact rational bounds

    l=(1-2a)^R,  u=(1+2a)^R,  rho=l/u,
    delta=1-((1-2a)/(1+2a))^R <=4aR.                       (5)

The bounds also hold when omega(n)<R. Bernoulli's inequality gives l>=7/8. Expanding the other power and bounding its kth binomial coefficient by R^k gives u<=1/(1-2aR)<=8/7. Consequently rho>=49/64.

For any nonempty canonical interval I in [0,n), take q to be uniform on I and h=g. Formula (1) then returns the literal residue t with

    Pr(t=z)=1_(z in I) g(z)/sum_(w in I)g(w).               (6)

On the exceptional branch completely factor n using any verified algorithm with expected bit cost F(n). CRT constructs the E_P, and the product (4) supplies every required point value. There is no 3^omega(n) expansion. Uniform integers in I take polynomial expected bit work by binary rejection. Thus, with the rational data in (5) of polynomial bit length, the total expected work is

    poly(L,R,bitlength(a)) + delta F(n).                    (7)

This bound is UNIFORM over the interval's endpoints and positive length. A wrapped interval is equally easy after representing it by at most two disjoint canonical pieces. A singleton can be returned immediately. Only the convolution sum is returned; the procedure does not claim to reconstruct the independent latent centered digits that generated it.

For the receiver's r=ceil(log_4(16L)), a=4^(-r) is between 1/(64L) and 1/(16L). The universal choice R=L makes delta bounded by a constant. On an input promised to have at most two distinct prime factors, R=2 gives delta=O(1/L). Both are actual invoices, and neither replaces F(n) by a target-cost operation.

## 3. Coins, caching, and a known reference part

The rational branch coin rho is exact. The quantities l,u,C have polynomial bit length for the parameters above. After factoring, certified rational-angle cosine evaluation computes g to any requested absolute precision in polynomial bit work. To compare W/C to a fresh uniform binary fraction at probability error 2^(-b), compute each g-value to error at most C 2^(-b-4). Products have bounded size, and the required working precision is b+O(L+R+bitlength(a)). One can intersect the resulting probability enclosure with [0,1]. The chance that a fresh uniform comparison remains undecided at level b is O(2^(-b)), including when W is zero. This pays the increasing precision cost and implements the exact coin almost surely. The inner acceptance bound in (2) is absolute, so the expected bit cost claimed in (7) follows.

At a fixed n, keep any completed factorization. After it is known, later calls may simply propose uniform t in the requested interval and accept with probability g(t)/u; their mean acceptance is at least rho. For T calls at this fixed input, with possibly adaptive intervals, the probability that a factorization is first requested is exactly 1-(1-delta)^T if the same independent branch coin is used until that request. The expected factorization charge is therefore

    [1-(1-delta)^T]F(n) <= min(1,T delta)F(n).              (8)

Every call has the law (6) conditional on its preceding output history, whether or not the factors have already been cached. Conditioning the whole run on having avoided the exceptional branch would instead change the output law. The formula (8) is stated for a fixed call count T; a stopping rule may use the corresponding fixed-cap bound. In a factoring task the exceptional branch can simply terminate with its verified factors.

For a fixed cap T, couple this adaptive transcript to the program that always returns a fresh uniform point of its requested interval. Before the first exceptional branch use the same points and program randomness, so the intervals and all replies agree. Thus the transcript total variation distance is at most 1-(1-delta)^T<=T delta. This compares the two stated programs; it is not a lower bound against other samplers or readouts.

The same construction permits an acquired reference law. If some whole prime-power factors of n are already known, let g_known be their product in (4). Uniform rejection inside I with this product gives q proportional to g_known, with constant expected cost under the global bounds. Apply Section 1 to h=g/g_known and a supplied bound R_rem on its remaining number of prime factors. Only the unresolved cofactor is factored, and its charge is at most 4a R_rem F(n_rem). This is an actual partial-factorization refinement, without a normalized mass query for the known or unknown part.

## 4. What this operation does and does not acquire

The existing shallow tests return decisions about intervals; conditioning a rare positive reply by repetition costs its inverse probability. The present construction removes that particular cost by paying the explicit exceptional factorization charge instead. Prime-power quadratic-root sampling and unfactored isotropic-frame sampling do not supply the point product (4) on this branch: their acquired laws are different. No such transfer is assumed.

Reducing a makes the one-call exceptional probability smaller. It also reduces a singleton CRT Fourier coefficient to a. The current point-density receiver needs accuracy O(a/L), and its ordinary sampling estimates have a numerical inverse-square dependence on that accuracy. Under this implementation a polynomial number of calls involving a^(-2) samples makes the fixed-input factorization probability in (8) approach one, rather than paying delta F afresh as if different calls never share that event. This is an accounting observation for the stated implementation and receiver, not a lower bound for other couplings, estimators, or traversals. No new traversal avoiding this tradeoff has been acquired here. Classical all-input expected L_n[1/4,O(1)] complete factoring remains unproved.

The positive two-reference correction was developed in the conditional-convolution discussion. Review receipt: the author and independent trace reviewer read the complete 9364-byte draft, SHA256 `4d58d610cf775e4d787c22083cc08543f397879dbe71708a72719fbbfc8e7c18`. The independent reader checked the law, positivity, acceptance, precision, caching and scope, and requested two definitional repairs: R must be an integer, and the conditional phase uses the squared-modulus CRT lift Ztilde. Both repairs were applied. ROOT then read the complete 9938-byte revision, SHA256 `11fda268131fbe55ae21d039a59a22e9f0dce5e41f6a19a55452d04f67d6db47`, including those repairs and the added adaptive-transcript coupling paragraph, and passed it. Publication changes only the status and this receipt.
