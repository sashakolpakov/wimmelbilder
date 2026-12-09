# A common log-convex multiplier preserves the two-factor endpoint receiver

Use the complete Cartesian proper-operand domain of [the two-factor reciprocal-product theorem](factor-candidates-from-two-factor-reciprocal-products.md). Each row g_X is a signed sum of at most k products of two positive affine reciprocal powers, with unrelated ordinary numerator degree at most d. Powers are positive integers with arbitrary magnitude and spread; constant numerators permit positive real powers. Every affine denominator is strictly positive on the whole real row interval.

Multiply the WHOLE row sum by one finite positive phi_X whose logarithm is convex on the entire row interval. It may depend on X and need not be differentiable. It may, for example, be a product of arbitrarily many positive-affine reciprocal powers. Their count and powers do not enter the candidate budget. Reading supplied descriptions and checking original domain membership retain their ordinary costs.

For v>=1 define r(v)=4v+3, Z_phi(v)=2^{r(v)(r(v)-1)/2}5^{r(v)}, B_phi(v)=64[Z_phi(v)+1]^3. Put K=3k(d+1), or K=k for constant numerators. At site j_* with delta=min(j_*,n-1-j_*),

    |phi_X(Y_{j_*})g_X(Y_{j_*})|^2
      <=min{1,B_phi(K)/(delta+1)} sum_j |phi_X(Y_j)g_X(Y_j)|^2. (1)

True-product squared-mass fraction at least a supplied rational 0<eta<=1 forces a true cofactor in the first or last ceil(B_phi(K)/eta) sites. Direct proper division and paid domain checks recover it in at most min(n,2ceil(B_phi(K)/eta)) tests. This is 2^{O(k^2(d+1)^2)}/eta candidate work, independent of common multiplier complexity, exponents and coefficient heights. It neither acquires amplitudes nor proves all-input visibility.

## A supporting slope gives an exponential tilt

The case delta=0 is trivial. Center a symmetric row window and scale it to [-1,1]. Finite convex log phi has an interior supporting slope ell, so phi(x)>=phi(0)exp(ell x). Indeed every left secant slope at zero is at most every right secant slope; a number between their one-sided limits supports the graph. Thus it suffices to bound f(x)=exp(ell x)g(x) by its symmetric-grid energy. Its center equals g(0), and phi(0)^2 times that energy is bounded by the actual weighted energy. No supporting slope is computed. Reflect x if needed, so ell>=0; put c=|ell|.

For constant numerators and nonzero slopes, the preceding theorem represents each product as the moment generating function of a sum of two signed Gamma variables. Multiplication by exp(ell x) translates that variable. Phase rotation, real parts and evenization yield a signed shifted-and-folded density H(s), s>0. Absolute integrability at |x|<=1 follows from normalized Gamma rates greater than1 and the finite translation.

For c>0 split at c. On each of (0,c) and (c,infinity), each original product contributes at most TWO positive components. In the opposite-sign case, each evaluation at s-ell or -s-ell selects exactly one original half-density. In the equal-sign case, two copies can occur below c but only one beyond c. Thus each interval has m<=2k active positive components. Their positive arguments are c-s,c+s or s-c. Write h_i(s)=f_i(epsilon_i(s-a_i)), where a_i is c or -c and epsilon_i is1 or-1. The functions f_i are the positive Kummer densities in the preceding theorem.

## Explicit all-real Pfaffian chains

The proved density equation is f_i''+(A0_i+A1_i/u)f_i'+(B0_i+B1_i/u)f_i=0. Changing argument to u=epsilon_i(s-a_i) gives

    h_i''+[epsilon_i A0_i+A1_i/(s-a_i)]h_i'
          +[B0_i+epsilon_i B1_i/(s-a_i)]h_i=0.                (2)

Put R_i=h_i'/h_i, where this derivative is with respect to s. Positivity makes R_i analytic. Denote the modified constant coefficients in (2) by A0'_i,A1_i,B0_i,B1'_i.

On (0,c), set w=(1+exp(-t))^(-1), s=cw, mu=cw(1-w), z_+=1/(s-c), z_-=1/(s+c), and F_i(t)=h_i(s(t)). Then

    w'=w(1-w),       z_+'=-mu z_+^2,       z_-'=-mu z_-^2,
    R_i'=-mu[R_i^2+(A0'_i+A1_i z_i)R_i+B0_i+B1'_i z_i],
    F_i'=mu R_i F_i,                                         (3)

where z_i is the reciprocal corresponding to a_i. These primes denote t derivatives. The chain (w,z_+,z_-,R_1,...,R_m,F_1,...,F_m) is analytic on ALL t in R, of length3+2m<=4k+3 and degree at most4. The denominators never vanish at a finite t.

On (c,infinity), use s=c+u,u=exp(t), v=exp(-t), z=1/(2c+u). Then u'=u,v'=-v,z'=-u z^2, and (3) holds with mu=u and z_i in {v,z}. This gives the same length bound and degree at most3. For c=0 use the original all-real chain of length at most4k+1 and degree3.

The signed density on each interval is a degree-one polynomial in its chain. [Lotz--Natarajan, Theorem1.1, p.1](https://arxiv.org/pdf/2607.29267#page=1) therefore bounds regular zeros by Z_phi(k). As proved in the preceding note, generic small constant perturbation captures every finite sequence of sign changes, so the same bound controls sign changes without a simplicity assumption. Across the two intervals add at most one transition, skipping identically zero intervals. The total is at most2Z_phi(k)+1. The density may have an integrable singularity at s=c; assigning a value at that one point does not affect the transform or signs on the open intervals.

The preceding note's cosh-interpolation sandwich and squared-node averaging need at most q<=2Z_phi(k)+2 samples. Its energy budget is8q^3, giving64[Z_phi(k)+1]^3=B_phi(k). Comparison with the supporting exponential proves (1) for constant numerators. No density, sign-change location, chain or slope is acquired by the receiver.

## Limits, cost and scope

Keep phi and its supporting slope fixed when taking full-grid limits. Nonzero-slope approximations preserve strict positivity on the whole original compact row interval. The preceding note's numerator reduction uses at most K=3k(d+1) constant-numerator products: slope jets for an exponent>d, and low-exponent partial fractions plus one combined polynomial otherwise. It applies unchanged here. All finite-grid weighted values converge because phi is finite at every site. This also treats constant affine factors, zero slopes and a constant product, without discarding a point mass.

The same matching/row-averaging argument gives the endpoint list. For each listed Y, divide N and verify properness and original membership of X=N/Y; no row enumeration is needed. Empty domains are skipped, n=1 costs one test, and all failed candidates and domains are charged. Positive mixtures of squared amplitudes satisfying these uniform bounds on the SAME domain inherit the conclusion. Computing the rational cutoff costs polynomial work in log B_phi(K)=O(k^2(d+1)^2) and the written input bit length.

The common phi need not be analytic, explicitly evaluated, or supplied to the endpoint algorithm. If supplied as data its reading cost remains. Its required positivity and log-convexity are structural premises on the whole row, not consequences of a short description. Different unrestricted multipliers on individual signed terms are not covered. Hash holes, moving row supports, ordinary numerator degrees replaced by bit degrees, and interior poles remain outside the complete-row theorem. This addendum does not alter either frozen reciprocal note.

For Q_N=(log N)^(1/4)(log log N)^(3/4), k^2(d+1)^2+log(1/eta)=O(Q_N) gives exp(O(Q_N)) candidate work, provided domain acquisition and verification also fit that budget. No per-input visibility guarantee or all-input factoring bound is inferred. No arithmetic target runs or simulations were used.
