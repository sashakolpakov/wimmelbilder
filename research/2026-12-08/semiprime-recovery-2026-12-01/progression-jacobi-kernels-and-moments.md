# Progression aggregates: Euler kernels, broad bands, and sampling cost

This continues [the constructive aggregate calculations](progression-jacobi-constructive-aggregates.md). The all-input classical expected L_N[1/4,O(1)] factorization theorem remains open. The results below price a broad-band main term and isolate the unknown arithmetic factor, check a specific iid estimator on an explicitly enlarged public law, and identify exactly what a short-record alternative would need. None is a fine-scale interval evaluator.

Let N be odd and composite, L=ceil(log_2 N), m=2(L+3), and let mu_N(c) be the full-period mean of Jacobi(1+Nz,c), defined for every positive odd c. If c_perp is the part supported outside the primes of N, then

    mu_N(c)=1{c_perp is square} phi(c_perp)/c_perp.

Write rho_p=1-(1-1/p)^m. All sums labelled nonsquare omit perfect squares as well as even candidates. Q_N=(log N)^(1/4)(log log N)^(3/4) for large N; finite small ranges can be handled directly.

## The exact Euler factor that contains the divisors

For Re(s)>1/2 define

    E_N(s)=product_{p not dividing 2N}(1-rho_p p^(-2s)),
    R_N(s)=product_{p|N}(1+p^(-s)),
    S_N(s)=(1-2^(-2s)) zeta(2s) E_N(s).

The Dirichlet series of mu_N(c)^m over odd squares is S_N(s), and the series over odd nonsquares is exactly

    F_N(s)=S_N(s)[R_N(s)-1].

Indeed, at p|N the full local factor is (1-p^(-s))^(-1). At p not dividing N, only positive even exponents contribute, giving (1-rho_p p^(-2s))/(1-p^(-2s)). Restricting the first local factor to even exponents changes it to (1-p^(-2s))^(-1); their ratio is 1+p^(-s). All products are absolutely convergent in the asserted half-plane.

The kernel E_N has an absolutely convergent product already for Re(s)>0, since rho_p<=m/p. For fixed sigma=Re(s)>0 and sufficiently large Y, its tail logarithm has absolute value at most O_sigma(mY^(-2sigma)). Its small-prime factors are obtained by sieving and public gcds. In particular E_N(1/2) has a rational finite-product approximation at constant or inverse-polylogarithmic relative precision in polylogarithmic bit work. This does not evaluate F_N at s=1/2: the zeta factor has a pole there.

The unknown factor is R_N(s)-1=sum_{d|rad(N),d>1}d^(-s). For real fixed sigma>0, let R_{<=Y} be the product over p|N with p<=Y. Then 0<=R_N(sigma)/R_{<=Y}(sigma)-1<=exp(LY^(-sigma))-1. This bounds the omitted product relative to the screened product. That is not a useful relative bound for R_N(s)-1 when every factor exceeds Y. For balanced distinct N=pq and Y=exp(O(Q_N)), the screened product can be exactly 1 while R_N(s)-1 is of order N^(-sigma/2). This describes the failure of that certified truncation, not a lower bound for every method of evaluating R_N.

There is an equally exact partial-sum identity. Put

    G_N,m(u)=sum_{1<=t<=u, t odd} [phi(t_perp)/t_perp]^m.

Then, for X<N, the nonsquare aggregate is sum_{d|rad(N),d>1}G_N,m(sqrt(X/d)). The same Bonferroni/parity computation in the preceding note extends verbatim to the d=1 square-only term, with c=1 added or removed explicitly. It is a paid calculation even though the preceding eligible-ray statement required d>1. Its presence does not supply the other d's.

On balanced semiprimes the square-only contribution below N is at least sqrt(N)/polylog(N), by that note's long-ray estimate and K>=1/polylog(N). The nonsquare contribution is at most sqrt(p)+sqrt(q)=O(N^(1/4)). Consequently separate constant-relative enclosures of the square term and the full total cannot certify the nonsquare remainder by subtraction. Even resolution on the scale of that remainder calls for relative error O(N^(-1/4)polylog(N)) on the background under this error accounting; additive O(1) resolution is stricter. A computation that controls the difference jointly would require a separate error proof.

## A paid prefactor for fixed broad intervals

Fix rational 0<a<b<1 and C>0. Trial screening through T=exp(CQ_N), with an exact integer cutoff of that scale, costs exp(O(Q_N)) bit work. Consider an odd composite remaining after this screening, so every prime divisor exceeds T. The theorem concerns the current N and its own screening cutoff. Put

    Y=ceil(16mL^2),
    k=32(2+ceil(log_2 Y)),
    E=(2Y)^(k+1),
    K_Y=product_{odd primes p<=Y}(1-rho_p/p),
    Delta=sqrt(b)-sqrt(a),
    S_1(N)=sum_{p|N}p^(-1/2).

For sufficiently large N, T>Y, so K_Y is universal: no unknown divisor enters it. An ordinary sieve computes its exact rational numerator and denominator using O(mY log Y) bits, in polynomial bit work in log N. Also K_Y>=1/Y.

Let R(I) be the ideal nonsquare mass sum_{c in I}mu_N(c)^m on I=[aN,bN]. Uniformly over these rough composites, including prime powers,

    R(I)=(Delta/2) K_Y sqrt(N) S_1(N) [1+O_{a,b}(epsilon_N)],

    epsilon_N = mL/Y + Y^(-2) + Y(E+L)/sqrt(T) = o(1).

Here C and the endpoints are fixed. This statement does not allow the band to shrink with N.

To prove it, on a supplied supported ray d put h_d equal to the number of positive integers t with d t^2 in I before imposing odd parity. Then h_d=Delta sqrt(N/d)+O(1). Truncation at primes through Y loses at most mL/Y of each weight. The same two Bonferroni parities as in the preceding note have principal gap at most (e/32)^k<=Y^(-3) and floor error at most E. Thus the ray mass satisfies

    |R_d-h_d K_Y/2| <= (mL/Y)h_d K_Y/2 + E + h_d/(2Y^3).

For every prime p|N, compositeness and roughness give N/p>T, even if N is a power of p. Hence h_p is bounded below by a constant times sqrt(T). Summing the prime-ray estimates gives the asserted main term with relative error O_{a,b}(mL/Y+Y^(-2)+YE/sqrt(T)).

The remaining squarefree d contain at least two distinct prime factors. A populated ray has d<=bN, and its number of candidate integers is O_{a,b}(sqrt(N/d)). Since each weight is at most one, their combined mass is at most

    O_{a,b}(sqrt(N)) [product_{p|N}(1+p^(-1/2))-1-S_1(N)]
      =O_{a,b}(sqrt(N) S_1(N)^2).

Use S_1(N)<=L/sqrt(T)=o(1) and K_Y>=1/Y to bound its ratio to the prime main term by O_{a,b}(YL/sqrt(T)). This treats short composite rays without assuming a long-ray approximation for them.

The convergent infinite universal product K_m=product_{p odd}(1-rho_p/p) differs relatively from K_Y by O(m/Y). Omitting the primes of N from this infinite product changes its logarithm by at most 2mL/T^2 for large N. Neither adjustment reveals S_1(N).

For the original finite law, B is the least power of two at least 16N. On supported rays, the preceding finite-period bound changes the m-th power relatively by O(mL/sqrt(N)). Unsupported candidates have total mean at most N 32^(-m). Since S_1(N)>=N^(-1/4), the broad-band mean of the actual product readings has the same leading term with additional relative error

    O_{a,b}(mL/sqrt(N)+Y N^(3/4)32^(-m)).

This is a statement about their expectation, not their sampling variance.

As a restricted positive corollary, suppose N=pq with distinct primes in [sqrt(N)/2,2sqrt(N)]. Then S_1(N)/N^(-1/4) lies between 2 and 3/sqrt(2). The public scalar K_Y Delta N^(1/4), with the displayed vanishing errors and certified radical arithmetic, therefore yields a factor-two enclosure of either fixed-band mean in polynomial bit work for sufficiently large N. An effective guard makes this algorithm explicit. Let M_star=Delta N^(1/4)/sqrt(2), u=2/M_star, and eta=mL/Y+Y^(-2)+2YE/(M_star-2). Require sqrt(N)/2>Y, M_star>2, and u+(1+u)eta<=1/16. The ideal mass divided by S_0=K_Y Delta N^(1/4) then lies in [15/16,51/(32sqrt(2))]. For the original finite law, also require 2t<=1/64 with t=m(L+1)/(64sqrt(N)), and Y N^(3/4)32^(-m)/Delta<=1/64. Under these guards [3S_0/4,5S_0/4] encloses both ideal and actual means. Compute positive rational bounds S_lo<=S_0<=S_hi with S_hi/S_lo<=101/100 and return [3S_lo/4,5S_hi/4], whose endpoint ratio is below 2. Fixed-degree real algebraic comparisons decide the guards, including equalities, in polynomial bit work; if any guard fails, evaluate the requested mean directly. The guard failures form a finite set, because all error terms vanish and sqrt(N)/2 and M_star grow. This supplies the effective finite fallback and preserves the asymptotic polynomial bit bound. This promised coarse calculation does not locate a factor and does not give an all-input absolute-mass reader. Ratios between fixed broad bands likewise discard the unknown common amplitude; fine dyadic intervals are outside the theorem.

## Variance of the literal complete product reading

For this section only, enlarge the public sampling law: B is the least power of two at least 16N^5, z_i are independent uniform in [0,B), and W_i=1+Nz_i. Generation still takes polynomial bit work and the earlier constant-success filter remains valid. Any average-work promise would have to apply to this enlarged law explicitly.

Define the complete scalar

    T(W_1,...,W_m)=sum_{odd nonsquares 1<c<N} product_i Jacobi(W_i,c).

Pointwise multiplication collapses the product into Jacobi(product_i W_i,c), whose numerator has polynomial bit length. This does not price the outer sum. Even if exact T-readings were cheap, the ordinary iid mean has a large relative variance on balanced semiprimes.

Let mu_B(u)=E_{0<=z<B}Jacobi(1+Nz,u). Multiplicativity in the odd denominator and independence of records give the exact moments

    E_B T=sum_c mu_B(c)^m,
    E_B T^2=sum_{c,d}mu_B(cd)^m.

For comparison only, one may take independent z_i uniform over a common full period for all candidates. This finite reference law is used in the proof and is not claimed cheaply samplable. Its moments replace mu_B by mu_N.

Every reference covariance is nonnegative. If mu_N(c)mu_N(d)=0, this follows from mu_N(cd)>=0. Otherwise all outside exponents are even, and excluding the union of their prime divisors gives mu_N(cd)>=mu_N(c)mu_N(d). Raising to m preserves the inequality. For distinct balanced N=pq, the only eligible supported rays have d=p or d=q, so

    2 <= E_ideal T <= sqrt(p)+sqrt(q)=O(N^(1/4)).

Each prime c in (sqrt(N),N), apart from possible p or q, has zero reference mean and diagonal variance (1-1/c)^m>=1/2 for sufficiently large N. There are Omega(N/log N) such primes. An elementary count suffices: every prime-power contribution to binom(N,floor(N/2)) is at most N, whereas this central coefficient is at least 2^N/(N+1). Thus

    pi(N)>=[N log 2-log(N+1)]/log N;

subtracting at most sqrt(N)+2 primes gives the required count. Nonnegative covariances imply Var_ideal(T)=Omega(N/log N).

The period bound for a pair is at most cd<N^2. Using |x^m-y^m|<=m|x-y| on [-1,1],

    |E_B T-E_ideal T| <= mN^2/(2B),
    |E_B T^2-E_ideal T^2| <= mN^4/(2B),
    |Var_B T-Var_ideal T| <= mN^4/(2B)+mN^3/B = O(m/N).

The actual mean is still positive, since every proper prime contributes one and m is even. It follows that

    Var_B(T)/(E_B T)^2 = Omega(sqrt(N)/log N).

For r independent full readings, the literal sample mean has relative MSE exactly this ratio divided by r. Relative MSE at most eta^2 therefore needs r=Omega(sqrt(N)/(eta^2 log N)) in this model. This is neither a fixed-confidence lower bound nor an assertion about all estimators, all source laws, or all arithmetic processing.

## What a complete Gauss conversion actually supplies

Write W=2^nu w with w odd and define G(c,w)=sum_{x mod w}exp(2pi i c x^2/w). For odd c, quadratic reciprocity and the complete Gauss evaluation give

    Jacobi(W,c)=(2/c)^nu (-1)^(((w-1)/2)((c-1)/2))
                 1{gcd(c,w)=1} G(c,w)/(epsilon_w sqrt(w)),

where epsilon_w is 1 or i according as w is 1 or 3 modulo 4. The formula includes squareful odd w. If g=gcd(c,w), then G(c,w)=gG(c/g,w/g); without the mask the normalized magnitude is sqrt(g), while the Jacobi value is zero on nonunits. These classical complete-sum identities are stated in [Bringmann--Kane, Lemma 2.6](https://arxiv.org/pdf/2109.14793v1#page=6).

The 2-part cannot be ignored on the actual progression law: exactly one quarter of W=1+Nz are 2 modulo 4, and G(1,W)=0 for such moduli. A primitive-character Fourier transform also differs from a quadratic-phase sum: at an odd prime-square modulus p^2, the additive transform of Jacobi(x,p^2) at frequency one is zero, whereas G(1,p^2)=p.

The corrected formula is an efficient pointwise computation. It does not price the candidate interval sum. Expanding and interchanging the sums leaves the phase c x^2/w and the unit/eligibility masks. The phase is quadratic with c fixed and linear with x fixed, but fast evaluation of either individual slice does not give the total two-variable computation. No general impossibility is inferred from this missing step.

## Short records make the first quotient layer cheap, with a new statistical obligation

For a different proposed law take 0<=z_i<=Z and W_i=1+Nz_i, with candidates c in a fixed band [aN,bN]. Put K=floor((Z+1/N)/a). Each first quotient q_i(c)=floor(W_i/c) lies in [0,K]. For 1<=q<=K,

    q_i(c)>=q iff c < floor(W_i/q)+1.

Sort and deduplicate these integer boundaries and the band endpoints. There are at most mK+1 quotient cells, constructible with m(Z+1)poly(m,log N+log(Z+1)) bit work. Thus Z=exp(O(Q_N)) prices this first layer at quarter scale. It does not bound the number or work of all later Euclidean states, nor does it by itself finish evaluating a Jacobi symbol on a cell.

Under the original uniform law with 16N<=B<32N, the event that every record lies in this shorter range has probability exactly ((Z+1)/B)^m, once Z+1<=B. At the proposed Z this is exp(-Theta((log N)^2)); rejection to enforce it has not preserved the target cost. Direct short-range sampling is cheap, but for any coprime candidate c>Z+1 its residue law is uniform on Z+1 distinct classes, at total variation exactly 1-(Z+1)/c from uniform modulo c. The old 9/16 false-candidate argument cannot simply be reused. This comparison does not prove that the short sampler fails: it identifies the new short affine-character bound and full-depth processing bound that would both have to be proved.

The paid broad-band prefactor, the actual-law variance, the corrected Gauss representation, and the first quotient partition concern distinct operations. None supplies the missing all-input fine-scale aggregate at L_N[1/4,O(1)] cost.
