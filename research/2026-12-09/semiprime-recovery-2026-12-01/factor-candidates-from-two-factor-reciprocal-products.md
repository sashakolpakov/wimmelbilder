# Endpoint candidates from signed products of two positive affine reciprocals

Fix a complete integer cofactor progression Y_j=Y_0+s j, 0<=j<n, s>0, and any finite proper row-operand set X. There is one word per Cartesian pair. All candidate operands, progression endpoints and legality/readout checks are written and paid. Consider

    g_X(Y)=sum_{i=1}^k P_{i,X}(Y)/[A_{i,X}(Y)^{a_i(X)} B_{i,X}(Y)^{b_i(X)}]. (1)

Here k>=1, each real affine A_i,B_i is strictly positive on the WHOLE real cofactor interval, P_i has ordinary scalar degree at most d and arbitrary complex coefficients, and a_i,b_i are positive integers. All data may depend on X. Constant affine factors are allowed. There is no exponent magnitude, spread, common-total or coefficient-height bound. For constant numerators, positive REAL powers are allowed too.

Define r(v)=4v+1, Z(v)=2^{r(v)(r(v)-1)/2}4^{r(v)}, E(v)=8[Z(v)+1]^3, and K=3k(d+1). At site j_* put delta=min(j_*,n-1-j_*). Then

    |g_X(Y_{j_*})|^2 <= min{1,E(K)/(delta+1)} sum_j |g_X(Y_j)|^2. (2)

For d=0 one can use E(k). Consequently a positive total squared mass with true-product fraction at least a supplied rational 0<eta<=1 forces a true cofactor among the first or last ceil(E(K)/eta) sites. Scan their union and verify proper division and original domain membership. This costs at most min(n,2ceil(E(K)/eta)) tests, polynomial operand/domain bit work per test, plus ordinary input-reading cost. The budget is 2^{O(k^2(d+1)^2)}/eta, independent of numerical powers. It is a structural candidate theorem, not an all-input visibility theorem or a Gram evaluator.

Two stronger subcases below have polynomial budgets: two signed products with arbitrary factor counts and constant numerators; and any number of two-factor products with common total exponent. This separate note preserves the [frozen single-factor theorem](factor-candidates-from-arbitrary-positive-affine-reciprocal-powers.md).

## Two Gamma factors and their positive densities

Center and scale a symmetric row window, so each normalized factor is 1-lambda x with |lambda|<1 and samples x=j/delta. The case delta=0 is trivial. By [DLMF 5.9.1](https://dlmf.nist.gov/5.9.E1), (1-lambda x)^(-a) is the moment generating function of sign(lambda) times Gamma(shape a,rate 1/|lambda|) when lambda is nonzero. Rates exceed 1, so absolute convergence holds on |x|<=1. Products represent sums of two independent such variables.

For independent U~Gamma(a,alpha), V~Gamma(b,beta), all parameters positive, put c=a+b. On s>0, the density of U+V is

    f_+(s)=alpha^a beta^b/Gamma(c) * s^(c-1) exp(-beta s) M(a,c,(beta-alpha)s). (3)

The positive-half density of U-V is

    f_-(s)=alpha^a beta^b/Gamma(a) * s^(c-1) exp(-alpha s) U(b,c,(alpha+beta)s). (4)

M={}_1F_1 is ORDINARY Kummer M, not regularized bold M; U in (4) is Tricomi's function. Substitute t=s z into the convolution integral for (3), and into integral_0^infinity rho_U(s+t)rho_V(t)dt for (4). The positive integral formulas are [DLMF 13.4.1](https://dlmf.nist.gov/13.4.E1), with M=Gamma(c) times bold M, and [13.4.4](https://dlmf.nist.gov/13.4.E4). Both densities are strictly positive and real analytic on s>0. The negative half of U-V swaps (a,alpha) with (b,beta). Equal rates in (3) are harmless.

Rotate a nonzero center value of a complex signed sum to positive real and take real parts. Evenization is the cosh transform of a real signed folded density H(s), s>0. A same-sign product contributes one density (3); an opposite-sign product contributes two densities (4). Thus H is a signed sum of ell<=2k positive analytic components, and is not identically zero when the center is nonzero. Zero slopes, including constant products, will be handled by limits; no point mass is silently discarded.

## Uniform sign changes by a Pfaffian chain

Kummer's equation is z v''+(c-z)v'-a v=0; see [DLMF 13.2.1](https://dlmf.nist.gov/13.2.E1). Substitution gives

    s f_+''+[(alpha+beta)s+2-a-b] f_+'
            +[alpha beta s+beta(1-a)+alpha(1-b)] f_+=0,
    s f_-''+[(alpha-beta)s+2-a-b] f_-'
            +[-alpha beta s+alpha(1-b)+beta(a-1)] f_-=0.        (5)

Thus every component satisfies f_i''+(A0_i+A1_i/s)f_i'+(B0_i+B1_i/s)f_i=0 for real constants. Its logarithmic derivative is analytic since f_i>0. Set s=exp(t), u=exp(t), R_i(t)=f_i'(exp(t))/f_i(exp(t)), F_i(t)=f_i(exp(t)). Then

    u'=u,
    R_i'=-u R_i^2-A0_i u R_i-A1_i R_i-B0_i u-B1_i,
    F_i'=u R_i F_i.                                          (6)

The ordered chain (u,R_1,...,R_ell,F_1,...,F_ell) is real analytic on ALL of R, triangular, of length r=1+2ell<=4k+1 and differential degree at most 3. H(exp(t)) is a degree-one polynomial in it.

Khovanskii's bound, with a primary self-contained proof in [Lotz--Natarajan, Theorem 1.1, p.1](https://arxiv.org/pdf/2607.29267#page=1), bounds regular zeros in one variable by 2^{r(r-1)/2} beta(alpha+beta)^r for chain length r, differential degree alpha and output degree beta. The all-R hypothesis is met by (6). Take alpha=3,beta=1.

Only sign changes are needed. Given any finite sequence of alternating nonzero values of H(exp(t)), choose a sufficiently small generic epsilon so H(exp(t))-epsilon preserves their signs and has only regular zeros. This is possible because critical points of a nonconstant real-analytic function are countable; the identically constant case is immediate. The intermediate value theorem then gives a regular zero between each adjacent pair. Applying the theorem to this degree-one constant perturbation proves that H has at most Z(k) sign changes, including proposed accumulations at 0 or infinity.

## Sign changes imply discrete energy bounds

We use the following transfer proved fully in the frozen single-factor note. If a signed density H has at most z sign changes and its cosh transform F converges absolutely on [-1,1], and F is the rotated real even part of f with F(0)=|f(0)|, then

    |f(0)|^2 <= min{1,8(z+1)^3/(delta+1)}
                         sum_{j=-delta}^{delta}|f(j/delta)|^2. (7)

The mechanism is a bound, not a density-access oracle. The kernel C(v,t)=cosh(sqrt(vt)) has cardinal interpolation weights at zero bounded by ordinary polynomial cardinal weights. Interpolating 1 at squared sign-change locations gives a residual with sign prod(v_i-v); adding row v=0 reverses the sign on v>0. Integration sandwiches F(0) between sampled forms. Its upper form, when F(0)>0, uses fixed 1<=q<=z+1 and works for every ordered positive sample set. At t_j=(cj/delta)^2, cardinal magnitudes are at most

    2(q!)^2/[(q-j)!(q+j)!] <= 2.

Cauchy--Schwarz and evenization give 2q times the energy at those paired nodes. Average c=1,...,floor(delta/q); each physical offset occurs in at most q products cj, giving 8q^3/(delta+1). When delta<q the trivial point bound suffices. The frozen notes prove total positivity, cardinal comparison and the Schur-polynomial step. Neither sign locations nor weights are computed by the endpoint scan.

Equations (3)-(7) prove (2) with E(k) for constant numerators and positive real powers. Vanishing slopes are replaced by sufficiently small nonzero slopes. Positivity on the WHOLE original compact row interval persists, and every full-row grid value converges. The uniform bound passes to the limit.

## Unrelated ordinary polynomial numerators

Now powers are positive integers. For each term, if one exponent a>d, lower it to a-d>0 and take slope derivatives of orders j=0,...,d. At A=1-lambda x, restoring denominator A^a B^b gives numerators proportional to

    x^j(1-lambda x)^(d-j), 0<=j<=d.

These form a basis of the degree-at-most-d polynomials. Shared d+1 nearby slope nodes approximate the whole numerator on the finite full grid by at most d+1 constant-numerator products. Use the other factor if its exponent exceeds d. Positivity on the original compact interval survives small perturbations.

If neither exponent exceeds d, partial fractions use at most a+b<=2d single-factor positive-power terms, plus a polynomial of degree at most d. Proportional or constant factors only reduce this count. Combine all polynomial parts into one degree-at-most-d polynomial. It is a finite-grid limit of d+1 power-one terms at slopes 0,epsilon,...,d epsilon, because the j-th slope derivative at zero equals j!x^j. A single-factor term is a two-factor term with a constant second factor. The total count is at most

    k max(d+1,2d)+(d+1) <= 3k(d+1)=K.

Apply the constant-numerator bound and pass to the limit. Proof-approximant coefficients may diverge, but values converge at every full-row site and the bound is coefficient-uniform. No partial fractions or derivatives are acquired by the factor algorithm. Integer powers are used in the low-exponent polynomial-division case.

## Stronger subcase: a common total exponent

First take constant numerators and common a_i+b_i=M, with positive real powers. A polynomial bound independent of numerical M follows from the beta identity

    A^(-a)B^(-b)=Gamma(M)/[Gamma(a)Gamma(b)]
       *integral_0^1 u^(a-1)(1-u)^(b-1)[uA+(1-u)B]^(-M)du.    (8)

One derivation applies the defining Gamma integrals to both factors and changes the two positive variables to their sum and their ratio. For normalized A,B the effective slope lies between their slopes. After evenization and folding to absolute slope, there are at most 2k restricted beta pieces C(s-a)^alpha(b-s)^beta on subintervals of a<s<b. A piece crossing zero is split first. Partition positive s at support endpoints, including zero. At most 4k+1 open intervals have fixed active pieces.

On each interval choose an analytically independent active subfamily of size q<=2k. For g_i=(s-a_i)^alpha_i(b_i-s)^beta_i and D_i=(s-a_i)(b_i-s),

    g_i^(ell)/g_i=P_{ell,i}/D_i^ell, deg P_{ell,i}<=ell.

Clear D_i^(j-1) in column i of a j-function Wronskian. Its determinant polynomial has degree at most sum_{ell=0}^{j-1}[2(j-1)-ell]=3j(j-1)/2, and is nonzero by analytic independence; see [Bostan--Dumas, Theorem 1](https://arxiv.org/pdf/1301.6598#page=1). All prefix Wronskians together have at most 3 binom(q+1,3) cuts. The divide-and-differentiate Rolle proof in the frozen note bounds zeros of a nonzero combination on this interval by q[1+3 binom(q+1,3)]-1.

Skip identically zero intervals. Between remaining intervals there is at most one extra transition per boundary or zero gap. Thus sign changes plus one are bounded by

    T(k)=(4k+1)(2k)[1+3 binom(2k+1,3)].                       (9)

The transform kernel is the common even-power kernel C_M(v,t)=sum_{ell>=0}(M)_{2ell}v^ell t^ell/(2ell)!, with rising factorial (M)_r and positive coefficients. On the compact slope support and |x|<=1 the series converges absolutely. Cardinal comparison, residual sandwiches and arithmetic sampling work as above, giving 8T(k)^3/(delta+1), a polynomial O(k^15) budget. Coincident slopes and point masses follow by finite-grid perturbation.

For integer powers and ordinary numerator degree d the budget remains polynomial. If M>2d, every term has an exponent>d, and the jet reduction uses k(d+1) terms, ALL with common total M-d. If M<=2d, partial fractions give at most kM+d+1 single-factor terms including the limiting combined polynomial; apply the frozen single-factor budget 8J(v)^3, J(v)=v[1+binom(v+1,3)]. A valid single budget for both cases is 8T(3k(d+1))^3. The common total is per row and may depend on X.

## Stronger subcase: two signed products with any number of factors

With constant numerators, allow each of two signed terms to be a product of ANY number of positive affine reciprocal factors, with arbitrary positive real powers. Let P>=1 bound the total number of distinct nonconstant normalized affine factors in their union. The center leverage is at most

    min{1,6912 P^3/(delta+1)}.                                (10)

Phase rotation and real parts reduce to real coefficients without increasing sample magnitudes. For same-sign coefficients, a positive sum of products is log-convex and is at least its center value on one side, giving a stronger elementary bound. Otherwise write f=A-B with A(0)>B(0)>0 and divide by A(0), so A(0)=1 and 0<f(0)<=1. Choose the side on which log A is nondecreasing from zero; then A>=1. Put R=log(B/A), so |R(0)|=-log B(0)>=f(0).

On [0,L], L=1/(2P), write R'=Q/D where D is the product of the P distinct normalized factors and deg Q<=P-1. All slopes have absolute value<1, so

    max D/min D <= [(1+1/(2P))/(1-1/(2P))]^P <= 3.

Let M_R=max|R|. Markov's derivative inequality gives Q a fixed-sign half-height interval of length at least L/[4((P-1)^2+1)] (constant Q is immediate). Integrating Q/D there, with variation of R at most 2M_R, yields max|R'|<=48P^2 M_R/L. Hence some interval of length L/(96P^2)=1/(192P^3) has fixed sign and |R|>=M_R/2>=f(0)/2. On it

    |f|=A|1-exp(R)| >= f(0)/3.

For R<0 use 1-exp(-u)>=2u/3 for 0<=u<=1/2 and monotonicity beyond; R>0 is easier. If delta>=384P^3, this interval contains at least delta/(384P^3) physical grid sites, proving (10). Smaller delta is covered by the trivial bound. Constant R follows directly from A>=1. Zero terms, constant products and a zero center are also covered by taking P>=1. This subcase does not assume only two factors per product, and does not claim the same pole-count bound for three or more signed products.

## Paid extraction and scope

Use the displayed uniform budget B for the applicable class. Since XY=N is a matching, averaging conditional row energies implies that some true row has conditional fraction at least eta. Thus its cofactor has delta+1<=B/eta and occurs in the endpoint scan. For each scanned Y divide N, check properness and the recovered X=N/Y against the original row domain and guards. These checks are paid; no enumeration of all X is needed. Empty domains are skipped and n=1 costs one test. Positive mixtures of squared amplitudes with the SAME domain and uniform budget inherit the implication by averaging. Charge all failed candidates and domains.

For rational eta, the exact integer cutoff is computable in polynomial work in log B and input bit length; the main budget has log B=O(k^2(d+1)^2). Gamma/Kummer evaluations, Pfaffian chains, zero isolation, density signs, interpolation weights, partial fractions, proof approximants and Grams are not acquired by this list algorithm. Reading any supplied coefficient descriptions retains its written-size cost.

Ordinary degree in Y is distinct from physical-bit degree. Complete common rows and strict positivity on their entire real intervals are essential. Hash holes, moving clipped supports, non-affine denominator readings, and interior real or complex poles are outside. The main theorem allows at most TWO factors per signed term. The two stronger subcases do not settle arbitrary many factors and signed terms with unrelated totals. A direct Pfaffian zero count for the original amplitude alone would not imply the energy bound: the zero count here concerns its signed transform density, permitting the interpolation sandwich.

For Q_N=(log N)^(1/4)(log log N)^(3/4), the main candidate search is exp(O(Q_N)) if k^2(d+1)^2+log(1/eta)=O(Q_N) and the domain family and verification are acquired within that budget. In particular k(d+1)=O(sqrt(Q_N)) suffices for its parameter part. The stronger subcases have their smaller displayed invoices. None supplies visibility on every N or a new all-input factoring bound. No arithmetic target runs or simulations were used.
