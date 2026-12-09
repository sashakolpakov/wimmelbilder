# Endpoint candidates from arbitrary signed positive-affine reciprocal powers

Fix a complete integer cofactor progression Y_j=Y_0+s j, 0<=j<n, s>0, of proper candidates, and any finite set of proper row operands X. There is one word per Cartesian pair. On each row consider

    g_X(Y) = sum_{i=1}^k P_{i,X}(Y)/(a_i(X)+b_i(X)Y)^{m_i(X)},

with at most k>=1 terms, ordinary scalar numerator degree at most d, arbitrary complex numerator coefficients, and positive integer exponents. Every real affine denominator is strictly positive on the WHOLE real cofactor interval. All coefficients and exponents may depend on X; there is no bound on exponent magnitude or spread.

Define J(v)=v[1+binom(v+1,3)], K=2k(d+1), and B=8J(K)^3. At a site j_* put delta=min(j_*,n-1-j_*). We prove

    |g_X(Y_{j_*})|^2 <= min{1, B/(delta+1)} sum_j |g_X(Y_j)|^2.       (1)

Thus positive total squared mass with true-product fraction at least a supplied rational 0<eta<=1 forces a true cofactor among the first or last min(n,ceil(B/eta)) sites. Scanning their union and testing proper division recovers a factor. The invoice is at most min(n,2ceil(B/eta)) tests, each with polynomial operand/domain bit work. Numerical powers and unknown coefficient heights are not part of this list construction. Reading any supplied coefficient descriptions retains its cost.

This is a structural candidate theorem on the stated complete domain. It supplies neither an all-input visibility guarantee nor an amplitude/Gram evaluator. It preserves the [earlier frozen common-power proof](factor-candidates-from-signed-common-power-reciprocals.md) and removes its exponent-spread parameter by a separate argument.

## Signed Gamma densities have few sign changes

For distinct pairs (alpha_i,beta_i), with alpha_i real and beta_i>0, set u_i(t)=t^{alpha_i} exp(-beta_i t) on t>0. These functions are linearly independent: in a putative identity, take the least beta and then the greatest alpha among that beta, divide by its function, and let t tend to infinity. Its coefficient vanishes, and iteration removes the remaining terms.

For a prefix of j functions, the Wronskian satisfies

    W_j(t) = (prod_{i<=j}u_i(t)) t^{-j(j-1)/2} Q_j(t),
    deg Q_j <= j(j-1)/2.                                      (2)

Indeed u_i^(ell)/u_i=t^{-ell} times a polynomial of degree at most ell; factor this from derivative row ell. Q_j is not the zero polynomial. One justification is the analytic Wronskian criterion: independent analytic germs can be put, by constant linear combinations, into a basis of distinct finite leading Taylor orders, whose Wronskian has nonzero leading coefficient. Independence of the germs follows from analytic continuation and the preceding global independence. These analytic and Taylor-echelon facts are [Bostan--Dumas, Theorem 1, p.1](https://arxiv.org/pdf/1301.6598#page=1) and [Lemma 2, p.3](https://arxiv.org/pdf/1301.6598#page=3). The interval zero count below is proved directly by Rolle induction.

There are consequently at most R_0=sum_{j=1}^k j(j-1)/2=binom(k+1,3) distinct positive zeros among all prefix Wronskians. On each complementary interval, nonvanishing prefix Wronskians imply that any nonzero linear combination has at most k-1 distinct zeros. For completeness, divide by the first function and differentiate. The transformed prefix Wronskians obey

    W((u_2/u_1)',...,(u_j/u_1)') = W(u_1,...,u_j)/u_1^j.

They remain nonzero. Induction and Rolle's theorem give the zero bound. This works on an unbounded open interval by applying Rolle to any finite proposed collection of zeros.

If r<=R_0 cut points occur, a nonzero combination has at most (r+1)(k-1)+r=k(r+1)-1 distinct positive zeros, including the cut points themselves. Its number of sign changes is therefore at most

    J(k)-1 = k[1+binom(k+1,3)]-1.                             (3)

In particular this applies to any signed sum of k Gamma densities. Identical shape/rate pairs are merged first; zero coefficients are discarded. The bound depends on the number of terms, not the numerical shapes or rates.

## Cosh interpolation sandwiches a signed transform

The kernel C(z,t)=cosh(sqrt(z t))=sum_{ell>=0} z^ell t^ell/(2ell)! is strictly totally positive on ordered distinct nonnegative arguments. For any finite minor, Cauchy--Binet expands it into products of generalized Vandermondes with nonnegative coefficients; exponents 0,...,q-1 give a strictly positive term. Polynomial truncation and entrywise convergence prove the assertion for the whole kernel.

We also use the following cardinal comparison, proved in the linked frozen note. Given ordered distinct nonnegative row nodes z_i and positive sample nodes t_j, solve sum_j a_j C(z_i,t_j)=1. Then

    |a_j| <= prod_{ell!=j} t_ell/|t_j-t_ell|.                 (4)

In Cramer's rule replace one sample node by zero. Each generalized Vandermonde is its ordinary Vandermonde times a Schur polynomial with nonnegative coefficients; the zero replacement decreases the latter. All replacement determinants have the same sign. This proves (4), including a row node zero. The frozen note provides the tableau and bialternant references.

Let a nonzero real integrable density H(s), s>0, have exactly v sign changes at sigma_1<...<sigma_v. Assume its cosh transform F(x)=integral H(s)cosh(sx) ds is absolutely convergent at the sample points and at zero. Put z_i=sigma_i^2. Interpolate the constant 1 at these v row nodes with v positive sample nodes. Its residual

    R(z)=1-sum_j a_j C(z,t_j)

has sign prod_i(z_i-z) away from the roots. This follows by appending row z and column t=0 to the interpolation determinant and applying strict total positivity; moving the appended row into its ordered position determines the sign.

Do the same with the additional row node zero and v+1 sample nodes. The extra factor (0-z) reverses the residual sign for z>0. Since H changes sign at precisely the sigma_i, the products H(s)R(s^2) for the two constructions have constant and opposite signs. Integrating proves that F(0) lies between the two sampled linear forms. The orientation of the two bounds depends only on the density signs, not the chosen positive sample nodes. For v=0, take the first form to be zero with residual 1, and the second to interpolate at row node zero; the same conclusion holds.

If F(0)>0, its upper bounding form uses some fixed q in {v,v+1} with q>=1. For every ordered positive sample set it satisfies F(0)<=sum_{j=1}^q a_j F(sqrt(t_j)), with (4). This inequality does not require acquiring the sign-change locations: it will only certify an explicit endpoint list.

## Arbitrary powers with constant numerators

First consider f(x)=sum_{i<=k} c_i(1-lambda_i x)^{-m_i}, with real |lambda_i|<1 and arbitrary positive REAL m_i. When delta=0 use the trivial point-mass bound; assume delta>=1 below. The samples x=ell/delta, |ell|<=delta, come from centering and scaling a symmetric part of the cofactor row. Denominator positivity gives |lambda_i|<1. If f(0)=0 the result is trivial. Otherwise rotate its phase and take real parts, giving f_R(0)=|f(0)|>0 and |f_R(x)|<=|f(x)|. Its even part preserves the center value.

For lambda_i!=0 let beta_i=1/|lambda_i|>1. The defining Gamma integral, after rescaling its variable, gives

    [(1-lambda_i x)^(-m_i)+(1+lambda_i x)^(-m_i)]/2
       = integral_0^infinity cosh(sx) rho_i(s) ds,
    rho_i(s) = beta_i^{m_i} s^{m_i-1} exp(-beta_i s)/Gamma(m_i).

This is [DLMF 5.9.1](https://dlmf.nist.gov/5.9.E1) with mu=1, nu=m_i and z=beta_i plus or minus x; both choices have positive real part.

It converges absolutely for |x|<=1. The even part of f_R is therefore the cosh transform of a real signed sum of at most k Gamma densities. Merge identical pairs. The density is not identically zero because its integral is f_R(0)>0. By (3), it has at most J(k)-1 sign changes. The sandwich supplies a fixed 1<=q<=J(k) and an upper sampled form satisfying (4).

When delta>=q, take each integer c=1,...,T=floor(delta/q), with sample nodes t_j=(cj/delta)^2, 1<=j<=q. The exact ordinary cardinal magnitudes are

    prod_{ell!=j} ell^2/|j^2-ell^2|
       = 2(q!)^2/[(q-j)!(q+j)!] <= 2.

Equation (4), Cauchy--Schwarz and evenization give, at every scale,

    |f(0)|^2 <= 2q sum_{j=1}^q
                   [|f(cj/delta)|^2+|f(-cj/delta)|^2].

Each physical offset occurs in at most q products cj. Averaging over c and using T>=delta/(2q), with S the full row squared norm, proves

    |f(0)|^2 <= (2q^2/T)S <= 4q^3 S/delta
              <= 8J(k)^3 S/(delta+1).                         (5)

If delta<q, including delta=0, the trivial point-mass inequality proves (5). If some lambda_i=0, replace it by arbitrarily small nonzero slopes. Strict positivity on the WHOLE original compact interval persists, and all values on the finite full row grid converge. The uniform bound (5) passes to the limit, avoiding a separate atom-at-zero argument.

Thus (5) holds for arbitrary complex coefficients and positive real exponents, with no spread bound. Density signs, interpolation weights and phase choices are existential proof objects, not subroutines of the candidate algorithm.

## Unrelated polynomial numerators

Return to positive integer exponents and ordinary numerator degree at most d. Centering is affine and preserves this degree. For a nonconstant normalized denominator T=1-lambda x, expand P(x)=sum_{j=0}^d p_j T^j. Then

    P(x)/T^m = sum_{j<m} p_j T^{-(m-j)}
                  + sum_{j>=m} p_j T^{j-m}.                  (6)

The first sum has at most d+1 constant-numerator terms with positive powers. The second is an ordinary polynomial of degree at most d. Constant-denominator terms are also polynomials. Combine all polynomial parts into one polynomial of degree at most d.

This last polynomial is a finite-grid limit of at most d+1 power-one reciprocal terms. Indeed partial_lambda^j(1-lambda x)^{-1} at lambda=0 equals j! x^j. Shared nodes lambda=0,epsilon,...,d epsilon give finite-difference approximations to all derivatives through d using those same d+1 functions. All denominators are positive on the whole original compact interval for sufficiently small epsilon. Coefficients may diverge, but the values converge at every full-row sample and inequality (5) is uniform in those coefficients.

The complete amplitude is therefore a finite-grid limit of sums with at most

    K <= k(d+1)+(d+1) <= 2k(d+1)

constant-numerator arbitrary-positive-power terms. Apply (5) and pass to the limit, giving (1). None of the expansions or finite differences is performed by the factor algorithm. Integer exponents are needed in (6) so that the nonnegative powers are ordinary polynomials. The constant-numerator result itself permits positive real exponents.

## Paid candidate extraction and scope

XY=N is a matching on the proper row/cofactor sets. Weighting conditional row fractions by squared row norms gives a true pair of conditional fraction at least eta. Equation (1) implies delta+1<=B/eta, so its cofactor is among the first or last ceil(B/eta) sites. Scan their union, divide N by every candidate and verify properness. Empty domains are skipped; n=1 needs one test. No row enumeration is needed. All domains and failed attempts are charged. Positive mixtures of these squared masses with the same parameter bounds and common domain inherit the conclusion by weighted averaging.

The receiver reads the progression and supplied bounds k,d,eta^{-1}; it does not evaluate amplitudes, Gamma densities, Wronskians, interpolation coefficients, finite differences or Grams. Those proof objects introduce no unpriced numerical operations. Since J(K)=O(K^4), the candidate count is polynomial in k,d,eta^{-1}, independently of the numerical powers and their spread. Reading coefficient descriptions, if supplied as input, retains its ordinary written-size cost.

The numerator bound is ordinary scalar degree in Y, not degree in physical bits. All comparison sites must be legal. Hash masks, arbitrary holes, non-affine denominator readings and interior poles remain outside this theorem. In particular a residual reciprocal 1/[1+C(XY-N)] generally fails positivity on an occupied broad box. A common cofactor progression, or a fully charged finite family of such domains, is required for the endpoint inventory.

For Q_N=(log N)^{1/4}(log log N)^{3/4}, a domain family acquired in exp(O(Q_N)) work and satisfying log(k+d+1)+log(1/eta)=O(Q_N) has an exp(O(Q_N)) candidate search under the stated visibility premise. No theorem here supplies that premise on every arithmetic input, and no general factoring complexity lower bound is claimed. This proof uses no arithmetic target experiments.
