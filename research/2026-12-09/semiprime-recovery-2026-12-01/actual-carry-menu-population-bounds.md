# Population bounds for actual multiplication-carry menus

The [integral carry-polynomial receiver](integral-carry-polynomials-and-proper-divisors.md) works if a searched carry vector is the ordinary carry vector of a proper factor pair. An all-input extension of its sparse-support or few-change promise is impossible: only a vanishing fraction of balanced semiprimes have these properties. A similar bound holds even when the base is selected from a quarter-size range and the globally defined carry menus together have quarter-size cardinality.

Here Q_N=(log N)^(1/4)(log log N)^(3/4) for sufficiently large N. These are bounds on matching ACTUAL multiplication carries. A candidate polynomial that is not the digit-polynomial product of any proper factor pair may nevertheless expose a divisor. The bounds below do not limit all such successful specializations, arbitrary input-dependent constructions, or all factorization algorithms.

## One fixed binary carry vector

Let x,y be odd m-bit positive integers, m>=3. Write their binary digits x_i,y_i for0<=i<m, with x_0=y_0=x_(m-1)=y_(m-1)=1. Let t_j=sum_(a+b=j)x_a y_b and let gamma_0,...,gamma_(2m) be their ordinary carries, so gamma_0=gamma_(2m)=0 and

    gamma_(j+1)=floor((t_j+gamma_j)/2).

Fix a complete carry vector. After choosing all operand digits below j, for1<=j<=m-2 the next raw column is

    t_j=x_j+y_j+h_j,

where h_j is known from the earlier digits. A prescribed gamma_(j+1) permits at most three of the four choices of (x_j,y_j). Indeed, their sums0,1,2 have multiplicities1,2,1, while an interval for one floor value includes at most two adjacent sums. The endpoint operand bits are fixed; all later columns can only reject an already chosen pair. Hence

    number of ordered pairs realizing one fixed vector <=3^(m-2).     (1)

The product's bits are not fixed in this counting argument. It counts pairs across the entire m-bit band, making it suitable for a population bound.

Let A_m be any family of complete binary carry vectors fixed for this size band. By a union bound, at most |A_m|3^(m-2) odd m-bit pairs realize a member. The [prime number theorem](https://dlmf.nist.gov/27.2.E3) gives Theta(2^m/m) primes in [2^(m-1),2^m), and hence Theta(4^m/m^2) distinct unordered pairs. The map from an unordered prime pair to its semiprime is injective. Thus the covered fraction of those balanced semiprimes is at most

    O(m^2)|A_m|(3/4)^m.                                  (2)

Every carry lies in0,...,m, by induction from t_j<=m. Starting from zero, vectors with at most kappa changes between adjacent positions number at most

    sum_(i<=kappa) binom(2m,i)(m+1)^i.

This deliberately overcounts invalid endpoints and repeated values. If kappa log(m+1)=o(m), its logarithm is o(m), so (2) becomes exp(-m log(4/3)+o(m)). In particular this applies to the saved quarter-budget bound kappa=O(Q_N/log log N). Padding both factors to the input bit length only appends zero carries, so it does not evade the conclusion.

For sparse support there is a stronger bound. Summing the carry equations gives

    sum_j gamma_j=wt_2(x)wt_2(y)-wt_2(xy).

If at most kappa carries are nonzero, the left side is at most m kappa, whereas wt_2(xy)<=2m. Therefore one operand has Hamming weight at most sqrt(m kappa+2m). For kappa=o(m), this is o(m). There are only2^o(m) binary strings of such weight: the elementary binomial bound gives sum_(j<=epsilon m)binom(m,j)<=2^(m h_2(epsilon)) for epsilon<=1/2, and h_2(epsilon)->0. Counting the other operand freely and dividing by the prime-pair population proves a covered fraction at most2^(-m+o(m)). No distribution theorem for prime digits is used.

For distinct semiprimes, swapping the two prime factors does not change their multiplication carries, and there is no different proper factor pair. Consequently these population bounds rule out an all-input extension of these ACTUAL-carry sparsity promises. The earlier receiver was explicitly conditional and is not contradicted.

## A fixed carry vector in any small base

Now let b>=2 and pad x,y in the same binary band to d_b=ceil(m/log_2 b) base-b digits. Assume their low digits a=x_0 and c=y_0 are nonzero. This holds for the prime pairs under consideration whenever b<2^(m-1). Fix those low digits and a complete ordinary base-b carry vector. At each column1<=j<d_b, earlier digits leave

    t_j=a y_j+c x_j+h_j.

The prescribed next carry puts a y_j+c x_j in an interval of b consecutive integers. If max(a,c)>=2, fix the other digit; there are at most ceil(b/2) choices for the digit with coefficient at least two, hence at most b ceil(b/2) pairs. If a=c=1, the triangular distribution of the sum of two digits gives at most

    K_b=ceil(3b^2/4)

pairs in any such interval. The latter bound also dominates b ceil(b/2). For even b, K_b/b^2=3/4; for odd b it is3/4+1/(4b^2), whose largest value for b>=2 is7/9 at b=3. Set theta=7/9.

Allowing every padded leading digit to vary only enlarges the count. Summing over the at most(b-1)^2 nonzero low-digit pairs, a fixed carry vector has at most

    (b-1)^2 K_b^(d_b-1)
      <=b^(2d_b) theta^(d_b-1)
      <=b^2 4^m theta^(d_b-1)                             (3)

realizations. The columns at or beyond d_b impose further constraints but introduce no new operand digits, so they can only decrease this bound. No primality or independence assertion is used in deriving (3).

## Choosing the base does not rescue a globally small menu

For each size band let M_b be a family of complete base-b carry vectors, globally defined for that band. Allow all integer bases2<=b<=B_max, with B_max>=2, and put M_tot=sum_b |M_b|. The choice of base or vector may depend on N, but must select from this global union. For B_max<2^(m-1), (3) and the prime number theorem give covered fraction at most

    O(m^2) M_tot B_max^2
      exp(-log(9/7)[m log 2/log B_max-1]).                 (4)

Take Q_m=m^(1/4)(log m)^(3/4). If log B_max<=C Q_m and log M_tot<=C'Q_m for fixed constants, then (4) is

    exp(-Omega_C(m/Q_m)+O((C+C')Q_m+log m))
      =exp(-Omega_(C,C')(m/Q_m)).                         (5)

Both B_max<2^(m-1) and the final domination hold for all sufficiently large m. Since log N is Theta(m) on this semiprime band, Q_N=Theta(Q_m). Thus choosing any base from this entire target-size range still leaves almost every balanced semiprime outside these globally priced ACTUAL-carry menus.

For a concrete few-change family, ordinary base-b carries lie in0,...,d_b(b-1): the raw column is at most d_b(b-1)^2, and induction through division by b proves that bound. Its menu size is at most

    sum_(i<=kappa_b) binom(2d_b,i)(d_b(b-1)+1)^i.

Whenever the sum of these cardinalities over the permitted bases is exp(O(Q_m)), it meets (5). This includes input-dependent selection within those families. A claim that each individual N has a short separately generated menu does not bound the global union and is not covered. A short description of one carry vector is likewise different from a globally bounded menu of vectors.

## Consequence for the remaining research target

The useful specialization problem in [the parametric note](parametric-carry-polynomials-and-specialization.md) remains distinct. The polynomial D(U)+(b-U)C(U) can have a divisor-revealing irreducible factor even when C is not the ordinary carry polynomial of any factor pair. Nothing above bounds the frequency of those nonactual useful lifts. For a concrete distinction, take N=21 and D(U)=1+U^2+U^4. The bounded nonnegative candidate C(U)=U gives

    D(U)+(2-U)C(U)=1+2U+U^4
      =(U+1)(U^3-U^2+U+1).

The two factors evaluate to3 and7 at U=2. But the actual binary multiplication of3 and7 has carry polynomial U+U^2+U^3. Thus a one-support candidate in the stated type of menu can succeed without matching the actual carries. This small identity illustrates the scope distinction, not a frequency estimate. Nor does the population argument constrain a charged N-dependent method that generates a different family using additional arithmetic structure.

The new result eliminates an all-input justification based only on generic sparsity of the actual carries in a globally enumerated target-size family, even after small-base selection. To retain this route one must prove a different source theorem: a paid input-dependent construction, a useful-specialization frequency bound that includes nonactual lifts, or another representation with a complete expected-work argument. No such theorem, and no all-input L_N[1/4,O(1)] factorization bound, is established here.
