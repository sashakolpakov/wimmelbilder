# Sharp Gaussian center moments and same-word prime-agreement sums

This memo preserves the companion's sharp-star observation with a continuum error bound, and prices its actual arithmetic endpoint. It supplies a reduction to one-word moments, not an acquired quarter-cost contraction. The target remains all-input classical factorization in exp(O(Q_N)), where Q_N=(log N)^(1/4)(log log N)^(3/4). No target computations are used.

Let N>1 be odd, L its bit length, and let D be a finite subset of the integer operand rectangle [1,N]^2, possibly with one supplied first-coordinate AP and MSB prefix intervals. Every word is one physical pair z=(x,y); V>=1 is a known upper bound on |D|; an empty domain returns zero. A proper-word version uses [2,N-1]^2. All diagonal identities below also hold on other finite integer domains; the concrete subset supplier uses the stated rectangle/AP guards.

## The exact center integral and its diagonal approximation

Take real a_z with |a_z|<=1 and let S(theta)=sum_(z in D) a_z exp(-T||z-theta||^2), T>0. For an integer k>=1, finite expansion and the elementary two-dimensional Gaussian integral give
\[
 {kT\over\pi}\int_{\mathbb R^2}S(\theta)^k\,d\theta
 =\sum_{z_1,\ldots,z_k\in D}\prod_i a_{z_i}\,
   \exp\{-T[\sum_i\|z_i\|^2-\|\sum_i z_i\|^2/k]\}.
 \tag{1}
\]
The bracket is (1/k) sum_(i<j)||z_i-z_j||^2. Its rank-two coupling does not reduce the number of physical word choices. Its zero set is exactly the diagonal z_1=...=z_k.

There is a bound without V^k. For any tuple let v=sum_i||z_i-zbar||^2. Averaging sum_j||z_j-z_i||^2 over its k possible anchors gives 2v, so some anchor has this sum at most 2v. Consequently the absolute sum of all off-diagonal terms in (1) is at most
\[
 kV\{\Theta(T/2)^{k-1}-1\},\qquad
 \Theta(u)=\sum_{h\in\mathbb Z^2}e^{-u\|h\|^2}.
 \tag{2}
\]
Indeed assign each tuple one qualifying anchor, then bound by the sum over all k anchors and all integer displacements; the all-zero displacement tuple is removed. For u>=1, summing n^2>=1+3(n-1) for n>=1 gives Theta(u)-1<=16e^-u. If T>=max(2,2log(16k)), (2) is at most 32Vk^2e^(-T/2). For k=1 the error is exactly zero.

A polynomial mark need not be raised to the kth power. If a marked first copy replaces S^k by S_w S^(k-1), where S_w=sum_z w(z)a_z exp(-T||z-theta||^2) and |w|<=H, its diagonal is sum_z w(z)a_z^k and (2) is multiplied by H. Two useful purely continuum forms are
\[
 \begin{split}
 {kT\over\pi}\int\theta_x S(\theta)^k\,d\theta
   &\simeq\sum_z x a_z^k,\\
 {kT\over\pi}\int\left(\theta_x^2-{1\over2kT}\right)S(\theta)^k\,d\theta
   &\simeq\sum_z x^2a_z^k.
 \end{split}\tag{3}
\]
Here the integral of a tuple has mean zbar_x and variance 1/(2kT). Thus its marked coefficient is zbar_x or zbar_x^2 exactly; its diagonal is the displayed sum. Their errors are bounded by 32HVk^2e^(-T/2), with H=N or N^2, respectively. This is an absolute error, including cancellation of signed a_z.

## Actual panel scores and an optimized centered power

Supply t>=4L distinct primes and test their gcds with N. A prime equal to N resolves that prime input; any proper gcd splits the input. On the unresolved branch all panel primes are units modulo N. Let Z(z) count the primes for which xy=N modulo p, and put
\[
 \beta={2L\over t},\qquad
 a_z={Z(z)/t-\beta/2\over1-\beta/2},\qquad
 \rho={\beta\over2-\beta}={L\over t-L}<1.
 \tag{4}
\]
Every true word has a_z=1. A nonzero residual has absolute value below N^2<2^(2L), so it has fewer than 2L distinct prime divisors; every false word satisfies |a_z|<=rho. Among affine scores (Z/t-tau)/(1-tau) with 0<=tau<=beta, tau=beta/2 minimizes the worst absolute false value on the whole interval 0<=Z/t<=beta: the maximum of tau and beta-tau, divided by 1-tau, decreases up to this midpoint and increases afterward. This is optimal centering for this power family, not an optimality claim for all polynomial filters or the actual score distribution.

Choose integers k,T with
\[
 k\ge{\log(32HV)\over\log(1/\rho)},\qquad
 T\ge\max\{2,2\log(16k),2\log(1024HVk^2)\}.
 \tag{5}
\]
Take k>=1, and round T upward. The false one-word weighted contribution has absolute value <=HV rho^k<=1/32, and the off-diagonal integral error is <=1/32. Hence the corresponding normalized marked integral differs by at most 1/16 from the exact true weighted sum. No odd-k restriction is needed for this centered count approximation. If instead one retains the false-nonpositive score Z/t-beta, an odd power is available with the larger false/true ratio beta/(1-beta), when beta<1/2.

On the full [1,N]^2 rectangle, the x-marked true sum is sigma(N), including the two trivial pairs; the x^2-marked sum is sigma_2(N). The first of these suffices: an acquired normalized integral to additive 1/4 would round to sigma(N), and the established Bach--Miller--Shallit receiver then gives randomized expected polynomial-bit complete factorization. See [the one-global weighted-sum receiver](one-global-weighted-binary-power-sum-and-factorization.md). This is a conditional scalar receiver, not a claim that this new integral is supplied. On the proper rectangle, the unmarked integral gives the proper pair count. The same uniform constants for every prefix, followed by rounded count descent, recover a verified pair from a nonempty prefix. Prefix contraction is an additional source interface; a lone unweighted global count is not asserted to supply it. A supplied AP only counts the pairs in that AP; no all-input AP occupancy is presumed.

For V<=N^2 and H<=N^2, (5) uses k=O(1+L/log(t/L)) uniformly for t>=4L, and T=O(L+log k). All constants can instead be selected by exact rational inequalities and certified logarithms. Coefficient bit lengths of a_z^k are polynomial in k, L and log t. The normalization kT/pi and the correction in (3) need only polynomial guard precision. A source for the unnormalized integral would need absolute error pi/(4kT), not a relative error in a possibly canceled integral. Writing S and evaluating it at one center are already paid by the fine Gaussian/panel sources; this does not price its center integral or its kth power.

## The one-word supplier, with every subset charged

Let A_J(w) be the weighted count of words in D passing all primes in J, including J empty. For any polynomial P(Z) of degree k, its Newton expansion gives
\[
 \sum_{z\in D}w(z)P(Z(z))
 =\sum_{j=0}^k\Delta^jP(0)
       \sum_{\substack{J\subseteq[t]\\|J|=j}}A_J(w).
 \tag{6}
\]
Use j<=min(k,t). This follows from binom(Z,j)=sum_(|J|=j) product_(p in J)1_(p passes). Powers, Chebyshev polynomials, and exact falling-factorial annihilators all use this same supplied subset interface. Their coefficient construction and conversions take polynomial work in the numerical degree and rational heights. A smaller degree improves (6), but naming a polynomial does not acquire its subset sums. The existing [implicit-Gram moment compiler](implicit-gram-mixing-and-prime-agreement-moments.md), equations (6)--(8), already identifies this same-word interface; no trace proof is repeated here.

There is a concrete improvement over its general finite-state invoice for the present rectangle. Put M_J=product_(p in J)p. Because gcd(N,M_J)=1, enumerate the phi(M_J) unit x residues u; the matching y residue is N/u modulo M_J. Intersect the x class with the supplied physical AP using generalized CRT, and intersect both classes with the physical intervals. Each remaining set is a Cartesian product of APs. Exact counts and x or x^2 weighted counts follow from Faulhaber formulas in polynomial bit work. General fixed numerical-degree polynomial marks are handled by expanding their monomials. Empty intersections cost only the CRT test. Prefix intervals and a panel prime equal to the AP modulus cause no difficulty; compatible noncoprime CRT is used.

Thus, if P_max bounds the panel primes, an actual deterministic invoice for (6) is
\[
 \operatorname{poly}(L,k,\log P_{\max},\log t,
          \text{AP bits},\text{mark bits},\text{numerical mark degree})
 \sum_{j=0}^{\min(k,t)}\binom tj P_{\max}^{\,j}.
 \tag{7}
\]
The numerical class inventory is included. The general path-counter supplier in the linked note uses P_max^(2j) instead; (7) exploits this raw rectangle. Both are upper bounds for particular algorithms, not complexity lower bounds. At log t,log P_max=O(Q_N) and k on the scale L/log(t/L), (7) does not give exp(O(Q_N)); the product of degree and log panel size is at least on the scale L. One can always scan the actual x sites instead, but that also has numerical operand cost.

If one chosen M_J>N^2, passing that single combined congruence on this rectangle is exactly xy=N. This is a useful separation identity, but it makes A_J a divisor-pair sum rather than making that large-modulus count inexpensive. The same caution applies to the complete panel. In contrast, on a Cartesian box containing an integer number of *full* periods of the entire panel product, the unmarked Z law factors by CRT: its probability generating polynomial is product_p[1-q_p+q_p u], q_p=(p-1)/p^2. Its first k moments are acquired by O(tk) truncated-series work. The actual N-sized box need not contain even one such period, and no boundary-discrepancy price follows from that special case.

## Why the rank-two and short-GF rewritings do not close the invoice

Equation (1) is a valid k-copy quadratic Gaussian sum, but the domain retains all k physical word choices and all their actual modular tests. Introducing a two-dimensional mean field undoes the Gaussian integration and returns S(theta)^k. Grouping by sum_i z_i requires the signed k-fold convolution of the marked word distribution; neither writing its formal convolution power nor making its aggregate coordinate two-dimensional acquires those coefficients. The direct growing-dimension lattice machinery prices the extra variables and guards, not merely the rank of the coupling. For a written ordinary polynomial score, the sharp diagonal is an ordinary polynomial moment of numerical degree k times its degree, so the fixed-dimensional marked source does acquire it. The prime-agreement score is not supplied in that form. No lower bound for alternative contractions is asserted.

A precise short-GF formulation is also available. Each prime test on the rectangle is a sum of O(p) Cartesian-AP generating functions with two denominator binomials; their rational linear combination has coefficient a_z at z. The desired unmarked one-word power is its kth coefficientwise (Hadamard) power, evaluated at (1,1). Marks use the usual Euler derivatives. In the primary Barvinok--Woods algorithm, Lemma 3.4, printed pp.966--967, fixes the number s of denominator binomials, constructs one Hadamard product through a 2s-dimensional polyhedron, and outputs at most 2s binomials per denominator. Theorem 3.6 expands the pairs of input summands. Corollary 3.7, p.968, explicitly fixes both the number of sets and the denominator index. These statements do not supply a uniform polynomial-in-k construction of this repeated power; repeated calls must charge their growing descriptions and indices. [Barvinok--Woods, *Short rational generating functions for lattice point problems*](https://www2.oberlin.edu/faculty/kwoods/research/gf-jams.pdf#page=10)

The inspected sibling integrated-pivot theorem requires a written additive physical tree, affordable shifts and a verified residual/near-subspace bound. It does not acquire that representation for the multiplication panel here. [Integrated phase pivots](../../morerumor/INTEGRATED_PHASE_PIVOTS.md) The remaining concrete operation is a fine sum of a low-degree polynomial in the *actual same-word agreement count*, on the raw physical rectangle/AP, without paying the subset/modulus inventory in (7). Sharp center integration reduces to this operation; it has not acquired it.
