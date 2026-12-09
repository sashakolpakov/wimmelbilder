# Affine singular series for quaternion kernel shells

9 December 2026. Reviewed publication source. This acquires the arithmetic singular series of an actual shifted kernel sphere. It does not supply the number of its real integral points, a normalized draw, or a draw after the certified-core predicate. No arithmetic experiment was used.

Let K be an integral (d+4)-by-d matrix whose columns form a basis of a saturated lattice in Z^(d+4), with d>=12. Let z0 be integral, let M be an integer, and put

    G=K^tK, l=K^tz0, c=|z0|^2-M,
    F(v)=v^tGv+2l^tv+c=|z0+Kv|^2-M.                 (1)

All inputs are written in binary. Define

    R_F(p^a)=#{v modp^a:F(v)=0 modp^a},
    sigma_p(F)=lim_(a->infinity) p^(-a(d-1))R_F(p^a),
    S(F)=product_p sigma_p(F), kappa=(d-6)/2.          (2)

There is a deterministic algorithm which detects the zero case and otherwise approximates S(F) with both absolute and relative error at most2^(-b), in

    max(4,2^ceil(2(b+12)/(d-8)))
        times poly(d,b,total input bit length)         (3)

bit operations. No prime factorization of detG, M, c, or a denominator of the affine center is used. In the nonzero case

    1/2<S(F)<3.                                       (4)

The zero case is exactly: every diagonal entry of G is even and c is odd. In particular a supplied integral point on the affine sphere rules it out.

The homogeneous predecessor is [singular-series-of-saturated-quaternion-kernels.md](singular-series-of-saturated-quaternion-kernels.md), 10604 bytes, SHA256 `e432febb02b56db7b5c2768ab5185674c7ccbfa93b6225f895a5ee560020175d`. We reuse its saturated-rank and Gauss estimates, and give the new affine counting reduction explicitly. The primary algorithm is Dubey--Holenstein, [Sampling a Uniform Random Solution of a Quadratic Equation Modulo p^k](https://arxiv.org/pdf/1404.0281), version2, Theorem24. It counts representations by any supplied integral quadratic form, including degenerate forms and target zero, in polynomial dimension, exponent, and prime bit length. Its composite-modulus theorem requires the factorization of that modulus; no such use occurs here.

## 1. The affine conductor bounds

Saturation implies rank(G modp)>=d-4 for every prime: the reduction of the column span of K has dimensiond inside the nondegenerate dot-product space of dimensiond+4, so its radical has dimension at most4. Write

    A_(p,j)=p^(-jd) sum_(t modp^j, p not divide t)
                    sum_(v modp^j) e_(p^j)(tF(v)).    (5)

Exact character orthogonality gives

    p^(-a(d-1)) R_F(p^a)=1+sum_(1<=j<=a) A_(p,j).     (6)

For odd p, diagonalize a unimodular block of size at leastd-4. Completing squares in that block shows that arbitrary linear coefficients leave its Gaussian modulus unchanged. Thus the predecessor's bound remains

    |A_(p,j)|<=p^(-j kappa),
    |sigma_p(F)-1|<=p^(-kappa)/(1-p^(-kappa)).         (7)

At2, differencing the inner sum removes c and leaves the linear part only as a phase of modulusone. The same kernel bound for2G therefore gives

    |A_(2,j)|<=2^(-(j-1)kappa), j>=2.                 (8)

Since the linear coefficients in(1) are even, modulo2 we have F(v)=sum_i G_ii v_i+c. Consequently A_(2,1)=0 if some G_ii is odd; otherwise A_(2,1)=(-1)^c. If all G_ii are even and c is odd, no solution exists at any2-power and sigma_2=0 exactly. In every other case, (8) and kappa>=3 give

    6/7<=sigma_2(F)<=15/7.                            (9)

The odd-prime product lies between exp(-1/10) and exp(1/10), exactly as in the predecessor: the sum of the absolute logarithms is bounded using (7) and the integer tail of sum_(n>=3)n^(-3). This proves (4), absolute convergence, and the exact zero criterion. There is no unpriced singular-series lower bound.

## 2. Two homogeneous counts give each affine count

Define integral symmetric matrices of dimensiond+1 by the homogeneous forms

    Q(v,t)=v^tGv+2t l^tv+c t^2,
    Q_p(v,t)=Q(v,pt).                                 (10)

Let R(Q,0;p^a) denote the number of all vectors (v,t) modulo p^a with Q(v,t)=0. Then

    R_F(p^a)=
      [R(Q,0;p^a)-R(Q_p,0;p^a)/p]/phi(p^a).           (11)

Indeed, on each unit t, the bijection v=t w turns Q(v,t)=0 into F(w)=0; all phi(p^a) unit fibers have the same cardinality. The map (v,t) to(v,pt) has exactlyp preimages for every pair with last coordinate divisiblep. Hence R(Q_p,0;p^a)/p is precisely the contribution of nonunit t. This proves(11), including p=2 and a=1. Every displayed division is exact.

Apply Dubey--Holenstein Theorem24 twice. Its stated ring-operation bound is O((d+1)^(1+omega) log a+(d+1)a^3+(d+1)logp). The returned counts have at most(d+1)a log2p+1 bits, so its integer operations and the exact divisions in(11) have polynomial bit cost. This argument does not assume a prescribed-coordinate extension of that theorem and does not enumerate the p^a possible unit values of t.

## 3. Precision without an affine stabilization assumption

No analogue of the homogeneous Euler-identity stabilization guard is needed. Equations(7)--(8) give direct certified tails:

    |sigma_p-p^(-a(d-1))R_F(p^a)|
      <=p^(-(a+1)kappa)/(1-p^(-kappa)), p odd;
    |sigma_2-2^(-a(d-1))R_F(2^a)|
      <=2^(-a kappa)/(1-2^(-kappa)), a>=1.             (12)

After the exact parity test, choose Y=max(4,2^ceil(2(b+12)/(d-8))) and sieve primes throughY. Put B_Y=ceil(log2Y) and take one common exponent

    a=ceil((b+B_Y+20)/kappa)+2.                       (13)

All constants can be chosen with integer comparisons, or one may round kappa down in(13) without changing(3). Compute the normalized finite counts in(12) exactly for these primes. Their individual error is smaller than2^(-b-B_Y-19); since each true local factor is bounded below by6/7, they are positive and the total logarithmic error from replacing the local factors is less than2^(-b-14).

For omitted primes, the predecessor's estimate gives

    sum_(p>Y)|log sigma_p(F)|
      <=2/(kappa-1) Y^(1-kappa)<=2^(-b-11).            (14)

Multiplication of the finite rational factors therefore yields the stated absolute and relative accuracy, with ample room for final rounding to b+2 fractional bits. A balanced product tree has total integer length bounded by Y times a polynomial in d,a,logY; fast integer arithmetic gives(3). The conductor exponent is polynomial in the requested bit precision even when the target norm or affine center has high prime valuations.

## 4. The actual large-denominator reverse fiber

For the quaternion map A_U:z to H(z,U), let U!=0 be integral and S=|U|^2. Then A_U A_U^t=S I4. Suppose z0 is a supplied integral solution of A_U z=-D a0, and K spans its saturated integer kernel. The reverse sphere is exactly(1) with M=3D^2. Thus (3) acquires its shifted arithmetic factor. It does not test a further predicate depending on z.

There is also an exact useful reduction to a homogeneous congruence problem. Write

    z_*=-D A_U^t a0/S,
    y=S(z-z_*)=S z+D A_U^t a0,
    T=S D^2(3S-|a0|^2).                              (15)

Then y belongs to ker_Z A_U, lies in the one coset y0+S ker_Z A_U, and has squared normT. Conversely these conditions recover exactly the integral affine sphere by z=(y-D A_U^ta0)/S. The centered squared radius is D^2(3S-|a0|^2)/S. It is zero, or at leastD^2/N when S<=N. In the zero case the affine real sphere is a singleton and a supplied witness identifies it; the positive-radius case is the one needing a new normalized supplier.

Sardari's primary [Optimal Strong Approximation for Quadratic Forms](https://arxiv.org/pdf/1510.00462), version4, Theorem1.6, gives a lower-count asymptotic in prescribed congruence classes for a FIXED quadratic form and fixed real compact set. Applied formally to the kernel form, its scale parameter isT and its modulus isS; the displayed exponent suggests T much larger than S^(4+epsilon) in dimension at least5. The published uniformity is not a bit-complexity theorem in the changing kernel form or rank, and it is not a normalized sampler. The elementary reduction(15) does not supply those missing contracts. In particular, a certified-core restriction lambda_1(L_z*)>=rho must still be included in the actual reverse law unless a separate rejection argument is paid. No all-input factoring conclusion follows here.

Review receipt: the complete 8331-byte draft, SHA256 `af79cee3644f94715bcb879aabfb28606c01511ccaa0f1e60b9b229d7f5f1566`, passed author, ROOT, and independent structured-frame whole-file reviews. The independent reader reopened the cited Dubey--Holenstein and Sardari primary theorem statements. Only publication status and this receipt differ from those reviewed bytes.
