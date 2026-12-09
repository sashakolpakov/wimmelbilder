# A bounded convolution density and factor recovery

9 December 2026. Reviewed source. A pointwise evaluator of the specific nearly flat density below gives complete all-input factoring with polynomial overhead. It requires only inverse-polynomial absolute accuracy in the input bit length. This is a scalar receiver, not an acquired evaluator. The L[1/4,O(1)] target remains open. No arithmetic experiment was used.

The starting observable is the actual centered-norm high digit in [Centered dual norms](centered-dual-norms-and-projections-of-conic-fourier-intensity.md). We use differences of independent observations at the unit low digit1, retaining the connection to that observable. [Arbitrary supplied low digits](arbitrary-low-dependent-strides-for-exact-centered-norm-tests.md) prices shallow conditional tests for distinct-prime semiprimes; no point evaluator is inferred from that sampler. The spectral identity here holds for every odd input.

## A single coarse scalar

Let n>1 be odd, L=bitlen(n), M=n^2, and e_m(t)=exp(2 pi i t/m). Give U modulo M probabilities |sum_(z^2=1 mod M)e_M(Uz)|^2/(M 2^omega(n)). Condition on [U]_n=1, an event of probability1/n, and write U=1+n j. The ACTUAL centered quadratic norm [U^2]_M has high digit y=[2j]_n. This is also its high-digit law conditional on the observable low norm [U^2]_n=1: multiplying U by a root of one modulo M preserves its probability and U^2 and bijects the root-valued low-U strata. Every root modulo n has a unique root lift modulo M by odd-primary linear lifting. This is a distribution identity, not an algorithm for listing the roots or conditioning the law. The relative-uniform density of the latent j in the low-U=1 stratum is

    w_n(j)=sum_(Z in A_n)2^(-b(Z)) e_M(Ztilde)e_n(jZ).    (1)

A_n consists of CRT addresses taking labels0,+2,-2 at each full prime power of n, and b(Z) counts nonzero labels. Ztilde is the address with the same labels on the corresponding squared prime powers modulo M. Oddness makes the addresses distinct. Formula(1) is the local squared-sign expansion of the cited centered law.

Use normalized convolution (f*g)(j)=n^(-1)sum_t f(t)g(j-t). For two independent conditional observations y_1,y_2, the residue (y_1-y_2)/2 modulo n is j_1-j_2. Its Fourier coefficients are the squared moduli of those in(1), namely4^(-b(Z)); the phases cancel exactly. Set r=ceil(log_4(16L)), a=4^(-r), and let g_n be the density of the sum of r independent such differences. Its Fourier coefficients are a^b(Z) on A_n and zero elsewhere. If Z_p is2 modulo p^e||n and zero at the other prime powers, then

    g_n(t)=product_(p|n)(1+2a cos(2 pi t Z_p/n)).           (2)

All these Fourier coefficients are nonnegative. Since omega(n)<=L and 1/(64L)<a<=1/(16L),

    7/8 <= g_n(t) <= exp(1/8)<8/7,
    sum_(k!=0) ghat_n(k)=g_n(0)-1<1/7.                    (3)

The lower bound follows from Bernoulli's inequality. A singleton address b(Z)=1 has coefficient a; all other nonzero addresses have coefficient at most a^2. When n has at least two distinct prime factors, gcd(Z,n)=n/p^e is proper at every singleton.

The proposed supplier, at EVERY written pair(n,t), returns a dyadic value with

    |gtilde_n(t)-g_n(t)| <= epsilon_L=a/[1000(2L+3)].       (4)

This uses O(log L) fractional bits, t has L bits, and r=O(log L). Its work guarantee must be uniform over written t, not merely an average over uniform t. No exponentially large value or small density normalizer occurs in(3)-(4).

## Reading a frequency interval

For a nonempty interval I of canonical frequencies, of length m, put

    D_I(t)=sum_(k in I)e_n(-kt),
    A_I=sum_(k in I)ghat_n(k)=n^(-1)sum_t g_n(t)D_I(t).    (5)

If s=||t||_n>0, the geometric formula and sin(pi s/n)>=2s/n give |D_I(t)|<=min(m,n/(2s)); D_I(0)=m. Construct an exact envelope v: v(0)=m, and on each dyadic distance bin 2^j<=s<2^(j+1), truncated at (n-1)/2, put v(t)=min(m,n/2^j). There are at most L bins, their counts and rational weights are explicit, and

    |D_I(t)|<=v(t), B_I=n^(-1)sum_t v(t)<=2L+3.           (6)

Choose a bin proportional to its count times v, then a uniform residue there. This samples Q_I(t)=v(t)/(n B_I) in polynomial expected bit work without scanning n sites. The real part of B_I gtilde_n(t)D_I(t)/v(t) is bounded by2B_I and has expectation within B_I epsilon_L<=a/1000 of A_I.

Evaluate D_I/v with certified error a/[1000(2L+3)]. For t!=0 the geometric denominator has modulus at least4/n, so O(L+log L) guard bits suffice; t=0 is exact. This adds only O(a/1000) bias. Standard bounded-variable concentration therefore estimates A_I to a/10 with failure probability delta using O((2L+3)^2 a^(-2)log(1/delta)) independent samples and scalar queries. All arithmetic has polynomial bit cost. The summands may be signed or complex; A_I itself is nonnegative.

## Locating a useful address

Preprocess n by exact primality and perfect-power tests. It remains to split n with at least two distinct prime factors. Start with [1,n), excluding the constant coefficient, and bisect retained intervals to singleton leaves. Estimate each child mass and retain it if its estimate is at least a/2.

When all estimates have error at most a/10, every interval containing a singleton address survives. Every retained interval has true mass at least2a/5. Disjointness and(3) bound the number at any depth by5/(14a). Impose a public cap K=ceil(4/a) on retained intervals per depth, declaring failure if exceeded. This never binds on the accurate event and bounds every run, including inaccurate ones, by2KL interval estimates. Give each estimate conditional failure probability at most1/(16KL); a union bound yields success probability at least7/8 despite adaptive queries.

At a retained singleton leaf k, the coefficient is at least2a/5. Since a<2/5, it can be neither zero nor a^b with b>=2. Thus k has exactly one nonzero CRT label, and gcd(k,n) is proper. Verify every proposed gcd, so even an inaccurate run cannot return a false split. There are singleton addresses for every input prime. Independent restarts therefore split in constant expected runs. Recursing on verified factors completes factoring with polynomially many scalar calls and ordinary bit operations.

All queried moduli are factors of the original input, with no bit-length inflation. A uniform per-query expected L_n[1/4,O(1)] bound would give that same all-input expected complete-factoring bound. Any monotone query bound is similarly preserved up to a polynomial bit factor. An evaluator with fresh, uniformly bounded error probability at every written input can first be amplified by medians to the run's polynomial query budget. An average accuracy or runtime guarantee over random written t is not substituted for this contract.

Conversely, given the prime factorization, CRT constructs each Z_p and(2) evaluates the scalar to(4) in polynomial bit time. This coarse scalar is therefore factoring-equivalent at the target scale. The equivalence does not acquire it.

## The remaining operation

The normalized mass at a site is g_n(t)/n. A normalized draw or a truth value of an interval/singleton test on a latent sum does not return the relative density g_n(t) to(4). Nor does an accessible character at a supplied frequency locate an unknown mixed CRT address. The interval proof states exactly where the written-point readings enter.

The new concrete target is an actual evaluator(4) of this O(log L)-fold convolution, or a different paid operation for its interval masses(5). No such evaluator is established here. Existing shallow joint centered-norm tests have not been treated as pointwise conditional normalizers.

Review receipt: ROOT and two independent reviewers whole-read the6821-byte predecessor, SHA256 `2327051e8561f1cce28b8029e7761af387f54251e9cc4c28442cd88ab5c81d19`. The structured-frame reviewer identified the latent-digit versus actual-observable distinction. Both independent reviewers checked the complete correction to actual unit-low differences,7357 bytes, SHA256 `36d5cda50fce591bc8c7d078739cdc980e9a08003d624f3c44f0ef5f4287c514`. ROOT and the structured-frame reviewer checked the subsequent observable-conditioning paragraph, yielding7758 bytes, SHA256 `0bdcd5d43757c9fa20a095dbcdbd7504fa02f8f02c719377e5ae10397833e8ba`. Final publication changes only status and this receipt. The scalar supplier remains unacquired.
