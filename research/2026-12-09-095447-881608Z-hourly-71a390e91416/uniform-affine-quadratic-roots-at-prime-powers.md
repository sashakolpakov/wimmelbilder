# Uniform affine quadratic roots at prime powers

9 December 2026. Reviewed publication. Affine homogenization gives an actual normalized modular sampler. Its unit-coordinate rejection has an absolute success bound for saturated codimension-four kernels. This does not supply an integer-shell or Gaussian-weighted residue-class sampler. No arithmetic experiment was used.

Let K be an integral (d+4)-by-d basis matrix for a saturated sublattice of Z^(d+4), with d>=12, and let

    F(v)=v^tGv+2l^tv+c, G=K^tK, l in Z^d, c in Z.    (1)

Given a primep and positive exponenta, the algorithm either detects that F=0 has no solution modulo p^a or returns an exactly uniform solution. Its expected bit work is polynomial in d,a,logp and the input coefficient bit length. At p=2 the empty case is exactly: every G_ii is even and c is odd. At oddp the root set is always nonempty. No factorization of detG or c is used. For a composite modulus the prime-power factorization is supplied.

The counting and conductor estimates are in [Affine singular series for quaternion kernel shells](affine-singular-series-for-quaternion-kernel-shells.md), 8649 bytes, SHA256 `1c1ea4f8cf494d1f8972cc48361199c8a883d95c7a21b142c9e68da3b29059c0`. The primary sampler is Dubey--Holenstein, [Sampling a Uniform Random Solution of a Quadratic Equation Modulo p^k](https://arxiv.org/pdf/1404.0281), version2: Theorem9 treats2-powers, Theorem10 treats odd prime powers, and Theorem24 supplies its exact counts. These theorems allow integral symmetric forms, including target zero and degenerate forms. Section6.2 explicitly samples ALL representations by mixing primitive and nonprimitive strata. At oddp a reported algorithmic failure can be retried; conditional on success the output is exactly uniform. We do not import a prescribed-coordinate variant of these theorems.

## 1. The algorithm and its law

Form the integral homogeneous quadratic form of dimensiond+1

    Q(v,t)=v^tGv+2t l^tv+c t^2.                       (2)

Use the cited algorithm to draw a uniform zero(v,t) of Q modulo p^a. If p divides t, restart. Otherwise output

    w=t^(-1)v modp^a.                                (3)

For every unit t, homogeneity gives Q(tw,t)=t^2F(w). Each affine rootw therefore has exactly phi(p^a) accepted preimages, proving the uniform law. The homogeneous root set contains zero even when the affine set is empty, so the explicit empty-case test below is necessary.

## 2. Unit probability at least one fifth

Put kappa=(d-6)/2>=3 and define finite normalized counts

    sigma_F,a=p^(-a(d-1)) R_F(p^a),
    sigma_Q,a=p^(-ad) R_Q(0;p^a).                     (4)

The exact acceptance probability is

    phi(p^a) R_F(p^a)/R_Q(0;p^a)
      =(1-1/p) sigma_F,a/sigma_Q,a.                  (5)

The predecessor's conductor estimates apply at EVERY finite level. For oddp,

    1-1/(p^kappa-1)<=sigma_F,a<=1+1/(p^kappa-1).       (6)

At2 the first conductor term is zero if a diagonal G_ii is odd, and otherwise equals(-1)^c. All later terms together have absolute value at most1/(2^kappa-1)<=1/7. The stated parity-empty case has no roots even modulo2; otherwise

    6/7<=sigma_F,a<=15/7, for every a>=1.              (7)

The enlarged formQ need not be a saturated kernel Gram. It does contain the same principal G block, whose rank modulo every prime is at leastd-4. The Gaussian proof uses just this rank lower bound. Its odd-p conductor terms have modulus at mostp^(-j kappa); at2 the terms for j>=2 have modulus at most2^(-(j-1)kappa), and the first term has modulus at mostone. Hence

    sigma_Q,a<=1+1/(p^kappa-1), p odd;
    sigma_Q,a<=15/7, p=2.                             (8)

Equations(5)--(8) give acceptance at least1/5 at2 and at least50/81 at oddp, and prove nonemptiness in every other case. Levela=1 is included; its later conductor sums are empty.

## 3. Cost, CRT, and the remaining restriction

For dimensiond+1 the primary ring-operation invoice is O((d+1)^(1+omega) loga+(d+1)a^3+(d+1)logp). Modulus and count sizes have polynomial bit length in these parameters. Exact integer-weight coins and retries preserve polynomial expected bit work. The unit test and inversion cost polynomial bits; (5)--(8) require at mostfive completed homogeneous draws on average. No p^a-sized coordinate list is formed.

Given q=product p_i^(a_i) with its factorization, run the normalized sampler independently at each prime power and combine the coordinates by CRT. Retry locally at the relevant prime, not globally across all primes. This gives exactly the uniform root law moduloq in expected polynomial work in d,logq and coefficient bits. If2 dividesq and the parity-empty case holds, return empty. No factorization algorithm for an arbitrary writtenq is inferred.

For the actual reverse affine sphere take F(v)=|z0+Kv|^2-M as in the predecessor. The present output is a uniform congruence root. A short real lift or a lift of prescribed exact norm needs further work. In particular, uniform residue classes are not weighted by their Gaussian masses once the modulus exceeds the smoothing scale. No normalized integer reverse or factor-producing comparison follows.

Review receipt: the author, ROOT, and the structured-frame reviewer read the complete 5212-byte draft, SHA256 `01e2c779424080c342e4ae5baa45cc767257de90b2dc4966d4b37ed4e0a18f0d`. Both independent readers checked the finite-level acceptance bounds and reopened the primary all-representation sampling contract. Publication changes only this receipt and the status line.
