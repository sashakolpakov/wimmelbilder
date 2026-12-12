# Mixed target words in Jacobi panels of one hidden difference

Let n>1 be odd and nonsquare. Fix k>=2 and a written unit target word r=(r_1,...,r_k) modulo n. A uniform unit U and a uniform monic degree-k polynomial f give z_i=f(U^i). At each p^e exactly dividing n the observed output is z_i V_i^2 when z_i is a unit and is the independent Haar-unit fill W_i otherwise. Condition on the target word. In one posterior draw every query concerns the same D=z_1-z_2; different draws are independent. The target signs need not agree.

The [published polynomial-panel theorem](https://github.com/sashakolpakov/wimmelbilder/blob/4edc9d1be582ca25065e50eb3b80682a3d26a16b/research/2026-12-12-091557-277441Z-hourly-2c73ebd3869a/jacobi-shift-panels-on-a-shared-polynomial-difference.md) treated common-square-class words with three unknown mixture colours. For any fixed mixed word, five colours suffice. Thus a verified factor finder using a fixed number of such held words, numerical polynomial degree exp(O(Q)), and O(Q) independent polynomial parity queries per draw can remove these readings without changing its exp(O(Q)) work scale, where Q=(log n)^(1/4)(log log n)^(3/4). This is an elimination of a specified observation channel, not a successful factor finder. Arbitrarily many unrelated incoming target words are not covered by the fixed-menu cost.

## Three local laws

Fix a native prime p and the order d of U modulo p. The distinct occupied field sites have independent posterior values. A block of h equal sites is called pure if its target Legendre signs all agree. Its value has mass

    tau_h = 1/[1+(p-1)2^{h-1}]

at zero, and is otherwise uniform on its prescribed nonzero quadratic sign class. A mixed block is identically zero. These statements, including repeated prime powers, follow from the pure-block likelihood p^{-1}+(1-p^{-1})2^{h-1} and mixed-block likelihood p^{-1} in the [joint-output source](https://github.com/sashakolpakov/wimmelbilder/blob/bca1a66af2f46882a0e75ca09d41e85c686fb607/research/2026-12-12-090354-574048Z-hourly-1b2755d6a590/joint-evaluation-gcds-and-a-signed-product-on-one-power-orbit.md). Higher digits of a unit observation add no field likelihood factor. CRT gives independence across native primes.

There are three possibilities for D modulo p, conditional on d and the target signs.

* C: if d=1, or both the first and second blocks are mixed, D=0 exactly.
* H: if d>1 and both blocks are pure, D is within 3/p in total variation of Haar measure on F_p. This includes opposite signs.
* S: if d>1 and exactly one block is pure, D is within 1/p of the uniform nonzero sign shell chi_p(D)=epsilon. If the first block is pure then epsilon=chi_p(r_1); if only the second is pure then epsilon=chi_p(-r_2).

For the H bound, a pure block of sign epsilon is within 1/p of mu_epsilon(x)=(1+epsilon chi_p(x))/p. The difference of independent mu_epsilon and mu_eta has mass

    [p+epsilon*eta*(p-1)]/p^2 at zero,
    [p-epsilon*eta]/p^2 at each nonzero point.

Its distance from Haar is (p-1)/p^2 for either product of signs. The S bound is just tau_h<=1/p; the mixed block is exactly zero. Consequently all local H and S replacements together cost at most 3 sum_{p|n}1/p per posterior draw. This is paid once for the entire adaptive query transcript, not once per query.

## Five global colours

Let O be the nonempty set of primes occurring to odd exponent in n. Call a native prime collapsed when it is in state C above; this definition now includes more than order one. Conditional on any local state configuration use the following five experiments.

1. Every prime in O is collapsed. Answer J_n(P(0)).
2. Some native prime is collapsed, and some prime in O is not collapsed. Answer zero when P(0)=0; otherwise use uniform polynomial parity signs.
3. No native prime is collapsed, and at least one prime in O is in state H. Use uniform polynomial parity signs.
4. No prime is collapsed, every prime in O is in state S, and sigma=product_{p in O} epsilon_p equals +1. Use uniform polynomial parity signs subject to J_n(D)=+1.
5. The same as colour 4 with sigma=-1.

These descriptions are executable without knowing the native primes. Constants are evaluated publicly. As in the prior theorem, normalize each nonconstant polynomial to monic form, retain its leading unit, squarefree-decompose, and refine the factors by monic gcds. Every failed unit pivot yields a proper divisor. Also test gcd of the constant term of each new block with n. On a no-factor path its constant is a unit or zero modulo n. Include X from the outset in the factor refinement. After splitting by X, all remaining distinct blocks have unit constant. The prime cutoff exceeds the sum B of numerical degrees on a path, so no characteristic obstruction arises. The algorithm and all representation costs are polynomial in B, log n and the supplied descriptions.

Uniform parity signs mean an independent fair sign on each independent square-class direction of these blocks, with the known leading-coefficient Jacobi factor. They can be generated online by Gaussian elimination on parity vectors. In colours 4 and 5 add the public sign equation for X. In colour 2 a polynomial containing X to any positive multiplicity returns zero, even if that multiplicity is even; such a forced answer imposes no parity equation. Polynomials without X have unit constant on a no-factor path. The zero polynomial always returns zero. The value of J_n(P(0)) in colour 1 is directly computable.

Here is the accuracy invoice. If the queried parity vectors have rank at most r along every adaptive path, the distance from the physical transcript to its five-colour mixture is at most

    3 sum_{p|n} 1/p
    + O(2^r (B+1) [1/sqrt(p_min) + sum_{p|n} 1/p]).             (1)

The same expression covers paths ending in a verified proper-factor certificate. Proof proceeds leaf by leaf as in the prior theorem, with the following shell refinement. Uniform measure on the sign shell has density

    [1+epsilon chi_p(x)-1_{x=0}]/(p-1).

The mean of chi_p(A(x)) on this shell is O((deg A+1)/sqrt p) unless the square class of A is 1 or X. Expand the density: the two complete character sums concern A and XA. If A is a nonempty product of distinct refined blocks and is neither 1 nor X in square class, both products are nonsquares, so the ordinary Weil bound applies; deletion of zero changes the normalized sum by O(1/p). Constants and leading coefficients only multiply known or conditioned signs.

In colour 2 all non-forced polynomials have unit constant, so their nontrivial parity products cannot have square class X. Choose any noncollapsed odd-exponent prime: whether H or S, it supplies fair independent parity directions to the stated error. In colour 3 choose an H prime. In colours 4 and 5 expand only directions independent modulo X; the other primes contribute filled signs consistent with the single relation J_n(X)=sigma. In colour 1 only roots at noncollapsed even-exponent primes can change the deterministic answer. Root probabilities at Haar or shell primes are at most 2 deg(P)/(p-1).

At most r sign questions branch along a path after dependent and forced questions are contracted, giving at most 2^r ideal leaves. The character expansion on each leaf and its root exceptions cost O((B+1)/sqrt(p_min)+(B+1)sum 1/p); summing them and adding the initial local replacements proves (1). Large numbers of dependent questions do not create uncharged independent signs. Numerical degrees and the work of reading those questions are still charged.

## Reusable numeric words and unknown weights

For fixed n,k,r the five colour probabilities are fixed, though not supplied. They remain exactly unchanged when each r_i is replaced by r_i a_i^2 for arbitrary units a_i. Thus fresh numerical representatives of the same coordinatewise native square classes do not require new mixture parameters. One may provide the multipliers a_i, or promise the coordinatewise square-class relation; computing that relation from arbitrary new inputs is not claimed.

There is also an exact common-scale covariance, including nonsquare scales. For any units c,a_i put r_i'=c r_i a_i^2 and H_U(X)=product_i(X-U^i). The maps

    f'=c f+(1-c)H_U,      V_i'=a_i V_i,      W_i'=c a_i^2 W_i

are a bijection on the original monic coefficient and scrambler space, sending the old observed word to the new one and giving D'=cD exactly modulo n. Therefore a query P(D') is the old query P(cD), with the same numerical degree and parity rank. No hidden parent is needed to perform the public polynomial substitution. Equivalently, common scaling leaves the first three colours fixed and swaps the two shell colours precisely when J_n(c)=-1. These operations may be chosen from the public history before each fresh draw. Separate arbitrary nonsquare multipliers at different slots can change block purity and the unknown weights, and are not absorbed into this equivalence class.

To remove the unknown weights for T capped draws, use a five-colour Polya urn initially containing one ball per colour. An ordered colour string with counts h_1,...,h_5 has urn probability

    [ binom(T+4,4) * multinomial(T;h_1,...,h_5) ]^{-1}.

For every fixed probability vector this is at least the iid string probability divided by binom(T+4,4). The urn does not estimate the weights. The pointwise domination survives adaptive polynomial choices, numeric target representatives and common scales, because their conditional response kernel given a base colour is executable. Pad unused draws before comparing. For a fixed finite menu of held pairs (k,r), keep a separate urn per entry; the domination cost is the product of the corresponding binomial factors. A growing number of unrelated target menus has to pay this product and is not silently covered.

For fixed constants, suppose T,B,nominal client work and inverse success probability are exp(O(Q)), and r=O(Q). Trial division through exp(CQ), with a sufficiently large constant C, either finds a proper factor or makes T times (1) smaller than half the success probability. The five-colour domination loss is polynomial in T for each fixed menu. Repeating the simulated client and verifying every proposed divisor therefore retains exp(O(Q)) expected work. This conclusion supplies no successful client; it shows that these bounded polynomial panels for finitely many externally supplied target classes do not add an unpriced oracle at the proposed scale.

## Independent finite controls

The companion `rumor-mixed-word-jacobi-panels-20261212` evidence directory contains a prespecified protocol, an exact standard-library checker and frozen JSON. It enumerates every monic coefficient vector and target sign word for p=3,5,7 and k=2,3,4, compares the literal posterior D laws to the block formulas, and checks both local TV bounds. Separate checks modulo 9 and 25 verify the coefficient bijection and the original square-or-fill covariance for all declared units, including zero-filled components. These checks establish finite identities only; (1) and its work consequence use the stated proofs.
