# Coarse native resolvents and complete factorization

The constant-absolute-accuracy receiver for
\[
 H(T)=\sum_{1\le x,y\le T}\frac{x}{1+(xy-T)^2}
\]
extends to absolute error \(B\ge0\) at an additional \(O((B+1)\operatorname{poly}(\log N))\) expected arithmetic cost. This is an all-input complete-factorization receiver, including repeated prime powers. It does not supply the native readings. [Constant-error receiver](../divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md)

Let \(L=\operatorname{bitlen}N\). Suppose the \(O(L)\) integer queries prescribed there, within \(O(L)\) of \(2N\) and \(4N\), return values with absolute errors at most a supplied rational \(B\). The readings are used once; complete factorization then costs
\[
 O((B+1)\operatorname{poly}(L+\operatorname{bits}B))                 \tag{1}
\]
expected bit work. Retain the cited receiver's numerical small-input branch.

## A certified interval

Use its real filters and fixed-square corrections. Each retained inverse-filter coefficient list has sum of absolute values below \(51\). The channel multipliers are \(3\) and \(-1\). Approximate coefficients and explicit corrections finely enough that their combined error and both infinite tails total less than \(1\). This uses \(O(L+\operatorname{bits}B)\) guard bits: native values are at most \(T^3\), and returned values at most \(T^3+B\) in magnitude. No independence of the reading errors is needed.

The resulting approximation \(D\) to \(2\sigma_1(N)\) satisfies
\[
 |D-2\sigma_1(N)|\le204B+1.                                      \tag{2}
\]
Thus the closed interval of radius \(102B+1\) centered at \(D/2\) contains \(\sigma_1(N)\). Intersect it with \([1,N^2]\) and list its integer points; \(\sigma_1(N)\le N\tau(N)\le N^2\) retains the answer. The list has at most \(205\lceil B\rceil+4\) entries, or \(O(1+\min(B,N^2))\). Round interval endpoints outward after including any certified arithmetic error.

## Capped trials and verification

Bach--Miller--Shallit's Algorithm B gives split probability at least \(1/[32(a+1)]\) for some \(1\le a\le L\), with polynomial work per trial when supplied the correct divisor sum. Their coprime refinement reuses that sum on components. Sweep all \(a\), repeat polynomially many trials, and allow at most \(L\) successful refinement stages. Its proof gives a known polynomial time cap \(T_0(L)\) with probability at least \(1/2\) of complete factorization for the correct supplied sum. Use deterministic primality tests and exact product verification. [Theorem 5 and complete-factorization refinement](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7)

Run this capped procedure for each listed integer with fresh randomness. Wrong candidates may fail, reach the cap, or yield useful factors. Accept only a complete factorization passing deterministic primality and product checks. The correct candidate succeeds with probability at least \(1/2\); repeating the entire pass therefore takes at most two passes in expectation and never accepts an incorrect answer. Every candidate has \(O(L)\) bits. This proves (1) without first identifying the correct divisor sum.

## Target-scale consequence

Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). A uniform native evaluator with expected bit cost \(\exp(O(Q_N))\) and absolute error \(B\le\exp(O(Q_N))\) at the prescribed indices would give classical all-input complete factorization at that same bound. Query lengths are \(L+O(1)\). Any probabilistic failure in the evaluator needs a separately established joint accuracy guarantee; the reduction assumes the stated error bounds.

Constant relative error does not automatically meet this absolute-error contract. The acquired broad-height source costs \((1+N/h^2)\operatorname{poly}(L,b)\); obtaining the required unit-height readings remains open. [Broad-height source](../broad-height-product-resolvents-from-a-short-bessel-sum.md)
