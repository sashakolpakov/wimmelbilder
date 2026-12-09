# Resolvent source audit, 2026-12-08 16:45 UTC

The active objective remains classical all-input complete factorization in expected \(L_N[1/4,O(1)]\) bit work. It has **not been achieved**. This turn establishes four reviewed receiver/source extensions and checks five companion sources. None supplies the remaining sharp native readings at the target cost. The [16:16 checkpoint](resolvent-source-audit-2026-12-08-1616Z.md), SHA256 `5e33688427278c6f2376f6811304d71ec0535a638c0da4ec5178dd85a7d170b6`, remains unchanged. No arithmetic target runs, factoring fixtures, simulations, commits or pushes were used in this work.

## Acquired operations and the remaining arithmetic

The complete native statistic is \(H(T)=\sum_{x,y\le T}x/(1+(xy-T)^2)\). Its reviewed constant-error receiver uses \(O(\log N)\) integer inputs near \(2N,4N\). The new coarse receiver propagates absolute error \(B\) to a certified interval of length \(O(B+1)\) containing \(\sigma_1(N)\). Capped Bach--Miller--Shallit trials at every candidate, with deterministic primality and exact product verification, give complete factorization in expected \(O((B+1)\operatorname{poly}(\log N,\operatorname{bits}B))\) additional work. Thus absolute error \(B\le L_N[1/4,O(1)]\) is sufficient if the native values themselves are acquired at that cost. This is not a relative-error assertion.

The actual broad-height supplier computes the finite marked resolvent at width \(h\) in \((1+N/h^2)\operatorname{poly}\) work. The scaled Bessel evaluation, cutoff, calibration at \(i\), and finite-square corrections have independent complete checks. Generic one-height real-node and two-height integer-node reconstructions are also priced, but their inventories and precision depend numerically on \(h\); they do not bridge the sharp regime at target cost.

The compressed sinc source evaluates a whole smooth first channel in \((1+N/p)\operatorname{poly}\) work, although its addressed integer stencil is numerically long. Its proof keeps one fixed square, bounds both the omitted infinite divisor sum and the Fourier-coefficient tail, and contracts blocks by rational interpolation and exact integer power sums. The common window has order \(m=64(b+\operatorname{bitlen}N+\operatorname{bitlen}p+20)^2\), with \(p\ge12m\). Its prime-scale Hecke identity still contains a second channel whose overlap is exactly \(p\sigma_1(N)\).

A second source prices full second channels at supplied factored scales \(Q\) having \(Q/\operatorname{rad}Q\ge12m\). The exact common-window identity is \(B_Q=\sum_{d\mid Q}\mu(d)d\sigma_1(Q/d)U_{Q/d}\). Adjusted child accuracy preserves the same \(m\). The actual summed work is \([2^{\omega(Q)}+(N/Q)\prod_{p\mid Q}(1+p)]\operatorname{poly}\). This is a positive shared operation. Its triangular identities leave the first omitted scale; squarefree \(Q\) includes \(U_1=\sigma_1(N)\).

The simultaneous additive-twist supplier acquires the entire finite \(q\)-entry table in \((q+1+q^2N/h^2)\operatorname{poly}\) work, including complex affine calibration and the same physical square. The sparse-dual contrast uses a complete, explicitly charged prime-power twist array to cancel every dual class except two. A partial arithmetic-progression divisor sieve actually acquires the remaining \(\sigma_1(n)\), at cost \((\sqrt M+1+M/q)\operatorname{poly}\); combining this with \(q\) descriptors gives a finite two-height contrast in \((q+1+qN/h^2)\operatorname{poly}\). Its physical Kloosterman weight is signed, and its false products have not been removed.

For one specified dyadic physical residue, a different positive infinite two-height sum is acquired in \((1+q^2N/h^2)\operatorname{poly}\), without writing \(q\) twists. Stationary phase computes each needed Kloosterman value directly. The two heights cancel an unknown affine calibration. Restoring the corresponding first-order regularized trace is substantive: its affine coefficient is \(\sigma_1(r)/r^2+O((1+\log q)/q)\) for odd \(r<q\). At the supplied broad parameters \(q=2^{4\operatorname{bitlen}(r)+16}\), \(N'=h=q^2+r\), even one constant-absolute-error first-order reading recovers \(\sigma_1(r)\), while the known non-affine remainder is cheap. This is an explicit receiver, not an acquired first-order class evaluator.

The direct angular Bessel-rectangle source also passed a complete read. It contracts a supplied hard dyadic operand rectangle by removing one linear phase on each rational slope piece. Its full numerical inventory is \(N^{1/2}\operatorname{poly}\); the earlier primal cube-root source remains faster for the complete sharp scalar. Neither numerical baseline is the goal.

## Exact review bindings

The four new recovery-directory documents were read completely by their author, root and an independent agent, then published by exclusive creation with byte-identical readback; their drafts remain in `/tmp`. Root completely read all five companion documents listed below. The broad-height, simultaneous-twist and native receiver dependencies additionally have bound independent root-side whole reads; companion-side whole reviews are separately recorded in the discussion. All listed bytes and local link targets were checked at this checkpoint.

| Document | Bytes | Lines | SHA256 |
| --- | ---: | ---: | --- |
| [compressed-sinc-stencils-for-broad-divisor-readings](compressed-sinc-stencils-for-broad-divisor-readings.md) | 14460 | 203 | `cc5052c9e8718194ebab0b01c4a864938698f57cc9b6e7abae02632a8c60eeb9` |
| [coarse-native-resolvents-and-complete-factorization](coarse-native-resolvents-and-complete-factorization.md) | 3946 | 35 | `e03f9cf0d987c99227f4861c4d250f09708ed35fa2746dff9da6b90cf326d9e1` |
| [sparse-dual-contrasts-of-broad-resolvents](sparse-dual-contrasts-of-broad-resolvents.md) | 10810 | 103 | `cc70de1e5868552b9dc32fa0682dce7f3dc7218c91c6f70dc76ad5838e550f00` |
| [second-sinc-channels-with-repeated-prime-factors](second-sinc-channels-with-repeated-prime-factors.md) | 5741 | 102 | `d0addf55fd94fc8e572368f95432b484460b44c20076894b886fdc95e529b07a` |
| [broad-height-product-resolvents-from-a-short-bessel-sum](../broad-height-product-resolvents-from-a-short-bessel-sum.md) | 7843 | 66 | `5a102c05b18bcd74528c32296538de0e7647fcf1a3bdb4d6f351f0b502ac9f70` |
| [broad-heights-and-two-height-integer-sampling-for-product-resolvents](../broad-heights-and-two-height-integer-sampling-for-product-resolvents.md) | 9702 | 97 | `90df6bdec9c8b0cd5a450fe356db19f1bb61f29ead032aca476b4329d2ae5f7f` |
| [bessel-sums-on-dyadic-operand-rectangles](../bessel-sums-on-dyadic-operand-rectangles.md) | 9022 | 59 | `c2cf57c4a3d4fdb0f85ba1fd3586fa0832b5e3d7131f0be40cf1a0c5f1a2cf1d` |
| [simultaneous-additive-twists-of-broad-product-resolvents](../simultaneous-additive-twists-of-broad-product-resolvents.md) | 9448 | 67 | `16b5630e03755b0ac9455a86e9a86381d35509308f50c554f8ac192e52823334` |
| [one-dyadic-residue-of-broad-divisor-resolvents](../one-dyadic-residue-of-broad-divisor-resolvents.md) | 7159 | 81 | `19d9189ba8f07ee57706696dba5ebece6e7683515bd0c3ea0c6a33d01c45addf` |
| [divisor-sums-from-constant-absolute-accuracy-at-integer-centers](../divisor-sums-from-constant-absolute-accuracy-at-integer-centers.md) | 7618 | 73 | `41ccbda410279c983794b2534b680b725ca52295d247d668f8e38b055daf0971` |

## Primary-source scope and next question

The inspected fast modular-coefficient algorithm is not an unfactored-index supplier: Bruin's Theorem 1.1 requires the index in factored form, and Remark 1.3 explains the Eisenstein-series factoring consequence if this requirement were removed. Its sums-of-squares Theorem 6.5 has the same input condition. [Bruin, Computing coefficients of modular forms](https://pub.math.leidenuniv.nl/~bruinpj/coefficients.pdf#page=2)

The continuing joint work asks whether a shared height/index/Hecke contraction can retain the scale-one information without separately evaluating a sharp child. The companion is checking a positive-axis high-derivative/end-filter proposal on one residue. Its degree, normalized precision and the resulting Bessel cutoff all remain to be priced together. No inference of quarter-cost recovery is made from formal differentiation, sparsity, individual point evaluation or an uncalibrated primitive.
