# Whole receiving review: actual-law full-subset square bound

Verdict: PASS, with the precise source and decoder scope below. No correction to the frozen subject was requested.

Subject: `/tmp/generated-modulus-full-subset-square-probability.md`, 13,354 bytes, SHA256 `b93d9ce3c0dd7043970d51c2882b2ead7e133dc970f6a748f1548ae7bd3e938b`.

The reviewer read the ENTIRE subject after freeze. This is an ordinary whole-proof check, not independent invention: before the integrated proof was written, the reviewer supplied the capped-modulus submass formulation and checked the elementary divisor split and the primary counting statement. Those contributions are disclosed in the subject. The reviewer did not author the integrated argument or select its final cutoff.

## Inputs actually read

The following completed local notes were read ENTIRE in the immediately preceding source-receiving pass or this whole-review pass, and all hashes below were checked again against disk:

| File in `/Users/sasha/rumor/semiprime-recovery-2026-12-01/` | Bytes | SHA256 |
| --- | ---: | --- |
| `same-modulus-fourier-square-relation-receiver.md` | 11875 | `7d6af51583d850de8d75d9578eaebc7cdba825139b5c44be6e7723ce7d0d06dc` |
| `independent-fourier-readings-at-one-generated-modulus.md` | 12862 | `3658a3b67c95d969ce6e794f5f5cb17d5fd9c82b8fb735605c7a59a22b5fe4a7` |
| `exact-sampling-of-nonzero-angular-multiples.md` | 8118 | `a03670851ef7542bc6d109303b9f313ac08c60a6e63f5a2724e87224818a077c` |
| `random-angular-divisibility-and-zero-label-recovery.md` | 8577 | `ed5fbd7fcd170352652a56a3f4e3a433e0afc428ba3e96d0643e4514e747ce33` |
| `joint-angular-and-spatial-fourier-power-sampling.md` | 10561 | `f8341e5372296c9f7677ab53651558b452fee6fa38a544e7c838aa01e1ebb21c` |

The separate source-law receiving receipt is `/tmp/independent-fourier-readings-generated-modulus-receiving-review.md`, SHA256 `526611ba14e6cfce4037770b2872aae403af9dc43f9b141256b1190af96337ab`. Its stated external dependencies were not re-proved here. In particular the rational squareclass-kernel algorithm is unnecessary for this probability upper: the elementary repeated-value cancellation is enough.

Primary scope: I directly read Paredes--Sasyk, arXiv:2202.10420v2, Theorem 1.2, the characteristic-zero exponent convention, and Section 2's box and relative-height definitions. Over the fixed field Q, that theorem gives the required absolute-constant bound polynomial in the two degrees and logarithmic coefficient height, times B^(1/d_Y). Here d_Y=2; the monic Y^2 coefficient makes the integral polynomial primitive, so its projective height is at most its largest absolute coefficient. I did not audit the paper's entire determinant-method proof or its external inputs. Primary URL: https://arxiv.org/pdf/2202.10420v2.

## Mathematical checks

1. The measure retains the exact unit-pool normalization. Jensen is applied to u_D times the unit indicator on all X reference moduli. For the capped event, the numerator is exactly (u_d^[T])^s. The original pointwise angular bound applies because D>=X>N and t is nonzero. Summing t^(-2) gives the stated C^s Delta(N+2XT)^s/X submass bound, without a claim about the uncapped pointwise modulus law.
2. Even multiplicities of every signed quotient yield only one global comparison sign on unit rows. Every remaining useful subset has nonempty odd support. Dividing by the nonzero even-product square leaves an integer that is a rational square, hence an integer square. Distinct signed t-values give distinct rational roots N/t. Their product has an odd valuation at each root, making Y^2 minus that product irreducible over Q(Z). Negative t-values and negative specialized products introduce no omitted square cases.
3. The coefficient-height bound, d_Z<=s and d_Y=2 meet the primary theorem's hypotheses. Its implied constant does not depend on the varying tuple polynomial. The union over at most (2T)^s tuples and 2^s subsets counts exceptional D-values; applying the capped D submass afterwards is valid even when many tuples share a modulus. No independence of square events is used.
4. The elementary divisor split at y=log Y/(loglog Y)^3 gives the uniform upper exponent log 2. It does not use random-input or divisor-distribution assumptions.
5. For the final analysis-only cutoff T=floor(H^(1/8)), balanced matched heights give log H=(log 2)n/2+O(1). The divisor factor is X^(1/4+o(1)), tuple count contributes X^(1/8+o(1)), and all remaining factors are X^o(1). The capped contribution is X^(-1/8+o(1)). The acquired output tail is exp(O(Q))/T=H^(-1/8+o(1)); it dominates as s tends to infinity and yields N^(-1/16+o(1)). No enumeration of this large analytical cutoff is proposed.

## Exact conclusion and exclusions

The bound holds for the stated growing-s, X=H^s, unit-modulus source on fixed odd balanced semiprimes at matched heights. It covers every subset chosen from a returned tuple, including adaptive selection, when all row values are units. It counts a necessary first-square event and therefore safely ignores the further right-square and mixed-sign requirements.

It does not bound factors returned while rejecting nonunit moduli, other internal acquisition diagnostics, nonunit-row exits, different source parameters, cross-modulus pooling, or arbitrary computations on the spatial rows and their factors. It is not an algorithmic factoring lower bound and supplies no expected-quarter factoring algorithm. The expected-quarter source itself remains valid.

No subject edits, source or factoring instances, numerical experiments, builds, Git operations, or stopped-task material were used in this review.
