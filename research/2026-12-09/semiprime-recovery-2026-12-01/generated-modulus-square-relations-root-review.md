# Receiving the shared-modulus source and testing its full square-product readout

2026-12-06, America/Toronto. The expected classical L_N[1/4,O(1)] factoring goal remains active and unmet. This checkpoint establishes a particular readout's limitation; it does not establish an exponent improvement or a general factoring lower bound. Coefficient optimization remains stopped.

## What was actually completed

The [shared-modulus source](independent-fourier-readings-at-one-generated-modulus.md), SHA256 `3658a3b67c95d969ce6e794f5f5cb17d5fd9c82b8fb735605c7a59a22b5fe4a7`, acquires a growing bank of conditionally independent Fourier records in expected exp(O(Q_N)) bit work. Its generated modulus is weighted by u_D^s. It is not uniform, and its factorization is not supplied. The source supplies factored spatial rows and quotients, not independently saved roots for arbitrary products.

The new [finite receiver](same-modulus-fourier-square-relation-receiver.md), SHA256 `7d6af51583d850de8d75d9578eaebc7cdba825139b5c44be6e7723ce7d0d06dc`, tests all simultaneous literal-square products of N-Dt_i and -Dt_i without factoring those integers. The older rational squareclass algorithm makes basis testing complete on unit rows. The positive-root comparison is a homomorphism modulo the two global signs; repeated signed quotients produce only defining relations. The full expected postprocessing cost is paid. These algebraic facts do not supply a useful-event probability.

The new [actual-law probability bound](generated-modulus-full-subset-square-probability.md), SHA256 `b93d9ce3c0dd7043970d51c2882b2ead7e133dc970f6a748f1548ae7bd3e938b`, proves that this entire subset readout, on accepted unit rows of the stated balanced matched-height bank, succeeds with probability at most N^(-1/16+o(1)). The parameters are exactly the growing s of the source and X=H^s. Testing exp(O(Q_N)) fresh banks does not overcome that bound.

The proof retains the actual generated-modulus weighting. Capped joint point masses are bounded by C^s Delta(N+2XT)^s/X. Removing paired signed quotients leaves a squarefree polynomial with distinct linear factors. The uniform specialization count is then combined with an elementary maximal-divisor bound and the source's actual accepted-quotient tail. The cutoff floor(H^(1/8)) and the large tuple union are proof devices; no enumeration of those tuples is proposed.

## Actual reading and reviews

ROOT read the complete source, the single-reading construction, the generated-modulus factor-mass note, the uniform alias-mass note, both new proofs, the source receiving receipt, and all three new whole-review receipts. The original joint Fourier source had already been read in an earlier receiving pass; that is not presented as a new audit of every dependency. ROOT also read the complete older quadratic-squareclass kernel note and the relevant relation-search section of the odd-norm note.

The [source receiving review](independent-fourier-readings-generated-modulus-receiving-review.md), hash `526611ba14e6cfce4037770b2872aae403af9dc43f9b141256b1190af96337ab`, checks the source law, its complete expected cost, and the output-length moments needed by the receiver.

The new probability proof passed both the [source/probability whole review](generated-modulus-full-subset-square-independent-review.md), hash `8c97c647056406854f138fd4298bc2c0b21d60c4690449669fb948576494a6dc`, and the [algebra/cost whole review](generated-modulus-full-subset-square-probability-review-shared-coefficient.md), hash `b083c80962d02e44620d2953ad5fa7a48666f713bb65a6c3f443c6a799d64a24`. The receiver passed the [separate whole review](same-modulus-square-receiver-whole-review-retained.md), hash `1140b68ed2f87e4aed40da9aa0fea863b235f6ce636a1b1c817dc985223a22d0`. ROOT checked the complete arguments and receipts and requested no mathematical correction.

The agents communicated directly about the measure, the signed-repetition obstruction, and the denominator and height estimates before their frozen whole reviews. Those contributions are disclosed in the proofs and receipts. These are whole correctness reviews by other authors, not claims of independent invention.

ROOT directly inspected Paredes--Sasyk, [arXiv:2202.10420v2](https://arxiv.org/pdf/2202.10420v2), Theorem 1.2, the characteristic-zero convention, and the box and height definitions. Over Q the stated bound has polynomial degree and logarithmic-height dependence and exponent 1/d_Y. Here d_Y=2. The complete determinant-method proof and all its primary dependencies were not independently re-proved. No stronger primary-reading claim is made.

## Limits that remain explicit

The probability upper is for the specified accepted unit-row readout. It does not bound factors found while rejecting nonunit moduli, other internal acquisition exits, different public heights, changed X, records pooled across moduli, determinant readouts, refreshed offsets, or arbitrary uses of the factored spatial rows. In particular, it does not settle all applications of the new source. No independent-root probability is inferred merely from conditional independence of Fourier records.

The companion thread retains its determinant, peeled-gcd, refreshed-offset, and opposite-offset source work. This checkpoint's full-subset scope was explicitly coordinated with that thread before delegation. Its results are not silently adopted here.

## Continuity and corrections

The receiver's prefreeze written-size formula needed s log_2(2N), rather than log_2(2N). The [exact old bytes](same-modulus-fourier-square-relation-receiver-prefreeze-ffac4ea3.md), hash `ffac4ea3169ed76e841fce2e26a1f0e224cefe980ff8e10577941f6cd6fd2748`, and [literal one-line correction](same-modulus-fourier-square-relation-receiver-size-correction.diff), hash `4a798eb7477579f610dad86f462b48e87baecc05466e22eca91fa8849b2572d0`, are preserved. All frozen whole reviews concern the corrected final file.

A preliminary partial-subset expansion argument and the earlier analysis cutoff exp(Q_N^2) were discussed but were not promoted to separate theorems. The final full-subset count supersedes the need for that partial argument. No written proof was discarded. Initial reads at an incorrect legacy-note path failed; the actual completed notes were subsequently located and read. A broad provenance search was truncated, and no whole-read claim is based on that output. Subsequent reads used the named completed inputs. No flagged branch or partial was followed or adopted.

The previous diverse-bank checkpoint and its direct bindings were revalidated before this work. Exact copies of the new proofs, receipts, and correction history are preserved with the accompanying JSON ledger. No source or factoring instance, numerical experiment, build, Git command, or continuation of a stopped task was performed. Proof and review documents were written; this is not a claim that the workspace was unchanged.
