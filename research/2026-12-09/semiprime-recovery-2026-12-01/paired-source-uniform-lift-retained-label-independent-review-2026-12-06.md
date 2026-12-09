# Whole ordinary review: uniform lift intervals with retained labels

Date: 2026-12-06. Reviewer: shared-field-retained-measure agent. Verdict: PASS, no correction requested, for the exact subject and scope below.

## 1. Exact subject and actual read scope

Paths in this table are relative to /Users/sasha/rumor/semiprime-recovery-2026-12-01/.

| File | Bytes | SHA-256 | Actual scope |
|---|---:|---|---|
| paired-source-uniform-lift-interval-bound-2026-12-06.md | 13806 | 594d6664dfd1ba77969f7b2007162aec6c68f692ff2456994f161f43701cf3de | ENTIRE final §§1–6 |
| canonical-paired-source-pell-matching-bound-2026-12-06.md | 12339 | 102c9a858ae82954c0830bc8636ca5910ab243599a3878c656ae27e74d35eb0b | ENTIRE §§1–6 |
| paired-norm-forward-source-and-joint-admission-2026-12-06.md | 20438 | 7151a523910d96b0dba066bce56ee64dd0686b981ea36a029d9df15232d0191b | ENTIRE, including Appendix A and preservation scope |
| paired-source-uniform-lift-retained-label-extension-2026-12-06.diff | 10031 | 2494f3079952569058b6dad4b5a2a89bdad16f55d4b51640a383b714008f6ec2 | ENTIRE diff and exact reconstruction |
| paired-source-uniform-lift-interval-before-retained-labels-2026-12-06.md | 7761 | 168933ac08d0d52563ffa222d2d231156ccba014036e144c83752fb0a465bad0 | Historical hash/bytes and diff input only |
| paired-source-uniform-lift-interval-original-review-2026-12-06.md | 3216 | c72f7a979e6b6627955f0bb2be1a4c9e48cef283acae95421dd2ed63ae9adccb | Historical hash/bytes only |

The stored diff was reproduced exactly from the old and final subjects with the same headers. It records the new retained-label section and corresponding policy/provenance qualifications. The historical review is not used as a substitute for this final review. The subject and its inputs were not modified.

The reviewer previously contributed the finite exceptional square-kernel algebra and finite-w descent used in the source's Appendix A. This is not an independent rediscovery of those source lemmas. The reviewer did not author the interval count or its retained-label/expected-work extension and independently checked those arguments here. The finite-w descent is not needed for this upper bound.

A fresh bounded primary read checked Diao v1 §1.3, definitions (1.6)–(1.7), and Theorem 1.3: the stated estimate covers all positive nonsquare radicands, has an absolute implied constant, and permits fixed theta=6 beyond an absolute threshold. [Primary theorem](https://arxiv.org/html/2610.28001v1#S1.SS3). The full analytic proof, its formalization, and its dependencies were not revalidated. This review is an ordinary deduction conditional on that stated input, as the subject declares.

## 2. Source law and one-draw count

The fixed source has uniform raw parameter modulo N. Every accepted beta has exactly 4^r preimages, including prime powers, giving uniform accepted labels and |S'_N|=N mu_N/4^r. Treating proper-gcd branches as reference rejections leaves the all-gates-pass event unchanged; this is not an unrelated posterior law after retention.

The canonical b is positive, divisible by four, and less than 4N. Every w=w_0+jN is positive and retains the modular root and derivative identities. Eisenstein and positivity still apply. The upper bound needs only that a comparison factor entails the norm-square event; it need not assert fresh reader fibers after every failed comparison on a retained label.

For fixed w, the quartic (2w+1)(1−beta²)²+2 has at most 4^r eligible beta-preimages. At an eligible root its leading coefficient and derivative are units at every modulus prime. Simple-root lifting includes every prime power. For each beta,w there is at most one j.

The Pell implication checks: a norm-square output has nonsquare w and supplies epsilon_w<33 W^(5/2) when w≤W and b<4N≤4W. Splitting at sqrt(W), then applying theta=6 above both 1089 and the primary theorem's threshold, gives O(W^(1−c/36)) exceptional w-values. There is no independent uniform-w substitution or squarefree-only import.

For 2^k≤J<2^(k+1), W_k=N2^(k+1) covers every proposed w. Each pair has mass at most 1/(|S'_N|2^k). The group contributes at most

    C 2^(1−a) (16^r/mu_N) N^(−a) 2^(−ak),    a=c/36.

The denominator is the full |S'_N|, not the size of the selected group. The geometric sum is finite and uniform over the entire function J. All groups meet the same threshold once N does. The source bound on mu_N and r=O(log N/log log N) give 16^r/mu_N=N^o(1), so epsilon_N=N^(−eta), eta=c/144, is valid for sufficiently large N. Averaging policy randomness and extending failed selections by J=1 do not condition on finding a match.

## 3. Retained labels and expected work

The passage from all functions J(beta) to E q_*(beta)≤epsilon_N is valid. At each point of the finite label set, select a maximizing J≤M; the one-draw count applies even though this mathematical choice is not an algorithm. The maxima increase to q_*, and limits in the finite sum give the bound without requiring an attained supremum.

The reference-stream argument correctly counts labels before the work deadline or controller filtering. Each actual label completed by work B is among the first B accepted reference labels because it costs at least one raw proposal. Those reference labels are iid uniform even though the reached or retained subset need not be. Unused reference labels are only an enlargement for the bound, not free acquired inputs.

For a fixed reference beta_i, each subsequent test assigned to it has a fresh uniform draw after J is chosen. Its conditional norm-square probability is at most q_*(beta_i). Summing over at most B test starts gives B q_*(beta_i). Nonarrival, discarding, a test exceeding the deadline, and other stopping choices only delete events. Averaging and summing over the first B reference labels gives B² epsilon_N. This neither conditions beta_i on completion before B nor multiplies averages that share the same source. Previous comparison failures can change private-root posteriors; no renewed fiber assertion is needed because any later comparison success is contained in the necessary norm-square event already counted.

The six declared raw gate polynomials have degree sum 33 and nonzero leading coefficients at the input primes. Thus f_N≤33 sum_{ell|N}1/ell. Each fresh raw proposal start has this early-factor probability; at most B such starts occur by work B. A separate conditional union bound adds B f_N, without conditioning on its completion time. Therefore

    Pr[factor by work B] ≤ B f_N+B² epsilon_N

holds with all declared raw factor exits included.

For distinct semiprimes p,q≥N^(1/3), f_N≤66N^(−1/3). Taking B=floor(N^(eta/2)/2) gives B² epsilon_N≤1/4 and B f_N=o(1), since eta/2<1/3. With T=infinity on paths that never return a verified factor,

    E T ≥ B Pr[T>B] ≥ (3/4−o(1))B = Omega(N^(eta/2)).

No light-tail or finite-mean premise is used. The earlier fresh-source hazard argument also checks on its narrower scope, but is not substituted for this retained-label argument.

The restrictions are material: fresh uniform initial-interval draws, the canonical anchor heights, the stated raw source, and only the declared factor exits. The result does not cover targeted/nonuniform suppliers, searches bypassing those draws, other factor operations, recombined labels, or general factoring. Stopping without a verified factor is not successful completion. The expected-work statement retains these exclusions.

## 4. Outcome and preservation

PASS for the entire final subject, conditional on the explicitly imported Pell theorem and within the stated policy class. No correction or scope enlargement is requested. This is the final review of §5, separate from the old-version review.

Only this receipt was created. No subject or predecessor was altered. There was no source/factoring instance, search experiment, build, Git operation, C optimization, manuscript edit, or historical stopped-task access. Hashing and textual diff reconstruction were read-only preservation checks. An earlier long receipt-write call was aborted before dispatch; the subsequent exclusive creation and bounded appends saved this receipt.
