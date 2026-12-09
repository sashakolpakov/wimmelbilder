# Whole ordinary review: the canonical paired-source Pell bound

Date: 6 December 2026. Verdict: PASS, with no requested correction.

I read the entire frozen subject (12,339 bytes), checked the new counting argument and its exact worker scope, and verified its source pin. I previously authored the completed forward-source note 7151; this review is independent of the new Pell-count derivation, not independent of that source's derivation. The source was already read entirely and was checked again at the application points. I also read the entire older bounded-Pell note for its stated provenance, not as an additional assumption in the new proof.

## Primary scope actually read

I independently read Diao v1 Section 1.3, definitions (1.6)-(1.7) and Theorem 1.3, and Section 8.1 including the stated Proposition 8.1 and the squarefree-to-all-nonsquare transfer. The theorem counts all nonsquare positive integer radicands in the classical positive Pell equation; fixed theta=6 is eventually admissible. The manuscript correctly uses that theorem rather than only its squarefree precursor. I did not audit the earlier analytic estimates underlying Proposition 8.1 or re-prove the full theorem; no Lean or other build was run. [Primary text, version 1](https://arxiv.org/html/2610.28001v1#S1.SS3).

## Checked application

For each fixed canonical w, (2w+1)(1-beta²)²+2 has degree four and unit derivative at every eligible beta, including over prime powers. Thus there are at most 4^r eligible labels. Each accepted label has exactly 4^r original parameter preimages, giving |S'_N|=N mu_N/4^r. The resulting factor is 16^r; the proof neither treats w as uniform nor adds a spurious count of independent b-values.

An integer norm square gives a nontrivial Pell solution for nonsquare w. The bound epsilon_w<33 N^(5/2) follows from b<4N,w<=N. Splitting at sqrt(N) and using N>=1089 correctly gives the count ceil(sqrt(N))+E_6(N+1). The separate sufficiently-large threshold for the primary theorem is explicit. Distinct-prime counting and the source rejection bound give 16^r/mu_N=N^o(1) uniformly. Absorbing constants by N^(c/48) leaves exponent c/144 exactly. This is a bound for each fixed input's actual accepted-label event, not an average-input probability statement.

The six gate numerators have total degree 33; the last leading coefficient is -3, harmless after preprocessing. Their zero sets bound every declared early factor exit. For the specified distinct semiprimes p,q>=N^(1/3), this combines with the matching bound to give success O(N^(-eta)) per unchanged raw epoch. Independent repetition and positive work per epoch imply expected work Omega(N^eta). Primality/perfect-power checks do not factor these inputs. The first declared gcd ensures positive success probability, so this is not a claim based on a nonterminating worker.

The exclusions are correct: no bound on changed lifts, additional arithmetic/fallback algorithms, other source laws or general factoring follows. The integer trace condition only reduces the event counted here. No experiments or instances were used.

## Exact pins

All paths are relative to /Users/sasha/rumor. These were checked before writing this receipt.

- semiprime-recovery-2026-12-01/canonical-paired-source-pell-matching-bound-2026-12-06.md — `102c9a858ae82954c0830bc8636ca5910ab243599a3878c656ae27e74d35eb0b`.
- semiprime-recovery-2026-12-01/paired-norm-forward-source-and-joint-admission-2026-12-06.md — `7151a523910d96b0dba066bce56ee64dd0686b981ea36a029d9df15232d0191b`.
- semiprime-recovery-2026-12-01/bounded-pell-multipliers-and-balanced-inputs.md — `4a571d3bfd84aeff906114e655e18270cbe31320c45c823b5b1335d62b5b5949`.

No input, prior review, manuscript, or source file was modified. Only this new receipt was created exclusively. No build, Git operation, coefficient optimization, numerical experiment, source instance or historical stopped-task access was used.
