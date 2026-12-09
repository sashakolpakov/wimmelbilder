# Renewed whole-manuscript reader audit

Reviewed 06 December 2026, 21:01 UTC by `/root/shared_coefficient_joint_yield`, at the user's renewed request for a side-agent assessment.

**Accepted without revision.** The current manuscript meets the requested standard of detailed, self-contained application proofs and natural mathematical exposition for a mathematically mature non-specialist. I found no remaining issue requiring a file/line edit. There are no proposed changes to the source or compiled package.

## Reading and continuity

I checked the applicable ancestor paths and the manuscript and report directories for `AGENTS.md`; none was present. I read the current README, the prior whole-reader report `plane-curve-final-independent-reader-2026-12-06T203031Z.md`, and `manuscript-final-reader-root-acceptance-2026-12-06.json` before beginning this pass. I then personally read all nine current TeX files end to end, including the bibliography: 1,713 lines and 85,207 source bytes. The earlier report supplied continuity, not a substitute for this reading.

I have reviewed preceding versions and this version before, so this is a renewed whole reading, not a blind first encounter. I did not author the latest two editorial clarifications. The 18:44 report binds the preceding 1,705-line version; the 20:30 report and this report bind the later 1,713-line text.

## Substantive findings

The introduction explains the affine/projective distinction, the numerical height versus binary input length, and the purpose of the local-to-global construction before entering the proof. Definitions used technically are supplied, including primitive representatives, smoothness, lattice determinant and index, monomial order, and the meaning of the compact generating-function output. Standard mathematical vocabulary is used without unnecessary elementary digressions.

I checked the principal non-obvious steps rather than relying on the previous verdict:

- `prime-bank.tex:12–72,107–150` explains content normalization, coverage by a nonzero bounded derivative, and every smooth lift. Euler's identity is applied without dividing by the degree, so primes dividing the degree are covered.
- `local-coefficient-lattice.tex:35–97,119–204,224–288` proves the local graph identity, the unequal coefficient congruences and index bound, the basis-size control, and the strict inequality forcing an integer value to vanish. The LLL length estimate is derived from the stated reduction conditions.
- `projective.tex:63–161` and `affine.tex:68–252` retain finite error terms and exact computable cutoffs. They account for numerical enumeration, binary arithmetic, auxiliary degrees and duplicate removal. No real-number oracle or shortest-vector oracle is assumed.
- `readout-and-scope.tex:13–160` explains why the resultant is nonzero and why rational factorization recovers every finite fiber and point at infinity. Singular points and rationally irreducible curves with multiple geometric components are explicitly handled.
- `readout-and-scope.tex:182–289` proves the polytope vertex argument, including lower-dimensional and empty cases, and states the fixed-dimension, boundedness and supplied-map hypotheses of the projection theorem. Weighting and overlaps are kept as algebraic identities with additional algorithmic accounting expressly required.

The stated HNF, LLL and rational polynomial-factorization guarantees in `preliminaries.tex:112–230` have the dimensions, arithmetic domain and input-length parameters needed by their applications. Rational polynomial factorization is explicitly distinguished from integer prime factorization. The prime estimate is applied within its stated range. These imported classical algorithms are precisely stated and cited; their foundational proofs are not reproduced. That is an appropriate self-contained boundary for this readership, and the manuscript proves the consequences specific to its listing algorithms.

The prose explains motivations and transitions where they matter and does not read as a collection of unexplained formulas or review receipts. Further examples of the general classical algorithms would be optional expansion, not a missing justification. The scope remains deterministic listing in a supplied finite box; neither the manuscript nor this acceptance establishes a factoring-source law or expected all-input quarter-exponent factoring.

## Verified current bindings

At the start of this pass and again before saving this report, all nine source hashes and the PDF hash and length matched the current editorial verification. This verifies continuity with the recorded build, not a new compilation or a fresh visual review of the rendered pages. The prior receipt records 23 pages.

| File | Bytes | SHA-256 |
|---|---:|---|
| `affine.tex` | 12956 | `703c63be60288bf3d9ec92b1e9dab1f46b1273f59ff5b701d7161301be50cb50` |
| `introduction.tex` | 7398 | `52eb49173d8e5e34c5870d15bf1ffda0922ed62101bc39056cf9ced60b10c446` |
| `local-coefficient-lattice.tex` | 14408 | `79e2143eef11892046bbbd8204f8a68a86afbc02759dbcf3c6278892a3aee80a` |
| `manuscript.tex` | 4382 | `79da5b2eab1dcf141f7c3d4e22ec455ad5c3d1c4c11a5d7f5fa7c517c3f495b6` |
| `preliminaries.tex` | 11496 | `7abb3389b76ccf0de2962fae350d12ebcccc9b95bde4d551cbbb2560059bb6c2` |
| `prime-bank.tex` | 7819 | `27a8c441fa87ef532f08abf04a3b6bc81d7a401ff724919f8b602081a0023e2a` |
| `projective.tex` | 8198 | `7b1d176fbba5b5b9428e73b0403426cb1051f463601a07ea90fbe91b2d261671` |
| `readout-and-scope.tex` | 17218 | `5244e55cabf6d994988f548216531822c3c126e2e577bf34be983a2667ffcfff` |
| `references.tex` | 1332 | `4e78c1d2e3e13bc5104b05bdb21f7a1f01a6a37f8840f76cde72b4260fb6478f` |
| `manuscript.pdf` | 353441 | `50e0dc5931199aa9bacd1ae48112f95a2fd800c3583872f89664732b33f993ce` |

The current `editorial-revision-verification-2026-12-06.json` is 3,546 bytes with SHA-256 `29e8e0df452693dfc9dac2cc53711855c23340a543ba1e0d3ec56d0b2ae1b8b9`. The prior root acceptance is 1,266 bytes with SHA-256 `872e9b9ee7b116848db491ddfbad99c9f2260b157559a33d2bab11eb92ebeeb3`; its bound 6,262-byte reader report has SHA-256 `0e65dd34d3e70367a90edd44745fba60692bce787d1f4013ae9913816e7c5e72`, independently checked this turn.

This separate report is the sole new artifact. No manuscript source, PDF, archive, prior receipt or verification record was changed. No primary-theorem proof was freshly re-audited, no formal verification or build was performed, and no factoring/source instance, experiment, Git operation, or historical stopped/unreviewed draft was accessed. The initial filename discovery listed preserved version paths; their contents were not opened.
