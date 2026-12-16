# Native target counts for the eight-curve sections

The sealed scalar-window search found no divisors on the 48-bit control, the 928-bit size-matched control or the 928-bit challenge. After the search finished, the two control keys were used for a separate native-field grade. On **both controls**, each coordinate has exactly 70 rational scalar targets at the inert prime and zero at the split prime. The 70 original targets and the 70 doubled Kummer targets are disjoint on the active prime. A uniform scalar therefore yields a proper divisor with probability exactly \(70/r\) for one coordinate or \(140/r\) for either, where \(r\) is the active prime. [Sealed blind window search](cm-horizontal-eight-curve-window.json) · [Retrospective grade](cm-horizontal-eight-curve-local-grade.json)

For a given prime \(r\), compute the 70 degree-17 multiplication characteristic polynomials \(G_I(T)\) for the subset sums. The least common multiple of their monic \(\gcd(G_I,T^r-T)\) is exactly \(\gcd(\prod_I G_I,T^r-T)\), since the latter divides the squarefree polynomial \(T^r-T\). The grader used modular powering separately at degree 17 and recovered every distinct linear root of this least common multiple. An independent check evaluated the paired traces at all native rational roots of \(H_D\); the resulting sets gave the same counts and translated-window sizes. [Grading program](cm-horizontal-eight-curve-local-grade.py)

For each coordinate, the two fixed windows together contain 16,386 written scalar addresses. Consider adding one uniform translation to both windows. For each native target \(z\), the eligible translations form intervals of width 8,193 centered at \(z\) and \(z-\lfloor\sqrt n\rfloor\) modulo the active prime. Sorting the interval endpoints gives the exact number of successful translations. The other prime has no targets on either control, so every such translation gives a proper divisor. The chance of success is the tabulated count divided by \(r\).

| Control | Coordinate | Native targets at \(r\) | Successful translations | \(\log_2\) success probability, rounded |
|---|---|---:|---:|---:|
| 48-bit | Original | 70 | 1,116,416 | −3.2 |
| 48-bit | Doubled | 70 | 1,141,430 | −3.2 |
| 48-bit | Either | 140 | 2,104,496 | −2.3 |
| 928-bit matched | Original | 70 | 1,147,020 | −443.4 |
| 928-bit matched | Doubled | 70 | 1,147,020 | −443.4 |
| 928-bit matched | Either | 140 | 2,294,040 | −442.4 |

On the matched input, all \(140\cdot16{,}386\) target/address differences are distinct modulo the active prime. This reaches the union bound for this particular search. The reported probability concerns a uniform translation. The actual run used the fixed zero and integer-square-root windows.

For the hard challenge, the public derivative grade certified that all 1,190 geometric targets are distinct on each coordinate at both primes. Each of the 70 subset values at a given root \(x\) is a polynomial in \(x\) over the base field. On an extension, Frobenius carries that value to the value of the same subset at the conjugate root. Global distinctness therefore makes it rational precisely when the underlying root \(x\) is rational. The blind certificate alone gives 70 rational targets on the inert side and either 0 or 1,190 on the split side. This uses no challenge key. For native primes \(r,s\) in that order, the proper-hit probability of one uniform scalar is at most \(70/r+1190/s\) per coordinate. Under the additional size assumption \(\min(r,s)\ge\sqrt n/2\), this is at most \(2415/\sqrt n\); for the two translated windows the bound on the 928-bit challenge is below \(2^{-438.5}\) per coordinate. The size inequality is an explicit assumption in this last numerical bound.

The published receipt gives target counts, numbers of eligible translations and rounded binary logarithms of probabilities. Replay on the matched control requires authorized access to the private generated-control grading key. The blind source and its fixed-window outcomes were sealed beforehand with SHA-256 60fb82345d50315891a323cb137ce7799231a60ad69659679073db738e1f16f2.
