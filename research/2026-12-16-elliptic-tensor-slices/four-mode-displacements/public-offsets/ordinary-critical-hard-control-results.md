# Divisor tests for every harmonic of the reciprocal sum on hard controls

The original positive odd menu through 31 returned **0/28** on the challenge-size balanced controls from their decimal moduli. It tried 4,384 integer divisors in 1,096 distinct per-input residue classes. The largest certified absolute difference between an enrolled harmonic's mean and \(1/2\) is below \(2^{-466.73}\) on this panel. The archived challenge run returned **0/28** in 4,040 divisions. Both statements use the odd semiprime input law for the score. Integer division verifies factors directly. [Control rows](ordinary-critical-score-matched-hard.jsonl) · [Earlier challenge rows](ordinary-critical-previous-challenge-rows.jsonl) and [original endpoint law](ordinary-critical-score-grading-protocol.md)

## A screen covering all nonzero harmonics

Let \(D\) be the greatest prime at most \(\lfloor\sqrt n\rfloor/4\), and check \(\gcd(n,D)\). For the original unit-coefficient sum, put \(u=[Hp^{-1}]_D\), \(v=[Hq^{-1}]_D\) using least absolute representatives. With coefficients \(a,b\) on their respective axes replace these by \([aHp^{-1}]_D,[bHq^{-1}]_D\), where \(H,a,b\) are units. Independent endpoint choices treat the zero rank fairly. Each axis contributes a finite sine sum with absolute value at most \(1/|\sin(\pi u/D)|\) or \(1/|\sin(\pi v/D)|\). Since \(|\sin(\pi u/D)|\ge 2|u|/D\), the absolute gain in the normalized score is at most
\[
\frac{D^2}{2n|uv|}.
\]
This magnitude bound also holds after a fixed phase displacement. It concerns the mean of the written score for a harmonic selected before the fresh draw. [Original score and endpoint law](ordinary-critical-score-grading-protocol.md)

Write \(c=a/b\bmod D\). The two residues give \(u p^2\equiv n c v\bmod D\). If \(|uv|\le B\), divide \(u,v\) by their common divisor and choose their joint sign so that the reduced \(u\) is positive. Then \(u,v\) are coprime, \(m=uv\) is signed, and
\[
 (up)^2\equiv n c m\pmod D .
\]
Enumerate \(1\le |m|\le B\) and its coprime ordered factor pairs. For each root \(h\) test both classes \(\pm h/u\bmod D\) by division over the interval from 2 to \(\lfloor\sqrt n\rfloor\), assigning \(p\) as the smaller prime. An experiment without a prescribed axis order uses both \(c\) and \(1/c\). This screen uses no native ranks or score observations. Clearance proves \(|uv|\ge B+1\) for **every** nonzero harmonic, and therefore an absolute mean gain at most \(D^2/[2n(B+1)]\). For \(c=1\) and \(B=4096\) this is less than \(1/131104\). For a screened menu with \(H^2\equiv nm\bmod D\), \(|m|\le B\), the unreduced product also satisfies \(uv\equiv m\bmod D\), so that either \(uv=m\) or \(|uv|\ge D-|m|\), giving the stronger original bound on its written harmonics. [Modulus-only all-harmonic solver](ordinary-critical-all-harmonics.py)

## Random coefficient choices

For fixed \(p,q\), as \(H\) ranges through the nonzero field, \(v/u=(p/q)/c\bmod D\). Thus a uniform unit \(c\) admits some nonzero \(H\) with \(|uv|\le B\) with probability exactly
\[
 \frac{2\sum_{m=1}^{B}2^{\omega(m)}}{D-1}
\]
when \(2B^2<D\). Each prime power of \(m\) belongs entirely to the numerator or denominator of a reduced positive fraction. Both signs are allowed. Equality of two such fractions modulo \(D\) forces integer equality by the cross-product bound. Conversely each reduced representative is attainable by a choice of \(H\). At \(B=4096\) the numerator is 47,906. On the smallest \(D\) in the matched panel, the chance for even one of a million uniform choices to admit a short product is at most \(4.85\times10^{-129}\) by the union bound. This is an exact count of eligible slopes and an upper bound for a large score gain. The outcome for a deterministic elliptic slope requires its own divisor test.

## End-to-end results on the 28 size-matched controls

| Written coefficient ratio | Hard controls split | Classes tested | Exact trial divisions |
|---|---:|---:|---:|
| One, all signed reduced products through 4,096 | 0/28 | 1,363,680 | 5,454,720 |
| Both ratios from the elliptic sections, same bound | 0/28 | 2,738,392 | 10,953,568 |

The elliptic test starts from the decimal modulus. It computes \(x([M]P)\) and \(x([M]Q)\) on \(y^2=x^3-1156x\) with \(P=(-16,120), Q=(-2,48)\) and \(M=\operatorname{lcm}(1,\ldots,2048)\). It forms the canonical sum and difference modulo \(n\), then uses their ratio and its reciprocal modulo \(D\). All 56 ratios were defined. An independent projective implementation reproduced the counts on the 928-bit and 2,048-bit controls. [Original slope rows](ordinary-critical-all-harmonics-matched-hard.jsonl) · [Elliptic runs and verification](ordinary-critical-cross-slice-results.md)

After sealing each blind search, the grader used the known factors to compute the minimum of \(|uv|\) over every nonzero \(H\) by continued fractions. The worst absolute mean-gain cap on the original slope was approximately \(2^{-456.65}\). For the two elliptic slopes the worst was approximately \(2^{-458.98}\). The smaller of the two elliptic minimum products improved on the unit slope on 17/28 controls, with a median improvement of 0.54 bits. These are bounds on the specified score. They do not require a sampling model for how the deterministic elliptic slopes were selected. [Aggregate post-seal diagnostics](ordinary-critical-aggregate-diagnostics.json)

## A divisor search for a harmonic with a large centered product

For any written units \(a,b,H\), compute \(m_0=[abH^2/n]_D\). The unknown signed product is \(uv=m_0+tD\) for an integer \(t\). For each written \(t\) let \(w=m_0+tD\) and \(K=n|w|\). If this lift is the true one, the positive integer \(X=p|u|\) divides \(K\), and \(X\equiv\pm aH\bmod D\). Since \(p\) is the smaller prime and \(|u|<D<q\), its gcd with \(n\) is exactly \(p\). This gives an exhaustive test of each selected lift even when its integer factorization is unknown.

Choose the first positive multiplier \(L\) coprime to \(KD\) with \((LD)^3>K\). Enumerate the lifts of both signed classes to coprime classes modulo \(LD\). For \(K>LD\), PARI's `divisorslenstra` returns every positive divisor in each such class. If the modulus is at least \(K\), the residue itself is the only possible positive candidate in a nonzero unit class. All the hard-control calls satisfied the strict PARI preconditions. Clearance for every \(|t|\le T\) gives an absolute gain bound of \(D^2/(2n((T+1)D-|m_0|))\). This clearance is specific to the written harmonic, while the preceding short-product test covers all harmonics for its written slope. [PARI divisor-progression specification](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Arithmetic_functions.html#divisorslenstra)

A separate frozen modulus-only run tested the three ordered coefficient pairs \((1,1),(A,B),(B,A)\) on every control. Its harmonics were a SHAKE256-derived unit and the public \(x([M]P)\), each written before the search. All 168 settings were defined. The five lifts \(t=-2,\ldots,2\) gave **0/28**, with 4,196 target progression searches in 30.36 seconds. Each of the 840 lift checks also searched a progression containing a known divisor of the same \(K\) as an integrity check. All 840 returned that divisor. No target class contained a divisor of its \(K\). The largest absolute score cap across these specific settings was below \(2^{-468.06}\) using only \(n\). The SHA-256 of the row file is `bc25ada86cd4b5a91465750a0b16865e158a15ed9e77d302e97408155428351c`. [Frozen settings](ordinary-critical-winding-freeze.json) · [Decimal-only solver](ordinary-critical-winding.py) · [Per-control output](ordinary-critical-winding-matched-hard.jsonl)
