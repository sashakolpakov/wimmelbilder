# Canonical power and Lucas residues as candidate polynomial-gcd moduli

This finite supplement compares whole-input residue policies with matched controls for the polynomial-gcd window search. A separate grader knew the two native primes. Arithmetic policies and control generation received only the public integer and, for matching, its publicly computed residue digits. There were 192 independently sampled disjoint-band prime pairs at each native bit length.

The five policies were \(2^n,5^n,2^{(n-1)/2},U_n(1,-1),V_n(3,1)\) reduced modulo \(n^2\). Each lifted residue and both of its base-\(n\) digits supplied two candidate moduli, using the raw value and a fixed offset. For each candidate \(M>1\) coprime to \(n\), and each \(G=X^2-X+1,X^2+1,X^2+X+1\), the grader calculated \((\log_2\gcd(G(z),M))^2/(2\log_2 M)\) for \(z=p,q\). These three polynomial values are pairwise coprime at an odd prime \(z\). The reported ratio sums the best gain per polynomial at the same \(z\), takes the better of the two native operands and divides by \(\log_2(n)/4\). The ratio is a balanced-input benchmark; the finite sufficient window condition includes additional terms.

For each arithmetic bank the experiment generated 31 control banks with matching base-\(n\) digit bands and digit residues modulo 24, preserving the algebraic recombination and row offsets for each control block. The synthetic blocks are independent across the five policies. The protocol makes no exchangeability assumption between arithmetic and control banks.

| Native bits | Banks | Mean ratio | Median | Maximum | Ratios at least 1 |
|---|---:|---:|---:|---:|---:|
| 20, arithmetic | 192 | 0.08361 | 0.07634 | 0.31340 | 0 |
| 20, controls | 5,952 | 0.08803 | 0.07808 | 0.50673 | 0 |
| 36, arithmetic | 192 | 0.02600 | 0.02218 | 0.08463 | 0 |
| 36, controls | 5,952 | 0.02558 | 0.02254 | 0.12479 | 0 |

No candidate modulus gave a proper gcd with the input in either arm. The arithmetic bank's mean rank among its 31 controls, counting strictly larger controls and half-weighting ties, was 16.32 at 20 bits and 15.07 at 36 bits. After removing all factors up to 97 from each grading gcd, the median in all four groups was zero. The largest remaining arithmetic ratios were 0.16218 and 0.06088. These came from a gcd of 2,203 with a low digit of \(5^n\) after offset and a gcd of 5,197 with the high digit of \(2^n\), respectively.

The unstripped 20-bit maximum used a Lucas high-digit gcd of \(12{,}994=2\cdot73\cdot89\) and low-digit gcd of \(39\). The corresponding 36-bit maximum used gcds \(67,13,9723\) from three Lucas rows. A congruence of an unreduced power modulo \(G(p)\) does not by itself control its canonical residue modulo \(n^2\): the difference is a multiple of \(n^2\), which is generally invertible modulo \(G(p)\). The experiment supplies individual gcd hits and a comparison at two sizes. It establishes no all-input large-gcd guarantee or asymptotic population bound for canonical residue policies.

The predeclared protocol SHA-256 is `bad47a0628a1772bad2084d51d695e4a4ef1a11f9a5a49103665201295d44ab8`. The Python 3 checker uses python-flint for primality and writes its JSON result to stdout. The saved JSON SHA-256 is `d3f58975fbf8f997a7c5da92a8809dde783cbd26a15d2529d42f92282d55f6ab`.
