# Independent whole review of unrestricted square Fourier power

**PASS.** I read the entire 78-line, 8,535-byte proof in unrestricted-square-fourier-power-all-inputs-2026-12-05.md, SHA-256 b0563e6dcca8d13586dce0ad948d86f1641f4972eddff597044f98bfbc3da3d2.

- The signed source yields \(f/N\) in expectation with the naming unit fixed. The nonzero Fourier coefficient reduces to two complete quadratic Gauss sums on the reduced denominator \(m\). The change \((x,y)\mapsto(x-y,x+y)\) is invertible at odd modulus and gives square magnitude \(m\). The prime Legendre ratio, the recurrence \(G_{p^e}=pG_{p^{e-2}}\), and CRT with fixed local unit scalings give exactly the Jacobi ratio, including even exponents. The cited absolute phase formula is consistent with Theorem 1.1 and Lemma 5.1 and is unnecessary for the power identity. [Murty–Pathak](https://ncatlab.org/nlab/files/RamMurtyPathak-GaussSum.pdf)
- A positive denominator exists for every eligible \(N\). A repeated prime supplies \(p^2<N\), and in the squarefree case either a positive local sign supplies a prime or two negative local signs supply a proper product. Each supported denominator is strictly between \(1\) and \(N\). Thus TV error at most \(1/12\) leaves factor probability at least \(11/12\). Counting residues by their reduced denominators gives the exact normalizer. The semiprime prefix accounts for the exclusion of \(k=0\) and works also at both endpoints \(h=0,N\).
- At a specified \(k\), the gcd, quotient, and Jacobi check really give the exact unnormalized weight efficiently. Positive weight already entails a proper gcd. The divisor-sum and semiprime prefix formulas do not acquire evaluation of the aggregate or a normalized draw. The signed spatial records and the pointwise queries are paid separately from the hypothetical sampler.
- For fixed \(d\), each fresh attempted call has the stipulated uniform expected-work and query bounds regardless of the prior attempt outcomes. The reach probability is at most \((1/12)^{j-1}\). This bounds the expected sum without assuming cost and success are independent within an attempt. Charging conditional record costs over all reached queries and allowing only verified early gcd exits preserves the reference-law lower bound. Perfect-power compression and proper splits give \(O(\log N)\) nodes by prime multiplicity. Thus the all-input expected bound is conditional on the stated sampler for every eligible pair. No sampler is acquired.

The relevant inherited notes were read in the earlier finite-law review, and I rechecked their exact bytes and the cited interfaces here.

| Input | SHA-256 |
| --- | --- |
| fixed-bin-factor-bit-readings.md | a546d1b5182a09c9d74e3f17673afe8e4082baf6d3c32d16d29ad10880bca6da |
| balanced-period-fourier-reduction.md | d04c93eb207b3f2d7799b5444471e5de2d19f6be63bc1481c5f2e7398e91da30 |
| all-input-unit-square-fourier-reduction-2026-12-05.md | eb69295456f9454fef3a996fda7e259714df6f0f8681a72c3d458287883af404 |

My separate access check preceded the proof. I contributed the exact semiprime prefix and normalization comparison and the distinction between public pointwise values and an acquired sampler. The review used no source draws, factor trials, simulations, builds, or stopped material. I made no change to the proof.
