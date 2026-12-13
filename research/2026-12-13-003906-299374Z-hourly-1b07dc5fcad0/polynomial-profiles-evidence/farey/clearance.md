# Farey clearance for an interval site

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge2\), \(0\le z<n\), \(0\le H\le n\), and let \(D\) be a nonnegative integer. The terminal returns a verified proper divisor of \(n\), or certifies the absence of an index \(0\le j<H,\ j\ne z\) for which the reduced denominator of \((z-j)/n\) is a proper divisor \(b\le D\) of \(n\). Its bit cost is \((1+D\sqrt{H/n})\operatorname{poly}(\log n)\) after reading and clipping \(D\) to \(n-1\). A factor found at an auxiliary search site also satisfies this contract. An interval of invertible stride reduces to the displayed form by subtracting its offset and multiplying all addresses by the inverse stride. This preserves the gcd of each address difference with \(n\).

Empty intervals and \(D<2\) clear directly. In all other cases set \(A_0=2z-H+1\). A genuine index has primitive denominator–numerator coordinates \((b,k)\) with \(1<b\le D\), \(k/b=(z-j)/n\). Its image under the integral lattice embedding
\[
       (b,k)\longmapsto (2Hb,\ 2nk-A_0 b)
\]
has squared norm at most \(5D^2H^2\), since the second coordinate is \(b(H-1-2j)\). Use the enclosing disk of radius \(R=3DH\). The determinant of the image lattice is \(d=4nH\). Lagrange–Gauss reduction in the Euclidean norm supplies a basis \(u,v\) with \(\|u\|\le\|v\|\) and \(|u\cdot v|\le\|u\|^2/2\). Its pullback to the integer \((b,k)\) plane is unimodular.

A site \(su+tv\) in the disk obeys
\[
 |s|\le A=\left\lfloor R\|v\|/d\right\rfloor,\qquad
 |t|\le B=\left\lfloor R\|u\|/d\right\rfloor
\]
by taking determinants. All floors use integer square roots. If \(B=0\), the preimage primitivity condition leaves only \(u,-u\). Return a proper gcd of its first original coordinate with \(n\), or clear. In particular the self fraction \(0/1\) cannot mask a candidate on this line. Otherwise the rectangle has at most \(9R^2\|u\|\|v\|/d^2\le27D^2H/n\) points, since the sine of the basis angle is at least \(\sqrt3/2\).

Let \(b_u,b_v\) be the original denominator coordinates of \(u,v\). A proper gcd of either with \(n\) ends the search. If \(b_u=0\bmod n\), the key only depends on the shorter coordinate \(t\); inspect at most \(2B+1\) keys. If \(b_v=0\bmod n\), keep only the row \(t=0\). Both steps cannot be zero modulo \(n\), by unimodularity. In the remaining case let \(U=2A+1\) be the long side and \(W\) the retained row count. Divide the long side into blocks of length \(g=\lceil\sqrt{UW}\rceil\), allowing the last block to extend beyond the rectangle. There are at most \(W\lceil U/g\rceil\le2g\) starts. If \(g\ge\lfloor\sqrt n\rfloor\), full trial division through \(\lfloor\sqrt n\rfloor\) already fits the budget and a prime modulus clears. Otherwise \(b_u\) is a unit and \(g<n\).

Build the monic polynomial \(P(X)=\prod_{i=0}^{g-1}(X+i b_u)\bmod n\), evaluate \(P\) and \(P'\) simultaneously as two lists at all block starts, and test a gcd at each. At start \(x\), the only possible whole-modulus zero has index \([-x b_u^{-1}]_n\). If the index lies in the block, use \(P'(x)\), the product of the other factors. A corrected product with gcd \(n\) guarantees that some remaining factor has proper gcd, so scan just that one block and return the first such gcd. Global-zero blocks, nonprimitive points and block overhangs therefore cause no false clearance. The product and multipoint remainder trees use monic divisors and work over the composite residue ring. Coefficient packing gives fast convolution in the bit model; reversed monic divisors have unit constant term for series inversion. Their total cost, including one possible leaf scan, is \(g\operatorname{poly}(\log n)\). Gauss reduction has polynomial binary cost. This proves the invoice.

**Finite controls.** The uncapped input is the modulus, interval length, site and denominator cutoff. The test harness separately enumerates physical partners and verifies every reported factor by division. The main suite executed 149,520 exhaustive small cases including prime powers, 27 further semiprime fixtures and 144 affine coordinate checks. It recorded 83,266 factors on smaller cases with partners, 15,223 valid factors from cases without such a partner, and 51,031 certified clears. Eight dedicated panels test zero removal, composite gcds, repeated primes, negative steps and repeated evaluation points; two additional panels exercise a zero long-side increment. At a 150-bit modulus the bound-eligible planted case returned the divisor \(2^{61}-1\). In twelve separately registered 150-bit fixtures the thick branch compared up to 39,025 virtual sites using block lengths at most 198 and at most 350 evaluation starts. All twelve agreed with direct physical-interval grading.

The block polynomial method is the same monic-product and derivative arithmetic used in the classical factorial search and in previous bulk affine gcd tests. The interval-dependent unimodular reduction accounts for the new factor \(D\sqrt{H/n}\). For the fast factorial background see [Costa and Harvey, *Faster deterministic integer factorization*](https://arxiv.org/abs/1201.2116).
