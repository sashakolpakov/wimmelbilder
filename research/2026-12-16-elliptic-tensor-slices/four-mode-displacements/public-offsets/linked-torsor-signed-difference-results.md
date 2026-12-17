# A torsor/twist section that checks both signs of the relative ordinate

On 28 size-matched balanced controls this section split **0/28 from the decimal modulus**. It tested 458,752 pairs of quadratic polynomials. All 28 resulting products had gcd one, as did the old linked section and the two individual-curve searches on the same operands. Every required chart was regular. The search also gives a positive order certificate on each input. After contraction both signed difference points have order greater than **32,896** at each prime divisor, with points interpreted over the quadratic extension when necessary. The ten-hour benchmark uses a different, previously frozen stream. [Protocol](linked-torsor-signed-difference-freeze.json) · [Decimal-only executable](linked-torsor-signed-difference.py) · [Sealed row hashes and aggregate](matched-section-checkpoint.json)

## Which relations the section detects

Use the modulus-derived linked torsor and its twist on \(E:y^2=x(x^2+A x+C)\). Let \(P\) and \(Q\) denote the marks after multiplication by \(2^{16}\operatorname{lcm}\{1,3,\ldots,255\}\). The right-hand mark is transported to \(E\) over the algebra obtained by adjoining \(\sqrt\lambda\), where the Jacobi symbol of \(\lambda\) is negative. Changing the sign of the square root interchanges \(P+Q\) and \(P-Q\). For each written \(i\) set \(x=x([i]P)\), \(z=x([i]Q)\). The right abscissa is available by public rescaling from the twist. On the finite chart with \(x-z\) a unit, the monic polynomial with roots \(x([i](P+Q))\), \(x([i](P-Q))\) is
\[
 F_i(T)=T^2-\frac{2((x+z)(xz+C)+2Axz)}{(x-z)^2}T
             +\frac{(xz-C)^2}{(x-z)^2}.
\]
The elliptic addition formula gives its trace and constant coefficient. A nonunit chart is checked for a proper gcd first.

Take \(i=1,\ldots,w\), \(j=2wk\), \(k=1,\ldots,w\), \(w=128\). A vanishing resultant of \(F_i,F_j\) at a prime is equivalent to at least one common choice of abscissa. Matching the same relative sign detects \([j-i](P\pm Q)=O\) or \([j+i](P\pm Q)=O\). Matching opposite relative signs detects
\[
 [j-i]P=\pm[j+i]Q\quad\text{or}\quad[j+i]P=\pm[j-i]Q.
\]
These are 40,172 distinct signed rational ratios before reduction modulo native point orders. Indeed the reduced fractions \(i/k\) have 10,043 distinct values, the map to \((j-i)/(j+i)\) is injective on those values, and the sign and reciprocal give four ratios. Scalar comparisons at \(i,j\) appear in the chart guards. Together with \(j-i,j+i\) they cover every scalar from 1 to \(2w^2+w\). Unit guards and unit resultants thus prove the order bound. At a nonsquare prime, Frobenius fixes \(P\) and negates \(Q\). A match there forces the two relevant multiples of the separate marks to be 2-torsion. At a square prime all four types are ordinary point relations on the same curve.

Form \(\prod_i F_i\) over the modulus and reduce it down the product tree of the giant quadratics. For a giant quadratic \(T^2+sT+t\) and a linear remainder \(a+bT\), the resultant is \(a^2-sab+tb^2\). One gcd aggregates the rectangle, with individual cells available for disambiguation if it finds a nonunit. This tests all four branches by one polynomial computation.

## Verification and timing

The complete run consumed 6.85 CPU seconds and 30.29 wall seconds on the shared host. Shared preparation took 9.69 wall seconds, the old linked rectangular section plus both individual comparators took 4.07, and the new quadratic section took 16.52. Equal table widths did not give equal computation times. On the 928-bit and 2,048-bit endpoints an independent implementation evaluated a differential ladder for \(P+Q\) in the quadratic algebra, multiplied the two literal norms for every cell, and reproduced both complete result residues. Neither replay needed a grading key. [Independent arithmetic](linked-torsor-signed-difference-audit.py) · [Endpoint results](linked-torsor-signed-difference-audit.json)
