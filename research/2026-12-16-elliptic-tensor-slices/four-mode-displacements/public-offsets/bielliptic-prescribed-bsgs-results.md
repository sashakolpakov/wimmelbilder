# An interval search for the four actual points on the prescribed horizontal row

The one-target baby-step giant-step search found a proper divisor on 19 of 160 ordinary balanced products using only each modulus. Direct consecutive indices on the very same row split none. The matched scalar root search split 10 at the same numerical index cap and 25 when allowed the same per-input CPU as the two elliptic trajectories. All three larger panels gave zero factors. The 160-input cohort was reused after the direct search had been graded.

Write \(s^2=D\), \(t=-hD,\ l=kh,\ w=kh^2\), and \(Z=(t+ls,ws)\). The local targets are \(\pm Z,\pm\bar Z\) in the one native field where \(D\) is square. The source constructs \(Z\) over the public quadratic algebra without choosing a square root modulo the unknown prime. The search moves a rational point \(Q\) on \(W^2=T^3+bT^2+acT+c^2\); the two starting points are the naturally projected \(Q_0\) and \(B=(0,c)\). Full construction and unit guards appear in the adjacent prescribed-row note.

## How the numerical index is recovered

Use \(M=512\) on all moduli. The \(M\) giant centers \(j_g=(2i+1)M\), \(0\le i<M\), together with offsets \(0,\ldots,M\) of either sign cover every integer from 0 to \(2M^2=524{,}288\). Store the baby abscissas \(x(j_bQ)\) for \(1\le j_b\le M\). For each giant \(G=j_gQ=(L,Y)\), test its abscissa as a center, then form the two polynomials
\[
 N_\epsilon(X)=\operatorname{Norm}_{s^2=D}
 \big[(ws+\epsilon Y)^2-(X+b+t+ls+L)(t+ls-L)^2\big],\qquad \epsilon=\pm1 .
\]
Where \(t+ls-L\) is a unit, these vanish at the abscissas of \(Z-G,Z+G\) or their conjugates. Thus a positive baby abscissa matches exactly when at least one of indices \(j_g-j_b,j_g+j_b\) reaches the marked four-point set. Checking both giant signs is necessary: the two baby signs distinguish neighboring indices, while the two giant signs distinguish the two target ordinate signs at positive indices. A one-sign implementation initially yielded 15 input splits; independent native logarithms identified the missing negative targets and the final solver tests and charges both signs.

Each norm is a quadratic polynomial computed by \(u+vs\mapsto u^2-Dv^2\). Multiply both quadratics at all giant sites, then evaluate the resulting degree-\(4M\) polynomial on the baby abscissas by multipoint evaluation. A nontrivial gcd opens its giant and baby and checks the indicated indices by actual elliptic multiplication over the discovered divisor. The marked abscissas are genuinely nonrational at the nonsquare prime; therefore a regular index cannot match both prime factors. Any addition denominator gcd is charged separately, and center hits are handled by their own numerical test. No group guard or center collision interrupted these panels.

For the scalar comparator, take an independently written starting residue \(v\) and search \((v+j)^2=D\) in the same interval \(0\le j\le2M^2\). Form \(\prod_{b=1}^{2M}((X+b)^2-D)\); evaluate it on \(v+2Mi\), \(0\le i<M\), and test the left endpoint separately. The degree is again \(4M\), with \(M\) arguments. Both approaches cost \(\widetilde O(M)\) ring operations per index interval including the root test. Two scalar lanes can reuse their product, as can subsequent intervals at the same \(N,D\).

The same fixed point gives a scalar criterion for the separate two-index experiment at **opposite parity**. Write \(iZ-\epsilon j\bar Z=Z+uB+vA\), \(u=(i-1-\epsilon j)/2,\ v=(i-1+\epsilon j)/2,\ \epsilon=\pm1\). For \(uB=(X,Y),vA=(U,sV)\), all four letters \(X,Y,U,V\) are base-ring coordinates obtainable on the curve and its quadratic twist. At three distinct finite points on each sheet the desired identity is collinearity. Its determinant on the sheet is \(C+sE\), with \(C=DlV+(U-t)Y\) and \(E=(t-X)V-lY-(U-X)w\). Thus the scalar norm \(C^2-DE^2\) tests an actual equality on either embedding. Coincident points require the tangent rule, and points at infinity require the group-law boundary case. This identity concerns the two-index transfer; the single-target benchmark below uses the marked \(Z\) directly.

## Results

| Panel | Inputs | Natural elliptic origin | \(B\) origin | Union | Two scalar intervals | Scalar portfolio within elliptic CPU | Elliptic CPU | Two scalar intervals CPU |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Independent balanced holdout | 160 | 14 | 8 | 19 | 10 | 25 | 3.449 s | 1.385 s |
| Historical RSA | 28 | 0 | 0 | 0 | 0 | 0 | 4.900 s | 3.006 s |
| Corrected hard RSA | 28 | 0 | 0 | 0 | 0 | 0 | 11.788 s | 7.021 s |
| Independent balanced hard-size | 28 | 0 | 0 | 0 | 0 | 0 | 11.786 s | 7.043 s |

The two elliptic origins produced 16 index hits each on the holdout. For example, on \(22{,}706{,}253{,}206{,}327\), the natural origin found the prime \(4{,}616{,}371\) at indices 160,994 and 223,782; division gives \(4{,}918{,}637\). The total process time including the common parameter source, both elliptic trajectories, and two scalar searches was 4.884, 7.926, 18.845 and 18.867 seconds on the four panels in table order. The initial direct sweep and its retrospective discrete logs are separate from these totals.

The CPU-matched scalar portfolio reuses its product and counts only whole intervals completed before that modulus's measured two-trajectory CPU allowance. Its last interval can vary across machines. Nine inputs split under both the elliptic search and the CPU-matched scalar portfolio; the two matched-cap scalar intervals shared six splits with the elliptic search. Thus moving the point produced some distinct genuine divisors under this protocol, while the elementary scalar test split more inputs in the overall time-matched run.

Finite grading uses disclosed factors only after the modulus-only search. On each of the 216 inputs with known factors the verifier constructs all four actual points in the favorable prime field and explicitly checks the two trajectories against them by signed point addition in the base field. On the 160 small inputs it also reconstructs the entire list of indices in range from independently computed subgroup orders and discrete logarithms. Scalar roots are checked directly against both square roots in the favorable field on all completed scalar intervals. The 28 corrected challenges have only the modulus-only search receipts and the Jacobi support theorem. The protocols, source and separate per-input JSON lines have the prefixes `bielliptic-prescribed-row`, `bielliptic-prescribed-bsgs` and `bielliptic-prescribed-cpu`.

