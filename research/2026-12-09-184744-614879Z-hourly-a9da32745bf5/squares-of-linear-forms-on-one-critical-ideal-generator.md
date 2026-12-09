# Squares of linear forms on one critical ideal generator

Let \(b\ge3\) be odd and \(L=\lceil\log_2(2b)\rceil\). Put \(R=\mathbb Z/b\mathbb Z\) and supply two primitive columns \(v_0,v_1\) for reference lines over \(R\). Draw a projective line \(Rz\) with weight \(\sqrt{D_0D_1}\), where \(D_i=\gcd(b,\det(z,v_i))\), and take \(z\) uniformly among its primitive generators. For two written integral linear forms \(a_1,a_2\) observe
\[
                  \bigl(a_1(z)^2,\ a_2(z)^2\bigr)\pmod b .
\]
Both words use the same \(z\). We give a polynomial-time computable divisor \(H\mid b\) whose factorization suffices to sample this ordered pair exactly in polynomial expected bit work. Conversely, independent draws at the original \(b,v_0,v_1,a_1,a_2\) factor \(H\) with \(O(L\log(2L))\) expected calls and polynomial expected arithmetic. [Critical two-reference line law and local counts](two-reference-fractional-tilts-of-cyclic-ideal-depths.md) · [Linear observations on one generator](linear-observations-of-critical-two-reference-ideal-depths.md)

## Visible digits and the divisor \(H\)

Write \(a_i=c_i l_i\), where \(c_i\) is the nonnegative integer gcd of the row entries and \(l_i\) is a primitive integer row. For a zero row choose \(c_i=0\) and \(l_i=(1,0)\). Set
\[
 M_i=b/\gcd(b,c_i^2),\qquad r_i=l_i(v_0).
\]
The observed coordinate gives exactly \(l_i(z)^2\bmod M_i\). Divide the canonical residue by \(\gcd(b,c_i^2)\) and invert the residual coefficient modulo \(M_i\) when \(M_i>1\). Multiplication by \(c_i^2\) recovers the original coordinate.

Write \(\operatorname{supp}_b(t)=\gcd(b,\gcd(b,t)^L)\) for the product of whole prime powers in \(b\) with base dividing \(t\), and let \(C=\operatorname{supp}_b(\det(v_0,v_1))\). On \(C\) the references coincide modulo each prime base. Form three pairwise coprime divisors of \(C\) as follows.

* Assign to \(H_1\) the powers with \(p\mid M_1,\ p\mid r_1\). From what remains assign to \(H_2\) the powers with \(p\mid M_2,\ p\mid r_2\).
* Put \(M=\gcd(M_1,M_2)\), \(\Delta=\det\left(\begin{smallmatrix}l_1\\ l_2\end{smallmatrix}\right)\), and \(g=\gcd(M,\Delta)\). Let \(H_{12}=\gcd(C/(H_1H_2),\operatorname{supp}_b(M/g))\).

Then \(H=H_1H_2H_{12}\). All assignments use gcd, support, and exact division without a prime list. On \(H_{12}\) both rows are visible and both \(r_i\) are units. At each \(p\mid H_{12}\), the valuation of \(g\) equals that of \(\Delta\), strictly below the available common precision \(v_p(M)\).

## Recovering factors from squared outputs

At \(p^a\parallel C\), let \(Z_p\) be the sum of local line weights. The probability of agreeing with the reference modulo \(p\) is at least \(1/4\); the total weight of all other reductions is \(p^a\), with equal weight \(p^{a-1}\) per reduction. Also \(Z_p/p^a\le L+4\). These local estimates follow from the two-reference depth table and include coincident references modulo \(p^a\). [Overlap estimates](linear-observations-of-critical-two-reference-ideal-depths.md#factoring-the-visible-overlap)

On \(H_i\), test divisibility by \(p\) of the observed \(l_i(z)^2\bmod M_i\) through a single gcd with \(H_i\). The row \(l_i\bmod p\) is nonzero, and its kernel is precisely the common reference reduction.

On \(H_{12}\), using any integer lifts \(w_i\) of the observed squares modulo \(M_i\), compute
\[
                  N=r_2^2w_1-r_1^2w_2,\qquad N/g\pmod {M/g}.
\]
Indeed \(N\) is known modulo \(M\) and \(g\mid N\), since on substituting the actual squares the difference of squares is
\[
        \Delta\,\det(z,v_0)\,[r_2 l_1(z)+r_1 l_2(z)] .
\]
Consequently at each \(p\mid H_{12}\), \(N/g\bmod p\) is a unit times the product of the last two factors. The second linear form takes the unit value \(2r_1r_2\) at \(v_0\bmod p\); its kernel is a single line distinct from the reference. Thus the test \(p\mid N/g\) admits the reference reduction and exactly one other reduction, including when \(p\mid\Delta\). Dividing by the known \(g\) first retains information from the higher common digits.

Saturate each of these three gcd tests within its assigned component and multiply their outputs. On every base of \(H\) the inclusion probability is at least \(1/4\). Exclusion has probability at least \((1-1/p)p^a/Z_p\ge 2/[3(L+4)]\), allowing the one extra reduction. CRT makes the base decisions independent. Each draw therefore separates any two distinct bases with probability at least \(1/[6(L+4)]\). Refine a partition of \(H\) by the returned whole-power cuts and verify terminal blocks by prime-power tests. A union bound on the at most \(L^2\) pairs after each number of independent draws gives \(O(L\log(2L))\) expected draws until every block is a prime power.

## Sampling the remaining digits

On \(b/C\) the two references are distinct at every base, so use the full critical line sampler and draw a uniform generator. On factored \(H\) use the local depth table and uniform generators. Consider the remaining component \(E=C/H\). A visible row has unit value at both references modulo each base where it is visible. Where only that row is visible one can sample its entire scalar on the corresponding whole-power component by the transverse-coordinate sampler, and keep the required digits. Ignore components on which neither row is visible. [Exact transverse scalar sampler](linear-observations-of-critical-two-reference-ideal-depths.md#sampling-a-transverse-coordinate)

Where both rows are visible, use the row with more digits, breaking ties in favor of row one. The bases where row two has more digits are detected by \(\operatorname{supp}_b(M_2/M)\), so at most two coprime blocks are needed. On one such block \(B\) write \(l_i\) for the more visible row and \(l_j\) for the other. Since \(B\) is coprime to \(H_{12}\) and lies outside \(H_1H_2\), one has \(\gcd(B,M)\mid\Delta\). The determinant identity for the two linear forms gives, as forms modulo \(\gcd(B,M)\),
\[
                         l_j=(r_j/r_i)l_i .
\]
The denominator is a unit. Draw the single transverse scalar \(l_i(z)\bmod B\), take its square at the requested precision, and obtain the other square by multiplying by \((r_j/r_i)^2\) at its own precision. CRT assembles the two components modulo \(M_1,M_2\), and multiplication restores the row contents. The procedure also generates the corresponding **linear** values \(l_i(z)\bmod M_i\) before squaring. In particular, for rows primitive modulo \(b\), the square pair and the linear pair have the same factoring equivalence.

The same test works for an explicitly listed bank on one generator. First assign to each base a first visible row vanishing at the reference, if one exists. On the remaining component test every pair as above and assign each detected base to the first such pair. These disjoint assignments use polynomially many support operations. Among the residual bases with at least one visible row, partition by the first maximally visible row. Comparisons \(v_p(M_i)>v_p(M_j)\) use the supports of \(M_i/\gcd(M_i,M_j)\). On each block all other visible rows are known unit multiples of the chosen row to their own precision, by the same determinant identity. For a row visible only on part of that block the identity is taken modulo the gcd of its own modulus with the block. One transverse scalar per block suffices, with polynomial work in the written bank size.

## A strict loss of precision

For any odd \(n\ge3\), take \(b=n^3\), identical references \(v_0=v_1=(1,0)^t\), and forms \(nx,\ n(x+ny)\) at \(z=(x,y)^t\). Both squared words equal \(n^2 x^2\bmod n^3\). Their common value varies, and the transverse scalar sampler generates it without the factors of \(n\). The unsquared words reveal \(x\bmod n^2\) and, by subtraction and division by \(n^2\), \(y\bmod n\). Testing \(p\mid y\) detects the reference at each \(p\mid n\); the same partition argument recovers every prime base. This example separates the two sampling interfaces at the level of their proved reductions.

The divided determinant and the precision comparison were developed in discussion with ROOT.
