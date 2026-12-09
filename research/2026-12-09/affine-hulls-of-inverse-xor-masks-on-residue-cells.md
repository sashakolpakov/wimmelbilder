# Exact affine hull of inverse XOR masks on one binary residue cell

Fix odd \(N\), a width \(n\), a low-bit width \(2\le s<n\), and a canonical odd integer \(0<c_0<2^s\). Write \(H=2^s\). On the entire cell of odd residues \(c=c_0+Hu\) modulo \(2^n\), form \(q(c)=[N/c]_{2^n}\) by modular inversion and the physical bit mask \(m(c)=c\mathbin{\mathrm{XOR}}q(c)\). There is a polynomial-bit algorithm for the exact affine hull over \(\mathbf F_2\) of these masks. This includes cells with exponentially many input addresses.

The hull fixes precisely an initial segment of bits and permits arbitrary higher bits. Let \(j_0\) be the index of the first varying bit, or \(n\) for a constant mask. Then
\[
 s+1\le j_0\le\min(n,2s+1),\qquad \dim\operatorname{aff}\{m(c)\}=n-j_0 .
\]
The upper bound on \(j_0\) is sharp for every permitted \(c_0\). This is a statement about the affine hull. Its dimension does not count the masks actually attained. The proof uses the full modular cell before any factor-window or exact-product restrictions. [Full-cube bit recurrence](semiprime-recovery-2026-12-01/inverse-coordinate-ranges-and-boolean-degree.md#direct-boolean-expressions-do-not-stay-low-degree)

## Which initial bits are fixed

The low \(s\) bits of both words are fixed. Toggling the next input bit toggles the same inverse bit, since the linear coefficient of the inverse is odd. This also fixes mask bit \(s\).

Suppose \(n\ge2s+2\) and the mask were constant modulo \(4H^2\). At \(c_0\), increasing by \(H\) or \(2H\) flips exactly one formerly zero bit. For a fixed XOR mask the output increments are therefore \(\pm H\) and \(\pm2H\), respectively, modulo \(4H^2\). After dividing each by its step, both slopes are signs modulo \(2H\). For the actual inverse the slopes, interpreted with odd denominators, are
\[
 -\frac{N}{c_0(c_0+H)},\qquad -\frac{N}{c_0(c_0+2H)} .
\]
Their difference has 2-adic valuation exactly \(s\). No difference of signs is congruent to \(2^s\) modulo \(2^{s+1}\) for \(s\ge2\). Thus some mask bit of index at most \(2s+1\) varies.

To attain the upper bound take any positive odd \(N\equiv c_0(c_0-H)\pmod{2H^2}\). At \(c=c_0+Hu\) the inverse partner modulo \(2H^2\) equals \(c_0-H-Hu\), since the product differs from \(c_0(c_0-H)\) by \(-H^2u(u+1)\). The low \(s\) bits of the partner equal \(c_0\) and the next \(s+1\) are the bitwise complement of the corresponding bits of \(u\). The mask is constant at that precision. Together with the slope test this gives equality, also after truncation to any smaller width.

## Computing the hull from the cell

Compute \(q_0=[N/c_0]_{2H^2}\), \(B=\lfloor q_0/H\rfloor\), and an odd slope \(D\) from \(H D\equiv N/(c_0+H)-N/c_0\pmod{2H^2}\). At precision \(2H^2\) the inverse is exactly
\[
 q(c_0+Hu)\equiv q_0+HDu .
\]
Indeed the geometric expansion terminates after the quadratic term and \(H^2u^2\equiv H^2u\pmod{2H^2}\). In particular the high part of the inverse is \(B+Du\pmod{2^{s+1}}\).

For each \(1\le k\le\min(s+1,n-s)\), the mask is constant through width \(s+k\) precisely when \(B+Du\equiv u\mathbin{\mathrm{XOR}}[B]_{2^k}\pmod{2^k}\) for every \(0\le u<2^k\). Both sides are affine integer expressions in the individual bits of \(u\). Testing zero and each single-bit value therefore settles this identity. The largest successful \(k\) gives \(j_0=s+k\), using the slope bound if this reaches the cap \(s+1\). The fixed mask prefix is its value at \(c_0\). All inversions, bit tests and outputs have bit cost polynomial in \(n\) and the bit length of \(N\), including the explicit mask prefix.

To prove that there are no further affine equations, use the numbered recurrence (5) of the linked inverse-coordinate note. Writing \(g_j\) for mask bit \(j\), for \(j\ge3\) it gives
\[
 g_j=H_j+c_{j-1}(1+N_1+g_{j-1}),
\]
where \(H_j\) contains no \(c_{j-1}\). Since \(j_0\ge s+1\), after the first nonconstant bit each such fresh variable is free on the cell. The degree of the restricted Boolean function strictly increases at every step, by the monomial containing that fresh variable. Consequently the constant function one and all the suffix coordinates \(g_{j_0},\ldots,g_{n-1}\) are linearly independent. This proves the affine-hull formula, including the constant case.

A low-bit partition with \(s\) much smaller than \(n\) therefore leaves a large mask hull in every cell. The factor search for a supplied mask family can still benefit from restrictions imposed by the integer product, by the allowed operand ranges or by another paid source of masks. [Factor search from a supplied mask](factor-witnesses-from-runs-of-an-operand-xor.md)
