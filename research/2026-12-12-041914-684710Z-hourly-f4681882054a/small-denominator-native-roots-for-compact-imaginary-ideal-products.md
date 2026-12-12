# Small-denominator native roots for compact imaginary ideal products

Let \(N>3\) be odd and nonsquare, and let \(O=\mathbb Z[\theta]\) with \(\theta^2=-N\). Write \(s(a+b\theta)=a\bmod N\). This is a ring map and \(s(\alpha)^2=\operatorname{Nm}(\alpha)\bmod N\). Supply invertible integral \(O\)-ideals by bases and a multiplication circuit using them. Binary nonnegative powers are allowed by repeated squaring. Write \(I\) for its output. Computing the basis of the expanded ideal could require more bits than the circuit size.

For a binary integer \(D\ge1\) we seek the set of residues
\[
 \left\{s(\alpha)d^{-1}\bmod N:\ \alpha\in I,\quad
 \operatorname{Nm}(\alpha)=\operatorname{Nm}(I)d^2,\quad
 1\le d\le D,\quad(d,N)=1\right\}.
\]
The following algorithm returns this entire set or a verified proper factor of \(N\), in \((1+D^2/\sqrt N)\operatorname{poly}(S)\) bit operations, where \(S\) counts the written bases, circuit, modulus and denominator bound. It computes residues and permits elements of any ambient content. Its cost charges the logarithms of the exponents and does not charge the logarithm of the expanded ideal norm. The ideals specified by the inputs fix the orientations at the auxiliary primes. This extends the earlier compact norm-power test by allowing a bounded square multiplier in the norm equation. [Compact height tests for signs in quadratic orders](https://github.com/sashakolpakov/wimmelbilder/blob/1481b7f258d0b42d38f767f5d81c4401cf2a4a58/research/2026-12-09-060137-167927Z-hourly-ff69d210c677/compact-height-signs-in-quadratic-orders.md)

## Keeping the class representative small

For a current explicitly represented invertible integral ideal \(H\) put \(A=[O:H]\). Its complex lattice has covolume \(A\sqrt N\) in the coordinates \((a,\sqrt N b)\). Gauss reduction finds a nonzero \(\beta\in H\) of least norm. The planar Hermite bound gives \(\operatorname{Nm}(\beta)\le(2/\sqrt3)A\sqrt N\). Define
\[
                   J=(\bar\beta/A)H,\qquad B=[O:J]=\operatorname{Nm}(\beta)/A.
\]
The identity \(H\bar H=AO\) for an invertible quadratic ideal implies \(J\subset O\). The index formula follows by scaling the covolume. In particular \(B\) is a positive integer with \(B<N\). If \(\gcd(B,N)>1\) this is a proper factor. In every other case
\[
                   H=(\beta/B)J,\qquad s(\beta/B)=s(\beta)/B\pmod N .
\]
The scalar on the right is defined even if the original norm \(A\) shares a prime with \(N\).

Represent a circuit ideal by \(J\) and the residue \(u=s(\lambda)\), where the actual ideal is \(\lambda J\) and \(\lambda\) has a denominator prime to \(N\). Multiply the two small ideals and the two stored residues at a product gate. Apply the displayed reduction to the product and multiply the stored residue by the new scalar. The same reduction initializes the input gates. Integer multiplication in the fixed basis and Hermite normal form compute the ideals. Each reduced basis in Hermite normal form has entries bounded by the index \(B<N\). A product of two reduced ideals has index below \(N^2\), so all intermediate bit costs after input reduction are polynomial in the written sizes. At no stage is \(\lambda\) for the expanded word needed as a rational number.

## Reading all unit-denominator residues

For the final pair \((J,u)\) let \(e_1,e_2\) be the basis of \(J\). The positive form
\[
                 F(m,n)=\operatorname{Nm}(m e_1+n e_2)/B
\]
is integer-valued because \((m e_1+n e_2)\subset J\) and the quotient has integral index for a nonzero element. Its metric covolume on integer pairs is exactly \(\sqrt N\). Use Gauss reduction to list primitive parameter directions with \(F(m,n)\le D^2\), keeping both signs. The centered-disk count gives \(O(1+D^2/\sqrt N)\) candidate tests. In detail, let \(l\) be the length of the short basis vector and \(h\ge\sqrt3\,l/2\) the spacing of its parallel lattice lines. Only the two primitive generators are examined on the central line. If a noncentral line meets the disk, then \(D\ge h\), there are at most \(2D/h\) such lines, and each requires at most \(1+2D/l\) tests. Here \(hl=\sqrt N\). [All-sheet denominator listing](https://github.com/sashakolpakov/wimmelbilder/blob/d72496b048ebeb34b07a890f5507268c2e155075/research/2026-12-12-041036-148810Z-hourly-2c764c43f150/listing-small-denominators-on-all-native-sheets-of-a-norm-conic.md)

Keep the exact positive squares \(F(m,n)=d^2\) with \((d,N)=1\), and emit the distinct values \(u\,s(m e_1+n e_2)/d\). Every emitted value is witnessed by the element \(\lambda(m e_1+n e_2)\) of the actual ideal. Conversely, if a parameter pair has common content \(t\), integrality of the primitive pair's form value gives \(t\mid d\). Since \(d\) is a unit, cancelling \(t\) preserves the residue and decreases the denominator. This proves completeness for distinct residues, even though expanding the witness coordinates may be impractical.

For example, a compact even ideal power has its half-power norm as a reference square root modulo \(N\), computable by modular exponentiation. The list tests every returned residue against both reference signs. A mixed sign is useful for factoring. The proof gives no general choice of power, ideal word or small denominator that produces a mixed sign on every input.
