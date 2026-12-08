# Dyadic group-ring involutions and coefficient cost

Complete quadratic sums give exact quotient involutions in the odd cyclic group ring over the 2-adic integers. Their idempotents have a precision-doubling recurrence. On semiprimes a constant coefficient of a mixed-word idempotent encodes a factor residue. Its initial residue polynomial singles out the hidden multiples, and the dense evaluator pays for the full number of exponents.

Work in \(\mathcal R=\mathbb Z_2[X]/(X^N-1)\) for odd \(N\). For a unit \(u\bmod N\), put
\[
 P_u=\sum_{y\bmod N}X^{uy^2}=1+2B_u,\qquad
 B_u=\sum_{y=1}^{(N-1)/2}X^{uy^2}.
\]
The equality follows by pairing \(y\) and \(-y\). Each \(P_u\) is a unit in \(\mathcal R\), with its inverse given by a finite geometric series at finite dyadic precision. [Earlier signed count parity](modular-unit-quadric-count-receivers.md#complete-fiber-and-parity-identities)

## Quotient identities and the mixed-word projection

Evaluate the integer polynomials at \(X=e(k/N)\) with reduced denominator \(m=N/\gcd(k,N)\). The complete Gauss sums give
\[
 P_u(e(k/N))/P_1(e(k/N))=(u/m)
\]
with value one at \(m=1\). The denominator is nonzero. Consequently \(P_u^2=P_1^2\) as an integer group-ring identity. The involutions \(R_u=P_uP_1^{-1}\) satisfy \(R_uR_v=R_{uv}\) and are invariant under \(X\mapsto X^a\) for \((a,N)=1\). The ratio assertions can be justified by multiplying by powers of \(P_1\) first, proving the resulting integer identities by Fourier evaluation and then canceling in \(\mathcal R\). The exponent map preserves the reduced denominator \(m\). [Complete Gauss ratios](unreduced-square-peaks-and-resolving-band-power.md#exact-rational-centers)

Define \(E_u=(1-R_u)/2=(B_1-B_u)P_1^{-1}\), so \(E_u^2=E_u\). Suppose now \(N=pq\) has distinct odd primes and \(u\) is a mixed word with \(\chi_p(u)=-1\), \(\chi_q(u)=1\). The negative ratio sign occurs exactly when \(p\nmid k\), including the full-denominator modes. The group-ring formula is
\[
 E_u=1-\frac1p\sum_{j=0}^{p-1}X^{jq},\qquad
 [X^0]E_u=1-1/p .
\]
Indeed the average over \(X^{jq}\) evaluates to one at \(p\mid k\) and zero elsewhere. Thus a supplied constant coefficient modulo \(2^r\) recovers \(p\bmod2^r\) by odd inversion. The binary reduction of \(E_u\) has support exactly the nonzero multiples of \(q\), and its constant coefficient and augmentation are both zero modulo two. This mixed-word projector differs from the Walsh-selected projector onto just one reduced denominator.

No naming table is required to select such a \(u\): the public condition \((u/N)=-1\) certifies that exactly one local sign is negative. Here \(p\) labels that negative-sign prime without assuming it is known. Uniform residue rejection selects a uniform such unit with probability \(\varphi(N)/(2N)\ge4/15\) per trial on an odd squarefree semiprime. A gcd and Jacobi computation price each trial in polynomial bit work; a proper gcd may instead end with a split. Thus the setup has constant expected trials. This does not compute the implicit binary support or any lifted constant coefficient.

## Precision doubling and state cost

Let \(e\) be any polynomial congruent to \(E_u\bmod2^r\). Replacing \(e\) by \(3e^2-2e^3\) gives the same idempotent modulo \(2^{2r}\), because the linear term of the error expansion at \(E_u^2=E_u\) vanishes. The binary seed is \(B_1-B_u\bmod2\). This gives \(O(\log(k+1))\) steps to lift the seed modulo \(2^k\). Each step uses a constant number of length-\(N\) cyclic products. Exact integer packing with blocks of \(O(k+\log N)\) bits followed by fast integer multiplication gives dense bit work \(\widetilde O(N(k+\log N)\log(k+1))\). Building the seed from the defining squares takes \(\Theta(N)\) visits and a length-\(N\) array.

A second exact expansion uses the common polynomial \(K=B_1+B_1^2=B_u+B_u^2\), from \(P_u^2=P_1^2\):
\[
 E_u=(B_1-B_u)P_1\sum_{j=0}^{\lceil k/2\rceil-1}(-4K)^j
                    \pmod{2^k}.
\]
Binary summation can compute this geometric polynomial by dense group-ring multiplication. The reduced number of levels does not supply a compact coefficientwise representation of \(K\) or of the seed. In particular, asking for \([X^h]P_u\bmod8\) at a unit exponent \(h\) already asks whether \(h/u\) is square modulo the semiprime, since the coefficient is zero or four. A signed combination may cancel individual coefficients, so this gate concerns a recurrence that requires those individual states.

The companion checked a divided recurrence which does have a cheap unit-address value. For every \(j\ge1\),
\[
 \frac{P_u^{2^j}-1}{2^{j+1}}
       \equiv B_u(X)+B_u(X^2)\pmod2.
\]
At \(j=1\) the divided expression is \(B_u+B_u^2=K\), and Frobenius gives the displayed reduction. If the divided expression at level \(j\) is \(D\), the next one is \(D+2^jD^2\), so its parity is unchanged. On the squarefree semiprime branch both coefficients on the right are even at every unit address: a represented unit has four roots before global negation pairs them. This first divided bit is therefore zero there. This observation does not evaluate coefficients of the mixed products above; two nonunit addresses can add to a unit address modulo \(N\).

Scalar evaluation in \(\mathbb Z/2^k\) with \(X^N=1\) only permits \(X=1\), because its unit group is a 2-group. This gives the augmentation rather than the constant coefficient. In a residue field of size \(2^r\), the order of a nontrivial evaluation root divides \(\gcd(N,2^r-1)\). A proper such gcd already provides a split. These observations concern the stated scalar evaluations, rather than other ring representations.

## A quadratic floor parity for the first constant bit

For the mixed word above, the bit \([X^0]E_u/2\bmod2\) has the exact public-input formula
\[
 \frac{p-1}{2}\equiv
 \sum_{y=1}^{(N-1)/2}
   \left(\left\lfloor\frac{2uy^2}{N}\right\rfloor
         -\left\lfloor\frac{2y^2}{N}\right\rfloor\right)
 \pmod2.                                                       \tag{1}
\]
To see this, sum \(E_u\bmod2=B_1-B_u\bmod2\) over the lower half of nonzero exponents. This counts exactly \((p-1)/2\) nonzero multiples of \(q\) in that half. In the defining square sums the same difference counts the upper-half hits for \(uy^2\) minus those for \(y^2\). None has zero residue for the indicated \(y\), since \(N\) is squarefree. The upper-half indicator for \(ay^2\) is \(\lfloor2ay^2/N\rfloor-2\lfloor ay^2/N\rfloor\). Reduction modulo two gives (1). Direct evaluation takes \(\Theta(N)\) terms of polynomial bit cost. The linear floor parity in Eisenstein's version of Gauss's lemma does not evaluate this quadratic sum. [Linear floor-sum identity](https://arxiv.org/abs/2102.08320)

The bit in (1) is also equivalent to one quadratic-residuosity decision. For a Jacobi-positive unit, assign sign \(+1\) if it is a square modulo \(N\) and \(-1\) otherwise. If \(N\equiv1\bmod4\), the local signs of \(-1\) agree, so this decision sign for \(-1\) is \(\chi_p(-1)=(-1)^{(p-1)/2}\). If \(N\equiv3\bmod4\), the local signs of \(-1\) are opposite. Multiplication by the mixed word \(u\) makes the signs of \(-u\) agree, and the decision sign for \(-u\) is \(-\chi_p(-1)\). This equivalence does not include a polynomial-time residue test. [Related finite-count residuosity gate](finite-fiber-divided-counts-and-torus-orbits.md#a-linear-signed-slice-and-a-character-bit)

## The signed half-interval Fourier expansion

Put \(H=(N-1)/2\), let \(I\) indicate the upper-half residues \(H+1,\ldots,N-1\), and define
\[
 \widehat I(k)=\frac1N\sum_{x\bmod N}I(x)e(-kx/N),\qquad
 D=\sum_{y=1}^{H}\bigl(I(uy^2)-I(y^2)\bigr).
\]
The parity of \(D\) is (1). Pairing \(y,-y\) gives the exact identity
\[
 D=\sum_{k\bmod N}\widehat I(k)
       \frac{P_u(e(k/N))-P_1(e(k/N))}{2}
   =-\sum_{\substack{k\bmod N\\p\nmid k}}
                       \widehat I(k)P_1(e(k/N)).          \tag{2}
\]
Indeed the Gauss ratio is negative exactly when the reduced denominator contains the nonsquare prime \(p\), equivalently when \(p\nmid k\). At zero the difference is zero. For each nonzero \(k\), the geometric series for \(\widehat I(k)\) has numerator \(1-e(-kH/N)\), up to a nonzero phase, and denominator \(1-e(-k/N)\). Both are nonzero because \(\gcd(H,N)=1\). The complete quadratic sum is also nonzero. Thus (2), after this word cancellation, has exactly \(N-q\) nonzero summands. This is at least \(2N/3\) for odd \(p\).

Each summand is individually evaluable without a factorization. For \(g=\gcd(k,N)\), \(m=N/g\), and \(a=k/g\),
\[
 P_1(e(k/N))=(N/m)\,\epsilon_m(a/m)\sqrt m,
 \quad \epsilon_m=1\ (m\equiv1\bmod4),\quad
 \epsilon_m=i\ (m\equiv3\bmod4).
\]
The gcd, Jacobi symbol, square root and geometric coefficient can all be computed to a prescribed absolute error with polynomial bit work in the written precision and \(\log N\). Direct evaluation of all the modes remains linear in their number. A proper gcd encountered along that enumeration can of course be returned immediately; this does not price a complete global sum at quarter cost. To recover parity by numerical rounding one must certify total error below \(1/2\) in the integer \(D\). Greater precision on a few summands does not by itself bound the omitted sum. No lower bound on a compressed evaluation or a different reciprocity identity follows from this direct expansion.

The quotient, precision lift and parity formula were checked in twelve toy modulus and precision pairs using \(N=15,35,77\) and precisions \(1,2,4,7\). These checks test the formulas. The recurrences do not supply the needed coefficient at quarter cost.
