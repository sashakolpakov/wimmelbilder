# Complete character batches for a dyadic affine feature

This note prices a complete batch of quadratic-root fibers with an additive-character weight. The batch may contain exponentially many parameter labels. Canonical real weights, hard physical clips and relative normalization are separate inputs; they are not supplied by the character identity.

## Statement and input cost

Let \(M=2^m\), \(m\ge1\), let \(N\) be odd, and supply \(J=2^j\mid M\), \(0\le j\le m\), and integers \(\beta,c_0,u,v\). Define
\[
 B(u,v)=\sum_{\substack{0\le x,y<M\text{ odd}\\xy\equiv N\pmod M\\x+\beta y\equiv c_0\pmod J}}
                    e_M(ux+vy),\qquad e_M(z)=e^{2\pi iz/M}.       \tag{1}
\]
Equivalently, this is the sum over all labels \(c=c_0+Jt\pmod M\), \(0\le t<M/J\), and all odd roots of
\(x^2-cx+\beta N=0\pmod M\), with \(y=[Nx^{-1}]_M\). Every pair occurs once. Neither \(\beta\) nor the phase coefficients need be units.

**Finite theorem.** The value (1) has an acquired expression with at most 32 roots of unity, each multiplied by a nonnegative integral power of two. Given an accuracy integer \(b\ge0\), it can be approximated to absolute error \(2^{-b}\) in polynomial bit work in \(m,b\) and the complete input encoding. There is no scan of \(J\), \(M/J\), or \(M\).

Consequently, a written weight
\[
              W(x,y)=\sum_{i=1}^{s}a_i e_M(u_i x+v_i y),        \tag{2}
\]
with rational complex coefficients, can be summed over the same batch in polynomial work in the whole list, \(m,b\). All coefficient heights and their absolute norm are charged. This statement is about absolute approximation, including when the sum is signed.

The proof uses the same high-digit orthogonality as the repository's [complete dyadic evaluator](matching-two-computable-modular-hyperbola-readings.md) and [explicit stationary expansion](sharp-witt-sections-and-kloosterman-alias-contraction.md). Classical complete prime-power evaluations and dyadic value formulas are recorded in S. Gurak, *Polynomials for Kloosterman Sums*, §3, printed pp.78–79, especially Proposition 3.1(i). [Primary PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C17D49BB776E751D07113FE0B67C5BCF/S0008439500007153a.pdf/polynomials_for_kloosterman_sums.pdf#page=8) The restricted-coset derivation below is included explicitly; no canonical weighted extension of that primary theorem is assumed.

## Compress the entire parameter batch

Because \(x\) is a unit, the affine-feature condition is equivalent to
\[
                       x^2-c_0x+\beta N=0\pmod J.              \tag{3}
\]
Its odd roots, viewed in \(\mathbb Z/M\mathbb Z\), are a disjoint union of at most four cosets
\(x\equiv a\pmod{2^\ell}\), with \(a\) odd and \(1\le\ell\le m\). These cosets and their depths are acquired in polynomial bit work.

For \(j=0\), use the single odd coset modulo two. If \(j\ge1\) and \(c_0\) is odd, the derivative \(2x-c_0\) is odd, so the odd root modulo two, if present, has exactly one Hensel lift at each precision. If \(c_0\) is even, complete the square:
\[
                  (x-c_0/2)^2=\Delta\pmod{2^j},\qquad
                  \Delta=c_0^2/4-\beta N.                     \tag{4}
\]
Use integer representatives to form this identity. If \(\Delta=0\pmod{2^j}\), the square roots form the single class \(0\pmod{2^{\lceil j/2\rceil}}\). Otherwise, an odd valuation of \(\Delta\) gives no roots. For \(v_2(\Delta)=2a<j\), write \(\Delta=2^{2a}d\), \(d\) odd. Each root \(r\) of \(r^2=d\pmod{2^{j-2a}}\) gives the class
\[
                      x=c_0/2+2^a r\pmod{2^{j-a}}.            \tag{5}
\]
There are at most four such roots; testing two lifts at successive precisions finds them without enumerating residues. The classes are disjoint. Delete any even class. This is the compressed quadratic-root operation also used in [fine sums on a congruence line](../fine-line-sums-with-factored-quadratic-congruences.md).

## Evaluate one complete odd coset

It remains to compute, for \(a\) odd and \(1\le\ell\le m\),
\[
 T_m(a,\ell;U,V)=\sum_{x\equiv a\ (2^\ell)}
                        e_{2^m}(Ux+Vx^{-1}),                  \tag{6}
\]
where the sum is over residues modulo \(2^m\). In (1), take \(U=u\), \(V=vN\).

Let \(g=\min(v_2(U),v_2(V),m)\), with zero valuations capped at \(m\). If \(g=m\), (6) is \(2^{m-\ell}\). Otherwise put \(n=m-g\), \(U_0=U/2^g\), \(V_0=V/2^g\), and \(\phi(x)=U_0x+V_0x^{-1}\pmod{2^n}\). At least one reduced coefficient is odd. If \(\ell\ge n\), the phase is constant and (6) equals \(2^{m-\ell}e_{2^n}(\phi(a))\). If \(\ell<n\), projection to modulus \(2^n\) gives exactly \(2^g\) identical lifts per admissible residue. In this case \(n\ge2\).

Set \(k=\lceil n/2\rceil\), \(r=\lfloor n/2\rfloor\). First suppose \(\ell\le k\). Write \(x=z+2^k t\), with \(z\) odd modulo \(2^k\), \(z\equiv a\pmod{2^\ell}\), and \(t\bmod2^r\). The expansion is exact:
\[
 \phi(z+2^kt)=\phi(z)+2^kt(U_0-V_0z^{-2})\pmod{2^n}.
\]
Orthogonality in \(t\) gives
\[
 T_m=2^{g+r}\sum_{\substack{z\bmod2^k\text{ odd}\\z\equiv a\ (2^\ell)\\U_0z^2\equiv V_0\ (2^r)}}
                              e_{2^n}(\phi(z)).               \tag{7}
\]
If the reduced coefficients have different parity there are no stationary units. If both are odd, the quadratic congruence has at most four roots modulo \(2^r\), and each has at most two lifts modulo \(2^k\). Acquire these at most eight representatives and filter by the supplied coset. This also covers the small values \(r=1,2\).

If \(k<\ell<n\), expand directly on \(x=a+2^\ell t\). Since \(2\ell\ge n\), all nonlinear terms vanish modulo \(2^n\), giving
\[
 T_m=2^{m-\ell}e_{2^n}(\phi(a))
       [U_0-V_0a^{-2}\equiv0\pmod{2^{n-\ell}}].               \tag{8}
\]
Equations (7)–(8), together with the constant cases, prove the claimed finite algorithm. They preserve the multiplicities of all original high lifts.

## Homogeneous quadratic chirps on the same complete batch

The same polynomial-bit operation also sums the weight
\[
                  e_M(Ax^2+Bxy+Cy^2)                         \tag{9}
\]
for arbitrary written integers \(A,B,C\). On the inverse graph the middle term is the constant \(BN\). With \(z=x^2\), the remaining phase is
\(Az+CN^2z^{-1}\pmod M\). Thus it suffices to acquire the square image, with its multiplicity, of each already compressed odd \(x\)-coset. This is not a general quadratic-plus-linear phase assertion.

For \(m\ge3\) and \(2\le\ell\le m-1\), squaring maps \(x\equiv a\pmod{2^\ell}\) onto
\(z\equiv a^2\pmod{2^{\ell+1}}\), exactly two-to-one. Indeed,
\[
 (a+2^\ell t)^2=a^2+2^{\ell+1}
                         (at+2^{\ell-1}t^2).
\]
The polynomial in parentheses has odd derivative and is a permutation modulo every power of two: each solution has a unique lift at each next precision. Reducing \(t\) from modulus \(2^{m-\ell}\) to \(2^{m-\ell-1}\) supplies exactly two lifts. This includes \(\ell=m-1\), when the image is the singleton \(a^2\pmod M\). For \(\ell=1\), all odd squares are precisely \(1\pmod8\), each with four preimages; this also follows by combining the two classes modulo four in the preceding argument. Therefore the contribution of a root coset to (9) is
\[
 e_M(BN)\begin{cases}
 4T_m(1,3;A,CN^2),&m\ge3,\ \ell=1,\\
 2T_m(a^2,\ell+1;A,CN^2),&m\ge3,\ 2\le\ell\le m-1.
 \end{cases}                                                   \tag{10}
\]
If \(\ell=m\), the original coset is a singleton and is evaluated directly. If \(m=1\) or \(m=2\), every odd square is \(1\pmod M\), so every odd coset contributes
\(2^{m-\ell}e_M(BN+A+CN^2)\). These cases cover every endpoint, including \(m=1,\ell=1\) and \(m=2,\ell=1,2\).

Equations (6)–(8) now evaluate (10) with the same at-most-32 phase inventory over all original root cosets. Coalescing equal square-image cosets is optional: the retained multiplicities already count each original pair once. A written linear combination of the chirps (9), or of these and (2), is charged term by term with the same coefficient-norm and absolute-precision invoice below. General simultaneous linear and quadratic marks do not reduce to (10), and are not supplied by this argument.

## Common powers supplied in binary

More generally, supply an integer \(k\ge1\) in binary and use the weight
\[
                         e_M(Ax^k+Cy^k).                       \tag{11}
\]
Put \(t=v_2(k)\); this valuation can be capped at \(m\). The substitution \(z=x^k\) gives the Laurent phase \(Az+CN^kz^{-1}\). For \(m\ge3\), the image and constant multiplicity of a root coset are as follows:

| Original coset | Image coset for \(z\) | Multiplicity |
|---|---|---|
| \(x\equiv a\pmod{2^\ell}\), \(2\le\ell\le m\) | \(z\equiv a^k\pmod{2^{\min(m,\ell+t)}}\) | \(2^{\min(t,m-\ell)}\) |
| All odd \(x\), \(k\) odd | All odd \(z\) | \(1\) |
| All odd \(x\), \(k\) even | \(z\equiv1\pmod{2^{\min(m,t+2)}}\) | \(2^{\min(t+1,m-1)}\) |

To justify the first row, write the coset as \(aH_\ell\), where \(H_\ell=\{1\pmod{2^\ell}\}\). For \(2\le\ell<m\), the valuation identity
\(v_2((1+2^\ell)^{2^r}-1)=\ell+r\) shows that \(1+2^\ell\) generates this cyclic group of order \(2^{m-\ell}\). Raising to the odd part of \(k\) is an automorphism, and raising to \(2^t\) has precisely the image and kernel in the table. The case \(\ell=m\) is the trivial group. Every odd unit is uniquely a sign times an element of \(H_2\); this proves the last two rows, including when the image is a singleton. For \(m\le2\), directly evaluate the at-most-two residues in each original coset. If \(k=0\) is requested, the phase is the constant \(e_M(A+C)\).

Each row reduces (11) to one multiplicity times (6), with \(V=CN^k\). Compute \(N^k\) and \(a^k\) modulo \(M\) by binary modular exponentiation. The complete batch therefore still uses at most 32 phases and polynomial bit work in the written exponent length, \(m,b\), and the other input heights. There is no numerical-\(k\) charge. Multiplication by any phase \(e_M(Bxy)\) only adds the constant factor \(e_M(BN)\). A written list of common-power terms is paid term by term; different exponents on \(x\) and \(y\), or simultaneous linear and quadratic terms within one phase, are not inferred from this reduction.

## Precision and scope of the acquired weight

There are at most four disjoint root cosets and at most eight phases per coset. Each phase has a rational angle with denominator at most \(M\), and its coefficient is at most \(M\). Polynomially many guard bits, including \(O(m)\), therefore suffice for absolute error \(2^{-b}\). Standard certified sine and cosine evaluation at a rational angle costs polynomial bit work. The exact output may be kept as this compact phase list; expanding the full cyclotomic field is unnecessary.

For (2), charge every written term. If \(A_1=\sum_i|a_i|\), a rational upper bound from the written coefficients supplies \(O(\log(1+A_1)+\log(s+1))\) extra precision bits before the final linear combination. Relative error \(2^{-b}\) for a nonzero aggregate additionally needs a certified lower scale \(\Lambda\le|\sum W|\); the required absolute accuracy then includes \(\log_2(1/\Lambda)\) when \(\Lambda<1\). No such scale follows from the stationary formula.

In particular, the integer character indices in (1) cannot be perturbed to arbitrary real frequencies while retaining (7): complete high-digit cancellation uses exact roots of unity. Differentiating the displayed integer-frequency formula is not a construction of canonical powers of \(x,y\), or of their mixed moments. Likewise a hard cap, a prefix, or the far-left Cauchy-profile weight must already occur in a priced representation before (2) can apply. A graph-\(L^1\) approximation to the actual weight must be certified at the required absolute or relative mass scale; its acquisition is not supplied here.

This is a complete signed batch operation, not a factorization algorithm. It neither scans the labels \(c\) nor assumes their individual root evaluations can be summed for free. The remaining problem is acquiring the actual canonical weighted batch, with its clipping and normalization, within the all-input \(L_N[1/4,O(1)]\) budget.
