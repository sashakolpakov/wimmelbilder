# Cube-root conductor cost for detuned divisor heat rows

Let \(M=dH\), with \(H\) a power of three between fixed positive multiples of \(\sqrt N\), \(d\ge1\) numerically charged, and \((N,M)=1\). Use rational frequencies \(\alpha,\beta\), rational \(\lambda,\mu\), \(p\ge0\), \(h=\log(2)/N\), and an integer \(K\ge C_0[p+\log(2N(1+|\lambda|+|\mu|))]\). Write \(e(t)=\exp(2\pi i t)\). For each frequency \(\theta\), choose an integer \(v_\theta\) nearest to \(M\theta\) and define \(C_\theta=M/(v_\theta,M)\). Then
\[
 \sum_{\substack{x,y\ge1\\xy\equiv N\bmod M}}
 (\lambda x+\mu y)[4e^{-hxy}(1-e^{-hxy})]^K e(\alpha x+\beta y)
\]
is computable to absolute error \(2^{-p}\) in
\[
 \bigl(1+C_\alpha^{1/3}+C_\beta^{1/3}\bigr)
 \operatorname{poly}(d,K,p,\log(2N),\text{written mark and frequency lengths}).
\]
The same bound holds with both operands strictly greater than \(A=\lfloor N/(2MK)\rfloor\). It is uniform in the detunings, including zero. In particular the worst conductor cost is \(N^{1/6}\) times a polynomial in the other parameters when \(d\) is polylogarithmic in \(N\). The inverse-detuning option in the base theorem still applies independently on either axis. [Rational additive operand marks and both lower endpoints](rational-additive-operand-marks-in-a-divisor-heat-bump.md)

## Quadratic phases on the retained rows

Use the compact window, two one-axis corrections, and beta-product bounds of the base theorem with both nearest modes retained. Its case \(A<2\) is covered by direct enumeration. On a small \(x\)-row the retained phase is
\[
                  e(\alpha x)e_C(t x^{-1}),\qquad
 C=C_\beta,\quad t=\frac{v_\beta}{(v_\beta,M)}N,\quad e_C(z)=e(z/C).
\]
Only \((x,M)=1\) contributes, and \((t,C)=1\) for \(C>1\). The base theorem provides ordinary polynomial approximants to the detuned row envelope on \(O(1+\log N)\) dyadic panels. This uses the disk bound for \(\prod_{j=K}^{2K} x/(x+i b_j)\), its first marked moment, and the factor \(x^{-2}\). Multiply by the known small-axis gate on its owned pieces. All degrees and coefficient bit lengths to the required accuracy are polynomial in the displayed parameters and \(\log C\). The bound remains valid for the multiplier with a hard endpoint, by clipping its interval and assigning the endpoint explicitly. Use \(C=1\) as a constant inverse phase.

For \(C>1\), put \(e_3=\operatorname{ord}_3 C\) and
\[
                         B=d\,3^{\max(1,\lceil e_3/3\rceil)} .
\]
Every prime dividing \(M\) divides \(B\). Also \(C\mid B^3\), since the part of \(C\) prime to three divides \(d\) and the power of three in \(B^3\) is at least \(3^{e_3}\). One has \(B\le3d C^{1/3}\). List \(1\le r\le B\), keeping precisely \((r,M)=1\). On \(x=r+Bj\) every site is a unit modulo \(M\), and the terminating geometric expansion gives
\[
    (r+Bj)^{-1}\equiv r^{-1}-Bj r^{-2}+B^2j^2 r^{-3}\pmod C .        \tag{1}
\]
All three inverse powers are taken modulo \(C\). Multiplying (1) by \(r+Bj\) verifies it directly. The full phase on this progression is therefore a rational quadratic in \(j\) inside \(e(\cdot)\), including the original term \(\alpha(r+Bj)\). The intervals in \(j\) are obtained by exact floors and ceilings. The construction uses the \(B\) integer representatives and the written dyadic or gate breakpoints. The transposed axis uses \(C_\alpha\).

On each nonempty interval shift \(j=j_0+k\), \(0\le k\le n\), handling \(n=0\) directly. Expand the transformed polynomial in normalized powers \((k/n)^i\), calling its coefficients \(c_i\). To sum the result, use the normalized moments
\[
                   \sum_{k=0}^n (k/n)^i e(a k+b k^2),
\]
with both rational phase coefficients reduced modulo one and the constant factor retained. Hiary's Theorem 1.1 gives these moments with error \(O(\nu^{c_1}\varepsilon)\) in polynomially many operations on polynomially many bits in \(\nu=(1+i)\log(n/\varepsilon)\), for absolute constants. [Hiary, *A nearly-optimal method to compute the truncated theta function, its derivatives, and integrals*, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

Include the log of \(1+\sum_i|c_i|\) and the log of the number of residue, panel and moment calls in the working precision. After the affine substitution and normalization the coefficient log bound grows polynomially in the numerical degree and the written endpoint and coefficient sizes, even on short intervals. Rational dyadic approximants to the envelope coefficients suffice as in the base theorem. If the phase coefficients are rounded for the moment algorithm, an additional \(O(\log(n+1))\) guard times an absolute constant bounds their accumulated error by the inequality \(|e(s)-e(t)|\le2\pi|s-t|\), using \(k^2\le n^2\) and \(n+1\) terms. Request sufficiently many further bits to absorb the theorem's polynomial factor in \(\nu\). All these bit costs remain polynomial in the printed parameters. The retained-axis inventory is linear in \(B\) times polynomial work. The compact part and the omitted terms have the original accuracy and cost bounds.

If some axes use the base theorem's omission rule, let \(\gamma\) be the minimum of 1 and the corresponding positive \(\|M\theta\|\). Use \(A=\lfloor\gamma N/(2MK)\rfloor\). The polynomial work can then also depend on numerical \(1/\gamma\), and only retained axes contribute cube-root conductor factors.

## Stride required for an exact quadratic phase

Take any \(C>1\), units \(t,r\bmod C\), and a positive stride \(B\) divisible by every prime in \(C\). For \(f(j)=t(r+Bj)^{-1}\bmod C\), the third forward difference satisfies the exact identity
\[
         \Delta^3 f(j)=\frac{-6t B^3}
                 {(r+Bj)(r+B(j+1))(r+B(j+2))(r+B(j+3))}\pmod C .      \tag{2}
\]
This follows by successive subtraction with common denominators, all of which are units. Agreement of \(e_C(f(j))\) with a real quadratic phase on four consecutive sites forces (2) to vanish there, hence \(C\mid6B^3\). Adding a real affine phase has zero third difference and preserves this implication. Conversely, if \(C\mid6B^3\), the third difference vanishes everywhere. The Newton formula with integer binomials then gives a global quadratic phase on integer \(j\) using any rational lifts of the first three difference coefficients. Thus the cubic divisibility used for (1) is sufficient and within the factor 6 of the necessary condition for this exact quadratic representation. This restriction concerns the chosen progression method and allows other algorithms or phases of higher degree.
