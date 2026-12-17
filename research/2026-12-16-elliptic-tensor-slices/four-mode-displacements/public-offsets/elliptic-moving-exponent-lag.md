# A macroscopic exponent lag for fixed-arity tensor powers

The [bounded-arity incidence theorem](elliptic-bounded-tensor-incidence.md) extends to the powers \(m=BN\pm\lfloor\sqrt N\rfloor+j\) with the same coefficient-height, arity, probe-degree and multiplier hypotheses and \(|j|\le P^{o(1)}\). For independent primes in a common dyad the probability of any proper factor in this entire bank is \(O(P^{-c})\). The lag has the size of a native prime on balanced inputs.

Use the preceding characteristic-zero expansion, grouping roots of unity using the residue of the actual \(m\) before either native reduction. Fix a native prime \(r\in[P,2P]\), the surviving congruence class and a Frobenius element \(\sigma\). At the other prime variable \(s\) the evaluated exponential sum now has terms
\[
       c_z z^j\,\sigma(z)^{Bs} z^{\pm\lfloor\sqrt{rs}\rfloor}.
\]
Take \(W=\lfloor P^{1/4}\rfloor\), \(D=\lfloor P^{1/12}\rfloor\) and \(H=\lfloor P^{1/24}\rfloor\). Subdivide the dyad of integer partners into consecutive intervals of length at most \(W\). The derivative of \(F(s)=\sqrt{rs}\) is between \(1/(2\sqrt2)\) and \(1/\sqrt2\), and \(|F''(s)|=O(1/P)\). At the left endpoint choose integers \(1\le b\le D\) and \(a\) with \(|bF'-a|\le1/D\) by Dirichlet approximation. For large \(P\) we have \(0<a<b\le Bb\). On each of the \(b\) residue classes put \(s=s_0+b\ell\). The real function \(F(s_0+b\ell)-a\ell\) is concave and has range
\[
        O\!\left(1+\frac{W}{bD}+\frac{W^2}{P}\right).
\]
Its floor visits each value on at most two intervals of consecutive integers. Consequently, on a total of
\[
      O\!\left(\frac{PD}{W}+\frac{P}{D}+DW\right)=O(P^{11/12})
\]
arithmetic pieces we have \(\lfloor\sqrt{rs}\rfloor=a\ell+c\). Discarding pieces with fewer than \(H\) indices costs an integer proportion \(O(P^{-1/24})\).

The bases on a remaining piece are \(b_z=\sigma(z)^{Bb}z^{\pm a}\). For representatives whose ratio \(u\) was not a root of unity, the ratio of these new bases also has infinite order in characteristic zero. In the multiplicative group \(K^*/\mu(K)\) the contrary would imply \(Bb\,\sigma([u])=\mp a [u]\). If \(v\) is the order of \(\sigma\), iteration gives \(((Bb)^v-(\mp a)^v)[u]=0\). This is impossible since \(0<a<Bb\) and the quotient is torsion-free. Coefficients absorb the start of the piece, and remain units wherever the original bases and coefficients are units.

For completeness take the union over all Frobenius elements and all \(O(D^2)\) pairs \((a,b)\). The exceptional-prime proof for the bounded-arity theorem now uses integer norms of numerator differences of powers of \(\sigma(u)^{Bb}u^{\pm a}\). Clearing its numerator and denominator costs \(O(BD)\) times the previous logarithmic height, including either sign. The resulting exceptional proportion is at most
\[
     P^{o(1)}D^3BH^2/P = O(P^{-1/6+o(1)})
\]
even for \(B\le P^{1/2+o(1)}\) on the prescribed sparse lists. Every other prime gives order greater than \(H\) for all required ratios. On each surviving piece of length \(L\ge H\), the same zero-set differencing bound \(U_t\le C_t H^{-1/2^{t-1}}\) applies with \(\ell\) as the variable, for each of the boundedly many actual-exponent residue classes. Sum by the piece lengths and restrict integer partners to primes at cost \(O(\log P)\). The discards, charts and both native roles preserve a negative power of \(P\).

This argument moves the exponent at fixed initially small-height eigenvalues. A change to the *section center* can change the eigenvalues themselves. [Independent isqrt-center pencil test](elliptic-four-pencil-results.md)
