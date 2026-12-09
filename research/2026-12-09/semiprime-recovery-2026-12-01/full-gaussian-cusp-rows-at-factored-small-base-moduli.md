# Full Gaussian cusp rows at factored small-base moduli

The full Gaussian cusp-row source extends from supplied prime squares to supplied factored moduli whose prime bases have an affordable numerical size. It retains the nonconstant transformed modes. It also permits the input-dependent even modulus in [the fully factored resonance construction](factored-resonances-with-an-input-dependent-even-modulus.md). The analytic operation is the one in [Gaussian cusp rows with prime-square denominators](../gaussian-cusp-rows-with-prime-square-denominators.md); the new ingredient below is a deterministic local evaluator at every odd prime power, including odd exponents and degenerate arguments.

Let \(q\) be an even positive integer, \(m=\lceil\log_2q\rceil\ge12\), and \(N\) an integer with \(0<N\le q/(64m)\). Take \(8m\le V\le16m\), with \(V\) rational or \(V=2\pi m/\log2\), and put
\[
 W=8\sqrt m,\quad t=2\pi V/q,\quad
 e(z)=\exp(2\pi iz),\quad
 A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau).
\]
Supply an odd \(c\le\sqrt{q/m}\) with its complete prime-power factorization, and assume \(\gcd(c,q)=1\). Let \(P\ge2\) bound every prime dividing \(c\). The unnormalized row is
\[
 Z_c=\sum_{h\bmod c}^{*}\ \sum_{\substack{a\in\mathbb Z\\a\ \mathrm{odd}}}
 e(-Na/q)\exp\!\left[-\frac{(a-qh/c)^2}{2W^2}\right]
 A((a+iV)/q).
 \tag{1}
\]
Changing a representative of \(h\) translates the odd grid by a multiple of the even integer \(q\), leaving the row unchanged.

**Finite source.** For every integer \(b\ge0\), \(Z_c\) is computable to certified absolute error \(2^{-b}\) in deterministic bit work polynomial in \(m,b+1,P\), the factorization encoding, and the written length of \(V\). The cost is numerical in the prime bases, not in \(c\) or its prime-power factors. A written list of \(K\) such denominators is charged by \(K\) times this per-row polynomial bound. A rational complex weighted sum is paid with the same list invoice and the coefficient norm/height guard stated below. The source neither enumerates all divisors of an unspecified integer nor prices a hard interval or a cusp ownership mask.

## Complete Kloosterman values at a known odd prime power

Write
\[
 \mathrm{Kl}_d(A,B)=\sum_{x\bmod d}^{*}e((Ax+B\bar x)/d),
\]
with \(\mathrm{Kl}_1=1\). First let \(d=p^e\), where \(p\) is an odd supplied prime. Compute \(v=\min(v_p(A),v_p(B),e)\), using \(v_p(0)=+\infty\). If \(v=e\), the answer is \(\varphi(p^e)\). Otherwise, putting \(f=e-v\),
\[
 \mathrm{Kl}_{p^e}(A,B)
   =p^v\,\mathrm{Kl}_{p^f}(A/p^v,B/p^v).
 \tag{2}
\]
This follows by projecting units modulo \(p^e\) onto units modulo \(p^f\); each fiber has \(p^v\) elements. Hence at least one reduced argument is a unit.

For \(f=1\), sum the \(p-1\) unit terms directly. For \(f\ge2\), put
\[
 R=p^{\lfloor f/2\rfloor},\qquad S=p^{\lceil f/2\rceil},\qquad RS=p^f.
\]
Writing a unit as \(w+St\), with \(w\bmod S\) a unit and \(t\bmod R\), gives
\[
 (w+St)^{-1}\equiv w^{-1}-Stw^{-2}\pmod{p^f},
\]
because \(S^2\) is divisible by \(p^f\). The \(t\)-sum is an exact character orthogonality, so
\[
 \mathrm{Kl}_{p^f}(A,B)
 =R\!\!\sum_{\substack{w\bmod S\\p\nmid w\\Aw^2\equiv B\pmod R}}
       e((Aw+B\bar w)/p^f).
 \tag{3}
\]
If exactly one argument is a unit, the root condition is impossible even modulo \(p\); the sum is zero. If both are units, enumerate the at most two roots of \(Aw^2=B\bmod p\), at numerical cost \(O(p)\), and lift them to roots modulo \(R\). The derivative \(2Aw\) is a unit, so each digit of each lift is uniquely obtained by one linear congruence. There are at most two labels in (3) when \(f\) is even. When \(f\) is odd, each root modulo \(R\) has \(p\) lifts modulo \(S=pR\), so there are at most \(2p\) labels. Evaluate those labels directly, taking \(\bar w\) modulo \(p^f\). There is no scan through \(p^{f/2}\). All exponentiation and phase reduction use binary integers of \(O(\log d)\) bits.

For the complete factorization \(c=\prod_i d_i\), put \(D_i=c/d_i\) and \(u_i=D_i^{-1}\bmod d_i\). The Chinese remainder theorem gives
\[
 \mathrm{Kl}_c(A,B)
   =\prod_i\mathrm{Kl}_{d_i}(Au_i,Bu_i).
 \tag{4}
\]
Each factor is evaluated separately; no Cartesian product of local root labels is formed. Formula (4) is just the factorization
\(e(z/c)=\prod_i e(zu_i/d_i)\), applied to the independent unit residues and their inverses.

The normalized local values \(\mathrm{Kl}_{d_i}/d_i\) have modulus at most one. For requested absolute accuracy \(2^{-b_K}\), with integer \(b_K\ge0\), and \(\omega\) factors, approximate each normalized value to error at most
\[
 2^{-[b_K+\lceil\log_2c\rceil+\lceil\log_2(\omega+1)\rceil+4]}.
 \tag{5}
\]
Telescoping the product, with intermediate magnitudes at most \((1+\delta)^\omega\), then multiplying by \(c\), gives absolute error below \(2^{-b_K}\) for (4). The common-valuation prefactor in (2) is kept exact. Root absence and the fully zero-argument branch are exact; no relative-accuracy assertion is made when a complete sum cancels. Each root-of-unity evaluation in (3) receives the additional logarithmic guard for at most \(2p\) terms, and the \(f=1\) branch for at most \(p-1\). This proves a deterministic cost polynomial in \(P,\log c,b_K+1\). It works for negative, zero, or large binary arguments after reduction modulo \(c\). Supplied prime factorizations can be verified within this invoice. The Ramanujan value is also exact from
\[
 c_{p^e}(A)=p^e{\bf1}_{p^e\mid A}
             -p^{e-1}{\bf1}_{p^{e-1}\mid A}
\]
and multiplicativity.

## Actual Gaussian modes and their truncation

For \(s=a-qh/c\), set \(G(s)=\exp[-s^2/(2W^2)]\) and
\[
 \begin{aligned}
 B_c(s)&=\frac1{24}\left(1-\frac{q^2}{c^2(s+iV)^2}
                         -\frac{6iq}{\pi(s+iV)}\right),\\
 f_0(s)&=G(s)B_c(s),\\
 f_\ell(s)&=G(s)\frac{q^2}{c^2(s+iV)^2}
       e\!\left(-\frac{\ell q}{c^2(s+iV)}\right)\qquad(\ell\ge1).
 \end{aligned}
\]
The exact modular transformation gives
\[
 G(s)A((a+iV)/q)
   =f_0(s)+\sum_{\ell\ge1}\sigma_1(\ell)e(-\ell\bar h/c)f_\ell(s).
\]
This is the same identity used by the linked Gaussian source. It requires a reduced cusp, not a dyadic \(q\). Define
\(\widehat f(v)=\int_{\mathbb R}f(s)e(-vs)\,ds\). Poisson summation on
\(s=1-qh/c+2\mathbb Z\) gives
\[
 Z_c=\frac12\sum_{j\in\mathbb Z}(-1)^j
 \left[
 c_c(n_j)\widehat f_0(v_j)
 +\sum_{\ell\ge1}\sigma_1(\ell)
       \mathrm{Kl}_c(n_j,\ell)\widehat f_\ell(v_j)
 \right],
 \quad n_j=N+jq/2,\quad v_j=N/q+j/2.
 \tag{6}
\]
Here \(n_j\) is an integer because \(q\) is even. The grid translation contributes
\((-1)^j e(-jq h/(2c))\); combining it with the projector and the mode character gives (6), using simultaneous negation of both Kloosterman arguments. No factorization of \(q\), numerical \(q\)-array, or missing conductor inventory is imported.

For completeness, the analytic bounds needed to use (6) are uniform in the present modulus class. If \(|\operatorname{Im}s|\le V/2\), write \(y=V+\operatorname{Im}s\) and
\[
 h_y(x)=\frac{qy}{c^2(x^2+y^2)}.
\]
The reciprocal exponential in \(f_\ell\) has modulus \(e^{-2\pi\ell h_y(x)}\), never an exponentially growing upper-strip factor. Since \(c^2\le q/m\), \(y\asymp m\), and \(\sigma_1(\ell)\le\ell^2\),
\[
 1+h_y(x)^{-1}\ll1+x^2/m^2,\qquad
 \sum_{\ell\ge1}\sigma_1(\ell)e^{-2\pi\ell h_y(x)}
 \ll(1+h_y(x)^{-1})^3.
 \tag{7}
\]
The Gaussian therefore dominates the entire mode series on the real tails. Shifting the Fourier integral by \(-\operatorname{sign}(v)iV/2\), without crossing the pole, gives
\[
 |\widehat f_0(v)|+
 \sum_{\ell\ge1}\sigma_1(\ell)|\widehat f_\ell(v)|
 \ll W\left(1+\frac qV+\frac{q^2}{c^2V^2}\right)
       e^{V^2/(8W^2)-\pi V|v|}.
 \tag{8}
\]
At \(v=0\), use the real-line bound. Absolute convergence and the displayed interchanges follow from (7)--(8). These estimates use only \(q\le2^m\), evenness, the size guard on \(N\), and the stated \(V,c\) ranges.

For raw error \(2^{-b}\), the explicit finite invoice is
\[
 |j|\le J=O(1+b/m),\qquad
 |s|\le T=O(W\sqrt{b+m+1}),\qquad
 1\le\ell\le E=O((b+m+1)^2/m).
 \tag{9}
\]
Choose the absolute constants large enough to allocate, for example, \(2^{-b-4}\) to each tail. First (8) and \(|\mathrm{Kl}_c|\le c\) truncate aliases. Next (7) truncates the real tails of the *entire* mode sum, before any mode truncation is used there. In the retained core,
\(h_V(s)\gg m/(b+m+1)\), so an elementary exponential tail with polynomial coefficients truncates \(\ell\) at \(E\). A sieve supplies every \(\sigma_1(\ell)\), \(\ell\le E\). All factors polynomial in \(q\), and hence their logarithms \(O(m)\), are absorbed into the constants and guards in (9).

Each retained integral is computed on real panels of length at most \(1/4\). Fixed enlarged disks avoid \(s=-iV\); the reciprocal exponential is bounded by one, the Gaussian/rational factors by \(O(q^2)\), and the Fourier factor grows by at most \(e^{O(1+J)}\). Real-node polynomial interpolation of degree polynomial in \(b,m\), followed by exact polynomial integration, therefore gives certified absolute error. Arguments at the nodes have polynomial bit lengths; ordinary phase reduction and discarding certified tiny positive exponentials suffice. Equations (2)--(5) acquire every complete finite sum in (6). The number of modes, aliases, panels, interpolation nodes, and finite-sum calls in (9) is polynomial in \(m,b+1\). Guard bits \(O(m+\log(b+2)+\log(P+2))\), in addition to the requested bits, pay their products and sums. This proves the finite source including all nonconstant modes, rather than replacing them by zero.

For a written list \((c_i,\alpha_i)_{i=1}^K\) with rational complex coefficients and \(A_1\ge\sum_i|\alpha_i|\) known, obtain each row to error \(2^{-b}/\max(1,A_1)\) and combine them. A bound using coefficient bit height is enough. The list count \(K\), the norm guard \(\log_2\max(1,A_1)\), and the factorization encodings are all charged. Multiplying by the native normalization \(2e^{tN}/q\) is also paid; here \(e^{tN}\le e^{\pi/2}\). No conditioning of a signed total is inferred from these absolute bounds.

## The constructed all-input family

For the factored \(M\) and even \(q=2(N+M)\) in the linked construction, every prime base is at most \(\max(3,p_r)=\operatorname{poly}(L)\), and \(\gcd(M,q)=1\). The same divisor bin can also furnish moderate denominators. Put \(X=\sqrt{q/m}\), choose the largest \(e'\ge0\) with \(2Y3^{e'}\le X/2\), and use the most populated exact score class among its scaled bin divisors, prescribing the exponent of \(3\) to be \(e'\). For all sufficiently large inputs \(e'\) is permitted by the exponent in \(M\), because \(P_0=N^{o(1)}\) while \(M\asymp NL\). The exact score bounds place the whole class, including all extra members, in
\[
 X/14\le c\le X.
\]
It has at least \(L^4\) members and at most \(2^r=\operatorname{poly}(L)\), with known factorizations. Thus their full Gaussian rows, or a written weighted sum, are acquired in polynomial work for polynomial requested bit precision. At \(c\asymp X\) the transformed height near the center is of constant order; the theorem genuinely retains the nonconstant modes there.

These Gaussian rows carry their stated smooth weights and count overlaps accordingly. They are not the hard rows from the resonance construction, a partition of native addresses, or the complete native scalar. A hard interval retains its canonical endpoint arithmetic, and an unrestricted divisor family still requires its denominator-list invoice or another proved joint contraction. This extension supplies neither operation.
