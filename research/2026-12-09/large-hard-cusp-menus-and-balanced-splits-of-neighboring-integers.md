# Large hard cusp rows yield a balanced split of a neighboring integer

Suppose a supplied list of odd cusp denominators contributes at least a fraction \(\eta\) of the \(\sqrt N\) scale on a sufficiently large native length band, with the list size and \(1/\eta\) in the budget below. A deterministic search through small divisors of those denominators finds a nonzero signed integer \(j\) and a balanced factorization of \(|N-jq/2|\). The search uses the integer denominators. Their prime factorizations, the values of the rows, and the coefficients that produce the large response can all be unknown.

## Rows and the search guarantee

Let \(m\ge12,\ q=2^m,\ X=\sqrt{q/m},\ 0<N\le q/(64m)\), with \(m,N\) integers. Fix \(C>0\), \(8m\le V\le16m\), write \(t=2\pi V/q\), \(e(u)=\exp(2\pi i u)\), and \(A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau)\). Supply \(K\ge1\) odd denominators in \(X/D\le c\le X\), with \((c,N)=1\) and \(D\ge1\). Each occurrence can use any interval \(I_c\subset[-Cm,Cm]\), common to all reduced numerators at that occurrence. Its full normalized hard row is
\[
 H_c(I_c)=\frac{2e^{tN}}q\sum_{h\bmod c}^{*}
 \sum_{\substack{a\in\mathbb Z\ {\rm odd}\\s=a-qh/c\in I_c}}
 e(-Na/q)A((a+iV)/q).
\]
The intervals and the list can depend on the entire input. On the native choice of \(m\) and \(V\), \(X\asymp\sqrt N\). [Hard moderate rows](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md) · [Native length and normalization](a-single-kloosterman-heat-coefficient-for-the-divisor-sum.md#exact-identity-and-rounding)

Use a written rational \(0<\eta\le1\), a rational upper bound \(D\) on the range parameter, and any fixed integer \(A_0\ge2(1+C)\). Set
\[
 J=\left\lceil\frac{16A_0K(1+D)}{\eta}\right\rceil,\qquad
 R=J^4\,2^{80\lceil m^{1/4}\rceil}.
 \tag{1}
\]
For every supplied \(c\), test the positive integers \(d\le\min(R,c-1)\) for divisibility into \(c\). At each divisor form \(v=c/d>1\) and the centered representative \(j\) of \(2Nq^{-1}\pmod v\), using a modular inverse modulo the odd integer \(v\). Accept the first \(0<|j|\le J\). Then \(v\mid N-jq/2\) and the search returns the exact positive factors
\[
 v,\qquad w=\frac{|N-jq/2|}{v},\qquad
 \frac{X}{DR}\le v\le X,\qquad
 \frac{q}{3X}\le w\le\frac{q(J+1)DR}{2X}.
 \tag{2}
\]
Indeed, oddness permits division of \(2N-jq\) by two modulo \(v\), and \(q/3\le |N-jq/2|\le q(J+1)/2\). Both factors exceed one. The same output gives \(|2N-jq|=v(2w)\).

There is a constant \(B_C\), depending only on the fixed interval-width bound, such that a search returning no pair certifies
\[
 \sum_{\rm list}|H_c(I_c)|
 \ \le\ A_0K(1+D^2)+ B_C K m X^{3/4}+\eta X/4 .
 \tag{3}
\]
This holds simultaneously for all allowed intervals on the supplied list. In particular the search succeeds if the first two terms on the right sum to at most \(\eta X/2\) and the left side is at least \(\eta X\). A signed or complex reading \(\big|\sum_{\rm list}\gamma_c H_c(I_c)\big|\ge\eta X\) with \(|\gamma_c|\le1\) implies the same premise by the triangle inequality.

## The large multipliers and frequencies

The exact elementary part of the modular transformation of \(A((a+iV)/q)\) is
\[
 B_c(s)=\tfrac1{24}\left(1-\frac{6i q}{\pi(s+iV)}
                               -\frac{q^2}{c^2(s+iV)^2}\right).
\]
Write \(H_c^{\rm pol}\) for the row using \(B_c\), and \(H_c^+=H_c-H_c^{\rm pol}\). For \(D_c=X^2/c^2\ge1\), the completed interval estimate in the hard-row proof gives \(|H_c^+|\ll_C \tau(c)\log(2c)X^{1/2}D_c^{3/4}e^{-\kappa_C D_c}\). In particular \(|H_c^+|\le B_C mX^{3/4}\). Here \(\tau(c)\ll c^{1/4}\) follows from \(a+1\le p^{a/4}\) at primes \(p\ge16\), with an absolute constant from the finitely many smaller primes. This single bound covers every hard edge in the theorem. [Nonconstant interval estimate](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md#all-denominators-after-removing-the-elementary-term)

For the elementary part let \(k=ca-qh\). It runs through the odd integers coprime to \(c\) with \(k/c\in I_c\). The fast character is \(e(Nq^{-1}k/c)\), with the inverse modulo \(c\) and the trivial character at \(c=1\). The remaining weight \(F_c(s)=(2e^{tN}/q)e(-Ns/q)B_c(s)\) satisfies
\[
 \sup|F_c|\le(1+D_c)/m,\qquad
 \sup|F'_c|\le(1+D_c)/m^2 .
\]
Indeed \(2e^{tN}\le2e^{\pi/2}<10\) and \(|s+iV|\ge8m\). The phase derivative costs at most \(2\pi/(64m)\), and differentiating a reciprocal or its square costs at most \(2/(8m)\) times its absolute majorant. Thus the supremum plus total variation on \(I_c\) is at most \(A_0(1+D_c)/m\).

Expand \({\bf1}_{(k,c)=1}=\sum_{d\mid(k,c)}\mu(d)\). Writing \(v=c/d\) and \(k=d\ell\) leaves the phase \(e(Nq^{-1}\ell/v)\) over consecutive odd \(\ell\). For \(v>1\), the centered frequency \(j_v=2Nq^{-1}\bmod v\) is nonzero because \((2N,v)=1\). A geometric sum over any subinterval has absolute value at most \(1/|\sin(\pi j_v/v)|\le v/(2|j_v|)\). The \(v=1\) term has at most \(1+2Cm\) sites. Partial summation and \(c(1+D_c)\le2XD\) now give
\[
 |H_c^{\rm pol}|
 \le A_0(1+D^2)
     +\frac{2A_0 XD}{m}
         \sum_{\substack{d\mid c\\v=c/d>1}}\frac{1}{d|j_v|}.
 \tag{4}
\]
This is the per-row estimate underlying the bound for rough denominators, before using any restriction on their prime factors. [Möbius expansion and intermediate moduli](rough-denominators-and-aligned-composite-cusp-rows.md#divisors-of-the-resonant-integers)

A failed search implies that every term in (4) has \(d>R\) or \(|j_v|>J\). The latter terms contribute at most \((1+\log c)/J\le m/J\) inside the sum. For the former terms use
\[
 \sum_{\substack{d\mid c\\d>R}}\frac1d
 \le R^{-1/4}\prod_{p\mid c}(1-p^{-3/4})^{-1}
 \le R^{-1/4} e^{12m^{1/4}}\le 1/J .                     \tag{5}
\]
In fact \(-\log(1-p^{-3/4})\le3p^{-3/4}\). The distinct prime factors in increasing order satisfy \(p_i\ge i+1\), and there are at most \(m\) of them, so \(\sum_i p_i^{-3/4}\le 4m^{1/4}\). Formula (1) gives \(R^{1/4}\ge J 2^{20m^{1/4}}\). Thus the second term in (4), summed over the list, is at most \(2A_0 KXD(m+1)/(mJ)\le\eta X/4\). Adding the elementary first term and the bound for \(H_c^+\) proves (3).

## Cost at the native scale

Put \(Q=m^{1/4}(\log m)^{3/4}\). For \(D=O(\sqrt m)\) and \(\log(2K/\eta)=O(Q)\), (1) gives \(J,R=\exp(O(Q))\). The search costs \(O(KR)\) divisibility and modular-arithmetic steps on integers of bit length polynomial in \(m,\log J,\log R\), plus the cost of reading the supplied parameters. Integer fourth roots and the rational ceiling in (1) suffice to set the search limits. The procedure does not query a row value. In this regime \(K(1+D^2)/(\eta X)\to0\) and \(K m X^{3/4}/(\eta X)\to0\), so the success condition holds for every sufficiently large \(m\) whenever the list has response at least \(\eta X\). The proof applies also if some denominators occur several times, with \(K\) counting occurrences.

Both \(v\) and \(w\) in (2) are between \(\sqrt q\,e^{-O(Q)}\) and \(\sqrt q\,e^{O(Q)}\). This supplies a balanced split of an explicitly identified neighboring integer from an arbitrary successful list, even when none of the denominators comes with a factorization. The factorization of \(N\), the choice of a list producing the required response, and the signed mass of its complement are separate arithmetic questions.
