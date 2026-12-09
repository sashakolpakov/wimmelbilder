# Arbitrary hard cusp menus on balanced semiprimes

For a uniform balanced prime pair in a single native length band, one can average the contributions from **all divisor moduli** appearing in the elementary part of a chosen cusp row. This gives a bound for menus with arbitrary contiguous intervals and distinct denominators coprime to the input. The estimate includes composite denominators with arbitrary prime factors.

Take the native parameters \(m=L+\lceil\log_2(L+1)\rceil+9\), \(q=2^m\), \(X=\sqrt{q/m}\), \(V=2\pi m/\log2\) and \(t=2\pi V/q\). Draw \(N=p_1p_2\) from independent uniform primes in two intervals of lengths and endpoints \(\asymp X\), with \(2^{L-2}<xy\le2^{L-1}\) throughout their rectangle. All comparison constants are fixed as \(L\) grows. Thus \(q\) is common, \(N\asymp X^2\), and \(N\le q/(64m)\). Let \(1\le D\le C'\sqrt m\) and \(1\le K=q^{o(1)}\).

After seeing \(N\), select at most \(K\) distinct odd integers \(c\in[X/D,X]\) coprime to \(N\). For each \(c\), choose an arbitrary interval \(I_c\subset[-Cm,Cm]\), common to the reduced numerators of that row. Its normalized contribution is
\[
 H_c(I_c)=\frac{2e^{tN}}q\sum_{h\bmod c}^{*}
    \sum_{\substack{a\in\mathbb Z\ {\rm odd}\\ a-qh/c\in I_c}}
      e(-Na/q)A((a+iV)/q),
 \qquad A(\tau)=\sum_{n\ge1}\sigma_1(n)e(n\tau),\quad e(z)=e^{2\pi iz}.
\]
Put \(J=\lceil 2K(1+D)m\rceil\) and \(R=\lceil J^8\exp(200m^{1/8})\rceil\). Then
\[
 \mathbb E\sup_{\rm menus}\sum_c |H_c(I_c)|
 \ll_{C,C'} K(1+D^2)+K m X^{3/4}+\frac Xm+
       \frac{XD}{m}\log(2J)\log(2R).                                    \tag{1}
\]
The implicit constant may also depend on the fixed rectangle. A fixed upper bound on the number of intervals per denominator multiplies the estimate by at most that bound. The result permits complex coefficients of modulus at most one. Unbounded repetition of a denominator is outside the multiplicity estimate used below. [Input law and two-coordinate sieve](aligned-hard-cusp-windows-on-balanced-semiprimes.md#uniform-prime-pair-count-in-a-unit-product-class) · [Whole-denominator case](full-width-aligned-cusp-windows-on-balanced-semiprimes.md)

## The two cutoffs

Let \(A_c=(1+X^2/c^2)/m\). The exact cusp expansion splits \(H_c\) into the elementary and nonconstant contributions. Completion bounds the latter by \(O_C(mX^{3/4})\) per interval. For the elementary term change variables to \(k=ca-qh\) and expand \({\bf1}_{(k,c)=1}\) by Möbius inversion. For \(d\mid c\), put \(v=c/d\). When \(v>1\), let \(j_v\) be the centered representative of \(2N q^{-1}\bmod v\), nonzero and coprime to \(v\). The odd progression \(k/d\) has geometric partial sums bounded by \(v/(2|j_v|)\). The remaining normalized factor has supremum plus total variation \(O_C(A_c)\) over the whole interval. The \(v=1\) term costs \(O_C(1+D^2)\). Hence, before bounding the other divisors or the chosen denominators, the remaining elementary majorant per row is
\[
 O_C(A_c)\sum_{\substack{d\mid c\\v=c/d>1}}\frac{v}{|j_v|}.
\]
[Per-row partial summation and nonconstant bound](large-hard-cusp-menus-and-balanced-splits-of-neighboring-integers.md#the-large-multipliers-and-frequencies)

For the terms with \(|j_v|>J\), use \(c A_c\le2XD/m\) and \(\sum_{d\mid c}1/d\le1+\log c\ll m\). For \(d>R\), use
\[
 \sum_{\substack{d\mid c\\d>R}}\frac1d
 \le R^{-1/8}\prod_{p\mid c}(1-p^{-7/8})^{-1}
 \le R^{-1/8}\exp(24m^{1/8})\le 1/J .
\]
Indeed \(-\log(1-p^{-7/8})\le3p^{-7/8}\), and the sum of \(p^{-7/8}\) over the distinct prime divisors is at most \(\sum_{i\le m}(i+1)^{-7/8}\le8m^{1/8}\). Both tails over the selected \(K\) rows therefore cost \(O_C(X/m)\) pointwise. This argument uses an exponent \(1/8\) in the divisor cutoff to make the additional term in \(\log R\) of order \(m^{1/8}\).

## The mean of the retained terms

Every remaining \(v\) lies in \([X/(DR),X]\), so \(v=X^{1-o(1)}\) since \(R=q^{o(1)}\). Uniformly over these \(v\) and unit classes \(a_0\bmod v\),
\[
 \Pr(p_1p_2\equiv a_0\bmod v)\ll 1/\varphi(v).                          \tag{2}
\]
Here is the extension in the modulus range of the linked sieve proof. Its exact interval Fourier count with coordinate divisibility constraints has error
\(O(\tau(v)\sqrt v\,\log^2(2v)+(1+X/v)\tau(v)\log(2v))\).
Since \(X/v\le DR=X^{o(1)}\), this remains \(X^{1/2+o(1)}\). The same two-coordinate upper sieve then costs \(O(X^{3/4})\) in accumulated error, absorbed by \(X^2/(\varphi(v)\log^2 X)\) as \(v\le X\). The main term and the normalization by the total prime-pair count are identical to those in the original proof. [Complete Fourier count and upper sieve](aligned-hard-cusp-windows-on-balanced-semiprimes.md#uniform-prime-pair-count-in-a-unit-product-class)

On each input, enlarge the retained positive majorant by summing over all possible \(d\le R,\ X/(Dd)\le v\le X/d\), and all \(0<|j|\le J\) with \((v,2j)=1\). Include the indicator \(N\equiv j(q/2)\bmod v\) in each summand. This dominates every allowed choice simultaneously because a selected \(c=dv\) occurs only once for a fixed pair \((d,v)\). By (2), the resulting expectation is at most a constant times
\[
 \frac{\log(2J)}m\sum_{d\le R}\;
    \sum_{X/(Dd)\le v\le X/d}
        \left(1+\frac{X^2}{d^2v^2}\right)\frac{v}{\varphi(v)}.           \tag{3}
\]
To bound it, \(v/\varphi(v)=\sum_{s\mid v}\mu^2(s)/\varphi(s)\), and
\(\sum_s\mu^2(s)/(s\varphi(s))=\prod_p(1+1/(p(p-1)))<\infty\).
Thus \(\sum_{v\le T}v/\varphi(v)\ll T\). Partial summation gives
\(\sum_{v\ge U}(v/\varphi(v))/v^2\ll1/U\) for \(U\ge1\).
With \(U=X/(Dd)\ge X/(DR)\), the inner sum of (3) is \(O(XD/d)\). The harmonic sum over \(d\) gives (1).

## Ranges of the conclusion

Write \(Q=m^{1/4}(\log m)^{3/4}\). If \(\log(2K)=O(Q)\) and \(D=o(\sqrt m/(\log m)^{3/2})\), then (1) is \(o(X)\). At the full \(D=O(\sqrt m)\), it is \(o(X)\) whenever \(\log(2K)=o(m^{1/4})\). Indeed \(\log(2J)=O(\log(2K)+\log m)\) and \(\log(2R)=O(\log(2J)+m^{1/8})\). In either range, Markov's inequality makes the probability that **any** admitted menu contributes a fixed positive fraction of \(X\) tend to zero. Conditioning on \(p_1\ne p_2\), an event of probability \(1-o(1)\), preserves this conclusion. There \(\sigma_1(N)-(N+1)=p_1+p_2\asymp X\). The bound leaves open the simultaneous endpoint \(D\asymp\sqrt m,\ \log K\asymp Q\).
