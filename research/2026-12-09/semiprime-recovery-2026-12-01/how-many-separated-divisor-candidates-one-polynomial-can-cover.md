# How many separated divisor candidates one polynomial can cover

For the integer auxiliary polynomials used in the short-interval test, there is a bound on total coverage even if the intervals can be placed anywhere in a factor-size band. On \([\sqrt N,\sqrt{2N}]\), one polynomial of degree \(D\) covers at most
\[
 D+4e\,N^{1/4}
\]
integer candidates by the absolute-value test below. A single interval of length of order \(N^{1/4}\) is already attainable with degree \(O(\log N)\) on this band. With \(D=N^{o(1)}\), moving the same test across gaps therefore offers no improvement in the coverage exponent. [Short-interval construction](factor-recovery-from-one-unmodulated-window-mass.md#converting-the-interval-to-exact-factors) · [Application to the exponential reading](block-evaluation-of-the-exponential-ordering-reading.md)

## The coverage test

Let \(N>1\) be an integer, \(m\ge0\) an integer, and \(F(X)=\sum_i a_i X^i\) a nonzero integer polynomial of degree \(D\). Assume \(F\in(N,X)^m\), or equivalently
\[
   N^{\max(m-i,0)}\mid a_i \quad\text{for every }i.
\]
If an integer \(x\) divides \(N\), then \(x^m\mid F(x)\). Thus \(|F(x)|<x^m\) suffices to force \(F(x)=0\) at any positive divisor \(x\). We call a candidate covered if it satisfies this strict inequality, regardless of whether it divides \(N\).

Fix \(1\le Q=N^\beta\le cQ\le N\). For any \(\delta>0\), the number \(K\) of real points in \([Q,cQ]\) that are pairwise at least \(\delta\) apart and covered by \(F\) satisfies
\[
 K\le D+\frac{2e\,c^2}{\delta}N^{\beta^2}.
\]
The locations may depend on \(F\), and \(F\) may depend on \(N\). Setting \(\delta=1\), \(\beta=1/2\) and \(c=\sqrt2\) gives the integer bound above.

## Proof

First take a real polynomial of degree \(d\ge1\) with leading coefficient of absolute value at least one. Suppose its absolute value is at most \(M>0\) at \(K\) ordered, \(\delta\)-separated points. If \(K>d\), put \(L=\lfloor(K-1)/d\rfloor\) and take every \(L\)-th point starting with the first, until \(d+1\) points have been selected. The leading coefficient in the Lagrange interpolation formula has absolute value at most
\[
 \frac{M}{(L\delta)^d}\sum_{i=0}^d\frac{1}{i!(d-i)!}
 =\frac{2^d M}{d!(L\delta)^d}.
\]
Since \(d!\ge(d/e)^d\) and \(K\le dL+d\), it follows that \(K\le d+2e M^{1/d}/\delta\). The same bound holds when \(K\le d\).

Write \(F(X)=X^k P(X)\) with \(P(0)\ne0\), \(d=D-k\), and \(t=m-k\). The coverage test becomes \(|P(x)|<x^t\). If \(d=0\), the constant \(P\) has absolute value at least \(N^{\max(t,0)}\), so there are no covered points on \([1,N]\).

If \(d\ge1\) and \(t\le\beta d\), then \(|P(x)|<(cQ)^{\beta d}\) at the chosen points. Its leading coefficient is a nonzero integer. The interpolation bound gives
\[
 K\le d+2e(cQ)^\beta/\delta
 \le D+2e c^2 N^{\beta^2}/\delta .
\]

If \(t>\beta d\), apply interpolation in the reciprocal coordinate \(y=N/x\). The polynomial
\[
 R(Y)=N^{-t}Y^d P(N/Y)
\]
has integer coefficients. Indeed, the coefficient contributed by the term \(a_{k+i}X^i\) of \(P\) is \(a_{k+i}N^{i-t}\), an integer by the hypothesis on \(F\). The constant term of \(P\) is nonzero, so \(R\) has degree \(d\) and its leading coefficient has absolute value at least one. Since \(1\le y\le N/Q\), the covered points satisfy
\[
 |R(y)|<y^{d-t}\le (N/Q)^{(1-\beta)d}.
\]
Their separation is at least \(N\delta/(cQ)^2\). Interpolation now gives
\[
 K\le d+\frac{2e(cQ)^2}{N\delta}(N/Q)^{1-\beta}
   =d+\frac{2e c^2}{\delta}N^{\beta^2}.
\]

## Relevance to the block query

After undoing a translation about an integer center \(a\), the short-interval construction uses generators \(N^{m-i}X^i\) for \(i<m\), and integer multiples of \(X^m\) by powers of \(X-a\). All lie in the ideal of the theorem. The interval proof bounds the auxiliary polynomial by less than \(N^{m/2}\) throughout a window of radius \(\lfloor N^{1/4}/16\rfloor\). A window inside the balanced band is consequently covered even with the test \(|F(x)|<x^m\).

For \(s\) auxiliary polynomials the union bound on that band is \(4e\,sN^{1/4}+\sum_i D_i\). With \(s\) and all degrees at most \(L_N[1/4,O(1)]\), this covers at most \(N^{1/4+o(1)}\) distinct integers in a band of length \(\Theta(\sqrt N)\). This counts candidates; the fixed input \(N\) does not make its actual divisor uniform among them. Arithmetic information could concentrate that divisor on a small set. A construction using other polynomials, modular information beyond this ideal, or a different test requires its own analysis.

For \(0<\beta\le1\), the usual small-root theorem gives a radius \(N^{\beta^2/d}\) for a monic input polynomial of degree \(d\) modulo \(N\), seeking roots modulo an unknown divisor of size at least \(N^\beta\). The proof here concerns the linear divisor problem and counts the positions where its integer auxiliary polynomial passes a particular test. The degree \(D\) of that auxiliary polynomial is a separate parameter. [Cohn and Heninger, Theorem 1.1](https://arxiv.org/pdf/1008.1284#page=2)
