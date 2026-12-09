# Spaced quotient powers and residue-dependent weights

At balanced scales the effectiveness of a fixed signed filter on the integer quotient readings depends, to first order, only on the number of distinct powers in the bank. This holds even when their locations in a polynomial-width interval are irregular and chosen using \(N\). There is also a bound allowing different weights and different linear phase shifts on each small residue class of the candidate row. [Quotient readings and consecutive-band calculation](integer-quotient-phases-and-optimal-signed-filter.md)

Use the weight \(W\) and readings \(R_a(z)\) of the linked note, \(N=pq\) for distinct odd primes, \(H=\lceil\sqrt N\rceil\), and \(e(v)=\exp(2\pi i v)\). Write \(I_W=\int_0^\infty W(x)^2\,dx>0\). Let \(a_1,\ldots,a_L\) be distinct integers of diameter at most \(N^B\), for any fixed \(B>0\), and \(L\le\exp(C(\log N)^{1/4}(\log\log N)^{3/4})\) for fixed \(C\).

* For \(\sum_i c_i=1\), the minimum over complex coefficients \(c_i\) of the label-averaged squared nondivisor residual in \(\sum_i c_iR_{a_i}(z)\) is \((1+o(1))H I_W/L\). The coefficients are fixed across \(z\). Equal weights attain this leading order on every such bank.
* Let an integer \(m\ge1\) also be at most \(\exp(C(\log N)^{1/4}(\log\log N)^{3/4})\). On rows \(h\equiv u\bmod m\) allow completely separate complex coefficients \(c_{iu}\) and real shifts \(\beta_{iu}\). The row multiplier becomes
\[
 V(h)=\sum_{i=1}^L c_{iu}\,e(a_iN/h+\beta_{iu}h).
\]
If \(|V(d)|\ge1\) at even one proper divisor \(d\), the nondivisor residual in that same residue class alone has label-averaged squared norm at least \((1-o(1))H I_W/(mL)\). This permits \(N\)-dependent shifts, coefficients, and the favorable residue class. The output is measured across \(z\) with these choices held fixed.

The second bank can be formed from shifted readings using the finite character expression for \(h\equiv u\bmod m\), when the individual readings, phase descriptions and coefficient precision are affordable. The estimates on the error do not require this computational hypothesis. A large common shift of all the powers preserves both conclusions; evaluating at that shift has the separate cost in the linked note.

## Cancellation on a pair of distinct powers

For each fixed \(B\) there exists \(\sigma_B>0\) such that
\[
 \left|\sum_{h\ge1}W(h/H)^2 e(rN/h+\gamma h)\right|
       \ll_B H^{1-\sigma_B},
 \qquad 1\le |r|\le N^B,\quad \gamma\in\mathbb R.
 \tag{1}
\]
Here is a derivation retaining the uniformity in \(\gamma\). The weight and its first derivative have exponential decay in \(x+1/x\) up to polynomial factors. Discarding \(h<H/(C_0\log H)\) or \(h>C_0H\log H\) costs \(O(H^{-2})\) for large fixed \(C_0\). On each remaining dyadic block \(Y\le h<2Y\), put \(T=|r|N/Y\) and \(\theta=\log(T)/\log(Y)\). Uniformly on these blocks \(1-o(1)\le\theta\le1+2B+o(1)\). Choose \(k=1+\operatorname{round}(\theta)\), so for large \(N\), \(2\le k\le K=\lceil2B+5\rceil\) and
\[
 Y^{-3/2}\le T/Y^k\le Y^{-1/2}.
\]
Apply \(k-2\) van der Corput differences with positive integer increments at most \(Y^\delta\), where \(\delta=1/(8K)\). The second derivative of the resulting phase is an integral of the \(k\)-th derivative of \(rN/x\) over the box of increments. The term \(\gamma x\) has zero contribution to this derivative, also when \(k=2\). On the common interval the derivative has one sign and absolute value comparable, with constants depending only on \(K\), to \((\prod_j d_j)T/Y^k\). All shifted arguments stay in \([Y,3Y]\). For each fixed choice of increments the upper and lower derivative bounds thus have bounded ratio. The common scale lies between \(Y^{-3/2}\) and \(Y^{-3/8}\). The second derivative test on every partial interval now gives \(O_B(Y^{13/16}+Y^{3/4}+1)\). [Second derivative test, Graham and Kolesnik, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

For clarity, at each differencing step zero-pad the interval to length \(O(Y)\). Cauchy–Schwarz applied to the sum of its translates through the first \(\lfloor Y^\delta\rfloor\) shifts gives \(|S/Y|^2\ll Y^{-\delta}+\max_{d}|S_d|/Y\), where \(S_d\) is the sum on the intersection interval for increment \(0<d\le Y^\delta\). Iterating the square roots gives a saving of at least \(Y^{-\delta/2^K}\) in the normalized sum. Partial summation against \(W(h/H)^2\), of bounded variation, and absorption of the polylogarithmic range factors prove (1), for example with \(\sigma_B=1/(16K2^K)\). This argument uses fixed \(B\).

## From pair correlations to row error

Parseval in \(z\) turns the squared residual into \(\sum_{h\nmid N}W(h/H)^2 |V(h)|^2\), restricted to the chosen residue class for the second conclusion. Consider its Gram matrix first on all rows in that class. The diagonal is
\[
 g_0(u)=\frac{H}{m}I_W+O(1)
\]
uniformly in \(u\), by bounded variation on the equally spaced grid. For an off-diagonal entry insert the character expression for \(h\equiv u\bmod m\). Each of the \(m\) terms divided by \(m\) satisfies (1) at \(r=a_i-a_j\) and a real linear twist. Therefore the absolute row sum away from the diagonal is \(O_B(LH^{1-\sigma_B})=o(H/m)\). For every coefficient vector, the full squared norm on the class is \((1+o(1))(H I_W/m)\sum_i |c_{iu}|^2\), uniformly in the shifts and the bank.

Removing the at most four divisors changes this quadratic form by at most \(4\|W\|_\infty^2 L\sum_i |c_{iu}|^2=o(H/m)\sum_i |c_{iu}|^2\). If \(|V(d)|\ge1\), Cauchy–Schwarz yields \(\sum_i |c_{iu}|^2\ge1/L\) on its class. This proves the second conclusion. For the first take \(m=1,\ \beta_i=0\) throughout. Normalization requires \(\sum_i |c_i|^2\ge1/L\), and equality holds for \(c_i=1/L\).

These bounds concern integrated squared error across the outer Fourier label. They leave open nonlinear comparisons, choosing coefficients anew at each outer label, and recovery that tolerates a large residual while identifying its arithmetic structure.
