# Modulated cubic lags and full-digit windows

Let \(n>1\), \((n,6)=1\), \(M=n^2\), and \(e_m(x)=\exp(2\pi i x/m)\). Use a unit \(a\bmod M\), \(P(x)=a(3x-x^3)/2\), and
\[
 A(t)=\sum_{x\bmod M}e_M(P(x+2t)-P(x)),\qquad
 D(b)=\frac1M\sum_{t\bmod M}A(t)e_M(2bt).
\]
The denominators inside phases denote modular inverses. Every supplied \(A(t)\) has a polynomial-bit exact expression from a quadratic Gauss sum. We give estimates uniform in the unfactored modulus for two different averages. For every unit stride \(u\), every \(b_0,t_0,b\bmod M\), and every fixed \(\epsilon>0\),
\[
 \frac1n\sum_{j=0}^{n-1}D(b_0+uj)
      =1+O_\epsilon(n^{-1/12+\epsilon}),                                      \tag{1}
\]
\[
 \frac1{n^2}\sum_{j=0}^{n-1} A(t_0+uj)e_M(2b(t_0+uj))
      =E+O_\epsilon(n^{-1/12+\epsilon}).                                      \tag{2}
\]
Here \(E\) is the normalized contribution of at most one lag, found by continued fractions in polynomial bit time. These windows include the complete range of the canonical low digit with any prescribed high digit. The first is an intensity in the modulation variable, and the second retains the actual phases of the lags. [Cubic identity and exact fixed-lag evaluations](a-univariate-cubic-for-square-modulus-kloosterman-sums.md)

## Point values and full high-digit averages

Writing \(y=x+2t\) gives \(D(b)=|S(b)|^2/M\), where \(S(b)=\sum_x e_M(P(x)+bx)\). Set \(c=1+2b/(3a)\bmod M\). On \(x=r+nj\) the derivative condition is \(r^2=c\bmod n\), so
\[
        S(b)=n\sum_{\substack{r\bmod n\\r^2=c\ (n)}}e_M(P(r)+br).              \tag{3}
\]
The phase here is independent of the chosen lift of each \(r\), including when \(c\) is a nonunit. If \(c=s^2\bmod M\) for a supplied unit \(s\), lift \(r\) to \(sz\) with \(z^2=1\bmod M\). Its phase is \(a s^3 z\). Thus \(D(b)=|K_M(a s^3)/n|^2\), with \(K_M\) the square-modulus Kloosterman sum in the cubic identity. For \(b=0\) this recovers the original pointwise intensity.

At prescribed \(b_0\bmod n\), orthogonality of \(e_n(jr)\) in (3) gives
\[
       n^{-1}\sum_{j\bmod n}D(b_0+nj)
         =\#\{r\bmod n:3a(r^2-1)=2b_0\bmod n\}.                              \tag{4}
\]
The low digit of a draw from the probability law \(D(b)/M\) can therefore be sampled exactly as \(3a(r^2-1)/2\bmod n\) for uniform \(r\bmod n\). A single modulation and a uniform lag instead give the unbiased estimate \(A(t)e_M(2bt)\) of \(D(b)\). Its complex variance is
\[
          M\sum_{d\mid M}\frac{\varphi(d)}d-D(b)^2.
\]
Indeed \(|A(t)|^2=M(t,M)\), and \((t,M)=\sum_{d\mid (t,M)}\varphi(d)\). For distinct semiprimes, the variance at \(b=0\) is of order \(n^2\) as \(n\) grows, since \(D(0)\le16\). Modulation alone leaves this second moment unchanged.

## Uniform estimates for cubic phases

The quadratic-lag formula gives
\[
   A(t)=e_M(a(3t-t^3))G_M(-3at),\qquad
   G_M(v)=\sum_{x\bmod M}e_M(vx^2).
\]
After a unit change \(t=w k\), let \(g=(k,M)\), \(m=M/g\), and write \(k=g v\). For \(m>1\) the normalized Gauss factor \(G_M(-3awk)/n\) on this stratum is \(\sqrt g\,\xi_g\chi_s(v)\), where \(\xi_g\) is a constant of modulus one, \(s=\prod_{p:\,v_p(m)\ {\rm odd}}p\), and \(\chi_s\) is the Jacobi character of modulus \(s\). For \(s=1\) use the constant character one. This follows by taking the Jacobi symbol modulo \(m\) on its units. Since \(M\) is a square, \(s\mid g\). The condition \((v,m)=1\) is imposed by \(\sum_{d\mid (v,m)}\mu(d)\). After writing \(v=d z\), each term has weight \(\mu(d)\chi_s(dz)\) and cubic phase in \(k=gd z\) with leading coefficient \(C/M\) as a polynomial in \(k\), where \(C\) is a unit modulo \(M\). Extra linear phases below have no effect on this leading coefficient. All divisors in this calculation serve to prove bounds.

Fix \(g,d\), put \(H=gds\), and consider an interval of at most \(V\) consecutive \(k\)'s. Splitting \(z\) by its residue modulo \(s\) gives at most \(s\) progressions of step \(H\) in \(k\). Each phase polynomial along one progression has leading coefficient of reduced denominator
\[
                         q=M/(M,H^3),\qquad M/H^3\le q\le M .
\]
For \(V\ge H\), every prefix of the interval has at most \(X=2V/H\) terms in each progression. Weyl's cubic inequality bounds each of the partial sums by
\[
 C_\eta M^\eta X\big(q^{-1/4}+X^{-1/4}+q^{1/4}X^{-3/4}\big)                    \tag{5}
\]
for any fixed \(\eta>0\) and \(1\le V\le M\). To apply the bound to shorter prefixes, each of \(X\), \(X^{3/4}\), \(X^{1/4}\) is increasing. One-point and empty progressions satisfy it directly. The rational leading coefficient is used exactly, so the bound also holds when its denominator exceeds a progression length cubed. The trivial count then remains available. [Davenport, Weyl's inequality, Lemma 3.1](https://assets.cambridge.org/97805216/05830/excerpt/9780521605830_excerpt.pdf#page=7)

For use in both windows suppose first that every prefix contains \(O(V/(gd))\) multiples of \(gd\), with an absolute constant. Give the interval a weight of supremum plus total variation \(O(\min(1,n/V))\). Include the normalization \(\sqrt g/n\). Partial summation, followed by summing (5) over the \(s\) classes, bounds the fixed \((g,d)\) contribution for \(V\ge H\) by
\[
 \frac{O_\eta(M^\eta)}{d\sqrt g}\min(1,V/n)
 \left(\frac{H^{3/4}}{n^{1/2}}+
       (H/V)^{1/4}+n^{1/2}(H/V)^{3/4}\right).
\]
After the factor \(\min(1,V/n)\), each term is at most \(H^{3/4}n^{-1/4}\). For \(V\le n\) this follows by increasing \(V\) to \(n\), and for \(V\ge n\) by decreasing \(V\) to \(n\). The trivial bound under the same multiple-count assumption is \(O(\min(1,V/n)/(d\sqrt g))\). It also suffices for \(V<H\), because \(\min(1,V/n)\le H^{3/4}n^{-1/4}\) there. Combining the bounds gives
\[
 \frac{O_\eta(M^\eta)}{d\sqrt g}
       \min(1,n^{-1/4}H^{3/4})
       \ \ll_\eta\ M^\eta n^{-1/12}d^{-3/4}.                                  \tag{6}
\]
Indeed \(\min(1,x)\le x^{1/3}\) and \(H\le g^2d\). This last inequality absorbs both the character modulus and the Gauss amplitude.

## The modulation window

In (1), set \(k=2ut\bmod M\) and use least signed representatives. The term \(k=0\) gives one. In each remaining term the phase is a cubic with unit leading numerator and a linear term depending on \(b_0\). The extra weight is
\[
 W(k)=n^{-1}\sum_{j=0}^{n-1}e_M(jk).
\]
On either signed block \(V\le |k|<2V\), truncated at \(M/2\), multiples of \(gd\) are absent when \(gd>2V\), and otherwise every prefix contains at most \(2V/(gd)\) multiples. For \(V\le n\), \(|W|\le1\) and the derivative of this trigonometric polynomial on the real \(k\)-axis is \(O(1/n)\), giving bounded variation on the block. For \(V>n\), write \(W(k)=(1-e_M(nk))/(n(1-e_M(k)))\) and treat the numerator as two separate linear phases. The remaining weight has supremum \(O(n/V)\) and derivative \(O(n/V^2)\) there, including at the truncated end. These are exactly the hypotheses of (6). Sum over \(O(\log M)\) blocks and at most \(\tau(M)^2\) divisor pairs. The elementary divisor bound \(\tau(M)\ll_\eta M^\eta\), with \(\eta\) chosen sufficiently small in terms of \(\epsilon\), yields (1). Returning one gives the stated accuracy without locating a divisor.

## The lag window

For (2), take \(k_0=[u^{-1}t_0]_M\) and use unrolled integers \(k_0\le k<k_0+n\), so \(t=uk\bmod M\). If \(g=(k,M)\ge n^{3/2}\), the reduced fraction \(k/M\) has denominator \(m=M/g\le\sqrt n\). All fractions in this denominator range are separated by at least \(1/n\), and the window's span in the fraction coordinate is \((n-1)/M<1/n\). There is at most one. Its distance from the rational midpoint \((2k_0+n-1)/(2M)\) is strictly less than \(1/(2n)\le1/(2m^2)\). By the continued-fraction convergent criterion it appears among the convergents of that midpoint, including a possible exact equality. Test those convergents for \(m\mid M\) and membership of \(k\) in the window, and keep only \(m\le\sqrt n\). This works across period boundaries. Take \(E=n^{-2}A(uk)e_M(2buk)\) for the retained term and zero if absent. A retained \(m>1\) also supplies the proper divisor \((m,n)\). For \(m=1\) the lag is zero and \(E=1\).

It remains to sum over strata \(g<n^{3/2}\). For each \(d\mid M/g\) with \(gd>n\), at most one multiple occurs and the normalized absolute contribution is at most \(\sqrt g/n\le n^{-1/4}\). For \(gd\le n\), the count in every prefix is at most \(1+n/(gd)\le2n/(gd)\). Apply (6) at \(V=n\), with constant weight, to the arbitrary translated interval. Summing the divisor bounds proves (2). The continued fractions and the compact exact Gauss evaluation of \(E\) cost polynomially many bit operations in the input length. An extra absolute error \(2^{-b'}\) for a numerical value costs polynomial work also in \(b'\). These two digit averages have controlled remainders while (3) still retains the pointwise stationary phases.
