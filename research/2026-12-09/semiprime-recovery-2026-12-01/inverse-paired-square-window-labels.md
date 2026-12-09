# Pairing the terminal square-window labels by modular inversion

Let \(N=pq\) and \(D=d^2=2^{2k}\) be the padding scale of the balanced square window, with \(q<2p\), \(D\asymp\sqrt N\), and \(k\ge3\). The public permutation \(m\mapsto Nm^{-1}\bmod D\) sends the label \(p\bmod D\) to \(q\bmod D\). This pairing can be applied to a whole collection of labeled readings in polynomial bit time. The result is a complex correlation. A lower bound distinguishing a true factor pair from the other pairs remains open. The calculation itself applies to any odd \(N\) with the given chart parameters. [Square-window projection, equation (3)](dyadic-projections-of-weighted-square-windows.md)

## The reading and the correlation

Use \(e_D(x)=\exp(2\pi i x/D)\), either sign \(a\in\{-1,1\}\), and \(I=N^{-1}\bmod D\). If \(W\) is the sum of \(r\) independent uniforms on \([0,S)\cap\mathbb Z\), put \(V=1+2W\), \(H=1+2r(S-1)\), and let \(c_r(u)\) count the tuples with sum \(u\). Here \(S=4\lceil\sqrt N\rceil\) and \(B\asymp\sqrt N\). At a supplied padded start \(t\) and integer lift index \(j\) retain the odd \(v\in[1,H]\) with \(t\le av^2+jN<t+DB\). Call their interval with odd parity \(I_j(t,a)\). It can be computed by integer square roots. The terminal projection contribution from this index has the known phase \(e_D(-mj)\). Multiplying that contribution by \(e_D(mj)\) gives the reading
\[
U_j(m)=\frac{N}{DS^r}\sum_{v\in I_j(t,a)}
 c_r((v-1)/2)e_D(-aI v^2m).
\]
These are admissible contributions of the publicly specified source. A choice of one lift index, a sum over them after applying the individual phase adjustments, and a fixed weighted sum of sign arms are all available. At a fixed start there are \(O(1+r^2)\) possible lift indices, and \(DB\le N\) makes their numerator sets disjoint for a given arm. A correlation of two original projections with their lift phases left in place would include the extra terms \(-jm\) and \(j'\lambda m^{-1}\) in its exponent. The result below prices the phase-adjusted readings.

For two such readings, independently chosen starts and arms, and any odd public \(\lambda\bmod D\), compute
\[
T(\lambda)=\frac{2}{D}\sum_{m\bmod D,\ m\ {\rm odd}}
 U_1(m)\overline{U_2(\lambda m^{-1})}.
\]
The factor pairing takes \(\lambda=N\bmod D\). More generally \(\lambda=cN\bmod D\) pairs \(p\) with \(cq\) for any supplied odd \(c\). Every odd label has a partner under either rule.

## Removing the sum over frequency labels

In one pair of lift indices set \(A=-a_1 I\) and \(B'=a_2 I\lambda\bmod D\). Both are odd. For each pair of odd numerators \(v,w\), substitute \(m=wv^{-1}s\bmod D\). The entire phase becomes \(vw(As+B's^{-1})\). Write \(s=s_0+d z\), where \(s_0\) is odd in \([0,d)\) and \(0\le z<d\). Since \(d^2=D\),
\[
(s_0+dz)^{-1}\equiv s_0^{-1}-dz\,s_0^{-2}\pmod D .
\]
Summation over \(z\) is zero unless \(A s_0^2\equiv B'\bmod d\), and equals \(d\) times the phase at \(s_0\) otherwise. Put \(C_{s_0}=A s_0+B's_0^{-1}\bmod D\). This constant is independent of the chosen lift of a surviving \(s_0\). Thus the normalized inner sum is exactly
\[
\frac{2}{d}\sum_{\substack{s_0\bmod d\\ A s_0^2=B'\pmod d}} e_D(C_{s_0}vw).
\]
For \(k\ge3\) there are four roots if \(B'/A=1\bmod8\), and zero otherwise. Starting at modulus two and testing the two lifts of each surviving residue at every bit finds the roots in \(O(\log D)\) modular tests. The usual elementary criterion follows by induction from modulus eight: at level \(2^j\), \(j\ge3\), roots paired by addition of \(2^{j-1}\) have opposite next square bit, and each surviving residue has both lifts. In particular \(T(N)\) vanishes identically on \(N=3,5\bmod8\) for every pair of the indicated signs. On these inputs a public odd multiplier \(c\) with \(-a_1a_2cN=1\bmod8\) opens the four terms for \(T(cN)\). Their sum can still cancel.

## Cost and finite precision

Within each interval, split at the \(r\) knots of the bounded-composition formula
\[
c_r(u)=\sum_{i=0}^{\lfloor u/S\rfloor}(-1)^i{r\choose i}{u-iS+r-1\choose r-1}.
\]
Each resulting weight is a known polynomial of degree at most \(r-1\). Reindex the odd numerators by steps of two. Each stationary root now requires a polynomially weighted rectangular sum of a character with a bilinear phase and linear terms. The previously established composite-modulus rectangle evaluator charges polynomial bit cost for sharp intervals, arbitrary linear terms, nonunit bilinear coefficients and absolute precision. Its fixed-dimensional lattice ingredient is Theorem 4.4 of Barvinok and Pommersheim. [Composite rectangle theorem](../wimmelbilder/notes/bounded-bilinear-character-acquisition.md) · [Barvinok and Pommersheim, p. 109](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=20)

For clarity, polynomial marks reduce to the unweighted rectangle theorem even for growing \(r\). For integer indices \(|x|,|y|\le R\), \(R\ge1\), choose a dyadic \(K\ge2\), \(z=e_K(1)\) and \(g(x)=(z^x-1)/(z-1)\). A signed finite geometric sum gives \(|g(x)|\le |x|\) and \(|g(x)-x|\le 2\pi R|x|/K\). Hence replacing the marks \(P(x)Q(y)\) by \(P(g(x))Q(g(y))\) changes the rectangle sum by at most
\[
\frac{2\pi R}{K}(\deg P+\deg Q)\,\#\mathrm{rectangle}\,
 \|P\|_R\|Q\|_R,\qquad
 \|P\|_R=\sum_i |P_i|R^i .
\]
Constant marks require no change. For positive degree take \(K\) large enough to make this error at most one quarter of the assigned precision allowance. Expanding gives at most \((1+\deg P)(1+\deg Q)\) unweighted rectangle calls, with modulus \(DK\). Since \(|1-z|\ge4/K\), the expanded coefficient one-norm is at most \((1+K)^{\deg P+\deg Q}\|P\|_R\|Q\|_R\). Approximating the coefficients and rectangle calls individually to the final precision plus the logarithms of this bound, the rectangle size and the number of terms suffices, taking the elementary root \(z\) with an additional \(O((1+\deg P+\deg Q)\log(2K))\) guard bits. The starting rational coefficients, endpoints, logarithms of the mark norms and of \(K\) all have polynomial size in \(r,\log N\) and the requested precision. The number of lift and knot pairs is polynomial in \(r\); the two explicit normalizing factors and the factor \(2/d\) have polynomial bit length. Consequently the complete algorithm for absolute error \(2^{-b}\) costs \(\operatorname{poly}(r,\log N,b)\).

## What address restrictions cost

For a dyadic divisor \(P_0\mid d\), restrict to \(m=m_0\bmod P_0\) with \(m_0\) odd. After the substitution the extra condition is
\[
  w s_0=m_0 v\bmod P_0 .
\]
It is constant over the entire \(z\) sum. For a fixed stationary root, split \(v\) into its odd residue classes modulo \(P_0\); each determines the class of \(w\). Reindex these two progressions before calling the same bilinear evaluator. The conditional average uses factor \(P_0/d\) in place of \(2/d\) for \(P_0\ge2\). For \(P_0=1\) the unrestricted factor applies. The cost is \(O(\max(1,P_0/2))\) times a polynomial in \(r,\log N,b\). For any deeper \(P_0\mid D\) one can instead enumerate the \(D/P_0\) specified labels using the individual terminal scores. This bounds the initial and final levels of a putative address search. An algorithm which decides the middle bits at quarter cost also needs a quantitative distinction between the true branch and competing branches. Neither the complete correlation nor the congruence \(m(\lambda/m)=\lambda\bmod D\) supplies that distinction.
## Distinguishing two putative addresses with two readings

Write \(V(m)=U_1(m)\overline{U_2(\lambda m^{-1})}\). This section concerns an individual complex value of \(V\). Suppose two readings are supplied at the same unknown odd address, each for a specified lift and sign. Two small numerator sets suffice to identify that address modulo \(D/2\) with polynomially many precision bits.

Indeed every odd square is \(1\bmod 8\). Put \(J=D/8\); \(J^2=0\bmod D\). For every integer \(j\) and every pair of real single-arm readings,
\[
V(m+jJ)=e_8(-I j(a_1+a_2\lambda))V(m),\qquad V(-m)=\overline{V(m)}.
\]
The first identity uses \((m+jJ)^{-1}=m^{-1}-jJ m^{-2}\bmod D\) and \(m^{-2}=1\bmod8\). Thus the magnitudes alone always agree on the two cosets \(\pm m\bmod J\). They are disjoint because \(m\) is odd and \(J\ge8\). The complex values always agree on \(m\) and \(m+D/2\) for every sign pair.

To see exactly which other labels can be distinguished, choose \(a_1=1\) and select \(a_2\) so that \(1+a_2\lambda=2\bmod4\). Use lift index one. For the first arm the padded starts \(N+2-DB\) and \(N+10-DB\) retain respectively \(\{1\}\) and \(\{1,3\}\) when \(DB\ge10\) and \(H\ge3\). In the other arm retain just \(\{1\}\) using start \(N+2-DB\) for the positive sign or \(N-1\) for the negative sign. Here \(S\ge2\), so the two numerator weights are \(c_r(0)=1\) and \(c_r(1)=r\). With \(K_0=N/(DS^r)\) the resulting two paired readings satisfy
\[
 |V_{\rm single}(m)|=K_0^2,\qquad
 \frac{V_{\rm double}(m)}{V_{\rm single}(m)}
       =1+r e_D(-8 I m).
\]
The ratio gives \(m\bmod J\). At fixed \(m\bmod J\), the phase of \(V_{\rm single}\) on the eight candidate lifts runs through four distinct fourth-root multiples, twice each. Testing those eight candidates resolves \(m\bmod D/2\). An absolute complex error of \(K_0^2/(100(1+r)D)\) in each reading suffices: dividing two perturbed readings changes the ratio by at most \(2(2+r)/(100(1+r)D)\), and the true candidate phases after subtracting one and dividing by \(r\) have separation at least \(4/J\). The initial nearest phase index is computable via an argument to \(O(\log D)\) bits and rounding, including wraparound. The four singleton phases at the second step have separation at least \(\sqrt{2}K_0^2\). The logarithm of the required inverse error is \(O(r\log N+\log(2D))\).

The squared magnitude of the second reading, divided by \(K_0^4\), is \(1+r^2+2r\cos(2\pi\,8I m/D)\). Consequently two labels have equal magnitudes for every permitted real single-arm paired reading exactly when \(m'=\pm m\bmod J\). The two complex readings give the stronger distinction above. An observer who specifies \(m\) can compute these values directly. Obtaining the readings at a hidden address tied to a factor is a separate sampling or measurement requirement. For balanced factors \(D\asymp\sqrt N\), so recovering such an address modulo \(D/2\) would leave only constantly many integer lifts to test.
