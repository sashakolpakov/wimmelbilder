# Two interpolations in a marked overorder

Let \(h\ge3\) be odd, \(N\ge3\) odd, \(c\ge1\) integral and \(1=b_1<b_2<\cdots<b_m\) odd, with \(m=h-1\). Assume the first polynomial of [the arbitrarily spaced slope construction](unit-signs-for-arbitrarily-spaced-integer-slopes.md) is irreducible. Use its reciprocal coordinates \(y=z^2\), \(U=(z+1)/(z-1)\) and \(Q(y)=\prod_j(y-b_j^2)\). The equation is \(1+(Ny+c)Q(y)=0\). Write \(y_0=-s<0\), and write \(y_i=x_i^2>0\) at the site \(b_i\), with \(x_i>0\). Let \(\mathcal O=\mathbb Z[U]\). Consider an order \(\mathcal O'\) in the same field, stable under \(z\mapsto-z\), with \(D\mathcal O'\subseteq\mathcal O\) for a supplied integer \(D\ge1\) coprime to \(N\). The marking \(U\mapsto1\bmod N\) extends uniquely by \(\phi'(\eta)=D^{-1}\phi(D\eta)\). Multiplicativity follows by clearing \(D^2\), and the extended map is invariant under the involution.

Define
\[
 R=\prod_{i=1}^m\frac{s+b_i^2}{s+y_i},\qquad
 \epsilon=\frac{32}{\sqrt N(1+s)^{3/2}},\qquad
 \Delta=\epsilon+\frac{2050}{N(1+s)^2}.
\]
If
\[
        D(2R/\sqrt s+2\epsilon)<2^{2h}N,                          \tag{1}
\]
then a mixed marked relative unit in \(\mathcal O'\) implies a proper prime divisor of \(N\) at most \(D\Delta\). Here mixed means its square is one modulo \(N\) and its value differs from both global signs. In particular, if the least prime divisor of \(N\) is at least \(\eta\sqrt N\), where \(0<\eta\le1\), and
\[
        N\ge2^{16},\qquad N\le c\le2N,\qquad D\le\eta N/64,        \tag{2}
\]
then the marked image of the relative norm-one units of \(\mathcal O'\) consists of the two global signs at all unit heights.

## Two estimates from the same representative

The reciprocal brackets sharpen to \(|y_i-b_i^2|<1/8\). At either bracket endpoint the other factors of \(Q\) have magnitude greater than seven. Even when \(m=2\), \((Ny+c)|Q(y)|>1\) there, with opposite signs across the bracket. Thus \(|x_i-b_i|\le1/(8b_i)\), \(x_i\ge7b_i/8\), and \(|x_i-x_j|\ge(7/4)|i-j|\). At the negative root \(Ns=c+1/Q(-s)\), with \(Q(-s)=\prod_j(s+b_j^2)\ge1\). In particular \(Ny_i+c\ge N(s+y_i)/2\).

For a relative norm-one unit \(\gamma\), subtract the nearest integers from its real log coefficients in the basis of the \(V_j=(z+b_j)/(z-b_j)\) as in the slope construction. The resulting \(\gamma\) has the same mark. At \(z=i\sqrt s\) write \(\gamma=e^{i\theta}\). At both \(z=\pm x_i\) the centered coefficients bound its magnitude by \(\prod_j(x_i+b_j)/\sqrt{|Q(y_i)|}\).

For \(d=1,-1\) use the two integral multipliers with mark one
\[
       M_d=\frac{(z+d)Q(z^2)}{(z-1)^{2h-1}} .
\]
They are products of the integral affine factors \((z\pm b_j)/(z-1)\) and \((z+d)/(z-1)\). Let \(r_d\) be the evaluation at 1 of the unique rational polynomial in \(U\) of degree \(<2h\) representing \(\gamma M_d\). Then \(Dr_d\) is an integer congruent to \(D\phi'(\gamma)\pmod N\). The Lagrange weight at the node belonging to \(z\) is \((z-1)^{2h-1}/\prod_{z'\ne z}(z-z')\), with all \(2h\) signed nodes included. The negative conjugate pair contributes exactly \(R(\cos\theta+d\sin\theta/\sqrt s)\). The opposite orientations above each \(y_i>0\) have total absolute contribution at most
\[
 \frac{\max(1,x_i)}{x_i}\,
 \frac{\prod_j(x_i+b_j)}
 {\sqrt{Ny_i+c}\,(s+y_i)\prod_{j>0,\ j\ne i}|y_i-y_j|}.
\]
Indeed \(|x_i+d|+|-x_i+d|=2\max(1,x_i)\). The paired product \(\prod_{j\ne i}(x_i+b_j)/(x_i+x_j)\) is at most \(\exp(\sum_{b\ {\rm odd}}1/(7b^2))<4/3\), since the sum of the inverse squares of all positive odd numbers is less than \(3/2\). The remaining numerator \(x_i+b_i\) costs less than three at \(i=1\), and \((x_i+b_i)/|x_i-x_1|<5\) at \(i>1\). Applying the spacing bound to the other factors gives
\[
 \sum_i\frac{x_i+b_i}{\prod_{j\ne i}|x_i-x_j|}
 \le 3+5\frac{(8/7)^{m-2}}{(m-2)!}<9 .
\]
As \(s+y_i\ge(7/8)(1+s)\), the positive contribution is bounded by \((8/7)(4/3)\sqrt2(8/7)^{3/2}\,9/[\sqrt N(1+s)^{3/2}]<\epsilon\). Consequently
\[
       r_d=R(\cos\theta+d\sin\theta/\sqrt s)+e_d,\qquad |e_d|\le\epsilon.
                                                                    \tag{3}
\]

The node equation also gives \(|y_i-b_i^2|\le 2/[7^{m-1}N(s+y_i)]\). Applying the mean-value bound to each logarithm in \(R\) yields
\[
 |\log R|\le \frac{3m}{7^{m-1}N(1+s)^2}\le \frac{1}{N(1+s)^2}.
\]
Hence \(R>1/2\) and \(|R-1|\le2/[N(1+s)^2]\).

## The coefficient that vanishes

Let \(P\) be the reduced polynomial of \(\gamma M_{-1}\) and \(\mu\) the monic minimal polynomial of \(U\). As \(M_1=UM_{-1}\), polynomial reduction gives
\[
       r_1-r_{-1}=-\mu(1)[T^{2h-1}]P,\qquad |\mu(1)|=2^{2h}N .
\]
Since \(DP\) has integral coefficients, (1) and (3) force \(r_1=r_{-1}\) and the leading coefficient to vanish. This removes one coefficient. For example, \(\gamma=1\) already gives \(P=M_{-1}\) of degree \(2h-3\) in \(U\).

Write \(r\) for the common value. Subtracting (3) shows \(|\sin\theta|\le\sqrt s\,\epsilon/R\). Averaging (3) and using \(1-|\cos\theta|\le\sin^2\theta\) gives
\[
       \min_{\sigma=\pm1}|r-\sigma|
       \le \epsilon+|R-1|+s\epsilon^2/R\le\Delta .
\]
For a mixed mark, both \(\gcd(Dr-D,N)\) and \(\gcd(Dr+D,N)\) are proper divisors greater than one. This follows prime power by prime power because \(N\) is odd and \(D\) is a unit modulo \(N\). The nonzero integer \(Dr-\sigma D\) of smaller magnitude therefore has a prime divisor of \(N\). Scanning positive integers up to \(\lfloor D\Delta\rfloor\) for a gcd yields a verified factor whenever a mixed unit exists and (1) holds. A certified upper bound on the scan length suffices. Its work is linear in the numerical cutoff times a polynomial in the input lengths. A supplied unit in written rational coordinates already gives its mark directly by clearing \(D\). A mixed mark then gives a proper gcd without this scan. These bounds provide no unit or factoring guarantee on other inputs.

Under (2), \(1\le s\le2+1/N\), \(R<2\), \(\epsilon\le32/\sqrt N\), and \(\Delta\le41/\sqrt N\). These imply (1) and \(D\Delta<\eta\sqrt N\), proving the assertion. The written data give sufficient rational bounds for all the tests through \(c/N<s\le(c+1)/N\).

## A bound without a least-prime hypothesis

Each of the two integer representatives satisfies the stronger congruence
\[
                 (Dr_d)^2\equiv D^2\pmod{2^{2h}N}.                 \tag{4}
\]
To see this, let \(P_d(T)\) represent \(\gamma M_d\) in the reduced basis, and let \(m_d(T)\in\mathbb Z[T]\) be the affine-factor product representing \(M_d\), with \(m_d(1)=1\). Choose \(k\ge\max(\deg P_d,\deg m_d)\). The polynomial
\[
 T^k\big[(DP_d(T))(DP_d(T^{-1}))-D^2m_d(T)m_d(T^{-1})\big]
\]
is integral and vanishes at \(U\) by relative norm one. Its monic minimal polynomial \(\mu\) therefore divides this polynomial in \(\mathbb Z[T]\). Evaluation at one gives (4), including when \(D\) is even.

Under (1), (4) applies to the common \(r\). Since \(\min_{\sigma=\pm1}|r-\sigma|\le\Delta\), one has \(|(Dr)^2-D^2|\le D^2\Delta(2+\Delta)\). If this last bound is strictly below \(2^{2h}N\), integer equality follows. Then \(r=\pm1\), and \(D\) is invertible modulo \(N\), so every mark is a global sign.

In particular, for every odd \(N\ge2^{16}\) and \(N\le c\le2N\), it suffices that
\[
                             D\le 2^h N^{3/4}/16 .
\]
Here \(s\ge1,\ R<2,\ \epsilon\le1/8\), so the left side of (1) is at most \((17/4)D<2^{2h}N\). Also \(\Delta\le41/\sqrt N<1\), and hence
\[
      D^2\Delta(2+\Delta)
      \le (123/256)\,2^{2h}N < 2^{2h}N .
\]
This order bound holds for unbalanced composites as well as prime powers under the same irreducibility and coprimality assumptions.
