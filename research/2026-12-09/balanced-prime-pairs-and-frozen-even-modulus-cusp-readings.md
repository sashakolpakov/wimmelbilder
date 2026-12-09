# Balanced prime pairs and frozen even-modulus cusp readings

Let \(U\) grow and set \(X=\sqrt U,\ m=\lceil\log_2(2U)\rceil\). Draw primes \(p,r\) independently and uniformly from two real intervals with lengths and endpoints comparable to \(X\), whose products lie in \((U,2U]\). The comparison constants are fixed. Conditional on \(p\ne r\), the target \(\sigma_1(pr)-(pr+1)\) equals \(p+r\). A frozen partial reading from the even-modulus construction has little chance to recover this sum, even if the modulus has been chosen to give large aligned rows on every input.

Partition the inputs into \(P=U^{o(1)}\) disjoint real intervals. On each interval use \(q(n)=2(n+C)\asymp Um\), a fixed positive \(M\mid C\), and a fixed \(8m\le V\le16m\). Use a frozen linear combination of the normalized cusp summands at odd denominators \(1<c\le C_0 X\) dividing \(M\). For \((n,M)=1\) the frozen indices are \(c,\ y=[(q/2)h]_c,\ k\), with offset \(s=2k+1-2y/c\) in \([-C_1m,C_1m]\). The complex coefficients have modulus at most one. Add an arbitrary complex affine function of \(n\) fixed on each interval. Denote the resulting full partial reading by \(S(n)\). The direct full projection on all odd addresses is \(D(n)=\sigma_1(n)+o(1)\). All size constants are uniform over the intervals. [Even-modulus projection and disk bound](signed-complements-on-plateaus-of-an-input-dependent-even-modulus.md)

Consider either of these two domains of summands.

- On high rows, allow arbitrary frozen coefficients by site. Assume every retained site has transformed height \(qV/[c^2(s^2+V^2)]\ge 10m\) at every eligible input on its interval.
- At any \(c\le C_0X\), allow a bounded number of contiguous offset intervals per denominator. On each such interval use a common bounded coefficient for all its numerators and addresses. Freeze this data throughout the input interval.

In the first case take \(W=1\). In the second take \(W=U^{1/4+o(1)}\) as a uniform upper bound specified in the proof. If the prime intervals satisfy \(r/p\ge1+\kappa\) throughout for some fixed \(\kappa>0\), then for any \(E\ge0\),
\[
 \Pr\{\, |S(pr)-D(pr)|\le E\,\mid p\ne r\,\}
 \ \ll_\kappa\ \frac{E+W+1}{X} + X^{-7/8+o(1)} .                 \tag{1}
\]
Without the separation from the diagonal, the first term can be replaced by \(O(\sqrt{(E+W+1)/X})\). In particular a tolerance \(o(\sqrt U)\) succeeds on a vanishing fraction in both cases. One can count every input with \((pr,M)>1\) as a success in these upper bounds. The estimates concern this signed partial reading with its optional fixed affine calibration.

## Polynomial approximation on the input intervals

The elementary contribution before affine calibration is a function \(F(n)\) bounded by \(O(Um)\) on every complex disk of radius \(U/10\) around a real point of its interval. This is the explicit elementary sum, with phase \(e(-y/c)\) frozen in the unit-residue coordinate. Its analytic expression remains valid as a continuation on the disk even when the discrete prescription used on the adjacent real interval differs. Divide each interval into \(O(1)\) pieces of length at most \(U/20\). Taylor expansion about each midpoint gives absolute error at most one on that piece at degree \(d=O(\log U)\) with a uniform constant. The real part of the approximant is a real polynomial on real inputs. Any affine calibration can be added exactly. Its coefficient sizes are unrestricted in this counting argument.

On high rows the transformed Fourier remainder in the normalized partial reading has absolute value less than one for all sufficiently large \(U\). Its unnormalized size per address is \(O(q^2e^{-20\pi m})\); summing over \(O(m\sum_{c\le C_0X}c)\) possible addresses and applying the normalization \(O(1/q)\) proves the claim. In the contiguous-interval case the nonconstant remainder at one denominator is \(O(U^{1/4+o(1)})\). Indeed the hard-interval proof groups the offsets into \(O(m)\) translates, completes the unit-numerator characters on each interval, and uses \(\tau(c)\sqrt{c\ell}\log(2c)\) at mode \(\ell\ge1\). It uses that \(q/2\) is integral in the cyclic-interval character, and applies here since \((q/2,c)=1\). The transformed height on the range is \(\gg_{C_1} U/c^2\gg_{C_0,C_1}1\). The same partial summation thus gives
\[
 O\!\left(\tau(c)\log(2c)\,\frac{q}{m c^{3/2}}\,
                        e^{-\gamma U/c^2}\right)
   =O(U^{1/4+o(1)})
\]
uniformly for \(c\le C_0X\), with fixed \(\gamma>0\). Summing only over divisors of \(M\le C=O(Um)\) and the bounded number of intervals per divisor costs \(U^{o(1)}\). This gives the stated \(W\) for moderate rows. This estimate uses the contiguous-interval restriction on the coefficients. [Hard interval completion](hard-moderate-cusp-rows-and-their-resonant-prime-denominators.md#all-denominators-after-removing-the-elementary-term)

We have \(P'=O(P)\) pieces and a real polynomial \(G_i\) on each piece, including the real affine calibration and subtracting \(n+1\). For a successful distinct prime pair in that piece with \((pr,M)=1\), necessarily
\[
                   |p+r-G_i(pr)|\le E_* ,\qquad E_*=E+W+O(1).     \tag{2}
\]
For each input interval the exceptional integer \(M\) has \(O(1)\) prime divisors in the two candidate prime ranges since \(M=O(Um)\) and all such primes are \(\asymp X\). Counting every pair with one of those prime factors costs \(O(PX)\) pairs.

## How many products can fit a prescribed sum

For the \(i\)-th piece let \(R_i\) be the set of real \((x,y)\) in the original rectangle with \(xy\) in that piece and \(|x+y-G_i(xy)|\le E_*\). In coordinates \(n=xy,\ x\), the area element is \(dn\,dx/x\). On a separated rectangle the derivative of \(x+n/x\) in \(x\) is \(1-y/x\le-\kappa\). For fixed \(n\), the admissible \(x\) form an interval of length \(O_\kappa(E_*)\), using also that the original rectangular constraints cut out an interval in \(x\). On a general balanced rectangle, \(d^2(x+n/x)/dx^2=2n/x^3\gg 1/X\). On each side of its minimum a change in \(x\) of length \(l\) changes the value by at least \(c\,l^2/X\). The total admissible length there is \(O(\sqrt{X E_*})\). As the \(n\)-pieces are disjoint and \(x\asymp X\), their total area satisfies
\[
      \sum_i |R_i|\ll_\kappa X E_* \quad\hbox{or}\quad
      \sum_i |R_i|\ll X^{3/2}\sqrt{E_*},
                                                                  \tag{3}
\]
respectively. These inequalities do not depend on the polynomial coefficients.

Every horizontal or vertical section of \(R_i\) has \(O(d+1)\) interval components, allowing isolated points. The two equalities involving \(G_i\) have univariate degree at most \(\max(1,d)\) on such a line; the rectangle and \(xy\)-range add only a constant number of boundaries. An identically zero boundary polynomial imposes no cuts. For positive integers \(a,b\), elementary interval rounding in these sections gives
\[
 \#\{(x,y)\in R_i\cap\mathbb Z^2:a\mid x,\ b\mid y\}
 =\frac{|R_i|}{ab}
  +O\!\left((d+1)(1+X/a+X/b)\right).                             \tag{4}
\]
First fix a multiple of \(a\) and replace the count of multiples of \(b\) by the vertical length divided by \(b\), with error \(O(d+1)\). By Fubini the resulting length sum integrates the number of multiples of \(a\) in each horizontal section. Rounding that count gives the other error term. This argument handles either convention at an endpoint. Already (4) at \(a=b=1\) bounds the number of possible prime pairs by the area plus \(O(P'(d+1)X)\).

For (1), sieve the two coordinates. The following uses the elementary upper weights in the prime-pair argument with no modulus in (4). Take \(z=X^{1/[64(t_0+1)]}\), where \(t_0\ge1\) is a fixed integer. Divide the primes through \(z\) into the successive blocks \((z^{2^{-i-1}},z^{2^{-i}}]\). For each coordinate take the product of the even Bonferroni upper functions of orders \(2(t_0+i)\) for these blocks. Each is a nonnegative pointwise majorant of survival. Every prime in our rectangle survives. On a coordinate the expansion uses coefficients of absolute value at most one at squarefree integers at most \(z^{4(t_0+1)}\). In the model with independent prime divisibilities the product of expectations is \(O(1/\log z)\): each block has bounded \(\sum 1/p\), its survival product is bounded below, and the factorial error of the even truncation relative to that product is summable over the blocks. The full survival product is at most the reciprocal of \(\sum_{n\le z}1/n\). [Explicit upper weights and main-term bound](aligned-hard-cusp-windows-on-balanced-semiprimes.md#uniform-prime-pair-count-in-a-unit-product-class)

Apply (4) to both expanded coordinate weights and to all pieces. The area main term gives the product of the two independent-coordinate expectations. The total unsigned error from (4) is
\[
 O\!\left(z^{8(t_0+1)}P'(d+1)X\right)=X^{9/8+o(1)} .
\]
Thus the number of successful prime pairs is at most \(O(\sum_i |R_i|/\log^2 X)+X^{9/8+o(1)}+O(PX)\). The denominator is \(\asymp X^2/\log^2 X\) by the prime number theorem on the two fixed relative-width intervals. Conditioning on \(p\ne r\) changes it by \(1+o(1)\). Equations (2) and (3) give (1). [Prime number theorem](https://dlmf.nist.gov/27.2.E3)

The hypotheses permit any prescribed subpolynomial number of intervals of frozen behavior, including the construction that keeps a factored \(M\asymp Um\) fixed across a length class and takes \(q=2(n+M)\). If the choice of primes, site weights, score cutoffs, or nonlinear readout changes with each input, a separate argument would have to bound the sets of inputs on which it succeeds.
