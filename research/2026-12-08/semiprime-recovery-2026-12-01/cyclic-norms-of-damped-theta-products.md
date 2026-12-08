# Cyclic norms of damped theta products

The Jacobi product gives an exact scalar series for the cyclic norm of the damped theta function. Its first coefficient after rescaling is twice the divisor sum of the input. Even 2-adic damping gives the trivial norm at the required precision on growing inputs, and odd damping leaves a divergent scalar series. The real radial limit gives the Gauss determinant with the same hidden divisor weights that occur in the finite gcd product. [Gauss determinant and gcd product](dyadic-gcd-products-and-factorial-batching.md)

Let \(N>1\) be odd, \(H=(N-1)/2\), and \(X^N=1\). Let \(M_F\) denote cyclic multiplication by \(F\). Write \(P_1(X)=\sum_{y\bmod N}X^{y^2}\), \(D_0=\det M_{P_1}\), \(\Theta(z)=\sum_{n\in\mathbb Z}z^{n^2}\), and \(\sigma_1(N)=\sum_{d\mid N}d\). The damping variable defines the topology for the formal series.

## Exact formal norm

The Jacobi product at the third theta constant is
\[
 \Theta(z)=\prod_{a\ge1,\,a\text{ even}}(1-z^a)
            \prod_{a\ge1,\,a\text{ odd}}(1+z^a)^2 .
\]
The series and product agree in \(\mathbb Z[[z]]\), as follows from their analytic equality on the unit disk. Substituting \(z=tX\) is valid in the formal \(t\)-adic cyclic ring. [DLMF series](https://dlmf.nist.gov/20.2.E3) · [DLMF Jacobi product](https://dlmf.nist.gov/20.5.E3)

For \(a\ge1\) put \(g=\gcd(a,N)\), \(m=N/g\), and \(S=t^N\). Among \(X=\xi\) with \(\xi^N=1\), the values \(\xi^a\) run through every \(m\)-th root \(g\) times. Since \(m\) is odd,
\[
       \det M_{1\pm (tX)^a}=(1\pm S^{a/g})^g.
\]
The determinant is a polynomial in the cyclic coordinates, so this formula may be applied to consecutive finite truncations before taking the formal limit. Group the factors by \(m\) and write \(a=(N/m)b\) with \(\gcd(b,m)=1\). The parity of \(a\) is the parity of \(b\). Inclusion-exclusion on \(\gcd(b,m)=1\) transforms the resulting products into
\[
 \mathcal D_N(S):=\det M_{\Theta(tX)}
      =\prod_{d\mid N}\Theta(S^d)^{\mu(d)\sigma_1(N/d)}.
                                                                  \tag{1}
\]
In detail, impose \(d\mid b\) with weight \(\mu(d)\), substitute \(b=dc\), and sum \(N/m\) over \(d\mid m\mid N\), obtaining \(\sigma_1(N/d)\). Negative exponents in (1) are valid because every factor has constant term one. In particular
\[
                     [S]\mathcal D_N=2\sigma_1(N).                \tag{2}
\]
Thus the first coefficient of the rescaled series already uses an unknown divisor sum. On distinct-prime semiprimes this sum is \(N+p+q+1\). The unscaled coefficients of degrees one through \(N-1\) are zero.

A public unit prefactor preserves this first-coefficient information. If \(U_N(S)\) has a known odd constant term and a known linear coefficient, then
\[
 [S](U_N\mathcal D_N)=[S]U_N+2U_N(0)\sigma_1(N).
\]
Consequently its linear coefficient modulo \(2^k\) determines, and is determined by, \(2\sigma_1(N)\bmod2^k\) together with those public coefficients. Division by a known unit series has the same property. This observation concerns the first coefficient only; it does not exclude a finite specialization that cancels contributions from several orders.

For a finite truncation through degree \(T\) in \(S\), the gcd grouping can be implemented by scanning \(a\le NT\). This requires \(O(NT)\) gcds and \(O(NT\log N)\) polynomial multiplications at degree at most \(T\) and the requested coefficient precision, with exponentiation by squaring for the powers \(g\). In (1), only addresses \(d\le T\) contribute. With the factorization supplied, the weights at these addresses and the truncated theta powers take polynomial bit work in \(T,k,\log N\) modulo \(2^k\), including formal inversions. Without a source for those weights, this short product does not compute (2).

## Dyadic specialization

If \(v_2(t)>0\), the scalar series converges and \(\mathcal D_N(t^N)\equiv1\pmod{2^{Nv_2(t)+1}}\), since \(\Theta\) and its odd and even integer powers are one modulo two. In particular, this specialization has no informative bit at precision \(k=O(\log N)\) for sufficiently large \(N\).

If \(t\) is a 2-adic unit, the successive terms \(2t^{n^2}X^{n^2}\) of the paired theta sum have valuation one. In fact the norm series itself fails to converge at any such \(t\). Linearizing the determinant modulo four gives
\[
  \mathcal D_N(t^N)\equiv1+2N\sum_{n\ge1\, :\, N\mid n^2}t^{n^2}
                                                    \pmod4.       \tag{3}
\]
The trace of cyclic multiplication by \(X^j\) is \(N\) if \(N\mid j\) and zero otherwise. The displayed nonconstant exponents are exactly \(\lambda^2j^2\) for \(j\ge1\), where \(\lambda=\prod_{p^e\parallel N}p^{\lceil e/2\rceil}\). Each of their coefficients has dyadic valuation one. Equation (3) is a formal congruence and shows that the scalar coefficients times the powers of an odd \(t\) do not tend to zero. By contrast, the finite truncation of the theta *input* through exponent \(H^2\) before putting \(t=1\) is exactly the desired \(P_1\). The determinant of that finite input is not the corresponding specialization of (1).

## Real radial limit and a charged truncation

Put \(t=e^{-\tau}\) for \(\tau>0\). At an \(N\)-th root \(\xi\), group the square sum by \(n\bmod N\), and set
\[
         A_\xi(\tau)=N\sqrt{\tau/\pi}\,\Theta(e^{-\tau}\xi).
\]
The periodic sum of the Gaussian on a progression has Fourier coefficients \(\sqrt{\pi/\tau}\,e^{-\pi^2 h^2/(\tau N^2)}/N\). This follows by integrating the Gaussian Fourier transform over the unfolded real line. Its zero mode gives \(P_1(\xi)\), and the remaining sum gives the uniform bound
\[
 |A_\xi(\tau)-P_1(\xi)|\le 2N\rho/(1-\rho),\qquad
                         \rho=e^{-\pi^2/(\tau N^2)}.             \tag{4}
\]
The product of all \(A_\xi(\tau)\) equals \((N\sqrt{\tau/\pi})^N\mathcal D_N(e^{-N\tau})\). At fixed \(N\), the limit of (1) now uses \(\Theta(e^{-Nd\tau})\sim\sqrt{\pi/(Nd\tau)}\) and \(\sum_{d\mid N}\mu(d)\sigma_1(N/d)=N\). It gives
\[
   D_0=N^{N/2}\prod_{d\mid N}d^{-\mu(d)\sigma_1(N/d)/2}.         \tag{5}
\]
For \(p^e\parallel N\), the exponent from the product in (5) is \(\tfrac12(N/p^e)\sigma_1(p^{e-1})=\tfrac12\sum_{i=1}^e N/p^i\). This follows by writing the squarefree \(d\) divisible by \(p\) as \(pd'\) and using the same divisor convolution on \(N/p^e\). Adding the contribution of \(N^{N/2}\) reproduces \(D_0=N^{(N+1)/2}\prod_{j\le H}\gcd(j,N)\).

For an explicit absolute-rounding implementation, let \(\ell=\lceil\log_2N\rceil\), \(\tau=1/(16N^3\ell)\), and truncate each square sum at \(|n|\le M=16N^2\ell\). The tail is bounded by \(2e^{-\tau M(M+1)}/(1-e^{-\tau M})\). Together with (4) this bounds the error in each normalized amplitude by much less than \(2^{-8N\ell}\). The product error follows by telescoping and using \(|P_1(\xi)|\le N\), so per-amplitude absolute error \(2^{-8N\ell}\) is enough to round the real part of the final product to the integer \(D_0\). The parameter \(\tau\) has \(O(\log N)\) binary bits. Direct evaluation pays \(N\) centers, \(O(N^2\ell)\) terms at each, and \(O(N\ell)\) absolute precision bits plus guards for finite sums and products. The exponential, Gaussian prefactor and reduced phases can be computed with polynomial work in these bit lengths. This proves a finite real-limit computation with those costs. The integer rounded in this implementation has \(\Theta(N\log N)\) bits, since it lies between \(N^{(N+1)/2}\) and \(N^N\).

## Finite bilateral product at the complete square length

The natural finite analog of the two odd factors is
\[
  F_H(z,X)=\prod_{j=1}^H(1+zX^{2j-1})(1+z^{-1}X^{2j-1})
           =\sum_{n=-H}^H z^n X^{n^2}{N-1\brack H+n}_{X^2}.     \tag{6}
\]
For (6), reverse the second factors, extract \(z^{-H}X^{H^2}\), and apply the finite binomial expansion to the consecutive powers from \(X^{1-2H}\) through \(X^{2H-1}\) with ratio \(X^2\). We use the expansion as a polynomial identity, with Gaussian binomial coefficients defined as polynomials, so specialization at a root of unity is valid even when a quotient formula has vanishing numerator and denominator. [DLMF finite q-binomial expansion, equation 17.2.35](https://dlmf.nist.gov/17.2.E35)

For \(X=\xi\) of order \(m\mid N\), put \(Q=\xi^2\) and \(v=N/m\). For \(H+n=jm+b\), \(0\le b<m\), the finite coefficient has the exact value
\[
 {N-1\brack H+n}_{Q}={v-1\choose j}(-1)^b Q^{-b(b+1)/2}.
\]
Indeed, the coefficient of \(Z^{H+n}\) in \(\prod_{h=0}^{N-2}(1+ZQ^h)\) comes from \((1+Z^m)^{v-1}\sum_{b=0}^{m-1}(-ZQ^{-1})^b\). The factor \(Q^{(H+n)(H+n-1)/2}\) in the binomial expansion equals \(Q^{b(b-1)/2}\) because \(m\) is odd. After multiplying by \(\xi^{n^2}\), the root-of-unity phase becomes \(\xi^{H^2}\) at every \(n\), with the sign \((-1)^b\) retained, because \(2H+1=N\equiv0\pmod m\). Thus the weights in (6) cancel the varying quadratic phase in the coefficients at each root. Summing the remaining signs gives \(\sum_{b=0}^{m-1}(-1)^b=1\). In particular, \(F_H(1,\xi)=\xi^{H^2}2^{v-1}\), and its cyclic norm is \(2^{\sum_{a=0}^{N-1}(\gcd(a,N)-1)}\). It is zero modulo \(2^k\) already for \(k\le N-1\), from the trivial root. This calculation concerns the specific complete-length finite product (6). [Other finite product projectors](finite-product-ratios-and-primitive-projectors.md)

## Endomorphisms of the complete finite sum

For the complete finite sum, the change of variables \((y,z)\mapsto(y+z,y-z)\) is a bijection modulo odd \(N\). Therefore \(P_1(X)^2=P_1(X^2)^2\) in the cyclic ring. Taking determinants yields no smaller state, since \(X\mapsto X^2\) already permutes the \(N\)-th roots and preserves the determinant before squaring.

More generally, for any integer \(a\), set \(g=\gcd(a,N)\), \(m=N/g\), and let \(P_m\) denote the complete square sum of length \(m\). At every \(m\)-th root \(\eta\), \(P_1(\eta)=gP_m(\eta)\). The map \(\xi\mapsto\xi^a\) takes each \(m\)-th root exactly \(g\) times. Hence
\[
 \operatorname{Norm}_N(P_1(X^a))=g^N D_0(m)^g.
\]
Here \(D_0(1)=1\). Computing the gcd, reducing the exponent modulo N and recording the implicit substitution take polynomial bit work. This cost does not include expanding a cyclic coefficient array, which can have N positions. If \(g=1\), the determinant remains \(D_0(N)\); if \(1<g<N\), a proper divisor is already supplied by that gcd; and if \(g=N\), the result is the public value \(N^N\), whose residue has a fast modular exponentiation. This accounts for these endomorphisms only. Finite damped sums have weights that must be tracked under reduction of \(y+z\) and \(y-z\) modulo \(N\); the unweighted bijection alone gives no recurrence for those weights.

A fixed check on \(N=3,5,9,15,21,25,45\) compared the damped and finite norm products against cyclic determinants via modular elimination, at \(t=3\) for the damped form and modulo \(3^{5N+1}\) for both. These identities leave the target-cost dyadic source open.
