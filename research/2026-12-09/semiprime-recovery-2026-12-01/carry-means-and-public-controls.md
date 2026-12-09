# Carry means and public controls

The bounded carry of the coherent four-arm lift is close to a publicly computable constant on every unit lag of a balanced semiprime. Unit screening gives a known-form mask term in its Fourier coefficients. A pointwise control allows one power of \(N\) in the output scaling, but the remaining mean is still close to its public uniform-coordinate reference. [The four-arm lift](coherent-four-arm-lift-readings.md) · [The bounded shared carry output](shared-chart-lift-band-estimates.md)

Let \(N=pq\) for distinct odd primes with \(p<q<2p\). Keep the good two-column naming table and prime conductor \(s\) of the four-arm construction. Its last arm is \(b\), with least positive representative \(u_b\), sign \(\sigma_b\), and form
\[
 Q_b(y)=y_0^2+y_1^2-y_2^2-u_b y_3^2 .
\]
Here \(Q_b(y)\) uses the ordinary integer representatives \(0\le y_i<N\), with congruences taken modulo \(N\). Write \(T(\xi)=\sum_n t_n e(n\xi)\) for the coherent product with three zero-word helpers. Every Fourier coefficient of a sequence on \(\mathbb Z/N\) below includes the factor \(1/N\).

## Exact carry and periodic interpolation

At a unit lag \(|\ell|\le N\), when \(J\) exceeds every physical lift index in absolute value, the expectation of the rescaled shared carry is
\[
 C(\ell)=(J/N^2)\mathbb E(Y_\ell-Y_\ell^{(1)})
        =-\frac1{N^2}\sum_{n\equiv\ell\bmod N}|n-\ell|t_n .          \tag{1}
\]
Indeed \(NJ\) times the \(\ell\)-th Fourier coefficient of \(T|D_J(N\cdot)|^2\) is \(N\sum_{n\equiv\ell}t_n(1-|n-\ell|/(NJ))\). Subtracting the unit-weight term gives (1). The absolute-kernel expression defines \(C\) algebraically also at nonunit lags. The unit-lag sampler does not acquire those values.

For \(0\le r<N\), put
\[
 \widetilde C(r)=(1-r/N)C(r)+(r/N)C(r-N).
\]
For each \(n\equiv r\bmod N\) the absolute-value kernel is affine between \(r-N\) and \(r\), so
\[
 \widetilde C(r)=-N^{-2}\sum_{n\equiv r}|n|t_n,\qquad
 \widehat{\widetilde C}(k)=-N^{-3}(|D|T)(-k/N),
\]
where \(|D|T=\sum_n |n|t_n e(n\xi)\). The two lags in this interpolation are both units when \(r\) is a unit. The kernel also gives \(C(\ell+N)-2C(\ell)+C(\ell-N)=-2t_\ell/N\) on the algebraic extension. A shifted-lag use of this formula must cover those three lift ranges.

## Uniform carry control

Put
\[
 m_2=\frac1N\sum_{z=0}^{N-1}(z/N)^2=\frac{(N-1)(2N-1)}{6N^2},
 \qquad K=-\frac{m_2}{4N}\sum_b\sigma_bu_b .
\]
For every unit \(|\ell|\le N\) one has
\[
                             C(\ell)=K+O(1/N).                    \tag{2}
\]
For all lags in that range the weaker algebraic bound \(C(\ell)=K+O(1/p+1/q)\) holds.

To prove both, expand \(t_n\) in (1) as the signed four-root law. The scalar absolute difference \(|Q_b(y)-\ell|\) differs from \(u_b y_3^2\) by at most \(2N^2+N\). At fixed \(y_3=z\), the number of completions to \(Q_b(y)=\ell\bmod N\) is
\[
 N^2\prod_{l=p,q}\left(1+\frac{\chi_l(\ell+u_bz^2)}l\right).
\]
At a prime, write the three-helper form in hyperbolic coordinates \(2ab+y_1^2\). The number of \(a,b\) at a nonzero value is \(l-1\) and at zero is \(2l-1\). Summing over \(y_1\) gives \(l^2+l\chi_l(\ell+u_bz^2)\). Total fiber sizes are \(O(N^3)\), so replacing the absolute weight by \(u_b z^2\) in (1) costs \(O(1/N)\). The same size bound shows \(\sum_{n\equiv r}|t_n|=O(1/N)\), and therefore \(|\widetilde C(r)-C(r)|=O(N^{-2})\).

The leading marginal contribution to (1) is
\[
 -\tfrac14\sum_b\sigma_b \frac{u_b}{N}
   \frac1N\sum_z (z/N)^2\prod_{l=p,q}\left(1+\frac{\chi_l(\ell+u_b z^2)}l\right).
\]
The constant term is \(K\), and the cross-character term costs \(O(1/N)\). For a unit \(\ell\), the local mean of \(\chi_l(\ell+u_b z^2)\) over \(z\bmod l\) is \(-\chi_l(u_b)/l\), by the two-square norm count at a nonzero value. With \(z=d+lj\), \(0\le d<l\), the average of \((z/N)^2\) over \(0\le j<N/l\) is a common constant plus \(O(l/N)\), uniformly in \(d\). Thus each first-character term costs \(O(l^{-2}+N^{-1})\). Without the unit condition the absolute bound \(1/l\) suffices. This proves (2).

There are \(O(N/p+N/q)\) nonunit residues. On the full algebraic sequence \(C(r)\), every nonzero Fourier coefficient is \(O(1/N)\) by (2), the weaker nonunit bound, and the density of nonunits. The same conclusion holds for the unit-screened, publicly centered sequence \(\mathbf1_{(r,N)=1}(C(r)-K)\), including its zero mode. For the uncentered unit screening one instead has
\[
 \widehat{\mathbf1_{(\cdot,N)=1}C}(k)=K\,c_N(k)/N+O(1/N),
\]
where \(c_N\) is the Ramanujan sum. At proper-gcd modes the mask term may have magnitude of order \(N^{-1/2}\). This term comes from unit screening, and the publicly centered carry removes it.

## A pointwise control with a larger scale

In the actual carry record, subtract \(u_b y_3^2\) from the absolute difference for each word before multiplying its signed output by \(N\). This is a paid pointwise operation on the same accepted chart coordinates. Its weight is
\[
 W_{b,\ell}(y)=\frac{|Q_b(y)-\ell|-u_b y_3^2}{N^2}.
\]
It is bounded by an absolute constant, because \(P=y_0^2+y_1^2-y_2^2-\ell\) gives \(|P-U|-U=-P+2(P-U)_+\) for \(U=u_b y_3^2\). Its signed mean uses the same fiber measures, assigning mass \(N^{-3}\) per point, with total mass depending on the fiber:
\[
 C_{\rm res}(\ell)=-\tfrac14\sum_b\sigma_b\,N^{-3}
                         \sum_{Q_b(y)=\ell\bmod N} W_{b,\ell}(y).
\]
A public reference independent of the lag is
\[
 K_{\rm res}=-\tfrac14\sum_b\sigma_b\,\mathbb E_{y\ {\rm uniform}} W_{b,0}(y).
\]
A bounded public sample for this reference draws independent uniform coordinates modulo \(N\) and evaluates the displayed weight and word sum. No conditional sampling, evaluation of the mean, or quadrature is needed to subtract this reference in expectation.

In fact one has the uniform bound
\[
                    |C_{\rm res}(\ell)-K_{\rm res}|
                       =O(N^{-1/6}\log^4(2N))                     \tag{3}
\]
on the stated range for balanced semiprimes. To prove it, let \(\mu_{b,\ell}\) be the measure giving mass \(N^{-3}\) to each point on the full modular fiber, and let \(\nu\) be uniform on the four-dimensional ring. For any additive Fourier character, insert the additive congruence test with multiplier \(a\bmod N\). The \(a=0\) term is exactly the coefficient under \(\nu\). If \(a\ne0\) has reduced denominator \(m=N/\gcd(a,N)\), each of the four complete sums is zero or has modulus \(N/\sqrt m\), by reduction to modulus \(m\) and completing the square with its linear term. After the factor \(N^{-4}\), the product contributes at most \(1/m^2\) per \(a\). Summing over \(a\ne0\), the absolute Fourier discrepancy is at most
\[
                       1/p+1/q+1/N .
\]
This bound holds for every character and every lag. The Fourier coefficient one-norm of any product of four residue intervals is \(O(\log^4(2N))\) by the geometric sum in each coordinate. The mass discrepancy on any such box is therefore \(O(N^{-1/2}\log^4(2N))\) on balanced inputs.

Replacing \(\ell\) by zero in the weight alone costs \(O(1/N)\). The polynomial part of \(W_{b,0}\) is a sum of bounded monotone one-coordinate functions in \(y_i/N\). Each can be expressed as a sum of interval indicators with bounded absolute coefficient sum by telescoping. The positive-part term is the function
\[
 (x_0^2+x_1^2-x_2^2-v^2)_+,
 \qquad x_i=y_i/N,\quad v=\sqrt{u_b}\,y_3/N .
\]
It vanishes for \(v\ge2\). On the remaining box, use a mesh of size \(1/H\) in each unit coordinate and \(2/H\) in \(v\). The sampled grid function approximates the positive part uniformly to \(O(1/H)\). Reflect the last two axes to make its underlying expression increasing in every coordinate. Expand the grid function in prefix or suffix boxes by successive finite differences from a corner of the grid. For a difference involving \(d\ge2\) axes, the coefficient vanishes unless the corresponding grid cell strictly crosses the zero surface. On either side the positive part is zero or additive in the coordinates, so such a mixed difference is zero. On the \(d\)-dimensional face for those differences, at most \(O(H^{d-1})\) cells cross the surface. Indeed each chain of cells translating all \(d\) indices by one step includes at most one strict crossing, by monotonicity. Each coefficient has magnitude \(O(1/H)\) by the Lipschitz bound, and the one-axis differences have bounded absolute sum. Thus the box expansion has absolute coefficient sum \(O(H^2)\). The preimages of these boxes in the integer coordinates are still products of intervals, including the cutoff \(v\le2\).

The fiber and uniform masses are bounded absolutely. The mesh error and the Fourier box estimate together give
\[
 O\bigl(H^{-1}+H^2 N^{-1/2}\log^4(2N)\bigr)
\]
in the expectation discrepancy. Taking \(H\) of order \(N^{1/6}\) proves (3). The mesh is used to prove the bound, and the actual reading evaluates \(W_{b,\ell}\) directly. The chart trials and the uniform reference trial both have polynomial bit cost in \(\log N\).

The unit-screened mean \(C_{\rm res}-K_{\rm res}\) therefore has every Fourier coefficient of polynomially small size. In particular neither the raw centered carry nor this one-power pointwise correction supplies a proper-gcd mode at inverse-\(L_N[1/4,O(1)]\) size. This bound concerns these specific readings and the stated lag range.
