# Sharp RMS error for signed soft divisibility masks

The equal-weight prime mask has root mean square error of order \(\sqrt{X\log(2L)}/L\) on every sufficiently large balanced input in the stated range. This order is optimal among affine combinations of the same divisibility flags with unit weight at the actual factors. The coefficients can have either sign and include a constant offset. [Original soft mask and its evaluation cost](soft-divisibility-masks-for-factor-readings.md)

Take \(N=pq\) with \(3<p<q<2p\), \(X=\lceil\sqrt N\rceil\), and \(V\) the least power of two at least \(5X\). Take the odd primes \(\mathcal P\) in \([L,2L]\), where \(5\le L\le\exp(CQ_N)\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), and \(C\) is fixed. Screen \(\gcd(\ell,N)\) first. Write \(s=|\mathcal P|\asymp L/\log(2L)\). The original window satisfies \(0\le w\le1\), is one on \([-7X/4,7X/4]\), and is supported on \([-9X/4,9X/4]\).

For each odd \(x\) in the support interval, let \(y_x\) be the centered representative of \(N/x\bmod V\). Put \(u_x=w(x)w(y_x)\), \(h_x=(xy_x-N)/V\), and \(b_\ell(h)=\mathbf1_{\ell\mid h}\). The vector at \(h=0\) is \(\mathbf1\). For a function \(A\) of these flags put
\[
 G_A(a)=\sum_x u_x A(b(h_x))\,e^{2\pi i ax/U},\qquad
 T(a)=2\cos(2\pi ap/U)+2\cos(2\pi aq/U),
\]
where \(U\) is the least power of four exceeding \(64X^2\). The four coordinates at \(\pm p,\pm q\) have \(h_x=0\) and weight one. They are the only positive-weight coordinates with \(h_x=0\) for large \(N\). All \(x\)'s are distinct modulo \(U\). Thus for uniform \(a\bmod U\),
\[
 \|G_A-A(\mathbf1)T\|_2^2
       =\sum_{h_x\ne0}u_x^2\,|A(b(h_x))|^2.                         \tag{1}
\]

## Counting overlaps

Let \(I\) be the integers in either \([0.8X,0.9X]\) or \([-9X/4,9X/4]\), and \(\mu_I=\varphi(V)|I|^2/V^2\asymp X\). For squarefree \(d\) supported on \(\mathcal P\), the number \(C_d(I)\) of pairs in \(I^2\) with \(xy=N\bmod Vd\) satisfies, uniformly,
\[
 C_d(I)=\mu_I\prod_{\ell\mid d}t_\ell+
             O\bigl(d\sqrt V\log^2(2Vd)\bigr),\qquad
                   t_\ell=\frac{\ell-1}{\ell^2}.                    \tag{2}
\]
The empty product covers \(d=1\). To see this, complete each interval on the \(Vd\)-grid by its normalized additive Fourier coefficients. Their zero-frequency coefficients yield \(\varphi(Vd)|I|^2/(Vd)^2\). CRT bounds the complete sums at frequencies \(j,k\) by \(O(d\sqrt{V\gcd(j,k,V)})\), using the elementary dyadic stationary-phase bound and the trivial bound \(d\) for the unit sum at \(d\). The sum of absolute interval coefficients at nonzero multiples of \(g\mid V\) is \(O(\log(2Vd)/g)\) by the geometric-series formula. Majorize the square root of the gcd by the sum of \(\sqrt g\) over common divisors of \(j,k,V\). The two nonzero frequencies then cost \(O(d\sqrt V\log^2(2Vd)\sum_{g\mid V}g^{-3/2})\), and each axis costs \(O(d\sqrt V\log(2Vd)\sum_{g\mid V}g^{-1/2})\). Both divisor sums are bounded uniformly since \(V\) is dyadic. [Dyadic complete-sum calculation](matching-two-computable-modular-hyperbola-readings.md)

In the inner box every pair has \(xy<N\) for large \(N\) and has weight one. Since the outer \(y\)-interval has span less than \(V\), each \(x\) has at most one partner there. Consequently the unweighted sum of \(|A|^2\) over the inner box with \(xy=N\bmod V\) is a lower bound for (1). The corresponding outer-box sum is an upper bound. Formula (2) gives the overlaps of any two monomials \(\mathbf1_{d\mid h_x}\), \(\mathbf1_{e\mid h_x}\) by taking their least common multiple.

## The prime average and the best affine mask

For \(B=s^{-1}\sum_\ell b_\ell\), the diagonal terms of its squared box sum use \(d=\ell\), and the distinct-prime terms use \(d=\ell m\). Throughout this range (2) gives \(C_d(I)\asymp X/d\) for these choices. Hence the squared sum on either box is comparable to
\[
 \frac{X}{s^2}\left(\frac{s}{L}+\frac{s(s-1)}{L^2}\right)
             \asymp \frac{X}{sL}.
\]
The two boxes and (1) prove the asserted RMS order for the literal prime average.

For the general affine mask \(A=\alpha_0+\sum_\ell\alpha_\ell b_\ell\), define
\[
 \mathcal K_1=1+\sum_\ell\frac{1-t_\ell}{t_\ell}
              =1+\sum_\ell\left(\ell+\frac1{\ell-1}\right)\asymp sL.
\]
Under independent Bernoulli variables with means \(t_\ell\), its squared norm is
\[
          \left|\alpha_0+\sum_\ell t_\ell\alpha_\ell\right|^2+
                       \sum_\ell t_\ell(1-t_\ell)|\alpha_\ell|^2.
\]
Cauchy–Schwarz bounds \(|A(\mathbf1)|^2\) by \(\mathcal K_1\) times this norm. The uniform comparison with the actual boxes, including arbitrarily large or canceling complex coefficients, is proved below. It follows that the minimum RMS error with \(A(\mathbf1)=1\) is \(\asymp\sqrt{X/\mathcal K_1}\). Without the unit constraint, the coefficient of \(G_A\) at \(p\) is \(A(\mathbf1)\). Scaling \(G_A\) by any single scalar to make it bounded by one gives a coefficient of magnitude \(O(\sqrt{\mathcal K_1/X})\) at either factor, since the supremum norm dominates the uniform-label two-norm. The matching lower and upper orders above concern RMS approximation to \(T\).

## Squarefree products and the uniform Gram estimate

Let \(\mathcal D\) be any nonempty divisor-closed family of squarefree products of the bank primes with every \(d\le Y\le\exp(C'Q_N)\) for fixed \(C'\). Allow any label-independent linear combination of \(\mathbf1_{d\mid h}\) for \(d\in\mathcal D\). On the independent product law use the orthonormal basis
\[
 Z_d=\prod_{\ell\mid d}\frac{b_\ell-t_\ell}{\sqrt{t_\ell(1-t_\ell)}} ,
 \qquad Z_1=1.
\]
Expansion in the raw monomials is triangular with nonzero diagonal, and uses only divisors of \(d\). The sum of the absolute expansion coefficients is at most \(\prod_{\ell\mid d}2\sqrt\ell\le d\), by \(t_\ell=(\ell-1)/\ell^2\) and \(\ell\ge5\).

For raw monomials each actual box Gram entry differs from \(\mu_I\) times its product-law value by at most \(O(Y^2\sqrt X\log^2(2VY^2))\) by (2), since \(\operatorname{lcm}(d,e)\le Y^2\). In the \(Z_d\) basis, changing both coordinates multiplies the entrywise error bound by at most \(Y^2\). The operator norm is at most \(|\mathcal D|\le Y\) times the resulting entrywise bound. Thus the box Gram differs from \(\mu_I\) times the identity by \(O(Y^5\sqrt X\log^2(2VY^2))=o(X)\) in operator norm. This verifies the comparison on both boxes simultaneously for all coefficient vectors. The product law here supplies a comparison matrix derived from counts on the fixed input.

Write \(\mathcal K_{\mathcal D}=\sum_{d\in\mathcal D} Z_d(\mathbf1)^2\). Its summand is \(\prod_{\ell\mid d}(\ell+1/(\ell-1))\asymp d\) uniformly, as \(\sum_{\ell\ge5}1/(\ell(\ell-1))\) converges. Thus \(\mathcal K_{\mathcal D}\asymp\sum_{d\in\mathcal D}d\ll Y^2\). Cauchy–Schwarz bounds the squared evaluation at \(\mathbf1\) by \(\mathcal K_{\mathcal D}\) times the squared product-law norm. Equality with evaluation one is attained by \(A=\sum_d Z_d(\mathbf1)Z_d/\mathcal K_{\mathcal D}\). Applying the inner and outer box bounds proves that the minimum of (1) at unit evaluation is \(\asymp X/\mathcal K_{\mathcal D}\). The affine case uses \(\mathcal D=\{1\}\cup\mathcal P\). The result concerns coefficients fixed across the requested labels on a given input. A nonlinear reading or coefficients selected using the requested label would require a separate analysis.
