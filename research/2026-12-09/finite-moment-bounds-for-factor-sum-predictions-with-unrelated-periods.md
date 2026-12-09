# Factor-sum predictions with unrelated carrier periods

Let \(X=\sqrt U\). Draw independent uniform primes \(p,r\) from two intervals with positive endpoints and lengths comparable to \(X\), whose products lie in \([U,2U]\), and condition on distinct primes. Fix \(H=X^{1+o(1)}\). On each unit residue \(R\bmod H\), write \(n=R+Hk\), \(0\le R<H\). Consider a direct prediction \(Xf_R(n,k)\) of \(p+r\), where
\[
 f_R(n,k)=\Re\sum_\alpha A_{R,\alpha}(n)e(\alpha k),\qquad
 e(t)=\exp(2\pi i t).
\]
Choose the frequencies and coefficients separately for every \(R\), before the draw. There are at most \(S=X^{o(1)}\) rational frequencies of denominator at most \(Y=X^{o(1)}\) per entry. Each amplitude is a complex polynomial of degree at most \(D=X^{o(1)}\). On the entire real product interval suppose, uniformly in \(R\),
\[
 \sup_{U\le n\le2U}\sum_\alpha |A_{R,\alpha}(n)|
       +1+\max_{(x,y)}(x+y)/X\le C ,
\]
where the maximum is over the physical rectangle. This condition applies after equal frequencies have been collected. A hit means the prediction differs from the true sum by at most the stated tolerance. Nonunit products may succeed automatically.

Choose an odd integer \(h\to\infty\) with \(h\log(2+SYC)=o(\log X)\). For any tolerance \(E\ge0\) with \(hE/(CX)=o(1)\), the hit probability is
\[
              O(\sqrt{C/h})+O(X^{-1/3}).                                  \tag{1}
\]
If \(|x-y|\gg X\) throughout the rectangle, the first term is \(O(C/h)\). Thus bounded \(C\) and \(1+E=X^{o(1)}\) give probability \(o(1)\) with unrestricted joint period. Preparing the table and evaluating the supplied predictor have separate costs.

## One monomial sees few periods

A product of at most \(2h\) carriers or conjugate carriers in a single entry has a common denominator \(b\le Y^{2h}=X^{o(1)}\). Resolve \(k\bmod b\). Each resulting class is \(xy\equiv c\bmod J\), \(J=Hb\), \(c=R+Hv\), with \((c,J)\le b\) since \((c,H)=1\).

Allow also \(l_1\mid x,l_2\mid y\), with \(l_i\le X^{2/1000}\). On every physical subrectangle the count equals its continuous area times the exact periodic density, with additive error \(X^{1/2+o(1)}\). The density is the probability of these three conditions on independent uniform residues modulo any common multiple of \(l_1,l_2,J\).

Indeed write \(x=l_1u,y=l_2v'\), \(g=(l_1l_2,J)\). Both count and density vanish unless \(g\mid c\). Dividing by \(g\) and multiplying by the inverse of \(l_1l_2/g\) modulo \(J'=J/g\) gives \(uv'\equiv c'\bmod J'\), with \((c',J')\le b\). Split by \(d=(u,J')\mid c'\). Writing \(u=da\) gives a unit \(a\) and \(v'\equiv(c'/d)a^{-1}\bmod Q\) for \(Q=J'/d=X^{1+o(1)}\). Each operand interval splits into \(X^{o(1)}\) pieces of length at most \(Q\). Rectangle completion gives error \(Q^{1/2+o(1)}\sqrt{(c'/d,Q)}\) per piece because the gcd factor of the complete Kloosterman sum at frequencies \(s,t\) is at most \((c'/d,Q)^{1/2}(s,t,Q)^{1/2}\), and the interval Fourier coefficient estimate includes the punctured axes. The zero mode gives the periodic density. Replacing integer lengths by continuous lengths costs \(X^{o(1)}\) since the graph density in the reduced variables is at most \(1/Q\). Summation and undoing the dilations gives the claim. [Rectangle estimate and gcd bound](factor-sum-predictions-from-a-full-table-of-product-residues.md#counting-a-single-residue-on-small-rectangles)

The same comparison weighted by a physical polynomial \(P(x,y)\) costs \(X^{1/2+o(1)}\) if its degree and supremum on the rectangle are \(X^{o(1)}\). Rescale the rectangle to \([0,1]^2\). Two applications of partial summation bound the weighted error by the uniform rectangle discrepancy times the sum of a corner value in absolute value, integrals of the two absolute edge derivatives, and the integral of the absolute mixed derivative. Applying the univariate Markov inequality in each coordinate bounds that sum by \(O((1+\deg P)^4\|P\|_\infty)\). Apply this argument to both real and imaginary parts.

## The prime sieve

Take \(z=\lfloor X^{1/1000}\rfloor\) and \(\nu(x)=(\sum_{d\mid x,\,d\le z}\lambda_d)^2\) with \(\lambda_1=1\). This nonnegative weight equals one on primes in the operand intervals. An explicit choice is
\[
 G=\sum_{f\le z}\frac{\mu(f)^2}{\varphi(f)},\quad
 h_f=\frac{\mu(f)}{G\varphi(f)},\quad
 \lambda_d=d\sum_{d\mid f,\,f\le z}\mu(f/d)h_f.
\]
Möbius inversion gives \(\sum_{d:\,f\mid d,\,d\le z}\lambda_d/d=h_f\) and \(\lambda_1=1\). The identity \(1/[d,e]=(de)^{-1}\sum_{f\mid d,e}\varphi(f)\) shows that the uniform-residue mean of \(\nu\) on a complete period is \(\sum_f\varphi(f)h_f^2=1/G\). Positive density of squarefree integers and \(\varphi(f)\le f\) give \(G\gg\log z\). The crude bound \(\sum_{d\le z}|\lambda_d|\le z^3\) suffices. Expanding \(\nu(x)\nu(y)\) produces divisibility terms \(l_i\le z^2\) and total absolute coefficient sum at most \(z^{12}\).

## The moment comparison

For odd \(h\), define \(K_h(t)=(T_h(t)/(ht))^2\) by polynomial continuation at zero, where \(T_h\) is the Chebyshev polynomial. Up to sign \(T_h(t)=\sin(h\arcsin t)\). Hence on \([-1,1]\), \(0\le K_h(t)\le\min(1,(h|t|)^{-2})\), and \(K_h(t)\gg1\) when \(|t|\le1/(2h)\). Its coefficient absolute sum is \(\exp(O(h))\) by the Chebyshev recurrence. Evaluate it at \(t=(f_R(n,k)-(x+y)/X)/C\) and multiply by \(\nu(x)\nu(y)\). Each successful unit prime pair contributes at least a positive absolute constant.

Expand the polynomial test on each \(R\). It has at most \((2S+O(1))^{O(h)}=X^{o(1)}\) carrier terms, including the conjugates from taking real parts. The numerical coefficients and the physical polynomial suprema contribute \(X^{o(1)}\) by the bounds on \(C,h\). Their degrees after substituting \(n=xy\) are \(O(h(D+1))\). Applying the weighted rectangle estimate to each term replaces the total sum by its continuous main term with additive error at most \(H X^{o(1)} z^{12} X^{1/2+o(1)}\), including all per-monomial residue refinements. After dividing by the prime population \(\asymp X^2/\log^2 X\), this is \(O(X^{-1/3})\).

To recombine the main terms, take a conceptual independent uniform residue pair \((a,b')\) modulo a common multiple of every \(H\) times a carrier denominator and every sieve divisor. Its marginal on the modulus for a single expanded term gives exactly that term's density. The size of the conceptual space enters no estimate. At each auxiliary pair with unit \(R=[ab']_H\), all phases freeze at their quotient residues \((ab'-R)/H\). The resulting real prediction is a function of the continuous \(n=xy\) alone. The sieve factors \(\nu(a),\nu(b')\) are fixed.

For any such real function, the physical area on which its distance from \((x+y)/X\) is at most \(\epsilon\) is \(O(X^2\sqrt\epsilon)\). For fixed \(n\), the function \(x+n/x\) has second derivative \(\gg1/X\), so each monotone side retains length \(O(X\sqrt\epsilon)\). The Jacobian \(dx\,dy=dn\,dx/x\) gives the area bound. In a separated rectangle its absolute first derivative is \(\gg1\), giving \(O(X^2\epsilon)\). Apply this first at distance \(C/h\), then on dyadic shells outside it, where the bound on \(K_h\) decays quadratically in the shell scale. The physical integral is therefore \(O(X^2\sqrt{C/h})\), or \(O(X^2 C/h)\) in a separated rectangle. Positivity allows extending the average sieve weight over unit auxiliary products to all products. Its mean is \(1/G^2\), by independence. This absorbs the prime normalization. Only \(O(1)\) primes in the operand intervals divide \(H\), adding \(O(X)\) exceptional pairs. This proves (1).

## Applicability to physical half-rows

In a signed physical half-row \(e(-nu/H^2)F_{R,u}(n)\) with the supplied small rational slope, the carrier decomposition supplies one rational frequency in \(k\) of subpower denominator and one smooth phase in \(n\). Under the stated physical budgets, the smooth factors extend holomorphically to a fixed relative complex neighborhood of the whole band with subpower log supremum. A fixed Bernstein ellipse inside this neighborhood gives polynomial approximants of subpower degree at precision \(2^{-b_0}\) for \(b_0=X^{o(1)}\), by the geometric Laurent-series tail after the map \(z\mapsto(z+z^{-1})/2\) from a circle of fixed radius greater than one. With precision sufficient for all terms and their weights, add the resulting uniform error to \(E/X\) in the normalized prediction. [Physical amplitude and phase bounds](physical-divisor-subtraction-and-squared-cusp-readings.md#what-remains-after-freezing-the-product-residue)

The real amplitude bound is an additional hypothesis on the quantity after division by \(X\), including any subtraction of \(n+1\) in a divisor-sum prediction. A subpower Taylor degree alone gives no such amplitude bound. Choices based on further input information or arithmetic decoding of the scalar require separate estimates.
