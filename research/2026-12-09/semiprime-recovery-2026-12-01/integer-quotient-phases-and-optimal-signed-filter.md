# Integer quotient phases and the best signed filter on a consecutive band

For an integer \(h>0\), the sequence \(a\mapsto e(aN/h)\) has order \(h/\gcd(h,N)\), where \(e(u)=\exp(2\pi i u)\). Consequently its average over integer powers retains exactly the divisors of \(N\). A labeled sum of these phases can be evaluated without enumerating \(h\). On balanced inputs one prescribed power \(a\) takes \(O(1+|a|)\) times polynomial bit work. Within a consecutive band of \(2A+1\) powers at quarter cost, we can also determine the best mean squared error of any fixed signed filter across the labels.

## Evaluating an integer power

Let \(N\ge3\), \(1\le H\le2N\) rational, \(J=N/H\), \(z\) rational, and \(b\ge1\) the requested number of absolute precision bits. Put
\[
 W(x)=(x^{-1/2}+x^{1/2})\exp[-\pi(x+x^{-1})]\quad(x>0),\qquad
 R_a(z)=\sum_{h\ge1}W(h/H)e(hz+aN/h).
\]
The bit cost for a signed integer \(a\) is
\[
  \left(1+\frac{|a|J}{H}\right)\operatorname{poly}
    \big(b,\log(2N(1+|a|)),\operatorname{bits}(H),\operatorname{bits}(z)\big).
 \tag{1}
\]
In the displacement representation \(hj+kt=N\), this mark is \(e(ak\,t/h)\). One can choose a row of unit total weight over the allowed \(j\): for any \(h\) coprime to \(k\), the single residue \(j\equiv N/h\bmod k\) has exactly one representative in \(0\le j<k\). The quotient mark itself is defined for every positive \(h\), so the evaluation below uses all rows. If \(k\) is dyadic and only odd rows are wanted, replace \(R_a(z)\) by \((R_a(z)-R_a(z+1/2))/2\). [Displacement lines](labeled-displacement-lines-across-factor-ratios.md)

For separate square roots use their principal branches. Write \(\alpha_\ell=\pi(1+2i H(\ell-z))\) and \(\beta=\pi(1-2iaJ)\). Poisson summation gives the elementary formula
\[
 R_a(z)=H\sum_{\ell\in\mathbb Z}
 \frac{\sqrt{\pi}}{\sqrt{\alpha_\ell}}
 \left(1+\frac1{2\alpha_\ell}+\frac{\sqrt\beta}{\sqrt{\alpha_\ell}}\right)
 \exp[-2\sqrt{\alpha_\ell}\sqrt\beta].
 \tag{2}
\]
To see it, the transform integral for \(x^{-1/2}\) on the positive real line is \(\sqrt{\pi/\alpha}\exp(-2\sqrt\alpha\sqrt\beta)\) with the weight \(\exp(-\alpha x-\beta/x)\). This follows from the half-order modified Bessel integral for positive parameters and by analytic continuation in each right half-plane. Applying \(-\partial_\alpha\) gives the transform for \(x^{1/2}\). The original function extended by zero to negative arguments is smooth with rapidly decaying derivatives, including at zero. [Integral representation](https://dlmf.nist.gov/10.32.E10) · [Half-order formula](https://dlmf.nist.gov/10.39.E2)

For real \(u,v\),
\[
 \Re\big(\sqrt{1+iu}\sqrt{1+iv}\big)
 \ge c\sqrt{\frac{1+|u|}{1+|v|}} .
\]
Indeed, the angular distance of \((\arg(1+iu)+\arg(1+iv))/2\) from either endpoint \(\pm\pi/2\) is at least \((\pi/2-|\arg(1+iv)|)/2\gg(1+|v|)^{-1}\). Multiplying the cosine bound by the two square-root moduli yields the inequality. In (2) the prefactor per mode is \(O(H(1+\sqrt{1+|a|J}))\). With \(L=b+\lceil\log_2(2N(1+|a|))\rceil+10\), retain
\[
 |\ell-z|\le C(1+|a|J)L^2/H .
\]
The omitted exponential tail is bounded by comparison with the integral of \(\exp(-c\sqrt{H u/(1+|a|J)})\) plus the first omitted term on either side. A sufficiently large absolute \(C\) gives total error below \(2^{-b-2}\), also when the retained interval contains no integer. Reduce \(z\) modulo one. The square roots, elementary exponentials and arguments on the retained range have polynomial bit length or can be evaluated to the required absolute precision with polynomially many guard bits: the root arguments have real part \(\pi\), the exponential has nonpositive real part in its exponent, and the phase magnitude has logarithm \(O(L)\). The number of terms is \(O(1+(1+|a|J)L^2/H)\), proving (1).

## What the factor rows contribute

Taking the Cesàro mean in \(a\) in \(R_a(z)\) gives exactly \(\sum_{d\mid N} W(d/H)e(dz)\), by the geometric sum and the summable majorant \(\sum_h W(h/H)\). For \(N=pq\) with distinct odd primes, the rows \(1,N\) are explicit. At \(H=\sqrt N\) the two remaining weights coincide since \(W(x)=W(1/x)\). Their common value exceeds an absolute positive constant when \(p<q<2p\). Formula (2) also applies at \(H=\sqrt N\) by polynomial-bit square-root approximation to the same precision. Alternatively \(H=\lceil\sqrt N\rceil\) keeps both weights bounded below separately. At other ratios the public dyadic sweep through \(H\asymp q\) gives the larger prime a constant weight. The mean is a statement about integer powers. Integrating over a single real unit interval would give a different filter for nonintegral \(N/h\).

## Sharp finite-band error on balanced semiprimes

Put \(H=\lceil\sqrt N\rceil\) and let \(A\ge1\) be an integer with \(A=o(H^{1/3})\). Let \(c_a\) be arbitrary complex numbers for \(|a|\le A\), with \(\sum c_a=1\), using the same coefficients at every \(z\). Set \(P(u)=\sum_{|a|\le A}c_a e(au)\). The mean squared residual, after accounting for all exact divisor rows, is
\[
 E(P)=\int_0^1\left|\sum_{h\nmid N,\;h\ge1}
              W(h/H)e(hz)P(N/h)\right|^2dz
     =\sum_{h\nmid N,\;h\ge1} W(h/H)^2 |P(N/h)|^2 .
 \tag{3}
\]
Here \(h\nmid N\) denotes the nondivisors. Uniformly over odd semiprimes with distinct factors, the optimum satisfies
\[
 \min_{\sum c_a=1} E(P)=
 (1+o(1))\,\frac{H}{2A+1}\int_0^\infty W(x)^2\,dx .
 \tag{4}
\]
In particular this covers every \(A=L_N[1/4,O(1)]\). Formula (4) prices the best fixed signed combination across this consecutive bank in label-averaged squared error; it allows coefficients depending on \(N\) of arbitrarily large magnitude.

For the proof, the diagonal entry of the full Gram matrix, including divisor rows, is \(g_0=\sum_h W(h/H)^2=H\int W^2+O(1)\), by bounded variation. For a nonzero difference \(r=a-a'\), the entry is \(g_r=\sum_h W(h/H)^2 e(rN/h)\). On a dyadic block \(Y\le h<2Y\) the absolute second derivative of \(rN/h\) is comparable to \(|r|N/Y^3\). The second derivative estimate on every partial block gives
\[
  \ll \sqrt{|r|N/Y}+Y^{3/2}/\sqrt{|r|N}+1 .
\]
For example, partition \(h\ge1\) with \(Y=1,2,4,\ldots\). By partial summation the weighted block costs this bound times \(\sup W(h/H)^2\) plus its variation, meaning the full unweighted bound multiplies their sum. That sum is at most \(C(1+Y/H+H/Y)^{C}\exp[-c(Y/H+H/Y)]\), by differentiating the displayed weight. Summing the blocks gives \(g_r=O(\sqrt{|r|J}+H/\sqrt{|r|J}+1)\), with an absolute constant. [Graham and Kolesnik, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

The off-diagonal absolute row sums are therefore \(O(\sqrt{J}A^{3/2}+H\sqrt{A/J}+A)=o(H)\) in the stated range, since \(J\asymp H\). The full quadratic form lies between \((g_0-o(H))\sum|c_a|^2\) and \((g_0+o(H))\sum|c_a|^2\). The smallest possible squared coefficient norm is \(1/(2A+1)\), attained by equal coefficients. Removing the four divisor rows subtracts exactly \(\sum_{d\mid N}W(d/H)^2=O(1)\), since \(P(0)=1\). This proves (4). More generally the same proof works on an elongated scale when \(\sqrt{J}A^{3/2}+H\sqrt{A/J}+A=o(H)\).

At a single label the signed nuisance terms can cancel. Formula (4) leaves label-dependent coefficients, nonlinear use of the readings, and other numerator sets open. A classical quarter-cost extraction of the divisor mean has yet to be obtained.
