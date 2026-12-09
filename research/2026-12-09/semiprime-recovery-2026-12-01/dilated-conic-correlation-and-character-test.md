# Comparing translated and dilated character measurements

Let \(N=pq\) with distinct odd primes. Write \(J(x)=(x/N)\), \(K(x)=1+J(x)\), and \(R(x)=\#\{t:t^2=x\bmod N\}\). Extend each prime quadratic character by zero. Then \(F=R-K=\chi_p+\chi_q\) everywhere. All expectations over residues below are uniform. A weight \(w\) is real, publicly evaluable, and \(|w|\le1\). The [translation sampler](paired-conic-measurements-and-factor-frequencies.md) estimates \(\mathbb E_x F(x)F(x+d)w(x)\) for a requested unit displacement \(d\).

## Measuring a dilation from a public conic point

For units \(a,h\), suppose we have a pair \(u_0,v_0\) with \(v_0^2-au_0^2=h\). In the application \(h=1\) and the public pair is always \((0,1)\). We can estimate
\[
 A_w(a,h)=\mathbb E_x F(x)F(ax+h)w(x)
\]
with a bounded second moment per sample. Draw two independent residues \(U,V\) and put \(D=V^2-aU^2\). If \(D\) is a nonunit, use zero for the \(RR\) term. On a unit denominator form
\[
 u=2UV/D,\quad v=(V^2+aU^2)/D,\qquad
 u_h=v_0u+u_0v,\quad v_h=v_0v+au_0u .
\]
These satisfy \(v^2-au^2=1\) and \(v_h^2-au_h^2=h\). At either input prime the projective parameters \([U:V]\) with \(D\ne0\) correspond bijectively to the first conic. If \(v\ne-1\) the inverse is \([u:v+1]\). The remaining point has \([U:V]=[1:0]\). Multiplication by \(v_0+u_0\sqrt a\) is invertible in the quadratic algebra since its norm \(h\) is a unit. Each norm-\(h\) point has \((p-1)(q-1)=\varphi(N)\) raw parameter pairs over the composite ring, by CRT. This counts points with either combination of the two local points at infinity in the parameter line.

The expected value of the accepted \(w(u_h^2)\), counting each rejection as zero, is consequently \(\varphi(N)/N\) times \(\mathbb E_x R(x)R(ax+h)w(x)\). For normalization, independently draw residues until the first unit and let \(G\) count those draws. Multiply the accepted output by \(G\). If \(s=\varphi(N)/N\) then \(\mathbb EG=1/s\), \(\mathbb E G^2=(2-s)/s^2\), and \(s\ge 8/15\). This pays for the normalization without knowing \(\varphi(N)\).

Using uniform \(t,x\), add the remaining terms
\[
 -K(at^2+h)w(t^2)
 -K(a^{-1}(t^2-h))w(a^{-1}(t^2-h))
 +K(x)K(ax+h)w(x).
\]
Each change of variable follows by summing over square preimages. Their sum with the corrected \(RR\) term is unbiased and has bounded second moment. Median-of-means gives additive error \(\epsilon\) and failure probability \(\delta\) using \(O(\epsilon^{-2}\log(2/\delta))\) samples, with expected work per sample polynomial in \(\log N\) plus a constant number of weight evaluations. An implementation may return a verified proper gcd immediately. The error event on the branch where no factor was found is contained in the unconditional coupled estimation error event.

## A weight can be tested without knowing the hidden sign

For a unit \(a\) with \(J(a)=1\), the common local sign \(\tau=\chi_p(a)=\chi_q(a)\) equals \(+1\) exactly when \(a\) is a square modulo \(N\). With \(d=a^{-1}\), the pointwise identity \(F(az)=\tau F(z)\) gives
\[
 A_w(a,1)=\tau B_w(d),\qquad B_w(d)=\mathbb E_x F(x)F(x+d)w(x).
\]
Both quantities have public estimators. A weight with \(|B_w(d)|\ge\eta\) lets us determine \(\tau\) by comparing the signs of the two estimates at accuracy \(\eta/4\). Candidate weights chosen from earlier samples can be validated on fresh draws, paying for the number of tests and their failure probabilities. An efficient source of weights with inverse-quarter-size signal would therefore support a quadratic-residuosity decision at that scale on the inputs where it succeeds. Producing a divisor requires a further argument.

For \(w=1\) and a unit \(d\), \(B_1(d)=-1/p-1/q\). At the formal endpoint \(h=0\), the unweighted dilation would give \(\tau(2-1/p-1/q)\). The conic has degenerated there and the preceding norm-\(h\) bijection requires invertibility.

## A check on polynomial Jacobi masks

Consider \(w(x)=J(g(x))\) for an explicit polynomial of degree at most \(D_0\) over \(\mathbb Z/N\). Find its coefficient of lowest index that is nonzero modulo \(N\). If there is none, the weight vanishes. If this coefficient has a proper common divisor with \(N\), return the divisor. Otherwise the multiplicity of the root at zero of \(g\) is identical over both prime fields, taking multiplicity zero for a nonroot.

Expand \(B_w(d)\) into its four terms, choosing the input character at \(x\) and the input character at \(x+d\). Each term factors by CRT into two normalized prime character sums. The two local polynomials consist of \(g\) multiplied by the assigned factors \(x\) and \(x+d\). Exactly one side receives \(x\). Since \(d\) is a unit, the two multiplicities at zero have opposite parity. One local polynomial therefore has odd multiplicity at zero and cannot be a constant times a square. Its degree is at most \(D_0+2\). The complete quadratic character sum bound gives absolute normalized mean at most \((D_0+1)/\sqrt{\ell}\) at that prime, and the other local mean has absolute value at most one. Thus every such mask either gives a divisor in the coefficient check or satisfies
\[
 |B_w(d)|\le \min\{4,\;4(D_0+1)/\sqrt{\min(p,q)}\}.
\]
The estimate is pointwise in each fixed polynomial, so it also applies to a polynomial selected from earlier data when the measurement is performed on fresh uniform inputs. On balanced semiprimes, even expanded degree \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) gives an upper bound \(N^{-1/4+o(1)}\), below the signal needed by this sign test at quarter cost. Other publicly evaluable weights and spectral decoders remain open. [Weil's character sum estimate, Theorem 4.3](https://people.cs.uchicago.edu/~laci/HANDOUTS/weil.pdf)

## Repeating a short imaging mask on the residue line

Take any row \(b_0,\ldots,b_{m-1}\) with \(|b_j|\le1\), and put \(w(x)=b_{x\bmod m}\) on the representatives \(0\le x<N\). This includes every row of any cropped or exact Hadamard matrix of order \(m\). For each unit displacement \(d\) there is a uniform bound
\[
 \left|\mathbb E_x F(x)F(x+d)w(x)\right|
 \ll \frac{\sqrt m\log(2N)}{\sqrt{\min(p,q)}} .
\]
It concerns this particular encoding of the inputs and this population correlation.

To see this, expand \(F(x)F(x+d)\). A same-prime term is the periodic lift of \(f_\ell(x)=\chi_\ell(x(x+d))\). Its local normalized Fourier coefficient at zero is \(-1/\ell\). For nonzero \(k\bmod\ell\) its unnormalized Fourier sum, up to a unit complex phase, equals
\[
 \sum_{t\in\mathbb F_\ell^\times}
   \exp\!\left(-\frac{2\pi i}{\ell}\frac{k}{4}(t+d^2/t)\right),
\]
where fractions inside the additive character are in \(\mathbb F_\ell\). Indeed counting \(z^2=x(x+d)\) gives the bijection \(t=2x+d-2z,\ d^2/t=2x+d+2z\). The constant contribution to this Fourier coefficient vanishes. Weil's Kloosterman estimate bounds the sum by \(2\sqrt\ell\). Lifting periodically to \(N\) leaves the normalized coefficient unchanged on the supporting frequencies and gives zero elsewhere. Either mixed-prime term factors into two prime Gauss transforms by CRT and has magnitude at most \(1/\sqrt N\). The normalized Fourier coefficients of \(F(x)F(x+d)\) are therefore uniformly \(O(1/\sqrt{\min(p,q)})\). [Weil's bound for Kloosterman sums, Theorem 1](https://users.renyi.hu/~gharcos/weil.pdf)

The normalized Fourier coefficients of \(b\) on its own period have absolute sum at most \(\sqrt m\), by Parseval and Cauchy–Schwarz. Each exponential in its expansion restricts to \(0\le x<N\) with normalized Fourier coefficient at \(k\) bounded by \(\min(1,1/(2N\|\theta-k/N\|))\), where \(\theta\) is the exponential's frequency in turns and \(\|\cdot\|\) is distance to the nearest integer. Summing by distance from the nearest grid point gives \(O(\log(2N))\) uniformly in \(\theta\), including exact grid frequencies. Pairing the two transforms proves the displayed bound.

The period of the mask gives a sharper bound when \(m<\min(p,q)\). Write \(\bar w=N^{-1}\sum_{x=0}^{N-1}w(x)\). Then
\[
 B_w(d)=-\left(\frac1p+\frac1q\right)\bar w
           +O\!\left(\sqrt{m/N}\log(2N)\right).
\]
Indeed, for each of the \(m\) residue classes \(r\) of the mask, write \(x=mi+r\). Since \(m\) is a unit at both primes, \(f_\ell(mi+r)+1/\ell\) has period \(\ell\), zero mean, and normalized Fourier coefficients of magnitude at most \(2/\sqrt\ell\). Complete periods sum to zero. On the remaining interval, the geometric-series estimate above applied to the interval indicator on \(\mathbb F_\ell\) bounds the unnormalized sum by \(O(\sqrt\ell\log(2\ell))\). Summing over mask classes and dividing by \(N\) costs \(O(m(\sqrt p+\sqrt q)\log(2N)/N)\), which is \(O(\sqrt{m/N}\log(2N))\) in this range. The mixed-prime terms already have this last bound by their Gauss coefficients and the mask Fourier norm. This proves the stronger estimate, including its mean.

On \(p,q=N^{1/2+o(1)}\), repeating even a quarter-budget-length row in this way gives absolute signal at most \(N^{-1/2+o(1)}\). A relabelling of the residues that depends on their arithmetic can change the Fourier coefficients of the weight. The proof makes no assertion about such a relabelling, a joint decoder, or the optical measurements themselves.
