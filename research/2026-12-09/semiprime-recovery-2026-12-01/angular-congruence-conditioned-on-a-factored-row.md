# Conditioning an angular Fourier label on a congruence in a supplied row

Let \(N\ge3\), let \(h,M\ge1\) be integers, and supply the prime factorization of \(h\). Fix a residue \(a\bmod M\). For the spatial row \(h\) of the primitive angular reading we can compute
\[
 P_h=\Pr\{k\equiv a\bmod M\mid h\}
\]
to absolute error \(2^{-b}\), decide exactly whether it vanishes, and, if it is positive, sample exactly one signed integer \(k\) from the conditional law. The probability computation takes deterministic bit work polynomial in \(\tau(h),b\) and the input bit lengths. The exact sampler takes expected bit work polynomial in \(\tau(h)\) and the input bit lengths. The bounds allow \(M\) and \(h\) to share arbitrary prime powers. Only \(h\) needs to be factored. Generating the original factored spatial row and then performing this calculation has expected cost polynomial in the precision and the input bit lengths, including the bit length of the height.

Write \(\operatorname{sinc}(z)=\sin(\pi z)/(\pi z)\), with value one at zero. The starting point is the exact conditional probability
\[
 p_h(k)=\frac{c_h(N-k)^2}{h\varphi(h)}\operatorname{sinc}^2(k/h),
 \qquad k\in\mathbb Z ,
 \tag{1}
\]
where \(c_h\) is Ramanujan's sum. This follows by dividing the two-label power by the angular Parseval mass of the row. The original sampler also gives a centered sinc lift when the spacing in \(k/h\) equals one. [Exact joint sampling and the row marginal](joint-angular-and-spatial-fourier-power-sampling.md)

## Reduction to arithmetic progressions

For a prime power \(p^e\parallel h\) its local squared Ramanujan sum is
\[
 c_{p^e}(x)^2
 =p^{2e-2}\left(\mathbf1_{p^{e-1}\mid x}
                 +p(p-2)\mathbf1_{p^e\mid x}\right).
 \tag{2}
\]
This gives values \(0,p^{2e-2},\varphi(p^e)^2\) in the three divisibility cases. Multiply (2) over the prime powers of \(h\) and expand to obtain
\[
 c_h(x)^2=\sum_i C_i\mathbf1_{q_i\mid x},
 \qquad q_i\mid h,\quad 1\le C_i\le h^2.
 \tag{3}
\]
Zero terms are discarded, including the second choice at the prime two. There are at most \(2^{\omega(h)}\le\tau(h)\) terms. For \(h=1\) there is one term with \(q_i=C_i=1\).

In the term with \(q=q_i\), solve \(k\equiv a\bmod M\) and \(k\equiv N\bmod q\). The term is empty unless \(\gcd(M,q)\mid N-a\). Otherwise the extended Euclidean algorithm gives a centered solution \(k_0\bmod L\), where \(L=\operatorname{lcm}(M,q)\), with \(|k_0|\le L/2\). Use either fixed tie convention. The solutions are \(k=k_0+Lt\), \(t\in\mathbb Z\). Put
\[
 \lambda=L/h>0,\qquad \beta=k_0/L,\qquad
 S(\lambda,\beta)=\sum_{t\in\mathbb Z}
                       \operatorname{sinc}^2\big(\lambda(t+\beta)\big).
 \tag{4}
\]
Thus \(h\varphi(h)P_h=\sum_i C_i S_i\), using (4) for every compatible term. The progressions may overlap. Their weights add exactly as in (3).

## A finite formula and precision for the progression mass

Write \(m=\lfloor\lambda\rfloor\), \(f=\lambda-m\), \(e(x)=\exp(2\pi i x)\), and \(D_j(\beta)=\sum_{\nu=0}^{j-1} e(\nu\beta)\), with \(D_0=0\). Then
\[
 S(\lambda,\beta)=
 \frac{(1-f)|D_m(\beta)|^2+f|D_{m+1}(\beta)|^2}{\lambda^2}.
 \tag{5}
\]
Indeed the periodization in (4) is a continuous function of \(\beta\) by uniform convergence of its tails on \([-1/2,1/2]\). Its Fourier coefficient at integer \(n\) is \(\lambda^{-1}(1-|n|/\lambda)_+\). This is the Fourier transform of the squared sinc, obtained by convolving the indicators of \([-1/2,1/2]\) and scaling the argument. The coefficient of \(e(n\beta)\) in \(|D_j(\beta)|^2\) equals \((j-|n|)_+\). Combining the two adjacent integers in (5) gives precisely the coefficients of the periodization, including when \(\lambda\) is integral.

There is no loop of length \(m\) in evaluating (5). When \(\beta=0\), \(|D_j|^2=j^2\). Otherwise it is \(\sin^2(\pi j\beta)/\sin^2(\pi\beta)\). Reduce the rational arguments modulo their periods before evaluation. With \(\beta\ne0\) the denominator's sine has magnitude at least \(2/L\), since \(\beta=k_0/L\) is centered. The bounds \(L\le Mh\), \(1/h\le\lambda\le M\), and \(j\le M+1\) give polynomial bit cost in the input lengths and the requested precision, using elementary sine approximation. In particular, the size of the modulus in a congruence only enters through its bit length in evaluating these terms.

Let \(\delta=\|\lambda\|\) denote distance to the nearest integer. If \(0<f<1\), then
\[
 \lambda^2 S\ \ge\ \delta(|D_m|^2+|D_{m+1}|^2)
                 \ \ge\ \delta/2 ,
 \tag{6}
\]
because \(D_{m+1}-D_m=e(m\beta)\) has absolute value one. Here \(\delta\ge1/h\). If \(f=0\), then \(m=\lambda\ge1\), and \(S=0\) exactly when \(\beta\ne0\) and \(m\beta\) is integral. All these tests use rational arithmetic. In the remaining integral case \(S=1\) for \(\beta=0\). For \(\beta\ne0\), the nonintegral \(m\beta=k_0/h\) gives \(S\ge 4/(h^2M^2)\) by the sine ratio. Consequently every positive branch has mass at least \(1/[2(h+1)^2(M+1)^2]\). Also \(S=1/\lambda\) for \(0<\lambda<1\) and \(S\le4\) for \(\lambda\ge1\) by (5).

These bounds pay for absolute evaluation of \(P_h\) by (3)–(5) and for sampling with real branch weights. For example, discard the exact zeros and compute a rational upper bound \(V_i\) on each \(C_i S_i\) with \(V_i\le2 C_i S_i\). Dyadic enclosures for \(S_i\) at the stated lower-bound scale suffice. Propose \(i\) with probability proportional to \(V_i\) and accept with probability \(C_i S_i/V_i\). The accepted branch distribution is proportional to \(C_i S_i\), with at most two trials in expectation. If all terms vanish, report \(P_h=0\). Finite rational proposals use uniform random bits and integer arithmetic.

## A lift with bounded expected proposal count

Fix a positive branch. The remaining target on \(t\) has unnormalized weights \(w_t=\operatorname{sinc}^2(\lambda(t+\beta))\). These weights can all be small even when the spacing \(\lambda\) is close to an integer. The following envelope adapts to that distance. Set \(\eta=\|\lambda\beta\|\) and retain \(\delta=\|\lambda\|\). At \(t=0\) use the rational bound
\[
 U_0=
 \begin{cases}
  1,&\beta=0,\\
  (\eta/(\lambda\beta))^2,&\beta\ne0 .
 \end{cases}
\]
Then \(w_0\le U_0\le(\pi^2/4)w_0\), by \(2\|v\|\le|\sin(\pi v)|\le\pi\|v\|\). For \(t\ne0\), use \(|t+\beta|\ge |t|/2\) and \(\|\lambda(t+\beta)\|\le\eta+\min(1/2,\delta|t|)\) to get
\[
 w_t\le\frac8{\lambda^2}
       \left(\frac{\eta^2}{t^2}+\min(\delta^2,t^{-2})\right).
 \tag{7}
\]

Define a first rational weight \(g_1(t)=2^{-2j}\) on \(2^j\le |t|<2^{j+1}\), \(j\ge0\). It bounds \(t^{-2}\) and has total mass four. If \(\delta=0\), put \(g_2(t)=0\). Otherwise let \(K\) be the smallest power of two at least \(1/\delta\). Set \(g_2(t)=\delta^2\) on \(1\le |t|<K\). On \(K2^j\le |t|<K2^{j+1}\), set \(g_2(t)=(K2^j)^{-2}\). This bounds \(\min(\delta^2,t^{-2})\) and has total mass \(2(K-1)\delta^2+4/K\le8\delta\). When used, \(K\le 2h\).

Set \(U_t=8(\eta^2g_1(t)+g_2(t))/\lambda^2\) at nonzero \(t\). Sample proportionally to \(U_t\), including \(U_0\), by a rational mixture of the atom, the flat interval, and the dyadic tails. Within either tail, the shell number \(j\) has probabilities \(2^{-j-1}\), after which a fair sign and uniform offset give the required integer. Zero-mass components are omitted. Accept a proposed \(t\) with probability \(w_t/U_t\) and return \(k=k_0+Lt\).

The envelope total is at most an absolute constant times
\[
 w_0+(\eta^2+\delta)/\lambda^2.
\]
For \(\beta\ne0\), \(\eta^2/\lambda^2=\beta^2U_0\ll w_0\). For \(\beta=0\), \(\eta=0\). Equation (6) pays the \(\delta\) term whenever present. Thus the total envelope is \(O(S)\), and the expected number of lift proposals is bounded by an absolute constant for every positive branch. Combining the accepted lift law \(w_t/S\) with the branch law and (3) returns exactly (1) conditioned on the requested congruence.

Both real acceptance tests use certified enclosures and independent uniform random bits. At stage \(s\) obtain absolute error \(O(2^{-s})\) in the acceptance probability. The unresolved set of uniform reals then has length \(O(2^{-s})\). For branch selection the positive mass lower bound following (6) controls the guard precision. For the lift all positive \(U_t\) are rational with bit lengths polynomial in \(\log(2hM)\) and \(\log(2+|t|)\). The sinc argument is rational and zero is tested exactly. Reduction of its sine phase and elementary high-precision evaluation therefore achieve the required enclosures in polynomial bit work in these same lengths and \(s\). The geometric shell numbers have bounded moments of every fixed order. This pays for the comparisons, the random output bit length and all failed trials.

## Price under the original spatial law

At positive integer height \(H\), the original spatial mass satisfies \(\Pr(h)\ll H^{-1}e^{-c h/H}\) with absolute constants. For each fixed positive integer \(r\),
\(\sum_{n\le X}\tau(n)^r\le X(1+\log X)^{2^r-1}\). This follows from the prime-power bound \(\tau(n)^r\le\tau_{2^r}(n)\) and the elementary sum over ordered factorizations. Summing over blocks of length \(H\), the exponential weight pays for every fixed moment of \(\tau(h)\) and of \(\log(2h)\) with at most polynomial growth in \(\log(2H)\). The supplied-row algorithm therefore has the stated expected bit cost when applied to an original factored row. [Factored row sampling and its normalization](joint-angular-and-spatial-fourier-power-sampling.md) · [Divisor-moment bound](nearby-factored-products-for-the-primitive-angular-spectrum.md)

For a draw from the entire joint law conditioned on the congruence, the required spatial distribution is \(\Pr(h)P_h/\sum_j\Pr(j)P_j\) when the denominator is positive. The supplied-row procedure computes the reweighting factor and samples the subsequent angular label. Drawing an original row and accepting it with probability \(P_h\) has expected proposal count \(1/\sum_j\Pr(j)P_j\). The polynomial expected row-computation bound above averages under the original spatial law.
