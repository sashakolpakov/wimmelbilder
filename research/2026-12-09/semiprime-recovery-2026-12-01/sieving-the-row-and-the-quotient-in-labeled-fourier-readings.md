# Sieving the row and the quotient in labeled Fourier readings

Let \(N=pq\) for odd primes \(p<q<2p\), put \(H=\lceil\sqrt N\rceil,\ J=N/H\), and write \(e(v)=\exp(2\pi i v)\). Use
\[
 W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+x^{-1})},\quad
 A_h=(h/H)W(h/H),\qquad I=\int_0^\infty(xW(x))^2\,dx>0 .
\]
There is a deterministically computable Fourier reading \(S(z)\) whose coefficients at \(p,q\) are exactly \(A_p,A_q\). For a fixed \(C>0\) and integers \(D\ge2,\ M\ge1\) bounded by \(\exp(CQ_N)\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), its integrated squared contribution from the rows \(h\nmid N\) is
\[
 (1+o(1))\frac{HI}{2M G_{\rm odd}G_{\rm all}},
 \qquad G_{\mathcal T}=\sum_{r\in\mathcal T}\frac{\mu(r)^2}{\varphi(r)} .
 \tag{1}
\]
Here “all” and “odd” refer respectively to the integers through \(D\) and the odd integers through \(D\). Both \(G\)'s are comparable to \(\log(2D)\). Evaluation to absolute error \(2^{-b}\) costs polynomial bit work in the **numerical** \(D,M\), in \(b,\log N\), and in the bit length of rational \(z\). The assertions about prime coefficients assume \(D<p\), which holds for all sufficiently large inputs in the stated range. The error in (1) is uniform in \(D,M\) for fixed \(C\).

## The two filters

For either divisor-closed set \(\mathcal T\) above, take
\[
 u_r=\frac{\mu(r)}{\varphi(r)G_\mathcal T},\qquad
 \lambda_d=d\sum_{dm\in\mathcal T}\mu(m)u_{dm},\qquad
 L_\mathcal T(n)=\sum_{\substack{d\in\mathcal T\\d\mid n}}\lambda_d .
\]
Finite inversion gives \(u_r=\sum_{r\mid d,\,d\in\mathcal T}\lambda_d/d\) and \(\lambda_1=1\). Since \((d,f)=\sum_{r\mid d,f}\varphi(r)\), one has
\[
 \sum_{d,f\in\mathcal T}\frac{\lambda_d\lambda_f}{[d,f]}
       =\sum_{r\in\mathcal T}\varphi(r)u_r^2=1/G_\mathcal T .
 \tag{2}
\]
These are the usual finite Selberg sieve coefficients. The linked calculation used their square to transfer a mean over integers to prime pairs. Here each *unsquared* filter is applied to an actual reading, once in its integer row and once in its real quotient coordinate. [Earlier sieve calculation](local-jacobi-grid-second-moment.md)

For the lower bound on \(G_{\rm odd}\), odd squarefree integers have positive lower density. A union bound subtracts at most \(x\sum_{j\ge3,\ j\ {\rm odd}}j^{-2}<x/3\) from the number of odd integers through \(x\). Now use \(1/\varphi(r)\ge1/r\) and partial summation. For the upper bound use \(n/\varphi(n)=\sum_{d\mid n}\mu(d)^2/\varphi(d)\). Summing \(1/\varphi(n)\) through \(D\) gives at most \((1+\log D)\prod_\ell(1+1/(\ell(\ell-1)))\), where the convergent product ranges over primes.

Use the “all” coefficients to define an interpolation on the real line,
\[
 \Phi(x)=\sum_{d\le D}\frac{\lambda_d}{d}\sum_{a=0}^{d-1}e(ax/d)
        =\sum_{0\le\theta<1} c_\theta e(\theta x).
 \tag{3}
\]
The last sum groups equal reduced fractions. For integer \(n\), \(\Phi(n)=L_{\rm all}(n)\). Two grids \(a/d,\ a'/f\) in \([0,1)\) have exactly \((d,f)\) common fractions. Consequently \(\sum_\theta |c_\theta|^2=1/G_{\rm all}\) by (2), and \(\sum_\theta|c_\theta|\le\sum_{d\le D}|\lambda_d|\le D^2\). The last inequality uses \(|u_r|\le1\) and \(|\lambda_d|\le D\).

Define
\[
 S(z)=\sum_{\substack{h\ge1\\h\ {\rm odd}}} A_h e(hz)L_{\rm odd}(h)
             \Phi(N/h)\,\frac1M\sum_{i=1}^M e(-iN/h).
 \tag{4}
\]
At angular center \(1/2\), an odd row has primitive numerator \((h-1)/2\). Its phase at integer power \(2i\) is \(e(iN-iN/h)=e(-iN/h)\). The only primitive even row at this center is \(h=2\), which is omitted in (4). At \(h=p\), its row filter equals one, its quotient is the integer prime \(q>D\), and every bank phase is one. The same verification with the primes interchanged gives the exact coefficient at \(q\). This uses both primes' primality without testing whether a candidate row or its real quotient is prime.

## Evaluation and precision

Compute \(\mu,\varphi\) through \(D\) by elementary sieving. All \(\varphi(r)\) divide \(D!\). Thus \(G_\mathcal T=g/D!\) with an integer \(1\le g\le D\,D!\); every \(u_r\) and \(\lambda_d\) has denominator dividing \(g\). The coefficients in (3) have denominators dividing \(gD!\). These rationals have \(O(D\log(2D))\) bits and may be obtained exactly in polynomial work in \(D\).

For each odd \(d\), the test \(d\mid h,\ h\) odd is the single progression \(h\equiv d\bmod 2d\). Expand its indicator into \(2d\) linear characters. The resulting terms in (4) are whole positive-row quotient readings with rational reciprocal power \(\theta-i\), of magnitude at most \(M\), and rational spatial shifts with denominators dividing \(2d\) before addition of \(z\). There are polynomially many terms in \(D,M\). The sum of the absolute coefficients in this expansion is at most \(D^4\), since each progression expansion has coefficient sum in modulus one. Each shifted reading therefore needs only \(b+O(\log(2D))\) absolute precision bits, with additional logarithmic guard bits for combining the computed terms. The half-order Laplace transform for the quotient reading works for any real power with a supplied rational description. Its derivative in the linear damping parameter supplies the extra factor \(h/H\) in \(A_h\). On these balanced scales the proven price is polynomial in \(M,b,\log N\) and the input bit lengths. This evaluates (4) from \(N\). [Quotient transform and precision](integer-quotient-phases-and-optimal-signed-filter.md) · [Extra row factor and rational powers](primitive-angular-readings-and-the-factor-coefficient.md)

## Integrated squared nuisance

Let \(E\) be the integral over \(0\le z<1\) of the squared modulus of (4) with its rows \(h\mid N\) omitted. We first compute the same quantity on all its odd rows. Parseval leaves a single sum over \(h\) with weight \(w(h/H)=A_h^2\), \(w(x)=(xW(x))^2\). The reciprocal frequencies are the *real numbers* \(\theta-i\). Each pair \((\theta,i)\) gives a distinct one, since \(0\le\theta<1\). Their differences, if nonzero, have absolute value at least \(D^{-2}\) and at most \(M+1\). An integer nonzero difference still produces the variable phase \(e(\delta N/h)\).

The sum of squared coefficients of these frequencies is \(1/(M G_{\rm all})\). For odd \(d,f\), the odd multiples of \([d,f]\) form one progression of step \(2[d,f]\). Bounded variation and integrability of \(w\) give its row sum on this progression as \(HI/(2[d,f])+O(1)\), with an absolute error uniform in the progression step (by comparison with the integral on cells of that step). Expanding \(L_{\rm odd}(h)^2\), then using (2), gives the diagonal contribution
\[
 \frac1{M G_{\rm all}}\left(\frac{HI}{2G_{\rm odd}}+O(D^4)\right).
\]

For an off-diagonal difference \(\delta\), expand the same row filter square into progressions and impose each by linear characters of total coefficient modulus one. Uniformly in the added real linear mark \(\nu\),
\[
 \left|\sum_{h\ge1}w(h/H)e(\delta N/h+\nu h)\right|
 \ll \sqrt{|\delta|J}+\frac{H}{\sqrt{|\delta|J}}+1 .
 \tag{5}
\]
On a dyad \(Y\le h<2Y\) the absolute second derivative of the phase is comparable to \(|\delta|N/Y^3\). The second derivative test bounds every partial sum by \(O(\sqrt{|\delta|N/Y}+Y^{3/2}/\sqrt{|\delta|N}+1)\). Apply partial summation and sum the dyads. The supremum plus variation of \(w(h/H)\) on a dyad decreases exponentially in \(Y/H+H/Y\), up to a fixed power, giving (5). The same argument used for integer powers applies to these explicitly separated real powers. [Earlier reciprocal phase estimate](integer-quotient-phases-and-optimal-signed-filter.md) · [Second derivative test, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=8)

The total off-diagonal error is therefore
\[
 O\!\left(D^8\left(\sqrt{(M+1)J}+
                           \frac{DH}{\sqrt J}+1\right)\right).
\]
Indeed the pairwise products of frequency coefficients have absolute sum at most \(D^4\), and the expansion of the row filter square costs at most another \(D^4\). At \(h=1,p,q,N\) the two filters and the bank multiplier equal one for \(D<p\). Removing these four rows changes the result by \(O(1)\). With \(J\asymp H\), the total errors above are \(\sqrt H\exp(O_C(Q_N))=o(H/(M G_{\rm all}G_{\rm odd}))\). This proves (1).

For comparison, the original mean of \(M\) independent, uniformly random primitive angular readings has label-integrated mean-square sampling error \((1+o(1))HI/(\zeta(2)M)\) about its own ideal signal. This follows by the rowwise variance formula and partial summation of \(\varphi(h)/h\); the ideal signal has bounded squared norm. Its coefficient at \(p\) is \((1-1/p)A_p\), whereas (4) preserves the plateau \(A_p\) itself. Both the ideal signal and the four divisor rows of (4) have bounded squared norm, so centering (4) on the original ideal signal gives the same leading term (1), by Cauchy–Schwarz. At fixed \(M\), the two filters give a factor of order \((\log(2D))^2\) in this comparison. Computing their auxiliary shifts costs polynomial work in \(D\); an equal-bit-budget advantage would require an additional comparison. The main term in (1) still grows for quarter-sized parameters. [Original sampling variance](primitive-angular-readings-and-the-factor-coefficient.md)
