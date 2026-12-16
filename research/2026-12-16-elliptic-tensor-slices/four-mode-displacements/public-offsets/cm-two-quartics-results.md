# Two ordinary elliptic sources can produce a genus-two quotient of different native ranks

The existing Jacobi selector and a public tangent construction produced two quartic elliptic covers on all 84 large moduli. On every one of the 28 historical RSA moduli and every one of the 28 fresh balanced controls, both input quartics are ordinary at both prime factors. Their normalized diagonal quotient has genus two and has native ranks 1 and 2. These ranks were certified after the modulus-only construction with the disclosed factors. On the 28 hard challenges the public construction certifies the vanishing versus nonvanishing of one specified Cartier column from the CM choice. Its numerical coefficient at degree comparable to \(N\) has not been computed there.

## A cubic norm on the tangent at a public point

Let the existing selector return \(E:y^2=f(u)=u^3+au+b\) with CM discriminant \(\delta\) having \((\delta/N)=-1\); take good odd primes greater than 3. One native reduction is supersingular and the other ordinary by the CM splitting criterion. Choose \(x_0\), set \(d=f(x_0)\), and require it to be a unit. On the twist \(E_d:y^2=f_d(u)=u^3+d^2au+d^3b\), the point \(R=(r,y)=(dx_0,d^2)\) is rational. The slope at \(R\) is \(m=(3x_0^2+a)/2\). The doubled point \(P=(A,Y)\) has \(A=m^2-2r,\ Y=m(r-A)-y\). Require \(Y\) to be a unit.

For each root \(\alpha\) of \(f_d\), \(r-\alpha\) is a unit since its norm is \(y^2\). Writing \(f_d(u)=(u-\alpha)h_\alpha(u)\), the derivative \(h_\alpha'(r)=2r+\alpha\) gives
\[
 \left(m-\frac{y}{r-\alpha}\right)^2
 =m^2-\frac{f_d'(r)}{r-\alpha}+\frac{f_d(r)}{(r-\alpha)^2}=A-\alpha.
\]
Therefore \(g(x)=\operatorname{Norm}\bigl(x-m+y/(r-\alpha)\bigr)\) satisfies \(g(x)g(-x)=f_d(A-x^2)\). Its computation needs no root algebra. With \(\beta=x-m\), Taylor expansion gives
\[
 g(x)=\frac{\beta^3 f_d(r+y/\beta)}{f_d(r)}
 =\beta^3+2m\beta^2+3r\beta+y
 =x^3-mx^2+(r-A)x-Y.
\]
These are polynomial identities, including at \(\beta=0\).

Choose a unit \(\ell\) with \(g(1/\ell)g(-1/\ell)\) a unit. The actual input quartics and genus-two equation are
\[
 L_+(x)=(1-\ell x)g(x)/(-Y),\qquad
 L_-(x)=(1-\ell x)g(-x)/(-Y),\qquad
 H(x)=f_d(A-x^2)/Y^2.
\]
All have constant term one, and \(L_+L_-=(1-\ell x)^2H\). Smooth \(f_d\) and \(f_d(A)=Y^2\ne0\) make the six roots of \(H\) distinct. The solver checks the cubic discriminant, cross resultant and extra branch guards separately.

Normalize the fiber product of the two double covers \(y_\pm^2=L_\pm(x)\). The common involution simultaneously changes both signs. Its quotient has equation \(v^2=H(x)\), with \(v=y_+y_-/(1-\ell x)\). The two sources have genus one, the diagonal quotient genus two; the entire normalized degree-four cover has seven branch points and genus four. On the diagonal quotient, \((u,y')=(A-x^2,Yv)\) gives the selected elliptic quotient \(E_d\). The other quotient has coordinates \((u,w)=(A-x^2,Yxv)\), with \(w^2=(A-u)f_d(u)\). The two degree-two quotient maps induce a prime-to-odd-characteristic isogeny from the genus-two Jacobian to the product of these elliptic curves. Their differential pullbacks span the two eigenspaces of \(x\mapsto-x\); composition with the dual maps multiplies by two. Thus their elliptic \(p\)-ranks add.

The normalized sextic itself is a cheaper way to construct the same coefficient from the selected curve, its twist and its doubled point. The native rank result establishes the arithmetic behavior of two concrete ordinary source covers. It gives no separate gain in the cost of computing that coefficient.

## Probability of full ordinary sources

For each fixed native prime \(t\), the unscaled abscissa
\[
 A/d=\frac{x_0^4-2ax_0^2-8bx_0+a^2}{4f(x_0)}
\]
is the duplication map on the abscissa line, of degree four. The other elliptic quotient branches over this abscissa and the three fixed roots of \(f\), after scaling by \(d\). Its \(j\) is a nonconstant rational map of degree at most six in the fourth branch point (the Legendre cross ratio). Thus at most 24 writes \(x_0\) give any one \(j\), up to the bounded chart exceptions. For each fixed accepted anchor, the \(j\)-invariant of each source quartic is likewise a nonconstant function of degree at most six of the moving fourth branch point \(1/\ell\). There are \(O(\sqrt t\log t)\) supersingular \(j\)-invariants in the **prime field**. Independent uniform writes therefore give two ordinary sources and an ordinary complementary quotient at both primes with probability \(1-O(\log p/\sqrt p+\log q/\sqrt q)\), conditional on selecting the original CM curve. The finite SHAKE receipts report the actual choices separately. [Schoof, *Counting points on elliptic curves over finite fields*](https://www.numdam.org/article/JTNB_1995__7_1_219_0.pdf)

## A column identity which does not require the complementary quotient to be ordinary

Write \(x=U/(1-cU)\), \(H_c(U)=(1-cU)^6 H(x)\) and \(G_c=H_c^{-1/2}\) with constant term one. The chosen elliptic differential pulls back to a constant multiple of \(x\,dx/v\), which in every translated chart is exactly \(U\,dU/\sqrt{H_c}\) up to that same factor. If the local characteristic is \(t\), let \(h_j(c)=[U^j]H_c(U)^{(t-1)/2}\). The second Cartier column in the basis \(dU/\sqrt{H_c}, U\,dU/\sqrt{H_c}\) has coefficients (before inverse Frobenius)
\[
 \big(h_{t-2}(c),h_{2t-2}(c)\big)=(0,a_t(E_d)\bmod t).
\]
At \(c=0\) the first coefficient is zero by evenness; the second is the ordinary elliptic Hasse coefficient of \(f_d\). Indeed, after substituting \(A-x^2\), all higher terms that could contribute to the coefficient of \(x^{2t-2}\) have zero binomial coefficient modulo \(t\). Naturality of Cartier and the displayed invariant differential preserve the column. Alternatively expand the chart change of \(H^{(t-1)/2}\) directly: the binomial coefficients modulo \(t\) leave only the original \(t-2\) entry at degree \(t-2\), and the original \(t-2\) and \(2t-2\) entries at degree \(2t-2\).

This gives a finite coefficient proof over any commutative algebra of characteristic \(t\). Since \(G_c=H_c^{(t-1)/2}G_c^t\) and the polynomial factor has degree at most \(3t-3\), for \(j\ge2\)
\[
 [U^{tj-2}]G_c=a_t(E_d)\,([U^{j-2}]G_c)^t .
\]
At a supersingular native prime the coefficient is identically zero. At the ordinary native prime \(s\), for \(N=rs\), use \(j=r\). The survivor polynomial \([U^{r-2}]G_c\) has leading coefficient \(\binom r2\) in \(c\), since \(G_c=(1-cU)^{-3}G_0(U/(1-cU))\). This is nonzero when the distinct odd primes are in one dyadic interval: \(r\equiv1\bmod s\) would require \(r=s+1\) there. For arbitrary ratios, if \(r\equiv1\bmod s\), the second predeclared index \(2N-2\) instead has leading coefficient \(\binom{2r}{2}\not\equiv0\bmod s\) on the ordinary side. These are nonidentity statements, not guarantees for a single preselected scalar value of \(c\). The two indices refer to actual coefficients of the same normalized product of the two source quartics. Their high-degree acquisition remains open.

## Arithmetic controls

| Cohort | Inputs | Two smooth covers constructed | Both sources ordinary at both primes with different diagonal ranks | Setup factors |
|---|---:|---:|---:|---:|
| Historical RSA | 28 | 28 | 28 | 0 |
| Hard-size balanced | 28 | 28 | 28 | 0 |
| Corrected hard RSA | 28 | 28 | Native primes undisclosed | 0 |
| Small frozen controls | 40 | 26 | 12 with ordinary sources and different ranks | 14 |

All 84 large constructions used the first variable pair. The three public runs took 0.033 seconds (historical), 0.185 seconds (size-matched), and 0.184 seconds (hard). For each prime of the 56 factor-known large inputs, each source and the other elliptic quotient supplied an explicit rational point \(T\) with \([t+1]T\ne O\), which proves that curve ordinary. The 336 such certificates and 56 additional witnesses on the selected ordinary quotient are recorded numerically. Native grading is separate from the public constructors. The supersingular orientation of the selected curve follows from CM at good reduction. All 26 constructed small examples have different native ranks, 18 with ranks 1 and 2 and eight with ranks 0 and 2. Independent direct counts grade their source quartics and both elliptic quotients.

For instance, \(N=1763=41\cdot43\), \(x_0=545,\ell=459\). The two source equations have quartic coefficient vectors in increasing powers
\[
 (1,380,677,425,534),\qquad(1,465,448,1522,1229).
\]
The normalized genus-two sextic has vector \((1,0,641,0,1367,0,180)\). At 41, the source traces are 2 and \(-6\) and the two quotient traces are both \(-10\), yielding rank two. At 43 the source traces are both \(-8\) and the quotient traces are 0 and 8, yielding rank one.

The grader checked both literal high coefficients \(N-2,2N-2\) by direct inverse-square-root expansion at four written scalar charts of each constructed small example and both native primes. It also checked the actual second Cartier column on every such chart. For the separate non-dyadic fixture \(N=1027=13\cdot79\), \(79\equiv1\bmod13\), the zero-shift \(N-2\) coefficient vanishes at both primes. At \(2N-2\) the two residues are 2 modulo 13 and 0 modulo 79. The same identities apply at all eight native charts of this additional example. No large coefficient was evaluated on the three 28-input panels.

An independent PARI replay checked all 392 native point-multiplication certificates and all 54 small native genus-two Frobenius polynomials against the product of the two elliptic Frobenius polynomials, including the unbalanced fixture. Every equality passed.
