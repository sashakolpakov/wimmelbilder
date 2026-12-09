# Computing the reflected correlation on short angular intervals

Let \(N\ge3\) be an integer, \(\sqrt N\le H\le2N\) rational, \(J=N/H\), and \(e(v)=\exp(2\pi i v)\). With \(x=h/H\), set
\[
 A_h=x(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)},\qquad
 P(u,z)=\sum_{h\ge1}A_h e(hz+\lfloor hu\rfloor N/h)
                 \mathbf1_{(h,\lfloor hu\rfloor)=1}.
\]
Both angular arguments are periodic with period one. For any prescribed rational lag \(t\) define
\[
 C(u,t)=\int_0^1P(u,z+t)\overline{P(-u,z)}\,dz .
\]
Take reduced \(a/s\in[0,1)\), allowing \(0/1\), a rational bound \(V\ge1\), and an integer \(b\ge1\). A deterministic evaluator computes the following quantities to absolute error \(2^{-b}\).

* \(C(a/s,t)\).
* The normalized uniform average of \(C(a/s+y,t)\) over any rational interval \(0\le y_0<y_1\le V/H\), and the single value at any rational offset \(0\le y\le V/H\).

The bit cost is polynomial in the numerical \(s,V\) (use \(V=1\) at the center), \(b,\log N\), and the bit lengths of all rational inputs. Endpoint denominators enter through their bit lengths. The argument integrates the two factors at one common \(z\) and one reflected pair of angles. [Primitive angular reading](primitive-angular-readings-and-the-factor-coefficient.md) · [Sharp local interval evaluator](sharp-local-intervals-for-primitive-angular-readings.md)

## Contraction and the rational center

Put \(n=\lfloor hu\rfloor\), \(\epsilon=\mathbf1_{hu\notin\mathbb Z}\). Since \(\lfloor-hu\rfloor=-n-\epsilon\), Fourier orthogonality gives the exact complex value
\[
 C(u,t)=\sum_{h\ge1} A_h^2 e\big(ht+(2n+\epsilon)N/h\big)
                     \mathbf1_{(n,h)=(n+\epsilon,h)=1}.
 \tag{1}
\]
Absolute convergence justifies multiplying and integrating the two series. In particular the sign of the relative phase is fixed by the conjugation.

At \(u=a/s\), take \(r=ah\bmod s\) in \([0,s)\), so \(n=(ah-r)/s\). For \(r>0\) the reciprocal phase in (1) is \(e(2aN/s)e((1-2r/s)N/h)\). The two gcds divide \(r\) and \(s-r\), respectively. They can be tested using \(h\) modulo \(s\,\operatorname{lcm}(r,s-r)\) because this residue gives \(h,n,n+1\) modulo both candidates. For \(r=0\), write \(h=sj\), \(n=aj\). Both gcds in (1) are then \(j\), and the only surviving row is \(h=s\). Its contribution is \(A_s^2e(st+2aN/s)\).

## A sharp angular interval and its endpoints

Take \(L=b+\lceil\log_2(2Ns(1+V))\rceil+10\) plus the total rational input bit length. Truncate to \(H/(cL)\le h\le cHL\) with a sufficiently large absolute \(c\). The discarded absolute mass of \(A_h^2\) is \(O((1+H)e^{-c'cL})\) by its two exponential tails. This estimate holds uniformly in both angles and after normalized averaging.

Write \(n=n_0+l\), where \(n_0=(ah-r)/s\) and \(l=\lfloor r/s+hy\rfloor\). Only \(0\le l\le1+cVL\) can occur. At almost every \(y\) in the interval we have \(\epsilon=1\) simultaneously for all rows. The probability of \(l\) for a row and uniform \(y\) is
\[
 \frac{[\min(hy_1,l+1-r/s)-\max(hy_0,l-r/s)]_+}{h(y_1-y_0)}.
 \tag{2}
\]
For fixed \(r,l\), (2) is \(c_0+c_1/h\) on each of a bounded number of rational intervals in \(h\). The breakpoints are given by \(hy_i=l-r/s\) or \(hy_i=l+1-r/s\) whenever \(y_i>0\). Assign shared endpoints once. The reciprocal phase is now \(e(2aN/s)e(\gamma N/h)\) with \(\gamma=2l+1-2r/s\). The two gcds divide
\[
 g_1=|sl-r|,\qquad g_2=|s(l+1)-r|>0 .
\]
For \(g_1>0\) test both gates on residue classes modulo \(s\,\operatorname{lcm}(g_1,g_2)\). For \(g_1=0\), \(r=l=0\) and the first gate forces \(h=s\); the second gate also requires \((a+1,s)=1\). This distinction from the exact rational center persists for intervals abutting that center. The exceptional angle itself has zero measure in (2).

For a single offset, use \(l\le r/s+hy<l+1\) in place of (2), first calculating the expression with \(\epsilon=1\). To correct its integer cases, reduce \(a/s+y\) modulo one to \(a_*/s_*\). On the rows \(h=js_*\) the numerator is \(ja_*\) modulo \(h\), so the first gcd gate already removes every \(j>1\). At \(h=s_*\) replace the computed contribution by \(A_{s_*}^2 e(s_*t+2a_*N/s_*)\). This single correction handles a denominator \(s_*\) of arbitrary written size. It may be made inside the retained range because of the uniform tail bound.

## Price of the contracted sums

Expand each admitted residue class by its finite additive Fourier sum. Its modulus is at most \(s g_1g_2\) when \(g_1>0\), polynomial in \(s,V,L\). This gives polynomially many rational linear labels \(t'\), reduced modulo one. Since \(A_h^2=(x+2x^2+x^3)e^{-2\pi(x+1/x)}\), multiplication by \(c_0+c_1/h\) leaves powers \(x^m\), \(0\le m\le3\). Coefficients, including \(1/(y_1-y_0)\), have logarithmic magnitude \(O(L)\). Each required integer sum, with integer endpoints rounded from the row interval, has summand
\[
 f(h)=x^m e^{-2\pi(x+1/x)}e(t'h+\gamma N/h).
\]
Singletons need only elementary functions.

For distinct integer endpoints use Fourier completion with half weight restored at each endpoint. On the retained real interval the analytic continuation of \(f\) to disks of radius \(\rho=c_1/[(1+|\gamma|)(1+cL)^2]\) has polynomial magnitude in \(L\), since \(N/H^2\le1\) and \(|\gamma\Im(N/w)|=O(1)\) on those disks. With \(M=\lceil c_2L\rceil\) integrations by parts and \(K=\lceil c_3 M/\rho\rceil\), sum the high-frequency endpoint terms by even zeta values and take the modes \(|k|\le K\) explicitly. The summed high-frequency remainder is bounded by \(O((1+H)(1+L)^{O(1)}K[M/(2\pi\rho K)]^M)\). The endpoint derivatives and even zeta values have polynomial-bit evaluation as in the companion proof, applied directly to the fixed integer powers \(m\). Increasing the constants pays any fixed number of accuracy bits per unit of \(L\). [Fourier completion with integer endpoints](sharp-local-intervals-for-primitive-angular-readings.md)

For each low mode, the scaled integral, apart from the factor \(H\), is \(\int x^m e^{-\alpha x-\beta/x}\,dx\) on a subinterval of \([1/(cL),cL]\), with
\[
 \alpha=2\pi(1+iH(k-t')),\qquad \beta=2\pi(1-i\gamma J).
\]
On each dyadic piece \([d,2d]\) write \(x^m=x^{m-1/2}\sqrt{x}\). The binomial expansion of \(\sqrt{x}\) about \(3d/2\) has expansion variable of modulus at most \(1/3\). Truncation at degree \(n=\lceil c_4L\rceil\) costs \(O(\sqrt L\,3^{-n})\) uniformly. Since \(\Re\alpha=\Re\beta=2\pi\), multiplication by \(x^{m-1/2}\), integration, and all external factors and term counts amplify this error by at most \(\exp(O(L))\). The coefficients after expansion in powers of \(x\) have absolute sum at most \(\exp(O(L\log(2+L)))\), since \(d^{-1}=O(L)\). There are \(O(\log(2+L))\) dyadic pieces.

Writing \(Q_j=\int x^{j-1/2}e^{-\alpha x-\beta/x}\,dx\) on the piece in question, use the companion's stable half-order endpoint differences for \(Q_{-1},Q_0\). The same proof applies with real parts \(2\pi\): the common large constant cancels before evaluation, the other exponential constant has modulus at most one, and the sign tests for the error-function arguments compare algebraic quantities after canceling \(\sqrt{2\pi}\). Obtain the required higher moments from
\[
 \alpha Q_{j+1}=(j+\tfrac12)Q_j+\beta Q_{j-1}
                   -[x^{j+1/2}e^{-\alpha x-\beta/x}].
\]
The recurrence uses \(O(L)\) steps with \(|\alpha|\ge2\pi\), \(|\beta|\le\exp(O(L))\), and endpoint powers of size at most \(\exp(O(L\log(2+L)))\). Thus polynomial guard precision suffices, including the polynomial's coefficient conversion. This gives absolute error \(2^{-b}\) in the stated cost for the complete complex correlation and its normalized short-interval average at every written lag. [Stable incomplete half-order integrals](sharp-local-intervals-for-primitive-angular-readings.md)

At the center \(1/2\), for example, every odd \(h\) passes both gates and \(2\lfloor h/2\rfloor+1=h\). Every such row has reciprocal phase \(e(N)=1\), including rows coprime to \(N\). The only even row that survives is \(h=2\). Thus a fully computed spatial correlation can retain an entire public family of angular contributions. Covering a uniform angle when \(H\) is comparable to a large factor requires a separate argument.
