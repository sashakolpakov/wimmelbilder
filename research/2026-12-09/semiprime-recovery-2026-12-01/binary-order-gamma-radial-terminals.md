# Gamma radial terminals with binary integer order

Let \(\nu\ge1\) be an integer supplied in binary, let \(\xi\ge0\) be rational, and let \(b\ge1\) be the requested number of output bits. Write
\[
 H_\nu(\xi)=\frac1{\Gamma(\nu)}\int_0^\infty g^{\nu-1}e^{-g-\xi/g}\,dg
            =\mathbb E\,e^{-\xi/G},\qquad G\sim\operatorname{Gamma}(\nu,1).       \tag{1}
\]
This note acquires an absolute-error \(2^{-b}\) value in \(\operatorname{poly}(b,\log(\nu+1),\operatorname{bits}\xi)\) bit operations. It also acquires relative error \(2^{-b}\) in the same polynomial bound when the answer is returned as a rational mantissa and a binary integer exponent. No loop of numerical length \(\nu\), incomplete-gamma oracle, or large-order Bessel terminal is assumed. The central-moment route and the saddle extension were checked in the current root and convex-supplier discussion; the purpose here is the explicit finite algorithm and its precision invoice.

The case \(\xi=0\) has the exact answer 1. All statements below include \(\nu=1\). Polynomial bounds charge the ordinary binary lengths of the numerator and denominator of \(\xi\). The exponent in the compact relative output is written in binary, rather than expanded into a string of leading zero bits.

## 1. Absolute accuracy: a cutoff and full central moments

Put \(P=b+8\). The Gamma moment-generating function at \(1/2\) gives
\[
 \Pr\{G\ge2(\nu+P)\}\le2^\nu e^{-\nu-P}\le e^{-P}.
\]
Consequently
\[
 \xi\ge2P(\nu+P)\quad\Longrightarrow\quad
 0\le H_\nu(\xi)\le2e^{-P}\le2^{1-P}.                    \tag{2}
\]
The algorithm returns zero in this case. This is an exact rational threshold test with polynomial-size operands. In the rest of this section assume \(\xi<2P(\nu+P)\).

First suppose \(\nu\ge256(P+1)\). Set \(D=P\), \(a=\xi/\nu<3P\), and \(t=(G-\nu)/\nu\). For
\[
 f(t)=e^{-a/(1+t)}=\sum_{j\ge0}c_jt^j,
\]
we have \(|f(t)|\le1\) on the complex disk \(|t|\le1/2\), since \(\Re(1/(1+t))>0\). Thus \(|c_j|\le2^j\), and its degree-\(D\) Taylor polynomial \(F_D\) satisfies
\[
 |f(t)-F_D(t)|\le2^{-D}\qquad (|t|\le1/4).                 \tag{3}
\]
Only full central moments are used. If \(\mu_j=\mathbb E t^j\), Gamma integration by parts, \(\mathbb E[(G-\nu)\phi(G)]=\mathbb E[G\phi'(G)]\), gives
\[
 \mu_0=1,\quad\mu_1=0,\qquad
 \mu_{j+1}=\frac j\nu(\mu_j+\mu_{j-1})\quad(j\ge1).       \tag{4}
\]
These are nonnegative rationals. When \(\nu\ge4D\), induction gives \(\mu_j\le1\) through \(j=2D\): the next value is at most \(2j/\nu\le1\). Their exact rational heights are \(O(D\log(\nu+1)+D\log(D+1))\); for example, the unnormalized moments obey \(m_{j+1}=j(m_j+\nu m_{j-1})\) and \(\mu_j=m_j/\nu^j\).

Chernoff bounds at relative deviation \(1/4\) give
\[
 q_{\rm out}:=\Pr\{|t|>1/4\}\le2e^{-\nu/40}.               \tag{5}
\]
Indeed the upper-tail rate is at least \(\delta^2/[2(1+\delta)]\), and the lower-tail rate is at least \(\delta^2/2\). For every \(j\le D\), Cauchy--Schwarz and (4) yield
\[
 \mathbb E[|t|^j\mathbf1_{\rm out}]
 \le\sqrt{\mu_{2j}q_{\rm out}}\le\sqrt{q_{\rm out}}.
\]
This controls the **entire** polynomial outside the disk where (3) applies:
\[
 \left|H_\nu(\xi)-\sum_{j=0}^Dc_j\mu_j\right|
 \le2^{-D}+q_{\rm out}+2^{D+1}\sqrt{q_{\rm out}}<2^{1-P}.  \tag{6}
\]
For the last inequality one may use \(q_{\rm out}\le2^{-6P-5}\), which follows from \(\nu\ge256(P+1)\). There is no replacement of a full polynomial expectation by an unpriced truncated one.

Coefficient acquisition is also finite. Write \(c_j=e^{-a}d_j\). The equation \((1+t)^2f'=af\) gives the rational recurrence
\[
 d_0=1,\quad d_1=a,\qquad
 d_{j+1}=\frac{(a-2j)d_j-(j-1)d_{j-1}}{j+1}\quad(j\ge1).  \tag{7}
\]
The coefficients have polynomial heights; denominators divide \(j!\operatorname{den}(a)^j\). Compute \(R=\sum_{j=0}^Dd_j\mu_j\) exactly. Since \(|R|\le e^{3P}2^{P+1}\), an absolute approximation to \(e^{-a}\) using \(b+O(P)\) guard bits evaluates \(e^{-a}R\) to error below \(2^{-b-4}\). Here \(a=O(P)\), so an ordinary exponential series with range reduction is polynomial work. This proves the large-order absolute branch.

## 2. Small order: direct rational panels

In the remaining branch \(\nu<256(P+1)\), the order is numerical \(O(P)\), and (2) leaves \(\xi<600P^2\). Put \(\delta=2^{-P}\) and \(T=2(\nu+P)<600P\). The upper tail is at most \(e^{-P}\). Since an integer-shape Gamma variable is a sum of \(\nu\) independent exponential variables, \(\Pr(G<\delta)\le\delta\). Therefore restricting (1) to \([\delta,T]\) loses less than \(2^{1-P}\).

Use dyadic intervals \([A,2A]\), clipped at \(T\), and subdivide each into at most 16 intervals of length at most \(A/16\). For a subinterval center \(c\), the complex disk of radius \(A/8\) lies in \(\Re g>0\). The normalized integrand there is bounded by
\[
 \left|\frac{g^{\nu-1}}{(\nu-1)!}e^{-g-\xi/g}\right|
 \le(3T)^{\nu-1},                                        \tag{8}
\]
because both exponential factors have modulus at most 1. The interval halfwidth is at most one quarter of that disk radius. Taylor truncation at
\[
 D_0=\left\lceil8\left[P+(\nu+1)\lceil\log_2(3T+2)\rceil
                  +\lceil\log_2(2T+2)\rceil+20\right]\right\rceil
\]
therefore gives total integration error below \(2^{-b-10}\). There are \(O(P+\log T)\) dyadic panels and only a fixed number of subintervals per panel.

At each rational center, the Taylor coefficients are \(e^{-c-\xi/c}\) times rational coefficients obtained by truncated series multiplication and exponentiation; \(\nu=O(P)\) and \(D_0=O(P\log(P+2))\). All rational heights are polynomial in the input and these degrees. Integrate the polynomial exactly on the rational interval. Although the numerical argument \(c+\xi/c\) can be large, its binary length is polynomial. If it exceeds the requested precision plus the computed rational coefficient-norm guard, the center exponential can be replaced by zero. Otherwise its numerical size is polynomial and a standard exponential series suffices. Exact rational coefficient norms price cancellation before this replacement. Evaluating all center exponentials with the resulting polynomial guard bits makes the total arithmetic error below \(2^{-b-4}\). Together with (2), (6), and the two small-order tails, this proves the stated absolute theorem. Clipping an absolute output to \([0,1]\) cannot increase its error.

A useful input-stability estimate is
\[
 |H_\nu(\xi)-H_\nu(\xi')|\le2\sqrt{|\xi-\xi'|}
 \qquad(\xi,\xi'\ge0).                                  \tag{9}
\]
For a difference \(\varepsilon\le1\), split at \(G=\sqrt\varepsilon\): the lower event has probability at most \(\sqrt\varepsilon\), and on the complement the difference of the two exponentials is at most \(\varepsilon/G\le\sqrt\varepsilon\). Larger differences are trivial. Thus an absolute approximation to a nonrational nonnegative argument can be charged uniformly; (9) is an absolute, not relative, condition estimate.

## 3. Relative accuracy through a normalized saddle integral

This section avoids converting a small value to relative accuracy by requesting a numerical \(\xi/\nu\) number of absolute bits. Set \(p=b+20\), \(\alpha=\nu-1\), and, for \(\xi>0\), define
\[
 S=\sqrt{\alpha^2+4\xi},\qquad
 \tau=\frac{\alpha+S}{2},\qquad \beta=\frac\xi\tau=\tau-\alpha,
 \qquad S=\alpha+2\beta=\tau+\beta.                       \tag{10}
\]
The stable expression \(\beta=\xi/\tau\) avoids subtracting nearly equal quantities. These are positive algebraic numbers of degree at most two; \(\sqrt S\) has degree at most four. With \(g=\tau(1+u)\), put
\[
 D(u)=\alpha[u-\log(1+u)]+\beta\frac{u^2}{1+u},\qquad
 J=\int_{-\sqrt S}^{\infty}e^{-D(z/\sqrt S)}\,dz.
\]
A direct change of variable in (1) gives
\[
 \log H_\nu(\xi)=\nu\log\tau-\tau-\beta-\log\Gamma(\nu)
                    -\tfrac12\log S+\log J.              \tag{11}
\]
Every integral used in the numerical work below is real and positive.

First consider \(S\ge4096p\); this comparison can be decided by squaring rational quantities. Let \(T=\lceil8\sqrt p\rceil\). Elementary inequalities give
\[
 D(u)\ge Su^2/2\ (-1<u<0),\qquad
 D(u)\ge Su^2/3\ (0\le u\le1/2),\qquad
 D'(u)\ge S/4\ (u\ge1/2).                               \tag{12}
\]
For the last inequality, use
\(D'=\alpha u/(1+u)+\beta[1-(1+u)^{-2}]\).
Also \(D(1/2)\ge S/12\). Since \(T<\sqrt S/2\), the tails outside \([-T,T]\) obey
\[
 \int_{z\notin[-T,T]}e^{-D(z/\sqrt S)}\,dz
 \le\frac{e^{-T^2/2}}T+\frac{3e^{-T^2/3}}{2T}
       +\frac{4e^{-S/12}}{\sqrt S}
 \le7e^{-T^2/3}.                                        \tag{13}
\]
On \(|z|\le1/2\), the bound below gives \(D(z/\sqrt S)\le1/2\), so \(J\ge e^{-1/2}>1/2\). The error in (13) is therefore far below the required relative error.

Use the principal logarithm for the complex extension of \(D\). In the strip
\(|\Re z|\le T+1,\ |\Im z|\le1/16\), one has \(|u|=|z|/\sqrt S<1/4\) and
\[
 |D(u)|\le\frac23\alpha|u|^2+\frac43\beta|u|^2
          =\frac23|z|^2\le81p.                           \tag{14}
\]
Partition \([-T,T]\) into \(128T\) rational intervals of length \(1/64\). About each midpoint use radius \(1/64\), twice the interval halfwidth. By (14), Taylor degree \(512p\) gives total analytic quadrature error at most
\(2T e^{81p}2^{-512p}<2^{-b-12}\).
The number of panels is \(O(\sqrt p)\); neither it nor the degree grows numerically with \(\nu\) or \(\xi\).

The coefficients can be acquired by finite arithmetic. Expand \(D((c+w)/\sqrt S)\) in \(w\) at each rational midpoint \(c\), then exponentiate the truncated series. Apart from its constant logarithm, the coefficients lie in a fixed-degree algebraic field. Their heights and the recurrence guard bits are polynomial in \(p,\log(\nu+1),\operatorname{bits}\xi\); the Cauchy bound (14) independently bounds the normalized Taylor coefficients by \(e^{81p}64^j\). Compute \(\log(1+c/\sqrt S)\) with enough absolute guard bits to permit its multiplication by \(\alpha\), or use its convergent local series. In either case the extra precision is logarithmic in \(\alpha+1\). Approximate all algebraic quantities by certified intervals, refine until the polynomial coefficient and integrated-sum errors are below \(2^{-b-12}\), and integrate exactly rounded rational coefficients. Fixed algebraic degree and the displayed coefficient bounds give a polynomial a priori precision cap. Thus \(J\), and then \(\log J\) since \(J>1/2\), are acquired at absolute error \(2^{-b-O(1)}\).

If \(S<4096p\), use the absolute theorem instead. Put \(u_0=\max(\nu,\sqrt\xi)\le S+1\). On the unit interval \([u_0,u_0+1]\), one has \(g^{\nu-1}/(\nu-1)!\ge1\) and \(g+\xi/g\le2u_0+1\). Consequently
\[
 H_\nu(\xi)\ge e^{-2u_0-1}\ge e^{-8192p-3}.               \tag{15}
\]
An absolute request of \(32768p\) bits therefore gives relative error much smaller than \(2^{-b}\), at polynomial cost. This includes arbitrarily small positive \(\xi\) when \(\nu=1\).

## 4. Logarithmic normalization and written output size

The only special-function normalization in (11) is \(\log\Gamma(\nu)\). It is not an oracle: [DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1) gives the positive-real Stirling expansion, and [the remainder statement in 5.11(ii)](https://dlmf.nist.gov/5.11#ii) bounds its remainder by the first omitted term. At requested absolute precision \(2^{-q}\), take \(r=q+10\). If \(\nu<16r\), compute the exact factorial and its logarithm. Otherwise retain terms up to index \(r-1\). The elementary Bernoulli bound \(|B_{2r}|\le4(2r)!/(2\pi)^{2r}\) makes the first omitted term at \(\nu\ge16r\) smaller than \(64r\,2^{-6r}<2^{-q}\). Bernoulli coefficients have polynomial bit size and can be acquired by their rational recurrence. All other logarithms and exponentials in (11) have ordinary convergent-series algorithms with range reduction.

Compute each term of (11) to absolute error \(2^{-b-O(1)}\); multiplication by \(\nu\) requires only \(O(\log(\nu+1))\) additional fractional bits. The potentially large terms in (11) are subtracted only after these absolute guards have been supplied. Their integer parts have polynomially many bits. In fact (15)'s interval argument is valid for every \(\nu,\xi\), and proves
\[
 0\ge\log H_\nu(\xi)\ge-2\max(\nu,\sqrt\xi)-1.            \tag{16}
\]
Therefore the written size of a binary scientific exponent is \(O(\log(\nu+1)+\operatorname{bits}\xi)\). From a sufficiently accurate rational approximation \(\widehat\ell\) to \(\log H\), set \(e=\lfloor\widehat\ell/\log2\rfloor\) using a computed approximation of the quotient, and evaluate a rational mantissa approximating \(\exp(\widehat\ell-e\log2)\). Exact classification at a binary-power boundary is unnecessary: either neighboring exponent gives a valid compact answer after the mantissa is adjusted. Rounding the mantissa with a constant number of extra bits yields \(\widehat H=m2^e\) with \(|\widehat H/H-1|\le2^{-b}\). Multiplications by \(e\) charge \(O(\log(|e|+1))\) guard bits, still polynomial in the original input.

The absolute theorem is enough for normalized radial terms in a supplied finite Bessel or Gamma expansion. The relative theorem prices an individual positive radial value even if it is extremely small. Neither theorem shortens an independently numerical outer coefficient inventory or supplies an all-input factorization procedure.
