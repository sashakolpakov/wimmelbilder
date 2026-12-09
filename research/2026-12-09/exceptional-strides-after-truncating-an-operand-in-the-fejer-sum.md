# Exceptional strides after truncating one operand in the Fejér sum

Let \(P=3^\nu\), \(\nu\ge1\), let \(1\le H\le P\) and \(Y\ge1\) be integers, and use natural logs. For \(\alpha=a/P\), put
\[
 K_H(t)=H^{-1}\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2,\qquad
 R_H(\alpha)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}
                    x^{-10}y^{-2}K_H(xy\alpha).
\]
Let \(S_Y\) retain exactly the terms with \(x\le Y\). Write \(D_Y=R_H-S_Y\) for the nonnegative residual, and let \(\widehat S_Y\) be any downward-rounded result with \(0\le S_Y-\widehat S_Y\le1/2\) at each stride. One can compute such a result with \(O((1+Y)\operatorname{poly}(\log(2P)+\log(2Y)))\) bit work per stride by enclosing the retained row sums. [Downward rounding of the physical reading](adaptive-fejer-evaluation-on-uniform-strides.md#choosing-and-evaluating-the-finite-sum)

Let \(p_Y\) be the fraction of strides for which \(R_H-\widehat S_Y>1\), using either uniform unit strides or the full uniform grid. With \(\log_+u=\max(0,\log u)\), write
\[
 B(H,Y)=\frac{1+\log_+(\sqrt H/Y^5)}{\sqrt H\,Y^4}.
\]
For all \(H\le P\) one has \(p_Y\ll B(H,Y)\). If also \(P\ge H^2\) and \(\sqrt H\ge2048Y^5\), then
\[
                  p_Y\gg\frac{B(H,Y)}{\sqrt{\log(2Y)}}.
\]
Both constants are absolute. The same bounds apply to the error \(D_Y\) of the exact truncation. For growing polylogarithmic \(Y\), the upper and lower bounds identify the fourth power of \(Y\) up to a factor \(O(\sqrt{\log(2Y)})\). The count concerns this particular truncation of the unnormalized physical reading.

## Upper bound by rows

The rounding contract gives \(\{D_Y>1\}\subseteq\{R_H-\widehat S_Y>1\}\subseteq\{D_Y>1/2\}\). Put \(T_{xy}=4x^{-10}y^{-2}K_H(xy\alpha)\). By positivity,
\[
 \mathbf1_{D_Y>1/2}\ \le\
 \sum_{\substack{x>Y,\ y\ge1\\3\nmid xy}}\min(1,2T_{xy}).
\]
It suffices to upper bound the full-grid probability, since restricting to units costs at most \(3/2\). For each admitted pair, multiplication by \(xy\) permutes the grid, and \(K_H\) has grid mean one by orthogonality. The bound \(K_H(t)\le1/(4H\|t\|^2)\) off the integers gives
\[
 \mathbb E\min(1,2T_{xy})\le\frac1P+\frac{4\sqrt2}{x^5 y\sqrt H}.
\]
Indeed the contribution at zero is at most \(1/P\), and for \(\rho=\sqrt2/(x^5y\sqrt H)\) each decreasing grid tail is bounded by \(\int_0^\infty\min(1,\rho^2/u^2)\,du=2\rho\). Also \(\mathbb E(2T_{xy})=8x^{-10}y^{-2}\).

For a fixed \(x\) with \(A=\sqrt H/x^5\ge1\), use the first bound up through \(J=\lfloor A\rfloor\), and the second thereafter. The three contributions are \(J/P\le1/(x^5\sqrt H)\), \(O((1+\log A)/(x^5\sqrt H))\), and \(O(x^{-10}/J)=O(1/(x^5\sqrt H))\). If \(A<1\), summing the second bound directly gives \(O(x^{-10})\le O(1/(x^5\sqrt H))\). Now sum over \(x>Y\) using \(\sum_{x>Y}x^{-5}\le1/(4Y^4)\). This proves the upper bound.

## Distinct rational centers for repeated products

Assume the additional hypotheses of the lower bound. Set \(Z=\lfloor\sqrt H/(512Y^4)\rfloor\ge4Y\). For \(3\nmid n\le Z\) put
\[
 d_n=\#\{x:x\mid n,\ Y<x\le2Y\}.
\]
The coefficient of \(K_H(n\alpha)\) in \(D_Y\) is \(4n^{-2}\sum_{x\mid n,\,x>Y}x^{-8}\), at least \(4d_n/((2Y)^8n^2)\). All these terms have the same kernel. Use every \(n\) with \(d_n>0\) just once.

At each reduced center \(a_0/n\) take a rightward circular arc of length
\[
                 \ell_n=\frac{\sqrt{d_n}}{8(2Y)^4 n^2\sqrt H}.
\]
Two different reduced centers of denominators \(n,l\) are separated on the circle by at least \(1/(nl)\). Here \(d_n\le Y\) and \(n>Y\). Consequently \(nl(\ell_n+\ell_l)\le(n+l)/(8(2Y)^4\sqrt H)<1\). This gives disjointness also at a common denominator and across the seam.

In this arc, \(t=Hn(\alpha-a_0/n)\), measured rightward, traverses an interval of length \(Hn\ell_n\ge4\). In every complete period \(j\le t\le j+1\) retain the middle half. There \(|\sin(\pi Hn\alpha)|\ge1/2\), and \(|\sin(\pi n\alpha)|\le\pi n\ell_n\). The displayed coefficient times the Fejér kernel is at least \(64/\pi^2>6\). All retained sites thus witness absolute error greater than one even before rounding.

Each middle half has length \(P/(2Hn)\ge H/(2Z)>6\) in grid-index units. Any interval of length \(D\ge6\) contains at least \(2D/3-2\ge D/3\) integers prime to three. There are at least \(Hn\ell_n/2\) complete periods. Hence the retained intervals give at least \(P\ell_n/12\) unit strides per center. Summing over the \(\varphi(n)\) centers and dividing even by the full grid size \(P\), the exceptional fraction is at least
\[
 \frac1{96(2Y)^4\sqrt H}
 \sum_{\substack{n\le Z\\3\nmid n}}\frac{\varphi(n)}{n^2}\sqrt{d_n}.
 \tag{1}
\]
[Counting disjoint Fejér witness arcs](exceptional-strides-for-the-positive-fejer-grid-sum.md#disjoint-arcs-containing-unit-strides)

## Controlling the multiplicity of a denominator

Write \(M_j=\sum_{n\le Z,\,3\nmid n}\varphi(n)d_n^j/n^2\) for \(j=1/2,1,2\). The Euler product gives \(\varphi(xy)\ge\varphi(x)\varphi(y)\), including when the two factors share primes. Keeping \(x\in(Y,2Y]\) and \(y\le Z/(2Y)\) in the expansion of \(M_1\) gives
\[
 M_1\ge
 \left(\sum_{\substack{Y<x\le2Y\\3\nmid x}}\frac{\varphi(x)}{x^2}\right)
 \left(\sum_{\substack{y\le Z/(2Y)\\3\nmid y}}\frac{\varphi(y)}{y^2}\right)
 \gg \log(2Z/Y).
\]
For the first factor use \(\varphi(x)/x\ge1-\sum_{p\mid x}1/p\). At least \(2Y/3-1\) integers in the interval are prime to three. The total deduction is at most \(Y\sum_{p\ne3}p^{-2}+\sum_{p\le2Y}1/p\le Y/2+1+\log(2Y)\), since \(1/4+\sum_{n\ge5}n^{-2}\le1/2\). For \(Y\ge256\) the first factor is therefore at least \(1/24\); for \(1\le Y<256\) use any one admissible integer in the interval, contributing at least \(1/(4\cdot256^2)\). For the second factor, the same deduction on \([1,K]\) has no interval-end error and gives \(\sum_{3\nmid y\le K}\varphi(y)/y\ge K/6\) for integer \(K\). Partial summation gives at least \(\frac16\log(K+1)\) with denominators \(y^2\). Take \(K=\lfloor Z/(2Y)\rfloor\); \(Z\ge4Y\) gives the displayed logarithm up to an absolute factor.

For \(M_2\), a pair \(x,x'\in(Y,2Y]\) contributes only at multiples of \([x,x']=\operatorname{lcm}(x,x')\). Bounding \(\varphi(n)/n^2\le1/n\) gives
\[
 M_2\le(1+\log(Z/Y))\sum_{Y<x,x'\le2Y}\frac1{[x,x']}
       \ll \log(2Z/Y)\log(2Y).
\]
Indeed \(1/[x,x']=(x,x')/(xx')\), and the sum of \((x,x')\) over \(x,x'\le2Y\) is \(\sum_{d\le2Y}\varphi(d)\lfloor2Y/d\rfloor^2\le4Y^2\sum_{d\le2Y}1/d\). Hölder gives \(M_1\le M_{1/2}^{2/3}M_2^{1/3}\). Thus the sum in (1) is \(\gg\log(2Z/Y)/\sqrt{\log(2Y)}\). Under \(\sqrt H\ge2048Y^5\), \(\log(2Z/Y)\asymp1+\log(\sqrt H/Y^5)\), proving the claim. The need for a mesh condition is visible at \(H=P\), where every \(K_P(xya/P)\) vanishes on unit strides and the exact residual is zero.
