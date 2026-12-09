# A primitive Gaussian sampler in thinner norm intervals

Fix \(0<\eta<1/6\). Let \(V,J\) be positive integers, with \(V\) sufficiently large in terms of \(\eta\), and suppose
\[
                      V^{1/3+\eta}\le J\le V.
\tag{1}
\]
There is an explicitly recognizable subset \(\mathcal W_*\) of primitive odd Gaussian integers with norms in \((V,V+J]\), of size \(\gg_\eta J\), which can be sampled exactly uniformly in expected polynomial work in \(\log V\). Given a fixed primitive Gaussian integer \(\alpha_0\) of odd norm \(s\) and the prime factors of \(s\), this gives a sampler for primitive values \(\alpha_0 z^2\) with \(V<\operatorname{Nm}(z)\le V+J\), together with the generator \(z\). The latter sampler is exactly uniform on a specified image set and has expected polynomial work in the written input. The image and the selected set are described below.

## 1. Divisor incidence in a short interval

Write \(T_D\) for the number of incidences between Gaussian points of norm in \((V,V+J]\) and integers \(d>D\) dividing both their coordinates. This count includes multiplicity in \(d\). Each such point divided by \(d\) has integer norm \(u\), and the corresponding pair \((d,u)\) satisfies \(V<d^2u\le V+J\). The weight of a pair is \(r_2(u)\ll_\epsilon V^\epsilon\) for every fixed \(\epsilon>0\), using \(r_2(u)\le4\tau(u)\) and the classical divisor bound. For \(D<d\le V^{1/3}\) the count of pairs is \(O(J/D+V^{1/3})\), by summing \(J/d^2+1\). For larger \(d\) switch the order of summation. Then \(u\le2V^{1/3}\), and for each \(u\) the admissible \(d\) lie in a real interval of width at most \(J/(2\sqrt{Vu})\). Summing this width plus one gives \(O(J/V^{1/3}+V^{1/3})\). Thus, for \(1\le D\le V^{1/3}\),
\[
             T_D\ll_\epsilon V^\epsilon(J/D+V^{1/3}).
\tag{2}
\]
In what follows take \(D=\lfloor V^{\eta/16}\rfloor\) and \(\epsilon=\eta/32\), so \(T_D=o_\eta(J)\) uniformly in (1). Neither this truncation nor its inner divisor census is executed by the sampler.

For comparison, the entire annulus contains \(4J/\pi+o_\eta(J)\) primitive odd points. If \(C(u)\) counts all planar integer points of norm at most \(u\), the odd count is \(C(u)-C(u/2)\), via multiplication by \(1+i\) on the even lattice. The classical circle estimate is \(C(u)=\pi u+O(u^{1/3})\). Apply odd-divisor Möbius inversion through \(D\) and (2) to the error. The small-divisor geometric error is \(O(V^{1/3}D^{1/3})=o_\eta(J)\), and the main term is \((\pi J/2)\prod_{p>2}(1-p^{-2})=4J/\pi\). This count alone permits an elementary rejection sampler paying \(\max(1,\sqrt V/J)\) times polynomial bit work. The next sections construct a different sampler whose expected work has no such factor. [Classical circle estimate, Sierpiński's theorem](https://www.math.lmu.de/~nam/Harmonic2023_Notes.pdf#page=6)

## 2. Short transverse sections

Use the integers \(R=\lfloor\sqrt V\rfloor\), \(L=\lfloor\sqrt J/64\rfloor\), and set \(W=J/R\), \(A=LW\). Partition as much as possible of \([\lceil R/4\rceil,\lfloor R/2\rfloor]\) into complete adjacent sections of length \(L\), with integer left endpoints \(a_j=\lceil R/4\rceil+jL\), \(0\le j<K\). Here \(K\asymp R/L\), \(KA\asymp J\), and \(A\gg V^{3\eta/2}\). Integer square roots suffice for the definitions of \(R,L\).

Put \(f(x)=\sqrt{V-x^2}\). For each section use rational approximations \(c_j,t_j\) to \(f(a_j),f'(a_j)\) with respective errors at most \(W/1024,L/(32R)\). Fix a deterministic dyadic rounding rule meeting these errors. Bisection on square roots and rational arithmetic compute them with \(O(\log V)\)-bit precision, per requested index. Normalize coordinates by
\[
 \mathcal T_j(x,y)=\left(\frac{x-a_j}{L},
                       \frac{y-c_j-t_j(x-a_j)}{W}\right).
\]
The rectangle \(\Omega=[1/4,3/4]\times[1/32,1/16]\) in these coordinates lies inside the first quadrant portion of the norm annulus \(V<x^2+y^2<V+J\) with \(x<y\). In fact \(|f''(x)|\le2/R\) on the positive sections. Because \(L^2\le J/4096\), the total error in the affine approximation to \(f\) on a section is at most \(W/64\). The difference between the upper and lower radial endpoints at fixed \(x\), namely \(\sqrt{V+J-x^2}-f(x)\), is at least \(W/6\), by rationalizing the difference and using \(J\le V\). These bounds put the entire rectangle strictly between the two curves. The rectangles from different sections have disjoint inverse images.

The image of the integer lattice under \(\mathcal T_j\) is a translate of
\[
     \Lambda_j=\{(q/L,(p-t_jq)/W):q,p\in\mathbb Z\},
                       \qquad \det\Lambda_j=1/A.
\]
Take \(M=\lfloor A^{1/8}\rfloor\), eventually greater than one. Call a section good when the Euclidean shortest nonzero vector of \(\Lambda_j\) has length at least \(M/A\). This is an exact rational squared-length comparison following two-dimensional Lagrange–Gauss reduction. Clearing a common denominator in the two basis vectors gives integer coordinates of polynomial bit length. The reduction, basis and membership tests therefore cost polynomial bit work for a requested section. [Galbraith, Lagrange–Gauss reduction and its bit cost, §17.1](https://www.math.auckland.ac.nz/~sgal018/crypto-book/ch17.pdf#page=3)

All but \(O(KM^2/A)\) sections are good. To see this, a short vector in a bad section has, after changing its sign, \(1\le q\le M/W\) and \(|p-t_jq|\le M/L\). The case \(q=0\) is impossible because \(M<L\), which follows uniformly for large \(V\) from \(A\asymp J^{3/2}/R\), \(L\asymp\sqrt J\), and (1). If \(M/W<1\) there are no bad sections. Otherwise, for each \(q\) there are \(O(q)\) possibilities for \(p\), since the slopes stay bounded. The slopes are monotone and separated by \(\gg L/R\), since \(|f''|\ge1/\sqrt V\) and the two rounding errors together are at most \(L/(16R)\). Thus for each \((q,p)\) there are \(O(1+(M/L)/(q L/R))\) possible section indices. Summing over \(q\le M/W\) shows the bad fraction is
\[
 O\left(\frac{(M/W)^2}{K}+\frac{M^2}{LW}\right)=O(M^2/A).
\]
The last equality uses \(K\asymp R/L\) and \(L^2\asymp J\). No list of good section indices is generated.

## 3. Primitive odd points and exact sampling in good sections

For a good section, the Gauss basis lengths \(\ell_1\le\ell_2\) satisfy \(\ell_1\ge M/A\). Their angle has sine at least \(\sqrt3/2\), so \(\ell_2\le2/(\sqrt3 M)\). A fundamental cell therefore has diameter \(O(1/M)\) in normalized coordinates. For a translate of \(d\Lambda_j\), counting cells by their intersection with \(\partial\Omega\) gives
\[
 \#\{(u+d\Lambda_j)\cap\Omega\}
 =\frac{A|\Omega|}{d^2}+O\left(\frac{A}{dM}+\frac{A}{M^2}\right)
\tag{3}
\]
for every translation \(u\). Indeed the discrepancy in area is bounded by the area of an \(O(d/M)\) neighborhood of the boundary, of order \(d/M+(d/M)^2\), and the cell area is \(d^2/A\).

For odd \(d\), the original integer points with both coordinates divisible by \(d\) and opposite parity are two translates of the lattice \((2d)\mathbb Z^2\). Their image is two translates of \((2d)\Lambda_j\). The main term for them in (3) is \(A|\Omega|/(2d^2)\), with the same error up to constants. Truncated odd-divisor Möbius inversion through \(D\) gives the main term \(4A|\Omega|/\pi^2\) per good section with total section error
\[
 O\left(A/D+A\log(2D)/M+AD/M^2\right).
\]
Here \(M\gg V^{3\eta/16}\) and \(D\asymp V^{\eta/16}\), so this is \(o_\eta(A)\). The error from the omitted divisors, over the disjoint sections together, is bounded by (2). Since \(M^2/A=o(1)\), there are \((1-o(1))K\) good sections, and thus \(\gg_\eta J\) primitive odd points in their rectangles. Define \(\mathcal W_*\) as those points in original coordinates, together with all their rotations and reflections. The eight images of each such point are distinct, with one representative having \(0<x<y\). Membership is tested by moving to that representative, calculating its unique containing section index by division, testing goodness, checking \(\mathcal T_j(x,y)\in\Omega\), and testing integer gcd and parity. Points on the axes or diagonals are excluded.

To sample, choose a uniform section index from the \(K\) possibilities. Reject a bad section. For a good section, pull back the four corners of \(\Omega\) to coefficient coordinates in the translated Gauss basis, and take the enclosing exact integer coefficient box. The two side lengths before rounding are at most \(2/\ell_1,2/\ell_2\), since \(\Omega\) has diameter less than one and the angle sine is at least \(\sqrt3/2\). With \(\ell_2\le2\), the number of integer sites in this box is at most \(16/(\ell_1\ell_2)\le16A\). Use a common integer cap \(C_A=\lceil32A\rceil\). Draw a uniform integer in \([0,C_A-1]\), reject if its index exceeds the box, and otherwise use the indexed coefficient pair. Reject points outside \(\Omega\), or whose original coordinates fail the gcd or parity test. Each eligible positive point has probability \(1/(KC_A)\) per proposal, since it has exactly one section and coefficient pair. Reflection and rotation then give the exact uniform law on \(\mathcal W_*\). Acceptance is bounded below by a positive constant since \(KC_A=O(J)\). Each proposal costs polynomial bit work in \(\log V\), including rejected sections. The method calculates only the sampled section and does not enumerate the \(K\) possibilities.

## 4. Square factors, with exact image weighting

For each \(p\mid s\), obtain the Gaussian prime \(\pi_p\mid\alpha_0\) by the Gaussian gcd with \(p\). From uniform \(w\in\mathcal W_*\), replace the full \(\overline{\pi_p}\)-power by the same \(\pi_p\)-power, retaining the norm and keeping \(\alpha_0\) fixed. Call the result \(z\). The preceding [annular square-completion proof](gaussian-annular-square-completion-2026-12-04.md) verifies that this gives primitive \(\alpha_0 z^2\). The possible inverse choices for \(z\) are exactly the two orientations at each of the \(j(v)=\#\{p:p\mid s,\ p\mid v\}\) shared primes, where \(v=\operatorname{Nm}(z)\). To count the actual preimages in \(\mathcal W_*\), test every such candidate against the membership rule above. Let \(m(z)\) be the count. It is positive on proposals, and \(m(z)\le 2^{j(v)}\). Retain the proposal with probability \(1/m(z)\). The output is uniform on the reorientation image of \(\mathcal W_*\), by equal raw masses \(1/|\mathcal W_*|\). That image is stable under negation, since \(\mathcal W_*\) is and reorientation commutes with sign. Thus squaring gives an exactly uniform law on the corresponding values \(\alpha_0 z^2\) and returns a written generator \(z\).

The complete inverse enumeration remains inexpensive in expectation. The Shiu bound and divisor estimate in the earlier proof give
\[
 \mathbb E_{w\in\mathcal W_*} 2^{j(\operatorname{Nm}w)}
  \le \frac{4\sum_{V<v\le V+J}\tau_4(v)}{|\mathcal W_*|}
  \ll_\eta (\log V)^3.
\]
They apply here since (1) gives a fixed power width greater than \(V^{1/3}\). Preparation of the Gaussian orientations and detection of the shared factors use only the supplied prime list. The expected work per proposal is polynomial, including all inverse trials. Moreover \(\mathbb E(1/m(z))\ge 1/\mathbb E(2^{j(v)})\), by Cauchy–Schwarz. For fresh trials the mean total work is the mean full trial work divided by this acceptance, even with dependence between cost and acceptance within a trial. This proves the claimed polynomial expected cost.

## 5. Interval scale and scope

For a requested ordinary integer interval \((X,X+H]\) use \(V=\lfloor\sqrt{X/s}\rfloor\) and \(V+J=\lfloor\sqrt{(X+H)/s}\rfloor\). A sufficient condition for (1), for sufficiently large \(V\), is
\[
              8X^{2/3+\eta/2}s^{1/3-\eta/2}\le H\le X.
\]
The real multiplier width is at least \(H/(3\sqrt{Xs})\), and taking floors loses at most one. The lower bound on \(H\) gives \(J\ge V^{1/3+\eta}\), and the upper bound gives \(V+J\le2V\) for \(V\ge3\). The Gaussian element has norm in the requested integer interval and has the explicit principal square generator. The large-subset element law is uniform on its defined image. The norm fibers can have unequal sizes.

This changes the acquisition cost and the interval-width condition for ordinary Gaussian square completions. It does not establish a lower bound for the joint event required by the factoring menu, which combines a useful endpoint, the full root fiber, and a nonempty matching catalogue. [Actual quarter-scale menu and joint mass](variable-gap-positive-word-menu-2026-12-04/README.md)
