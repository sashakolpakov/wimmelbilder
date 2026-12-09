# Consecutive quotient readings by quadratic phase blocks

Let \(N,A\ge1\) be integers, let \(1\le H\le2N\) be rational, and put \(J=N/H\). For a rational spatial mark \(z\), write \(e(x)=\exp(2\pi i x)\) and define
\[
 W_H(h)=\big((h/H)^{-1/2}+(h/H)^{1/2}\big)
              \exp[-\pi(h/H+H/h)],\qquad
 R_a(z)=\sum_{h=1}^{\infty}W_H(h)e(hz+aN/h).
\]
For \(b\ge1\), a deterministic absolute error bound of \(2^{-b}\) costs
\[
 \big(1+J+(AJ)^{1/3}\big)
 \operatorname{poly}\big(b,\log(2NA),\operatorname{bits}(H),
                                    \operatorname{bits}(z)\big)
 \tag{1}
\]
bit operations for each of the two averages below.
\[
 \frac1A\sum_{a=1}^{A}R_a(z),\qquad
 \frac1{A^2}\sum_{|a|<A}(A-|a|)R_a(z).
 \tag{2}
\]
The second average gives weight one when \(h\mid N\). Both formulas include the contribution of every positive \(h\). For example, when \(H\asymp N^{3/4}\) and \(A\asymp N^{1/2}\), the work in (1) is \(N^{1/4}\) times a polynomial in the input and precision bit lengths.

## The quotients and their poles

At \(u=N/h\) the two multipliers of \(W_H(h)e(hz)\) are bounded in modulus by one. For \(u\notin\mathbb Z\) they are respectively
\[
 \frac{e((A+1)u)-e(u)}{A(e(u)-1)},\qquad
 \frac{2-e(Au)-e(-Au)}{A^2(1-e(u))(1-e(-u))}.
 \tag{3}
\]
These identities follow by summing a geometric series and taking its squared modulus for the second average. At integer \(u\) use the original value one.

Take \(L=b+\lceil\log_2(2NA)\rceil+10\) and \(R=C_0 L\) with \(C_0\) a sufficiently large absolute integer. Retain \(H/R\le h\le HR\). Below this interval \(W_H(h)\ll e^{-cR}\), with at most \(H\) terms. Above it, summing the exponential upper tail gives \(O((1+H)e^{-cR})\). The total discarded error is less than \(2^{-b-3}\).

Decompose the retained range into its intersections with \([S,2S)\) for powers of two \(S\ge1\). The nearest integer \(j\) to \(N/h\) is between \(0\) and \(\lceil JR+1\rceil\). For each such positive \(j\), one division of \(N\) by \(j\) finds whether the pole \(h=N/j\) is an integer. Sum \(W_H(h)e(hz)\) once at each such retained pole. This costs \(O(1+JR)\) divisions and elementary term evaluations. All endpoints can be assigned to half-open cells, with the final endpoint included when appropriate.

For every other retained integer \(h\),
\[
 \|N/h\|\ge1/h\ge1/(HR).
\]
Use dyadic shells \(\delta\le |N/h-j|\le 2\delta\) on either side of each nearest integer, clipped at \(1/2\), assigning boundary ties once. \(O(\log(2HR))\) shells suffice, including one reaching the smallest possible positive distance. Each shell inside \([S,2S)\) on a given side of \(j\) is an interval. Its rational endpoints are determined by comparing \(N/h\) with these rational cutoffs. This also handles \(j=0\) with no division by zero. Set
\[
 d_\delta=\min(S,\delta S^2/N).
\]
The interval length is \(O(d_\delta)\), by \(|(N/h)'|\ge N/(4S^2)\) there. Split it into a bounded number of intervals of length at most \(c_0d_\delta\) for a small absolute \(c_0\).

For any \(h_0\) in one such interval, the complex disk \(|w-h_0|\le 2c_0d_\delta\) has \(\Re w>0\) and \(|N/w-N/h_0|\le\delta/8\), by the formula for the difference of two reciprocals. Throughout the disk
\[
 |1-e(\pm N/w)|\ge c_1\delta .
\]
Indeed \(|e(x)-1|=2|\sin(\pi x)|\gg\|x\|\) for real \(x\). At a complex argument use \(|\sin(\pi(x+i y))|^2=\sin^2(\pi x)+\sinh^2(\pi y)\) and \(|y|\le\delta/8\). The analytic continuation of \(W_H(w)\) uses the positive-real branch of the square root. It is bounded by \(\exp(O(L))\) in these disks, since \(\Re w,\Re(1/w)>0\) and \(|w|\asymp S\). The amplitudes in (3), after separating their finitely many numerator phases, are therefore bounded by \(\exp(O(L))\) on the disks.

## Contracting the reciprocal phase

The terms of (3) have phases \(e(\phi_v(h))\), where
\[
 \phi_v(h)=zh+vN/h,\qquad v\in\{0,1,A+1,A,-A\}.
\]
On \([S,2S)\) use a second partition into intervals of length at most
\[
 d_{\rm ph}=c_2 S\big(1+(A+1)N/S\big)^{-1/3}.
\]
A dyadic length within a factor two below this value works and can be found by rational cubing comparisons. If \(d_{\rm ph}<1\), process each retained integer in this dyad individually. Its \(O(S+1)\) cost is then \(O(1+((A+1)N/S)^{1/3})\). Otherwise merge the two ordered partitions of the real line. Their numbers of intervals **add**, since each new boundary cuts at most one existing interval. In particular the oscillation price is paid once per dyad, over all quotient shells.

Consider the consecutive integers of a resulting cell, \(h=h_0+i\), \(0\le i\le K\), with \(K\ge1\). Singletons are evaluated directly. Let \(P_2(w)\) be the degree-two Taylor polynomial of \(\phi_v(w)\) at \(h_0\). Its rational coefficients are explicit. On \(|w-h_0|\le2K\),
\[
 \phi_v(w)-P_2(w)=-\frac{vN(w-h_0)^3}{h_0^3w},\qquad
 |\phi_v(w)-P_2(w)|=O(1),
\]
by the second length bound. This disk also satisfies the denominator bounds of the first partition. Multiply the analytic amplitude by \(e(\phi_v-P_2)\). In the scaled variable \(\xi=(w-h_0)/K\) its modulus on \(|\xi|\le2\) is at most \(\exp(C_3 L)\). The Taylor polynomial of degree \(\lceil C_4 L\rceil\) gives error \(O(\exp(C_3 L)2^{-C_4 L})\) on \(0\le\xi\le1\), and each coefficient has modulus at most \(\exp(C_3 L)\). Since the whole retained set has at most \(O(NR)\) integers, the pointwise approximation error can be made to contribute less than \(2^{-b-3}\) altogether.

The coefficients are computable to the needed precision in polynomial bit work per cell. For example, expand \(w=h_0+K\xi\), its reciprocal, its square root, the exponentials, and the reciprocals in (3) as truncated power series. At the constant term of each reciprocal \(1/(1-e(\pm N/w))\), the inverted number has modulus at least \(c_1\delta\ge 1/\operatorname{poly}(NR)\) on any cell containing a retained integer. The shell lower cutoff can be chosen within a factor two of \(1/(HR)\). Use the displayed cubic remainder directly. Real square roots use the positive branch, and the constant rational phases can be reduced modulo one. Coefficient convolution, series inversion, the square-root recurrence and the exponential recurrence through degree \(O(L)\) use a polynomial number of arithmetic operations. For the guard precision, observe that the input series for a reciprocal \(1/w\) has coefficients bounded by \(\exp(O(L))\). An order-\(m\) inverse or exponential coefficient is a sum of products of \(O(m+1)\) such coefficients and reciprocal constant terms, times rational factors of polynomial bit length in \(m\). The finite depth of compositions and \(m=O(L)\) preserve polynomial size and precision bounds, also allowing for the bit length of \(z\).

For each degree \(j'\) we now need
\[
 \sum_{i=0}^K (i/K)^{j'} e(P_2(h_0+i)).
\]
Factor the constant phase and reduce the rational linear and quadratic coefficients modulo one. Hiary's Theorem 1.1 evaluates this normalized moment with an error bounded by a fixed polynomial in \(\nu=(1+j')\log(K/\varepsilon)\) times \(\varepsilon\), with both the operation count and operand bit size polynomial in \(\nu\). This includes \(j'=O(L)\). The \(K=0\) cells were handled directly. Take \(\varepsilon=2^{-C_5 L^2}\), increasing the absolute constant if needed, and evaluate the Taylor coefficients and sums with corresponding guard bits. This pays each coefficient magnitude, all moments, all cells and the final additions at total rounding error less than \(2^{-b-2}\). [Hiary, Theorem 1.1, *Annals of Mathematics*](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

There are \(O(L)\) spatial dyads. The quotient partitions use \(O((1+J)\operatorname{poly}(L))\) intervals altogether. Every used \(S\) is at least \(H/(2R)\), so the phase partitions use \(O((1+(AJ)^{1/3})\operatorname{poly}(L))\) further intervals. Sorting or merging the rational boundaries, rounding endpoints to the enclosed integers, and including or excluding the previously handled poles all fit (1). This proves the price for both banks, including the \(a=0\) term of the second. Direct spatial truncation also gives an \(O((1+H)\operatorname{poly}(L,\operatorname{bits}(H),\operatorname{bits}(z)))\) alternative for very large \(A\). At \(H\asymp J\asymp\sqrt N\), (1) retains its \(J\) term. The computed banks include the nonintegral quotients in (3), whose contribution matters when interpreting them as divisor readings.
