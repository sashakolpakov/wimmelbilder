# Sampling the Fourier address of labeled windows at doubling strides

Let \(N\ge3\) be odd, \(M=2^t\), \(t\ge1\), and \(D=d_0M\) with \(8\mid D\) and bounded positive integer \(d_0\). Assume \(13D(M-1)<N\). These hypotheses allow a balanced width of order \(\sqrt N\). For the first period-eight pair of masks, \(A\) is supported at multiples of four in \([0,D)\), with \(A(a)=(-1)^{a/4}\). The second arm \(B\) is supported at odd \(b\) in \([5D,13D)\), with \(B(b)=(2/b)\). Write \(F_\epsilon(X)=\sum_a A(a)X^a+\epsilon\sum_b B(b)X^b\) for \(\epsilon=\pm1\). [Single-pair masks](constant-contrast-factor-bit-masks.md)

For **any prescribed signs** there is an exact classical sampler with expected polynomial bit cost in \(\log N\) for addresses \(k\bmod N\) proportional to
\[
  |P_{\boldsymbol\epsilon}(e_N(k))|^2,\qquad
  P_{\boldsymbol\epsilon}(X)=\prod_{i=0}^{t-1} F_{\epsilon_i}(X^{2^i}),
  \qquad e_N(u)=\exp(2\pi i u/N).
\]
The sampler also works for the sum of these unnormalized powers over all strings accepted by a given deterministic finite automaton reading \(\epsilon_0,\ldots,\epsilon_{t-1}\) in order. Work is polynomial in the number of states and the transition description. An empty language at length \(t\) is detected.

## Canceling the denominator exactly

With \(Y\) an indeterminate and \(W=Y^D\), the signs of \(B\) at residues \(1,3,5,7\) are \(+,-,-,+\). The two finite geometric sums give
\[
 F_\epsilon(Y)=\frac{N_\epsilon(Y,W)}{1+Y^4},\qquad
 N_\epsilon(Y,W)=(1-W)+\epsilon W^5Y(1-Y^2)(1-W^8).
\]
The numerator is \((1-W)G_\epsilon(Y,W)\), where
\[
          G_\epsilon=1+\epsilon W^5Y(1-Y^2)(1+W+\cdots+W^7).
\]
The product of all tap denominators is \((1-X^{4M})/(1-X^4)\). Put \(g=\gcd(4M,D)\), choose \(i_0=\log_2(4M/g)\), and let \(L=D/g\). Because \(8\mid D\), \(0\le i_0<t\). Since \(M\mid D\), \(L\le d_0\). In tap \(i_0\), the factor \(1-X^{2^{i_0}D}\) divided by \(1-X^{4M}\) is exactly \(\sum_{h=0}^{L-1}X^{4Mh}\). We obtain \(P_{\boldsymbol\epsilon}\) by multiplying

- the common factor \((1-X^4)\sum_{h=0}^{L-1}X^{4Mh}\),
- the sparse factors \(N_{\epsilon_i}(Y,W)\) at all ordinary positions,
- the sparse factor \(G_{\epsilon_i}(Y,W)\) at \(i=i_0\),

with \((Y,W)=(X^{2^i},X^{D2^i})\) at position \(i\). This is a polynomial identity, including at \(X=1\). Every tap atom \(Y^u W^v\) has \(0\le u\le3,\ 0\le v\le13\) and integer coefficient \(+1\) or \(-1\). There are at most 17 atoms per tap.

## A prefix computation with two bounded carries

In the squared amplitude choose an ordered pair of monomials at each tap, multiplying their signed coefficients. For an automaton choose **one** sign for both monomials, advance its state once, and retain accepting final states. The common factor contributes \(O(d_0^2)\) choices of an ordered pair, giving constants \(U_*\in\{0,4,-4\}\) and \(V_*=4(h-h')\), together with a sign. The frequency difference of a path has the form
\[
 d=U+MV,\quad
 U=U_*+\sum_{i<t}2^i(u_i-u'_i),\qquad
 V=V_*+d_0\sum_{i<t}2^i(v_i-v'_i).
\]
The two coordinates are correlated through the monomial pair and the sign. The following computation preserves that correlation.

To impose \(d\le b\), write \(b=MQ+r\), \(0\le r<M\). Enumerate \(f=\lfloor U/M\rfloor\); there are only constantly many possibilities since \(|U|\le3(M-1)+4\). For each \(f\) take the disjoint union of two rectangles:
\[
 \begin{array}{ll}
 Mf\le U<M(f+1), & V\le Q-f-1,\\
 Mf\le U\le Mf+r, & V=Q-f .
 \end{array}
\]
Rectangle sums reduce by endpoint subtraction to two simultaneous upper bounds. For the \(U\) comparison, subtract \(U_*\) from its threshold and write the result as \(MT_{\rm hi}+\sum_{i<t}2^i\tau_i\) with binary digits. Starting at \(c=0\), update \(c\gets\lfloor(c+\tau_i-u_i+u'_i)/2\rfloor\) at each position and require \(T_{\rm hi}+c\ge0\) at the end. The same rule for \(V\) uses the high-coordinate increments \(d_0(v_i-v'_i)\). Both carries are bounded in terms of \(d_0\), even for negative thresholds or signed digits. The state consists of the two carries and the optional automaton state.

The same transitions sum \(e_N(sd)d^j\) times path weights on any interval of \(d\), for all \(0\le j\le J\). A transition of difference \(\Delta=2^i[(u_i-u_i')+Md_0(v_i-v_i')]\) multiplies by \(e_N(s\Delta)\) and applies the binomial expansion of \((d_{\rm old}+\Delta)^j\). Initialize with \(d_{\rm old}=U_*+MV_*\). The unsigned path count is at most \(O(d_0^2)(2\cdot17^2)^t\), including all sign strings. The bit lengths for absolute-error arithmetic are polynomial in \(t,J,\log N\) and the precision, by this path bound and the \(O(d_0M^2)\) bound on partial differences.

## From moments to an exact draw

The spatial degree is \((13D-1)(M-1)<N\), so the differences fit in \((-N,N)\). For the address prefix \(0\le k\le z\), a path with \(d=0\) contributes \(z+1\) times its sign; otherwise the multiplier is \((1-e_N((z+1)d))/(1-e_N(d))\). Count \(d=0\) exactly. On the other cells use the [dyadic Taylor approximation and inverse-CDF proof](digit-mask-frequency-prefixes.md). In detail, divide distances to the nearest multiple of \(N\) into intervals \([l,u]\subset[1,(N-1)/2]\), \(u\le2l\), keeping the two sides separate. The reciprocal has a degree-\(J\) Taylor error at most \(C(N/l)(2/3)^J\) on each cell. Here \(J=O(b+t+\log N)\) suffices for prefix error \(2^{-b}\) because the logarithm of the total unsigned path count is \(O(t+\log(d_0+1))\). The polynomial terms use the interval moments above at frequencies \(s=0,z+1\). Certified evaluations and summation with polynomially many guard bits give the stated absolute accuracy.

For a nonempty family the full-grid mass is at least \(N\) by integer Parseval: each original polynomial has constant term one and degree less than \(N\). A lazy uniform real compared to normalized prefix sums therefore gives an exact sample in expected polynomial time; \(O(N2^{-b})\) bounds the probability of lying within \(2^{-b}\) of any address boundary. If a joint label and address are required, first draw the string by successive comparisons of full-grid masses with the sign prefix fixed, then draw its address. Each nonzero prefix mass is again at least \(N\).

Taking the two constant strings gives an exact sampler for an all-equal label filter on this **fixed doubling tape**. Its proper-divisor probability is the actual mass at addresses with \(1<\gcd(k,N)<N\). The separate posterior calculation averages fresh independent dilations at each tap before normalization and does not give that mass on the doubling tape. [Independent-dilation calculation](repeated-labeled-fourier-scans.md)
