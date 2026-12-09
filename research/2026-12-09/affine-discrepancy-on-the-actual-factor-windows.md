# Affine discrepancy on the actual factor windows

The full-resolution parity algorithm evaluates some dyadic inverse rectangles in time proportional, up to polynomial bit work, to one plus the symmetric difference between one side and a suitable affine image of the other. On the original factor bands, this parameter is always at least a constant times the candidate input length, up to an additive constant. The same conclusion applies to the shorter-side residue restrictions used by the parity receiver. The proofs compare a measured parameter with direct enumeration. They leave open other ways of computing the interval count. [Parity algorithm and allowed affine maps](parity-of-inverse-rectangles-near-multiplicative-translates.md) · [Receiver with shifted rectangles](parity-readings-of-clipped-inverse-graphs.md#one-parity-bit-with-shifted-rectangles)

## Length alone after restricting the smaller factor

Let \(N\) be odd, \(R=2^L>N\) the least power of two exceeding \(N\), \(2\le a\le b\le\lfloor\sqrt N\rfloor\), \(I=[a,b]\), and \(J=[\lceil N/b\rceil,\lfloor N/a\rfloor]\). The receiver restricts \(x\equiv r\bmod m\) for an odd \(m\ge3\) and substitutes \(X=[m^{-1}x]_R\). For \(x=r+mu\), the allowed \(X\)'s form a cyclic consecutive interval. Take any ordinary piece after splitting the wrap, optionally subdivide its input interval further, and retain one matched pair of low-bit cells modulo \(H=2^s\mid R\), \(s\ge1\). For the odd-address query use \(H=2\).

Let \(n\) be the number of possible \(X\)'s in that piece and cell, and \(h\) the number of possible \(y\)'s in the corresponding output cell in \(J\). Write \(w=b-a\). The original \(x\)'s lie in a single class modulo \(mH\), since \(x\equiv mX\bmod H\). The output cell has spacing \(H\). Consequently
\[
 n\le w/(mH)+1,\qquad h\ge (N/a-N/b)/H-1\ge w/H-1 .
\]
The last inequality uses \(ab\le N\). Every bijective reference configuration has discrepancy \(D\ge h-n\). For \(n\ge1\) this gives \(D\ge m(n-1)-1-n\ge2n-4\). Scanning the \(n\) input addresses matches or improves the linear dependence on \(1+D\) for **every piece queried by this receiver**, including input-only subdivisions. A further output restriction changes \(h\).

## The original bands

For odd addresses let \(n=|I_{\rm odd}|\), \(h=|J_{\rm odd}|\), and \(D\) be the minimum discrepancy over globally graph-preserving affine swaps. Then
\[
 n<16(D+1).
\]
Suppose \(n\ge16(D+1)\). Since \(w\ge2(n-1)\) and \(h\ge Nw/(2ab)-1\),
\[
 N/(ab)\le (h+1)/(n-1)\le17/15.
\]
In particular \(b\ge32\) and \(\max I+\max J\le(32/15)\sqrt N<R/8\). Put \(P=R/2\). We have \(h\le n+D\), \(h\ge n-D\), \(n\le\sqrt N/2\). These imply \(D+1<\min(h,P-h)\), \(h-4>3D\), and \((D+1)(n-1)<P\). By the centered-slope estimate, an affine map attaining \(D\) has slope \(+1\) or \(-1\bmod P\). Its offset is a multiple of \(R/8\), so every address in the intersection gives \(y\equiv\pm x\bmod R/8\). The sum bound and positivity force \(y=x\). But \(x\le b\le N/b\le y\), with at most one shared address. This contradicts intersection size at least \(n-D>1\). [Swap classification](parity-of-inverse-rectangles-near-multiplicative-translates.md#affine-maps-that-preserve-the-reciprocal-graph) · [Centered-slope estimate](parity-of-inverse-rectangles-near-multiplicative-translates.md#which-factor-rectangles-this-covers)

## Restricting and rescaling either or both coordinates

More generally, choose odd \(m_1,m_2\ge1\), restrict \(x\equiv r_1\bmod m_1\), \(y\equiv r_2\bmod m_2\), and set \(X=[x/m_1]_R,\ Y=[y/m_2]_R\) by modular inversion. Take unit residue classes \(\gcd(r_i,m_i)=1\), including the vacuous condition at \(m_i=1\). This covers all classes containing a true factor pair when both moduli are coprime to \(N\). The target for the scaled product is \([N/(m_1m_2)]_R\). Split each cyclic interval at its wrap and take one matched pair of low-bit cells modulo \(H=2^s\). Let \(n,h\) be the respective numbers of candidate addresses. Let \(D\) be the minimum symmetric difference over the affine swaps compatible on that entire matched pair of cells. [Whole-cell compatibility test](parity-of-inverse-rectangles-near-multiplicative-translates.md#affine-tests-on-a-supplied-low-bit-cell)

An empty output interval gives \(h=0\) and \(D=n\) immediately. For nonempty \(J\), assume \(2H^2\mid R\) and
\[
 m_1\max J+m_2 b < M_0,\qquad M_0=R/(2H^2).
\]
Then \(n<16(D+1)\). Indeed, if \(n\ge16(D+1)\), the input candidates on that piece have physical spacing \(m_1H\). Thus \(b\ge a+(n-1)m_1H\). The compressed modulus \(P'=R/H\) satisfies \(P'>m_1^2 H(n-1)^2\). Together with \(n-D\le h\le n+D\), this gives \(D+1<\min(h,P'-h)\), \(h-4>3D\), and \((D+1)(n-1)<P'\). The same slope estimate now forces \(g\equiv\pm1\bmod P'\). Whole-cell compatibility forces the affine offset to be divisible by \(M_0\). Since \(M_0\mid P'\), an overlapping address satisfies \(Y\equiv\pm X\bmod M_0\). Returning to physical coordinates yields
\[
 m_1y\equiv\pm m_2x\bmod M_0,\qquad 0<m_1y+m_2x<M_0.
\]
This implies \(m_1y=m_2x\). With \(d=\gcd(m_1,m_2)\), it follows that \(m_1/d\mid x\) and \(m_2/d\mid y\). The respective unit restrictions force \(m_1=m_2\). Hence \(x=y\) and the original tight rectangles permit at most one such point. Scaling and wrap splitting are injective, so the overlap is at most one, contradicting \(n-D>1\).

For dyadic bands \(b<2a\), the physical size condition has a simple interpretation. If \(a>8m_1H^2\) and \(8m_2H^2<\sqrt N\), then \(m_1\max J<N/(8H^2)\) and \(m_2b<N/(8H^2)\). These bounds imply the stated no-wrap condition and \(2H^2\mid R\). When \(m_1,m_2,H\le \exp(O(L^{1/4}(\log(L+2))^{3/4}))\), the second inequality holds for sufficiently large \(N\). In the remaining small bands \(a\le8m_1H^2\), scanning the original \(x\)'s already costs at most \(16m_1H^2\) candidate tests per band.

The positive affine algorithm still handles near-aligned windows on other inputs. For these factor windows, grouping several pieces, cancelling signed terms across them, or changing the representation would need a price for the resulting joint operation. The sibling's explicit window joins charge each written term pair and its exact intersection calculation. [Signed interval joins](../morerumor/PAIRED_STRIDE_STATE.md#counting-a-pair-of-windows)
