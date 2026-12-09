# Complete unit traces and the canonical product carry

A complete rational trace on the units modulo a power of three has a cheap low-precision evaluation. In fact it collapses to two residue values. This is a genuine arithmetic operation, but it does not acquire the canonical product carry needed by a sharply concentrated reciprocal filter. The trace identity and this simplification were proposed in the current root discussion. This note also corrects the tempting inference that fine real Fourier moments automatically give exact rational or 3-adic moments.

## A two-value trace identity

Write \(\mathbb Z_{(3)}=\{a/b:a,b\in\mathbb Z,\ 3\nmid b\}\). Let
\[
 F(X)=P(X)/Q(X),\qquad P,Q\in\mathbb Z_{(3)}[X,X^{-1}],
 \qquad Q(1),Q(-1)\not\equiv0\pmod3.                              \tag{1}
\]
Thus every unit value is defined and 3-adically integral. Coefficient integrality is part of the hypothesis; merely taking integer values is not a substitute for it. For every integer \(m\ge1\),
\[
 \boxed{\ \sum_{\substack{1\le x<3^m\\3\nmid x}}F(x)
       \equiv3^{m-1}\bigl(F(1)+F(-1)\bigr)\pmod{3^m}.\ }           \tag{2}
\]
There is no degree restriction in this identity.

To prove it, put \(h=3^{m-1}\). At a unit integer \(a\), the expansion of each Laurent monomial in \(a+h t\) has integral 3-adic coefficients. Expanding the inverse of the unit denominator has the same property. Consequently, for \(m\ge2\),
\[
 F(a+h t)\equiv F(a)+h t F'(a)\pmod{3^m},\qquad t=0,1,2,          \tag{3}
\]
since \(2(m-1)\ge m\). Also \(F'(a)\in\mathbb Z_{(3)}\). Summing over the three lifts gives \(3F(a)\), because \(0+1+2=3\). This includes \(m=2\): the quadratic remainder is divisible by \(3^2\), and the summed linear term is too. If \(S_m\) denotes the left side of (2), then \(S_m\equiv3S_{m-1}\pmod{3^m}\). At \(m=1\), \(F(2)\equiv F(-1)\pmod3\). Induction proves (2).

The algorithm evaluates only \(F(1)+F(-1)\pmod3\). The two denominator checks in (1) are effective. For a written Laurent coefficient list, reduce each rational coefficient modulo three; binary monomial exponents require only their parity at \(\pm1\). The ordinary output residue modulo \(3^m\) is then acquired with bit work polynomial in \(m\) and the written input lengths. Large numerical degree by itself causes no loop. For \(k<m\), the same trace is zero modulo \(3^k\); for \(k=m\), only its highest ternary digit may be nonzero. This does not describe an average divided by \(3^{m-1}\) to additional precision.

The modulus in (2) cannot simply be increased. For example, elementary power summation gives
\[
 \sum_{x\in U(3^m)}x^2=2\cdot3^{3m-2}-3^{m-1}.
\]
Its difference from \(3^{m-1}(1^2+(-1)^2)\) has valuation exactly \(m\), including \(m=1\). Some particular higher-precision traces remain easy; this example only limits formula (2).

## Application to the complete canonical inverse graph

Let \(M=3^m\), \((N,3)=1\), and let \(y_x\in\{1,\ldots,M-1\}\) be the canonical unit with \(xy_x\equiv N\pmod M\). Supply a rational Laurent function \(G(X,Y)\) with coefficients in \(\mathbb Z_{(3)}\), whose displayed denominator is a unit at \((1,N)\) and \((-1,-N)\) modulo three. Its denominator is therefore a unit on the entire graph. Since
\(y_x\equiv N/x\pmod{3^m}\), congruence preservation gives
\[
 \sum_{x\in U(M)}G(x,y_x)
  \equiv3^{m-1}\bigl(G(1,N)+G(-1,-N)\bigr)\pmod{3^m}.             \tag{4}
\]
The right side again needs only the two values modulo three. The substitution is an identity of residues, not a claim that the canonical integer \(y_x\) equals the rational number \(N/x\).

For higher precision the actual integer carry
\[
                    xy_x-N=M\ell_x                               \tag{5}
\]
remains. A sharp regularized filter distinguishes \(\ell_x=0\) from nonzero values. Equation (4) does not supply that distinction. An arbitrary canonical interval restriction on either operand need not retain the three lifts used in (3) as a complete fiber. Neither clipping nor a trace above the existing product-guard precision is included in this operation.

There is a related formal inversion identity. If \(D_x\) is a 3-adic unit at every word, then
\[
 D_x^{-1}\equiv D_x\sum_{j=0}^{k-1}(1-D_x^2)^j\pmod{3^k}.        \tag{6}
\]
Its degree is \(2k-1\), and it would reduce a rational trace modulo \(3^k\) to exact polynomial traces. On the complete graph at \(k\le m\), (4) is stronger and already prices the answer. On a clipped graph or at higher carry precision, (6) does not itself acquire those exact polynomial traces. A choice of a regularizing numerator with high 3-adic valuation can instead create nonunit denominator branches. Applying a unit inverse series there is invalid; separating those branches retains a refined physical product congruence. No all-input factoring operation follows from (4) or (6).

## Why fine real moments do not automatically give this missing exact source

The [full-residue polynomial compiler](polynomial-operations-on-full-residue-profiles.md) supplies absolute real or complex approximations, using the [compact-window Fourier source](../fine-balanced-windows-on-the-modular-product-graph.md). Exact rational reconstruction requires its own precision and fixed-observable invoice.

For a fixed piecewise-polynomial gate with matching normal jets through order \(p-1\), let \(A\) be its bounding-rectangle area, \(B\) a supremum bound and \(T\ge1\) the source's derivative-frequency scale. At a cutoff \(F_0\ge2T\), that proof gives an absolute Fourier tail bounded by
\[
             C A B T^2(T/F_0)^{p-1}.                              \tag{7}
\]
The complete modular-product sum has the extra normalization bound \(|\operatorname{Kl}_M|/M^2\le1/M\). If a known common denominator of the rational answer is \(D\), rounding \(D\) times the approximation to an integer requires absolute error less than \(1/(2D)\). Allocating a fixed fraction to (7) leads to the sufficient cutoff invoice
\[
 F_0\ \ge\ 2T\max\!\left(1,
            (C' D A B T^2/M)^{1/(p-1)}\right).                    \tag{8}
\]
The retained-integral precision must also pay \(\log D\). Formula (8) is the price of this certified Fourier-tail route, not a lower bound on other exact summation algorithms or on the actual discarded tail.

For example, take integers \(h,s\ge2\), a dyadic width \(W=2^h\asymp M\), and the compact tensor gate built from
\(g(x)=[4x(W-x)/W^2]^s\) on \([0,W]\), with zero outside. Its seam order permits \(p=s\), its degree is \(2s\), and its real supremum is one. A written common denominator of \(g(x)g(y)\) on integer sites is \(D=2^{(4h-4)s}\); here \(A=W^2\) and \(T=O(s^2)\). Hence \(\log D=\Theta(s\log M)\). Substitution in (8) leaves a numerical power of \(M\), even when \(s\) is increased. It is not an \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) invoice at \(M\asymp\sqrt N\). The rational answer may have extra cancellation in its denominator, but no such cancellation is provided by the common-denominator reconstruction argument.

Multiplying the gate by its denominator makes its values integral, but raises the supremum bound by the same factor. The product \(DB\) in (8) is unchanged. Taking polynomial expressions in rational gate profiles can raise the common-denominator height further. Increasing the seam order while assuming that height stays fixed would be circular. A flat analytic gate avoids changing the observable with precision, but does not supply an exact rational output denominator.

Thus the acquired complete low-precision trace collapses to two unit classes. The possible routes through a canonical carry, nonunit denominator branches, or independently exact clipped moments remain separate arithmetic tasks. No general complexity lower bound is asserted, and the all-input \(L[1/4,O(1)]\) target is not achieved.
