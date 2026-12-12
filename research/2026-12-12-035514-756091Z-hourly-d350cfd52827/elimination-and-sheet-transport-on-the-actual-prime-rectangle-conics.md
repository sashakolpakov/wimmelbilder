# Elimination and sheet transport on the actual prime-rectangle conics

Local discussion result. The six-prime rectangle source acquires genuine coefficients and ordinary conic points. The statements here identify what several inexpensive comparisons do with those actual points. They do not assert that every possible reader is covered.

Let N be odd and nonsquare. In each rectangle channel one has coprime positive A,B, coprime to N, and a written positive k satisfying

\[
 B-A=Nk^2.
\]

For the two edge channels k=2v; for the crossed channel k=4sv. The source supplies a rational point on A x^2-B y^2=epsilon z^2, epsilon in {1,-1}. Clearing denominators and computing coordinate/content gcds are polynomial in the written size. Every nonzero nonunit denominator is tested before inversion.

## Exact transport from an ordinary point

Put E=Ax-By and D=x-y. Direct expansion gives

\[
 E^2-AB D^2=(A-B)(Ax^2-By^2)
              =-\epsilon N(kz)^2.
\]

If z is a unit modulo N, then

\[
 A(x-y)(x+y)=\epsilon z^2\pmod N.
\]

Both x-y and x+y are therefore native units, at every prime power. Moreover E=AD modulo N. The native root of AB furnished by E/D is exactly A, the already supplied root coming from B=A modulo N. This holds for every ordinary point with z a unit, irrespective of its height or how the solver chose it. A nonunit z is an ordinary coordinate gcd event, which should be tested directly. The norm-composition identity does not add an independent sign on the remaining outcomes.

More generally, combine A x^2-B y^2=z^2 with A u^2-B v^2=delta N w^2 and native-unit z,v. Write X=u/v modulo N. The usual norm composition has

\[
 E=A xu-B yv,\quad D=xv-yu,\qquad
 E^2-AB D^2=\delta N(zw)^2.
\]

Since A(x-Xy)(x+Xy)=z^2 modulo N, D=v(x-Xy) is a unit. The resulting root E/D is exactly AX. Thus this available rational norm-one transport preserves every supplied local sign. Compositions and reversals of these particular transports only preserve it or apply a known global negation, unless an explicit gcd exit has already occurred.

## What a pair of equations eliminates

For binary equations f_i(T)=A_i T^2-B_i, their resultant is

\[
                \operatorname{Res}(f_1,f_2)
                    =(A_1B_2-A_2B_1)^2.
\]

If A_i=B_i modulo N, the common native roots were imposed at every native prime and the displayed resultant is divisible by N^2. Its gcd with N is the full input. Dividing the known N-factor out of the determinant is a legitimate polynomial-bit operation, but a proper gcd of that quotient is an additional arithmetic event, not a consequence of common solubility.

A literal shared nonzero pair (u,v) between the ordinary and signed equations forces epsilon z^2=delta N w^2. Over Q this is impossible for nonsquare N and nonzero z,w, for either sign. Likewise an exact shared nonzero endpoint A x^2=B y^2 between distinct squarefree coefficient classes is impossible. The separate existence of points on the two conics does not acquire such a common witness.

There is a useful exact receiver for two signed points on the same coefficient pair. With unit second coordinates their root ratios are X_1=u_1/v_1 and X_2=u_2/v_2. The determinant

\[
                         u_1v_2-u_2v_1
\]

vanishes at precisely those native prime powers where the two roots agree. Distinct roots of a unit square over an odd prime power are either equal or negatives; the nonzero difference is a unit in the negative case. Thus its gcd with N gives an entire nonempty proper collection of native prime powers whenever the signs agree on some but not all supports. Two independent uniform roots of the same unit target give this event with probability 1-2^(1-omega(N)). The rectangle source does not supply this second independent root merely by reusing the same signed point.

One deterministic height special case needs no random signs. A signed point on A u^2-B v^2=delta N w^2, with A=B modulo N, factors N if

\[
                0<|u-v|<N,\qquad 0<|u+v|<N.
\]

Indeed N divides (u-v)(u+v), and neither factor can be divisible by N or coprime to N. The explicit rectangle point u=v=1 lies outside this condition. No target-cost acquisition of a different point satisfying these inequalities is presumed.

## A coefficient reader for a symbolic second root

Suppose X is a supplied unit root of a public value c modulo N, and expanded polynomial data P(T),Q(T) obey the formal identity

\[
                     P(T)^2-cQ(T)^2=0\pmod N.
\]

The variables T may be a finite tuple. A valid specialization has Q(T) a native unit. Compute

\[
 g_- =\gcd\bigl(N,\text{all coefficients of }P-XQ\bigr).
\]

If 1<g_-<N, a factor is already obtained. If g_-=N, every valid specialization is the global root X. If g_-=1, then at every native prime the polynomial P-XQ is nonzero. Since a polynomial ring over a field is an integral domain, the formal product (P-XQ)(P+XQ)=0 forces P+XQ to be the zero polynomial modulo that prime. Consequently

\[
 g_+ =\gcd\bigl(N,\text{all coefficients of }P+XQ\bigr)>1.
\]

Either g_+ is a proper factor, or it equals N and every valid specialization is the global root -X. This proof includes repeated native prime powers: an intermediate coefficient gcd already splits the input, and the two nonsplitting conclusions are coefficientwise identities modulo the full N. The algorithm costs polynomial bit work in the expanded coefficient representation and log N. It has no inverse-success-probability charge.

Thus a formally valid rational second-root family can be read at the coefficient level: a mixed sheet is already encoded in a computable coefficient gcd, or all its valid parameters give only a fixed global sign. This statement requires a paid expanded representation and a formal identity. It does not turn an arbitrary symbolic circuit into an expanded polynomial for free, and it does not cover a fresh discrete point selector whose output depends on the parameter through unpriced choices.

For comparison, a nonzero polynomial of degree d over a native F_p vanishes at at most d/p of uniformly sampled scalar addresses. The same estimate applies conditionally when its coefficients are chosen from the past before a fresh uniform address. Native-specific polynomial identities can first be exposed by coefficient gcds; the estimate is only for the remaining nonzero reductions. This explains the cost of ordinary random-parameter coincidences, but supplies no lower bound or exclusion for the actual ternary solver's output law.

All displayed algebra and all gcd readers are polynomial in their written inputs. The unacquired operation remains a new root or an adequate probability of a coordinate/content gcd under the actual rectangle sampler and its chosen rational-point algorithm. No input-uniform quarter-scale readout is proved here.
