# The critical square and all real places at fixed or growing radix

For the consecutive-evaluation family one can sample a uniform field satisfying the integer critical-square condition at radix six, even as the degree grows. The same sampler can require that the distinguished discriminant be a square at **every real embedding**. Both conditions retain every global square in the original box. The same field can also be required to have an eligible reduction at the clean prime. Expected bit work is polynomial in the degree and the written lengths, including at binary coefficient heights. The construction and the estimates for the final two coefficients arose in discussion with ROOT and the independent quadratic auditor. [Consecutive-evaluation fields](consecutive-evaluations-in-an-exact-quadratic-norm-field.md) · [Integer critical-square coordinates](sampling-an-integral-square-at-the-critical-value-of-a-quadratic-norm.md) · [The clean prime](removing-trivial-factors-from-consecutive-evaluation-norms.md)

## Inputs and integer coordinates

Let \(d=2k\ge4\), \(s\ge2\) even, \(b=s(s+1)\), \(C=2s+1\), \(c=C^2=4b+1\), \(R=d-2\), and \(0<N\le b^d\) odd. Use a binary target \(f_h\) from the consecutive-evaluation construction. Its degree is \(d\), it is irreducible, and its coefficient of degree \(d-1\) is zero. Sample monic \(F\in\mathbb Z[Y]\) of degree \(d\), of coefficient height at most \(B\), with that reduction and \(F(-b)=N\). Require
\[
                    4^d F(-c/4)=t^2,\qquad t>0.
\]
Optionally require a clean reduction at a supplied odd prime \(q\), using the linked sampler for a uniform eligible \(F_q\) and its local norm factor. Take \(q=1\) when the reduction is absent. Sufficient public guards are
\[
 B\ge100b^3,\qquad B\ge1000d b c q,\qquad X:=\sqrt{Bc^R/b}\ge100q.                   \tag{1}
\]
They do not require the radix to grow with the degree. A larger height can be used for a prescribed witness.

The critical-square coordinates give a public feasible \(F_0\) of height \(A_0\le4b+3\), and \(H_0=4^d F_0(-c/4)\equiv1\pmod8\). For every positive odd \(t\), let \(w=(H_0-t^2)/8\). Find an integral \(E_t\) such that \(4^R E_t(-c/4)=w\). Bézout on the two outer weights \(4^R,(-c)^R\) suffices. Reducing the solution by \((c+4Y)\) times a rounded rational quotient, as in the linked proof, gives polynomial bit lengths. Put \(F_t=F_0+2(Y+b)E_t\). Every integral field with the required two evaluations and binary reduction occurs uniquely for this \(t\) as
\[
            F=F_t+2\bigl(bc+(c+4b)Y+4Y^2\bigr)Z,
                 \qquad Z\in\mathbb Z[Y],\quad \deg Z<R .                 \tag{2}
\]
Indeed the difference divided by \(2(Y+b)\) vanishes at \(-c/4\), whose primitive integral linear factor is \(c+4Y\). In the clean case choose either of the two nonzero roots of \(4^d F_q(-c/4)\) with equal probability. The irreducible local factor gives the roots explicitly as its signed scaled value at \(C/2\). Restrict \(t\) to that class modulo \(q\) and odd parity. Equation (2), by polynomial division over the prime field, determines one residue vector \(Z\bmod q\). The leading coefficient of the quadratic factor in (2) is 8, a unit at every odd prime, and the two evaluation sites differ by \(1/4\).

## Sampling the lower coefficients in sequence

Every attainable root satisfies \(t\le4X\). To see this, write \(F=F_0+2(Y+b)E\). The coefficient maximum gives \(\|E\|_\infty\le (B+A_0)/(2(b-1))\le B/b\), while \(|H_0|\le7c^{R+2}\) and \(|4^R E(-c/4)|\le\|E\|_\infty c^R/(1-4/c)\). Since \(t^2=H_0-8\,4^R E(-c/4)\), inequality (1) gives the bound. Take a uniform positive \(t\) in its class modulo \(2q\) up to \(2q\lceil 4X/(2q)\rceil\). When \(q=1\) this is simply the odd class. All classes have identical slot counts, computed by integer square roots and comparisons.

Expose \(f_i=[Y^i]F\) for \(i=0,\ldots,R-1\) in that order. With earlier \(Z_j\) fixed, (2) gives
\[
       f_i=[Y^i]F_t+2(c+4b)Z_{i-1}+8Z_{i-2}+2bcZ_i,
\]
with negative indices zero. Therefore the possible \(f_i\) in \([-B,B]\) form one arithmetic progression of step \(D=2bcq\). The chosen value determines \(Z_i\) by exact division. This remains valid if \(q\mid bc\), since it is the residue of \(Z_i\), before multiplication, that is fixed. Put \(J=\lceil(2B+1)/D\rceil\). At each step choose a uniform one-based rank through \(J\), rejecting if that rank is absent. At the end compute the other two coefficients from (2) and accept precisely when their heights pass. Any rejection restarts from the local draw and the root. Every accepted field specifies one positive root, one local pair consisting of its reduction and its root class, and one sequence of lower-coefficient ranks. The local sampler gives each such pair the same marginal probability. This proves exact uniformity once the acceptance cost is bounded.

Let \(a=N/b^R\le b^2\), \(v=t^2/(16c^R)\), and write
\[
 S(x)=F(-x)/x^R=x^2-f_{R+1}x+f_R+u(x),\qquad
 u(x)=\sum_{j=1}^R(-1)^j f_{R-j}x^{-j}.
\]
Then \(S(b)=a\), \(S(b+1/4)=v\). For \(x\ge b\), \(|u(x)|\le B/(b-1)\), \(|u'(x)|\le B/(b-1)^2\). With \(\Delta u=u(b+1/4)-u(b)\), the exact last coefficients satisfy
\[
\begin{split}
 f_{R+1}&=2b+1/4+4(a-v)+4\Delta u,\\
 f_R&=(1+4b)a+b^2+b/4-4bv-u(b)+4b\Delta u .
\end{split}                                                             \tag{3}
\]
In particular both fit in \([-B,B]\) for **every** surviving choice of lower coefficients when \(X/\sqrt2\le t\le X\). Indeed \(v\le B/(16b)\). The lower-coefficient contribution to \(|f_R|\) is at most \((1/(b-1)+b/(b-1)^2)B\le.44B\), the \(v\) term costs at most \(B/4\), and the remaining terms cost less than \(.05B\) by (1). In the first line the corresponding bound is \(2b+1/4+4b^2+B/(4b)+B/(b-1)^2<B\).

The inner root interval occupies a constant fraction in each class, including endpoint rounding by \(X\ge100q\). Each lower rank exists with conditional probability at least \(1-1/J\), since each class in an interval of \(2B+1\) integers contains \(J\) or \(J-1\) sites. Here \(J\ge1000d\), so all \(R\) steps simultaneously survive with probability bounded below by an absolute constant. Formula (3) proves constant acceptance. The algorithm uses binary ranks and polynomial arithmetic, without a table indexed by the numerical height.

## Retaining all real squares

For a real root \(\alpha\) of \(F\), the distinguished element \(C^2+4\alpha\) has a real square root exactly when \(\alpha\ge-c/4\). Equality is excluded by \(t>0\). Use an exact Sturm count to reject a field having a real root strictly below \(-c/4\). This costs polynomial bit work, for instance by a signed subresultant sequence at the rational endpoint and at minus infinity. Every global square survives. Complex places impose no further condition.

An explicit successful set bounds the extra cost. Within the inner root interval also require \(f_{R-1}\le-7B/8\). This restriction occupies an absolute fraction of the ranks in its progression, uniformly in all previous ranks, by (1). For \(x\ge b\), differentiating the finite sum twice gives
\[
 S''(x)\ \ge\ 2+\frac{2}{x^3}\left[-f_{R-1}-B\big((1-1/x)^{-3}-1\big)\right]>0 .
\]
The geometric-series remainder in parentheses is at most \((6/5)^3-1<7/8\). Also \(v\ge B/(32b)> b^2\ge a\). Thus \(S\) has positive derivative at \(b+1/4\) by convexity, and \(S(x)>0\) for every \(x\ge b+1/4\). This entire set passes the actual Sturm check and both final height checks. Exact thinning therefore preserves a constant expected trial count, with the clean reduction on the same field if requested. The proof uses the coefficient restriction only to bound acceptance. The output includes **all** eligible fields that pass the real test.

At \(s=2\) the kernel in (2) is \(2(150+49Y+4Y^2)\), and the rank stride is \(300q\). One may take \(k\) of order \(\log N\) with \(6^k\ge N\) in the unpadded all-input construction and use a binary irreducible as above. For an explicit sequence take the least power of three \(k\ge9\) satisfying that inequality and the binary cyclotomic choice of the linked construction. The height required by (1) and the clean-prime support construction is polynomial in \(\log N\) for the prescribed polynomial-size prime. No factorization of \(N\) is required to draw this joint law. The real test characterizes the infinite-place condition and does not decide the square in the number field.
