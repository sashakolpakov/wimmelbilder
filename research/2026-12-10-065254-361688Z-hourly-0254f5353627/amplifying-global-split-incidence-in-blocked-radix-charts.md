# Amplifying global split incidence in a blocked-radix chart

On the original uniform blocked-radix field law, one can impose quadratic-residue tests at many primes on a single linear measurement of the coefficients. Every global split survives. The fraction of globally split fields in a chart containing one increases by a factor of at least \(16^{-D}\prod_{p\mid M}2p/(p+1)\), where \(D\) is the chart's lattice rank. At the native choices below this gives an exponential relative gain at the original rank-dependent sampling cost. A second construction selects the single prescribed coset where the critical measurement is \(1\bmod M\). Every compatible hidden factorization still has a representative in this coset for an explicit range of \(M\). Both samplers act on the field coefficients and return the exact uniform field law under the stated test. A construction that begins with a Hermite-interpolated norm factor induces a field law through its choices of factor. Here a field's weight is independent of its number of norm representations. [Blocked-radix charts and their planted splits](blocked-radix-affine-sections-for-consecutive-norm-fields.md) · [Uniform sampling across overlapping charts](exact-lattice-sampling-from-integer-support-and-residue-classes.md#uniform-sampling-over-several-sections)

## A translation with an invertible critical measurement

Use an original chart for the consecutive-evaluation fields. Write \(b=s(s+1)\), \(s\ge2\) even, \(C=2s+1\), \(c=C^2=4b+1\), \(P(X)=X^2-CX\), \(d=2k\), and \(y_*=-c/4\). Each chart has exact evaluation \(F(-b)=N\), a prescribed binary reduction, and optionally one specified clean reduction at an odd prime \(q\). Use \(q=1\) without that reduction. The height-\(H\) field set is \(\mathcal F_H=(F_c+\Lambda)\cap\{\|F\|_\infty\le H\}\), with a public center \(\|F_c\|_\infty\le H/2\) and a rank-\(D\) lattice \(\Lambda\) in the coefficients below the monic term. Take \(H\) from the blocked construction or any larger allowed height.

The integer-valued linear functional \(L(F)=4^dF(y_*)\) is defined also on field differences, keeping the same scaling \(4^d\). Its value on a global split \(F(P(X))=G(X)G(C-X)\) is \((2^dG(C/2))^2\), by evaluating the identity at \(X=C/2\). The public chart directions include \(1,Y\), so
\[
     v=2q(Y+b)\in\Lambda,\qquad \|v\|_\infty=2qb,\qquad L(v)=-q\,4^d/2 .
\]
In particular \(L(v)\) is invertible modulo every odd \(M>1\) prime to \(q\). Let \(S\subseteq\mathbb Z/M\mathbb Z\) be a nonempty set that admits exact uniform sampling. Assume
\[
                  M\le H/(8qb),\qquad H'=H+(M-1)\|v\|_\infty.             \tag{1}
\]

Draw \(F'\) uniformly from \(\mathcal F_{H'}\) and independently draw \(r\) uniformly from \(S\). Compute the least nonnegative residue \(a=(r-L(F'))/L(v)\bmod M\). Return \(F=F'+av\) if its height is at most \(H\), and otherwise redraw both choices. The output is uniform on the original chart conditioned on \(L(F)\bmod M\in S\). Indeed any such \(F\) has exactly the \(M\) proposal preimages \((F-av,L(F)\bmod M)\), \(0\le a<M\). Each of their fields is in the expanded chart and the computed translation recovers \(F\).

Let \(I=\{x\in\Lambda:\|x\|_\infty\le H/4\}\). Every \(F'\in F_c+I\) passes after every allowed translation, by (1). Every \(F'\) in the expanded chart has \(\|F'-F_c\|_\infty\le7H/4\). Partition that chart modulo \(16\Lambda\), fixing one representative within each nonempty class. Subtracting this representative and dividing by \(16\) injects the class into \(I\), since the difference has norm at most \(7H/2\). Consequently \(|\mathcal F_{H'}|\le16^D |I|\) and the translation takes at most \(16^D\) expanded-chart draws in expectation. The symmetric lattice sampler supplies each expanded draw in \((2+D)^{O(D)}\operatorname{poly}(s_{\rm in})\) expected bit work, where \(s_{\rm in}\) includes the chart and written modular data. The extra cost of sampling \(S\) is paid once per trial. [Exact lattice sampler and rank dependence](exact-lattice-sampling-from-integer-support-and-residue-classes.md)

The same proof bounds the actual frequencies. Write \(z_S=\Pr_{\mathcal F_H}(L(F)\bmod M\in S)\). Counting the accepted preimages between \(|I||S|\) and \(|\mathcal F_{H'}||S|\), and using \(|I|\le|\mathcal F_H|\le|\mathcal F_{H'}|\le16^D|I|\), gives
\[
       16^{-D}\frac{|S|}{M}\ \le\ z_S\ \le\ 16^D\frac{|S|}{M}.           \tag{2}
\]
This bound and the sampler require only binary arithmetic in \(M,H\) beyond sampling the given label set.

## A necessary mark and its actual incidence gain

Take \(M\) to be the product of distinct written odd primes not dividing \(q\), and take \(S\) to consist of all residues that are squares at every such prime, including zero. CRT gives a uniform label by choosing a uniform square at each prime. At \(p\), choose zero with probability \(2/(p+1)\), otherwise square a uniform nonzero field element. This gives \(|S|/M=\prod_{p\mid M}(p+1)/(2p)\). Since every global split passes, writing \(p_{\rm sp}\) for its probability in the original chart gives exactly \(p_{\rm sp}/z_S\) after the mark. Thus in any chart with \(p_{\rm sp}>0\) the multiplicative gain is at least
\[
                        16^{-D}\prod_{p\mid M}\frac{2p}{p+1}.             \tag{3}
\]
No estimate for the number of global norm factorizations was used. This is a relative increase in the field law and does not give an absolute lower bound on the success probability.

The conclusion extends to a written bank of \(J\) charts with the same \(M,S\) satisfying (1) in each. At each expanded chart use the integer sampler's envelope of known size \(E_i\); choose a chart with weight \(E_i\), make one envelope proposal, and restart globally if the expanded height or final height fails. For each pair \((i,F)\) passing the mark, the \(M\) accepted preimages all have the same trial mass \(1/(|S|\sum_i E_i)\). This gives the uniform labeled union. For the ordinary union retain with the further probability \(1/m(F)\), where \(m(F)\) is the number of original charts containing \(F\), obtained by testing their written conditions. This costs at most an additional factor \(J\) in proposals. Using \(D_{\max}\) in (2), the labeled union has the same upper bound on \(z_S\). In the ordinary union the upper bound gains at most a factor \(J\), by comparing the sum of the chart sizes with the size of their union. The corresponding gain (3) loses at most that factor.

For explicit native sizes let \(L_0=\lceil\log_2(2N)\rceil\), \(k\asymp(L_0/\log L_0)^{1/4}\), choose the least eligible even \(s\) with \(b^k\ge N\) or \(b^k\ge\sqrt N\), and use block length \(1\le g\le k\). Thus \(\log b=\Theta(L_0/k)\), and \(D\le6\lceil k/g\rceil-2\). On either scale and at the original chart height the full bound \(H/(8qb)\ge b^{g/2}\) holds, by (3) of the blocked-radix construction. From \([Y,2Y]\), \(Y\asymp L_0^4\), take
\[
                     w=\left\lfloor\frac{g\log b}{2\log(2Y)}\right\rfloor
\]
distinct primes, omitting any chart primes and divisors of \(2N\). The full bank uses at most \(L_0\) distinct chart primes. Enumeration is polynomial in \(L_0\) and the interval prime count supplies enough choices for large inputs. Their product meets (1). Since \(w=\Theta(gL_0/(k\log L_0))\) and \(w\gg D+\log J\) with ratio tending to infinity for these polynomial-size banks, (3) gives gain \(\exp(\Omega(gL_0/(k\log L_0)))\), also for the ordinary bank union. This includes the polynomial-work charts with \(\lceil k/g\rceil=O(\log L_0/\log\log L_0)\). [Chart heights and native parameter choices](blocked-radix-affine-sections-for-consecutive-norm-fields.md#native-tradeoffs-and-factor-readouts)

## One prescribed coset with a planted representative

There is also a support guarantee for the specific restriction \(L(F)\equiv1\bmod M\). Assume \(g<k\), put \(r=\lceil k/g\rceil\ge2\), and choose
\[
    1<M\le s+1,\qquad \gcd\big(M,\,2q(c^g-(4b)^g)\big)=1 .              \tag{4}
\]
The original chart plants each compatible \(UV=N\) by trace polynomials \(A=A_0+2q\,u(Y^g)\), \(B=B_0+2q\,v_1(Y^g)\) with \(\deg u,\deg v_1<r\). They give \(G=A(P)+XB(P)\), \(G(s)=U,\ G(s+1)=V\). Replace \(A\) by
\[
                  A+2q j\big(Y^g-(-b)^g\big),\qquad 0\le j<M .
\]
The correction remains in these same block positions, preserves monicity, vanishes at \(-b\), and preserves both binary and clean reductions. The integer \(2^dG(C/2)\) changes by \(j\) times
\[
               (-1)^g2^{d+1-2g}q\big(c^g-(4b)^g\big).
\]
By (4) choose \(j\) giving value \(1\bmod M\). The new norm lies in the original public affine section and satisfies the chosen coset, and gives the very same operands \(U,V\).

For the original height guard, the centered-digit proof bounds both initial trace heights by \((R_0(s+1)+8q+5)b^g\), where \(R_0b^k\) bounds the larger operand. This follows by dividing the target discrepancy by its top radix weight and allowing a final rounding loss of \(2q\); each low digit after scaling costs at most \(q b^g\). The new change has height at most \(2q(s+1)b^g\). Their sum is below the existing trace allowance \(10(q+1)(R_0+1)(s+1)b^g\), so the old height suffices. Connections to every hidden split therefore hold for each previously compatible chart, and to all splits somewhere in the clean bank. For example one can have \(\Theta(\log b/\log L_0)\) primes at size \(Y\) by requiring \(M\le b^{1/3}\). The additional forbidden integer \(c^g-(4b)^g\) is nonzero and has \(O(g\log c)=O(L_0)\) bits at native parameters, so it excludes few primes in the written search interval.

The singleton \(S=\{1\bmod M\}\) is acquired by the same exact translation sampler under (1), which is automatic at the stated chart height under (4). This coset guarantees a representative of every compatible factorization. Formula (3) uses the larger necessary mark because other globally split members of the original chart can occupy different square classes.
