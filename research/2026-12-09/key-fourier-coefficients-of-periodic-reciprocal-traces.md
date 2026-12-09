# Fourier coefficients of keys in periodic reciprocal traces

Fix \(q=3^m\), \(m\ge1\), and write \(e_n(z)=\exp(2\pi iz/n)\). Let \(U_q\) be the canonical residues \(1\le x<q\) with \(3\nmid x\). For a weight \(A\) on \(U_q^2\) set
\[
 T_{q,a}[A]=\sum_{\substack{x,y\in U_q\\xy=a\bmod q}} A(x,y).
\]
Nonunit keys have value zero by the empty sum. For the unrestricted periodic reciprocal trace take
\[
 {\cal R}(X,Y)=-\frac{32XY(1+4X+X^2)}{3(1-X)^4(1-Y)^2},
 \qquad A(x,y)={\cal R}(e_q(x),e_q(y)).
\]
Write \(T_{q,a}\) without brackets for this weight. The unit keys agree with the original inverse-graph trace. [Fixed reciprocal kernel and periodizations](semiprime-recovery-2026-12-01/fixed-bivariate-rational-trace-and-factorization.md)

## Relative coefficients on a complete class of keys

For \(Q=3^j\mid q\), including \(Q=1\), put \(L=q/Q\). Allow arbitrary integers \(N,h\). The unnormalized coefficient is
\[
 S_{q,Q,N}(h)[A]=\sum_{k=0}^{L-1}e_L(hk)T_{q,N+Qk}[A]
   =\sum_{\substack{x,y\in U_q\\xy=N\bmod Q}}
            A(x,y)e_q\bigl(h(xy-N)\bigr).                       \tag{1}
\]
Each admitted pair determines one \(k=(xy-N)/Q\bmod L\), which proves the sign and the constant phase. Equation (1) keeps \(N\) as the given integer when evaluating that phase. For \(Q>1\) and \(3\mid N\) it is zero. For \(Q=1\) both unit restrictions still apply, with any \(N\).

Suppose \(A=P(x,y)f(e_q(x))g(e_q(y))\) on a supplied canonical rectangle and zero outside. Here \(P\) is a polynomial with Gaussian rational coefficients and \(f,g\) are Gaussian rational Laurent quotients. Charge numerical degrees and ordinary coefficient bit heights. Clear Laurent monomials and cancel polynomial gcds first, assigning the removable values. Supply a guard \(2^{-c}\) on the modulus of each reduced denominator at occupied sites. Rectangles may be specified separately on the four pairs of unit residue classes modulo 3. Given these data and \(b\ge0\), (1) can be computed with absolute error \(2^{-b}\) in deterministic
\[
                   O\bigl(\sqrt Q\,\mathrm{poly}(I,b,c)\bigr)    \tag{2}
\]
bit work, where \(I\) includes the charged degrees and input lengths. For \({\cal R}\), the inequality \(|1-e_q(x)|\ge4/q\) on units gives \(c=O(\log q)\). A finite written linear combination uses linearity with its coefficient and accuracy costs.

For \(Q>1\) and a unit \(N\), set \(J=3^{\lceil j/2\rceil}\). Run over unit residues \(r\bmod J\). With \(y_0=[N/r]_Q\) and \(s=[-N/r^2]_Q\), use the injective map
\[
              x=r+Ju,\qquad y=y_0+Js u+Qv,\qquad (u,v)\in\mathbb Z^2 .
\]
Because \(Q\mid J^2\), this parametrizes exactly the solutions with \(x=r\bmod J\). Each chart has a fixed pair of unit classes modulo 3. For \(Q=1\) use the four charts \(x=r+3u,\ y=t+3v\), \(r,t\in\{1,2\}\). Impose the canonical bounds and rectangle in the chart variables.

Partition each physical axis by the zero and pole panels for the two rational factors. These have polynomial count in the degrees and \(\log q\). Singleton panels fix the argument exactly as a grid index. On an occupied pair of panels the construction supplies a rational-complex tensor polynomial approximating \(fg\) to any absolute accuracy \(2^{-p}\) with degree, coefficient sizes and work polynomial in \(I,c,p\). Briefly, away from singleton indices the complex panel disks are smaller than the distance to every root ray by a degree-dependent factor. Integrating the logarithmic derivative bounds the denominator variation relative to an occupied real point. Cauchy truncation and dyadic coefficient rounding then have the stated cost. Test occupancy on the chart by fixed-dimensional lattice feasibility before evaluating its factors. [Pole panels and tensor approximation](affine-orbit-traces-of-products-of-rational-phases.md#panels-on-each-angle-axis)

Each intersection is a bounded rational polygon in the two chart variables, possibly a segment or point. The exponent \(h(xy-N)/q\) pulls back to a rational quadratic. Multiply the approximating polynomial by the exact mark \(P\) and apply the polynomial-marked quadratic-character terminal on this polygon. For \(B\ge\max(1,\max|P|)\) use a coefficient one-norm bound on the canonical square, so \(\log B\) has polynomial length and magnitude in the charged data. Choose \(2^{-p}\le2^{-b-2}/(q^2B)\) and allocate \(2^{-b-2}\) in total to the disjoint terminal calls. There are at most \(q^2\) sites and \(O(\sqrt Q)\) charts. The terminal precision surcharge for their count is \(O(\log q+\log(2+\text{panel count}))\). No modulus-sized list of descendants or numerical phase conductor enters (2). [Marked quadratic characters on lattice polygons](semiprime-recovery-2026-12-01/quadratic-phases-at-the-integer-energy-scale.md#numerical-degree-polynomial-marks-on-a-quadratic-character)

## Wrapped progressions and divisor scaling

A complete wrapped key progression of stride \(s\) has \(G=q/\gcd(s,q)\) entries. With \(Q=\gcd(s,q)\), \(G>1\), and \(u=s/Q\), its reading \(\sum_{k<G}e_G(hk)T_{q,N+sk}[A]\) is \(S_{q,Q,N}(hu^{-1})[A]\), with inverse modulo \(G\). At \(G=1\) the reading is the individual key. Here and below progression indices start at zero.

There is also an exact compression of a **frequency** progression. Let \(D\mid L,\ G=L/D\), and use integers \(h_0,a\). Then
\[
 \sum_{j=0}^{G-1}e_G(-aj)S_{q,Q,N}(h_0+Dj)[A]
       =G e_L(h_0a)S_{q,QG,N+Qa}(h_0)[A].                       \tag{3}
\]
Orthogonality leaves \(k=a+Gv\bmod L\) in (1). For a step \(Du\) with \(\gcd(u,G)=1\), replace \(a\) on the right by any representative of \(a u^{-1}\bmod G\). At \(G=1\) take representative zero. Formula (3) charges \(O(\sqrt{QG}\,\mathrm{poly}(I,b,c))\), including \(\log G\) extra bits on its inner coefficient and the precision for its unit-modulus multiplier from the same magnitude bounds. This gives fine absolute accuracy directly for the whole wrapped Fourier progression with its character mark. Stopping the progression after fewer than \(G\) terms changes the orthogonality projector. Accuracy for a separately approximated unweighted interval does not establish (3), or conversely give that incomplete marked sum.

For the unrestricted fixed kernel there is an additional identity. Write \(W_{s,q}(x)=\sum_{n\in\mathbb Z}(x+qn)^{-s}\) for \(s=2,4\). The weight equals \((q/\pi)^6W_{4,q}(x)W_{2,q}(y)\). Take \(g_0=\gcd(h,L)\), with \(\gcd(0,L)=L\). If \(q'=q/g_0\ge3\), then
\[
          S_{q,Q,N}(h)=g_0^6 S_{q',Q,N}(h/g_0).                 \tag{4}
\]
The phase and coarse constraint are constant on each pair of operand lift classes modulo \(q'\). Every lift of a unit there is a unit modulo \(q\). For each coordinate the sum of its \(g_0\) periodizations equals the periodization at \(q'\) by partition of the integer sequence. The raw prefactor changes by \(g_0^6\). Thus \(S_{q,Q,N}(0)=L^6T_{Q,N}\) for \(Q\ge3\), agreeing with the exact ternary child-key average. The remaining case \(Q=1,\ h=0\bmod q\) has the value below. [One-step ternary lifts and the exact key average](semiprime-recovery-2026-12-01/exact-ternary-lifts-of-the-reciprocal-trace.md#the-exact-child-key-average-and-the-base)

## The full-key coefficient as a continuous function

Remove the centering phase at \(Q=1\) by putting \(F_q(h)=e_q(hN)S_{q,1,N}(h)\). Define a period-one function
\[
 f(t)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}\frac{\cos(2\pi txy)}{x^4y^2}.
\]
It is continuous by absolute uniform convergence. Expanding the two periodizations and taking all four sign choices shows \(f(h/q)=(\pi/q)^6 F_q(h)\). For \(B_2(u)=u^2-u+1/6\) and \(\|t\|\) the distance to the nearest integer, the cosine series of \(B_2\) gives
\[
 \sum_{\substack{y\ge1\\3\nmid y}}\frac{\cos(2\pi ty)}{y^2}
   =\pi^2\!\left[B_2(\{t\})-\frac19 B_2(\{3t\})\right]
   =\pi^2\!\left[\frac4{27}-\frac23\min(\|t\|,1/3)\right].
\]
The second equality follows on the three intervals of length \(1/3\), including their endpoints. [NIST DLMF, Bernoulli cosine series, Eq. 24.8.1](https://dlmf.nist.gov/24.8.E1)

Consequently
\[
 f(0)-f(t)=\frac{8\pi^2}{3}\sum_{\substack{x\ge1\\3\nmid x}}
                x^{-4}\min(\|xt\|,1/3),\qquad
 F_q(0)=4(q/\pi)^6(1-3^{-4})(1-3^{-2})\zeta(4)\zeta(2)
        =\frac{128q^6}{3^9}.                                     \tag{5}
\]
This is the complete unit-pair sum with no key restriction. It needs no value of the rational kernel at the pole \(1\). Cutting the positive \(x\)-series at \(X\ge1\) gives a uniform \(O(X^{-3})\) error for the continuous, scaled deficit. In raw units the corresponding bound is \(O(q^6X^{-3})\). In contrast, (2) at \(Q=1\) already gives a selected raw Fourier value to \(2^{-b}\) in polynomial bit work.

The raw \(F_q(1)\) generates \(\mathbb Q(e_q(1))^+\). Indeed \(F_q(h)\) is real by the cosine formula and algebraic by its finite definition. The automorphism \(e_q(1)\mapsto e_q(u)\) sends \(T_{q,a}\) to \(T_{q,u^2a}\) and therefore \(F_q(h)\) to \(F_q(hu^{-1})\). For \(q\ge9\), at \(h=1\) the sum on the right of (5) without its prefactor is at most \(\zeta(3)/q<2/q\). For every unit \(h\not\equiv\pm1\bmod q\), the \(x=1\) term alone is at least \(2/q\). Thus exactly the two automorphisms indexed by \(\pm1\) fix \(F_q(1)\). Its degree is \(\varphi(q)/2\), also valid at \(q=3\) where the real field is rational. This describes the unit-frequency conjugates; writing every coefficient of an inverse Fourier reconstruction would still have a numerical inventory.

The relative-character identity, its lattice-chart evaluation and the frequency progression calculation arose in the shared key-lift discussion. They give fine individual or structured aggregate readings. At \(Q=q\), the stated bound for one prescribed unit key still contains \(\sqrt q\).
