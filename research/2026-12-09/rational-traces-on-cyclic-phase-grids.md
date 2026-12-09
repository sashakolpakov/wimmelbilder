# Rational traces on cyclic phase grids

Write \(e_M(j)=\exp(2\pi i j/M)\) and let \(\mu_n\) denote the \(n\)-th roots of unity. For Laurent polynomials \(U,D\) with Gaussian dyadic coefficients and exponents in \([-d,d]\), we can compute

\[
                 \sum_{\zeta\in\mu_n}\frac{U(\xi\zeta)}{D(\xi\zeta)}
\]

to absolute error \(2^{-b}\) in deterministic bit time polynomial in \(d,b,h,g,\log(2n)\) and the bit length of the rational angle of \(\xi\). Here \(h\) bounds the ordinary bit heights of the coefficients, \(n\ge1\) is given in binary, and \(g\ge0\) is a supplied guard with \(|D(\xi\zeta)|\ge2^{-g}\) at every sampled point. The cost depends on the **numerical Laurent degree** \(d\). This gives whole-graph and operand-prefix traces for every single affine phase \(Ax+B/x\bmod 3^m\), including \(B=b_0N\) on the modular product graph.

## The cyclic trace

First take \(\xi=1\). Multiply numerator and denominator by the same \(z^d\), obtaining ordinary polynomials \(U_0,D_0\) of degree at most \(2d\). The denominator bound is preserved on the grid. Zeros at the origin introduced by this operation are allowed. By exact polynomial division over \(\mathbb Q(i)\), write \(U_0/D_0=Q+P/D_0\) with \(\deg P<\deg D_0\). All resulting coefficient heights are polynomial in \(d,h\), for example by pseudo-division and division by a power of the leading coefficient. The trace of \(Q\) is \(n\sum_{j:n\mid j}Q_j\), obtained from the written coefficients. If \(P=0\), this finishes the calculation, including the constant-denominator case.

Put

\[
    K_n(z)=\frac{n z^{n-1}}{z^n-1}=\sum_{\zeta\in\mu_n}\frac1{z-\zeta},
    \qquad G(z)=\frac{P(z)}{D_0(z)}K_n(z).
\]

The residue at \(\zeta\in\mu_n\) is \(P(\zeta)/D_0(\zeta)\). Since \(G(z)=O(z^{-2})\) at infinity, the trace of the proper part is minus the sum of the residues of \(G\) at the distinct denominator roots. One contour per distinct root includes the entire residue of a multiple pole. A removable pole contributes zero.

**Constructing the contours.** Clear dyadic denominators in \(D_0\) and form the integer polynomial given by its product with its coefficientwise conjugate. Take the primitive squarefree part \(H\) by an exact gcd. Its degree and coefficient heights are polynomial in \(d,h\). Use every distinct root of \(H\) as a contour site. The extra sites are conjugates of denominator roots, and their residues are zero whenever they are regular points of \(G\).

Define \(L_D=\max(1,\sum_{j\ge1}j|(D_0)_j|3^{j-1})\), using a rational upper bound, and \(\tau=\min(1,2^{-g}/L_D)\). Each root of \(H\) has distance at least \(\tau\) from the grid. Indeed if a denominator root is within distance 1 of a grid point, the joining segment lies in \(|z|\le2\), and integration of \(D_0'\) gives this bound. Invariance of the grid under conjugation gives the assertion for the extra roots.

Take a Cauchy root bound \(R_0\ge1\) for \(H\). If \(s=\deg H\ge2\), the nonzero integer discriminant gives a separation lower bound \(|\operatorname{lc}H|^{1-s}(2R_0)^{1-\binom{s}{2}}\). For \(s=1\) take 1. Choose a dyadic \(0<\rho\le\min(1,\tau,\text{separation bound})/32\) within a factor of two of this last upper bound. Thus \(\log(1/\rho)\) is polynomial in the input parameters. Compute a dyadic center \(a\) within \(\rho/16\) of each distinct root. Polynomial-bit isolation and refinement to this precision apply to the ordinary integer polynomial \(H\). [Mehlhorn, Sagraloff and Wang, *From Approximate Factorization to Root Isolation*](https://www.algebra.uni-linz.ac.at/people/mkauers/risc-stuff/issac2013usb/papers/p283-sagraloffA.pdf)

**Evaluating a residue.** For \(1/2\le|w|\le2\), let \(z=a+\rho w\) and \(V_a(w)=\rho wG(z)\). On this annulus every denominator root has distance at least \(\rho/4\) from \(z\), and the grid has distance at least \(\tau/2\). Consequently

\[
 |D_0(z)|\ge|\operatorname{lc}D_0|(\rho/4)^{\deg D_0},
 \qquad |K_n(z)|\le 2n/\tau .
\]

Together with \(|z|\le R_0+1\) and the coefficient norm of \(P\), these give a computable upper bound \(C\ge1\) for \(|V_a|\) whose logarithm is polynomial in \(d,h,g,\log(2n)\). The residue is the constant Laurent coefficient of \(V_a\). Cauchy's formula on the two annular boundaries bounds its \(k\)-th Laurent coefficient by \(C2^{-|k|}\). Averaging \(V_a\) on the \(T\)-th roots of unity therefore incurs alias error at most \(2C/(2^T-1)\). Taking \(T=O(1+b+\log C+\log(s+1))\) with sufficient absolute slack budgets this error over all contours.

Only the written \(T\) nodes of each auxiliary contour are evaluated. Approximate \(w\) by a dyadic point \(w'\). Cauchy's derivative bound gives \(|V_a'|\le8C\) on \(7/8\le|w|\le9/8\), so polynomially many bits suffice for this rounding. At the resulting dyadic \(z'=a+\rho w'\), compare \(|z'|^2\) with 1 exactly. For \(|z'|\le1\) use the displayed \(K_n\). For \(|z'|>1\) use \(n(z')^{-1}/(1-(z')^{-n})\). Every exact intermediate power of the chosen base has magnitude at most 1. Rounded binary powering costs \(O(\log(2n))\) multiplications and \(O(\log(2n))\) extra guard bits, since each multiplication of bounded factors amplifies accumulated absolute error by at most a constant while the error is small. The identities

\[
       \frac1{z^n-1}=\frac{zK_n(z)}n-1,\qquad
       \frac1{1-z^{-n}}=\frac{zK_n(z)}n
\]

bound the reciprocal of each working divisor by \(1+2(R_0+1)/\tau\) on its branch. Polynomial evaluation and division by \(D_0(z')\) use the preceding explicit magnitude bounds. Thus ordinary dyadic arithmetic with polynomial guards evaluates each \(V_a(w')\) to \(2^{-b}/(8(s+1))\). For \(n=1\) the power \(z^0\) is 1, including at zero. Summing the signed residues and the polynomial contribution gives the claimed bit accuracy for the complex trace.

## Rotations and multiplicities

For \(\xi=e^{2\pi i r/s_0}\), multiply each Laurent coefficient of index \(j\) by \(\xi^j\). Reduce \(rj\bmod s_0\) before ordinary polynomial-bit angle evaluation. Round the rotated numerator and denominator coefficients to Gaussian dyadics with total coefficient error at most \(\epsilon\) for each polynomial. Writing \(\delta=2^{-g}\), choose \(\epsilon\le\delta/2\). The rounded denominator then has modulus at least \(\delta/2\) on \(\mu_n\), and the trace perturbation is bounded by

\[
       n\epsilon\big(\delta^{-1}+2(\|U\|_1+\epsilon)\delta^{-2}\big).
\]

Taking this below \(2^{-b-2}\) needs only \(O(1+b+g+\log n+\log^+\|U\|_1+\log(d+1))\) fractional bits per coefficient. Apply the cyclic calculation to the rounded data with the remaining error budget. This also handles coefficients containing previously computed phases that admit polynomial-bit approximations with the indicated absolute guards.

A complete residue class \(y=r\bmod J\) in \(\mathbb Z/M\mathbb Z\), \(J\mid M\), gives the rotated grid \(e_M(r)\mu_{M/J}\). For a supplied disjoint list of such classes with integer multiplicities \(w_j\), charge every list entry and its bit length. Per-class error \(2^{-b}/(1+\sum_j|w_j|)\) suffices. The guard is required only on the grids actually evaluated. Truncated intervals of representatives require their own decomposition or summation algorithm.

## Every ternary single-phase trace, including operand prefixes

Let \(M=3^m\), \(m\ge1\), and \(x\) run over its units. The weight at \(x\) is \(U(e_M(f(x)))/D(e_M(f(x)))\), where \(f(x)=Ax+B/x\bmod M\) and the reciprocal is the modular inverse. A query may specify \(x=r\bmod 3^l\), \(0\le l\le m\). The case \(l=0\) denotes the full unit set. A nonunit prefix with \(l\ge1\) is empty. We construct a weighted list of \(O(m+1)\) complete cyclic grids per query. Image classes from different operand branches can coincide, and in that case their multiplicities add.

Reduce \(A,B\bmod M\), and let \(t=\min(m,v_3(A),v_3(B))\), with \(v_3(0)=\infty\). If \(t=m\), the phase is constant 1 as a root of unity. Its multiplicity is \(\varphi(M)\) for the full query or \(3^{m-l}\) for a unit prefix. Otherwise put \(m'=m-t\), \(A'=A/3^t\), \(B'=B/3^t\). The phase now lives modulo \(3^{m'}\) and at least one coefficient is a unit. When \(l\ge m'\) it is constant on the supplied prefix, with multiplicity \(3^{m-l}\). For \(l<m'\), each reduced operand in the prefix has \(3^t\) lifts. It remains to process the primitive phase \(f'(x)=A'x+B'/x\bmod 3^{m'}\).

Start the full query with the two unit classes modulo 3, or start with the named unit ball \(x=r\bmod 3^j\) at \(j=l\ge1\). Compute \(v=\min(m',v_3(A'-B'/r^2))\) by a modular inverse at the chosen representative. For two operands in this ball,

\[
       f'(x)-f'(x')=(x-x')\big(A'-B'/(xx')\big)\pmod {3^{m'}}.
\]

If \(v<j\), the second factor has valuation \(v\) throughout the ball. With \(e=\min(m',j+v)\) the image is the complete class \(f'(r)\bmod 3^e\) of constant multiplicity \(3^{e-j}\). Indeed, when \(j+v<m'\), two outputs agree exactly when the inputs agree modulo \(3^{m'-v}\), giving exactly as many distinct outputs as the proposed image contains. When \(j+v\ge m'\) all outputs agree. If \(v\ge j\) and \(2j\ge m'\), the same identity gives a constant image of multiplicity \(3^{m'-j}\). In the remaining case split into the three children modulo \(3^{j+1}\).

Every split requires \(A'r^2=B'\bmod 3^j\). With mixed unit valuations there are no such balls. With both coefficients units, the solutions modulo 3 are simple because \(2A'r\) is a unit. At most two balls per depth split by unique lifting of each root. Hence the whole tree has \(O(m+1)\) terminal balls. Multiply terminal multiplicities by \(3^t\), then apply the rotated-grid algorithm. This proves a deterministic polynomial-bit prefix contractor under the sampled-denominator guard. For unit \(A\) and \(3\mid B\), the displayed difference preserves every operand distance. The map permutes all units and sends each unit prefix bijectively onto its image ball. The full trace uses just the two unit classes modulo 3.

If the weights are real and nonnegative and a positive lower bound \(Z_*\) for their total is supplied, the prefix contractor also gives an exact sampler in expected polynomial bit time. Order operands by successive low ternary digits. Each cumulative boundary along a search path is a sum of at most \(2m+1\) prefix masses. Compute the normalized boundary to \(2^{-p}\) by using absolute prefix errors at most \(2^{-p}Z_*/(32(m+1))\), including the total. Compare with a single uniform number on \([0,1]\) using its first \(p+O(1)\) bits. If an interval comparison is unresolved, refine the precision and repeat with the same uniform number. There are at most \(M+1\) distinct cumulative boundaries, so the probability of any unresolved comparison at precision \(p\) is \(O(M2^{-p})\), including repeated zero-mass boundaries. Starting at \(p=\lceil\log_2(M+1)\rceil+O(1)\) and increasing by one gives almost-sure termination and polynomial expected work, with the bit length of the mass bound and \(\log^+(1/Z_*)\) charged.

## Recognizing a common phase with low-conductor modulation

Suppose the written numerator and denominator are linear combinations of characters \(e_M(s\cdot X(x))\), where \(s\in(\mathbb Z/M\mathbb Z)^2\) and \(X(x)=(x,N/x)\). Choose a frequency \(s_0\) from the combined list and multiply both polynomials by \(e_M(-s_0\cdot X(x))\). This preserves the ratio and the denominator guard. Let \(H_0\mid M\) and \(Q_0=M/H_0\). Suppose there is a vector \(v\) such that each written difference \(s-s_0\) is congruent to \(j_s v\bmod Q_0\) for some integer \(|j_s|\le d\).

Choose any lift of \(v\) modulo \(M\), and write \(s-s_0=j_s v+Q_0 h_s\bmod M\). Then

\[
      e_M((s-s_0)\cdot X(x))
      = e_{H_0}(h_s\cdot X(x))\, e_M(v\cdot X(x))^{j_s}.
\]

On each unit prefix modulo \(H_0\), the first factor is constant and computable by a modular inverse. Take it to be 1 for \(H_0=1\). Collecting equal \(j_s\) gives two Laurent polynomials of degree at most \(d\) in the master phase \(e_M(v\cdot X(x))\). Apply the preceding single-phase proof on this prefix or its intersection with the queried operand prefix. The two ternary prefix conditions are nested when compatible. The cost charges \(H_0\) **numerically**, the full frequency list, the degree, and the preceding bit guards. Coefficient rounding can use the original coefficient one-norms and total population at most \(M\) in the perturbation bound. For nonnegative weights with the supplied mass bound, the same prefix sampler applies.

For fixed \(H_0,d,s_0\), this representation is recognizable. If all differences vanish modulo \(Q_0\), take all \(j_s=0\). Otherwise choose any nonzero difference \(h\bmod Q_0\). For each \(0<|j|\le d\), solve \(jv=h\bmod Q_0\) in both coordinates by gcd and linear congruence. Each solvable coordinate has \(\gcd(j,Q_0)\le d\) candidates. Test each of the at most \(d^2\) resulting vectors for this \(j\) against every listed difference by trying \(-d,\ldots,d\). Any representation satisfying the premise passes one of these tests, and a passing vector supplies all the \(j_s\). If the input is given only as a translate of an interval of indices \([-d,d]\), subtracting a listed anchor can require differences up to \(2d\), which this test can charge explicitly.

## Degree of a restricted bivariate profile

On a named ball \(x=c+Jk\), \(J=3^j\mid M\), \(M\mid J^2\), a bivariate character \(e_M(ux+vN/x)\) becomes a constant times \(e_{M/J}((u-vNc^{-2})k)\) by the first-order modular inverse expansion. Its binary-written slope can have large numerical degree after folding. For example take \(M=3^{4s}\), \(J=3^{2s}\), and modes with \(x\)-frequencies \(0,1,3^s\) and zero inverse frequencies. On that ball, the last and first exponents differ by a nonzero multiple of \(3^s\) modulo \(M/J\), even after any unit reparametrization of \(k\). Their centered Laurent span is at least \(3^s\). The cyclic trace bound charges the actual degree of a supplied univariate representation. A small number of independently shifted characters on the inverse graph, or a short expression for their pointwise ratio, supplies no such degree bound by itself.
