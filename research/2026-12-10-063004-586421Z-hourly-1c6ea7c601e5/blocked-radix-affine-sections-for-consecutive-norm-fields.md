# Low-dimensional affine sections containing prescribed global splits

Grouping \(g\) consecutive radix digits reduces the dimension of a public family of degree-\(2k\) polynomials to at most \(6\lceil k/g\rceil-2\). The family contains a polynomial giving each admissible hidden factorization by two consecutive evaluations. Its intersection with an explicit coefficient-height box, the binary reduction and the exact integer evaluation has an exact uniform sampler. At the native degree a section of dimension \(O(\sqrt{\log\log N})\) costs expected polynomial bit work and has subpower height. For balanced inputs every global split in this section gives a proper divisor. For arbitrary odd nonsquare composites a polynomial-size bank of sections supplies the same readout while retaining every nontrivial factorization somewhere in the bank. The blocked interpolation and the exact section sampler were developed with ROOT. [Consecutive quadratic norms](consecutive-evaluations-in-an-exact-quadratic-norm-field.md) · [Clean-prime factor readout](removing-trivial-factors-from-consecutive-evaluation-norms.md)

## The public section

Let \(s\ge2\) be even, \(b=s(s+1)\), \(C=2s+1\), \(P(X)=X^2-CX\), and \(d=2k\). The original binary datum is a monic irreducible \(\eta\) of degree \(d\) with \(\eta(X+1)\ne\eta(X)\). Write \(\eta(X)=\bar A(X^2+X)+X\bar B(X^2+X)\). The prescribed field reduction \(f_\eta=\bar A^2+\bar A\bar B+Y\bar B^2\) is irreducible. Here \(\bar A\) is monic of degree \(k\), \(\deg\bar B<k\), and their constants are \(1,0\). Use a positive odd integer \(N\le b^{2k}\). Fix a public rational \(R_0\ge1\) bounding \(\max(U,V)/b^k\) for the positive splits \(UV=N\) to be represented. For arbitrary \(N\) one can take \(b^k\ge N,\ R_0=1\). For balanced splits with \(\max(U,V)\le R_0\sqrt N\) it suffices to take \(b^k\ge\sqrt N\).

Initially set \(q=1\) and take the zero-one lifts \(A_0,B_0\). The optional prime version uses an odd prime \(q\) and a particular public monic irreducible \(J(X)\) of degree \(d\) over \(\mathbb F_q\). Its consecutive values must be distinct, have product \(N\bmod q\), and avoid \(0,1,-1\). Decompose \(J=A_q(P)+XB_q(P)\) by monic division in the basis \(1,X\) over \(\mathbb F_q[P]\). Lift \((\bar A,\bar B)\) and \((A_q,B_q)\) by CRT to \(A_0,B_0\), with \(A_0\) monic of degree \(k\), \(\deg B_0<k\), and coefficient heights at most \(2q+1\). This chart represents all splits for which \((U,V)\equiv(J(s),J(s+1))\pmod q\), allowing the integer operands to be ordered accordingly.

Put \(F_{\rm base}=A_0^2+CA_0B_0-YB_0^2\), choose an integer \(1\le g\le k\), and set \(r=\lceil k/g\rceil\). Let \(\mathcal V\) denote the rational span of the following polynomials of degree below \(d\).
\[
 \begin{split}
 &(2A_0+CB_0)Y^{gi},\quad(CA_0-2YB_0)Y^{gi}
                    &&(0\le i<r),\\
 &Y^{gj},\quad Y^{1+gj} &&(0\le j\le2r-2).
 \end{split}                                                              \tag{1}
\]
Linear dependence is allowed. Indeed \((r-1)g\le k-1\), so the first line has degree at most \(2k-1\), and \(1+(2r-2)g\le2k-1\). Thus \(F_{\rm base}+\mathcal V\) is monic of degree \(d\) and has dimension at most \(6r-2\). The desired uniform output consists of **all** integer polynomials in this section satisfying
\[
      F\equiv F_{\rm base}\pmod {2q},\qquad F(-b)=N,\qquad \|F\|_\infty\le H .       \tag{2}
\]
For \(q=1\) the congruence is precisely \(F\bmod2=f_\eta\).

To prove support, prescribe \(A(-b)=(s+1)U-sV,\ B(-b)=V-U\). Subtract the starting evaluations of \(A_0,B_0\) and divide by \(2q\). Both quotients are integral by the binary constants and the chosen local endpoint values. Expand each quotient in the signed radix \(T=(-b)^g\), with \(r-1\) centered low digits and one unrestricted top digit. The low digits have magnitude at most \(|T|/2\). For an integer \(z\) the top digit has magnitude at most \(1+|z|/|T|^{r-1}\), by summing the discarded centered digits. Thus there are integral \(u,v\) of degree \(<r\) such that
\[
       A=A_0+2q\,u(Y^g),\qquad B=B_0+2q\,v(Y^g)
\]
have the prescribed values. Their heights are bounded by \(D_*=10(q+1)(R_0+1)(s+1)b^g\). Indeed the two targets have magnitude at most \(R_0(s+1)b^k\), the starting values have magnitude at most \(2(2q+1)b^k\), and \(1\le k-(r-1)g\le g\). This covers a partial final block and \(r=1\).

The polynomial \(G=A(P)+XB(P)\) gives \(G(s)=U,\ G(s+1)=V\). Its norm \(F=A^2+CAB-YB^2\) has \(F(P)=G(X)G(C-X)\), hence \(F(-b)=N\). Its linear changes from \(F_{\rm base}\) lie in the first line of (1). The remaining terms are \(4q^2(u^2+Cuv)(Y^g)-4q^2Y v(Y^g)^2\), in the second line. Also \(\|F\|_\infty\le(k+1)(C+2)D_*^2\), and its reduction modulo \(2q\) is the required one. This constructs a member for each compatible split without using that split in the sampling algorithm.

## A short public center and the exact height law

Set \(H_b=(k+1)(C+2)(2q+1)^2\), an upper bound for \(\|F_{\rm base}\|_\infty\). Even in a chart without any known compatible split, \(z=(N-F_{\rm base}(-b))/(2q)\) is an integer. Expand it in radix \(T\) through position \(2r-2\) with the last digit unrestricted. The resulting polynomial \(w\) gives a public center \(F_c=F_{\rm base}+2q\,w(Y^g)\) satisfying both equalities in (2). Since \(|2qz|\le(1+2H_b)b^{2k}\) and \(2k-(2r-2)g\le2g\), one has \(\|F_c\|_\infty\le 10(H_b+q+1)b^{2g}\). For example take
\[
 H=2\left\lceil10(H_b+q+1)b^{2g}+(k+1)(C+2)D_*^2\right\rceil .                 \tag{3}
\]
Any larger \(H\) also works. These bounds apply independently to every chart.

Let \(W=\{v\in\mathcal V:v(-b)=0\}\) in the \(d\) coordinates below the monic term, and let \(D=\dim W\). Before the height test the solutions are exactly \(F_c+\Lambda\), where \(\Lambda=2q(W\cap\mathbb Z^d)\). Compute integer equations for \(W\) by rational elimination, then an integer kernel basis by Smith normal form with unimodular transformations. This takes the full saturation, even when the displayed generators of (1) generate a proper sublattice. All entries have polynomial bit length, including the powers \(b^j\), \(j<d\). If \(D=0\), return \(F_c\). [Polynomial-time Smith and Hermite forms, Kannan and Bachem](https://doi.org/10.1137/0208040)

For \(D>0\), select \(D\) coordinates \(I\) so that every coordinate functional on \(W\) is a linear combination of those selected with coefficients of magnitude at most two. For a matrix whose columns are an integral basis of \(\Lambda\), start with any nonsingular \(D\)-row minor. If some row has a coefficient of magnitude greater than two in its expansion in those rows, swap it for the corresponding selected row. Cramer's rule more than doubles the absolute determinant. Starting from a nonzero integer and using Hadamard's bound shows that polynomially many swaps suffice. It follows that
\[
       \|x\|_\infty\le2D\|x_I\|_2,\qquad \|x_I\|_2\le\sqrt D\,\|x\|_\infty
       \quad(x\in W).                                                         \tag{4}
\]
Projection to \(I\) identifies \(\Lambda\) bijectively with its image lattice, for which the projected columns already form a full basis. Keep the transformations to lift sampled vectors back.

Use a size-reduced \(3/4\)-LLL basis \(v_1,\ldots,v_D\) for this image, with Gram–Schmidt lengths \(g_i>0\). Its inequalities \(g_j\le2^{(i-j)/2}g_i\) for \(j<i\) and \(|\mu_{ij}|\le1/2\) give \(\|v_i\|_2\le2^Dg_i\). Moreover if \(\|\sum z_i v_i\|_2\le S\) then \(|z_i|\le3^D S/g_i\). Indeed the triangular equations give \(|z_i|\le S/g_i+\frac12\sum_{j>i}|z_j|\). Back substitution bounds this by \((3/2)^D S/\min_{j\ge i}g_j\), and that minimum is at least \(2^{-D/2}g_i\). [Lenstra, Lenstra and Lovász, lattice basis reduction](https://doi.org/10.1007/BF01457454)

Take independent uniform integer coefficients in the centered intervals of radii \(\lfloor 2D\,3^D H/g_i\rfloor\). Lift their lattice vector and add \(F_c\). Test the actual coefficient height and retry on failure. For every eligible field the difference from \(F_c\) has height at most \(3H/2\), so (4) and the coefficient bound include it in the proposal. Conversely the inner radii \(\lfloor H/(4D^2 2^D g_i)\rfloor\) always pass. Their projected vector has Euclidean norm at most \(H/(4D)\), so its height before projection is at most \(H/2\). For \(0<y\le x\), the ratio \((2\lfloor x\rfloor+1)/(2\lfloor y\rfloor+1)\le 3x/y\), including zero inner radii. Multiplying these side ratios bounds the expected number of trials by \(2^{O(D^2+D\log(2D))}\). Unique lattice coordinates give exact uniformity. Each radius uses an exact integer comparison with the rational squared Gram–Schmidt length. Basis computation, sampling binary ranks and lifting take polynomial bit work per setup or trial.

## Native tradeoffs and factor readouts

Write \(L=\lceil\log_2(2N)\rceil\). Take the native \(k\asymp(L/\log(2L))^{1/4}\) with an admissible binary datum, and the least even \(s\) at the chosen threshold \(b^k\ge N\) or \(b^k\ge\sqrt N\). For \(q=\operatorname{poly}(L)\) or \(q=1\), fixed \(R_0\), (3) gives \(\log H\le(2g+O(1))\log b+O(\log L)\). Choose \(g=\lceil k/r_0\rceil\) with \(1\le r_0\le k\), so \(r\le r_0\). The expected bit work is \(2^{O(r_0^2)}\operatorname{poly}(L)\). Taking \(r_0\asymp\sqrt{\log L}\) gives dimension \(O(\sqrt{\log L})\), polynomial expected work and \(H=N^{O(1/\sqrt{\log L})}\). Taking \(r_0\asymp\sqrt{k\log L}\) gives work \(\exp[O((L(\log L)^3)^{1/4})]\) and \(H=N^{O(1/r_0)}\). For each fixed \(r_0\) the dimension is bounded and the height is \(N^{2/r_0+o(1)}\) or smaller in the unpadded all-input case, \(N^{1/r_0+o(1)}\) or smaller in the balanced case. These are sampling costs for (2). The global norm identity is an additional condition.

For the balanced choice \(b^k\ge\sqrt N\), every split of every sampled field gives a proper factor of \(N\) whenever
\[
    \left((1+\sqrt{C^2+4})/2\right)^d(d+1)^{1/4}\sqrt H<N .
\]
This is the Mahler-measure estimate for either integer factor evaluation \(G(s),G(s+1)\). The product equals \(N\) and both have magnitude strictly below \(N\). At the least eligible native \(s\), the first term is at most \(\sqrt N\exp(O(k))\). The guard therefore holds for the subpower choices above and even for fixed \(r_0\ge2\) at the stated balanced height, for large inputs. With \(b^k\ge N\), the single chart \(q=1\) contains a field for every positive nontrivial split. The following finite bank gives the stronger verified readout on that all-input scale. [Mahler guard and rational factorization](consecutive-evaluations-in-an-exact-quadratic-norm-field.md#the-dyadic-branches-and-what-a-global-square-returns)

For an odd nonsquare composite \(N\), fix \(Y=\lceil C_0(L+1)^4\rceil\) as in the clean-prime construction. Take the first \(L\) primes of \([Y,2Y]\) coprime to \(2N\). For large inputs their number exceeds \(8L/\log_2 Y\). The elementary search is polynomial at this numerical \(Y\), with sufficient primes by the usual interval prime count for large inputs. For each \(q\) on the list and each unordered pair of distinct residues with product \(N\bmod q\) and both outside \(\{0,1,-1\}\), choose one ordering and construct one monic irreducible \(J\) taking those values at \(s,s+1\). The two-value irreducible count gives \(O(d)\) expected interpolation trials for **each prescribed pair** in this regime. Retain the verified \(J\) for its chart. There are at most \(O(LY)\) charts. [Prime bounds and irreducible interpolants](removing-trivial-factors-from-consecutive-evaluation-norms.md#a-uniform-finite-prime-condition)

For each nontrivial \(UV=N\) the integer \((U-V)(U^2-1)(V^2-1)\) is nonzero and has absolute value less than \(N^5\). Some listed prime avoids it, so the bank contains a chart with these residues, in one order. The blocked interpolation works for the actual retained \(J\) regardless of the other coefficients of that irreducible. This argument holds simultaneously for every positive nontrivial split of \(N\). Conversely in any chart a rational split of \(F(P)\) consists of two degree-\(d\) monic factors by irreducibility of \(F\). Their reductions are \(J\) and its distinct reflected irreducible. Their integer evaluations at \(s,s+1\) avoid the units, hence yield a proper divisor of \(N\). The bank can return a labeled uniform field in each requested chart, with the sum of the per-chart costs. This proof establishes support in the bank and a verified readout on a split. Its sampling law supplies no estimate of the probability of drawing such a split.
