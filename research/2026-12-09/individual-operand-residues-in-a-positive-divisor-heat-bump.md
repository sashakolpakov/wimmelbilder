# Individual operand residues in a positive divisor heat bump

Let \(H\) be a power of three, \(c_-\sqrt N\le H\le c_+\sqrt N\) for fixed positive constants, \(N\ge2\), \(M=dH\), and \((N,M)=1\). Independently supply two residues \(a,b\bmod k\) with \(k\ge1\), and put \(P=\operatorname{lcm}(M,k)\), \(g=(M,k)\). The filter keeps ordered positive operands with
\[
        xy\equiv N\bmod M,\qquad x\equiv a\bmod k,\qquad y\equiv b\bmod k. \tag{1}
\]
If \(ab\not\equiv N\bmod g\), both sums below are zero. The residues may be nonunits modulo \(k\) when they satisfy this compatibility test. A single specified operand residue is obtained by summing over the \(k\) possibilities for the other one, with corresponding precision guards.

For rational marks \(\lambda,\mu\), set \(L_*=1+|\lambda|+|\mu|\), \(h=(\log2)/N\), and
\[
       w(n)=[4e^{-hn}(1-e^{-hn})]^K,\qquad F(x,y)=(\lambda x+\mu y)w(xy).
\]
Given an integer precision \(p\ge0\), choose an integer \(K\ge C(p+\log(2N)+\log(2kL_*))\), with sufficiently large \(C\) depending only on \(c_\pm\). Let \(A=\lfloor N/(PK)\rfloor\). The **uncut sum** of \(F\) over (1) and the **restricted sum** over (1) with both \(x,y>A\) are individually computable to absolute error \(2^{-p}\) in deterministic bit work polynomial in \(d,k,K,p,\log(2N)\) and the written mark lengths. The target weight \(w(N)=1\). In particular, \((\lambda,\mu)=(1,0)\) gives the usual divisor mark on a single ordered pair of operand classes. Nonnegative marks give nonnegative summands. The work charges the numerical parameters \(d,k,K\).

The cutoff satisfies \(N/(dkHK)-1\le A\le N/(dHK)\). We can also take the larger cutoff \(A=\lfloor N/(MK)\rfloor\) provided \(K\ge C(P/M)^2(p+\log(2N)+\log(2kL_*))\). For \(d,k,K=N^{o(1)}\) both cutoffs have size \(N^{1/2-o(1)}\). The construction evaluates the balanced part on the modular product graph and its two small-operand parts on progressions. [Unmarked positive heat bump and its row transforms](bulk-subtraction-of-small-factors-in-a-positive-heat-bump.md)

## A compact window on the balanced operands

If \(N/(PK)<2\), then \(N\ll(dkK)^2\). Direct enumeration of products up to \(C_1 N\) costs polynomial work in the charged parameters. The tail is negligible since \(|F|\le L_*xy\,4^K e^{-hKxy}\) and there are at most \(n\) pairs of product \(n\). With fixed \(C_1\) sufficiently large, its sum is \(O(L_*N^3 4^K e^{-C_1(\log2)K/2})<2^{-p-4}\). This branch also covers the larger-cutoff option. Henceforth \(A\ge N/(2PK)\).

Set \(B_0=\lceil 2C_1N/A\rceil\). Both \(P/A\) and \(B_0/A\) are polynomially bounded in \(d,k,K\), since \(P\le dkH\) and \(H\asymp\sqrt N\). Use a lower gate \(\chi(x)\) rising from zero at \(A/2\) to one at \(A\), constant on the two exterior intervals. Use an upper gate \(\theta(x)\) decreasing from one at \(B_0\) to zero at \(2B_0\). For each transition use a linearly rescaled step
\[
 {\cal B}_s(z)=\frac{\int_0^z [u(1-u)]^s\,du}{\int_0^1[u(1-u)]^s\,du},\qquad 0\le z\le1 .
\]
This is a rational polynomial of degree \(2s+1\), between zero and one, with derivatives through order \(s\) matching its constant extensions. Take \(s\) to be a sufficiently large constant times \(1+p+K+\log(2NdkL_*)\), rounded up. Let \(T_c\) be the compact sum of \(F(x,y)\chi(x)\chi(y)\theta(x)\theta(y)\) over (1).

Apply the product-weight case of the balanced-window Fourier terminal to the box \([A/2,2B_0]^2\). Its numerical parameter \(1+\max xy/N\le1+4B_0^2/N\) is polynomial in \(d,k,K\), since \(A\ge N/(2PK)\) and \(P\le dkH\). The common real polynomial approximation to \(w(xy)\) therefore has polynomial degree. To bound its pointwise error one may charge \(L_0=(1+2L_*B_0)(2+2B_0)^2\) for the mark norm and number of sites. The shortest grid width is at least \(A/2\) because \(B_0\ge2A\) for the stated sufficiently large \(K\). Normal jets of the gates match and remain matched after multiplication by the common approximant. The Fourier cutoff charges \(P/A\) and the square of the total polynomial degree. Its logarithm and the log of the mark bound times box area are \(O(s)\), so the constant in the choice of \(s\) can satisfy the terminal's truncation inequality (1). This prices \(T_c\) to \(2^{-p-O(1)}\), including mixed derivatives and retained Fourier integrals. [Fine balanced windows, product weights and positive gates](fine-balanced-windows-on-the-modular-product-graph.md#product-weights-and-positive-gates)

For clarity about the arithmetic, before enforcing the two small residues, a harmonic \((u,v)\bmod P\) on the lifted product graph is zero unless \(P/M\) divides both \(u,v\). Otherwise its value is \((P/M)^2{\rm Kl}_M(u/(P/M),Nv/(P/M))\) in the positive-exponent convention. The \(k^2\) additive-character terms for \(x=a,y=b\bmod k\) only shift these harmonics and supply known unit phases and a factor \(1/k^2\). The modulus \(M\) consists of a power of three and the numerically charged \(d\). This permits known prime-power complete-sum evaluation after factoring \(d\), including nonunit frequencies. The congruences are imposed on the ordered operands separately.

## Exact lower endpoints and the two small-operand sums

Omitting the upper gates from \(T_c\) costs less than \(2^{-p-4}\) after increasing the fixed constants: with both lower gates nonzero and one operand greater than \(B_0\), the product exceeds \(A B_0/2\ge C_1 N\). The same tail comparison as above applies. To restore the exact lower endpoints, use \(D_A(x)=\chi(x)\mathbf1_{x\le A}\). Then \(\mathbf1_{x>A}=\chi(x)-D_A(x)\) at every positive site, including \(x=A\). Multiplying the identities in the two axes shows that the restricted sum equals \(T_c\) minus the two full small-axis sums with single multipliers \(D_A(x)\) and \(D_A(y)\), up to the upper tail and three terms supported in \(x,y\le A\). For example those three multipliers are \(D_A(x)(1-\chi(y))\), \(D_A(y)(1-\chi(x))\), and \(D_A(x)D_A(y)\). For the uncut sum, add instead the two small-axis sums with multipliers \(1-\chi(x)\) and \(1-\chi(y)\), subtracting the overlap \((1-\chi(x))(1-\chi(y))\). These two small-axis sums have their other operand unrestricted. In either case the square corrections total at most
\[
                  3L_* A^3(4hA^2)^K < 2^{-p-4},
\]
since \(A^2\le N/(c_-^2d^2K^2)\). This estimate includes the diagonal without assuming equal marks or equal residue classes.

Write \(T(x)\) for either small-axis multiplier, supported at positive \(x\le A\). For a fixed such \(x\), eligibility requires \(x\equiv a\bmod k\) and \((x,M)=1\). Under the previously checked condition \(ab\equiv N\bmod g\), the two constraints \(y\equiv Nx^{-1}\bmod M,\ y\equiv b\bmod k\) specify exactly one class modulo \(P\). The zero mode of the sum over this class with mark \(\lambda x+\mu y\) is
\[
                 \frac{T(x)}P\left[\lambda I(0)+\frac{\mu}{x^2}I_1(0)\right], \tag{2}
\]
where \(I(\nu),I_1(\nu)\) are the Fourier transforms of \(w(v)\mathbf1_{v>0}\) and \(v w(v)\mathbf1_{v>0}\). For the \(y\)-small sum, interchange \(a,b\), \(\lambda,\mu\), and the operand names. This is why no symmetry of the small classes is needed.

In the default cutoff, the product formula for \(I\) gives \(|I(\ell/(Px))|\le I(0)(4|\ell|)^{-K-1}\) for \(x\le A,\ \ell\ne0\), and \(|I_1(\nu)|\ll N|I(\nu)|\). The row-summation error from all the dropped nonzero harmonics in both axes is \(O(L_*N^2 4^{-K})\). In the larger-cutoff case put \(s_0=P/M\). The ratio for \(I\) is at most \((1+(4\ell/s_0)^2)^{-(K+1)/2}\). For \(1\le|\ell|\le s_0\), each ratio is \(\ll e^{-cK/s_0^2}\). For \(|\ell|>s_0\), sum \((4|\ell|/s_0)^{-(K+1)}\) to get \(O(s_0 4^{-K})\). Thus \(O(L_*N^2s_0e^{-cK/s_0^2})\) suffices for both axes. The stated lower bounds on \(K\) make the applicable error less than \(2^{-p-4}\). [Beta products and the Poisson row, equations (3)–(4)](bulk-subtraction-of-small-factors-in-a-positive-heat-bump.md#poisson-summation-on-the-smaller-operand)

To sum (2), expand \(\mathbf1_{(x,M)=1}\) by Möbius inversion. For each divisor \(j\mid M\), intersect \(x=0\bmod j\) and \(x=a\bmod k\), yielding either an empty support or a single progression by the ordinary generalized CRT. Factor \(d\) by trial division; the divisor inventory for \(M\) has size at most \(\tau(d)(1+\log_3 H)\). On each owned constant or transition piece, \(T(x)\) is a polynomial of degree at most \(2s+1\) with polynomial coefficient bit lengths. The sum of \(T(x)\) along a clipped progression uses exact polynomial power sums. To sum \(T(x)/x^2\), also split into dyadic panels \([u,2u)\) and Taylor expand \(x^{-2}\) around \(3u/2\); the relative remainder is \(O((v+2)3^{-v})\) at degree \(v\). Since \(|T(x)|\le1\), multiplying the pointwise error by \(T(x)\) preserves its absolute bound. Summing each resulting polynomial on the actual progression uses rational arithmetic of polynomial bit length, even if only one endpoint is eligible. The same construction applies in the other axis. The explicit beta values at zero have sizes \(I(0)\ll N,\ I_1(0)\ll N^2\); their factorials and rational harmonic factors use polynomial bit work in \(K,p,\log N\).

Choose the internal numerical tolerances so the compact-window evaluation, the two weighted zero-mode sums and their final addition together cost less than \(2^{-p-2}\) absolute error. In the small-axis calculations \(p+O(s+\log(2NdkL_*))\) guard bits suffice by the displayed absolute bounds, the divisor inventory and \(O(\log(2N))\) panels. Adding the omitted upper tail, small-square terms and nonzero row harmonics gives the claimed accuracy. The output measures the specified actual operand classes over the full progression of products, including aliases with \(xy\ne N\).
