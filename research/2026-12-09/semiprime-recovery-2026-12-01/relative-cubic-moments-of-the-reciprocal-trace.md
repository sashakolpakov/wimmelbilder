# Relative cubic moments of the reciprocal inverse-graph trace

Relative power sums determine the unordered triple of child-key traces. The resulting two- and three-word correlations admit a polynomial-bit affine-block contraction for supplied parent tuples. The outer parent-tuple sum remains charged; no factoring algorithm is asserted.

The kernel and trace are those of the [fixed bivariate receiver](fixed-bivariate-rational-trace-and-factorization.md):
\[
 C(z)=(1-z)^{-1},\quad \theta_z=z\,d/dz,\quad
 {\cal R}(X,Y)=-\frac{32}{3}\theta_X^3C(X)\theta_YC(Y),\qquad
 T_{M,N}=\sum_{x\in U(M)}{\cal R}(e_M(x),e_M([N/x]_M)).       \tag{1}
\]
Moduli are powers of three and \(3\nmid N\). This develops the root's relative-moment proposal from the [exact ternary lift](exact-ternary-lifts-of-the-reciprocal-trace.md); beta checked the local map and native separation.

## The exact two- and three-word invariants

Let \(Q=3^j\), \(j\ge1\), and set \(T_t=T_{3Q,N+tQ}\) for \(t=0,1,2\). For a canonical parent word \(xy=N+Q\ell\), use the lift note's notation
\[
 s=\pm1\equiv-N\pmod3,\quad b_0=[-\ell/x]_3,\quad
 U=e_Q(x),\quad V=e_Q(y),\quad
 Z=e_{3Q}(y-sx+Qb_0),\quad Z^3=VU^{-s}.
\]
For \(h=1,2\), put \(r_h=[-sh]_3\), \(k_h=(r_h+sh)/3\), and
\[
 L_h(x)=-32U^{k_h}Z^h
       [(r_h+3\theta_U)^3C(U)][(h+3\theta_V)C(V)].           \tag{2}
\]
Let \(\varepsilon_x=\pm1\equiv x\pmod3\). Changing the target to \(N+tQ\) multiplies \(L_h(x)\) by \(\omega^{\varepsilon_xht}\), where \(\omega=e_3(1)\). Consequently
\[
 A=3^5T_{Q,N},\quad
 B=\sum_{\substack{x\in U(Q),\ h\in\{1,2\}\\
                   \varepsilon_xh\equiv1\ (3)}}L_h(x),\quad
 C_1=\sum_{\substack{x\in U(Q),\ h\in\{1,2\}\\
                   \varepsilon_xh\equiv2\ (3)}}L_h(x),
 \qquad T_t=A+\omega^tB+\omega^{2t}C_1.                     \tag{3}
\]
The values \(T_t\) are real, so \(C_1=\overline B\). Writing \(P_a=\sum_{t=0}^2T_t^a\), elementary character orthogonality gives
\[
 P_1=3A,\qquad P_2=3A^2+6BC_1,\qquad
 P_3=3A^3+18ABC_1+3(B^3+C_1^3).                            \tag{4}
\]
These are relative Galois traces: the kernel of reduction from units modulo \(3Q\) to units modulo \(Q\) permutes the three target keys transitively, since \((1+uQ)^2N\equiv N+2uNQ\pmod{3Q}\).

The product \(BC_1\) is a double sum of words of opposite characters; \(B^3+C_1^3\) is a sum of triple-word products. Their total characters vanish, placing them in the lower cyclotomic field. Neither weighted correlation is supplied by \(P_1\).

The child values are the three roots of
\[
 z^3-3Az^2+(3A^2-3BC_1)z
       -(A^3-3ABC_1+B^3+C_1^3)=0.                          \tag{5}
\]
Equivalently its elementary coefficients are \(P_1\), \((P_1^2-P_2)/2\), and \((P_1^3-3P_1P_2+2P_3)/6\). Equation (5) is a receiver for supplied moments, not a source for them.

## A jointly acquired block for supplied parent words

More generally let \(M=QB\), \(Q=3^j\), \(B=3^k\), with \(1\le k\le j\). Fix a word count \(p\), and supply a tuple of canonical parent words
\(x_i y_i=N+Q\ell_i\), \(1\le i\le p\). Define modulo \(B\)
\[
 \alpha_i=x_i^{-1},\qquad \beta_i=-\ell_i\alpha_i,
 \qquad s_i=-y_i\alpha_i.
\]
For a common child target \(N+Qt\), the compatible lifts are exactly
\[
 x_i'=x_i+Qa_i,\qquad y_i'=y_i+Qb_i,\qquad
 b_i=[\beta_i+s_i a_i+\alpha_i t]_B,
 \quad 0\le t,a_1,\ldots,a_p<B.                            \tag{6}
\]
Indeed expansion of the product leaves
\(\ell_i+a_i y_i+b_i x_i+Qa_i b_i\equiv t\pmod B\), and \(B\mid Q\) kills the last term. All children are units. The parameter map is injective: the first coordinates recover all \(a_i\), and any second coordinate then recovers \(t\).

The actual block to contract is
\[
 K_p(\mathbf x)=\sum_{t=0}^{B-1}\sum_{\mathbf a\in[0,B)^p}
             \prod_{i=1}^p{\cal R}(e_M(x_i'),e_M(y_i')).     \tag{7}
\]
It is a fixed-dimensional affine-orbit sum with \(p+1\) integer parameters and \(2p\) angle axes. The [affine-orbit rational-phase source](../affine-orbit-traces-of-products-of-rational-phases.md) acquires (7) to absolute error \(2^{-b}\) in polynomial bit work for fixed \(p\), in particular \(p=1,2,3\). Its first theorem gives lattice polytopes in \(3p+1\) integer variables. Binary slopes in (6) enter the affine maps, not numerical polynomial degrees.

The pole gaps satisfy
\(|1-e_M(x_i')|,|1-e_M(y_i')|\ge4/M\). Each rational factor has fixed degree and height. The bound \(|{\cal R}|\le M^6\) gives total absolute block mass at most \(B^{p+1}M^{6p}\); thus only \(b+O(p\log M)\) accuracy guards are needed. The \(B^{p+1}\) parameters are not enumerated. The source was whole-read at 15533 bytes, SHA256 `3ce540ccd127543a47a1a08c2af3b05421bf675d37968678bb94bc31bcde7995`.

The remaining outer operation is exactly
\[
 \sum_{t=0}^{B-1}T_{M,N+Qt}^{\,p}
                   =\sum_{\mathbf x\in U(Q)^p}K_p(\mathbf x).\tag{8}
\]
There are \(\varphi(Q)^p\) parent tuples, including repetitions. Literal use of the acquired local contractor therefore has cost \(\varphi(Q)^p\operatorname{poly}(\log M,b,\operatorname{bitlen}N)\); give each call \(b+p\lceil\log_2Q\rceil+2\) fractional bits to control the total error. The varying inverses and carries in (6) are not fixed affine coefficients of one supplied polytope. At a balanced split \(Q\asymp\sqrt M\), this invoice is \(M^{p/2}\) up to bit factors and does not improve the existing whole-trace square-root baseline.

For \(B>Q\), the exact formula instead reads
\[
 b_i(a_i,t)=-\frac{\ell_i+a_i y_i-t}{x_i+Qa_i}\pmod B.       \tag{9}
\]
Its finite inverse expansion has degree at most \(\lceil k/j\rceil\) in \((a_i,t)\), including mixed terms \(t a_i^\nu\). The affine contractor does not acquire (9) or the outer sum (8).

## Native largest-root recovery and bit precision

Take \(N\ge2\), \(3\nmid N\), and the receiver's least ternary \(M\ge64N^2\); put \(Q=M/3\). Then \(Q\ge8N\). For a signed unit key \(r\), let \(a\) be its least positive signed representative and set \(\mathcal A_r=(\pi/M)^6T_{M,r}\). The fixed receiver proves
\[
 \mathcal A_r/2=\sigma_2(a)/a^4+E_r,
                      \qquad 0\le E_r<32/M^2.               \tag{10}
\]
For the native child, \(\mathcal A_N/2\ge N^{-2}\). The other two children have least signed representatives at least \(Q-N\), so
\[
 \mathcal A_{N+Q}/2,\ \mathcal A_{N+2Q}/2
 <2/(Q-N)^2+32/(9Q^2)<7/Q^2\le7/(64N^2).                  \tag{11}
\]
Hence the native trace is the unique largest root of (5). This labels only the stated native range; it does not start a recursion from \(Q=3\) for arbitrary \(N\).

The moment-to-root precision also costs only bits. Let \(H=8M^6\), so all three traces lie in \((0,H)\), and normalize the power sums by \(H^a\). The largest normalized root has separation at least \(g=2^{-16}N^{-2}\) from the other two, by (11) and \(\pi^6<1024\). Put \(\delta=(64H)^{-1}<g/4\). Normalized moment errors at most \(\vartheta=2^{-30}\delta g^2\), with the same allowance for arithmetic rounding, suffice. The three coefficient errors are bounded by \(32\vartheta\). On the radius-\(\delta\) circle around the largest true root, the true cubic has modulus at least \(\delta g^2/4\), exceeding the perturbation. Rouche's theorem gives one perturbed root there; the same argument gives exactly one in the larger radius-\(g/4\) disk. Every perturbed root has modulus at most eight; evaluating the true cubic there bounds its distance from some true root by \((2^{12}\vartheta)^{1/3}<g/4\). Thus the isolated root is still the largest real root. Rational cubic root isolation and a further \(1/(64H)\) output approximation give the native raw trace to error below \(1/16\). No separation between the two smaller roots is needed.

The moments have magnitude at most \(3H^a\), and \(\log(1/\vartheta)=O(\log M+\log N)\). Supplying their raw absolute errors at most \(\vartheta\) is sufficient after normalization. If (8), for \(p=1,2,3\) and \(B=3\), were acquired in all-input \(L_N[1/4,O(1)]\) work, the fixed receiver would recover \(\sigma_2(N)\) and complete factorization. The weighted parent-tuple sums remain unacquired. No target evaluations were run.
