# Polynomial operations on full-residue Fourier profiles

A compact modular-product source also prices polynomial operations performed **within each full operand residue**, followed by summation over all residues. A common bivariate Laurent representation lets determinants and adjugate numerators be compiled without a factorial term list or a numerical modulus scan. This is an absolute-error source. It does not make rank tests, division by an unknown moment determinant, or extraction of a central atom automatic. The joint compiler was proposed in the current root discussion; the error and determinant bookkeeping below were independently challenged by the beta supplier reviewer.

## Inputs and absolute-error contract

Let \(N\ge2\) and \(m\ge1\) be integers, put \(M=3^m\), and assume \((N,M)=1\). Supply \(s\) compact weights \(F_i\) under the [balanced-window source](../fine-balanced-windows-on-the-modular-product-graph.md). For a unit residue \(r\bmod M\), set
\[
 a_i(r)=\sum_{\substack{x,y\in\mathbb Z\\xy\equiv N\ (M)\\x\equiv r\ (M)}}F_i(x,y).
                                                               \tag{1}
\]
Nonunit residues have value zero and are omitted from every sum below. The weights may be complex. Each input retains that source's actual grid, numerical degrees and seam orders, supremum and coefficient bounds, transition-width ratios, and any expressly priced analytic compilation. No hard canonical cutoff is added.

Supply a polynomial \(H(z_1,\ldots,z_s)\) with rational complex coefficients, numerical total degree at most \(d\), and a bound \(C\ge\max(1,\|H\|_{\mathrm{coeff},1})\). It may be written as a coefficient list or as an arithmetic circuit using addition, subtraction, multiplication and division by nonzero **supplied rational constants**. For a circuit charge its written size, numerical maximum intermediate degree \(D\ge d\), and a supplied upper bound \(2^K\) for the coefficient norm of every intermediate polynomial in the formal variables. Charge also the written constant heights. Thus large canceled intermediate expressions are not free. A circuit without such bounds is outside this contract. For a coefficient list take \(D=d\) and \(K=\lceil\log_2 C\rceil\). Conjugated inputs can be supplied as additional profiles.

For every ternary residue class \(\mathcal B=\{r:r\equiv r_0\pmod{3^v}\}\), \(0\le v\le m\), the operation acquires
\[
             \sum_{\substack{r\in\mathcal B\ (M)\\3\nmid r}}
                        H(a_1(r),\ldots,a_s(r))                    \tag{2}
\]
to absolute error \(2^{-b}\). Its work is polynomial in the input/source invoices, \(s,D,K,b,m\), the coefficient and constant heights, and the common **numerical** Fourier cutoff \(F_0\) needed at the guarded precision below. No numerical \(M\) is charged. The degree of a high-order moment, a long circuit, and a large cutoff remain charged. The result is not a relative-error or spectral-conditioning theorem.

## One shared Laurent representation

Use \(e(t)=e^{2\pi it}\) and the Fourier convention of the compact source. Put
\[
 X_r=e(r/M),\quad Y_r=e(Nr^{-1}/M),\qquad
 P_i(X,Y)=M^{-2}\sum_{|u|,|v|\le F_0}
       \widehat F_i(u/M,v/M)X^uY^v.                                \tag{3}
\]
The coefficients will be approximated by dyadics. Full residue \(r\) fixes both operands modulo \(M\); hence Poisson summation gives (1) with the infinite version of (3). In particular its finite coefficient is exactly \(e_M(ur+Nv r^{-1})\), not a restricted sum with an extra lifting factor.

If the discarded absolute Fourier sum of input \(i\) is \(E_i\), its total error over all unit residues is at most \(\varphi(M)E_i/M^2\le E_i/M\). Coefficient errors are controlled by the same count: an error \(\eta\) in a coefficient of the Laurent polynomial itself contributes at most \(M\eta\) to the joint error. Thus the shared integral compiler, with \(O(\log M)\) additional coefficient guards, acquires dyadic polynomials such that
\[
             \sum_{i=1}^s\sum_{r\in U(M)}
                   |a_i(r)-P_i(X_r,Y_r)|\le\delta.                 \tag{4}
\]
This is the joint-error argument of the [compact-prefix source](compact-vectors-of-operand-prefix-masses.md), applied directly at full residues; it does not invoke that source's sparse-prefix theorem beyond its allowed depth. The origin-centered cutoff in (3) is essential to the dense-degree invoice here.

Acquire a rational \(T\ge1\) bounding the absolute values of both the actual profiles and their approximants. For example the supplied supremum of each weight times the number of integer sites in its bounding rectangle bounds the actual profile. Increasing the maximum of these bounds by two suffices when \(\delta\le1\). These bounds have polynomial written bit lengths; a loose bound is enough. On the polydisk of radius \(T\), the monomial telescoping identity gives
\[
 \sum_{r\in U(M)}|H(a(r))-H(P(r))|
          \le d C T^{d-1}\delta\quad(d\ge1).                       \tag{5}
\]
Indeed each monomial difference is at most its degree times \(T^{d-1}\) times the sum of the input differences at that residue. For requested output error \(\varepsilon\), choose \(\delta\le\min(1,\varepsilon/[8dCT^{d-1}])\). Its logarithmic precision cost is \(b+O(1)+\log C+\log(d+1)+(d-1)\log T\). A constant \(H\) is handled directly by counting the allowed unit residues.

Substitute the acquired \(P_i\)'s into the written expression for \(H\), using dense bivariate Laurent arithmetic. Every exact intermediate support lies in \([-DF_0,DF_0]^2\). After each rounded gate truncate to this box; the exact output has no discarded coefficient, so truncation cannot increase its coefficient-norm error. Each convolution needs only a constant-factor larger temporary box. Addition and convolution therefore use polynomially many scalar operations; no expansion over all choices of input monomials is needed. If \(V\ge1\) bounds the coefficient norm of every \(P_i\), an intermediate formal coefficient bound \(2^K\) gives composed norm at most \(2^K V^D\). This pays the logarithmic numerical guards. Use rounded dyadic coefficient arithmetic, not an assumption that exact intermediate denominators are short. Put \(U=2^K V^D\), and let \(A_0\ge1\) bound the absolute reciprocals of the supplied divisors and all supplied constants. Addition, multiplication and division by a constant propagate coefficient-norm errors by at most \(\lambda=4(1+U+A_0)\) per gate while errors stay below one. For a circuit of length \(s_0\), rounding each gate in coefficient norm to \(\zeta/[2(s_0+1)\lambda^{s_0+1}]\), and rounding standalone constant inputs with the same guarded allowance, keeps the final coefficient error below \(\zeta\). Each division uses its exact supplied rational divisor before output rounding; it does not divide by an approximation to that divisor. Each gate has polynomially many slots; divide its allowance by that count for scalar rounding. Choosing \(\zeta\le\varepsilon/(8M)\) costs only polynomially many bits in the charged parameters. This covers circuits with very small canceled intermediates without expanding their exact denominators. Final cancellation is never used to infer an intermediate bound.

Write the resulting Laurent polynomial as \(Q(X,Y)=\sum q_{uv}X^uY^v\). Its complete sum is
\[
 \sum_{r\in U(M)}Q(X_r,Y_r)
             =\sum_{u,v}q_{uv}\,\operatorname{Kl}_M(u,Nv).          \tag{6}
\]
There are at most \((2DF_0+1)^2\) possible exponents. Complete sums at the known power of three are acquired by the local stationary formulas, including common valuations, the zero mode and the prime-modulus mixed case. The absolute bound is \(M\). Evaluate the normalized sums to absorb \(M\), the number of coefficients and \(\|Q\|_{\mathrm{coeff},1}\); the needed extra bits are logarithmic in these quantities. This and coefficient-rounding allowances use the remaining error budget. Equation (5) bounds the difference from the actual nonlinear expression, including on every restricted class.

## Subtrees, determinants and positive laws

For a class \(\mathcal B\) modulo \(L=3^v\), replace each complete sum in (6) by
\[
 \sum_{\substack{r\bmod M\\3\nmid r\\r\equiv r_0\ (L)}}
                  e_M(ur+Nv r^{-1}).                              \tag{7}
\]
One restricted complete Kloosterman terminal acquires this sum. Divide common three-powers from the two numerators first. If the remaining modulus is at most \(L\), the phase is constant on the class. Otherwise use the stationary roots when the class period is at most the square root of that modulus, and the affine inverse expansion when it is larger. The reduced modulus-three case is evaluated on its two units; a constant phase counts the actual unit class. These are precisely the complete-ball branches of the [shifted-prefix source](shifted-frequency-prefix-vectors-and-ternary-sampling.md). They apply for **every** \(0\le v\le m\), independently of the earlier sparse representation's restriction on prefix depth. Each terminal has polynomial bit cost and absolute bound \(M\). The same Fourier polynomial therefore supplies all queried subtree sums, without compiling a new physical weight on a sharp cutoff.

In particular, a \(k\times k\) Hankel determinant formed from supplied moments has formal degree \(k\) and coefficient norm at most \(k!\). Its adjugate entries have degree \(k-1\) and coefficient norm at most \((k-1)!\). Neither list need be expanded. For a polynomial matrix \(A\), compute the characteristic coefficients by Newton's recurrence
\[
 c_0=1,\qquad c_j=-\frac1j\sum_{\ell=1}^j
                  c_{j-\ell}\operatorname{tr}(A^\ell),\qquad
                        \det A=(-1)^k c_k.                        \tag{8}
\]
This uses polynomially many ring operations and divisions only by the supplied integers \(1,\ldots,k\). Computing minors by the same recurrence also costs polynomial work. For entries that are individual input variables, the intermediate degrees are at most \(k\), and elementary counting of matrix products and the recurrence bounds their coefficient-norm logs by \(O(k\log(k+2))\). Thus these are admissible circuits. If matrix entries are themselves supplied polynomial expressions, their actual degree and coefficient-growth bounds are charged. The resulting sums are sums of within-residue determinants or numerators; they are not determinants of the globally summed matrix.

There is also a conditional sampler. Suppose the actual values
\(g_r=H(a_1(r),\ldots,a_s(r))\) are real and nonnegative, and supply \(Z_*>0\) with \(Z_*\le Z:=\sum_{r\in U(M)}g_r\). Build one fixed Laurent polynomial approximating this vector in joint \(\ell^1\) error \(\delta\), allocating \(\delta/4\) to (5) and coefficient error at most \(\delta/(4M)\); retain its root-of-unity evaluations as exact symbolic descriptors. Query its three child sums by (7), each to deterministic absolute error \(\nu=\delta/M\), clip negative real estimates to zero and normalize. If all three clipped child estimates vanish, choose a child arbitrarily. Set
\[
                 \delta\le\frac{\epsilon\min(1,Z_*)}{8(m+1)}.       \tag{9}
\]
The fixed-global-error proof of the shifted-prefix sampler gives total variation error at most \(2m\delta/Z<\epsilon\): at every level the errors from the fixed vector sum to at most \(\delta\), and the counterfactual numerical errors over at most \(M\) child balls sum to at most \(M\nu=\delta\). Only \(O(m)\) queries on the sampled path are performed. This proof needs no lower bound on the mass of each visited node. Exact rational coins for the rounded masses have polynomial expected cost. The precision includes \(\log^+(1/Z_*)\); positivity and this normalization bound are hypotheses, not outputs of polynomial compilation.

Put \(Q_N=(\log N)^{1/4}(\log\log(3N))^{3/4}\). For \(M\asymp\sqrt N\), each sampled full residue may be tested for a proper divisor by the [unfactored-period receiver](../divisor-search-in-an-affine-lattice-with-unfactored-period.md), with cost \((1+N^{1/4}/M)\operatorname{poly}(\log N)\). A promised true-label probability \(\eta\), sampling error at most \(\eta/4\), and independent draws give expected \(O(1/\eta)\) completions. Thus the whole source retains the quarter-scale price when all displayed input and numerical invoices, normalization bits and \(1/\eta\) have that price. It does not provide a useful polynomial \(H\), its positivity, or its true-label mass on every input.

## Density of an origin-centered positive law

There is an additional limitation on the conditional sampling application, supplied by the root and independently checked by the convex supplier reviewer. Let \(D_1\ge1\) be an integer with \(D_1^2\le\sqrt M/256\), and write \(R_1=(2D_1+1)^2\). On the full unit graph, the features
\(\chi_{uv}(r)=e_M(ur+Nv/r)\), \(|u|,|v|\le D_1\), have Gram diagonal \(2M/3\). Every off-diagonal entry is a complete Kloosterman sum. If \(g=3^t\) is the common valuation factor of its nonzero frequency difference, the elementary local stationary formula gives magnitude at most \(4\sqrt{Mg}\). For a fixed row, at most \(16D_1^2/9^t\) differences have common valuation \(t\), including a harmless upper count of boundary cases. Indeed each coordinate has at most \(2D_1/3^t+1\le4D_1/3^t\) choices when \(3^t\le2D_1\). No nonzero difference is divisible by a larger common power. Thus the off-diagonal absolute row sum is below
\[
 64D_1^2\sqrt M\sum_{t\ge0}3^{-3t/2}<80D_1^2\sqrt M<M/3.
\]
Gershgorin gives \(\lambda_{\min}\ge M/3\). If \(f=\sum c_{uv}\chi_{uv}\), then
\(\|f\|_\infty\le\sqrt{R_1}\|c\|_2\) and
\(M\|c\|_2^2/3\le\|f\|_2^2\le\|f\|_\infty\|f\|_1\). Cancelling the nonzero maximum proves, for every complex \(f\) in this span,
\[
                    \|f\|_\infty\le\frac{3R_1}{M}\|f\|_1.          \tag{10}
\]
The zero function is immediate. No nonnegativity of \(f\), sum-of-squares form, or coefficient-height restriction is used.

Suppose an actual nonnegative vector \(g\) has total \(Z>0\), and \(\|g-f\|_1\le\delta\). For every target set \(\mathcal T\subseteq U(M)\),
\[
 \frac{\sum_{r\in\mathcal T}g_r}{Z}
 \le\frac{3R_1|\mathcal T|}{M}(1+\delta/Z)+\delta/Z.                 \tag{11}
\]
Apply this to the compiled polynomial when its final support lies in \([-D_1,D_1]^2\); one may use the charged bound \(D_1=DF_0\). At \(M\asymp\sqrt N\), \(D_1=\exp(O(Q_N))\), and \(|\mathcal T|\le\tau(N)=N^{o(1)}\), the first term is \(N^{-1/2+o(1)}\), apart from the displayed approximation factor. Choosing \(\delta/Z\) below a desired visibility threshold shows that these positive origin-band laws cannot supply an all-input \(\exp(-O(Q_N))\) label-mass promise at that bandwidth. This does not exclude information from signed aggregate values, translated frequency families, or other representations. Arbitrary binary carrier shifts are not inherited by the present compiler: products of many shifted supports can create a large sumset, whose actual numerical bounding box would have to be charged.

## What finite-support moments do and do not extract

Take positive within-residue moments \(m_j(r)=\sum_z w_z t_z^j\). Even when each compact physical box has only polynomially many lifts per full residue, moment rank and a central-atom indicator are different operations from polynomial compilation. The earlier [small-support moment receiver](../product-residual-moments-and-certified-prefix-counts.md#exact-counting-when-there-are-few-residual-values) acquires a monic annihilator after detecting its degree. For residual nodes with central value zero, if \(p(0)=0\), the indicator on the support is \(p(z)/(z p'(0))\); if \(p(0)\ne0\), the zero mass is zero. This uses a rank/zero branch and a support-dependent division. Replacing moments by their fine absolute approximations does not automatically decide those branches or condition the division. Summing all determinant and adjugate numerators by (6) does not perform them residue by residue.

A narrow actual-input example separates an exact per-residue polynomial indicator from the new source. Let \(M=3^m\to\infty\), \(3\nmid N\), \(N\asymp M^2\), and suppose a proper pair of \(N\) lies in \([M/6,M]^2\). Such inputs include balanced semiprimes with both primes in \([M/3,M/2]\) for arbitrarily large \(M\). Supply an eligible tensor plateau gate equal to one on \([M/6,M]^2\), with outer support \([M/8,25M/24]^2\), and choose its polynomial transition order for the requested source precision. Each outer axis interval has length \(11M/12<M\), so every full unit residue has at most one physical pair. Among the \(2M/3\) canonical unit pairs \((r,Nr^{-1}\bmod M)\), removing those with either coordinate below \(M/6\) removes at most \(M/3+O(1)\). At least \(M/3-O(1)\) pairs remain on the plateau.

Use the numerical-order heat moments \(m_j(r)=G(x,y)b(xy)^j\), where
\[
 b(n)=4e^{-hn}(1-e^{-hn}),\qquad h=(\log 2)/N.                         \tag{12}
\]
They are eligible compact product weights at their explicitly charged orders. On a plateau residue they equal \(b(n)^j\), including \(m_0=1\). For \(n\le M^2\), a product value has at most \(\tau(n)=M^{o(1)}\) ordered representations, uniformly; the elementary uniform divisor estimate therefore leaves \(M^{1-o(1)}\) distinct product values. The real function \(b\) is strictly increasing below \(N\) and strictly decreasing above it, so at most two positive product values give the same \(b\). Its unique central value is \(b(N)=1\).

Consequently a supplied polynomial \(H(m_0,\ldots,m_t)\) that is **exactly** the central indicator separately at every occupied residue must, after substitution \(m_j=z^j\), give a univariate polynomial \(P(z)\) with \(P(1)=1\) and \(M^{1-o(1)}\) distinct noncentral zeros. Its weighted moment degree
\[
          \Delta=\max_{\text{monomials }\prod m_j^{e_j}}
                          \sum_j j e_j                            \tag{13}
\]
must therefore be \(M^{1-o(1)}\). This applies even to input-dependent coefficients. It concerns exact unmarked per-residue polynomial indicators for this actual family. It does not exclude an aggregate signed cancellation, approximate filters, additional informative marks, a supplied-support Lagrange formula with its own degree and conditioning, or a different arithmetic identity. In particular it is not a factoring lower bound.

The positive output is the joint polynomial/subtree compiler and its conditional normalized law. Acquiring a universally useful nonlinear filter remains separate; no all-input factoring theorem is claimed.
