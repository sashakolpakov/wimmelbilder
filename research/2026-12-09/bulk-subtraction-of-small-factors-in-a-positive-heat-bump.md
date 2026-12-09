# Bulk subtraction of small factors in a positive heat bump

Let \(N\ge2\), let \(H\) be a power of three with \(c_-\sqrt N\le H\le c_+\sqrt N\) for fixed positive constants, and let \(d\ge1\) be an integer. Put \(M=dH\) and assume \((N,M)=1\). The integer \(d\) may share prime factors with \(H\). Its **numerical value** is charged. Given an absolute precision \(2^{-b}\), \(b\ge0\), choose an integer \(K\ge C(b+\log(2N))\), with \(C\) sufficiently large in terms of the band constants. Set
\[
 h=\frac{\log 2}{N},\quad
 w(n)=\bigl[4e^{-hn}(1-e^{-hn})\bigr]^K,\quad
 A=\left\lfloor\frac{N}{MK}\right\rfloor .
\]
There is a deterministic approximation, within \(2^{-b}\), to the **positive** marginal
\[
 S_{>A}=\sum_{\substack{x,y>A\\xy\equiv N\bmod M}}x\,w(xy),           \tag{1}
\]
using \(\operatorname{poly}(d,K,b,\log(2N))\) bit operations. In the ordered sum, a pair \(x<y\) appears in both orientations and contributes \(x+y\) times the weight. A square contributes its single divisor. The multiplier at \(xy=N\) is exactly one. The accuracy is absolute on this center-normalized scale. The lower bound on each operand is \(A+1\), with
\[
 \frac{\sqrt N}{c_+dK}-1 \ \le A\le \frac{\sqrt N}{c_-dK}.
\]
In particular, for \(d,K=N^{o(1)}\) this removes all smaller-factor rows through a cutoff \(N^{1/2-o(1)}\). The computation sums their contribution without a loop of length \(A\).

## The full marginal from positive heat times

For \(Z>0\) write \(T_{M,N}(Z)=\sum_{n\ge1,\ n\equiv N\ (M)}\sigma_1(n)e^{-Zn}\). The uncut operand sum in (1) is exactly
\[
 T_{\rm full}=4^K\sum_{j=0}^{K}(-1)^j\binom Kj
                           T_{M,N}((K+j)h).                            \tag{2}
\]
The sum of absolute coefficients is \(8^K\), requiring \(b+3K+O(1)\) absolute bits per marginal. The projected heat identity expresses \(M T_{M,N}(Z)\) in its elementary Ramanujan terms and dual sums, one for each conductor \(c\mid M\). The latter have coefficients \(\sigma_1(u){\rm Kl}_c(N,u)\), decay \(\exp(-4\pi^2u/(c^2Z))\), and prefactors bounded by \(4\pi^2/(c^2 Z^2)\). This is an evaluation of the actual divisor series. [Projected heat identity, equation (3), and complete-sum algorithms](whole-residue-classes-of-modes-in-a-large-gaussian-cusp-row.md#evaluating-the-projected-heat-series)

Here \(M^2Z\ll d^2K\) and \(1/Z\ll N\) uniformly at all \(K+1\) times. The bound \(\sigma_1(u)\le u^2\), the trivial bound \(|{\rm Kl}_c(N,u)|\le c\), and the exponential tail permit a common dual cutoff
\[
 C_1(1+d^2K)\bigl(b+K+\log(2N)+\log(2dK)+1\bigr).
\]
A sieve provides all retained divisor sums. Factor \(d\) by trial division and include the power of three in the same factorization of \(M\). There are at most \(\tau(d)(1+\log_3 H)\) conductors. The linked local formulas price each complete sum at odd prime powers in polynomial work in the numerical prime base and bit lengths, including nonunit \(u\). Any dyadic local modulus divides \(d\) and may be enumerated. All elementary factors have polynomial bit lengths or use ordinary absolute evaluation of exponentials. The time \(h\) can be computed with polynomially many guard bits: on relative neighborhoods of the nodes with \(Z'\ge Z/2\), \(|T'_{M,N}(Z')|\le\sum_{n\ge1}n^3e^{-Z'n}\ll(1+1/Z)^4\). This pays the rounding of the heat times at the precision needed in (2).

## Poisson summation on the smaller operand

Extend \(w(v)\) by zero for \(v\le0\). Define \(I(\nu)=\int_0^\infty w(v)e^{-2\pi i\nu v}\,dv\) and \(I_1(\nu)=\int_0^\infty v w(v)e^{-2\pi i\nu v}\,dv\). Substitution of \(z=e^{-hv}\) into the integrals gives
\[
 I(\nu)=\frac{4^K}{h}\frac{K!}{\prod_{j=K}^{2K}(j+2\pi i\nu/h)},\qquad
 I_1(\nu)=\frac{I(\nu)}{h}\sum_{j=K}^{2K}\frac{1}{j+2\pi i\nu/h}.     \tag{3}
\]
The first integral is a beta integral with integer second argument \(K+1\); the second follows by differentiating the product. In particular \(I(0)=4^K/[hK\binom{2K}{K}]\ll N\), since the largest binomial coefficient in its row is at least \(4^K/(2K+1)\). Equation (3) gives \(|I_1(\nu)|\ll N|I(\nu)|\) for real \(\nu\).

Fix \(1\le x\le A\). A row is present exactly when \((x,M)=1\), and the positive \(y\)'s are then the class \(a_x=Nx^{-1}\bmod M\). Poisson summation gives
\[
 \sum_{\substack{y\ge1\\y\equiv a_x\ (M)}}(x+y)w(xy)
 =\frac1M\sum_{\ell\in\mathbb Z} e^{2\pi i\ell a_x/M}
 \left[I\!\left(\frac{\ell}{Mx}\right)
                +\frac{1}{x^2}I_1\!\left(\frac{\ell}{Mx}\right)\right].    \tag{4}
\]
Indeed \((x+y)\,dy=(1+v/x^2)\,dv\) with \(v=xy\). The zero extension vanishes to order \(K\) at zero. For \(K\ge2\) the periodization is continuous with exponential tails, and (3) makes its Fourier series absolutely convergent. This proves (4) pointwise.

For \(\ell\ne0\) and \(x\le N/(MK)\), each factor in (3) satisfies
\[
 \frac{2\pi|\ell|}{Mxh j}\ge\frac{\pi|\ell|}{\log 2}>4|\ell|,
 \qquad K\le j\le 2K.
\]
Consequently \(|I(\ell/(Mx))|\le I(0)(4|\ell|)^{-(K+1)}\). Summing the nonzero modes in (4) over every eligible \(x\le A\) costs at most \(C_2 N^2 4^{-K}\) in absolute error, using \(A\le N\) and \(\sum_{x\ge1}x^{-2}<2\). No inverse phases are needed for this bound.

It remains to account for the square \(x,y\le A\). In the full sum over \(x\le A\) with mark \(x+y\), the excess over the desired contribution of all pairs with \(\min(x,y)\le A\) is precisely \(\sum_{x,y\le A,\ xy\equiv N\ (M)}xw(xy)\), by symmetry, including the diagonal. On this square \(xy\le A^2\le N/(c_-^2d^2K^2)\). Since \(1-e^{-hxy}\le hxy\), the excess is at most \(A^3(4hA^2)^K\ll N^3 4^{-K}\) once \(K\) exceeds a constant depending on \(c_-\). For sufficiently large \(C\), the two analytic errors together are below \(2^{-b-2}\). The empty case \(A=0\) leaves only (2).

## Computing the bulk and the remaining marginal

The algorithm returns (2) minus
\[
     \frac{I(0)}M C_M(A)+\frac{I_1(0)}M L_M(A),\quad
 C_M(A)=\sum_{\substack{x\le A\\x\ge1,\,(x,M)=1}}1,\qquad
 L_M(A)=\sum_{\substack{x\le A\\x\ge1,\,(x,M)=1}}x^{-2}.
\]
Möbius inversion gives \(C_M(A)=\sum_{g\mid M}\mu(g)\lfloor A/g\rfloor\) and \(L_M(A)=\sum_{g\mid M}\mu(g)g^{-2}\sum_{1\le u\le A/g}u^{-2}\). To evaluate a harmonic sum, partition its indices into dyadic intervals \([a,2a)\), clipping the last one at its true endpoint. Throughout a panel \(|u/(3a/2)-1|\le1/3\). Taylor expansion of \(u^{-2}\) there has relative remainder \(O((s+2)3^{-s})\) at degree \(s\). Faulhaber sums evaluate the polynomial on each full or clipped panel. This takes polynomial work in \(\log(2A)\) and the required absolute bits, including coefficient heights. The rational parts of \(I(0)\) and \(I_1(0)\) in (3) use factorials and \(K+1\) ordinary reciprocals at integer indices; the two scales are \(O(N)\) and \(O(N^2)\). Computing these operations to \(b+O(K+\log(2N)+\log(2d))\) bits with sufficiently large constants, and allowing a fixed guard in (2), keeps total numerical error below \(2^{-b-1}\). Together with (4) and the overlap estimate this establishes (1).

## Positive mass still outside the center

For \(b=O(\log N)\), take \(K\asymp\log N\) with the required lower constant, and let \(d=N^{o(1)}\). The remaining marginal includes a positive off-center mass
\[
                     \gg N\sqrt K\,\frac{\varphi(M)}M.                   \tag{5}
\]
Indeed set \(V_0=\lfloor N/(8M\sqrt K)\rfloor\). For \(1\le v\le V_0\) and \(n=N+Mv\), writing \(\delta=Mv/N\) gives
\[
  4e^{-hn}(1-e^{-hn})=1-(1-e^{-(\log 2)\delta})^2
                 \ge 1-1/(64K).
\]
Thus \(w(n)\ge63/64\). There are \(A\varphi(M)/M+O(\tau(M))\) integers \(x\in(2A,3A]\) coprime to \(M\), by inclusion–exclusion. Here \(A=N^{1/2-o(1)}\), \(\tau(M)=N^{o(1)}\), and \(\varphi(M)/M\gg1/\log\log(3M)\), so the main term dominates. For each such \(x\), the divisibility condition \(x\mid N+Mv\) selects one class \(v\bmod x\). At least \(\lfloor V_0/x\rfloor\gg V_0/x\) positive \(v\)'s hit, since \(V_0/A\asymp\sqrt K\). For large \(N\) each \(x<\sqrt N\) and each hit has \(y=n/x>\sqrt N>A\), giving a surviving term of size at least \((63/64)N/x\) in the orientation with larger mark. Distinct \(x\)'s yield distinct pairs even when they hit the same \(n\). Summation gives (5).

The elementary consequence of Mertens' product estimate \(M/\varphi(M)\ll\log\log(3M)\) used here follows by splitting primes dividing \(M\) at \(\log^2(3M)\); each of the \(O(\log M)\) larger factors contributes \(O(1/\log^2(3M))\) to the logarithm of the product. Also \(\sigma_1(N)\le N^2/\varphi(N)\ll N\log\log(3N)\). Thus (5) exceeds even the uncut central coefficient for large \(N\). The constructive conclusion is a finely evaluated positive marginal restricted to its stated operand range. Isolating the coefficient at \(N\) still requires an operation on the remaining aliases.
