# Relative counting and boundary transfer for four free squares

The published [flatness shell sampler](flatness-and-uniform-shells-with-four-free-squares.md) also supplies a relative approximation to its shell count, with numerical inverse-accuracy charged. This note gives that actual algorithm, the zero-slack law, and invoices for particular universal signed cancellation templates. It makes no claim excluding a different joint arithmetic contraction.

For a positive-definite integral Gram matrix \(G\), write
\[
 a(n)=\#\{z\in\mathbb Z^r:z^TGz=n\},\quad
 R(q)=\sum_{m\ge0}r_4(m)q^m=\theta_3(0,q)^4,
\]
with \(a(n)=0\) for \(n<0\) and \(r_4(0)=1\). Put
\[
 B_j(N)=[q^N]\left(\sum_{n\ge0}a(n)q^n\right)R(q)^j
       =\#\operatorname{Shell}_{\Lambda\perp\mathbb Z^{4j}}(N).
                                                               \tag{1}
\]
All vectors are signed and ordered. Rank and matrix heights are charged; \(H\) also includes the ordinary bit length of supplied rational accuracy data. The frozen flatness source is 16782 bytes / SHA256 5a612d9eef76bf75650c81d40e3f69fd2dbf8fdca31158d9314e1c70775afcfa.

## 1. A paid relative-counting algorithm

Take \(N\ge1,r\ge1\) and \(L=\lceil\log_2(N+1)\rceil+1\). The flatness construction acquires positive rational leaf weights \(W\widehat E\). Set
\[
 A_N=\sum_{\text{leaves}}W\widehat E,\qquad K_N=24LA_N.
\]
These are actually computed within \((r+1)^{O(r)}\operatorname{poly}(H,L)\) bit work, including their ordinary numerator and denominator lengths.

One outer attempt, stopped at its success/failure before four-square completion, gives an exact Bernoulli variable \(Y\) with
\[
 \Pr(Y=1)=q_N=\frac{B_1(N)}{K_N},
 \qquad q_N\ge q_0:=\frac1{384L\max(1,r)}.                       \tag{2}
\]
The source's certified real-coin and CVP procedures implement this coin. No normalizer or expectation oracle is added.

For rational \(0<\varepsilon<1\) and an integer confidence parameter \(c\ge1\), make
\[
 M=\left\lceil6q_0^{-1}\varepsilon^{-2}(c+1)\right\rceil
 \quad\text{independent attempts},\qquad
 \widehat B_1(N)=K_N\frac{Y_1+\cdots+Y_M}{M}.                    \tag{3}
\]
Multiplicative Chernoff gives
\[
 \Pr\{|\widehat B_1(N)-B_1(N)|>\varepsilon B_1(N)\}
 \le2\exp(-\varepsilon^2Mq_N/3)\le2^{-c}.                         \tag{4}
\]
Expected bit work is
\[
 (r+1)^{O(r)}\operatorname{poly}(H,L,c,\varepsilon^{-1}),           \tag{5}
\]
including the numerical \(\varepsilon^{-2}\) repetition cost and exact rational output arithmetic. Attempt runtimes may correlate with results; a fixed number of attempts still has the sum of their expected runtimes. Real-coin computations are not truncated.

For \(N=0\), the count is 1. For \(r=0\), write \(N=2^v o>0\), \(o\) odd, and use the single point leaf \(W=o,E=\widehat E=1\). Its odd-part Jacobi ticket has mean \(r_4(N)/(24Lo)\ge1/(3L)\), so the same contract holds. To count \(B_j(N)\), apply the theorem to \(G\perp I_{4(j-1)}\), charging the numerical added dimension.

For example, absolute error \(2^{-b}\) follows by taking \(\varepsilon=2^{-b}/(2K_N)\), since \(B_1(N)\le K_N\). This valid use of (3) costs a numerical factor of order \(K_N^2 2^{2b}\). The explicit scale and inverse-polynomial attempt success do not make (5) polynomial in \(b\) alone.

## 2. Exact boundary law and an actual rare-boundary family

The residual \(m=N-z^TGz\) of an augmented-shell sample has law
\[
 \Pr(m=t)=\frac{a(N-t)r_4(t)}{B_1(N)},\qquad
 \Pr(m=0)=\frac{a(N)}{B_1(N)}.                                  \tag{6}
\]
Conditional on \(m=0\), the prefix is exactly uniform on the original shell. Straight rejection costs \(B_1(N)/a(N)\) augmented samples when nonempty; when empty, it never terminates. Relative estimation of the denominator does not acquire this conditioning or its numerator.

Take \(\Lambda=\mathbb Z^4\) and odd \(N=pq\) with distinct odd primes. Jacobi's identities give
\[
 \Pr(m=0)=\frac{r_4(N)}{r_8(N)}
 =\frac{\sigma_1(N)}{2\sigma_3(N)}
 =\frac1{2(p^2-p+1)(q^2-q+1)}
 =\Theta(N^{-2}).                                               \tag{7}
\]
Indeed \(1/(2N^2)\le\Pr(m=0)<1/N^2\) for \(p,q\ge3\). The identity \(r_8(N)=16\sigma_3(N)\) for odd \(N\) is on printed page 189 of [Hardy, 1918](https://pmc.ncbi.nlm.nih.gov/articles/PMC1091440/); the [primary page image](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/95fe/1091440/c1b49aa81d34/pnas01940-0003.png) was read directly. The four-square convention is in [DLMF 27.13(iv)](https://dlmf.nist.gov/27.13#iv). This includes balanced semiprimes. It scopes the zero-slack rejection scheme, not the difficulty of the original four-square shell, whose exact sampler is already published.

## 3. Universal shift inversion and its cancellation invoice

This section concerns one fixed linear formula, whose coefficients may depend on \(N\) but are required to work for every input lattice. It does not restrict coefficients allowed to use additional arithmetic information about a particular lattice.

Consider
\[
                a(N)=\sum_{t=0}^N c_t B_1(N-t).                 \tag{8}
\]
Writing \(C(q)=\sum_{t=0}^Nc_tq^t\), this universal identity forces
\[
                     C(q)R(q)=1\pmod{q^{N+1}}.                 \tag{9}
\]
It is enough to test actual rank-one Gram matrices, not arbitrary hypothetical coefficient sequences. Let \(e_j=[q^j](CR-1)\). The unary lattice with Gram \(g>N\) first gives \(e_N=0\). For \(g=N,N-1,\ldots,1\), its theta series gives
\(e_N+2\sum_{h\ge1,\,h^2g\le N}e_{N-h^2g}=0\).
Descending induction on \(g\) forces every \(e_j=0\), proving (9). Allowing finitely many counts at indices above \(N\) does not help this universal template: testing a unary Gram equal to the largest queried index, and then descending, first forces all their coefficients to zero.

The unique coefficients in (9) satisfy
\[
 c_t=(-1)^t p_t,\qquad
 \sum_{t\ge0}p_tq^t=\theta_4(0,q)^{-4}
   =\prod_{j\ge1}(1-q^{2j})^{-4}(1-q^{2j-1})^{-8}.              \tag{10}
\]
Here \(p_t>0\) for every \(t\). Equation (10) follows from the theta series parity and the [Jacobi products, DLMF 20.5.3--4](https://dlmf.nist.gov/20.5#E3). Therefore all \(N+1\) shifts in (8) have nonzero coefficients, although the index-zero count is known. Removing that known term leaves the same exponential order in (11), by the identical lower bound for \(p_{N-1}\).

The coefficient size is also explicit:
\[
                       \sum_{t=0}^N|c_t|=\exp(\Theta(\sqrt N)).
                                                                    \tag{11}
\]
For the lower bound, the product in (10) contains
\(\prod_{j\ge1}(1-q^j)^{-4}\) coefficientwise. With \(K=\lfloor\sqrt N\rfloor\), every subset of the parts \(2,\ldots,K\), padded by ones to sum \(N\), gives a distinct partition. Thus \(p_N\ge2^{K-1}\) for \(N\ge4\). For the upper bound take \(q=e^{-1/\sqrt N}\). Since all exponents in (10) are at most eight,
\[
 \log\prod_{j\ge1}(1-q^j)^{-8}
 =8\sum_{h\ge1}\frac1h\frac1{e^{h/\sqrt N}-1}
 \le\frac{4\pi^2}{3}\sqrt N.
\]
Coefficient positivity gives \(p_t\le\exp((1+4\pi^2/3)\sqrt N)\) for \(t\le N\), proving (11).

For a raw, unrounded evaluation of (8), individual scalar errors bounded by \(2^{-b}\) give the sharp worst-case propagation bound \(2^{-b}\sum|c_t|\). Obtaining error below \(1/4\) by this raw error budget requires \(b=\Omega(\sqrt N)\), and \(b=O(\sqrt N)\) suffices. This is not a necessary scalar precision for a general algorithm: every \(B_1(n)\) is an integer, so individual absolute error strictly below \(1/2\) permits rounding every count to its exact value before cancellation. That escape leaves the numerical shift inventory and, for explicit inverse coefficients, \(\Omega(\sqrt N)\)-bit coefficients. Moreover the stated estimator (3) still charges numerical \(K_n^2\) work even for constant absolute accuracy. A joint evaluator with proved correlated cancellation would be another operation; no exclusion of it is claimed.

## 4. Multiple free dimensions and polynomial residual marks

A universal combination using only \(B_j(N)\), \(1\le j\le J\), corresponds to a polynomial \(P(X)=\sum_{j=1}^Jd_jX^j\). The same unary test forces
\[
                 P(R(q))=1\pmod{q^{N+1}},\qquad P(0)=0.
\]
Because \(R(q)-1=8q+O(q^2)\), the polynomial \(P(X)-1\) must vanish to order at least \(N+1\) at \(X=1\). Hence \(J\ge N+1\). The unique minimal-degree choice is
\[
 P(X)=1-(1-X)^{N+1},\qquad
             \sum_{j=1}^{N+1}|d_j|=2^{N+1}-1.                  \tag{12}
\]
Thus this minimal template has numerical added rank; propagating errors through its raw unrounded sum would also use a cancellation guard linear in \(N\). As above, this is not a necessary scalar-precision requirement: count estimates with absolute error strictly below \(1/2\) can first be rounded to exact integers. That leaves the dimension inventory and the \(O(N)\)-bit explicit binomial coefficients. Higher-degree alternatives or a genuinely joint operation are not excluded by the minimal-degree statement.

Likewise, a universal residual-polynomial identity
\[
 \sum_{m=0}^N a(N-m)r_4(m)P(m)=a(N)
\]
forces \(P(0)=1\) and \(P(m)=0\) at every integer \(1\le m\le N\), by the same descending unary argument. Such a nonzero polynomial has degree at least \(N\). This covers a linear combination of residual polynomial marks whose combined degree is smaller than \(N\); it does not rule out lattice-dependent arithmetic marks, approximate filters with a separately proved error budget, nonlinear relations among readings, or cancellation inside a new joint contractor.

The relative count algorithm is a positive source. The other sections identify the exact conditioning and cancellation costs of these particular transfers from it. None proves a general lower bound for lattice-shell computation or factoring, and no all-input quarter-exponent recovery is asserted. ROOT requested the count/transfer audit; the analytic reviewer derived these formulas from the frozen sampler and checked the primary theta and square-sum statements. No arithmetic target or simulation was run.
