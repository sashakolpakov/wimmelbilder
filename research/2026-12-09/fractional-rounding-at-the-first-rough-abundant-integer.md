# The fractional and integer minima for rough abundant integers

Let \(R\ge 3\) be an integer. Let \(C_R\) be the smallest \(\log n\) among integers with all prime divisors at least \(R\) and \(\sigma(n)>2n\). All logarithms are natural. Write \(I(n)=\sigma(n)/n\). The increment from exponent \(j-1\) to exponent \(j\ge1\) at \(p\) costs \(\log p\) and increases \(\log I\) by
\[
 a_j(p)=\log\frac{I(p^j)}{I(p^{j-1})}
       =\log\left(1+\frac1{p+p^2+\cdots+p^j}\right).
\]
Let \(C_R^*\) be the fractional minimum for a mark of at least \(\log 2\), allowing each increment an independent fraction in \([0,1]\). The fractional solution can respect the order of the exponents at each prime because \(a_j(p)\) strictly decreases with \(j\). Then
\[
              0\le C_R-C_R^*\le\log 2+o(1).                       \tag{1}
\]
For every fixed \(A>0\) and all large \(X\), all but \(O_A(X/(\log X)^A)\) integers \(R\in[X,2X]\) have
\[
                      C_R-C_R^*=O_A((\log X)^{-A}).               \tag{2}
\]
The [exact minimum and cofactor test](rough-prime-cutoffs-and-the-first-abundant-integer.md) compute the integer minimum in bit time polynomial in the numerical cutoff. Inequalities (1) and (2) measure the error of the fractional relaxation. The prime input throughout is the quantitative prime number theorem, in the form \(\pi(x)=\operatorname{Li}(x)+O_M(x/(\log x)^M)\) for every fixed \(M\). [Johnston and Yang, estimates for the prime number theorem](https://arxiv.org/abs/2204.01980)

## The two boundary layers

Choose a fractional pivot \(\lambda\) by ordering the increments by increasing cost per unit mark. Below each finite ratio threshold there are only finitely many increments, and the available first powers have divergent total mark. At the first crossing take \(\lambda\) to be the ratio of the crossing item and include in the baseline **only** items with \(\lambda a_j(p)>\log p\). Denote their total cost and mark by \(C_0,A_0\). With \(\Delta=\lambda(\log2-A_0)\), we have
\[
             C_R^*=C_0+\Delta,\qquad
 0\le\Delta\le\sum_{\lambda a_j(p)=\log p}\log p.                  \tag{3}
\]
The identity follows by using just enough fractional tied mark. Conversely, subtracting \(\lambda\) times the mark from cost shows that every change to the strict baseline has nonnegative excess in this difference. This also proves the lower bound in (1).

Extend \(a_j(x)\) by its displayed expression for real \(x>1\). Define \(P,Q\) by \(\lambda a_1(P)=\log P\) and \(\lambda a_2(Q)=\log Q\). Both equations have unique solutions by monotonicity. Put \(L=\log R\). At every prime the sum of all marks beyond exponent one is \(-\log(1-p^{-2})\), so these marks over all \(p\ge R\) total \(O(1/R)\). The first layer includes the primes from \(R\) through \(P\), up to a possible fractional endpoint. By partial summation of the prime number theorem, the full first-layer mark between \(R\) and \(R^c\) tends to \(\log c\) for each fixed \(c>1\). Comparison with \(c=7/4,9/4\) puts \(R^{7/4}<P<R^{9/4}\) for large \(R\). On this range another partial summation gives
\[
  \log\log P-\log\log R=\log2+O_M(L^{-M}),\qquad
  w:=\log P=2\log R+O_M(L^{-M})                                     \tag{4}
\]
for every fixed \(M\), increasing the power in the first estimate as necessary. Endpoint ambiguities cost \(O(1/R)\).

In particular \(\lambda=P\log P(1+O(1/P))\), and all layers \(j\ge3\) have \(\lambda a_j(p)\le\lambda/R^3=o(1)<\log p\). The second boundary obeys
\[
 Q^2\log Q=P\log P(1+O(1/Q+1/P)),\qquad Q\sim\sqrt{2P}\sim\sqrt 2 R .
\]
Indeed this relation first gives \(\log Q\sim(\log P)/2\), then \(Q^2/P\to2\). Thus both relevant boundaries lie strictly above \(R\), well apart. Each layer has at most one tied prime. In (3) we therefore have \(\Delta\le w+\log Q=O(L)\), including when both layers tie. Write
\[
             h=2\log Q-w\longrightarrow d=\log2 .
\]

## Exchanging boundary primes

For either \((j,x)=(1,P),(2,Q)\), both one-sided intervals of relative width \(L^{-M}\) adjacent to \(x\) contain \(\gg_M x/L^{M+1}\) primes for every fixed \(M>0\) and large \(R\). This follows by differencing the quantitative prime number theorem at the two endpoints using an error exponent larger than \(M+2\). For each such prime,
\[
 |\log p-\log x|=O(L^{-M}),\qquad
 |\lambda a_j(p)-\log x|=O(L^{1-M}).                              \tag{5}
\]
The second estimate follows by differentiation in \(\log p\), since the magnitude of the derivative of \(\lambda a_j(p)\) is \(O_j(\lambda/x^j)=O(L)\) in the window. Additions can use the nearest unselected primes in that layer, and removals the nearest selected primes. An equality at the boundary belongs to the unselected side. When changing the square layer near \(Q\), its first powers stay selected. No selected square lies near \(P\).

Starting at the strict baseline, remove one large first power and add the squares on two previously unsquared primes near \(Q\). Each exchange raises cost by \(h+O(L^{-4})\) and the mark multiplied by \(\lambda\) by \(h+O(L^{-3})\), using (5) with \(M=4\). This is a positive mark increment bounded away from zero. After at most \(O(L)\) exchanges we exceed the required mark strictly. If a step hits equality, take the next exchange. The final overshoot in \(\lambda\)-scaled mark is at most \(h+O(L^{-3})\), and the sum of absolute discrepancies between scaled mark and cost changes is \(O(L^{-2})\). Equation (3) now gives (1). This works even with equal pivot ratios or an exact integral equality at the threshold.

## Finer adjustment for most cutoffs

Let \(K\ge1\) and allow an adjustment with net layer-count changes \((k-m,2m)\), where \(0\le k\le K\) and \(m\) may have either sign. Realize these net changes using the nearest available primes on the appropriate sides. Its ideal cost increment is
\[
           (k-m)w+2m\log Q=kw+mh .
\]
When the chosen ideal increment lies within a constant of \(\Delta\), we have \(|m|=O((K+1)L)\). By (5), both the cost increment and the scaled mark increment differ from this ideal by \(O_M((K+1)L^{2-M})\). The window counts permit all these adjustments for any fixed polynomial bound on \(K\) in \(L\), with \(M\) fixed as large as needed. Write \(\theta=w/h\). If the points \(k\theta\bmod1\), \(0\le k\le K\), have largest circular gap \(g\), one can reach the interval \([\Delta+e,\Delta+e+hg]\) in ideal cost by adding an integer multiple of \(h\). Choose the positive safety margin \(e\) strictly larger than the scaled mark error. The resulting integer product has strict abundance and cost at most \(C_R^*+hg+O(e)\).

To locate the phase without estimating prime fluctuations on a fine numerical scale, define \(h_0(z)>0\) by
\[
              h_0(z)+\log(1+h_0(z)/z)=\log2 .
\]
The relation between \(P\) and \(Q\) gives \(h+\log(1+h/w)=\log2+O(1/Q)\). The derivative of the left side in \(h\) is at least one, hence \(h=h_0(w)+O(1/Q)\). Implicit differentiation gives \(h_0'(z)=O(z^{-2})\) as \(z\to\infty\) and \(h_0(z)=d-d/z+O(z^{-2})\). Consequently \(\vartheta(z)=z/h_0(z)\) has derivative \(1/d+o(1)\), and by (4),
\[
            \theta=\vartheta(2\log R)+O_M(L^{-M})                    \tag{6}
\]
for every fixed \(M\).

On a dyadic interval take \(K=\lceil(\log X)^{2A}\rceil\). Dirichlet approximation gives a reduced \(a/q\) with \(1\le q\le K\) and \(|\theta-a/q|\le1/(qK)\). If \(q\ge\sqrt K\), the first \(q\) points of the orbit are within \(1/K\) of all the \(q\)-grid points, using \((a,q)=1\). Thus \(g\le1/q+2/K\ll K^{-1/2}\). Choose \(M>3A+4\) in (5) so that both errors in the exchanges are \(o((\log X)^{-A})\). We may take \(e=(\log X)^{-A}\) for large \(X\).

For the remaining phases, the proxy \(\vartheta(2\log R)\) lies within \(1/(qK)+O(K^{-2})\) of a rational of denominator \(q<\sqrt K\), by taking a sufficiently high exponent in (6). The union of these intervals modulo one has total length \(O(K^{-1/2})\) and uses \(O(K)\) intervals, as seen by summing over denominators using at most \(q\) numerators each. On \([X,2X]\) the smooth proxy has bounded image length and derivative comparable to \(1/X\). Counting integers in the preimages gives \(O(X/\sqrt K+K)\) exceptions. This proves (2).

There is an explicit infinite sequence with gap tending to zero. For fixed irrational \(\alpha\in(0,1)\), take \(R_j\) to be the nearest integer to \(\exp(((j+\alpha)d-1)/2)\). By (6) and the expansion of \(h_0\), the phases tend to \(\alpha\) modulo one. For each fixed \(K\), the largest circular gap of the first \(K+1\) orbit points is continuous in the phase. The largest gap for \(\alpha\) tends to zero as \(K\to\infty\), by density of an irrational rotation. Applying the exchanges first with fixed \(K\), then sending \(K\) to infinity, gives the assertion. Near phases with bounded rational denominator, this argument supplies no uniformly vanishing gap.

## Exponents in a near-minimal integer

For a fixed set of exponents, moving a used prime to an omitted smaller prime at least \(R\) lowers the product and raises abundancy. If a larger prime has a higher exponent than a smaller used prime, transferring one exponent from the larger to the smaller lowers cost and raises abundancy. The new marginal mark at the smaller prime exceeds the removed one by monotonicity in both arguments. Thus every minimum has consecutive prime support and nonincreasing exponents.

For any feasible integer the cost above \(C_R^*\) is exactly its nonnegative overshoot \(\lambda(\log I(n)-\log2)\) plus the sum of the dual penalties \(|\log p-\lambda a_j(p)|\) of its increments changed from the strict baseline. Any present \(j\ge3\) would alone contribute at least \(\log R-\lambda/R^3\) to that sum. By (1) this exceeds the entire gap of a minimum for sufficiently large \(R\). Consequently every minimizer has **only first and second powers**, each layer an initial segment of the eligible primes.

The same penalty bounds apply to every strictly abundant integer of size at most \(M_\sigma R^{1-\epsilon}\), where \(M_\sigma=\exp(C_R)\) and \(\epsilon>0\) is fixed. Its total gap is at most \((1-\epsilon)\log R+\log2+o(1)\), which rules out every cube for all sufficiently large \(R\). This deduction applies to arbitrary prime supports. For the minimizer itself, the eventual cubefree structure was established by Erdős. [Erdős, Theorems 1 and 2](https://www.renyi.hu/~p_erdos/1974-12.pdf#page=2)

For the Dedekind function \(\psi\), the exact minimum is the squarefree prime prefix through the first strict crossing. When the target lies strictly inside the last fractional item, the difference of log costs equals the unused fraction of the last prime's log cost. The two-layer exchange in this proof uses the positive second-exponent gain for \(\sigma\).
