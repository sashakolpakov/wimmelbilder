# Affine Jacobi shifts and prediction of long-prefix means

On a balanced squarefree semiprime \(N=pq\), the leading normalized long-prefix mean is a function of two hidden quadratic signs. The global Jacobi sign gives an explicit predictor whose mean absolute error is exactly \(1/\sqrt p\) for \(p\le q\). We prove that two classes of predictors built from affine Jacobi shifts achieve at best a vanishing relative improvement over that error. The first permits arbitrary coefficients on a subpower-size list of products, and the second permits every real-valued readout of a short sign transcript. A separate exact identity describes the signed convolution with each single shift on every odd squarefree modulus. The long-prefix source and its normalization are given in [Square-root accuracy for long Legendre prefix means](https://github.com/sashakolpakov/wimmelbilder/blob/ad1d5cd412420f6937ab3a7d926add041e6b8c41/research/2026-12-12-081424-110045Z-hourly-5b959337ddb8/square-root-accuracy-for-long-legendre-prefix-means.md).

## Exact affine transfer

Let \(N>1\) be odd and squarefree. Write \(U_N=(\mathbb Z/N)^\times\), \(J(z)=(z/N)\), \(\chi_\ell(z)=(z/\ell)\) and \(\mu(N)=(-1)^{\omega(N)}\). Let \(G(r)\) be any function of the tuple \((\chi_\ell(r))_{\ell\mid N}\) on \(U_N\). For all units \(a,h\),
\[
 \sum_{r\in U_N}G(r)J(ar+h)=\mu(N)J(h)G(h/a).                   \tag{1}
\]
Every linear factor in the convolution has a fully specified sign and scale. For \(u\ne0\bmod\ell\),
\[
 \sum_{x\ne0}\chi_\ell(x+u)=-\chi_\ell(u),\qquad
 \sum_{x\ne0}\chi_\ell(x)\chi_\ell(x+u)=-1.
\]
The first sum omits one site from a complete nonprincipal sum. For the second, \(z^2=x(x+u)\) rewrites as \((2x+u-2z)(2x+u+2z)=u^2\), with exactly \(\ell-1\) solutions. The local expectations on the constant and sign basis therefore give the corresponding local evaluation at \(h/a\), multiplied by \(-\chi_\ell(h)\) for the unnormalized sum. Multiplying for each product of sign coordinates by CRT and expanding \(G\) in this basis proves (1). With a uniform unit instead of a sum, (1) has the extra factor \(1/\varphi(N)\). Obtaining \(G(h/a)\) from such a correlation to fixed absolute error requires an additive accuracy on the correlation at the corresponding \(1/\varphi(N)\) scale when using (1) directly.

Two distinct shifts exhibit an additional finite-field quantity. If \(c,d,c-d\) are units, the two local raw coefficients of \(J(r+c)J(r+d)\) on the constant and hidden sign at \(\ell\) are
\[
 \sum_{x\ne0}\chi_\ell((x+c)(x+d))=-1-\chi_\ell(cd),\qquad
 \sum_{x\ne0}\chi_\ell(x(x+c)(x+d))=-a_\ell ,
\]
where \(a_\ell=\ell+1-\#E(\mathbb F_\ell)\) for the smooth elliptic curve \(E:z^2=x(x+c)(x+d)\), including its point at infinity. The first equality follows by completing the quadratic as above, and the second by counting affine points. In particular the unweighted unit sum of the two shifts equals \(\mu(N)\prod_{\ell\mid N}(1+\chi_\ell(cd))\). On two prime factors its evaluation distinguishes the square class even when \(J(cd)=1\); a price for that full unit sum would be an additional input.

## An attained prediction and a sparse span bound

Take distinct odd primes \(p\le q\) with \(q/p\) bounded by a fixed constant as \(N=pq\to\infty\). All expectations in the rest of the paper are over uniform \(r\in U_N\), unless a random fill or algorithm is specified. Put
\[
 X=\chi_p(r),\quad Y=\chi_q(r),\quad a=p^{-1/2},\quad b=q^{-1/2},
 \qquad F=(1+aX)(1+bY).
\]
The signs \(X,Y\) are independent and uniform, and \(J(r)=XY\). Consequently
\[
 F_0(r)=\mathbb E[F\mid J(r)]=1+J(r)/\sqrt N,\qquad
 \mathbb E|F-F_0|=a,\qquad \mathbb E(F-F_0)^2=a^2+b^2.            \tag{2}
\]
Indeed \((|a+b|+|a-b|)/2=a\). The Jacobi symbol and the square root of the known input give \(F_0\) to prescribed precision in polynomial bit work. Conditional on \(J=-1\), the squared error is \((a-b)^2\); the other half has squared error \((a+b)^2\).

Equation (1) also gives a fine signed approximation on this input family. For any unit \(h\), set \(C_N(h)=\mathbb E_r F(r)J(r+h)\). Then \(C_N(h)=J(h)F(h)/\varphi(N)\). Returning the public rational \(J(h)/N\) has **uniform absolute error \(O(N^{-5/4})\)**: \(F(h)=1+O(N^{-1/4})\) and \(N/\varphi(N)=1+O(N^{-1/2})\) under the balance assumption. Directly inverting the transfer multiplies its error by \(\varphi(N)\).

This accuracy has a different consequence on the larger family of **all squarefree odd inputs**. Suppose a procedure estimates \(C_m(h)\) with mean absolute error \(O(m^{-1-\delta})\), for a fixed \(\delta>0\) and uniform \(h\in U_m\) on every such \(m\), at mean work \(L_m[1/4,O(1)]\). Then it factors every squarefree odd \(N\) at that scale. Choose a known prime \(\ell\) in \([N^k,2N^k]\) for a sufficiently large fixed \(k>12/\delta\) using ordinary prime rejection, and put \(m=N\ell\). For each required unit \(v\bmod N\), choose a fresh uniform \(w\in U_\ell\) and lift the two residues to \(h\bmod m\). A uniformly shifted cube of test classes as in the long-prefix result makes each \(v\), hence each \(h\), marginally uniform. Multiplying the observed value by
\[
 \frac{mJ(h)}{(\ell/(\ell-1))(1+\chi_\ell(w)/\sqrt\ell)}
\]
where here \(J(h)=(h/m)\), estimates \(\mu(m)N F_N(v)/\varphi(N)\) with mean absolute error \(O(m^{-\delta})\). Take its absolute value and logarithm. The exact positive argument is at least \(1/N\), and the constant \(\log(N/\varphi(N))\) affects only the constant Walsh coefficient. Markov and a union bound on the \(O(\log^2N)\) queries therefore give the \(O(N^{-4})\) simultaneous log accuracy required by the cited Walsh decoder with constant probability for sufficiently large \(N\). Verify all recovered primes and their product, and restart independent batches on failure. Uniform classes also preserve the stated mean runtime. This uses the estimator on squarefree padded moduli, which can be unbalanced. The attained balanced estimate above makes no such input promise.

For a named shift \(c\bmod N\) use \(Z_c(r)=J(r+c)\). A unit linear coefficient in the argument of \(J\) contributes its known global sign and rescales the shift. Merge shifts identical modulo \(N\). Assume distinct shift residues, including zero, differ by a unit. A failed difference check immediately produces a proper gcd; the list and all its differences can be checked in polynomial work in its written size.

Consider \(m\) distinct features \(V_S=\prod_{c\in S}Z_c\) of at most \(d\) shifts each. Include \(V_\varnothing=1,V_{\{0\}}=J(r)\), increasing the resource bounds by constants if necessary. Suppose \(m,d=N^{o(1)}\). Coefficients and the entire list may be selected using \(N\) before the test unit \(r\) is drawn. Then
\[
 \inf_{G\in\operatorname{span}_{\mathbb R}\{V_S\}}\mathbb E|F-G|
                  =(1+o(1))/\sqrt p .                            \tag{3}
\]
In particular this covers lists of size and degree \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) with unrestricted real coefficients.

Here is the local estimate. For two different subsets, reduce the product at a prime \(\ell\) by removing even powers. A nonempty symmetric difference leaves a product of distinct linear factors, with at most \(2d\) roots. Weil's quadratic character bound is at most \((2d-1)\sqrt\ell\) for its complete sum. Restoring the zeros of the common factors and excluding \(r=0\) costs at most \(d+1\) in that sum. The two local estimates multiply under CRT. Diagonal products equal one except at the named roots. It follows that every entry of the Gram matrix differs from the corresponding identity entry by at most
\[
 \eta=C\bigl((d+1)^2/\sqrt N + d/p+d/q\bigr).
\]
Also \(|\langle X,V_S\rangle|,|\langle Y,V_S\rangle|\le\eta\). For these latter bounds, one prime sees the extra factor \(r\), the other does not. If \(S\) contains a nonzero shift both resulting polynomials retain a simple root. For \(S=\varnothing,\{0\}\) the correlations are exactly zero by sign independence. These estimates use the classical multiplicative-character form of [the Weil bound, Theorem 11.23 in Iwaniec and Kowalski](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf).

Let \(\Pi\) be the real orthogonal projection onto the feature span in \(L^2(U_N)\). The smallest Gram eigenvalue is at least \(1-m\eta\), which tends to one. The coefficient vector of \(\Pi X\) has Euclidean norm at most \(\sqrt m\eta/(1-m\eta)\); hence
\(\|\Pi X\|_\infty\le m\eta/(1-m\eta)=o(1)\). Also
\(\|\Pi X\|_2^2,\|\Pi Y\|_2^2\le m\eta^2/(1-m\eta)\).
The function \(X-\Pi X\) annihilates every \(G\) in the span, has supremum norm at most \(1+o(1)\), and pairs with \(F\) to give
\[
 a(1-\|\Pi X\|_2^2)-b\langle\Pi Y,\Pi X\rangle
                      \ \ge\ a(1-o(1)).
\]
Dividing by that supremum bound proves the absolute-error lower bound in (3). Equation (2) attains its leading constant. The argument permits ill-chosen or very large coefficients.

The subpower conclusion also allows repeated positive powers within a product. On the event that none of the at most \(md\) named shifts is zero, every product reduces to the subset of odd powers. The complementary event has probability \(O(md/p)\). Under conditioning on the good event, every moment of a function bounded by one changes by \(O(md/p)\); merge identical reduced products. The same projection estimates apply with \(\eta+O(md/p)\), still \(o(1/m)\). The direct correlation \(\langle X,Y\rangle\) in the conditioned law is \(O(md/p)\), which adds \(o(a)\) to the dual bound. Multiplying by the good-event probability proves the leading unconditional lower bound even for predictors with unbounded behavior on the omitted event.

## Full sign transcripts

Allow a predictor to use an arbitrary function of \(J(r)\) and all the observations \(Z_c\) on \(t\) fixed distinct nonzero shifts obeying the same gcd condition. Write \(\mathcal O\) for this transcript, including any genuine zeros. Giving the predictor the exact numbers \(p,q\) for purposes of its output table can only lower its error. Since \(Y=XJ\), conditional on \(\mathcal O\) the two possible values of \(F\) are \(1+J/\sqrt N\pm(a+bJ)\). An optimal median therefore has unconditional loss
\[
 a-\mathbb E\big[(a+bJ)\,|\mathbb E[X\mid\mathcal O]|\big].       \tag{4}
\]
Thus it suffices to show that the transcript has little information about \(X\).

Independently fill each zero observation with a fair sign, retaining the free true bit \(J\), to form the binary vector \(W\) of \(t+1\) signs. Products of the filled bits have the same signed moments against \(X\) as the original products. The local proof of (3) bounds each such moment by \(C(t+2)^2/\sqrt N\); those involving no nonzero shift vanish. For any test \(|g(W)|\le1\), its Walsh coefficients on the abstract uniform Boolean cube have squared sum at most one. Expanding and applying Cauchy–Schwarz gives
\[
 |\mathbb E[Xg(W)]|\le C\,2^{(t+1)/2}(t+2)^2/\sqrt N .
\]
On the event without zeros \(W\) gives the original observations. Any bounded test on the three-valued transcript agrees there with its binary restriction, and its expectation changes by at most twice the zero-event probability. Hence
\[
 \mathbb E|\mathbb E[X\mid\mathcal O]|
     \le C\,2^{(t+1)/2}(t+2)^2/\sqrt N+O(t/p).                   \tag{5}
\]
Together (2), (4) and (5) prove that the best mean absolute error is \((1+o(1))/\sqrt p\) for \(t\le(1-\epsilon)\log_2N\), for every fixed \(\epsilon>0\), including arbitrary nonlinear readouts of all these observations.

There is an adaptive version. A sign-query tree may use \(J\) and the previous responses to select each of at most \(t\) further shifts. Its choices and output otherwise depend only on \(N\), on its own independent coins and on the transcript. Assume the shifts encountered along each binary path are distinct, nonzero and have pairwise unit differences including with zero. Repeated queries can reuse their observed value. After a zero, allow an arbitrary continuation. In the fair-filled tree, the indicator of each binary leaf is a product of the prescribed bit projectors \((1\pm W_i)/2\), including its initial value of \(J\). For that leaf the list of queried shifts is fixed. The projector expansion has total absolute coefficients one; hence the absolute correlation of its indicator with \(X\) is \(O((t+2)^2/\sqrt N)\). Summing over at most \(2^{t+1}\) leaves bounds the correlation for every bounded output test. Before the first zero, the coupled real and filled trees visit only binary-path nodes. A union bound over at most \(2^{t+1}\) such nodes bounds the chance of encountering any zero by \(O(2^t/p)\). The result holds after averaging over independent tree randomness. Replacing the right side of (5) by \(O(2^t(t+2)^2/\sqrt N+2^t/p)\) gives the same leading error for depths at most \((1/2-\epsilon)\log_2N\).

For a fixed shift list the gcd condition can be checked on all shifts before use; on an adaptive path it can be checked as the shifts appear. The bounds concern prediction from these specified observations. A procedure that uses other arithmetic of the actual query integer \(r\), obtains an additional signed class statistic, or finds a proper gcd has a different source of information. No target-cost algorithm estimating the long Legendre mean follows here.

## What changes on arbitrary odd moduli

There is a distinct all-input result when the correlation procedure also accepts repeated prime powers. For any odd composite \(N\), write \(e_p=v_p(N)\), and use
\[
 C_N(h)=\mathbb E_{r\in U_N}\left[\prod_{p\mid N}
              (1+\chi_p(r)/\sqrt p)\left(\frac{r+h}{N}\right)\right],\qquad h\in U_N .
\]
Here the last factor is a Jacobi symbol, with zero retained. The product law over residues modulo the distinct primes gives \(C_N(h)=\prod_{p\mid N}c_p(h)\), where
\[
 c_p(h)=
 \begin{cases}
 -\chi_p(h)(1+\chi_p(h)/\sqrt p)/(p-1),&e_p\ {\rm odd},\\
 (p-2-\chi_p(-h)/\sqrt p)/(p-1),&e_p\ {\rm even}.
 \end{cases}                                                       \tag{6}
\]
The odd case is the same two-character computation as (1); the even case omits just \(r=-h\bmod p\) from the mean of \(1+\chi_p(r)/\sqrt p\). Thus every factor has absolute value at most one and is nonzero.

**An available uniform estimate.** Find the prime divisors \(p\le B\) by trial division and remove their full powers, leaving \(n\). Calculate the signed product of their known factors in (6). If \(n\) is nonsquare, output zero: some remaining odd exponent contributes magnitude at most \(2/(B-1)\). If \(n\) is square, output the known product: every remaining factor has the form \(1-(1+\chi_p(-h)/\sqrt p)/(p-1)\) and is positive, so their entire product is within \(O(\log(2N)/B)\) of one. The test includes \(n=1\). For \(B\ge2\) this gives a deterministic \(O(\log(2N)/B)\) absolute error uniformly in the unit \(h\), with \(O(B\operatorname{poly}(\log(2N)+\log(2B)))\) bit work, allowing fixed-point arithmetic with \(O(\log(2B)+\log(2N))\) guard bits. Subpower accuracy at quarter-scale work follows by choosing the trial cutoff at that scale.

**A power saving on every odd input would recover its factors.** Suppose a procedure instead estimates this \(C_m\) with mean absolute error \(O(m^{-\delta})\) on a uniform unit of every odd composite \(m\), at mean work \(L_m[1/4,O(1)]\), for a fixed \(\delta>0\). For the factorization input \(N\), take \(m=N^k\) with a fixed odd \(k>24/\delta\). All prime-exponent parities are preserved. Reduction \(U_m\to U_N\) is uniform, and (6) gives \(C_m(h)=C_N(h\bmod N)\) exactly. Every cube query at \(v\bmod N\) has an easily generated uniform lift \(v+Nj\) using \(0\le j<N^{k-1}\). Its marginal law is uniform on \(U_m\) when \(v\) is uniform on \(U_N\). The assumed numerical error is now \(O(N^{-24})\), and the bit length increases by a fixed factor.

Indeed (6) implies
\[
 |C_N(v)|=\kappa_N\prod_{p\mid N}(1+t_p\chi_p(v)),\qquad
 t_p=\begin{cases}
 p^{-1/2},&e_p\ {\rm odd},\\
 -\chi_p(-1)/((p-2)\sqrt p),&e_p\ {\rm even},
 \end{cases}
\]
where \(\kappa_N=\prod_{e_p\ {\rm odd}}(p-1)^{-1}
 \prod_{e_p\ {\rm even}}(p-2)/(p-1)\ge1/N\).
Each positive factor is at least \(1-1/\sqrt3>1/3\), so \(|C_N(v)|\ge N^{-2}\). Markov and the union bound over the \(O(\log^2N)\) random cube points of the cited long-prefix decoder yield errors at most \(N^{-12}\) at every point with probability tending to one. Taking log absolute values then costs at most \(O(N^{-10})\) in the values and in every normalized Walsh coefficient. Zero or otherwise unusable outputs may terminate the trial. With constant probability the independent prime sign columns are nonzero and pairwise distinct. The constant \(\log\kappa_N\) vanishes in all nonconstant coefficients; the resulting magnitudes are \(|\operatorname{atanh}(t_p)|\), each at least \(N^{-3/2}\). Keep coefficients above \(1/(2N^{3/2})\). The map \(c\mapsto1/\tanh^2 c\) has derivative \(O(N^{9/2})\) on the retained neighborhoods, so guarded rounding recovers the integer \(p\) or \(p(p-2)^2\) attached to each magnitude. Test the integer and the possible odd integer solution \(z\ge3\) of \(z(z-2)^2\) equal to that integer; the latter polynomial is strictly increasing there. Retain verified prime divisors, divide out full powers, and accept only a complete reconstruction. The two formulas coincide at \(p=3\) without ambiguity about the divisor. The same independent-batch and mean-work argument gives verified complete factorization for arbitrary odd composites; even factors can be stripped first.

The powering step uses access on every amplified input \(N^k\). An error bound only on balanced semiprimes supplies none of these powered calls. Also, if the physical version of the observable uses the actual normalized long-prefix ensemble in place of \(F\), equation (1) of the cited long-prefix paper bounds the discrepancy in the correlation by \((1+2^{\omega(m)})/\sqrt T\). A sufficiently large fixed prefix exponent makes this smaller than the requested \(m^{-\delta}\) accuracy.

## Finite checks

The frozen protocol used \(N=15,35,105\) to check all 1,024 specified affine sign-cell values in (1) and 44 local two-shift character coefficients. On \(N=143,323,1073,2021\) it constructed rational dual certificates for the five columns \(1,J,Z_1,Z_2,Z_1Z_2\). Their lower bounds divided by the public upper bound \(1/\sqrt p\) were \(0.97988,0.99216,0.99788,0.99892\), respectively, to five decimals. Direct median calculations on the same unit populations agreed with (4), including genuine zero outputs under fixed and adaptive choices. With three fixed shifts the optimal loss divided by the public bound was \(0.65331\) at \(143\) and \(0.90508\) at \(2021\). The finite calculations verify the identities and certificates; the asymptotic near-optimality statement uses the population estimates above.

The separate exponent-parity check compared 904 exact radical-basis coefficients of (6) at eight odd moduli. At moduli \(9^3\) and \(15^3\), every unit lift had the required multiplicity and all 17,316 shifted Jacobi comparisons agreed with the base modulus.
