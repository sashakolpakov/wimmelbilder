# Extracting a factor from the arithmetic behind a prime-index prediction

Alexander Kolpakov — Thanksgiving 2026

A predictor for the half of a residue containing \(qj\bmod\ell\) could reveal the unknown cofactor \(q\) of \(n\). We examine an explicit source for such a prediction. At each prime \(\ell\) one can cheaply generate a random residue \(x\) and its modular partner \(n/x\), apply rational functions of the public query \(j\), and combine interval tests and quadratic characters. Some predictors of this form really work on structured inputs. We give a different way to find a factor whenever a predictor in the stated class has sufficient correlation. It samples small integer coefficients and tests roots of polynomials built from the public input. The extraction itself uses neither the predictions nor the primes on which agreement was promised. This distinction permits primes of very large *numerical* size.

## The feature data

Let \(n=pq\) with \(1<p,q<n\); the letter \(q\) denotes the particular factor targeted by the hypothesis. Put \(g_\ell(u)=+1\) when the least residue of \(u\) is below \(\ell/2\), and \(-1\) otherwise. Use a set of \(K\) odd primes in \([X,2X]\), coprime to \(n\). One choice later will be all primes in that interval with \(X>n\). At a prime the predictor draws \(x,j\) uniformly and independently in \(\mathbb F_\ell\). It uses the following data.

* For \(i=1,\ldots,r\), a rational function \(R_i(x,j)\) tests whether its canonical residue belongs to an interval on the circle. The interval may depend on \(x,\ell,n\). The numerator and denominator have degree at most \(d\) in each variable. The functions may differ at every prime.
* There are also \(s\) signs \(\chi_\ell(V_i(x,j))\) of rational functions of the same degree bound. The sign at an exceptional zero or pole may be assigned either value. Identically constant slots are fixed, including a publicly fixed convention for identically undefined slots. Arbitrary output conventions at isolated poles of interval slots are allowed. All denominators of defined rational functions are nonzero polynomials.
* A lookup table takes the \(r+s\) signs to a number in \([-1,1]\). The table may depend on \(x,\ell,n\). It sees \(j\) through the specified signs. Random independent choices of an entire such rule are allowed under the same bounds. The rational functions are specified as functions of both variables before \(x,j\) are drawn.

There is one cross-prime condition. Expand \(R_i\) at \(j=\infty\) over \(\mathbb F_\ell(x)\) and take the coefficient \(c_i(x)\) of \(j^1\). Let \(a_i\) be the coefficient of \(x^0\) in the Laurent expansion of \(c_i(x)\) at \(x=\infty\). A supplied monic integer polynomial \(F_i\) of positive degree satisfies \(F_i(a_i)=0\bmod\ell\) at every prime used. Constant or omitted interval slots may be encoded by adjoining the root zero to \(F_i\). The two coefficient operations are linear. For example \(R(x,j)=uj+v/(xj)\) has \(a=u\), and \(R(x,j)=xj+n/(xj)\) has \(a=0\), regardless of \(n\). Polynomial parts of degree larger than one are allowed. Arbitrary roots of \(F_i\bmod\ell\) may be selected differently at different primes.

The hypothesis is on the native integer \(q\). Write \(f_\ell(x,j)\) for the prediction. Its strength is measured by
\[
 A_q=\frac1K\sum_\ell\left|\mathbb E_{x,j} f_\ell(x,j)g_\ell(qj)\right|.
\]
Allowing an absolute value at each prime includes unknown orientations. The predictor need not be evaluated by the extraction algorithm. Designing feature data and proving a lower bound for \(A_q\) on every unfactored input would still be necessary for an all-input algorithm based on this route. The ordinary passive-record decoder has a different input, consisting of observed bits. [One-bit record theorem](https://github.com/sashakolpakov/wimmelbilder/blob/33db80740ba0158ec7fb7cfae139bacbd8c3171a/research/2026-12-12-174710-016369Z-hourly-7b966769e083/one-passive-bit-for-factoring-with-a-corrupted-prime-index.md).

## An extraction estimate

Let \(H\ge2\) be an integer, \(X>\max(2H+1,2+(r+1)d)\), \(\Delta=\prod_i\deg F_i\), and \(R=1+\max_{i,k}|[T^k]F_i(T)|\), taking \(R=1,\Delta=1\) for an empty list. All complex roots of the \(F_i\) have absolute value at most \(R\). Draw integers \(h,k_1,\ldots,k_r\) independently. For a feature coefficient use the singleton bucket \(0\), and for each sign use the nonempty dyadic buckets \(2^v\le |k|<2^{v+1}\), clipped at \(H\). Choose the bucket uniformly and then a uniform integer therein. Draw \(h\) by the same rule omitting zero. Put
\[
 M=2^{r+s}\big(2\lceil\log_2(H+1)\rceil+1\big)^{r+1},
 \qquad E_{h,\mathbf k}(T)=
 \prod_{F_i(\alpha_i)=0\ (1\le i\le r)}
                  \big(hT+\textstyle\sum_i k_i\alpha_i\big),
\]
counting roots with multiplicity. The empty product over choices contains one factor \(hT\). This is a nonzero integer polynomial of degree \(\Delta\) with leading coefficient \(h^\Delta\).

With absolute implied constants, the estimate is
\[
\begin{split}
 A_q\ \le{}&
 O\!\left(\frac{(1+rd)\log(2H)}{H}+
                 \frac{(1+r+s)(d+1)}{X}\right)\\
 &+M\left[\Pr\{E_{h,\mathbf k}(q)=0\}
 +O\!\left(\frac{(1+r+s)(d+2)^2}{\sqrt X}
 +\frac{\Delta\log(2+H(n+rR))}{K\log X}\right)\right].
\end{split}                                                    \tag{1}
\]
In particular, if \(A_q\ge\eta>0\) and the explicit orders of error in (1) total at most \(\eta/2\), each independent draw yields \(q\) as an integer root with probability at least \(\eta/(2M)\). Compute the polynomial, list its integer roots in \([2,n-1]\), and test divisibility into \(n\). This gives expected \(O(M/\eta)\) trials under the promise. A successful division certifies its own result. An unsuccessful bounded run need not decide whether a useful prediction exists.

## Proof of the estimate

Replace each interval sign and the target sign by convolution with the positive cyclic Fejér kernel of Fourier support \([-H,H]\). On a uniform residue the mean absolute change is \(O(\log(2H)/H)\). Indeed a translate by \(w\), represented by \(|w|\le\ell/2\), changes an interval sign by mean at most \(4|w|/\ell\). The mean-one kernel \((H+1)^{-1}|\sum_{t=0}^H e^{2\pi itw/\ell}|^2\) is bounded by \(\min(H+1,\ell^2/[4(H+1)w^2])\) away from zero. Split the shifted-error sum at \(\ell/(H+1)\). A nonconstant rational function of \(j\) of degree at most \(d\) has at most \(d\) preimages for any finite value. Thus the error of its smoothed sign costs at most \(d\) times the uniform error plus a pole allowance. Freeze slots that are constant in \(j\) at this \(x\) at their exact signs. Use the multilinear extension of the lookup table, obtained by independently sampling signs with prescribed means in \([-1,1]\). Its magnitude stays at most one and the total error is at most the sum of the coordinate errors, by coupling the signs. Give excluded \(j\)-sites their worst-case cost \(O((1+r+s)(d+1)/\ell)\). This proves the smoothing and exceptional-site terms in the first line of (1). The target is equidistributed since \(\ell\nmid q\).

Expand the table in Walsh monomials; there are at most \(2^{r+s}\) with coefficients of magnitude at most one. Expand each smoothed interval sign on \(\mathbb F_\ell\). At a centered frequency \(k\) its normalized Fourier coefficient has absolute value at most \(1/\max(1,|k|)\), by a finite geometric sum and \(|\sin(\pi k/\ell)|\ge2|k|/\ell\); Fejér convolution only reduces it. The target's constant coefficient is \(1/\ell\) and contributes at most \(1/\ell\) before expanding the bounded table. For \(h\ne0\), the product of the remaining coefficient bounds is dominated by the joint ticket probability times \((2\lceil\log_2(H+1)\rceil+1)^{r+1}\). This also holds when an omitted slot is assigned frequency zero. All bounds are independent of the intervals, the Walsh coefficients and the root selections. They may be used before summing over \(x\) or the primes.

For a fixed \(x,\ell\) and ticket, the additive phase is
\[
                  hqj+\sum_i k_i R_i(x,j).
\]
The Walsh character factors give one quadratic character of a product of some of the \(V_i\). For a nonconstant additive phase the normalized sum over \(j\) has magnitude \(O((1+r+s)(d+2)/\sqrt{\ell})\), including the cost of removing extra poles and zeros. In fact the total pole degree of the additive phase is at most \(1+rd\), and the character product has at most \(2sd\) zeros and poles. A nonconstant additive phase of this degree cannot be an Artin–Schreier difference plus a constant, since any such nonconstant difference would have a pole of order at least \(\ell\). The complete mixed character sum bound applies, including the case of a pure additive sum. A character of a square contributes a constant away from its exceptional sites. [Cochrane and Pinner, *Using Stepanov's method for exponential sums involving rational functions*](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf).

If this phase is constant in \(j\), then \(hq+\sum_i k_i c_i(x)=0\) on specialization, outside \(O(rd)\) exceptional \(x\)-values where a leading denominator coefficient vanishes. For an omitted slot only \(k_i=0\) occurs. The numerator and denominator degrees of \(c_i(x)\) are each \(O((d+2)^2)\): polynomial division in \(j\) to reach its linear term takes at most \(d+1\) steps, each using a power of a leading coefficient of degree at most \(d\) in \(x\). Thus either the displayed equation costs \(O((1+r)(d+2)^2/\ell)\) of the \(x\)-population, or it is an identity of rational functions over \(\mathbb F_\ell\). Applying the linear constant-coefficient map at \(x=\infty\) to an identity gives \(hq+\sum_i k_i a_i=0\) in \(\mathbb F_\ell\).

This last equation implies \(\ell\mid E_{h,\mathbf k}(q)\). For clarity, multiplication by each indeterminate in the tensor quotient \(\mathbb Z[z_1,\ldots,z_r]/(F_1(z_1),\ldots,F_r(z_r))\) is an integer matrix on the monomial basis. The determinant of multiplication by \(hT+\sum_i k_i z_i\) is exactly \(E_{h,\mathbf k}(T)\), by triangularization over the complex numbers. Evaluation at the supplied roots modulo \(\ell\) gives a nonzero quotient on which this multiplication is zero at \(T=q\). The modular determinant therefore vanishes even at primes with repeated roots. If its integer value is nonzero, its absolute value is at most \([H(n+rR)]^\Delta\). At most \(\Delta\log(2+H(n+rR))/\log X\) primes in the arm set can then divide it. If the integer value is zero, give that ticket the full unit bound. Combining these estimates with the ticket domination proves (1).

Matrix determinants and integer polynomial factorization take polynomial bit work in \(\Delta,r,\log H,\log n\), and the total written coefficient lengths. For instance one can evaluate the determinant at \(\Delta+1\) small integer arguments, interpolate, and factor the resulting polynomial over \(\mathbb Q\). The root bound above controls its coefficient height with the elementary symmetric-polynomial estimate. Even when \(h\) shares a prime with \(n\), testing the roots themselves is valid. When every \(F_i(Z)=Z-d_i\), the ticket amounts to dividing \(-\sum_i k_i d_i\) by \(h\) exactly and testing the resulting integer.

## Parameter choices and limitations

Write \(L=\lceil\log_2 n\rceil\) and \(Q=L^{1/4}(\log(2L))^{3/4}\). For example suppose \(d\), the total written length of the polynomials, \(\Delta\), and \(1/\eta\) are at most \(\exp(O(Q))\), with \(r=O(Q/\log(2L))\) and \(s=O(Q)\). Take \(H\) sufficiently large of order \(((1+rd)/\eta+2)^2\) up to an absolute multiplier, so that smoothing consumes less than \(\eta/4\). Then \(M=\exp(O(Q))\). The interval \(X=2^{4L}\) has ample room for the other error terms for all sufficiently large \(n\) when all its primes are used, since \(K\log X\asymp X\). Small \(n\) can be handled by trial division. The factor extraction costs \(L_n[1/4,O(1)]\) under the stated correlation hypothesis *on that interval*. It requires no enumeration of those primes. Agreement on a different prime interval must be evaluated by (1) for that interval. None of these choices supplies the required feature polynomials on every input.

There is also a simple test for proposed families with no large complex roots. If \(H r R<q\), the equation \(hq+\sum k_i\alpha_i=0\) is impossible. The probability term is then zero. The same reasoning works with any sharper common root bound in place of \(R\). In particular, independently chosen roots of unity modulo the public primes, constrained by \(F_i(Z)=Z^{m_i}-1\), have complex lifts of modulus one. The direct correlation estimate uses only \(\Delta=\prod m_i\), even when the exponents have binary encodings. One can enlarge \(X\) until the numerical prime-divisor error is negligible if agreement is promised at that new interval. This special absence test runs no matrix computation on the expanded polynomials. Pure reciprocal slots, such as \(n/(xj)\), have zero extracted coefficient and require no large-degree polynomials. The result leaves room for dependence on \(j\) through higher-degree arithmetic operations, discontinuous selections inside rational functions, or labels carrying information from another integer modulus.

## A working two-feature example

Let \(d_1=\lfloor\sqrt n\rfloor\) and \(d_2=\lceil\sqrt{2n}\rceil-d_1\). On an input \(n=p(2p+1)\) with target \(q=2p+1\), \(d_1+d_2=q\) since \(2p<\sqrt{2n}<2p+1\). These integers come directly from \(n\). For each arm generate a uniform public \(x\), choose any public rational function \(v(j)\) such as \(n/j\), and return
\[
 g_\ell(d_1j+v(j)+x)\,
 g_\ell(d_2j-v(j)-x+\lfloor\ell/4\rfloor).
\]
Use a fixed value for \(v\) at its poles, with opposite signs in the two arguments. Conditional on \(j\), the first argument is a uniform residue and the sum of the arguments is \(qj+\lfloor\ell/4\rfloor\). Consequently the signed agreement tends to \(1/2\), giving prediction success \(3/4+O(1/\ell)\). To check the limit, write \(g(t)=+1\) on the lower half of the real circle. Its self-convolution is \(-1+4\operatorname{dist}(t,\mathbb Z)\), and \(\int_0^1g(t)(g*g)(t+1/4)\,dt=1/2\). Each discrete convolution differs from the corresponding integral by \(O(1/\ell)\) since its integrand is a sign with at most four jumps. The remaining one-variable sum has the same error by bounded variation. In this example the public sum \(d_1+d_2\) itself can already be checked by division. The example shows why examining the slots one at a time misses a genuine source of agreement.

## Numerical controls

One preregistered test used the same two public integer slopes with a quarter shift and no random translation. Across eight constructed inputs \(p(2p+1)\) at primes in \([1024,2048]\), the mean signed agreement was \(0.501615\); across eight other specified semiprimes it was \(0.000624\). Both individual slopes were coprime to \(n\) on all eight constructed inputs. Across two prime ranges the program checked 3,607,264 indexed signs, with separate exact checks of rectangle counts, optimal translations, and primes dividing quadratic eliminants. These finite cohorts do not estimate the prevalence of the arithmetic relation on general inputs.

A different registered test drew 4,096 independent frequency tickets for each of two 239-bit inputs using magnitudes below \(2^{480}\). It used a dyadic law mixed with a low-frequency proposal, retaining pointwise domination up to an absolute factor per coordinate. Here \(F_i(Z)=(Z-d_i)^2-2\), so the public norm was the quartic
\[
 \big((hT+k_1d_1+k_2d_2)^2-2(k_1+k_2)^2\big)
 \big((hT+k_1d_1+k_2d_2)^2-2(k_1-k_2)^2\big).
\]
The sampler received the integer \(n\) and its public feature data and used no prime arms or predictions. It returned a verified factor on 62 tickets for the constructed input, first on ticket 26. On the other input it found no divisor in the allotted tickets. A separate polynomial factorization checked 76 root lists, including tickets with \(h>p\). Known factors constructed and graded these fixtures. This tests the extraction implementation; only the analytic argument relates a promised prediction to the ticket success probability. Finding feature data that pass the correlation requirement on every input remains open.
