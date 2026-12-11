# Unconditional additive estimates for individual three-square coefficients

Let \(r_3(n)\) count the ordered signed representations of \(n\) by three squares. Given integers \(n,D,b\ge1\), an algorithm returns an integer within \(\sqrt n/D\) of \(r_3(n)\) with probability at least \(1-2^{-b}\). It uses \(O(D^2\log^4(2n)(b+1))\) independent proposals and expected bit work \(D^2\operatorname{poly}(\log(2n),\log(2D),b)\). In particular every fixed inverse power of \(\log(2n)\) in the normalized accuracy is affordable in polynomial time. The algorithm takes \(n\) in binary.

## Counting all reduced forms by their proposal probability

Remove powers of four, writing \(n=4^a u\) with \(4\nmid u\). All three coordinates must be even in a representation of a multiple of four, so \(r_3(n)=r_3(u)\). If \(u\equiv7\bmod8\), return zero. Otherwise choose \((c,\Delta)=(24,u)\) for \(u\equiv3\bmod8\), or \((12,4u)\) for \(u\equiv1,2,5,6\bmod8\). Gauss’s formula is \(r_3(u)=cH(\Delta)\). Here the Hurwitz class number \(H(\Delta)\) counts all positive integral forms up to proper equivalence with discriminant \(-\Delta\), weighted by two divided by the size of their proper automorphism group. [Mortenson, Theorem 1.4 and Definition 2.3](https://arxiv.org/pdf/1702.01627#page=3)

Let \(C_\Delta\) be the unweighted number of such classes. Every integral form, including a form whose three coefficients have a common divisor, has a unique reduced representative \((h,j,k)\) with \(-h<j\le h\le k\) and \(j\ge0\) if \(h=k\). The only exceptional proper automorphism groups occur for positive integer multiples of the forms of discriminants \(-3,-4\). At each eligible discriminant there is exactly one such exceptional class of the indicated type. Thus
\[
 H(\Delta)=C_\Delta-c_\Delta,\qquad
 c_\Delta=\tfrac23\,{\bf1}_{\Delta=3v^2}+\tfrac12\,{\bf1}_{\Delta=4v^2},
\]
where each test asks for a positive integer \(v\) and uses an integer square root. This accounts also for \(\Delta=3,4\).

Use the equal-mass proposal for reduced forms of a held discriminant, retaining the inequalities above and accepting every content. The following details give its normalization and bit cost. Put \(A=\lfloor\sqrt{\Delta/3}\rfloor\), \(H_0=1+\lfloor\log_2\lfloor\sqrt A\rfloor\rfloor\), \(Z_*=2A\lceil\log_2(2A)\rceil\), \(B_\Delta=8H_0Z_*\). Then \(A\ge1\). [Held-order sampler, §“Exact uniform sampling in a held order”](/Users/sasha/rumor/visible-split-primes-and-smooth-class-orders-in-imaginary-quadratic-twists.md#exact-uniform-sampling-in-a-held-order)

1. For any cap \(A'\), put \(Z(A')=\sum_{i=0}^{\lfloor\log_2 A'\rfloor}2^i(i+1)\). A raw proposal gives each factored ordered coprime pair \((v,w)\) with \(vw\le A'\) mass \(1/(2Z(A'))\). Choose \(i\) with weight \(2^i(i+1)\) and \(j\) uniformly from \(0,\ldots,i\). Draw factored \(v\) uniformly in \([2^j,2^{j+1})\), put \(V=\lfloor(2^{i+1}-1)/v\rfloor\), and draw factored \(w\) uniformly in \([1,V]\). Retain with probability \(2^jV/2^{i+1}\), subject to \(2^i\le vw\le A'\) and \((v,w)=1\). The chosen bounds imply \(vw<2^{i+1}\). Multiplication of these probabilities gives the stated mass.

2. Choose \(j\) uniformly from \(0,\ldots,H_0-1\) and a factored \(z\) uniformly in \([2^j,2^{j+1})\). Thin by \(2^j/z\), require \(z^2\le A\) and \(z^2\mid\Delta\), and set \(A'=\lfloor A/z^2\rfloor\). Use step 1, put \(h=z^2vw\), choose one of \(4z\) slots uniformly, and thin by \(z^2Z(A')/Z_*\le1\). Each surviving descriptor before the remaining checks has probability \(1/B_\Delta\). Require
\[
 z=\prod_{\ell^e\parallel h}\ell^{\lfloor\min(e,v_\ell(\Delta))/2\rfloor}.
\]
All primes of \(h\) are known from the generated factors. For this \(h\) its unique eligible \(z\) and the \(2^{\omega(h/z^2)}\) ordered coprime orientations of \(vw=h/z^2\), together with the \(4z\) slots, supply consecutive indices of equal mass.

3. Index the roots \(j\bmod 2h\) of \(j^2\equiv-\Delta\bmod4h\) using the known factorization of \(h\) and CRT. At odd \(\ell^e\parallel h\), for \(t=v_\ell(\Delta)\ge e\) there are \(\ell^{\lfloor e/2\rfloor}\) roots. For \(t<e\) odd there are none. For \(t=2i<e\) there are at most \(2\ell^i\), with a factor two available from the orientations since \(\ell\mid h/z^2\). At \(2^e\parallel h\), \(e>0\), solve modulo \(2^{e+2}\), identifying residues that agree modulo \(2^{e+1}\). These at most four progressions have total count at most \(4\cdot2^{\lfloor\min(e,v_2(\Delta))/2\rfloor}\). This follows by extracting the common even valuation and lifting the odd unit roots, or counting multiples of \(2^{\lceil(e+2)/2\rceil}\) when \(2^{e+2}\mid\Delta\). For odd \(h\) use the prescribed parity of \(j\). Thus the indices in step 2 cover every root. Reject any excess index, take \(-h<j\le h\), recover \(k=(j^2+\Delta)/(4h)\), and check the reduction inequalities. Every eligible form is reached once, including all imprimitive forms. An indexed root is recovered by mixed-radix unranking in the prime-power progressions.

Kalai’s algorithm produces a uniform integer up to a binary bound together with its prime factorization using \(O(\log^2(2A))\) expected primality tests for bounds \(O(A)\). For a dyadic interval \([2^i,2^{i+1})\), reject the lower part of a sample through \(2^{i+1}-1\), at an expected cost of at most two draws. Deterministic polynomial-time primality tests, exact rational coin flips by uniform integer rejection, square-root algorithms at known primes and CRT give polynomial expected bit cost per proposal. Valuations of \(\Delta\) are needed only at primes already present in the generated denominator \(h\). [Kalai, “Generating Random Factored Numbers, Easily”](https://doi.org/10.1007/s00145-003-0051-5)

Let \(X\) be the zero-one result. Its mean is \(C_\Delta/B_\Delta\) exactly. Thus \(c(B_\Delta X-c_\Delta)\) is an unbiased estimator of \(r_3(n)\), in an interval of length \(cB_\Delta=O(\sqrt{u}\log^2(2u))\). For \(J\) independent proposals use their sample mean and round the resulting estimate to the nearest integer. Hoeffding’s inequality bounds the probability of absolute error at least \(\sqrt n/(2D)\) before rounding by \(2\exp(-Jn/(2D^2c^2B_\Delta^2))\). For example \(J=\max(1,\lceil 2D^2c^2B_\Delta^2(b+1)/n\rceil)\) suffices. When \(\sqrt n/D\le1\), a successful estimate rounds to the exact integer. For a larger tolerance the rounding costs at most half of it. These choices prove the claimed invoice.

For this particular estimator the variance before averaging is exactly \(c^2C_\Delta(B_\Delta-C_\Delta)\). For example, at \(n=3^{2a+1}\), the weighted class number is \(H(n)=\frac13\sum_{j=0}^{a}3^j\) by the order formula, and \(C_\Delta=H(n)+2/3\asymp\sqrt n\). Here \(B_\Delta\asymp\sqrt n\log^2(2n)\). For large \(a\) the unrounded sample mean has variance of order \(n\log^2(2n)/J\). Thus this literal mean requires \(J\gg n^{2\epsilon}\log^2 n\) to reach root mean square error \(n^{1/2-\epsilon}\) on those inputs. The displayed class-number formula itself computes these special coefficients directly.

## A fixed prime square multiplier and the square-root threshold

Suppose \(4\nmid n\), \(n\not\equiv7\bmod8\), and \(\ell\) is an odd prime coprime to \(n\). For the \(\Delta\) above let \(\chi=(-\Delta/\ell)\). Then for every \(k\ge0\)
\[
 r_3(n\ell^{2k})=B_k r_3(n),\qquad
 B_k=1+(\ell-\chi)\frac{\ell^k-1}{\ell-1}.
\]
Indeed \(-\Delta=f^2D_K\) for a fundamental discriminant \(D_K\), and \(H(\Delta)=\frac{2h(D_K)}{w(D_K)}\sum_{z\mid f}z\prod_{p\mid z}(1-\chi_{D_K}(p)/p)\). The multiplicative divisor sum acquires precisely the local factor displayed, since \(\ell\nmid fD_K\), and the mod-eight case is unchanged. This also proves the formula at the exceptional discriminants. Computing \(\chi\) uses the public numerator modulo \(\ell\). [Mortenson, equation (2.2) and Lemma 2.4](https://arxiv.org/pdf/1702.01627#page=5)

For a fixed \(0<\epsilon<1/2\), an oracle giving error at most \(m^{1/2-\epsilon}\) at \(m=n\ell^{2k}\) recovers the exact \(r_3(n)\) by division by \(B_k\) and rounding. Since \(B_k\ge\ell^k\), choose \(k\) with \(n^{1/2-\epsilon}\ell^{-2\epsilon k}<1/2\). For instance take the least \(k\) with \(\ell^k>(4n)^{1/(2\epsilon)}\). The index length is \(O_\epsilon(\log(2n)+\log\ell)\). One can take \(\ell=17\) whenever \(17\nmid n\), including the factorization queries \(n=sM\) for which \(17\nmid sM\). Generally a prime divisor of \(n\) can be skipped by gcd. Trial division and primality testing find an eligible odd prime of size \(O(\log^2(2n))\), since among the first \(1+\lceil\log_2(2n)\rceil\) odd primes some fails to divide \(n\). In the zero case or after removing powers of four use the preliminary rules. [One-coefficient-per-split factoring reduction](</tmp/three-square-coefficients-and-ambiguous-quadratic-forms-at-all-inputs-discussion.md>)

For any odd square multiplier \(d^2\) coprime to \(n\), multiply the local factors to obtain \(B(d)\). Uniformly in the choice of \(d\),
\[
 1\le B(d)/d\le \prod_{\ell\mid d}\frac{\ell+1}{\ell-1}
 \le (d/\varphi(d))^2\ll (1+\log\log(3d))^2 .
\]
This bound allows every selected prime to have the favorable sign. Consequently error \(C\sqrt{nd^2}\) for fixed \(C>0\) gives an uncertainty radius of at least \(C\sqrt n/O((1+\log\log(3d))^2)\) after this division. For \(\log(2d)=O(\log(2n))\) and large \(n\), even the coherent perturbations \(24B(d)\) fit the allowed errors at every such queried index and shift all the normalized answers by 24. This concerns recovery by the coprime Euler rescalings alone, including a choice of auxiliary primes based on earlier answers. The sampled forward estimate above attains square-root error divided by any fixed power of the input bit length. [Rosser–Schoenfeld, Theorem 15](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf#page=9)
