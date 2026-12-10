# Joint conditioning of geometric waits on a public polyhedron

Let \(n\ge3\) be odd, \(B=\varphi(n)\), \(\rho=1-1/B\), and \(L=\lceil\log_2(2n)\rceil\). Take \(h\ge1\) independent positive geometric waits \(G_i\) of mean \(B\), and written integers \(c_i\). The variables to be returned are \(X_i=G_i-c_iB\). Impose public lower bounds \(X_i\ge\ell_i\) with the promise \(\ell_i\ge1-c_iB\) for every \(i\). Further restrict \(X\) to a written rational polyhedron and impose \(d\) written affine modular interval tests, possibly involving several coordinates in one test. Either truth value, cyclic intervals and Boolean combinations of the \(d\) tests are allowed.

**Theorem.** For fixed \(h,d\), one can decide emptiness and sample the full integer vector from its exact conditional law in expected bit work polynomial in the written input length. The cost bound holds however small the positive conditioning probability. For example, for \(G_1-B,G_2+B\) the bounds \(X_1\ge0,\ X_2\ge n+1\) are valid. One can then impose a written common total and an interval for a modular linear combination. If a charged wait's physical endpoint cuts a proposed region at an unknown location, an additional argument is required to determine which points are supported. [Fixed totals with a moving endpoint](parities-of-two-geometric-waits-at-a-fixed-total.md)

## Counting by total excess

Put \(y_i=x_i-\ell_i\ge0\) and \(E=\sum_i y_i\). Each supported vector has weight proportional to \(\rho^E\), since the sum of all charge and translation terms is constant. Split the modular conditions into disjoint cases of ordinary residue intervals. For a test on a linear form \(a\cdot x+b\), use the unique integer quotient \(z\) satisfying the written interval inequalities on \(a\cdot x+b-Mz\) in \([0,M-1]\). In fixed dimension \(h+d\), integer linear feasibility decides emptiness, including for unbounded polyhedra. A witness of polynomial bit length bounds the minimum feasible \(E\) from above. Integer bisection gives its exact value \(E_*\). Clipping to \(E\le D\) bounds each nonnegative coordinate and hence each quotient. Exact lattice-point counting on these polytopes counts each feasible vector once. Successively bisecting on each coordinate unranks a uniform feasible vector in a specified finite energy band. The number of cases for one interval per modular test depends only on \(d\). [Lenstra, integer programming in fixed dimension](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=1) · [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22)

The residual energy is \(u=E-E_*\). Choose
\[
 J=8h\big(L+\lceil\log_2(E_*+h+2)\rceil+1\big),\qquad
 X_0=64(J+1)(L+1)^2 .
\]
Trial division through \(X_0\) yields the upper partial totient \(B_0=n\prod_{p\mid n,\,p\le X_0}(1-1/p)\); take \(B_0=B\) if the complete factors are obtained. The remaining prime bases give \(0\le B_0-B\le nL/X_0\), and \(B\ge n/(L+1)\), so \((B_0-B)/B\le1/(64(J+1))\). Write \(\rho_0=1-1/B_0\), \(T=JB_0\). The dependence of the cutoff on \(J\) also covers \(E_*\) of very large binary length.

For \(j=0,\ldots,J-1\), count the supported vectors with \(jB_0\le u<(j+1)B_0\), and give each envelope mass \(\rho_0^{jB_0}\). In the tail \(u\ge T\), give **all** nonnegative vectors \(y\) of total \(E_*+u\) envelope mass \(\rho_0^u\) each. The early envelope has mass at least one. For integers \(u\ge0\),
\[
 \binom{E_*+u+h-1}{h-1}
 \le\binom{E_*+h-1}{h-1}\binom{u+h-1}{h-1},
\]
as follows by multiplying the \(h-1\) individual factor inequalities (also valid for \(h=1\)). Since \(\rho_0^u\le e^{-J/2}(\sqrt{\rho_0})^u\) for \(u\ge T\), the total tail envelope is at most
\[
 e^{-J/2}\binom{E_*+h-1}{h-1}(1-\sqrt{\rho_0})^{-h}
 \le e^{-J/2}(E_*+h)^{h-1}(2n)^h<1/2.
\]

## Drawing the unrestricted tail

Set \(D=E_*+T\). For \(s\ge0\), Vandermonde's identity expresses the number of vectors of total \(D+s\) as
\[
 \binom{D+s+h-1}{h-1}
 =\sum_{i=0}^{h-1}\binom{D+h-1}{h-1-i}\binom{s}{i}.
\]
Use \(h\) possible tail components. Their unnormalized masses, including the common tail factor, are
\[
        \binom{D+h-1}{h-1-i}\rho_0^{T+i} B_0^{i+1},
                       \qquad 0\le i<h .
\]
Indeed \(\sum_{s\ge0}\binom{s}{i}\rho_0^s=\rho_0^i(1-\rho_0)^{-i-1}\). Given component \(i\), set \(s=i+\sum_{j=1}^{i+1}D_j\) for independent public geometric excesses \(D_j\) of ratio \(\rho_0\). This gives the required law proportional to \(\binom{s}{i}\rho_0^s\). Choose a uniform weak composition of \(D+s\) into \(h\) coordinates, by uniform choice of \(h-1\) bar positions among \(D+s+h-1\). Combination unranking with binary endpoints takes polynomial bit work for fixed \(h\). The factor \(\rho_0^{T+s}\) is now the envelope mass per resulting vector, independent of its coordinates.

Select amongst the early bands and the tail components proportional to their envelope masses. In an early band draw by the bounded-polytope unranking above. With \(a=jB_0\), keep with probability \(\rho^{u-a}(\rho/\rho_0)^a\). In a tail component check the public constraints and keep a feasible draw with probability \((\rho/\rho_0)^u\). Restart on rejection. The retained mass per feasible vector is proportional to \(\rho^u\). Early retention is at least \(1/(16e)\): \(\rho^{u-a}\ge\rho^{2B}\ge1/16\), while \(a\log(\rho_0/\rho)\le JB_0(B_0-B)/(B(B-1))<1\). Hence the expected number of attempts is bounded by an absolute constant.

The public masses use binary powers, counts of polynomial bit length and a normalizer at least one. Lazy comparison to a fresh uniform therefore costs polynomial work in expectation, with precision guards for the bit lengths of those integer counts. An ordinary geometric excess compares exactly to \(u-a\). For the ratio at exponent \(a'\), the scalar partial-totient comparison against a fresh uniform costs \((1+a'/n)\operatorname{poly}(L,\log(2+a'),\log(2+X_0))\) in addition to the initial polynomial cutoff. Its derivative bound is \(2a'/\max(2,n/(L+1))^2\) for the function \(((1-1/b)/\rho_0)^{a'}\), with \(b\le B_0\). At cutoff \(S\) the remaining totient interval has width at most \(nL/S\), so the ambiguous probability pays for the next doubled search, up to complete factorization. Early \(a'\le Jn\). In the tail, \(a'=T+i+\sum D_j\), where \(\Pr(D_j\ge kn)\le e^{-k}\). This pays the comparison and the bit lengths of membership and tail sampling, even for an energy minimum far from zero. [Scalar precision and partial-totient comparison](a-centered-wait-conditioned-on-binary-modular-windows.md#exact-probability-comparisons)

## A public rate comparison on the same support

Keep the **same** publicly specified support and all translations fixed. Denote the corresponding normalized law with weights \(\rho_b^u\), \(\rho_b=1-1/b\), by \(P_b\). A sample from \(P_n\) is kept with probability \((\rho/\rho_n)^u\) to give \(P_B\). Under \(P_n\) the normalizer is at least one, so for \(h=1\),
\[
 \Pr_n(u\ge v)\le n\rho_n^v,\qquad
 \|P_B-P_n\|_{\rm TV}
 \le \frac{n-B}{B(n-1)}\,\mathbb E_n u
 \le \frac{n-B}{B(n-1)}\big(\lceil n\log n\rceil+n\big).
\]
The middle inequality uses \(1-r^u\le u(1-r)\) with \(r=\rho/\rho_n\). It holds for every nonempty scalar support with a least integer, including sparse supports outside the computational class above. On balanced products of two distinct primes it is \(O(\log n/\sqrt n)\). This order is attained by the scalar support \(\{0\}\cup\{u\ge\lceil n\log n\rceil\}\): the odds of the tail are \(b\rho_b^{\lceil n\log n\rceil}\), bounded above and below by constants for \(b=n,B\). Their logs differ by \(\Theta(\log n/\sqrt n)\) because \(n-B=\Theta(\sqrt n)\) and \(\frac{d}{db}\log\rho_b=1/(b(b-1))\).

For fixed \(h\), the same composition bound gives
\[
 \Pr_n(u\ge v)\le
 \min\{1,(E_*+h)^{h-1}(2n)^h e^{-v/(2n)}\}.
\]
Summing yields \(\mathbb E_n u=O_h(n(1+\log n+\log(E_*+h)))\) in the comparison above. Public postprocessing preserves the bound. In a sequence of fresh conditional draws the public support of the next draw may be chosen from earlier replies. Conditional on an agreeing history, apply the bound at its actual support; summing the resulting mismatch probabilities bounds transcript distance. The estimate concerns the additional draw given its support and retains any information already present in that history.
