# Affine interval tests of independent centered digits

Supply an odd integer \(n>1\), the exact value \(r=\omega(n)\le4\), and \(m\) arbitrary low digits \(u_i\in[0,n)\). Write \(M=n^2\), \(e_N(t)=\exp(2\pi it/N)\), and \([t]_N\) for the least nonnegative residue. Take independent draws \(U_i=u_i+nj_i\) from the stationary law proportional to \(|\sum_{z^2=1\bmod M} e_M(U_i z)|^2\), each conditioned on its indicated low digit. For fixed \(m,d\), the complete path of a depth-\(d\) binary tree of tests
\[
               [\,a\cdot j+b\,]_n\in I,\qquad j=(j_1,\ldots,j_m),
\]
can be sampled exactly in expected polynomial bit work. The strides, offsets and cyclic intervals may be arbitrary polynomial-time functions of the lows and previous bits. The centered quadratic high digits \(\lfloor[U_i^2]_M/n\rfloor=[\lfloor u_i^2/n\rfloor+2u_i j_i]_n\) can be substituted in the tests, including at nonunit lows. The output consists of the requested decisions. The proof extends the [single-digit sampler and its arithmetic coefficient algorithm](exact-centered-norm-tests-with-up-to-four-distinct-primes.md).

## Products of physical cell indicators

Let \(\mathcal S\subseteq\mathbb Z/n\) be the residues \(k\) satisfying \(k(k-2)(k+2)=0\bmod n\). Each has a unique address \(Z_k\bmod M\) with local labels \(0,\pm2\) on whole prime powers, reducing to \(k\). Write \(a_k\) for the number of nonzero labels. The univariate conditional density relative to uniform has coefficient \(c_u(k)=2^{-a_k}e_M(uZ_k)\) at \(e_n(kj)\). At a supplied \(k\), the three gcds with \(n\) of \(k,k-2,k+2\) determine the CRT lift. The active and inactive parts have prime counts totaling the supplied \(r\). Recognizing one and prime powers gives each count except when both parts contain at least two distinct primes, in which case each contains two. Thus a supplied coefficient is priced even with repeated prime powers. Independence gives the joint coefficients \(\prod_i c_{u_i}(k_i)\) on \(\mathcal S^m\), of size \(3^{rm}\).

For a fixed leaf, let \(H(x)\) be its indicator on the physical grid \((\mathbb Z/n)^m\). Its true probability is the joint coefficient sum against
\[
              C_H(k)=n^{-m}\sum_x H(x)e_n(k\cdot x).
\]
Write \(a_\nu\) for the stride vector of the \(\nu\)-th test along this leaf. Use \(v(0)=1\) and \(v(l)=2^{-\lfloor\log_2\|l\|_n\rfloor}\) at nonzero \(l\), where \(\|l\|_n\) is the least absolute residue. This bounds each absolute normalized Fourier coefficient of an interval or its complement. For a product box \(B\subseteq[0,n)^m\) of ordinary residue intervals put
\[
           W(B)=\sum_{[-\sum_\nu l_\nu a_\nu]_n\in B}\prod_\nu v(l_\nu),
\]
with coordinatewise reduction. Fourier expansion gives \(|C_H(k)|\le W(\{k\})\), and \(W([0,n)^m)\le(1+2L)^d\) for \(L=\lceil\log_2(2n)\rceil\). To evaluate \(W(B)\), split the \(l_\nu\) into signed dyadic intervals and zero. On each resulting box the weight is constant. Introduce one quotient per output coordinate for its interval restriction, thereby counting each eligible tuple exactly once in dimension at most \(d+m\). There are \(O_d((1+L)^d)\) boxes, and their rational weights have polynomial bit length. [Barvinok and Pommersheim, Algorithm 5.2](https://library.slmath.org/books/Book38/files/barvinok.pdf#page=22)

Bisect the coordinate intervals successively to obtain a binary tree of boxes down to singletons at depth \(O(mL)\). Discard boxes of mass at most \(\varepsilon\). The remaining boxes at each depth are disjoint and number at most \((1+2L)^d/\varepsilon\). On visited singletons in \(\mathcal S^m\), evaluate \(C_H(k)\) by imposing the leaf's physical interval constraints on the \(m\) coordinates \(x_i\), splitting wraps and using one quotient per test. A further quotient gives the least residue of \(k\cdot x\). A Taylor polynomial for the corresponding character of degree \(O(mL+b+1)\) gives absolute \(2^{-b}\) accuracy under summation by fixed-dimensional polynomially weighted lattice counting. [Binary character sums on affine orbits with interval constraints](affine-orbit-traces-of-products-of-rational-phases.md)

The total omitted error is at most \(3^{rm}\varepsilon\) per leaf. To locate a single uniform binary fraction among the at most \(2^d\) cumulative boundaries, use \(\varepsilon=2^{-b}/(16\cdot2^d3^{rm})\) and the same numerical error per retained term, at successive precisions \(b=1,2,\ldots\). Reading \(b+3\) fraction digits leaves ambiguity with probability \(O_d(2^{-b})\). The search work per level through \(L\) is \(O_{m,d}(2^b\operatorname{poly}(L))\), also charging the written parameters. If still ambiguous after \(L\), a single scan of all \(n\) residues finds the common univariate support. Cache its Cartesian power and use only those terms in later refinements. Entry probability \(O_d(1/n)\) pays for this scan, and geometric ambiguity pays for the later numerical work. Alternatively one can refine to \(mL\) and scan all \(n^m\) frequency vectors on that rarer branch. This proves the exact sampler with the same comparison fraction at every level.

## Two draws and a difference hash

For \(D=[j_1-j_2]_n\), summing the product of the two physical densities over \(j_1=j_2+D\) leaves only opposite frequency pairs. Opposite residues have opposite CRT lifts and the same number of nonzero labels. Hence
\[
              n\Pr(D=t)=\sum_{k\in\mathcal S}
                          4^{-a_k}e_M((u_1-u_2)Z_k)e_n(kt).
\]
Tests involving only \(D\), including a translated or strided interval hash, may use the one-dimensional search directly with these coefficients. For identical lows the zero-difference density is exactly \(n\Pr(D=0)=(1+2/4)^r=(3/2)^r\); this follows by summing the three local squared weights at each prime.

For the same identical lows, the Fourier energy in a frequency interval \(J\) is \(\sum_{k\in J}|\mathbb E e_n(kj_1)|^2=\mathbb E\sum_{k\in J}e_n(kD)\). An interval event of \(D\) instead integrates the displayed physical density over its selected sites. The transcript sampler gives exact physical interval decisions. Recovering the frequency-band energy from those decisions would require a separate estimator for the indicated character sum and its accuracy.
