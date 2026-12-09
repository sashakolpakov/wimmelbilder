# The effect of prime squares on two rough abundance counts

Let \(H_\sigma(X)\) and \(H_\psi(X)\) count \(X\le n<2X\) with \(F(n)>2n\), using the ordinary divisor sum and the Dedekind function, respectively. Require the least prime factor to be at least \(c\sqrt{\log n}\), for fixed \(0<c<1\). Then
\[
 \log\frac{H_\sigma(X)}{H_\psi(X)}
     =(3-2\sqrt2+o(1))\,c\sqrt{\log X}.                         \tag{1}
\]
With a fixed integer cutoff \(R\) throughout the shell, the right side is \((3-2\sqrt2+o(1))R\) whenever \(c_1\sqrt{\log X}\le R\le c_2\sqrt{\log X}\) for fixed \(0<c_1<c_2<1\). The second-order terms of the two individual log counts agree on the larger scale \(\log X/(\log\log X)^2\). Formula (1) measures the extra contribution from prime squares by comparing the two products directly. [Individual counts](census-and-critical-padding-for-rough-abundance.md)

## Comparing at either tilt

Use the finite exponent tables of the exact sampler. In its notation \(y=R^2,\ \ell=\log y,\ Y=\operatorname{bitlen}(2X)^3\). Write \(Z_F(s)=\prod_{R\le p\le Y}\sum_{j=0}^{J_p} I_F(p^j)^s/p^j\), where \(I_F(n)=F(n)/n\), and let \(s_F=y\ell+o(y)\) be its tuned integer. For the full fixed-cutoff shell, the sampler's counting proof gives
\[
 \begin{split}
  H_F &\ge X\, Z_F(s_F)2^{-s_F}\exp[-O(\log y)],\\
  H_F &\le C X\, Z_F(s)2^{-s},\qquad s\in\{s_\sigma,s_\psi\}.
 \end{split}                                                     \tag{2}
\]
The upper bound at either index follows by positive divisor expansion with coefficients \(g_p(j)=I_F(p^j)^s-I_F(p^{j-1})^s\) at \(j\ge1\), \(g_p(0)=1\). Each supported divisor \(D\) contributes at most \(2X/D\) multiples, and \(2s\operatorname{bitlen}(2X)/Y=o(1)\) absorbs the primes above \(Y\). Consequently \(\log Z_\sigma(s_\sigma)-\log Z_\psi(s_\sigma)-O(\log y)\) is a lower bound on the relative log count. The corresponding difference at \(s_\psi\) plus \(O(\log y)\) is an upper bound. [Finite tables, tilt and prime completions](exact-sampling-of-rough-abundant-integers.md)

At a prime \(p=Rx\), \(1\le x\le2\), the common \(j=1\) term \(w_1=(1+1/p)^s/p\) tends to infinity uniformly. For \(\sigma\), the ratio of the \(j=2\) term to \(w_1\) has logarithm
\[
 s\log\big(1+1/[p(p+1)]\big)-\log p
       =(x^{-2}-1/2)\ell-\log x+o(1).
\]
All subsequent consecutive ratios are at most \(e^{s/p^3}/p\le2/p\). For \(\psi\) each ratio after \(j=1\) equals \(1/p\). Hence the local log ratio of normalizers is \(\ell(x^{-2}-1/2)_++O(1)\), uniformly on this interval. Above \(2R\), the second term relative to the first is at most \(y^{0.26}/p\), and subsequent ratios still obey \(2/p\). Summing the resulting upper bound \(O(y^{0.26}/p)\) through \(Y\) costs \(o(R)\). All local log ratios are nonnegative.

The prime number theorem on the fixed \(x\)-interval \([1,2]\) now gives, at either tilt,
\[
 \log Z_\sigma(s)-\log Z_\psi(s)
   =2R\int_1^{\sqrt2}(x^{-2}-1/2)\,dx+o(R)
   =(3-2\sqrt2)R+o(R).
\]
This proves the fixed-cutoff result. A uniformly sampled ordinary rough abundant integer satisfies the Dedekind abundance test with probability \(\exp[-(3-2\sqrt2+o(1))R]\).

There is also an exact polynomial-time sampler for **squarefree abundant** integers in this fixed-cutoff range. Use the Dedekind version of the trial and test squarefreeness from the output factorization before accepting. In the analytic distribution used to tune \(s\) and prove the lower count, allow only \(j=0,1\). The mean, variance and third-moment bounds then follow from the Bernoulli estimates in the sampler proof. The resulting normalizer \(\prod_p(1+I_\psi(p)^s/p)\) still dominates the trial's \(Z_g\), since \(g_p(1)=I_\psi(p)^s-1\) and all later increments vanish. Every prime completion counted in the lower bound is squarefree. This proves polynomial success and equal mass per eligible integer. The same extra test works for binary shells with the moving cutoff and rational \(c^2\), by using the initial-interval completions in the companion proof. Filtering independent samples from the ordinary \(\sigma\)-abundant population by squarefreeness accepts at most \(\exp[-(3-2\sqrt2+o(1))R]\) of them under the fixed-cutoff assumptions, since on squarefree integers the two functions coincide.

## A cutoff that changes inside the interval

The integer cutoff \(\lceil c\sqrt{\log n}\rceil\) changes by at most one over the shell for sufficiently large \(X\). Split the integer interval at that change, keeping any equality site with the lower cutoff. In the following estimates use either fixed cutoff on its own piece. Choose \(\beta\) strictly between \(c^2\) and one. Fix a large constant \(K\), and write \(H_0=X\exp[-K R\ell]\), using the smaller cutoff to define \(H_0\).

For a contiguous subinterval of length \(H\ge H_0\), (2) holds with \(H\) in place of \(X\). For the lower bound, take the same good products \(D\le X^\beta\) from the sampler proof. Their prime completion interval starts at \(u\asymp X/D\) and has length \(H/D\ge u^{3/4}\) for all large \(X\), uniformly. There are \(\gg H/(D\log X)\) primes in it. This follows from the prime number theorem in short intervals, or by partition into intervals of length comparable to \(u^{3/4}\). Integer endpoints change this bound by at most a constant. [Guth and Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552#page=3)

For the upper bound the positive divisor expansion counts at most \(H/D+1\) multiples of \(D\) on the piece when \(D\le X^\beta\). For larger \(D\), use \(2X/D\) from the whole shell. The resulting bound is
\[
 C\,2^{-s} Z_F(s)\bigl(H+X^\beta+2X\Pr_s\{D>X^\beta\}\bigr),
\]
using \(g_p(j)\le h_p(j)\) and the full \(h\)-product law. At either candidate \(s\), the tail here is at most \(\exp[-\Omega(y/\ell^2)]\). To see this, tilt further by \(D^\tau\) for \(0\le\tau\le\eta/\ell^2\). In each local term a successive exponent ratio is multiplied by \(p^\tau\le2\), since \(\log Y=O(\ell)\). The second moment of the local exponent stays \(O(1)\) up to \(2y\) by the geometrically decreasing tail from exponent two. Above \(2y\) it stays \(O(y^{0.6}/p)\), by the bound on the exponent-one term and the tail ratios. Thus the second derivative in \(\tau\) of the log normalizer, namely \(\operatorname{Var}_{s,\tau}(\log D)\), is \(O(y\ell^2)\). Its first derivative at zero is \(y+o(y)\) by the sampler estimates, valid throughout \(s=y\ell+o(y)\). Since \(\beta\log X-y\gg y\), Chernoff's bound with \(\tau=\eta/\ell^2\) and sufficiently small fixed \(\eta>0\) proves the asserted exponential tail. Both extra terms in the bracket are \(o(H_0)\). This proves (2) on the piece.

If both pieces have length at least \(H_0\), they each obey (1) with the same leading coefficient, so their sum does as well. If a nonempty piece is shorter, enlarge it inside the shell to length \(\lceil H_0\rceil\), using its own fixed cutoff throughout for an upper bound. The other piece has length \(\asymp X\). Use its tuned \(s_F\) to upper-bound the enlarged piece and lower-bound the long one. The two prime products at that same \(s_F\) differ by at most one local factor, whose logarithm is \(O(R\ell)\) because \(s_F=O(R^2\ell)\) and \(\log I_F(p^j)\le2/p\). The preceding upper-bound argument also works at the neighboring cutoff since \(s_F=y\ell+o(y)\) there. Taking \(K\) larger than the absolute local-factor constant makes the contribution of the short piece \(o(1)\) relative to the long one for each \(F\). This completes the moving-cutoff count. On binary shells with fixed rational cutoff parameter, the companion proof also gives exact sampling for the moving condition. [Moving roughness on binary shells](exact-sampling-of-rough-abundant-integers.md#moving-roughness-on-binary-shells)
