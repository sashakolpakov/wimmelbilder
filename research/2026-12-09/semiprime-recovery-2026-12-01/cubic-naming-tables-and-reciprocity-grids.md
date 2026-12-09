# Cubic naming tables and reciprocity grids

The quadratic naming table discloses its selected character on its supplied columns. At auxiliary prime 5, a column with residue 5 gives the hidden conductor modulo 5 up to sign by quadratic reciprocity. A cubic table over the Eisenstein ring gives the corresponding column identity at 7 when all selected prime exponents agree and their common exponent is known. At 13, a cubic column satisfying this condition and a quadratic column for the same conductor suffice. With mixed cubic exponents the column gives a weighted product of primes. [Quadratic naming table](isolating-one-divisor-in-the-ordered-fourier-bit-test.md)

## The cubic quotient and its public kernel

Let \(N\) be odd, \(3\nmid N\), and \(R=(\mathbb Z/N)[\omega]\), where \(\omega^2+\omega+1=0\). Write \(\bar x\) for the map \(\omega\mapsto\omega^2\). For a unit \(x\) and a rational prime \(\ell\mid N\), let
\[
 \Xi_\ell(x)=\prod_{\mathfrak p\mid\ell}(x/\mathfrak p)_3\in\mu_3,
\]
with both local symbols expressed as powers of the same algebraic \(\omega\). At a split \(\ell\) identify its two residual coordinates with \((u,v)\in\mathbb F_\ell^*\times\mathbb F_\ell^*\), using \(\omega\mapsto r,r^{-1}\) for a primitive cube root \(r\). The resulting symbol in the common labeling is \(\Xi_\ell(u,v)=\chi(u/v)\), where \(\chi\) has order three. At an inert \(\ell\) it is the ordinary cubic character on \(\mathbb F_{\ell^2}^*\). In both cases it is surjective. Each tuple of local exponents occurs equally often among units by CRT, including at higher powers of \(\ell\).

For independent uniform units \(z,w\) of \(R\), the output \(z^3w\bar w\) is exactly uniform on the joint kernel of every \(\Xi_\ell\). In the split case its image consists of pairs whose quotient is a cube. Cubes and diagonal units generate precisely this kernel, and the norm \(w\bar w\) ranges over all diagonal units. In the inert case the image of cubing is the kernel. The norm factors are scalar units, all cubes in \(\mathbb F_\ell^*\) since \(\ell\equiv-1\bmod3\). At prime powers, cubing is surjective on the principal units as their order is a power of \(\ell\ne3\), so the residual argument determines the entire image. Uniformity follows because the display is a homomorphism of the product unit group.

Uniform ring units can be drawn by rejection on the public norm gcd. Their proportion is at least \(\prod_{\ell\mid N}(1-1/\ell)^2\ge(1+r)^{-2}\) for \(r=\omega(N)\). The inequality follows by ordering the distinct primes and using \(\ell_i\ge i+1\). In particular the ring setup and kernel sampling cost expected polynomial bit work. A proper norm gcd gives an early factor if used, but the exact source law uses the reference rejection procedure.

## One fixed tag on a preloaded table

Let the table contain units \(u_1,\ldots,u_k\). Let \(A\in\mathbf F_3^{r\times k}\) denote their local \(\Xi_\ell\) exponents for the proof. For a fixed exponent tag \(e\in\mathbf F_3^k\), sample uniform \(b\in\mathbf F_3^k\), draw a uniform joint-kernel unit \(v\), and output \(X=v\prod_i u_i^{b_i}\) with complex weight \(\omega^{e\cdot b}\). The weights can be represented exactly by one of the three integer exponents.

If \(A\) has full row rank, \(X\) is uniform on \(R^*\). A tag of the form \(e=A^Tc\) gives mean weight \(\prod_{\ell\mid N}\Xi_\ell(X)^{c_\ell}\) conditional on \(X\). Every other tag gives zero, since the weight averages to zero on each coset of \(\ker A\). A supplied column's selected character is exactly \(\omega^{e_i}\). Taking \(r\) random columns gives full row rank with probability \(\prod_{j=1}^r(1-3^{-j})\ge1/2\). Guessing \(r\) uniformly from 1 through the bit length of \(N\) costs only that factor in obtaining a configuration with the requisite rank.

One may preload \(J\) specified columns beside the random basis. Conditional on its invertibility and on the tag for that basis, each extension of the tag gives a separate trial, and precisely one of the \(3^J\) extensions is consistent with the fixed selected character. This yields a charged finite preload option, even when the specified columns are linearly dependent. It does not determine their extension from the basis tag.

## What the supplied columns disclose

Fix representatives \(c_\ell\in\{0,1,2\}\) and define
\[
 s=\prod_{c_\ell\ne0}\ell,\qquad s_c=\prod_{\ell\mid N}\ell^{c_\ell}.
\]
Take an auxiliary rational prime \(B\equiv1\pmod3\), coprime to \(N\), and an Eisenstein prime \(\beta_B\) of norm \(B\) congruent to \(\pm1\) modulo 3. Use the ideal-symbol convention, raising to \((\mathrm N\mathfrak p-1)/3\) in each residue field, including norm \(\ell^2\) at an inert prime. Cubic reciprocity may be stated with prime generators congruent to \(+1\) modulo 3. Any displayed element congruent to \(-1\) is changed to this convention by multiplying by \(-1\), a cube. This changes neither its principal denominator ideal nor any numerator symbol. To apply the law to the rational denominator, at split \(\ell\) choose a normalized prime generator and its conjugate, whose product is \(\ell\). At inert \(\ell\equiv-1\bmod3\), use the normalized generator \(-\ell\). Thus only signs occur when combining the normalized generators for \(s_c\), and there is no extra unit character. Multiplicativity and cubic reciprocity give
\[
 \prod_{\ell\mid N}\Xi_\ell(\beta_B)^{c_\ell}
 = (\beta_B/(s_c))_3
 = (s_c/\beta_B)_3.
\]
Thus a table column \(\beta_B\) discloses \(s_c^{(B-1)/3}\bmod B\), with the orientation of \(\omega\) fixed by reduction at \(\beta_B\). In general \(s_c\) and \(s\) can differ, and mixed exponent representatives cannot be dropped from this formula. [Snowden, Theorem 2.1 and §3](https://public.websites.umich.edu/~asnowden/teaching/2019/776/cft-04.pdf)

For \(B=7\), take \(\beta_7=2+3\omega\). Its norm is 7 and its reduction sends \(\omega\) to 4. The column gives \(s_c^2\bmod7\), which identifies \(s_c\) up to sign. It identifies the squarefree support conductor \(s\) up to sign if all nonzero \(c_\ell\) equal the same known \(t\in\{1,2\}\), since \(s_c=s^t\) and raising to \(t\) is invertible on the quotient of order 3. For \(B=13\), take \(\beta_{13}=1-3\omega\). Its norm is 13 and its reduction sends \(\omega\) to 9. The column gives \(s_c^4\bmod13\). Under the same exponent condition this gives \(s^4\bmod13\), and the quadratic column of the same conductor gives \(\chi_s(13)=(s/13)\), hence \(s^6\bmod13\). Together these determine \(s\) up to sign, as \(\gcd(4,6,12)=2\). In each case where \(s\) is recovered up to sign, so is \(Q=N/s\) on the same grid.

On a semiprime, a cubic singleton with exponent 2 can be treated by inverting its symbol. Suppose the quadratic tag already selected one of the two primes and the independent cubic basis is invertible. A uniform cubic basis tag selects that same singleton with exponent 1 with probability \(1/9\), or \(1/8\) if restricted to nonzero tags. Trying the cubic tags and the finitely many preload extensions for grids 7 and 13 therefore includes a trial where both symbols concern the same conductor at constant extra cost on semiprimes. For general \(r\), matching an independently chosen support with the indicator tag by uniform guessing costs a factor \(3^r\). The finite grids alone do not accumulate a growing CRT modulus.

## Ring coordinates and projection to the rational trace

For a full-ring version of the source, begin with uniform \(R_0\in R\). Compute \(g=\gcd(N,R_0\bar R_0)\), then \(N_0=\gcd(N,g^n)\) with \(n\) the bit length of \(N\). This selects the entire powers of rational primes where \(R_0\) is a nonunit. Work on the complementary coprime quotient \(N/N_0\) with the uniform kernel sampler, and keep the original \(R_0\) component modulo \(N_0\). Recombine by CRT before multiplying by the table word. Multiplication by a unit preserves the local uniform nonunit distribution. On the unit components the basis makes the cubic exponents uniform. Consequently \(X\) is uniform on all of \(R\), and the conditional mean is the product of the selected local characters, each extended by zero on its nonunits. The rule costs expected polynomial bit work and can retain the same early-gcd convention as the quadratic source.

This source has two additive coordinates. Each selected field character has flat nonzero-frequency Gauss magnitude, and a selected split-prime character is a product of two nontrivial field characters. Thus its additive support uses the squarefree rational conductor \(s\), independent of the chosen nonzero exponents, and is indexed by units of the Eisenstein ring modulo \(s\). Its frequency space differs from the ordinary one-dimensional Fourier grid.

The public trace projection gives an exact one-dimensional comparison. On a local selected component at \(\ell\), every nonzero trace-zero element is a unit with cubic character 1. In the split case it has coordinates \((u,-u)\), and in the inert case conjugation sends it to its negative. Since conjugation inverts the cubic value and \(-1\) is a cube, both assertions follow. For a nonzero trace value, scaling by a rational unit gives equal sums on all such fibers, since \(\Xi_\ell\) is trivial on rational units. The full character sum is zero, so each nonzero-trace fiber has sum \(-1\) and the zero fiber has sum \(\ell-1\). Dividing by the fiber size \(\ell\), then combining local components, gives the exact projected feature
\[
 g(x)=\prod_{\ell\mid s}\bigl(\mathbf 1_{\ell\mid x}-1/\ell\bigr).
\]
The normalized Fourier power is uniform on primitive numerators modulo \(s\), as for the quadratic target. The projected mean-square energy, however, is \(\varphi(s)/s^2\), compared with \(\varphi(s)/s\) for the quadratic feature. The projected source does not inherit any acquisition cost guarantee that needs a dense spatial feature.

## A fixed naming gate and its transport requirement

Let \(d\) be the public quadratic naming unit and set \(D=-3d\). For each \(\ell\mid N\), the norm-one torus of \(\mathbb F_\ell[T]/(T^2-D)\) has order \(\ell-\chi_\ell(D)\). The formula is the split multiplicative-group order or the kernel size of the finite-field norm. Since \(\ell\equiv\chi_\ell(-3)\pmod3\), this order is divisible by 3 exactly when \(\chi_\ell(d)=+1\). The torus on a semiprime with quadratic naming tag of Jacobi sign \(-1\) therefore has a cubic quotient at precisely the named prime. The public map \(w\mapsto w/\bar w\) supplies uniform norm-one elements, by its scalar kernel and the norm-one group order.

The reciprocity columns are elements of the untwisted Eisenstein algebra. At the named prime, identifying the two tori through their quadratic generators uses a root of \(d\), which is absent from the naming data. Changing the sign of that root inverts the torus coordinate and the cubic character. For a representative of \(d\) nonsquare over \(\mathbb Q\), the two rational norm-one tori have distinct Galois characters on their rank-one character lattices. There is no nonzero homomorphism of rational algebraic groups between them. The support gate supplies neither transport of the Eisenstein columns nor their orientation.

For a fixed full-rank Eisenstein table, a representation of a new column's class in terms of the existing columns is sufficient. If that class is represented by the coefficient vector \(b\), the selected character value is \(\omega^{e\cdot b}\), with the same value on all representatives. The forward sampler draws columns with such a representation by construction. It does not give a representation or a selected character value for a prescribed new column. Reciprocity converts that missing selected value into the required residue character. It does not evaluate it. A growing family of grids still needs a paid rule for obtaining those values on the same conductor. The \(L_N[1/4,O(1)]\) bound remains open.
