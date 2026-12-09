# Sparse dual contrasts of broad product resolvents

This is an actual finite computation obtained by cancelling a complete, explicitly charged array of additive twists. The cancellation was proposed and checked collaboratively by the root and analytic-supplier agents; the common-cusp Bessel formula and the finite-square terminal are the companion's [simultaneous additive-twist source](../simultaneous-additive-twists-of-broad-product-resolvents.md). It does not acquire a sharp divisor coefficient or an all-input factorization source.

Let \(N\ge2,b\ge1\) be integers, \(L=\operatorname{bitlen}N\), and let \(1\le h\le N/2\) be rational. Supply a prime power \(q=\ell^v\ge2\), including its prime \(\ell\) and exponent \(v\), and distinct canonical residues \(r,s\bmod q\) satisfying \(r\equiv s\pmod{q/\ell}\). The prime-power description can be checked in polynomial bit work. Write \(e_q(t)=\exp(2\pi it/q)\), and define
\[
 c_a=\frac{e_q(\bar a r)-e_q(\bar a s)}q\quad(a\in U(q)),\qquad
 W(n)=\sum_{a\in U(q)}c_ae_q(an)
 =\frac{\operatorname{Kl}(n,r;q)-\operatorname{Kl}(n,s;q)}q,       \tag{1}
\]
where \(\bar a=a^{-1}\bmod q\) and \(\operatorname{Kl}(u,v;q)=\sum_{a\in U(q)}e_q(au+\bar av)\). All \(\varphi(q)\) coefficients are part of the paid inventory: their exact descriptors and inverses require \(O(q\operatorname{poly}(\log q))\) work. We have \(\sum_a|c_a|\le2\), \(|W(n)|\le2\), and \(c_{-a}=\overline{c_a}\), so \(W(n)\) is real. It is generally signed.

Put \(\kappa_h(u)=h/(u^2+h^2)\). The finite, physical output is
\[
 V_{N,h}^{r,s;q}=\sum_{1\le x,y\le N}xW(xy)
       [2\kappa_h(xy-N)-\kappa_{2h}(xy-N)].                    \tag{2}
\]
The bracket is the nonnegative kernel
\[
 2\kappa_h(u)-\kappa_{2h}(u)
 =\frac{6h^3}{(u^2+h^2)(u^2+4h^2)};                          \tag{3}
\]
nonnegativity of the bracket does not make the weighted output (2) a positive mass. There is a deterministic additive-\(2^{-b}\) evaluator for (2) with bit cost
\[
 O\bigl((q+1+qN/h^2)\operatorname{poly}
       (b,L,\log(2q),\operatorname{bits}(h))\bigr).             \tag{4}
\]
The numerical \(q\) cost is explicit. No representation with \(\log q\) cost is asserted.

## Exact cancellation before truncation

For a common unit cusp of denominator \(q\), the cited source has dual phase \(e_q(-\bar a n)\). Therefore the coefficient produced by (1) is
\[
 \beta(n)=\sum_{a\in U(q)}c_ae_q(-\bar a n)
 =\frac{\operatorname{Ram}_q(n-r)-\operatorname{Ram}_q(n-s)}q
 =\mathbf1_{n\equiv r\ (q)}-\mathbf1_{n\equiv s\ (q)}.         \tag{5}
\]
Here \(\operatorname{Ram}_q(t)=\sum_{a\in U(q)}e_q(at)
=q\mathbf1_{q\mid t}-(q/\ell)\mathbf1_{q/\ell\mid t}\); this follows by subtracting the multiples of \(\ell\) from the complete additive sum. The lower-modulus indicators cancel because of the hypothesis on \(r,s\). Thus (5) is an exact two-progression identity, rather than an assertion that individual Kloosterman entries vanish.

For \(w\) in the principal slit plane define the convergent regularized primitive
\[
 \Phi_W(w)=\sum_{n\ge1}\sigma_1(n)W(n)
       [(n+w)^{-1}-n^{-1}+wn^{-2}].
\]
The common-cusp formula gives \(\Phi_W(w)=A+Bw+G(w)\), with
\[
\begin{split}
 G(w)&=\gamma\left[\frac{\zeta(2)}{q^2}(w\log w-w)
                   +\frac12\log w+\frac1{24w}\right]\\
 &\quad-\frac{4\pi\sqrt w}{q}
 \sum_{n\ge1}\frac{\sigma_1(n)\beta(n)}{\sqrt n}
                   K_1(4\pi\sqrt{nw}/q),                    \tag{6}\\
 \gamma&=\sum_ac_a=\mathbf1_{r=0}-\mathbf1_{s=0}.
\end{split}
\]
All branches in (6) are the source's principal branches. In particular, if \(r,s\ne0\), the elementary term vanishes. For \(v\ge2\), distinct unit residues in one class modulo \(q/\ell\) are an explicit instance. Since the physical weight is real, the affine coefficients \(A,B\) are real: both the defining primitive and (6) are real on the positive real axis.

For the complete physical sum, absolute convergence and the regularized definition show
\[
\begin{split}
 \sum_{n\ge1}\sigma_1(n)W(n)
 [2\kappa_h(n-N)-\kappa_{2h}(n-N)]
   &=\Im\{G(-N+2ih)-2G(-N+ih)\}.                            \tag{7}
\end{split}
\]
Indeed the single-height difference of the primitive equals the height trace minus \(h\sum_n\sigma_1(n)W(n)/n^2\) in its jointly convergent regularized form. Taking two heights cancels this subtraction term algebraically, and cancels the real affine contribution \(-hB\). Equivalently, apply the four-point linear combination directly to each regularized summand; its affine and regularizing terms vanish before summation. No separately divergent baseline or unknown calibration constant is evaluated.

## Divisor values on the two retained progressions

Let \(p=b+C[L+\log(2q)+\log(b+2)+1]\), with a sufficiently large absolute constant, and
\[
 M=\left\lceil C'(1+q^2N/h^2)p^2\right\rceil.               \tag{8}
\]
The source's certified Bessel tail at \(-N+ih\) is below \(2^{-p}\) after this cutoff; the point with height \(2h\) needs no longer cutoff. In particular \(\Re\sqrt{-N+ih}\ge h/(3\sqrt N)\). Its proof uses a polynomial envelope times \(\exp[-c h\sqrt n/(q\sqrt N)]\), and does not rely on cancellation in the tail. Bounds \(|\beta|\le1\) and \(\sigma_1(n)\le n^2\) therefore retain that guarantee. Only \(O(1+M/q)\) Bessel summands survive (5), but their divisor values must still be acquired.

Here is a deterministic acquisition. Sieve all primes through \(\lfloor\sqrt M\rfloor\). For each of the two lists \(n=r+qj\) and \(n=s+qj\) in \([1,M]\), store a remaining cofactor and a divisor-sum accumulator. If a sieved prime \(p_0\ne\ell\), compute the unique index class solving \(r+qj\equiv0\pmod{p_0}\) and visit its indices, stripping all powers of \(p_0\) and multiplying by their geometric divisor sums. The same is done for \(s\). For \(p_0=\ell\), either no list member is divisible or strip its powers from each member; no inverse of \(q\bmod\ell\) is taken. After all primes through \(\sqrt M\), any remaining cofactor greater than one is prime and contributes one plus itself. The index zero or the residue zero causes no exception: the lists contain only positive integers, starting at \(q\) in the zero residue class.

Prime generation, progressions, divisions and accumulators cost
\[
 O\bigl((\sqrt M+1+M/q)\operatorname{poly}(\log(M+2),\log q)\bigr).\tag{9}
\]
For example, the number of visits is bounded by the list length times \(O(\log M)\), plus the number of sieved primes; each repeated division costs polynomial bit work. This is a partial divisor sieve, not supplied factorization of the retained indices. Since \(2\sqrt M\le q+M/q\), (9), together with the \(q\) explicit twist descriptors, is \(O((q+1+M/q)\operatorname{poly}(\log(M+2),\log q))\). A full sieve through \(M\) is unnecessary, but dropping the \(\sqrt M\) preprocessing without this accounting would be unjustified.

Each retained Bessel value, square root, logarithm and elementary term is evaluated by the cited source's polynomial-bit algorithms, including its small-argument series. All retained sums have a polynomial magnitude envelope in \(N,q,M\). An additional \(O(\log(M+2)+\log(2q))\) absolute guard bits controls their addition; no relative cancellation guarantee is assumed. Formulae (8) and (9) give (4) for the complete two-height trace.

## Restoring the same finite operand square

The passage from (7) to (2) subtracts only the exterior of the same square \([1,N]^2\); it does not change the physical representatives. Apply the finite-square source's exterior terminal separately to every written additive phase and combine with (1). There are \(O(q)\) phases, and their coefficient absolute sum is at most two. In the nonunit exterior, the two disjoint regions are \([N+1,U]\times[2,U]\) and \([2,N]\times[N+1,U]\). On positive dyadic panels their product is at least \(2(N+1)\); the source's enlarged complex disks keep \(xy-N\pm ih\) and \(xy-N\pm2ih\) away from zero. Each rational amplitude can consequently be Taylor-expanded to polynomial numerical degree and summed with its bilinear character using the actual polynomial-marked rectangle terminal. The two unit axes use dyadic panels in \(n-N\ge1\) and linear characters. These operations cost polynomially in \(p,L,\log q,\operatorname{bits}(h)\) per phase, including all mark degrees and guard bits. They need no selected-residue lattice-count oracle.

Truncate the exterior at \(U=\lceil2^{p+C_0}(N+2h+2)^2\rceil\). For \(n\ge2N\), (3) is at most \(96h^3/n^4\). With \(|W|\le2\), the omitted \(x>U\) or \(y>U\) contributions are therefore bounded by a constant times \(h^3/U^2\), and are below the desired error after increasing \(C_0\). The logarithm of \(U\), panel count and Taylor degree are polynomial in the input and requested bits, even though \(U\) itself is not small. Subtracting this certified exterior establishes (4) for the finite physical output. This step specifically uses the [paid bilinear-character rectangle operation](../wimmelbilder/notes/bounded-bilinear-character-acquisition.md) through the finite-square construction; it is not obtained just by formally writing a Fourier sum.

## What the operation retains

At an exact product pair the contribution to (2), after grouping all divisors, is
\[
 \frac{3}{2h}\,W(N)\sigma_1(N).                              \tag{10}
\]
All false products retain their physical Kloosterman contrast and the two-height kernel. Neither their removal nor a positive lower bound on \(|W(N)|\) follows from the sparse dual identity. Even when only a known small dual coefficient survives the truncation, the computed quantity is this smoothed signed trace, not the coefficient in (10).

For example, with \(v\ge2\), take \(r=1\), \(s=1+q/\ell\), and suppose the displayed certified cutoff satisfies \(M<q/\ell\). The elementary term vanishes and the retained dual sum contains only the known coefficient \(\sigma_1(1)=1\). This is a genuine small dual inventory in its stated broad-height regime. It supplies no new sharp coefficient readout. Conversely, at unit height (4) still contains the numerical \(qN\) term. One may choose \(h\) large enough for (4) to fit a target budget, but the smoothed physical readout then requires a separately acquired recovery argument.

Finally \(W\) has mean zero over a complete product residue period, because its physical additive expansion has no zero frequency. Hence a nonzero such contrast cannot be nonnegative on every residue. Adding a sufficiently large constant creates a nonnegative weight but restores an untwisted trace and its separate invoice. These are scope statements about this explicit operation, not lower bounds on other contractions, other Hecke combinations, or factoring. The all-input target remains \(L_N[1/4,O(1)]\); (4) is a positive partial source rather than a claimed attainment of that target.
