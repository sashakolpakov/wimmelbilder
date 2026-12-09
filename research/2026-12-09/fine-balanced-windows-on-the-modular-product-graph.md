# Fine sums on balanced windows of the modular product graph

Let \(M=dH\), where \(H\) is a power of three and the numerical \(d\) is supplied. Let \((N,M)=1\). Optional operand masks specify \(x\equiv a,\ y\equiv b\bmod k\) for a positive numerical \(k\); use \(k=1\) for the unmarked case. Put \(P=\operatorname{lcm}(M,k)\). The following method computes a two-dimensional smooth window over **all** integer pairs satisfying \(xy\equiv N\bmod M\) and the operand masks. Its work depends polynomially on \(d,k\), the written sizes, and the modulus divided by the shortest transition widths. It uses complete Kloosterman sums at \(M\). It can handle a modulus of order \(\sqrt N\) without listing its unit classes.

## Windows and accuracy

Supply a closed rectangle with rational endpoints, a finite rational rectangular grid partition, and a compactly supported real or complex weight \(F\) on it. Outside the rectangle use zero. First consider a polynomial on each cell, with degree at most \(n\) in each variable and a supplied uniform absolute bound \(B\ge1\). Supply rational coefficients with their actual bit heights. Equivalently they can be computed to the absolute coefficient precision specified below. For a chosen integer \(p\ge2\), require that the derivatives in the direction normal to every seam through order \(p-1\), including order zero, agree as polynomials along that seam. Include the outer seams against zero. Denote by \(\ell_x,\ell_y>0\) the shortest cell widths on the two axes, and by \(A\) the area of the entire rectangle. Subdividing a list of axis-aligned rectangles to a common grid has at most quadratic cost in its written length; the resulting minimum widths are the ones charged.

Define \(T_i=1+C(n+1)^2P/\ell_i\) for \(i=x,y\), where \(C\) is an absolute constant. It suffices for error \(2^{-b_0}\) that
\[
             p\ge b_0+\log_2(2+AB)+\log_2(2+T_xT_y)+C_0 .               \tag{1}
\]
The algorithm uses \(O(T_xT_y)\) pairs of Fourier modes and polynomial bit work in all the parameters just given, including numerical \(n,p,1+P/\ell_i\) and the grid length. One can select smooth gates after prescribing the desired error. The fixed smooth gate below also supports all accuracies without changing the observable. The result is an absolute-error estimate allowing signed marks, uneven widths, and cancellation.

## Complete finite sums

Poisson summation on each coset of \(P\mathbb Z^2\) gives the answer
\[
  \frac1{P^2}\sum_{u,v\in\mathbb Z} C(u,v)\,
               \widehat F(u/P,v/P),\qquad
  \widehat F(\xi,\nu)=\int_{\mathbb R^2}F(x,y)e(-\xi x-\nu y)\,dx\,dy ,
\]
where \(e(z)=\exp(2\pi i z)\) and \(C(u,v)\) sums \(e((ux+vy)/P)\) over the eligible residues modulo \(P\). Continuity and absolute convergence of the periodized Fourier series, proved below, suffice for pointwise evaluation. No coset is enumerated.

Expand the two individual masks by their \(k^2\) additive characters. For each resulting frequency pair \(u'=u+iP/k,\ v'=v+jP/k\), the unrestricted lift from \(M\) to \(P\) vanishes unless \(P/M\) divides both. Otherwise its value is
\[
   (P/M)^2\,{\rm Kl}_M\!\left(u'/(P/M),\,N v'/(P/M)\right).
\]
Indeed, the \(P/M\) lifts of each coordinate modulo \(M\) form two independent geometric sums, and the residue of \(y\bmod M\) is \(N/x\). Include the factors \(k^{-2}e(-(ia+jb)/k)\) when adding the characters. The identity includes nonunit \(a,b\bmod k\) and all common factors of \(k,M\). Incompatible masks give zero. Factoring \(d\) by trial division supplies the factorization of \(M\). At each odd prime power the complete Kloosterman sum uses the stationary congruence and its unit lifts, with explicit handling of common valuations and a numerical cost polynomial in the prime base. Any power of two dividing \(M\) divides \(d\) and can be enumerated. The CRT combines the local sums at the target absolute precision. [Local prime-power algorithms and precision](semiprime-recovery-2026-12-01/full-gaussian-cusp-rows-at-factored-small-base-moduli.md#complete-kloosterman-values-at-a-known-odd-prime-power)

## Fourier truncation and coefficient evaluation

On every rectangle the one-dimensional Markov derivative bound on a real interval of length \(\ell\) is \(2n^2/\ell\) times the supremum norm. For a complex polynomial apply the real estimate after rotating the derivative and taking real parts. Iteration in both coordinates gives the corresponding mixed bounds. Integrate by parts \(p\) times in either nonzero frequency variable, or in both. Polynomial traces of the normal jets match along every seam; taking tangential derivatives preserves these polynomial identities. Fubini and one-dimensional integration by parts therefore cancel every boundary term even for the mixed estimate. Consequently
\[
 |\widehat F(u/P,v/P)|\le AB\,
       \min(1,(T_x/|u|)^p)\min(1,(T_y/|v|)^p),
\]
with the zero-frequency factors interpreted as one. Each one-dimensional envelope has sum \(O(T_i)\) and its tail past \(\lceil2T_i\rceil\) is \(O(T_i2^{-p})\) by integral comparison. Since \(|C|/P^2\le1\), the full discarded sum is \(O(ABT_xT_y2^{-p})\). Condition (1) with a sufficiently large \(C_0\) pays this tail.

Evaluate each retained Fourier integral separately on the known grid. In affine coordinates \(0\le z\le1\), the required univariate moments are \(I_j(c)=\int_0^1 z^j e(cz)\,dz\), for a known rational \(c\). At \(c=0\) they equal \(1/(j+1)\). Otherwise \(I_0(c)=(e(c)-1)/(2\pi i c)\) and \(I_j(c)=e(c)/(2\pi i c)-j I_{j-1}(c)/(2\pi i c)\) for \(j\ge1\). The log of the numerical amplification is \(O((n+1)(\log(2+n)+\log^+(1/|c|)+1))\), polynomial in the written sizes. Phases are reduced modulo one exactly. Scaling and translating a polynomial to a cell gives only polynomial coefficient bit growth in the input length and degree. Guard the moments and the finite phases by the log of the sum of the absolute transformed coefficients, the log of the area scales, and the log of the number of modes, cells and masks. All these guards are polynomial in the stated parameters. This yields the remaining \(2^{-b_0}\) budget after any fixed constant accuracy adjustment.

## Product weights and positive gates

The theorem applies to the bump \(w(n)=[4e^{-hn}(1-e^{-hn})]^K,\ h=\log(2)/N\) on a positive balanced operand box, multiplied by any supplied polynomial mark and smooth window. More generally charge the numerical \(B_1=1+\max_{\rm box}xy/N\) and \(K\). Expand the \(K+1\) exponentials with coefficient norm \(8^K\), then Taylor-expand each \(e^{-jhxy}\), \(K\le j\le2K\), on the full box. For real \(hxy\ge0\) the remainder after degree \(s-1\) is bounded by \((2K B_1)^s/s!\). Degree \(s=O(K B_1+b_0+K+\log(2+L_0)+1)\) therefore gives uniform error at most \(2^{-b_0-4}/L_0\) for the full bump. Take \(L_0\) at least the product of the mark and gate norm bounds times \((2+\text{box width})(2+\text{box height})\), and at least one. This bounds the absolute lattice-sum error directly from uniform approximation. The approximant is common to all cells, so it preserves the gate's matching normal jets upon multiplication. Its real supremum is at most two on the box. Evaluate its coefficients using the written endpoints and \(h\) to polynomially many guard bits, or approximate \(h\) once by a positive rational with that precision before this construction. Since \(j hxy\le2KB_1\), achieving the stated absolute error requires only polynomial coefficient heights and working bits. Inputs allowing signs of \(xy\) can instead pay an explicit analytic bound for their polynomial approximation.

An explicit plateau window uses the polynomial ramp
\[
   b_p(z)=\frac{\int_0^z[t(1-t)]^p\,dt}{\int_0^1[t(1-t)]^p\,dt},
                       \qquad 0\le z\le1 .
\]
Its constant extensions by zero and one have matching jets through order \(p\). Rescale the ramp on supplied increasing and decreasing transition intervals, with a constant plateau between them. The tensor product of such gates takes values between zero and one. The polynomial degree is \(2p+1\) per ramp and the rational coefficients have polynomial bit size in \(p\). More generally a compact gate can be \([4z(1-z)]^p\) on \([0,1]\) and zero outside, with matching jets through order \(p-1\). For these families the \(n\) appearing in \(T_i\) is at most the radial approximation degree plus the mark and gate degrees. In (1) the dependence on \(p\) from the constructed gate occurs only as \(O(\log(p+2))\) on the right. A sufficiently large fixed multiple of the sum of the other written logs, the requested bits, and \(\log(2+s+\deg(\mathrm{mark}))\) suffices; alternatively double \(p\) until (1) holds. The numerical inventory charges the resulting degree. A supplied numerical width ratio \(P/\ell_i=\exp(O(Q_N))\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), remains at that scale when the remaining prices satisfy the same bound.

### A gate fixed for every precision

One may instead fix \(g(z)=\exp(4-1/z-1/(1-z))\) on \(0<z<1\), extended by zero, and multiply two rescaled copies by the marked radial approximation on one rectangle. In this paragraph take \(B\) to bound the polynomial factor before multiplying by the gates. The supplied mark bound and the bound of two on the radial approximant provide this value. At \(z\in(0,1)\) put \(\delta=\min(z,1-z)\). On the complex disk of radius \(\delta/2\), the real parts of \(1/w\) and \(1/(1-w)\) are positive and their sum is at least \(2/(9\delta)\). Cauchy's estimate bounds the absolute \(i\)-th derivative by \(e^4 i!(2/\delta)^i e^{-2/(9\delta)}\), proving flatness at the endpoints and the uniform estimate \(e^4(C(i+1)^2)^i\). The product rule and the Markov estimate for the polynomial factor of degree \(n_0\) now give the same Fourier tail with \(T_i=1+C(n_0+p+1)^2P/\ell_i\), with an absolute constant adjustment to the norm bound. Thus \(p\) can grow with the requested bits while the physical weight remains fixed.

For the retained integrals, to \(b'\) absolute bits of uniform gate error, omit the endpoint pieces of width \(c/(b'+1)\) for a small fixed \(c\). On every remaining dyadic shell of distances from an endpoint split into a fixed number of panels of length at most one eighth of the midpoint distance to the nearer endpoint. The disk bound above gives a uniform sup norm there and geometric Taylor convergence. Degree \(O(b'+1)\) on each panel achieves the required accuracy. Evaluate the coefficients by truncated rational reciprocal and exponential series about the rational center with polynomial guard bits. Dyadic rational endpoints and a guard for \(b'\) may be used in the cutoff construction. The oscillation is integrated by the same moments \(I_j\), so its physical wavelength need not be resolved by spatial sampling. Use \(b'=b_0+O(\log(2+AB)+\log(2+T_xT_y))\) with fixed guards for the prefactors. This piecewise approximation is used only to compute the retained integrals. Fourier truncation used the derivative bounds for the actual fixed gate.

In particular the construction contracts a joint positive angular window and a product-sensitive weight on the full modular graph at high precision. To resolve narrower windows the displayed Fourier inventory grows with both \(P/\ell_i\). Neither the phase evaluation nor the window sum supplies a choice of box that isolates a proper factor.
