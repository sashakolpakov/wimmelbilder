# Physical rectangle bounds on folded label fibers

On the odd inverse graph modulo \(M=2^m\), an operand pair \((x,y)\) has \(0\le x,y<M\) and \(xy=N\bmod M\), with \(N\) odd. Supply readings \(c_i=[x+\beta_i y]_M\) on the same pair, and ordinary half-open integer intervals \(I_x,I_y\subseteq[0,M)\). Write \(B=I_x\times I_y\), \(a=|I_x||I_y|/M^2\). The following algorithm computes lower and upper Grams for restriction to \(B\). For an eligible scalar law with positive mass in the rectangle it also samples the actual restricted law exactly, with expected overhead bounded by the ratio of the upper mass to the true mass. A computable lower mass certifies this ratio. All three conclusions refer to physical intervals on the canonical operands.

Use the arbitrary-slope compiler with its stated chart and precision costs. Its site \(s\) carries a known dyadic multiplicity \(\mu_s\), a joint label tuple \(c\), and one arithmetic progression of represented \(y\)'s. Multiple sites with coincident tuple contribute separately. Write \(w(c)\ge0\) for an eligible common weight and \(v(c)\) for a supplied polynomial feature column. Define the *unrestricted word Gram on a stratum* by
\[
 G_\mu=\sum_{s:\mu_s=\mu}\mu\,w(c)\,v(c)v(c)^*,\qquad G=\sum_\mu G_\mu .
\]
The same construction with \(v=1\) gives scalar masses. There are at most \(m+1\) strata. [Joint-label compiler, multiplicities and conditional reconstruction](compiling-joint-folded-labels-at-arbitrary-dyadic-slopes.md)

## From the physical box to finite rotation counts

Put \(P=M/\mu\). At a site there are unique \(y_*,x_*\in[0,P)\) such that its words have the form
\[
 y=y_*+Pj,\qquad x=x_*+P[t-\beta_0 j]_\mu,\qquad
 t=(c_0-x_*-\beta_0y_*)/P\bmod\mu,\quad 0\le j<\mu .
\]
Indeed all represented \(y\)'s have the same residue modulo \(P\) by the scaled isometry in the compiler. The folded label fixes \(x=[c_0-\beta_0y]_M\). For \(\mu>1\) the base slope must be odd, since an even slope has regular valuation zero on odd inputs. Thus both operands occupy one full progression with step \(P\). The singleton formula has its direct interpretation.

Each interval retains either the floor or the ceiling of its length divided by \(P\) in the appropriate index coordinate, at consecutive indices. For \(z=x,y\) put \(h_z^-=\lfloor|I_z|/P\rfloor,\ h_z^+=\lceil |I_z|/P\rceil\). Define \(F(H,K;t)=\#\{0\le j<K:[t-\beta_0j]_\mu<H\}\) and compute
\[
 L_\mu=\min_t F(h_x^-,h_y^-;t),\qquad U_\mu=\max_t F(h_x^+,h_y^+;t).
\]
The minimum and maximum range over all phases and are integers. The interval starts affect only the phase once their retained lengths are fixed. Monotonicity in \(H,K\) now gives \(L_\mu\le n_B(s)\le U_\mu\), where \(n_B(s)\) is the actual number of represented words in \(B\). The Euclidean prefix algorithm computes these extrema in polynomial bit work in \(m\), including for small windows and large signed slopes. Computation works at \(\mu=1\) using \(F(H,K;0)=HK\). For a single clipped coordinate the bounds reduce to its two rounded lengths, so they agree whenever \(P\) divides the length. [Exact rotation extrema and canonical endpoints](exact-translation-extrema-for-a-modular-rotation.md)

The Loewner bounds for the unknown clipped Gram are
\[
 G_-=\sum_\mu (L_\mu/\mu)G_\mu\ \preccurlyeq\ G_B\
 \preccurlyeq\ G_+=\sum_\mu (U_\mu/\mu)G_\mu .                 \tag{1}
\]
This follows separately at every site by multiplying a nonnegative scalar inequality by its positive semidefinite outer product. It holds simultaneously for all coherent coefficient vectors. Both bounding Grams are measured by the original compiler with supplied nonnegative integer site multiplicities \(L_\mu,U_\mu\), respectively. For fine relative factored Grams one may acquire each positive weighted domain's own frame. For a comparison at the scale of \(G\), the existing global frame also suffices because both new multiplicities are at most \(\mu\). Charge every chart, stratum and requested accuracy, including enough guard bits for any numerical comparison with a specified positive slack. If the measured matrices satisfy \((1-\delta)G_\pm\preccurlyeq\widehat G_\pm\preccurlyeq(1+\delta)G_\pm\), \(0<\delta<1\), return \(\widehat G_-/(1+\delta)\) and \(\widehat G_+/(1-\delta)\) as certified bounds. This comparison acts on quadratic forms.

## Exact conditional word sampling

For an eligible scalar law \(w(c)\) write \(S_-,S_B,S_+\) for the corresponding masses in (1). Sample a site with probability \(U_\mu w(c)/S_+\) using the original positive chart sampler with the new multiplicities. Recover its low residue \(y_*\) by the compiler's bit lifting and compute \(x_*\), the exact two index intervals, and their relative phase. Two affine floor sums give \(n=n_B(s)\). Accept with exact probability \(n/U_\mu\). Given acceptance, draw a uniform rank in \(\{1,\ldots,n\}\), then bisect the \(j\)-interval using the same floor sums to return its word of that rank. Sites with zero upper multiplicity are omitted. The count and bisection have polynomial bit cost, and the exact rational coin and uniform rank use polynomial expected fair-bit work in \(m\).

Assume \(S_B>0\). The acceptance probability is exactly \(S_B/S_+\), and each admitted physical word has output probability \(w(c)/S_B\). Hence \(S_+/S_-\) bounds the expected number of proposals whenever \(S_->0\). An upper mass of zero certifies emptiness of the positive measure on the rectangle. If \(S_-=0<S_+\), the lower bound supplies no runtime estimate. When \(S_B=0<S_+\) the conditional law is undefined and no proposal is accepted. The supplied label law can depend on \(N\). Rejection and bisection preserve every carry condition on the represented word. The only required aggregate measurements here are the eligible, reweighted chart measurements. In particular this gives a conditional sampler even for a rare box when upper and lower masses are comparable.

There is also a scalar relative approximation with a measured invoice. Each proposal returns a Bernoulli acceptance of mean \(p=S_B/S_+\). With a certified lower bound \(p_0>0\), \(O(\epsilon^{-2}p_0^{-1}\log(2/\gamma))\) independent proposals give relative error \(O(\epsilon)\) with failure probability at most \(\gamma\), by multiplicative Chernoff. Combine with a relative \(\epsilon\) measurement of \(S_+\). The deterministic interval \([S_-,S_+]\) itself gives fine relative accuracy when its certified width permits it. Sampling work here depends on numerical \(1/\epsilon\).

## A simultaneous bound across slopes and boxes

For odd \(\beta_0\) and \(\mu>1\), let \(A_\mu\) be one plus the sum of partial quotients of \([\beta_0]_\mu/\mu\). For fixed lengths every phase has count \(HK/\mu+O(A_\mu)\). A block of indices whose length is a convergent denominator stays within one grid spacing of the corresponding uniform grid, which bounds count error on that block by an absolute constant. A greedy expansion of \(K\) uses at most \(A_\mu\) such blocks. Rounding the two lengths adds at most two to the count error about \(\mu a\). Thus the exact bounds above satisfy
\[
 \mu a-C A_\mu\le L_\mu\le U_\mu\le\mu a+C A_\mu .
\]
In particular a law supported on \(\mu a\ge C A_\mu/\epsilon\), \(0<\epsilon\le1/2\) with sufficient absolute \(C\), has \((1-\epsilon)aG\preccurlyeq G_B\preccurlyeq(1+\epsilon)aG\), and the scalar conditional sampler accepts with probability at least \((1-\epsilon)/(1+\epsilon)\). For a law on mixed strata, (1) charges its actual masses. This application uses the classical interval discrepancy of rational rotations. [M.-C. Chang, *Partial quotients and equidistribution*, Propositions A′ and B](https://www.numdam.org/item/10.1016/j.crma.2011.06.007.pdf#page=2)

When the choice of base slope is free, a single odd slope with \(A_\mu=O(m^2\log(m+2))\) at **every** dyadic modulus can be found and verified in expected polynomial bit work. The prescribed-low-bits variant substitutes the measured bound from the frozen levels. Supplied label functions or unknown divisor residues need their own arithmetic reason for choosing that slope. The box guarantee applies to every hidden phase of the resulting fibers. [Simultaneous slope selection and the cost of prescribed bits](completing-a-dyadic-slope-with-small-box-discrepancy.md)

## Exact physical compilation on near-critical residues

Fix a dyadic \(H\mid M,\ H\ge2\), and retain \(y\) satisfying \(\beta_0 y^2=N\bmod H\). This region contains every site with multiplicity at least \(H\). For a regular stopping residue of depth \(e\), its multiplicity is at most \(2^v\), where \(v=\nu_2(\beta_0y^2-N)\) on that cylinder. The remaining terminal singletons have multiplicity one. An even slope gives an empty region. For an odd slope there are at most four roots modulo \(H\), found by successive dyadic lifting. Set \(S=\max(H,2^{\lceil m/2\rceil})\). Refine each of those roots to its classes \(r\bmod S\), at a total cost of \(O(1+\sqrt M/H)\) classes. On each class
\[
 x\equiv N r^{-1}-N r^{-2}(y-r)\pmod M
\]
because \(M\mid S^2\). Consequently \(0\le x,y<M,\ y=r\bmod S\), both physical interval restrictions, and all folded-label congruences together describe one bounded affine lattice chart. Each word has unit multiplicity. This prices exact polynomial moments and eligible fine weights, including relative Grams and positive exact sampling, directly on the entire specified critical region with its physical clips.

The last construction assumes fixed \(J\) for the cited fixed-dimensional fine supplier and charges its dimension, chart-specific weight regularity, numerical degrees, coefficient heights and requested accuracy. For a combined calculation, the remaining charts of the original compiler can be recognized by their regular valuation or their explicit singleton. Apply (1) to the complement. At \(H\) large this replaces the rectangle bounds by actual physical measurements on a small list of residue classes. Neither the conditional sampler nor the residue refinement establishes that a desired factor belongs to such a class or that the input label law puts useful mass on it.
