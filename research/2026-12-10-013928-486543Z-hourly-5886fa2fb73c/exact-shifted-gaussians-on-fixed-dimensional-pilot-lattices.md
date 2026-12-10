# Exact shifted Gaussians on fixed-dimensional pilot lattices

Fix an ambient dimension \(d\). Supply a positive integer \(q\), a nonzero integer vector \({\bf r}\in\mathbb Z^d\), and a rational variance \(0<\sigma^2\le1\). Let \(\theta\in[0,1]^d\) be a fixed centre, accessible through rational enclosures to any requested precision. For the two lattices
\[
 \Lambda=\mathbb Z^d+\mathbb Z{\bf r}/q,\qquad
 \Lambda'=\Pi\mathbb Z^d,\quad
 \Pi=I-{\bf r}{\bf r}^{\mathsf T}/\|{\bf r}\|^2 ,
\]
one can draw a lattice point with probability proportional to \(\exp(-\|x-t\|^2/(2\sigma^2))\), at \(t=\theta\) or \(t=\Pi\theta\), respectively. The expected work is polynomial in the written bit lengths, including the cost of obtaining the centre to the requested precision if that cost is polynomial in its bit length. The bound holds for each fixed centre. In particular \(\sigma=1/(16\lceil\sqrt T\rceil)\) contributes only \(O(\log(2T))\) input bits. These two draws give the discrete and continuous posterior lifts of a wrapped Gaussian phase. [Pilot phase laws and their common jitter](linear-cost-sampling-at-three-or-four-written-pilot-scales.md#relative-smoothing-inside-the-rational-subspace)

## A centred proposal

Write \(K\) for either lattice and \(h\le d\) for its rank, with Euclidean geometry in its span. The rank-zero case returns zero. The lattices have rational bases of polynomial bit length. For \(\Lambda\) take a column lattice basis of \(qI,{\bf r}\) and divide by \(q\). For \(\Lambda'\) take the columns of \(\Pi\), clear denominators, form a column lattice basis, and undo the scaling. Hermite normal form implements both operations. Work with exact rational Gram matrices. [Integer lattice reduction](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

Take a size-reduced \(3/4\)-LLL basis matrix \(B\), with Gram–Schmidt lengths \(g_i\). For an effective integer \(C_d\ge1\),
\[
 C_d^{-1}\sum_i z_i^2g_i^2\ \le\ \|Bz\|^2\ \le\ C_d\sum_i z_i^2g_i^2 .
\]
Indeed, in orthonormal Gram–Schmidt coordinates \(B\) has the form \(D\mu\) for \(D=\operatorname{diag}(g_i)\) and a unit upper triangular \(\mu\). The entries above the diagonal of \(D\mu D^{-1}\) are bounded by \(2^{d/2}\) because \(|\mu_{ij}|\le1/2\) and \(g_i/g_j\le2^{(j-i)/2}\) for \(i<j\). The inverse is a finite geometric sum in a strictly upper triangular matrix. Both operator norms therefore have explicit bounds depending only on \(d\); use an integer exceeding both squared bounds.

Draw independent integer coordinates \(z_i\) from centred one-dimensional discrete Gaussians of widths \(s_i=\sqrt{C_d}\sigma/g_i\). Accept \(V=Bz\) with probability
\[
 \exp\!\left(-\frac{\|Bz\|^2-C_d^{-1}\sum_i g_i^2z_i^2}{2\sigma^2}\right).
\]
On acceptance \(V\) has the centred Gaussian law on \(K\). Its acceptance probability is at least the product of the one-dimensional Gaussian normalizers at \(s_i/C_d\) divided by those at \(s_i\). The sum of \(\exp(-k^2/(2s^2))\) over \(k\in\mathbb Z\) is between constant multiples of \(1+s\), by comparison with a Gaussian integral for the upper bound and the central \(|k|\le s\) terms for the lower. The accept probability is bounded below solely in terms of \(d\).

For completeness, at any width \(s\) with written rational \(s^2>0\), put \(a=\max(1,\lceil s\rceil)\). Draw \(j\ge0\) with probability \(E_j/3\), \(E_j=2^{-\max(0,j-1)}\); this uses a constant-mean geometric tail. Draw \(|k|\) uniformly in \([ja,(j+1)a)\) and give it a fair sign. Accept with probability \(\exp(-k^2/(2s^2))/E_j\), including an additional factor \(1/2\) at zero because its two signs coincide. The exponential is at most \(\exp(-j^2/2)\le E_j\). The success probability is the exact one-dimensional normalizer divided by \(6a\), bounded below uniformly in \(s\). Ordinary integer arithmetic computes \(a\) from \(s^2\). The size of each proposed coordinate has bit length \(O(\log(2+a)+\log(2+j))\).

## A shift by an arbitrary lazy centre

Write \(D=\operatorname{dist}(t,K)\) and \(\rho_t=\sum_{x\in K}\exp(-\|x-t\|^2/(2\sigma^2))\). Every translate of \(2K\) in the span has covering radius at most \(\sqrt d\) in both applications. For \(K=\Lambda\) this follows by rounding in \(2\mathbb Z^d\). For \(K=\Lambda'\), round in \(2\mathbb Z^d\) and apply the orthogonal projection, which can only shorten the error. Consequently the same bound holds for all cosets used below. Obtain a rational \(t_0\) in the span with \(\|t_0-t\|\le\delta=\sigma^2/(100(d+1))\), projecting a rational ambient approximation in the second case.

Compute \(D_0^2=\operatorname{dist}(t_0,K)^2\) and an exact closest point \(y_i\) to \(t_0\) in each of the \(2^h\) cosets of \(2K\) in \(K\). A fixed-dimensional closest-point search here uses polynomial bit work. In each reduced basis, nearest-plane rounding gives a radius at most \((\sum_{\ell\le h}g_\ell^2)^{1/2}/2\le c_d g_h\). Only \(O_d(1)\) last coefficients can attain that radius, by projecting onto the last Gram–Schmidt direction. For each candidate solve the resulting prefix closest-point problem recursively, using its own nearest-plane bound. The prefix is reduced, the depth is fixed, and all squared distances and coefficient interval comparisons can use rational arithmetic. Translates use a shifted target and the basis \(2B\). This computes exact minima only for the rational approximation \(t_0\).

The inequality \(|\operatorname{dist}(t,A)-\operatorname{dist}(t_0,A)|\le\delta\), applied to the lattice or a coset, gives \(|D_0^2-D^2|\le\sigma^2/8\). In each coset \(\|y_i-t\|\) is at most its true minimum distance plus \(2\delta\); squaring and using the covering-radius bound gives
\[
                       \|y_i-t\|^2\le\|x-t\|^2+\sigma^2
                       \qquad (x\in y_i+2K).
\]
Ties at a Voronoi boundary of the actual centre require no decision.

Choose one coset uniformly, draw \(V\) from the centred Gaussian on \(K\) as above, and propose \(x=y_i+2V\). Accept with probability
\[
 \exp\!\left(-1+\frac{D_0^2+\|V\|^2-\|x-t\|^2}{2\sigma^2}\right).
 \tag{1}
\]
Indeed the midpoint \(y_i+V\) lies in \(K\), hence
\[
 \|x-t\|^2+\|y_i-t\|^2=2\|y_i+V-t\|^2+2\|V\|^2
                       \ge 2D^2+2\|V\|^2 .
\]
Combining the inequalities bounds (1) by one. Multiplying the proposal mass by (1) leaves a common constant times \(\exp(-\|x-t\|^2/(2\sigma^2))\). The mean acceptance equals \(2^{-h}\exp(-1+D_0^2/(2\sigma^2))\rho_t/\rho_0\). For any true closest point \(z\), pair \(z+w\) with \(z-w\) in \(\rho_t\). The averaged exponential includes the factor \(\cosh(\langle z-t,w\rangle/\sigma^2)\ge1\), so that
\[
                     e^{D^2/(2\sigma^2)}\rho_t\ \ge\ \rho_0 .
\]
It follows that (1) accepts with probability at least \(2^{-h}e^{-1-1/16}\), even when the unscaled ratio \(\rho_t/\rho_0\) is exponentially small.

All exponential comparisons use a fresh uniform threshold and certified absolute precision. An exponent known to be far below the precision cutoff can be bounded by its negligible probability. In (1), \(b\) absolute comparison bits need only \(b+O_d(1+\log(2+\|x\|)+\log(1/\sigma^2))\) bits of the centre. This follows from the difference-of-squares bound and the unit Lipschitz bound on the exponential for nonpositive exponents. The rational arithmetic has polynomial bit length in the input, coordinate bit lengths, and comparison precision. The proposed coordinates have the geometric block tail above, unchanged up to a constant factor after the centred rejection. Additional comparison bits have a geometric tail conditional on the proposal and on the fixed centre. Together with the constant mean number of attempts this proves the claimed bit bound. For comparison, when numerical probabilities are desired, (1) estimates the *scaled* ratio \(e^{D_0^2/(2\sigma^2)}\rho_t/\rho_0\) up to its known multiplier \(2^he\) using bounded coins.

## Lifting the discrete and continuous phase posteriors

On a full block of \(q\) integer pilot sites, the prior torus phase is uniform on the finite subgroup generated by \({\bf r}/q\). Add an independent ambient \(N(0,\sigma^2 I_d)\) and report its sum with the phase modulo \(\mathbb Z^d\). Conditional on a representative \(\theta\) of this report, sample \(x\) on \(\Lambda\) with centre \(\theta\). Then \([x]\) is the conditional prior phase and \(\theta-x\) the jointly coupled **unwrapped** normal jitter. Indeed the wrapped likelihood sums the Gaussian over all integer lifts of each equally likely site. Put \(g=\gcd(q,r_1,\ldots,r_d)\) and compute integers \(a_i,c\) with \(\sum a_i r_i+cq=g\). An index for the phase is \(k_0=(\sum_i a_i qx_i)/g\bmod(q/g)\); at \(q/g=1\) use zero. Choose one independent uniform \(0\le j<g\) and return \(k_0+jq/g\) as the uniform compatible index in \([0,q)\). The pilot block origin is added to this index when its left endpoint is a multiple of \(q\). For the native clock \(q=JP\varphi(n)\) is computable given the factors of \(n\). The full-block prior is part of this posterior statement.

For the continuous phase prior \([{\bf r} A]\) with \(A\) uniform on \([0,1)\), put \(g_0=\gcd(r_1,\ldots,r_d)>0\) and \(w={\bf r}/g_0\), a primitive integer vector. Its real lifts form the distinct parallel lines with labels \(y\in\Pi\mathbb Z^d\), namely \(y+\mathbb Rw\). The prior gives the same linear density on every lifted line: the integer vectors projecting to \(y\) differ by integer multiples of \(w\), and one turn with parameter \(u\in[0,1)\) has length \(\|w\|\). Integrating the Gaussian likelihood along a line therefore gives a common constant times \(\exp(-\|y-\Pi\theta\|^2/(2\sigma^2))\). Use the shifted sampler on \(\Lambda'\) at \(t=\Pi\theta\) to choose the line. With an independent standard normal \(Z\), put
\[
                x=y+(I-\Pi)\theta+\sigma Z\,w/\|w\| .
\]
The sampler can return the line label \(y\), the real lift \(x\), the phase \([x]\), and the unwrapped jitter \(\theta-x\) together. An exact lazy standard normal is \(\sqrt{-2\log H}\cos(2\pi V)\) for independent uniforms \(H,V\). The extra guard bits for small \(H\) are \(O(1+\log(1/H))\), which has an exponential tail. Twice the output precision before taking the square root suffices near \(H=1\).

To recover the original scalar if required, take \(a\in\mathbb Z^d\) with \(a\cdot w=1\); then \(u=\{a\cdot x\}\) is the primitive circle parameter. Given this phase, \(A=(u+j)/g_0\) for an independent uniform \(j\in\{0,\ldots,g_0-1\}\). Conditional on \(y,\theta\), the scalar \(a\cdot x\) is normal of standard deviation \(\sigma/\|w\|\). Its wrapped density is \(O(1+\|w\|/\sigma)\) everywhere by summing the Gaussian tails, so extracting the fractional part has a geometric precision tail after \(O(\log(2+\|w\|)+\log(1/\sigma))\) guard bits. Continuous outputs are provided through rational enclosures. An enclosure of width \(2^{-b}\) costs expected bit work polynomial in \(b\) and the written input. The midpoint acceptance estimate and the two posterior constructions arose in joint discussion.
