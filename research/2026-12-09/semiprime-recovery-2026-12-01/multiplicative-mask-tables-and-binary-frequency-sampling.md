# A compact multiplicative mask table and its additive spectrum

Let \(N=pq\) be a product of distinct odd primes. Choose a unit of Jacobi sign \(-1\) and name \(p\) as the prime where it is square. The [local square subgroup sampler](a-labelled-sample-for-one-mixed-root.md) gives independent uniform draws in \(H=\ker(\chi_p|_U)\) and in the group \(U\) of all units, without knowing \(p\). The normalized mean-square norm below is \(\|g\|_{2,N}^2=N^{-1}\sum_{x<N}|g(x)|^2\). Use normalized Fourier coefficients \(\hat g(k)=N^{-1}\sum_{x<N}g(x)e^{-2\pi ikx/N}\).

## Sampling the table and locating its spectral mass

For each group \(G=H,U\) independently, sample \(k+1\) independent uniform elements \(a_{G,0},\ldots,a_{G,k}\) and retain them. The corresponding public map from \(k\) bits is
\[
 P_G(b)=a_{G,0}\prod_{i=1}^k a_{G,i}^{b_i}\pmod N .
\]
For each fixed table let \(\mu_G(x)=2^{-k}\#\{b:P_G(b)=x\}\). Define the signed feature \(g(x)=N(\mu_H(x)-\mu_U(x))\). Its table and a random signed output are available in polynomial bit work in \(k,\log N\). In particular its Fourier amplitude at any specified frequency is a difference of two bounded sampling means. Computing \(g\) at a prescribed numerical \(x\) requires controlling the numbers of preimages.

For two different bitstrings the quotient of the two products is uniform in \(G\), because the exponent difference is \(1\) or \(-1\) in at least one independent generator. The random offset makes either output uniform independently of this quotient. Thus table averaging makes distinct strings pairwise independent, including the all-zero string. Center each \(\mu_G\) at \(1_G/|G|\). Summing the variances of the point masses gives exactly
\[
 \mathbb E\|N(\mu_G-1_G/|G|)\|_{2,N}^2=N2^{-k}(1-1/|G|).
\]
The two tables are independent, so for \(g_*=(N/\varphi(N))\chi_p1_U\) we have \(\mathbb E\|g-g_*\|_{2,N}^2\le2N2^{-k}\). This yields the following unconditional factoring target for every such \(N\).

* With \(k=\lceil\log_2(256N)\rceil\), with probability at least \(7/8\) we have \(\|g-g_*\|_{2,N}\le1/4\). Then \(\langle g,\chi_p\rangle_N\ge3/4\) and \(\|g\|_{2,N}<2\), by \(\langle g_*,\chi_p\rangle_N=1\) and \(\|g_*\|_{2,N}^2=N/\varphi(N)\le15/8\).
* On those tables, at least \(9/64\) of the normalized additive Fourier power of \(g\) is on nonzero multiples of \(q\). Indeed \(\widehat{\chi_p}\) vanishes elsewhere, and \(\|\chi_p\|_{2,N}^2=1-1/p\). Apply Cauchy–Schwarz on that support and divide by \(\|g\|_{2,N}^2\). One draw from the normalized power law on such a table therefore returns a factor by gcd with probability at least \(9/64\). Even a sampler of total variation error \(1/16\) suffices. A zero table can be treated as an unsuccessful trial. The sampler's running time and failure handling on *all* generated tables must be paid.
* For an optional stronger guarantee, \(k=\lceil\log_2(256N^2)\rceil\) ensures with probability at least \(7/8\) that \(\max_x |g(x)-g_*(x)|\le1/4\), using \(\|g-g_*\|_\infty^2\le N\|g-g_*\|_{2,N}^2\). On each unit the sign of the count difference then gives the hidden local sign. Neither conclusion calls for enumerating the strings to generate the table.

Thus this explicit multiplicative indexing achieves constant signal at polynomial setup cost. The remaining operation is classical *power sampling* or another decoder. Individual bounded signed samples of a Fourier amplitude do not implement that operation. The fixed table can have exponentially many preimages to sum over at its output coordinates.

## A classical frequency sampler in ordinary binary coordinates

Here is a representation for which the power-sampling step can be performed up to a constant loss on any target frequency set. This also identifies a concrete limitation on converting the multiplicative table into this representation.

Let \(D=2^n\) be the first power of two exceeding \(N\). Suppose a real feature on \(0\le x<N\) has coefficients given by a rational binary matrix product of width \(w\),
\[
 g(x)=v^\top A_{0,x_0}A_{1,x_1}\cdots A_{n-1,x_{n-1}}z,
\]
where \(x_i\) are the bits of \(x\), least significant first. Count all matrix entries and their bit lengths. Choose a uniform \(t\bmod N\) and define \(G_t(x)=g((x+t)\bmod N)\) on \(0\le x<N\), and zero elsewhere in \(0\le x<D\). This has width \(O(w)\). Split at \(N-t\) into the two ordinary integer-addition cases. Addition of a fixed signed constant modulo \(D\) needs one carry bit per transition, and interval tests can track the comparison at the most significant differing bit seen so far. Sum the two disjoint cases. This construction has polynomial size in the original description and \(n\).

One can sample the \(D\)-point Fourier power of \(G_t\) classically to total variation \(\delta\) in polynomial bit work in the description length, \(n,\log(1/\delta)\). To see this, the unnormalized prefix mass for \(k=a\bmod 2^j\) is
\[
 \sum_{k\equiv a\bmod 2^j}|\widehat G_t(k)|^2=
 \frac1{D2^j}\sum_{x\equiv y\bmod D/2^j}
 G_t(x)\overline{G_t(y)} e^{-2\pi i a(x-y)/D}.
\]
For the low \(n-j\) bits choose equal digits of \(x,y\). For each higher bit sum independently over both choices. The phase is a product of per-bit phases. Thus the sum is the product of \(n\) matrices on pairs of states of the original representation, contracting matrices of width \(O(w^2)\). At \(j=0\) the total mass is rational and can be computed exactly. If it vanishes, report an empty spectrum. Otherwise divide by the total and sample successive low bits from the two child masses.

For precision, multiply each rational input layer by a common denominator, which leaves the normalized spectrum unchanged. The total number of bits introduced is polynomial in the input. All intermediate contraction magnitudes have polynomial bit length by the triangle inequality on the products and paths. The positive total has a polynomial-bit lower bound from its exact rational expression (for integer amplitudes even \(1/D\) suffices). Hence normalized node masses can be computed to absolute error \(\epsilon=O(\delta/D)\) with polynomially many precision bits. Clip the two estimates at zero and normalize, using any fallback when both vanish. At a node of true probability \(s\) the resulting error in the binary branching law is \(O(\min(1,\epsilon/s))\). Weight by \(s\) and sum over the fewer than \(2D\) nodes of the full tree to bound total variation by \(O(D\epsilon)\), while only \(n\) levels on the sampled path require evaluation. Finite sampling of each binary probability to the same absolute accuracy changes only the constant. Sequential Fourier measurements and tensor simulations are established techniques. The prefix identity gives the direct classical computation used here. [Griffiths and Niu](https://doi.org/10.1103/PhysRevLett.76.3228) · [Browne on classical simulation](https://arxiv.org/abs/quant-ph/0612021)

Round the sampled dyadic frequency \(j\) to \(\operatorname{round}(Nj/D)\bmod N\). For the exact dyadic power sampler, averaging its law over \(t\) kills all cross terms between distinct \(N\)-frequencies. The resulting law of \(j\) is the following explicit mixture. First take \(\ell\) with probabilities \(|\hat g(\ell)|^2/\|g\|_{2,N}^2\). Its conditional probability for \(j\) is
\[
 \frac1{DN}\left|\sum_{x=0}^{N-1}e^{2\pi i x(\ell/N-j/D)}\right|^2 .
\]
Indeed \(\|G_t\|_{2,D}^2=(N/D)\|g\|_{2,N}^2\) is independent of \(t\). For the closest cyclic grid point \(j/D\) the frequency error is at most \(1/(2D)\). The finite sine quotient has magnitude at least \(2N/\pi\) there. The probability of this bin is at least \(4N/(\pi^2D)>2/\pi^2\), and rounding recovers \(\ell\). Thus for *any* target set the probability of landing in it is at least \(2/\pi^2\) times its \(N\)-point power mass, less the dyadic sampling error. This constant recovery guarantee suffices for gcd testing and does not assert total variation \(\delta\) from the original \(N\)-point law.

## The width required by the local character

For the same representation let \(A=2^{\lfloor n/2\rfloor}\), \(B=D/A\), and unfold the values \(g(i+Aj)\), set to zero when \(i+Aj\ge N\), into an \(A\)-by-\(B\) matrix. Its rank is at most \(w+1\). The unpadded matrix factors across the bit boundary through \(w\) states. Zeroing full columns preserves rank, and restoring the one possible partial column costs at most one.

For either \(\ell\mid N\), the corresponding matrix \(T_{ij}=\chi_\ell(i+Aj)\) is formed by selecting or repeating rows and columns of the \(\ell\)-square matrix with entries \(\chi_\ell(a+b)\). The latter has operator norm \(\sqrt\ell\) by the prime quadratic Gauss sum. Multiplication by \(A\) permutes residues modulo the odd prime \(\ell\), so the repetition operators give
\[
 \|T\|_{\rm op}\le \sqrt{\ell\lceil A/\ell\rceil\lceil B/\ell\rceil}.
\]
Bounding the nuclear norm of the unfolded feature by \(\sqrt{w+1}\) times its Frobenius norm proves
\[
 \frac{|\langle g,\chi_\ell\rangle_N|}{\|g\|_{2,N}}
 \le \sqrt{\frac{(w+1)\ell\lceil A/\ell\rceil\lceil B/\ell\rceil}{N}}
 \le \sqrt{\frac{7(w+1)}{\min(p,q)}}.
\]
For the last step expand the ceilings using \(D<2N\), \(A+B\le3\sqrt N\), and \(\ell/N\le1/\min(p,q)\). The loose constant seven also covers exact powers in the split. An approximation with relative mean-square *norm* error \(\epsilon\) gives an upper bound \(\epsilon+(1+\epsilon)\sqrt{7(w+1)/\min(p,q)}\) for the original feature, by the triangle inequality.

On balanced semiprimes a feature of width \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) therefore has normalized local-character correlation at most \(N^{-1/4+o(1)}\). In particular the high-correlation multiplicative table above cannot be converted to such an ordinary digit representation even to a small fixed relative norm error on its good draws. The estimate concerns overlap with these characters. Additive power on multiples of a factor can arise from other observables. A quarter-cost sampler for the multiplicative table, or another efficient means of recovering the mixed residue from the labelled samples, is still open.
