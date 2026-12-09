# The largest proper divisor in the primitive angular mean

For a balanced semiprime, the spatial coefficients of the primitive angular mean at its two prime factors have constant size at height \(\lceil\sqrt N\rceil\). For general composites there is a scale at which the largest proper divisor has a constant coefficient and the *total squared norm* grows at most linearly in the number of distinct prime factors. This gives an all-input reduction using readings requested in pairs. Each member of a pair is uniform on a public grid. The reduction quantifies the accuracy and time that an angular-mean evaluation would need. [Balanced primitive angular mean](primitive-angular-readings-and-the-factor-coefficient.md) [Earlier significant-Fourier decoding for a different reading](paired-factor-cosines-on-public-prime-grids.md)

## The spatial coefficient and the energy at its scale

Write \(n=\lceil\log_2 N\rceil\). Primality testing and trial division through \(2n\) take polynomial bit time. Consider an unsplit composite \(N\) whose least prime factor \(p\) exceeds \(2n\), set \(D=N/p\), and put \(r=\omega(N)\le n\). Include prime powers. One of the public dyadic heights \(H\) between \(\sqrt N\) and \(2N\) satisfies \(D\le H<2D\), since \(D\ge\sqrt N\). At that height the zero angular mode is
\[
 C_H(z)=\frac1H\sum_{h\ge1}W(h/H)c_h(N)e(hz),
 \qquad W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)} .
\]
Here \(e(x)=\exp(2\pi i x)\) and \(c_h(N)\) is Ramanujan's sum. Since \(D\mid N\), the coefficient at \(D\) is \(W(D/H)\varphi(D)/H\). We have
\(\varphi(D)/D\ge 1-\sum_{\ell\mid D,\ \ell\ {\rm prime}}\ell^{-1}\ge1-r/p\ge1/2\).
Also \(D/H\ge1/2\) and \(W(x)\ge 2e^{-5\pi/2}\) on \([1/2,1]\). The coefficient is at least \(c_*=\tfrac12 e^{-5\pi/2}\).

For any integer \(h\), \(|c_h(N)|\le(h,N)\). This follows prime by prime from the prime-power Ramanujan sum, whose possible magnitudes at \(\ell^b\) are \(0,\ell^{b-1},\varphi(\ell^b)\). Grouping by \(a=(h,N)\) in Parseval's identity gives
\[
 \|C_H\|_2^2\le\sum_{a\mid N}\left(\frac aH\right)^2
                       \sum_{j\ge1}W(aj/H)^2
       \ll 1+\frac1H\sum_{\substack{a\mid N\\a<N}}a
       \le 1+p\big(\sigma_{-1}(N)-1\big)
\]
up to an absolute constant throughout. Indeed, \(v^2\sum_{j\ge1}W(vj)^2\ll v\) for \(v\le1\) by integral comparison with an exponential majorant, and the expression is bounded for \(v\ge1\). Every proper divisor satisfies \(a\le H\). The remaining \(a=N\) contributes \(O(1)\). Finally
\[
 \sigma_{-1}(N)\le\prod_{\ell\mid N,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}
   \le \exp\big(r/(p-1)\big),
 \qquad p\big(\sigma_{-1}(N)-1\big)=O(r).
\]
In particular the estimate holds with an explicit absolute multiple of \(1+n\) known to the procedure, without knowing \(D,p,r\). For example \(W(x)^2\le 16 e^{-2x}\) for \(x>0\), by bounding \(x^{1/2}e^{-x}\) for \(x\ge1\) and using symmetry \(x\leftrightarrow1/x\) for \(0<x\le1\). Thus \(v^2\sum W(vj)^2\le16v^2/(e^{2v}-1)\).

## A finite grid and bounded responses

Take \(M\) to be the least power of two exceeding \(16N^2\), and write \(f(x)=C_H(x/M)\), \(x\in\mathbb Z/M\mathbb Z\). Since \(|c_h(N)|\le h\), the total absolute coefficient tail from \(h\ge M\) is \(O(H e^{-c M/H})\) for an absolute \(c>0\). This is exponentially small in \(N\) at every trial height. Discarding the tail changes either the grid or continuous function by that amount in supremum norm, and Parseval agrees on the remaining \(M-1\) frequencies. Consequently at a good height \(|\widehat f(D)|\ge 7c_*/8\) for all sufficiently large \(N\), and \(\mathbb E_x|f(x)|^2\le U=1000(1+n)\), increasing a fixed finite-input cutoff if necessary. Use the normalized discrete transform.

For the following **conditional evaluation interface**, suppose a single public procedure at the trial height can be called at a requested \(x\) with independent fresh coins on each call. At a good height, for uniform \(x\) and the fresh coins, assume its complex output \(Y(x)\) obeys
\[
 \Pr\{|Y(x)-f(x)|>\eta\}\le\delta,\qquad
 \mathbb E[\text{bit work}]\le P(n),
\]
where \(P(n)\ge1\) is a public bound. No promise is needed on the other trial heights. Take \(B=\lceil 16U/c_*\rceil\), \(\eta=c_*/32\), and \(\delta=c_*/(256B)\), rounding down to rational tolerances if needed. Fix the call deadline \(P(n)/\delta\) rounded up, replace unfinished or malformed outputs by zero, and radially clip every result to the complex disk of radius \(B\). Denote the conditional mean of the resulting bounded response by \(g(x)\). On a uniform good-scale label the time cutoff adds at most \(\delta\) to the bad probability. Radial projection is nonexpansive, and clipping \(f\) costs at most \(U/B\) in average absolute error. Hence
\[
 \mathbb E_x|g(x)-f(x)|\le U/B+\eta+4B\delta<c_*/4 .
\]
This retains \(|\widehat g(D)|\ge c_*/2\). All inequalities have slack for rounding the clipping operation to fixed absolute precision much smaller than \(c_*\). The acquisition hypothesis is for the angular mean. Bounds on evaluations at particular angles or on separate nonzero angular modes do not give this hypothesis.

## Finding a factor from two correlated requests

At depth \(b\in\{0,\ldots,\log_2 M\}\) consider a residue \(a\bmod 2^b\). Draw \(x\) uniformly modulo \(M\), and independently \(t\) uniformly in the subgroup of multiples of \(M/2^b\). Then
\[
 \mathbb E_{x,t}\big[g(x+t)\overline{g(x)}e(-at/M)\big]
     =\sum_{j\equiv a\ ({\rm mod}\ 2^b)}|\widehat g(j)|^2 .
 \tag{1}
\]
This follows from discrete Fourier orthogonality twice. Use independent calls at \(x+t\) and \(x\), including when \(t=0\). Their product samples the same expectation. Each request is marginally uniform conditional on the entire history preceding this pair. The estimator uses the joint labels \(x,x+t\), which the procedure selects itself.

Start with the whole frequency set and test its two children successively down the binary tree of low-order bits. For a bucket energy target \(s=(c_*/2)^2\), estimate the real part in (1) within \(s/8\) and retain estimates above \(s/2\). With accurate tests, the branch containing \(D\) survives and every retained bucket has mass at least \(3s/8\). Parseval and \(|g|\le B\) bound the total mass by \(B^2\). Impose a public cap of \(\lceil 8B^2/(3s)\rceil\) retained buckets per depth and abandon a height on overflow. There are at most twice that many tests per depth. Each sample has magnitude at most \(B^2\), so independent averaging and Hoeffding's inequality cost \(\operatorname{poly}(n)\) pairs per test for a total failure probability below \(1/4\) per good height, also under adaptive choices of buckets. Evaluate the rational-label phases to a sufficiently small fixed fraction of \(s/B^2\).

At a leaf \(j\), check \(1<\gcd(j,N)<N\). On the retained correct branch \(j=D\) the gcd equals \(D\). All factors returned are verified. Each pass through the \(O(n)\) scales has conditional success at least \(3/4\), even if every other scale fails, and costs at most \(P(n)\operatorname{poly}(n)\) bit operations. Independent repetition gives the same bound in expectation up to an absolute constant. Splitting both children recursively terminates in fewer than \(2n\) nodes since the total prime factor count with multiplicity is at most \(n\). For a monotone \(L_N[1/4,O(1)]\) envelope for \(P\), this overhead preserves the exponent. In the semiprime case the good scale is comparable to the larger prime, including when the two primes have very different sizes. The stated angular-mean evaluations at that cost remain open.
