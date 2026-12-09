# A linear ramp and the factor sum

For \(N=pq\) with distinct odd primes, let \(F(x)=\chi_p(x)+\chi_q(x)\) on the \(N\)-cycle. These are Legendre characters, extended by zero at multiples of the corresponding prime. The symmetric signal has a public signed spatial sampler because \(F(x)=\#\{z:z^2=x\bmod N\}-1-(x/N)\). With the Fourier transform normalized by \(1/N\), its power is \(1/r\) at each \((N/r)j\), \(1\le j<r\), for \(r=p,q\), and zero elsewhere. [Signal, normalization and displacement sampler](paired-conic-measurements-and-factor-frequencies.md)

Draw a shift \(U\) with law \(K(u)=2u/[N(N-1)]\) on \(0\le u<N\). A uniform proposal accepted with probability \(u/(N-1)\) takes two proposals on average. Put \(G(x)=\mathbb E F(x-U)\) and \(C(c)=\mathbb E_x G(x)G(x+c)\). Shifting a signed spatial sample implements the convolution. At zero lag its energy has the exact value
\[
                         C(0)=\frac{p+q}{3N(N-1)}.                 \tag{1}
\]
On \(p<q<2p\) the public scale \(E_*=(17/8)\sqrt N/[3N(N-1)]\) satisfies \(16/17\le C(0)/E_*\le1\). Public scaling is therefore sufficient for a constant-accuracy lag test on this family.

## The exact correlation

At a nontrivial \(N\)-th root of unity \(z\), differentiating the geometric sum gives \(\sum_{u=0}^{N-1}uz^u=N/(z-1)\). Squaring the modulus of the probability-weighted multiplier at \(z=e^{2\pi i j/r}\) gives \(\csc^2(\pi j/r)/(N-1)^2\). The trigonometric identity used below is a special case of the Green function of a cycle. For an elementary verification take the cyclic second difference in \(a\) of \(\sum_{j=1}^{r-1}\csc^2(\pi j/r)e^{2\pi i aj/r}\). It is \(4-4r\,1_{r\mid a}\), and the sum has mean zero over \(a\). The function \((r^2-1)/3-2a(r-a)\) on \(0\le a<r\) has the same second difference and mean. This proves the identity. [Jorgenson, Karlsson and Smajlović on cycle kernels and cosecant sums](https://arxiv.org/abs/2305.00202)

Writing \(a_r=c\bmod r\) in \([0,r)\) yields
\[
 C(c)=\frac1{(N-1)^2}\sum_{r=p,q}
       \left[\frac{r^2-1}{3r}-\frac{2a_r(r-a_r)}r\right].
\]
Since \(1/p+1/q=(p+q)/N\), equation (1) follows. On the balanced family \(2\sqrt N<p+q<(3/\sqrt2)\sqrt N<(17/8)\sqrt N\), which proves the scale bounds. The source and these identities work at every ratio of the primes.

## What a labelled reading would disclose

For odd primes \(B\nmid N\), draw \(t\) uniformly modulo \(B\) and take \(c=\mathrm{round}(Nt/B)\). Write \(b(x)=1-6\{x\}(1-\{x\})\). Dividing the \(r\)-term of \(C(c)\) by its own value at zero gives \(b_r(c/r)\), where \(b_r(x)=(r^2 b(x)-1)/(r^2-1)\). The function \(b\) is \(6\)-Lipschitz periodically, so
\[
        |b_r(c/r)-b_r((N/r)t/B)|\le 3r/(r^2-1)\le4/r.
\]
Twice integrating the quadratic polynomial on \([0,1]\) gives Fourier coefficients \(3/(\pi^2 j^2)\) for \(j\ne0\) and zero at \(j=0\). This series converges absolutely. On a grid, aliases at every nonzero residue consequently contribute nonnegative cosine scores. At the residue \(N/r\bmod B\) the unrounded \(r\)-component scores at least \(3/\pi^2\), and both components score nonnegatively at that residue. The constant in \(b_r\) has zero correlation there.

The normalized correlation is a convex combination of the two components with weights proportional to \(r-1/r\). One weight is at least \(1/2\). Consequently one of the two factor residues has cosine score at least
\[
       3/(2\pi^2)-4/\min(p,q).
\]
This uses every harmonic, including those outside the four fundamental lines. For the balanced family with both primes above 400, the corresponding score using the public scale \(C(c)/E_*\) exceeds \(0.13\). Uniformly labelled independent bounded responses whose actual mean is within \(1/16\) of that scaled correlation on average over \(t\) still give a score exceeding \(1/16\). The same statement holds at all ratios with \(C(0)\) as scale. The fixed-list decoder recovers \((p+q)^2\) from such scores. [Reconstruction and error budget](factor-cosines-without-a-consistent-prime-label.md)

## Partial sums and an ordered spatial measurement

Let \(V_a=\sum_{x=0}^a F(x)\), \(0\le a<N\), and \(\mu_1=\sum_x xF(x)\) on canonical representatives. Here \(\sum F=0\), so \(\sum_a V_a=-\mu_1\). The cyclic differences satisfy \(G(a)-G(a-1)=-2F(a)/(N-1)\), because the affine ramp has one jump. Both \(G\) and the centered \(V\) have mean zero. Equation (1) now gives the exact identity
\[
              12\sum_a(V_a-\overline V)^2=(N-1)(p+q).
\]
The number of cuts \(a\) between \(x\) and \(y\) is \(|x-y|\). Summing separately over \(x\le a<y\) and \(y\le a<x\) therefore gives \(\sum_{x,y}|x-y|F(x)F(y)=-2\sum_a V_a^2\). It follows that
\[
 6\sum_{x,y}|x-y|F(x)F(y)=-(N-1)(p+q)-12\mu_1^2/N.              \tag{2}
\]
For \(p,q>3\), \(N\mid\mu_1\). Indeed, for an arm of period \(r\), its contribution is \((N/r)\sum_{a=0}^{r-1}a\chi_r(a)\) by the zero character sum. Euler's criterion and the sum of powers modulo \(r\) show the last sum vanishes modulo \(r\), since \(0<(r+1)/2<r-1\). Thus the left side of (2), reduced modulo \(N\), is exactly \(p+q\), which is less than \(N\). Canonical ordering in the absolute difference matters.

Computing the energy to error strictly below \(1/[6N(N-1)]\) would give \(p+q\) by rounding (1). The lag test needs far less precision, but still uses absolute correlation errors of order \(N^{-3/2}\) at this full-period ramp on a balanced input. Sampling shifts and signed spatial records is polynomial in \(\log N\). Obtaining the informative lag response at quarter cost, evaluating the ordered sum modulo \(N\), or evaluating the prefix sums at the precision needed for (1) remains open. The shorter public filter has a larger energy of order \(N^{-1/2}\) on this family. [Short filter and its actual estimation cost](anonymous-character-convolution-and-its-energy.md)
