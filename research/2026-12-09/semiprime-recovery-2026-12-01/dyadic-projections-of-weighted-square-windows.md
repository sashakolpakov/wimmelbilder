# Computing a specified dyadic projection of the weighted square window

For bounded multipliers and \(r=O(\log N)\), every dyadic level of the odd-numerator chart admits an evaluation at a prescribed start and frequency residue in polynomial bit time to a requested absolute precision. At the deepest level, any specified odd residue has a small share of the total centered Fourier power. The two claims concern the same finite signal and the same padding of its integer starts. [Weighted square window, factor harmonics and mean-error bound](weighted-square-windows-and-hidden-factor-harmonics.md)

## Finite signal and exact projection

Let \(N=pq\) with distinct odd primes \(p<q<2p\), let the integer \(B\asymp\sqrt N\), and take \(D=d^2\) to be the largest power of four at most \(N/B\). Thus \(N/(4B)<D\le N/B\). Fix a signed odd unit \(a\bmod N\) represented by an integer. Set \(S=4\lceil\sqrt N\rceil\) and let \(W\) be the sum of \(r\ge2\) independent uniform integers in \([0,S)\). The numerator \(V=1+2W\) satisfies \(1\le V\le H=1+2r(S-1)\), with \(H<N\) assumed. At an integer start \(x\), the reading is
\[
 F(x)=N\Pr\{aD^{-1}V^2\bmod N\in[x,x+B)\bmod N\}.
\]
Write \(e_K(y)=\exp(2\pi i y/K)\). On the finite cyclic group of size \(M=ND\) define \(G(t)=F(\lceil t/D\rceil\bmod N)\). At the rational start \(X=t/D\), this agrees exactly with the half-open window \([X,X+B)\), even when an integer hits an endpoint. For \(L\mid D\), put \(E=D/L\). At any \(m\bmod L\) compute
\[
 \Phi_{L,m}(t)=\frac1L\sum_{j=0}^{L-1}e_L(mj)\,G(t+jM/L).
 \tag{1}
\]
With normalized Fourier coefficients \(\widehat G(h)=M^{-1}\sum_tG(t)e_M(-ht)\), (1) keeps exactly the frequencies \(h\equiv-m\bmod L\).

For each numerator \(v\) take \(\ell_v\equiv-aN^{-1}v^2\bmod D\). Every integer lift of its square site has the form \(Y=(a v^2+\ell_v N)/D+sN\), \(s\in\mathbb Z\). The condition \(X+jN/L\le Y<X+B+jN/L\) is equivalent to
\[
 t\le a v^2+kN<t+DB,\qquad k=\ell_v-jE+sD.
 \tag{2}
\]
The admissible \(k\)'s lie within \(O(1+|a|r^2)\) of \(t/N=DX/N\). For each such \(k\), impose \(a v^2+kN\equiv0\bmod E\) and (2). The congruence gives exactly one shift \(j\equiv(\ell_v-k)/E\bmod L\) per admissible pair \((v,k)\), and this \(j\in[0,L)\) fixes one \(s\). Thus (2) also treats windows crossing the cyclic boundary. For negative \(a\), the upper bound on \(v^2\) is inclusive and its lower bound strict.

Let \(c_r(w)\) count the tuples whose sum is \(w\). The exact score is
\[
 \Phi_{L,m}(t)=\frac{N}{LS^r}
 \sum_k e_D(-mk)
 \sum_{\substack{1\le v\le H,\ v\ \mathrm{odd}\\
                  t\le av^2+kN<t+DB\\
                  av^2+kN\equiv0\ (\mathrm{mod}\ E)}}
 c_r((v-1)/2)\,e_D(-maN^{-1}v^2).
 \tag{3}
\]
Here \(N^{-1}\) in the phase is an inverse modulo \(D\). The outer phase follows from \(e_L(mj)=e_D(m(\ell_v-k))\). Formula (3) applies without knowledge of either factor.

## Bit cost at a requested residue

For \(E\ge2\), keep each distinct odd root class \(v_0\bmod E\) and use \(v=v_0+Ez\). There are at most four classes. Starting at modulus two and testing the two lifts of each retained class at the next bit finds them in \(O(\log E)\) modular tests, including \(E=2\), which has only the odd class when compatible. For \(E=1\) use \(v=1+2z\) to impose oddness. The inequalities in (2) cut each progression to one integer interval, computed by integer square roots or comparisons.

On a bucket \(iS\le w<(i+1)S\),
\[
 c_r(w)=\sum_{j=0}^i(-1)^j{r\choose j}{w-jS+r-1\choose r-1}
\]
has degree at most \(r-1\). There are at most \(r\) buckets. Substitute the progression into the weight and phase, shift the index to zero and expand the polynomial in the new index. Each piece uses at most \(r\) quadratic exponential sums with monomial weights. For \(E\ge2\) their quadratic coefficient modulo \(L\) is \(-maN^{-1}E\), which vanishes when \(L\mid mE\), in particular for \(L\le\sqrt D\). The sum then reduces to a polynomially weighted geometric series, with ordinary polynomial sums when the linear phase is also constant. At \(E=2\) the coefficient uses the step two. At \(E=1\) the step is again two and the criterion is \(L\mid4m\). Empty and singleton pieces use direct arithmetic.

For other pieces, Hiary's Theorem 1.1 evaluates the normalized moments \(K^{-j}\sum_{z=0}^{K}z^j e(\alpha z+\beta z^2)\) to \(b'\) bits of absolute accuracy in time polynomial in \(j,\log(2K),b'\). Its polynomial precision prefactor can be absorbed by tightening the error parameter. After multiplication by \(K^j\), expansion of the binomials and normalization in (3), \(b'=b+O(r\log(2N)+\log(2+|a|))\) with a sufficiently large absolute constant suffices for total absolute error \(2^{-b}\). Indeed the explicitly expanded coefficients and \(K^j\) are bounded by \(\exp(O(r\log(2N)))\), denominators divide a factorial times a power of two, and there are \(O((1+|a|r^2)r^2)\) moments. The same precision accounts for the outer roots of unity. This prices one numerical score uniformly through \(L=D\), where \(E=1\) and a progression may contain \(O(rD)\) numerators. For bounded \(|a|\) and fixed \(r\) the cost is polynomial in \(\log N,b\). It remains polynomial in those quantities for \(r=O(\log N)\). An arbitrary integer multiplier pays the sheet count proportional to \(|a|\). The exact algebraic specification is (3). [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2) · [Earlier use on weighted progressions](fourier-readings-on-small-squarefree-lifts.md)

## Uniform amplitude bound for an odd residue

Suppose \(L\ge2\) and \(m\) is odd. For \(E\ge2\), each progression above gives the phase \(e_L(Az^2+b_0z)\) up to a unit-modulus constant, with \(A=-maN^{-1}E\bmod L\). At \(E=1\) one has \(A=-4maN^{-1}\bmod L\). Consequently \(\gcd(2A,L)\le8E\) in every case.

A complete quadratic sum modulo \(L\), with any added linear term, has magnitude at most \(\sqrt{L\gcd(2A,L)}\). Squaring the magnitude and summing over one argument leaves only differences \(u\) with \(2Au\equiv0\bmod L\). The normalized Fourier coefficients of any interval of length at most \(L\) have absolute sum \(O(\log(2L))\), by the geometric-series bound. Completing an interval therefore bounds its quadratic sum by \(O(\sqrt{LE}\log(2L))\). A longer interval is split into full periods and one remainder. Each progression has length \(O(1+H/E)=O((1+r)L)\), so every partial sum on it is bounded by
\[
 O\big((1+r+\log(2L))\sqrt D\big).
\]

Each tuple weight is at most \(S^{r-1}\), by fixing \(r-1\) coordinates. Its total variation on the integers is at most \(2S^{r-1}\), since \(c_r(w)-c_r(w-1)=c_{r-1}(w)-c_{r-1}(w-S)\). Restriction to an increasing progression preserves this upper bound. Partial summation now removes the weights at a cost of at most \(3S^{r-1}\) across the full progression. Combining the at most four progressions per \(k\) gives
\[
 \|\Phi_{L,m}\|_\infty
 \ll (1+|a|r^2)(1+r+\log(2L))\frac{N}{S}\frac{\sqrt D}{L}
 \ll (1+|a|r^2)(1+r)\frac DL\sqrt B\,\log(2N).
 \tag{4}
\]
The constants allow the fixed comparison constants for \(B\asymp\sqrt N\). This holds simultaneously for every odd \(m\), including when \(E\) is small. It applies to finite convex mixtures of the stated arms by averaging their bounds. Both signs of \(m\) use the same estimate.

## What the power share measures

Write \(G_c=G-B\), and use mean-square norms normalized by group order. Padding repeats each integer start \(D\) times, so \(\|G_c\|_2=\|F-B\|_2\). More explicitly, writing \(t=Dx-u\) for \(0\le u<D\) gives
\[
 \widehat G(h)=\widehat F(h\bmod N)\frac1D\sum_{u=0}^{D-1}e_M(hu).
\]
The squared padding multipliers for \(h,h+N,\ldots,h+(D-1)N\) sum to one by orthogonality modulo \(D\). Thus (1) is a projection on the padded group, where one original frequency generally has aliases in several dyadic bins.

For \(a=1,-1\), individually or in their equal positive mixture, the existing isolated-jump estimate gives \(\mathbb E|F-K|\gg_\epsilon N^{1/2-\epsilon}\) at any fixed \(0<\epsilon<1/4\) for \(r=O(\log N)\). Here \(K\) is the corresponding full-ring square-window count. One has \(\|K-B\|_2\le3\sqrt B\). Indeed the full-site count expands into the constant and three possibly signed characters of periods \(p,q,N\). The characters are primitive for their respective moduli. Their normalized Fourier coefficients have magnitude at most the inverse square root of the period and vanish at zero. For a period \(C\), subtract whole periods of the window and apply Parseval to the interval of length \(B\bmod C\) to bound the centered squared norm by \(B\). The triangle inequality handles their sum and the positive mixture. Consequently \(\|G_c\|_2\gg_\epsilon N^{1/2-\epsilon}\). The same jump proof works for arbitrary convex weights on these two signs because the union of supports and the upper bound on each atom used in the proof are uniform in the weights. A lower bound for other mixtures requires a separate argument. [Isolated-jump and support estimates](weighted-square-windows-and-hidden-factor-harmonics.md)

For odd \(m\), projection discards the constant automatically. Under exact sampling in proportion to the centered squared Fourier magnitudes on \(\mathbb Z/M\), the probability of that entire residue class is \(\|\Phi_{L,m}\|_2^2/\|G_c\|_2^2\). Combining (4) with the denominator estimate, the mass of any specified odd bin is
\[
 \ll_\epsilon (1+r)^6\log^2(2N)\,(D/L)^2 B\,N^{-1+2\epsilon}
\]
for the two signs and their positive mixtures. At \(L=D\), \(r=O(\log N)\), this is \(N^{-1/2+o(1)}\) as an upper bound. The union of the four named residues \(\pm p,\pm q\bmod D\) obeys the same asymptotic upper. This includes background and alias power in those bins. Sampling by exact child-to-parent energy ratios down the tree has precisely these final bin probabilities. Formula (3) evaluates one complex score at one supplied \(t,m,L\). Locating a useful residue by adaptive comparisons or by combining many bins remains open.

