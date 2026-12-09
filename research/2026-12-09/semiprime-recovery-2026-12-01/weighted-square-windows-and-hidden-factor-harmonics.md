# A computable window reading with accurate factor harmonics

Let \(N=pq\), for distinct odd primes \(p<q<2p\). There is a rational-valued window reading computable exactly in polynomial bit time whose complex Fourier coefficients at **every nonzero frequency divisible by \(p\) or \(q\)** agree with those of the full modular-square window law to prescribed relative error \(N^{-A}\), for any fixed \(A>0\). Parameters and evaluations use only \(N\), the width and the start. This gives an affirmative answer to the question of preserving both hidden periods. A separate estimate below shows why the same reading gives a poor approximation to the full count at individual starts.

## The reading and its price

Write \(I_x=[x,x+B)\bmod N\), with \(B\asymp\sqrt N\). Choose a power of two \(d\) with \(D=d^2\le N/B\), for example the largest such power of four \(D\). Put \(S=4\lceil\sqrt N\rceil\). Draw \(r\ge2\) independent uniform integers in \([0,S)\), let \(W\) be their sum, and set \(V=W\) or \(V=1+2W\). For a signed odd unit \(a\), define
\[
  F(x)=N\,\Pr\{a(V/d)^2\bmod N\in I_x\},\qquad
  K(x)=\#\{z\bmod N:a z^2\bmod N\in I_x\}.
\]
The two functions have the same mean \(B\). The calculation below uses \(r=O(\log N)\), so the largest possible \(V\) is less than \(N\) for all sufficiently large inputs.

To evaluate \(F\), use the integer identity \(aV^2=Dt-jN\), \(x\le t<x+B\). The ranges and quadratic congruences from the [exact root counter](labeled-roots-in-balanced-square-windows.md) give \(O(1+|a|r^2)\) possible \(j\), each with at most four progressions. For \(1+2W\), intersect each progression with odd integers and apply \(W=(V-1)/2\).

For an integer \(w\) in the support, the number of ways of forming the sum \(W=w\) is
\[
 c_r(w)=\sum_{j=0}^{\lfloor w/S\rfloor}(-1)^j {r\choose j}
                                          {w-jS+r-1\choose r-1}.
\]
There are at most \(r\) intervals on which this is a polynomial of degree \(r-1\). On a progression with \(m\) consecutive indices inside one interval, evaluate its first \(r\) values, or all \(m\) if \(m<r\). If the polynomial in the progression index is \(P\), its sum is \(\sum_{i=0}^{r-1}\Delta^iP(0){m\choose i+1}\). This follows by summing the Newton forward expansion. Divide the total by \(S^r\) and multiply by \(N\) to obtain \(F(x)\). The integer lengths are polynomial in \(r,\log N,\log(2+|a|)\), including for singular congruences with very long progressions. The number of progressions charges \(|a|\); choosing \(a=1\) or \(-1\) gives polynomial bit time. [Exact implementation](square_window_periodization.py) · [Regression tests](test_square_window_periodization.py)

## Simultaneous relative accuracy

Use \(e_C(t)=\exp(2\pi i t/C)\) and \(\widehat F(h)=N^{-1}\sum_x F(x)e_N(-hx)\). A proper frequency has \(h/N=j/C\) in lowest terms, where \(C=p\) or \(q\). Its window factor in both \(F\) and \(K\) is \(\sum_{b=0}^{B-1}e_C(jb)\). Before applying that factor, the full coefficient is \(G_C(-ja)/C\), where \(G_C(k)=\sum_{v\bmod C}e_C(kv^2)\) has magnitude \(\sqrt C\). The computed coefficient uses \(\mathbb E e_C(-ja(V/d)^2)\).

Regard the latter phase as a function of \(W\bmod C\). Every one of its normalized Fourier coefficients has magnitude \(C^{-1/2}\), by completing the square in its linearly twisted Gauss sum. Its constant coefficient is exactly \(G_C(-ja)/C\), since \(W\mapsto V/d\) is a permutation modulo the odd prime \(C\). For \(1\le |k|\le(C-1)/2\),
\[
  \big|\mathbb E e_C(kW)\big|
       =\left|S^{-1}\sum_{b=0}^{S-1}e_C(kb)\right|^r
       \le \left(\frac{C}{2S|k|}\right)^r .
\]
Summing all the nonconstant terms bounds the error before windowing by
\[
      \frac{2\zeta(r)}{\sqrt C}\left(\frac C{2S}\right)^r .
\]
In particular
\[
 |\widehat F(h)-\widehat K(h)|
 \le |\widehat K(h)|\,2\zeta(r)\left(\frac{C}{2S}\right)^r .
\]
When the common window factor vanishes both coefficients vanish. Here \(C/(2S)\le\sqrt2/8\); \(r=\lceil(A+2)\log_2 N\rceil\) suffices for error \(N^{-A}\). The bound is uniform in \(j\) and controls phase as well as magnitude. It also applies separately to each arm of a positive two-arm reading. Cancellation in a linear combination requires an absolute error estimate, obtained by summing the individual errors. [Complete quadratic Gauss sums](https://people.maths.bris.ac.uk/~majm/bib/gauss.pdf)

## Why the reading still misses the count

For either numerator choice, and \(a=1\) or \(a=-1\), the mean absolute count error obeys, for each fixed \(0<\epsilon<1/2\),
\[
           \frac1N\sum_x |F(x)-K(x)|\gg_\epsilon N^{1/2-\epsilon}.
\]
The same statement holds for the equal positive mixture of these two arms and the corresponding full mixture. The proof includes inputs \(N=3\bmod4\), where negation is a Jacobi-negative dilation. It applies uniformly to \(r=O(\log N)\). It uses the locations of jumps of length-\(B\) windows.

Let \(\mu(t)\) be the computed square law, or the mixture, before windowing. Its support \(\mathcal S\) has \(O(r\sqrt N)\) points. Every atom has mass at most \(4/S\): condition on all but one summand to bound the mass of an individual \(W\) by \(1/S\); CRT gives at most four square roots over \(N\), and each numerator map is injective on the support. Averaging the two signs preserves this bound.

For any nonzero offset \(k\bmod N\) with a representative \(|k|\le B+2T\), \(T=\lfloor N^{1/2-\epsilon}\rfloor\), the number of ordered support pairs with difference \(k\) is \(N^{o(1)}\), uniformly in \(k\). Indeed, after clearing \(d^2\) and choosing the signs of the two positions, their numerators satisfy a difference-of-squares or sum-of-squares equation with right-hand side \(\pm Dk+lN\). The right-hand side is nonzero since \(D\) is a unit modulo \(N\). There are \(O(1+r^2)\) possible \(l\), as the numerators are \(O(r\sqrt N)\) and \(D(B+2T)=O(N)\). For each nonzero integer \(m\) in this range the difference equation has \(O(\tau(|m|))\) solutions by factorization. The sum equation has at most \(4\tau(m)\) solutions for \(m>0\) by the sum-of-two-squares formula, and none for \(m<0\). The elementary divisor bound \(\tau(|m|)=N^{o(1)}\) finishes the count.

A window has possible jumps at \(\mathcal S\) and \(\mathcal S-B\). Discard sites \(t\in\mathcal S\) within circular distance \(2T\) of another site of \(\mathcal S\), or any site of \(\mathcal S-B\). The offset estimate costs \(O(TN^{o(1)})\) discarded sites, including exact cancellation at offset \(B\); the same site's translate is \(B>2T\) away. Their total mass is \(o(1)\). If \(J_0\) is any explicit upper bound \(O(r\sqrt N)\) on the support size, discarding atoms of mass below \(1/(4J_0)\) costs at most \(1/4\) more. The remaining mutually isolated jumps carry at least half the mass for large \(N\).

At a retained \(t\), \(F(t+1)-F(t)=-N\mu(t)\). The full count changes by at most four at any single step. On at least one side the error therefore has magnitude at least \((N\mu(t)-4)/2\). On that side \(F\) stays constant for \(T\) positions, while \(K\) changes by at most \(4T\). Since \(N\mu(t)\gg\sqrt N/r\gg T\), the error throughout that block is at least \(N\mu(t)/4\) for large \(N\). Summing the disjoint blocks and dividing by \(N\) proves the estimate.

The [factor-bit reduction](all-input-count-comparison-on-small-grids.md) tolerates a gray band of order \(\sqrt B\asymp N^{1/4}\). Taking \(\epsilon=1/8\) already gives a mean absolute error \(\gg N^{3/8}\) for directly substituting \(F\) into that reduction. The proof gives no sign-error rate after clipping. An effective joint use of the labels, or a way to remove the contribution of frequencies coprime to \(N\), remains open.

## A threshold check on one balanced example

For \(N=1009\cdot1223\), \(B=550,d=32,S=4444,r=4,V=1+2W\), the largest relative complex errors in the positive arm's two nonconstant factor spectra were \(1.64\cdot10^{-5}\) and \(1.07\cdot10^{-5}\) rounded upward. For the equal mixture of the positive and negative arms, the mean absolute **count** error over all starts was \(147.06\). On the \(1{,}216{,}885\) starts where the full mixture differed from its mean \(550\) by at least five, the computed reading was on the correct side of that mean \(649{,}891\) times (\(53.41\%\)). The signs were compared using integer arithmetic. The benchmark uses the known factors to check the spectra. One input and one threshold give no asymptotic decoding bias. [Reproduce the check](verify_weighted_window_reading.py)

For this input the full mixture has period \(1009\). Its centered threshold sign has Fourier magnitude \(0.63181\) at \(h=1223\). The computed threshold sign, with ties scored zero in both cases, has magnitude \(0.04707\) there, the fourth-largest among positive frequencies. This diagnostic uses all starts, including near ties. It measures the factor mode itself, whereas the agreement rate averages over many modes.

A sufficient remaining condition is a public choice of bounded reading \(g(x)\), evaluable at prescribed starts at quarter cost, for which some \(h\) with \(1<\gcd(h,N)<N\) has \(|\widehat g(h)|\ge1/L_N[1/4,O(1)]\). A randomized significant-Fourier algorithm on the cyclic group lists every mode above the corresponding squared threshold in time polynomial in \(\log N\) and the inverse threshold. Checking the gcds of the listed integer indices then costs the same exponent. The method already applies when a factor mode ranks below several other frequencies. The missing estimate is a lower bound on a **bounded** reading over the remaining inputs, with all costs of choosing the reading included. [Akavia, Theorem 3.16](https://people.csail.mit.edu/akavia/AkaviaPhDThesis.pdf#page=61)

The [subsequent threshold bound](smoothing-order-range-for-dyadic-thresholds.md) excludes such a lower bound for a single scalar threshold of this odd-numerator reading at fixed order, including the four-draw example, and over a specified slowly growing range. Linear combinations across starts give a different observable. A [specified dyadic frequency projection](dyadic-projections-of-weighted-square-windows.md) can be evaluated cheaply, while the [shallow-class energy estimate](energy-in-every-shallow-dyadic-frequency-class.md) explains why an absolute energy cutoff cannot efficiently select its residue.
