# Affine cosets of product-phase readings

Let \(N=pq\) with primes \(3<p<q<2p\), \(X=\lceil\sqrt N\rceil\), and \(n=\lceil\log_2 N\rceil\). Let \(V\) be the least power of two at least \(5X\), \(U\) the least power of four greater than \(64X^2\), and \(R=U/V\). Both \(V\) and \(R\) are comparable to \(X\). Write \(e(z)=\exp(2\pi i z)\).

Fix integer bounds \(L,T\ge1\) and requested absolute error \(2^{-b}\), \(b\ge1\). Set
\[
 J=b+40\lceil\log_2(2UL(T+1))\rceil+40,\qquad m=\lfloor X/(4J)\rfloor .
\]
Let \(w\) be the integer indicator of \([-2X,2X]\) convolved with \(J\) copies of the uniform law on \([-m,m]\). It is at most one, is one for \(|x|\le7X/4\), has support in \([-9X/4,9X/4]\), and has mass \(4X+1\). Use this same window in all readings
\[
 H(a,h)=\sum_{x,y}w(x)w(y)e((ax+h(xy-N))/U).
\]
For an integer label \(a\bmod U\) and coset start \(t\bmod R\), put \(S_t(a)=V^{-1}\sum_{j=0}^{V-1}H(a,t+jR)\). Suppose the circular distance modulo \(R\) from \(t\) to \(Rc/d\) is at most \(T\), for some reduced fraction \(c/d\bmod1\), \(1\le d\le L\). Then \(S_t(a)\) is computable to error \(2^{-b}\) in \(\operatorname{poly}(n,b,L,T)\) bit operations. The cost covers the entire coset of \(V\) product frequencies. Individual polynomially marked bilinear rectangle sums and the dyadic complete-sum evaluator are used as established ingredients. [Marked bilinear rectangle calculation](inverse-paired-square-window-labels.md) · [Smooth completion and dyadic stationary phase](matching-two-computable-modular-hyperbola-readings.md)

## Pricing the rational neighborhood

Orthogonality restricts the spatial sum to \(xy\equiv N\bmod V\). At such a point write \(z=(xy-N)/V\) and choose \(\theta=t/R-c/d\bmod1\) with \(|\theta|\le T/R\). The remaining phase besides \(e(ax/U)\) is \(e(cz/d)e(\gamma(xy-N))\), where \(\gamma=\theta/V\) and \(|\gamma|\le T/U\).

Write \(d=d_2d_o\) with \(d_2\) dyadic and \(d_o\) odd. Split into the \(d_2\) classes \(z\equiv j\bmod d_2\), which prescribe \(xy\equiv N+Vj\bmod M\) for \(M=Vd_2\). The right side is odd. The \(d_2\)-part of \(e(cz/d)\) is constant on each class. Its odd part is \(e(c'(xy-N)/d_o)\), with \(c'=c(Vd_2)^{-1}\bmod d_o\). The two-dimensional Fourier expansion of \(e(c'xy/d_o)\) adds \(d_o^2\) linear twists, with coefficients of modulus \(1/d_o\): summing first over \(y\bmod d_o\) fixes one \(x\bmod d_o\). A modulus of one contributes a single constant term. All constant phases are retained.

After these operations it suffices to sum \(w(x)w(y)e(\alpha x+\beta y+\gamma xy)\) on one dyadic congruence. The normalized Fourier coefficient at \((k,l)\bmod M\) of the periodized weight is
\[
 M^{-2}\sum_{x,y}w(x)w(y)
        e\big((\alpha-k/M)x+(\beta-l/M)y+\gamma xy\big).
\]
Each coefficient is computable in polynomial bit time in the stated parameters. Explicitly, with the binomial interpreted as zero below its first admissible index, the cumulative count for \(J\) integer steps uniform on \([0,2m]\) is
\[
 \sum_{j=0}^J(-1)^j {J\choose j}{s-j(2m+1)+J\choose J}
\]
at endpoint \(s\). Taking the difference at the two appropriate translated endpoints and dividing by \((2m+1)^J\) makes \(w\) a piecewise polynomial with \(O(J)\) intervals and degree at most \(J\). The coefficient bit sizes and logarithms of the polynomial norms on these intervals are polynomial in \(J\) and \(n\). The cited marked rectangle algorithm applies on each interval pair, including nonunit bilinear coefficients after conversion to one common integer denominator.

Only \(O((1+d_2(J+T))^2)\) mode pairs are needed. For \(X\ge8J\), fix \(y\) and take the geometric Fourier formula for \(w(x)\) at \(\alpha+\gamma y-k/M\). Outside circular distance \(8MJ/X+(9/4)M|\gamma|X\) of \(\alpha M\), the normalized Dirichlet kernel for \([-m,m]\), raised to power \(J\), has modulus at most \(2^{-J}\). The same argument with \(x\) fixed applies to \(l\) about \(\beta M\). Thus each discarded coefficient has modulus at most \(M^{-2}(4X+1)^2 2^{-J}\), including when only one coordinate is outside its cutoff. Each retained coefficient multiplies a dyadic Kloosterman sum at \(M\), with right side \(N+Vj\). Its modulus is at most \(M\). The total truncation error after the splits is at most \(d_2d_o M(4X+1)^2 2^{-J}\). Polynomial bit precision covers rounding, because there are polynomially many retained terms in \(L,T,n,b\), the complete sums have modulus at most \(M\), and all phase denominators have \(O(\log U+\log L)\) bits. If \(X<8J\), direct window tabulation and summation over the unique possible \(y\) per odd \(x\) cost polynomial time in the same parameters.

One can enumerate the eligible starts by enumerating the reduced fractions. If \(L,T\le\exp(CQ_N)\) for fixed \(C\), with \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), distinct fraction centers have circular separation at least \(R/L^2>2T+1\) for large \(N\). There are \(\asymp L^2\) such fractions: among the pairs in \([1,L]^2\) a proportion at least \(1-\sum_{j\ge2}j^{-2}>0\) are coprime. Consequently \(\asymp TL^2\) starts and \(\asymp VTL^2\) distinct full-grid frequencies are covered. All these coset readings together still cost \(\exp(O(Q_N))\) for polynomial-bit precision. Their fraction of the full grid is \(\asymp TL^2/R\).

## The central interval of starts

For \(2\le T\le\exp(CQ_N)\), combine \(S_t(a)\), \(|t|<T\), with weights \((T-|t|)/T^2\). The multiplier on each spatial point of the binary congruence is
\[
 F_T((xy-N)/U),\qquad
 F_T(s)=T^{-2}\left|\sum_{j=0}^{T-1}e(js)\right|^2 .
\]
The four signed factor pairs have weight one. For each odd \(x\) there is at most one \(y\) in the window since its span is less than \(V\). Parseval over uniform \(a\bmod U\) therefore makes the squared error from the factor cosine sum exactly the sum of \(w(x)^2w(y)^2 F_T((xy-N)/U)^2\) over the other pairs. This error is \(\asymp X/T\) in mean square, before numerical rounding.

Here are the strip counts used in that assertion. On any rectangle of intervals of length at most \(V\), the binary congruence count equals \(\varphi(V)|I||J'|/V^2+O(\sqrt V\log^2(2V))\), uniformly in the intervals. This is interval completion with the dyadic complete-sum bound. [Interval count and the two zero-frequency axes](matching-two-computable-modular-hyperbola-readings.md)

For \(1/T\le\delta\le1/4\), points with \(|xy-N|\le\delta X^2\) have \(|x|\asymp X\). Partition this range into \(O(1/\delta)\) intervals of width \(O(\delta X)\). On each interval \(N/x\) varies by \(O(\delta X)\), so the admissible \(y\)'s lie in an interval of this width. The count is \(O(\delta X+\delta^{-1}\sqrt X\log^2(2X))=O(\delta X)\). For larger \(\delta\) the full graph has \(O(X)\) points. Since \(U\asymp X^2\) and \(|xy-N|/U<1/8\), the bound \(F_T(s)^2\ll\min(1,(T|s|)^{-4})\) and dyadic shells give the upper bound \(O(X/T)\).

For the lower bound take \(T\) disjoint \(x\)-intervals inside \([X,1.1X]\) of width comparable to \(X/(100T)\). Pair each with a \(y\)-interval of that width centered at \(N\) divided by its midpoint. All weights are one and \(|xy-N|<X^2/(10T)\). Each box contains \(\gg X/T^2\) modular pairs since this main term dominates its \(O(\sqrt X\log^2(2X))\) error. Removing at most four genuine pairs leaves \(\gg X/T\) points with \(F_T\) bounded below by a positive constant. The resulting root mean square error is \(\asymp\sqrt{X/T}\). At quarter-sized \(T\), this particular whole-set average still falls short of constant absolute accuracy.
