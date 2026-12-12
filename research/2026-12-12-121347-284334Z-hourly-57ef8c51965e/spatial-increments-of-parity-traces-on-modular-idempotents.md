# Spatial increments of parity traces on modular idempotents

Alexander Kolpakov — Thanksgiving 2026

For odd \(n>1\), write \([u]_n\) for the representative in \([0,n)\), \(e_n(u)=\exp(2\pi i u/n)\), \(Q(x)=x(x-1)\), and \(g_b(x)=(-1)^{[x+b]_n}\). The real trace of interest is
\[
 T(b)=\sum_{Q(x)=0\bmod n}g_b(x)
     =\frac1n\sum_{t\bmod n}Z_t(b),\qquad
 Z_t(b)=\sum_{x\bmod n}g_b(x)e_n(tQ(x)).
\]
A specified \(Z_t(b)\) is an incomplete quadratic sum or the difference of two such sums split at the wrap. Hiary's Theorem 1.1 computes it to absolute error \(\epsilon\) in \(\operatorname{poly}(\log n+\log(1/\epsilon))\) bit operations, allowing guard bits for its polynomial error prefactor. For a distinct-prime semiprime the archived real-variance calculation gives \(\operatorname{Var}_t(\Re Z_t(0))\gg n\). Here one physical shift cancels exactly for every multiplier. Nearby exact trace differences and their full-period mean squares admit a different algorithm using three monic quadratic root lists. A fixed short progression of multipliers can fail by a constant even with signed weights and an arbitrary stride. [Hiary, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2) · [Earlier parity and real-variance analysis](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/semiprime-recovery-2026-12-01/real-part-variance-of-the-idempotent-parity-contraction.md)

## An exact central shift

Let \(K(v)=\sum_t w_t e_n(tv)\) for written weights, and \(T_w(b)=\sum_xg_b(x)K(Q(x))\). At \(b_*=(n-1)/2\), the involution \(x\mapsto1-x\) preserves \(Q\) and sends \(x+b_*\) to its negative. Two opposite nonzero residues modulo odd \(n\) have opposite canonical parities. The only fixed point is \(x=2^{-1}\), with \(x+b_*=0\). Therefore
\[
 Z_t(b_*)=e_n(-t/4),\qquad T_w(b_*)=K(-4^{-1}),\qquad T(b_*)=0 .
\]
The fractions inside \(e_n\) denote modular inverses. At every shift the single wrapping residue also gives
\[
 T_w(b+1)+T_w(b)=2K(Q(-b-1)).                                      \tag{1}
\]
For equal weights on \(t=a+dj,\ 0\le j<H\), the normalized geometric-series formula gives each \(K(v)\) in polynomial bit cost in the written integer lengths and \(\log(1/\epsilon)\) to absolute error \(\epsilon\). When \(dv=0\bmod n\) the inner average equals one. Otherwise its denominator \(1-e_n(dv)\) has magnitude at least \(4/n\); \(O(\log(nH/\epsilon))\) working bits suffice. Thus at \(b_*+s\), even an interval of binary length \(H\) costs \(O(1+|s|)\) kernel evaluations, with per-evaluation error \(O(\epsilon/(1+|s|))\). At the complete period, (1) instead gives an alternating sum of idempotent indicators for any supplied starting shift.

In particular, let \(\Delta_h(b)=(-1)^hT(b+h)-T(b)\), \(1\le h\le n\). With \(R=\{x\bmod n: Q(x)=0\}\),
\[
 \Delta_h(b)=2\sum_{j=0}^{h-1}(-1)^{j+1}{\bf1}_{R}([-b-j-1]_n).
                                                                    \tag{2}
\]
List all roots in that physical interval, splitting once at a wrap. The monic degree-two small-root algorithm lists every root in a block of radius \(\lfloor\sqrt n/16\rfloor\) in \(\operatorname{poly}(\log n)\) bit work, without the factorization. For example its lattice uses the scaled coefficients of \(n^{m-i}Z^j f(Z)^i\), \(j=0,1,\ 0\le i<m\), and \(f(Z)^m\), where \(f\) is the translated monic quadratic, \(m=\lceil\log_2(2n)\rceil\). Its rank is \(2m+1\); the triangular index before scaling is \(n^{m(m+1)}\). The LLL first-vector and evaluation bounds force an ordinary integer zero at every root in that block. Enumerate the finitely many small moduli directly. The resulting cost for (2) is \(O(1+h/\sqrt n)\operatorname{poly}(\log n)\) for every odd modulus. Continuing from \(b_*\) to a general shift by this method can use \(\Theta(\sqrt n)\) blocks. [Explicit endpoint and determinant proof](https://github.com/sashakolpakov/wimmelbilder/blob/18edd130159f38db9209ae49aec9c2c5f68d192f/research/2026-12-09/semiprime-recovery-2026-12-01/partial-quadratic-folds-and-small-root-recovery.md) · [Lenstra, Lenstra and Lovász, Proposition 1.6](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf#page=3)

## An exactly computed complete second moment

Suppose \(n=pq\) for distinct odd primes of any relative sizes. From \(n,h\) alone one can compute the integer \(n\mathbb E_b\Delta_h(b)^2\) for uniform \(b\bmod n\) in \(O(1+h/\sqrt n)\operatorname{poly}(\log n)\) bit work. In particular, binary \(h\le\sqrt n\exp(O(Q_n))\) has quarter-scale cost, where \(Q_n=(\ln n)^{1/4}(\ln(2+\ln n))^{3/4}\).

Indeed put \(c(r)=\#\{x\in R:x+r\in R\}\). Expanding (2), each diagonal contributes \(c(0)=4\) and each pair at distance \(r\) has alternating weight \((-1)^r\). This gives
\[
 \frac n4\mathbb E_b\Delta_h(b)^2
 = 4h+2\sum_{1\le r<h}(h-r)(-1)^r c(r).                            \tag{3}
\]
At each prime the difference of two idempotents lies in \(\{-1,0,1\}\). A difference of zero has two witnesses and either signed unit difference has one. Thus a supporting \(r\) solves at least one of the three monic quadratic congruences \((r-i)(r-j)=0\bmod n\) for \(i<j\) in that set: its two local differences use at most two labels. Conversely, any root of any of the three congruences has allowed differences at both primes. The three gcds \(\gcd(r-1,n),\gcd(r,n),\gcd(r+1,n)\) are pairwise coprime. Unless their product equals \(n\), \(c(r)=0\). Otherwise \(c(r)\) equals four when \(\gcd(r,n)=n\), one when it is one, and two when it is proper. Apply the preceding block algorithm to the three quadratics on \([1,h)\), deduplicate the resulting offsets and evaluate (3). If \(1\le h\le\min(p,q)-1\), the only possible positive supporting offset below \(h\) is one, of multiplicity one. In this range \(\mathbb E_b\Delta_h(b)^2=8(h+1)/n\), including \(h=1\). Exceptional supported offsets other than \(0,\pm1\bmod n\) themselves give a proper gcd. The three-quadratic reduction uses the two-prime promise; (2) and the midpoint identity have no such restriction.

## Fixed progressions and the complete trace

Let \(n=pq\) as above, \(p_0=\min(p,q)\), and choose one progression \(t=a+dj,\ 0\le j<H\), with arbitrary \(a,d\). Take fixed real or complex weights \(\sum_j w_j=1\), \(V=\sum_j|w_j|\). If
\[
 \frac{1}{4096HV^2}>\frac{1}{\sqrt{p_0}}+\frac4n,                  \tag{4}
\]
there exists a physical shift with \(\lvert\Re T_w(b)-T(b)\rvert>0.8\). The weights and progression are the same at all shifts. This leaves a shift-dependent method and an algorithm confined to one preassigned shift open.

To prove this, use the periodic triangular function \(B_\delta(y)=(1-\|y\|/\delta)_+\), where \(\|y\|\) is the distance to the nearest integer and \(0<\delta<1/2\). Its absolutely summable Fourier coefficients are \(\delta\,\mathrm{sinc}^2(\pi k\delta)\) with \(\mathrm{sinc}(u)=\sin(u)/u\) and value one at zero for the sinc function. They are nonnegative and sum to one. For \(\alpha=1/(64V)\), \(\beta=1/(64VH)\), use the product \(B_\alpha(av/n)B_\beta(dv/n)\). Its mean over uniform residues \(v\) is at least \(\alpha\beta\) by the zero Fourier term and positivity of aliased terms. Substituting \(v=Q(x)\) with uniform \(x\) changes this mean by at most \(1/\sqrt{p_0}\). For a nonzero frequency \(c\bmod n\), completing the square gives the normalized Gauss magnitude \(\sqrt{\gcd(c,n)/n}\le1/\sqrt{p_0}\); the zero frequencies have exactly the same average. The total absolute coefficient weight is one.

Deleting the four roots of \(Q\) costs at most \(4/n\). Under (4), some nonroot \(x\) therefore has both triangular factors positive. With \(v=Q(x)\), each progression phase has distance less than \(\alpha+(H-1)\beta<1/(32V)\) from an integral turn. Consequently \(|K(v)-1|<\pi/16\). At \(b=-x-1\bmod n\), (1) shows that the sum of the two adjacent real errors is \(2\Re K(v)>1.6\). For general odd \(n\) the same argument replaces \(4/n\) by \(2^{\omega(n)}/n\), where \(\omega\) counts its distinct prime divisors. On balanced semiprimes (4) applies for all sufficiently large inputs whenever \(H,V\le\exp(O(Q_n))\).

There are two exact comparisons. For independent uniform \(a,d\bmod n\), and \(H\le p_0\), the multipliers at any two different indices are jointly uniform because their index difference is a unit. For fixed real weights the real variance of the progression average is therefore \(\sum_jw_j^2\operatorname{Var}_t(\Re Z_t(b))\); at \(b=0\) this is \(\gg n/H\). At the much longer length \(H=(n-1)/2\), the unweighted real average on \(d,2d,\ldots,Hd\), with unit \(d\), is exactly \((nT(b)-1)/(n-1)\). Negation pairs the omitted frequencies with conjugate values, and \(Z_0(b)=1\). Constant-accuracy evaluation of this half-period mean would already evaluate the full trace to the same absolute accuracy.

## Finite checks

The recorded checker tests every odd \(n\) between 3 and 81. It verifies 40 midpoint identities, 1,680 adjacent identities, and, on the distinct-prime semiprimes in that range, all 517 offsets and 517 complete squared-increment averages. On the deliberately selected \(n=10403,\ h=120\) its factor-free LLL routine made 30 quadratic block calls and returned offsets 1 and 102. Formula (3) gave \(n\mathbb E_b\Delta_h^2=1112\), equal to the direct calculation on all physical shifts. On \(n=1000000007\cdot1000000009\) a signed three-term progression of absolute weight \(5/4\) satisfied (4); the first checked nonroot inside both triangular supports was \(x=81\). All phase bounds there were checked by integer comparison. The protocol distinguishes earlier exploratory checks from these recorded fixtures.
