# Factoring from Poisson-marked differences of three projections

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and prescribe an integer \(1\le k\le n\). Take a uniform quadruple \((x,y_1,y_2,y_3)\bmod n\) subject to
\[
  (y_i P_k(x))^L=0\pmod n\quad(1\le i\le3),\qquad
  P_k(X)=\prod_{a=1}^k(X-a).
\]
Record \(w_i=x+y_i\bmod n\). Condition \(b\) independent records on equality of their **entire ordered triples**. For a specified absolute constant \(A\ge1\), choose an integer \(B\in[\log(A(k+1)),\log(A(k+1))+2]\), and use \(b=(k+1)B\). Natural logarithms are used here. Taking the ceiling of a certified upper approximation of the logarithm with error at most \(1/4\) suffices.

On the common triple write \(d_1=w_2-w_1\) and \(d_2=w_3-w_1\bmod n\). Use the full-support circle Poisson kernel
\[
 r=1-\frac1{16n},\qquad
 P_r(t)=\frac{1-r^2}{(1-r)^2+4r\sin^2(\pi t)} .
\]
Multiplying a law by a mark includes normalization on the whole residue grid. The following two observations both give complete verified factorization with polynomial expected overhead.

1. For \(A=1\), choose a uniform dyadic \(k\in[1,n]\), apply the single centered mark \(P_r(d_2/n)\), and return only the other difference \(d_1\). The threshold can remain hidden. On each input with at least two prime bases, the returned word gives a proper gcd with probability \(\Omega(1/L)\).
2. For \(A=2^{40}\) and each prescribed \(k\), put \(f(d)=P_r((d-1)/n)\), apply the product mark \(f(d_1)f(d_2)\), and return only the bit that both differences are zero. Its mean exceeds \(1/600\) when \(n\) has a prime divisor above \(k\), and is at most \(1/2000^2\) otherwise.

The first experiment draws \(k\) before forming its individually normalized conditional law. The second uses one width and center across all thresholds on the same modulus. Supplied factors give exact polynomial-expected-time full marked triples in both experiments. The full unmarked triple also admits such a sampler on the unfactored input. An earlier experiment read the prime threshold after restricting a single projected word to two sites. [Earlier two-site threshold](saturated-modular-lines-and-recorded-prime-thresholds.md)

## Local weights and the unmarked source

For \(p^e\parallel n\) the displayed constraints reduce to \(p\mid y_iP_k(x)\). Each permissible \(x\bmod p\) has \(p^{e-1}\) lifts at a supplied full triple. For \(p\le k\) the fiber is constant. For \(p>k\) all \(k\) menu residues work, and there is one further residue exactly when all three words coincide modulo \(p\) outside \([1,k]\). Replication therefore gives local relative weight \(1+\lambda\) on this event and one elsewhere, where \(1+\lambda=(1+1/k)^b\).

The inequalities \(1\le (k+1)\log(1+1/k)\le 1+1/k\) give \(1+\lambda\ge A(k+1)\) and
\[
 1+\lambda\le e^2 A(k+1)\,[e^2 A(k+1)]^{1/k}
                 \le 4e^4 A^2 k .
\]
The last bound uses \((k+1)^{1/k}\le2\). Thus the unmarked three-word sampler applies with a fixed integer \(R\ge4e^4 A^2\). In brief, the extra-event mixture odds at \(p\) are \(\lambda(p-k)/p^3\le R/p\). Gcds of \(R\) independent uniform residues with \(n\) expose that prime with probability \(1-(1-1/p)^R\), sufficient to thin to the required local mixture probability. Each gcd can be trial-factored at polynomial expected bit cost, since incidence at \(p\) is \(1/p\). CRT fills the remaining uniform digits. This is an asymptotic bound with a fixed absolute ticket count. [Unmarked common-coordinate sampler and precision bounds](coupled-projections-of-modular-lines-with-a-common-coordinate.md#local-fibers-and-exact-sampling)

At fixed \((d_1,d_2)\), integrate over uniform \(w_1\). Independence across prime bases gives the weight
\[
 G(d_1,d_2)=\prod_{\substack{p\mid n,\ p>k\\p\mid d_1,\ p\mid d_2}}
       \bigl(1+\lambda(1-k/p)\bigr),\qquad Z_1=G(0,0).
\]
If either difference equals the residue one then \(G=1\). Everywhere \(G\le Z_1\). Whenever an active prime \(p>k\) exists, \(1-k/p\ge1/(k+1)\), giving \(Z_1\ge A\).

## One centered mark and a gcd of the other difference

Put \(A=1\) and \(v_p=\lambda(1-k/p)\) for \(p>k\). Integrating \(G\) over a uniform \(d_1\) gives the marginal multiplier on \(d_2\),
\[
 G_2(d_2)=\prod_{p\mid n,\,p>k,\,p\mid d_2}(1+v_p/p).
\]
Its maximum is \(G_2(0)\). Under the marked law, \(\Pr(d_2=0)\) is consequently at least the base mass \(P_r(0)/\sum_d P_r(d/n)\). For the stated \(r\) this is at least \(1/(1+1/500)\) by the signed-distance estimate below, translated to center zero.

Given \(d_2=0\), the prime residues of \(d_1\) are independent. At every active prime,
\[
 \Pr(p\mid d_1\mid d_2=0)=\frac{1+v_p}{p+v_p},\qquad
 \Pr(p\nmid d_1\mid d_2=0)=\frac{p-1}{p+v_p}.
\]
Let \(p\) be the least prime base and \(q>p\) a second base. Among the powers of two in \([1,n]\) there is a \(k\) in \([p/4,p/2]\), including \(k=1\) at \(p=2\). For this \(k\), \(v_p\ge k/2\ge p/8\). With \(K=4e^4\), one also has \(v_q\le Kk\le Kq/2\). The first probability at \(p\) is at least \(1/9\), and the second at \(q\) is at least \(1/[2(1+K/2)]\). On their joint event \(\gcd(d_1,n)\) is a proper divisor, including when prime powers divide \(n\). The unobserved event \(d_2=0\) alone therefore proves an absolute lower bound at this \(k\). Mixing over at most \(L\) dyadic thresholds gives the claimed \(\Omega(1/L)\) success. No coupling across thresholds is required.

Test primality and prime-power status directly, and use fresh samples until a proper gcd is found on every other residual input. Recursing on this divisor and its cofactor gives complete factorization in expected polynomially many calls. All reported prime powers and divisions can be verified. The argument also tolerates total variation error less than half the displayed split-probability lower bound, either conditionally at the useful \(k\) or at scale \(O(1/L)\) with a sufficiently small constant for the hidden mixture.

More generally, put \(W=n(1-r)\) for a supplied rational \(0\le r<1\). Then the base zero mass is \(\Omega(1/(1+W))\). Indeed, for \(r\ge1/2\) the relative weight at distance \(h\ge1\) is at most \(\min(1,W^2/(8h^2))\) by the chord bound. Summing up to \(\max(1,\lceil W\rceil)\) and bounding the remaining inverse-square tail gives total \(O(1+W)\) on both signed halves. For \(r<1/2\), the trivial total at most \(n<2W\) suffices. Thus the expected draw count per proper split is \(O(L(1+W))\) at that modulus.

## Reading the threshold with two shifted marks

Scale the mark by \(f(1)\) and put \(\xi=f(0)/f(1)\), \(\tau=\sum_{d\ne1}f(d)/f(1)\). At circular distance \(h\) from the residue one the scaled weight is \([1+1024rn^2\sin^2(\pi h/n)]^{-1}\). For \(1\le h\le n/2\) use \(2h/n\le\sin(\pi h/n)\le\pi h/n\). As \(r\ge31/32\), this yields
\[
 \frac1{11000}\le\xi\le\frac1{2000},\qquad
 \tau\le\frac{2}{4096r}\sum_{h\ge1}h^{-2}<\frac1{500}.
\]
There are at most two sites at each positive distance, also for even \(n\). In the two-dimensional sum, the pairs containing the residue one contribute exactly \(1+2\tau\), counting \((1,1)\) once. All other pairs contribute at most \(Z_1\tau^2\). The zero pair contributes \(\xi^2 Z_1\). In the active case the bit probability is therefore at least
\[
 \frac{\xi^2}{(1+2\tau)/Z_1+\tau^2}
 \ge \frac{11000^{-2}}{(1+2/500)2^{-40}+500^{-2}}>\frac1{600}.
\]
In the inactive case \(G=1\) throughout, so the probability is \(\xi^2/(1+\tau)^2\le 1/2000^2\).

These bounds tolerate absolute bias \(1/5000\) in the mean at every written query. Compare an empirical mean of independent bits with \(1/1200\). A fixed positive gap remains on both sides, so \(O(\log(L/\delta))\) samples per comparison suffice to keep the probability of any error below \(\delta\) across \(O(L^2)\) adaptive comparisons. Binary search finds the first inactive threshold, the largest prime base. Verify primality and divisibility, remove its entire power, and repeat on the residual modulus with that modulus's prescribed width. All calls have polynomial written size. Capping a pass at \(O(L^2)\) comparisons, checking the product and restarting failed passes gives exact verified factorization in expected polynomially many calls for fixed \(\delta<1/2\). This reduction uses fresh observations at supplied thresholds.

## Exact sampling from supplied factors

In the single-mark experiment propose \(d_2\) from its centered base mark and keep it with probability \(G_2(d_2)/G_2(0)\). The base zero atom is accepted with certainty, giving constant expected attempts at the stated width. Given \(d_2\), draw \(d_1\) independently modulo the prime powers. If \(p>k\) divides \(d_2\), put probability \((1+v_p)/(p+v_p)\) on residue zero and distribute the remaining probability uniformly over nonzero residues. Else draw a uniform residue. Lift uniformly to each higher power and combine by CRT. Draw \(w_1\) conditional on these differences by the conditional first-word rule below. This samples the full joint triple. For the variable-width extension the same rejection bound is \(O(1+W)\).

In the two-mark experiment draw two independent differences with base probabilities \(f(d)/\sum_z f(z)\). A distance-zero bucket about the center and dyadic distance buckets on its two signed halves give each base draw in polynomial expected bit time, also at center zero in the single-mark case. Each dyadic bucket after the first has envelope at most twice the mass of the preceding full bucket. The distance-zero bucket has scaled weight one. [Dyadic sampling of the circle mark](centered-poisson-marks-of-shared-coordinate-projections.md#one-dimensional-sampling-and-precision)

Accept with probability \(G(d_1,d_2)/Z_1\), computable from the factor list, and otherwise restart. The base draw hits \((0,0)\) with probability at least \(11000^{-2}/(1+1/500)^2\), where acceptance is certain. For each active prime dividing both accepted differences choose \(w_1\bmod p\) inside or outside the menu with respective masses \(k,(p-k)(1+\lambda)\), uniformly within the chosen region. At every other base use a uniform residue. Lift uniformly to the prime powers, combine by CRT, and return \((w_1,w_1+d_1,w_1+d_2)\bmod n\). This restores the conditional first-word law at the accepted differences.

For the rejection coin one may test the independent factors \([1+\lambda(1-k/p)]^{-1}\) for active primes missing from the common divisibility set. Computing \((k/(k+1))^b\) by clipped binary powering requires only \(O(\log(2b))\) extra absolute bits before inversion, and its reciprocal is \(O_A(k)\). Thus the rational coins and scaled Poisson ratios admit certified enclosures at polynomial bit cost per precision level. Fresh uniform comparison tapes give exact outcomes with polynomial expected bit cost. All replication exponents are handled in binary.

The centered and shifted observations and their factor readouts were developed in joint discussion.
