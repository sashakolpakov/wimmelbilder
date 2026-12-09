# Relative-scale bits at higher common semiprime powers

The [squared-semiprime relative-scale source](interval-bits-of-relative-generator-scales-at-a-squared-semiprime.md) extends to every known common exponent \(a\ge2\). Let \(n=M^a\), \(M=pq\) squarefree with two unknown distinct odd primes. Keep its unit assumptions on \(c_1,c_2,c_1-c_2\), the critical common line, the independent generators, and the acquired condition \(K=1\). Given the full physical pair \((Q_1,Q_2)\), one affine interval bit of the actual relative square \(T=\lambda^2\) is exactly sampled in polynomial expected bit work when the affine multiplier is a unit. Primitive-frequency real or imaginary phase coins have the same source. The earlier publication remains unchanged.

## The two local components

Suppose first that both observed values are units and the positive-depth component is \(p\). Conditional on any such positive-depth line, the prescribed unit square values have the same probability, so the observed pair does not change the conditional distribution of that line. Write it as \((1,t)^t\), with \(p\mid t\). The depth \(j=v_p(t)\), taking \(j=a\) for \(t=0\), has unnormalized weights
\[
          p-1\quad(1\le j<a),\qquad p\quad(j=a),
\]
of sum \(a(p-1)+1\). These follow by multiplying the number \((p-1)p^{a-j-1}\) of lines at depth \(j<a\) by \(p^j\), while the endpoint has weight \(p^a\). Choose a depth from this \(O(a)\) table and a uniform \(t\) of that valuation. With \(R=Q_2/Q_1\bmod n\), the actual conditional relative square at this component is
\[
                  T_p=R\frac{1+c_1t^2}{1+c_2t^2}\pmod {p^a}.       \tag{1}
\]
This replaces the deterministic planted value available when \(a=2\).

At the depth-zero component \(q\), the posterior slope remains uniform among all lifts of
\[
 \mathcal A_q=\{s_0\bmod q:\chi_q(s_0^2+c_i)=\chi_q(Q_i),\ i=1,2\}.
\]
Let \(N_q=|\mathcal A_q|\), \(z_q=\mathbf1_{0\in\mathcal A_q}\). The same elliptic trace prices \(N_q\). Each \(s_0\ne0\) has unit derivative under
\[
                         F_q(s)=R\frac{s^2+c_1}{s^2+c_2},
\]
so its \(q^{a-1}\) lifts give a uniform coset of \(T\bmod q\) among residues modulo \(q^a\). This follows by successive unique lifting, or by induction using the unit derivative. CRT with a sampled \(T_p\) therefore gives \(q^{a-1}\) equally spaced residues modulo \(n\). A unit affine image has the same property. Its interval probability differs from \(s=|I|/n\) by at most \(q^{1-a}\).

The class \(s_0=0\), when allowed, need not be a single atom. Sample one uniform lift \(s\equiv0\pmod q\), compute \(F_q(s)\), combine it with the same sampled \(T_p\), and let \(b_0\in\{0,1\}\) be the resulting interval bit. For a sampled nonzero allowed class let \(C_q\) be the exact interval count of its \(q^{a-1}\)-point coset. Conditional on the sampled planted component, use
\[
 W_q=\frac{N_q-z_q}{N_q}\frac{C_q}{q^{a-1}}
                              +\frac{z_q}{N_q}b_0.           \tag{2}
\]
If \(z_q=0\), omit the exceptional draw. For \(q>1024\), \(N_q\ge q/8\), so (2) is a supplied-factor score satisfying
\[
        W_q\in[0,1],\qquad |W_q-s|\le q^{1-a}+8/q\le9/q.    \tag{3}
\]
It has the exact orientation-conditional mean after averaging its tapes. The exceptional bit may fluctuate by one, but its coefficient is at most \(8/q\); no cancellation or additive-twist evaluation is used. All coset counts are obtained by integer divisions.

## Completion and the expected invoice

For the two possible orientations, the exact posterior weights are now
\[
 \begin{split}
 w_{p\text{ positive}}&=[a(p-1)+1]N_q\,
                  \mathbf1_{\chi_p(Q_1)=\chi_p(Q_2)=1},\\
 w_{q\text{ positive}}&=[a(q-1)+1]N_p\,
                  \mathbf1_{\chi_q(Q_1)=\chi_q(Q_2)=1}.       \tag{4}
 \end{split}
\]
The common denominators \([(a+1)(p-1)+2][(a+1)(q-1)+2]\) and the unit-class sizes cancel exactly as in the squared case. Choose an orientation with (4), then the planted line and score (2). The resulting score lies in \([0,1]\), has the true conditional interval probability as mean, and differs from its known uniform center by at most \(9/\min(p,q)\).

The nonunit-output completion also extends directly. A nonunit observed value reveals the outside prime by gcd with \(M\). With that factor supplied, choose its corresponding unit scale freely and solve \(s^2+c_i=Q_i/U_i^2\bmod q^a\). There are exactly two simple-root lifts, and the other observed value supplies two unit-scale roots. This parametrizes the compatible configurations uniformly. At the positive-depth prime, sample the unchanged conditional line law above and use (1). Small primes are handled directly. Uniform higher digits and known-prime square roots have polynomial expected bit cost; the numerical exponent \(a\) is at most \(\log_2n\).

For all other inputs the exact nested-strip algorithm of the squared source applies without change: certify that the least prime exceeds a doubling threshold \(R\), maintain a strip of radius \(16/R\) about the known interval center, and search through \(2R\) only when the uniform comparison tape lies in that strip. Each search costs \(O(R\operatorname{poly}(\log n))\) by ordinary trial division and is reached with probability \(O(1/R)\). After factor discovery a fresh coin \((W-\ell)/(u-\ell)\) inside the old clipped strip returns the exact unresolved comparison. There are \(O(\log n)\) stages. The local table, one elliptic count per exposed prime, unit rejection, CRT, rational score and old-strip denominator all have polynomial bit cost. Thus the extension remains an exact polynomial-expected supplier on every promised common power, rather than a numerical enumeration of its lifted residues.

## Which nonprimitive probes retain the lift averaging

For a frequency \(h\), the regular \(q^{a-1}\)-point coset has zero character average whenever \(q^{a-1}\nmid h\). For an allowed exceptional class, sample the actual lift as above and use
\[
                  Z_h=\frac{z_q}{N_q}e_n(hT_0)              \tag{5}
\]
as an unbiased character score; now \(T_0\) denotes that sampled exceptional output. Its modulus is at most \(8/q\). After averaging the orientation and planted-line draws, real and imaginary phase coins use scores \((1+\operatorname{Re}Z_h)/2\) and \((1+\operatorname{Im}Z_h)/2\). They lie in \([0,1]\) within \(4/\min(p,q)\) of \(1/2\). The same strips and ordinary trigonometric enclosures price these exact coins.

There is a factor-free check of the necessary frequency condition. Reduce \(h\) modulo \(n\), handling zero directly, and repeatedly divide by the known \(M\) while possible. If \(h=M^t h_0\) with \(\gcd(h_0,M)=1\), both local valuations equal \(t\). Every \(t<a-1\) satisfies the cancellation condition at both possible outside primes. If \(\gcd(h_0,M)\) is proper, it supplies the factors and the physical conditional scale can be sampled directly. The remaining case \(t=a-1\) has residual conductor \(M\): the regular lifts are invisible to this character, and the present argument does not price it.

A corresponding extension holds for affine multipliers. Reduce \(A\bmod n\) and peel its common powers of \(M\) in the same way. Unequal local valuations reveal a factor; \(A=0\) is constant. If \(A=M^tA_0\), \(\gcd(A_0,M)=1\), and \(t\le a-2\), put \(n'=M^{a-t}\) and write \(B=B_0+M^tB_1\), \(0\le B_0<M^t\). Then
\[
              [AT+B]_n=B_0+M^t[A_0T+B_1]_{n'}.
\]
Intersect the requested cyclic interval with this known output coset. Its indices form a cyclic interval \(I'\) modulo \(n'\), computed by division. The regular outside lifts project uniformly to \(q^{a-t-1}\) points, so the new discrepancy is at most \(q^{-(a-t-1)}\le1/q\). The exceptional coefficient is still at most \(8/q\). The proof therefore works with the exactly known center \(|I'|/n'\). At \(t=a-1\), only the squarefree residual modulus remains and this smoothing proof stops. The squared source's unit restriction is precisely the first instance of this boundary.

These observations do not return the full relative scale or provide repeated queries on one retained hidden scale. They are exact conditional output bits or coins, on fresh conditional draws, with their stated dependence on the full observed pair. The all-input \(L_n[1/4,O(1)]\) factoring objective is not obtained from this extension.

The general-power lift, positive-depth posterior, and common-valuation probe checks were developed in discussion with ROOT.


