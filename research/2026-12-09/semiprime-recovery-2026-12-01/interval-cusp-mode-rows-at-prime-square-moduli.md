# Interval cutoffs for the completed cusp-mode row

Use the notation and hypotheses of [Completed cusp-mode rows at supplied prime-square moduli](completed-cusp-mode-rows-at-prime-square-moduli.md). In particular \(q=2^m\), \(0<N<q/2\) is odd, \(0<\rho\le1\), \(k=p^2\) for a supplied odd prime \(p>n\ge1\), and
\[
 A=-Nq^{-1}\pmod k,\quad B=-nq\pmod k,\quad
 \delta=\frac N{qk},\quad a_0=\frac{2\pi nq\rho}{k},\quad
 w(c)=\frac{q^2}{(k+i\rho c)^2}e^{-a_0/(k+i\rho c)}.
\]
For a supplied bounded rational interval \(I\), consider the exact clipped row
\[
 \mathcal R_I=\sum_{\substack{c\in I\cap\mathbb Z\ {\rm odd}\\(c,k)=1}}
            w(c)e(\delta c)e_k(Ac+Bc^{-1}).
 \tag{1}
\]
Let \(V=|I\cap\mathbb Z|\), \(\Lambda=nq\rho/k^2\), and let \(\mathcal L\) charge all input bit lengths, including interval endpoints. Empty intervals return zero. For integer \(b\ge1\), an actual deterministic construction gives error at most \(2^{-b}\) in
\[
 (1+\min(p,V))\operatorname{poly}(b,\mathcal L,1+\Lambda)
 \tag{2}
\]
bit work. The scales \(p\) and \(\Lambda\) in this bound are numerical. If \(k^2\ge q\rho/H\), then \(\Lambda\le nH\), so numerical polynomial bounds on \(n,H\) make the per-class work polynomial. This includes a subregime outside the high-cusp small-\(k\) cutoff. It still charges the low-residue inventory. No same-polybit arbitrary-interval extension of the completed-row theorem is asserted, nor any lower bound on other methods.

## Exact inverse charts and analytic weight

If \(V<p\), enumerate the at most \(V\) integer sites. Modular inverses, rational phase arguments, and elementary functions give each term in polynomial bit work. Its modulus is at most \(q^2/k^2\). Large negative real exponents may be discarded below the allocated error, with imaginary arguments reduced at the required guarded precision. This branch does not expand an exponent numerically.

Otherwise use the \(p-1\) classes \(c=r+p\ell\), \(1\le r<p\). Every admitted site is represented once. The interval gives two exact rational bounds on integer \(\ell\), and oddness fixes \(\ell\equiv1-r\pmod2\). With \(r^{-1}\) taken modulo \(p^2\),
\[
 c^{-1}\equiv r^{-1}-p\ell r^{-2}\pmod{p^2},
\]
so the phase is
\[
 e_k(Ar+Br^{-1})\,
 e\left(\delta(r+p\ell)+\frac\ell p(A-Br^{-2})\right).
 \tag{3}
\]
It is linear in the progression variable. No stationarity condition is imposed: on a clipped interval, the high-digit geometric sum generally does not vanish for nonstationary \(r\).

Put \(R=k/\rho\). Partition \(I\) into its intersection with \([-R,R]\) and the positive and negative dyadic tails, subdividing every part into sixteen panels. At real center \(c_0\), a disk of radius \(\max(R,|c_0|)/2\) stays a fixed positive fraction of that distance away from the pole \(iR\), and the real half-panel has a smaller fixed radius. On these disks,
\[
 |w(z)|\le \frac{Cq^2}{k^2}\exp(C\Lambda).
 \tag{4}
\]
Indeed \(|k+i\rho z|\ge c k\) and \(a_0/|k+i\rho z|\le C\Lambda\). The number of panels is polynomial in \(\mathcal L\), including intervals crossing zero.

Taylor degree \(O(b+\mathcal L+\log(V+2)+\log(p+1)+\Lambda)\), with a sufficiently large constant and polynomial coefficient-norm guards, gives the required uniform error. Rational reciprocal and exponential series, with guarded approximations to \(\pi\), have polynomial coefficient lengths in these parameters. Restore the bounded center exponential with argument-reduction and underflow guards. After the progression substitution, each terminal is a numerical-degree polynomial times a rational linear character on an integer interval. Binary interval concatenation and binomial shifts sum it without scanning the progression length. The [original high-cusp source](high-cusps-of-the-original-inverse-heat-table.md#sum-the-cusp-denominator-first) supplies this terminal and its precision convention. Charge coefficient norms, \(V\) sites and \(p-1\) classes before summation; the extra count guards are logarithmic. This proves (2).

## What hard Fourier completion changes

Let \(\chi(c)\) be \(e_k(Ac+Bc^{-1})\) on odd units and zero otherwise. Its period is \(2k\); the completed-row proof gives
\[
 F_h=\sum_{r\bmod2k}\chi(r)e_{2k}(hr)
     =(-1)^h\mathrm{Kl}_k(A+h2^{-1},B).
\]
An exact finite completion of (1) is
\[
 \mathcal R_I=\frac1{2k}\sum_{h\bmod2k}F_h
       \sum_{c\in I\cap\mathbb Z}w(c)e(\delta c-hc/(2k)).
 \tag{5}
\]
All \(2k\) complete character values are individually priced by the prime-square root routine, and all inner interval sums by the analytic linear-phase terminal above. This direct completion has numerical \(2k\) calls. Inverse charts improve the guaranteed inventory to \(p-1\), as in (2).

The short alias proof for the completed row cannot simply be reused. Replace the rational interval by half-integer endpoints \(a<b\) selecting the same integer sites, and put \(g(c)=w(c)e(\delta c)\). Its hard continuous cutoff has Fourier transform
\[
 \int_a^b g(c)e(-\xi c)\,dc
 =\frac{g(a)e(-\xi a)-g(b)e(-\xi b)}{2\pi i\xi}
       +O_{g,a,b}(|\xi|^{-2})
 \tag{6}
\]
as \(|\xi|\to\infty\), by two integrations by parts. These endpoint terms occur despite analyticity before clipping. They replace the completed row's one-sided exponentially decaying transform. Formula (6) concerns this particular completion; it is not a lower bound or a claim that its leading coefficient never cancels at an individual frequency.

A same-polybit interval algorithm would therefore need an additional contraction of the endpoint-weighted complete Kloosterman values, or another exact-cutoff method. Two stationary roots for an individual complete prime-square character do not acquire that contraction. A smooth replacement requires its own endpoint-repair invoice; none is made in (1)--(5). The completed-row source remains unchanged. No negligibility or acquisition of the low/moderate cusp complement follows from this addendum.
