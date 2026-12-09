# MAX-CUT from the first Gaussian cusp mode on prime squares

Use the [complete Gaussian rows](sampling-full-gaussian-cusp-rows-with-small-first-power-part.md) at \(U<N\le2U,\ 64mN\le q\le8192mU,\ m=\lceil\log_2q\rceil,\ V=9m,\ W=8\sqrt m\). For even \(q\) take the real part of
\[
 F(q)=\frac{2e^{2\pi VN/q}}{q\sqrt U}
 \sum_{\substack{c\le\sqrt{q/m},\ (c,Nq)=1\\ d(c)\le Y}}
 w_c[Z_c(q)-P_c(q)],\qquad d(c)=\prod_{p\parallel c}p.                \tag{1}
\]
Here \(P_c\) is the central Ramanujan term. For an unweighted simple graph on \(n\) vertices there is a deterministic polynomial-time construction of \(N,U,Y\), an interval of even moduli, a rational \(\rho>0\), and a polynomial-time rule for the rational weights \(0\le w_c\le1\), independent of \(q\). Both \(Y\) and \(1/\rho\) are polynomial in \(n\). **Every \(q\) whose score lies within \(\rho\) of the optimum yields a maximum cut.** The support consists of \(c=d a^2\) with \(a\) prime and \(d\) a vertex prime or an edge's product of two vertex primes. Consequently \(P_c=0\) there. This construction specifies the support by a succinct predicate. The [explicit short-list reduction for the full score](max-cut-in-even-modulus-selection-with-coprime-cusp-rows.md) has a different support and accuracy.

## Choosing the arithmetic phases

Omit edgeless graphs. Take the first \(n\) primes \(p_i\ge7\) congruent to \(3\bmod4\) and put \(P=\prod_i p_i\). Assign \(b_d=\deg(i)\) at \(d=p_i\) and \(b_d=-2\) at \(d=p_ip_j\) for each edge \(ij\); omit zero coefficients. Set \(Y=\max d\). Sieving costs polynomial work since the prime number theorem at modulus four gives \(p_n=O(n\log(2n))\); the explicit prime estimate below suffices. Write \(s=n+2\), and take
\[
 N_0=2P^{s^{32}}+1,\quad N=N_0^2,\quad U=N-1,\quad L={\rm bitlen}(N),
 \qquad Q=3\cdot2^{L+\lceil\log_2 L\rceil+8}.
\]
Supply \(q=Q,Q+2,\ldots,Q+2(P-1)\) by its endpoints. As in the short-list reduction this is one bit band meeting the stated size bounds for large \(n\). In particular \(s^{32}\ll m=O(s^{34})\) and \(P/Q\) is smaller than every fixed negative power of \(s\). Construction costs polynomial bit work. Since \(q/2\) takes \(P\) consecutive values, \(h_i={\bf1}_{p_i\nmid q}\) realizes every Boolean vector, and
\[
                \sum_{d:\ (d,q)=1} b_d={\rm cut}(h).                 \tag{2}
\]

For each \(d\) select a unit class \(a_0\bmod d\). Write \(e(x)=\exp(2\pi ix)\) and \({\rm Kl}_d(A,B)=\sum_{x\bmod d}^*e((Ax+B\bar x)/d)\). At \(p\equiv3\bmod4\) the real values \({\rm Kl}_p(u,u)\) agree at \(u,-u\). The sum of their squares over \(u\ne0\) is \(p(2p-4)-(p-1)^2\): the collision \(x+x^{-1}=y+y^{-1}\) forces \(y=x\) or \(y=x^{-1}\), with two overlaps. Apply orthogonality and remove the frequency zero. Negation interchanges the two unit square classes. Each class therefore has an absolute value at least \(\sqrt{p-1-2/(p-1)}\). CRT applies a common unit multiplier to the two arguments at each \(p\mid d\); \(\bar a_0^2\) times that multiplier ranges independently over one square class at each prime. Thus we can select \(a_0\) so that
\[
          K_d={\rm Kl}_d(\bar a_0^2,\bar a_0^2),\qquad |K_d|\ge\sqrt d/3.
\]
There are at most two prime factors. Enumerate the at most \(d\) classes and their at most \(d\) terms, approximating each complete sum within \(1/32\), and take an approximate maximizer. The preceding local bound at \(p\ge7\) leaves slack for the stated constant and certifies the sign.

Set \(R=\{N_0\overline{a_0^2}/d\}\), using the inverse modulo \(d\), and choose
\[
 z_0=\left\lceil\sqrt{\lceil\log_2 s\rceil}\right\rceil+R+\theta,\qquad
 \theta\in\{0,1/4\},\qquad \delta=s^{-10},
\]
so that \(-K_d\cos(4\pi(z_0-R))\) has the sign of \(b_d\). Use primes \(a\equiv a_0\bmod d\) for which \(z=N_0/(da^2)\in[z_0,z_0+\delta]\). The \(q\)-independent test on \(c\) tries each graph index \(d\), tests whether \(c/d\) is the square of a prime, and checks its residue and the rational interval. Families are disjoint since \(d(c)=d\). For large \(n\), \(z_0\asymp\sqrt{\log s}\) and \(c\asymp N_0/\sqrt{\log s}\le\sqrt{q/m}\). The logarithms of the candidate large primes are comparable to \(m\).

## The first harmonic has a prescribed sign

For \(a\nmid N\) the multiplicative formula and the stationary split at \(a^2\) give
\[
               {\rm Kl}_{d a^2}(N,1)=K_d\,2a\cos(4\pi(z-R)).         \tag{3}
\]
In the \(d\)-factor use \(N\equiv1\bmod d\). In the other factor both arguments are multiplied by \(\bar d\bmod a^2\); lifting the two stationary roots gives phases with exponents \(\pm2N_0\bar d/a^2\) in the \(e\) convention. The identity \(\bar d/a^2\equiv1/(da^2)-\overline{a^2}/d\bmod1\) gives (3). For every positive \(\ell\), \(|{\rm Kl}_{da^2}(N,\ell)|\le2ad\), by the trivial \(d\)-bound and the stationary calculation. At \(a\mid\ell\) the large prime-square factor vanishes. [Prime-square stationary formula](gaussian-cusp-rows-with-prime-square-denominators.md#per-row-bit-cost)

Set \(H=q/(c^2V),\ g=W/V,\ \eta=NW/q\). In the exact Poisson formula the normalized central contribution at positive mode \(\ell\) is
\[
 -\frac{e^{2\pi VN/q}qW}{c^2V^2\sqrt U}\,\sigma_1(\ell){\rm Kl}_c(N,\ell)J_\ell,\quad
 J_\ell=\int_\mathbb R e^{-u^2/2}(1-igu)^{-2}
 \exp\!\left(-\frac{2\pi\ell H}{1+g^2u^2}\right)
 e\!\left(-\eta u-\frac{\ell Hgu}{1+g^2u^2}\right)\,du .             \tag{4}
\]
The minus sign comes from \((Wu+iV)^{-2}\). Each \(J_\ell\) is real by reflection. Here \(H=qz^2/(NV)\asymp\log s,\ g,\eta=O(m^{-1/2})\), and \(H\ge(64/9)\log_2 s\). Uniformly,
\[
 J_1=\sqrt{2\pi}e^{-2\pi H}\big(1+O((1+H)/\sqrt m)\big),\qquad
 \sum_{\ell\ge2}\ell^2 |J_\ell|\ll e^{-4\pi H}.                     \tag{5}
\]
For the first estimate divide by \(e^{-2\pi H}\). The growth factor left in the integrand is \(e^v\) with \(0\le v\le2\pi Hg^2u^2\), and \(4\pi Hg^2<1/4\) for large \(n\). The bounds \(|(1-ix)^{-2}-1|\le2|x|\), \(|e(y)-1|\le2\pi|y|\), and \(e^v-1\le v e^v\) give integrated error \(O(g+\eta+Hg+Hg^2)\) against the tilted Gaussian. For the second estimate use \(\sum_{\ell\ge2}\ell^2 e^{-2\pi\ell r}\ll(1+r^{-3})e^{-4\pi r}\) at \(r=H/(1+g^2u^2)\). After extracting \(e^{-4\pi H}\) the majorant is \(C(1+|u|^6)e^{-u^2/4}\). Separately the summed normalized absolute contribution of all \(j\ne0\) aliases over all \(c\le\sqrt{q/m}\) is \(O(q^{-8})\). [Full alias estimate](sampling-full-gaussian-cusp-rows-with-small-first-power-part.md#a-bound-on-a-single-samples-row)

## Deterministic calibration

Let \(A_+=\sqrt{N_0/(d z_0)},\ A_-=\sqrt{N_0/(d(z_0+\delta))},\ c_0=N_0/z_0\), and \(H_0=Q/(c_0^2V)\). Define the positive reference magnitude
\[
 T_d=\frac{e^{2\pi VN/Q}QW\sqrt{2\pi}}{c_0^2V^2\sqrt U}\,
                  2A_+|K_d|e^{-2\pi H_0}.
\]
This evaluates the smooth amplitude with the selected residue \(a_0\) fixed. It does not require the real endpoint \(A_+\) to be an integer. At every legal prime \(a\), the central sum in (4) equals \({\rm sign}(b_d)T_d(1+O(s^{-8}))\). Indeed \(a/A_+=1+O(\delta/z_0)\), the cosine differs by \(O(\delta^2)\) from its chosen extremum, and \(H-H_0=O(z_0\delta+H_0P/Q)\). The first estimate in (5) has relative error \(O(s^{-8})\). Relative to the first harmonic the higher modes cost \(O((d/|K_d|)e^{-2\pi H})=O(s^{-8})\) since \(d\le s^4\) for large \(n\) and \(\sigma_1(\ell)\le\ell^2\).

Set \(\Delta=A_+-A_-\asymp A_+\delta/z_0\). When \((d,q)=1\), the number of primes in this family after excluding \(a\mid Nq\) is
\[
                \frac{\Delta}{\varphi(d)\log A_+}(1+O(s^{-8})).       \tag{6}
\]
Bennett, Martin, O'Bryant and Rechnitzer give absolute error at most \(x/(160\log^2 x)\) in approximating \(\pi(x;d,a_0)\) by \({\rm Li}(x)/\varphi(d)\) whenever \(d\ge3,\ (a_0,d)=1\) and \(x\ge\max(8\cdot10^9,\exp(0.03\sqrt d\log^3 d))\). Apply this at both endpoints. The threshold holds because \(\log A_-\asymp m\gg s^{32}\) and \(d\le s^4\). The resulting relative error is \(O(d z_0s^{10}/m)=O(s^{-8})\), including a possible endpoint prime. Replacing \(1/\log a\) throughout the integral by \(1/\log A_+\) costs relative \(O(\delta/(z_0\log A_-))\). At most \(\log(Nq)/\log A_-=O(1)\) distinct primes are lost to \(a\mid Nq\). This proves (6) with explicit prime-progression input throughout. [Bennett et al., Theorem 1.3 and equations (1.10)–(1.11)](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf#page=5)

Put \(M_d=T_d\Delta/(\varphi(d)\log A_+)\). Substitution of \(A_+^2=N_0/(d z_0)\) gives
\[
 M_d\asymp
 \frac{\delta |K_d|e^{-2\pi H_0}}{d\varphi(d)m^{3/2}} .
\]
This has inverse-polynomial size: \(H_0=O(\log s)\) with an absolute implied constant, and all the denominator factors are polynomial in \(s\). Equations (3)–(6) give signed family mass \({\rm sign}(b_d)M_d(1+O(s^{-8}))\) uniformly over the moduli passing its small-prime gate. The absolute alias error \(O(q^{-8})\) for a whole family is absorbed by this lower bound. When \((d,q)>1\), the gate excludes every row in the family.

Compute a positive dyadic \(\widetilde M_d\) approximating \(T_d\Delta/(\varphi(d)\log A_+)\) to relative error \(s^{-8}\). This uses polynomial bit work. The finite \(K_d\) can be recomputed to finer accuracy from its at most \(d\) unit terms with its proved lower bound. The square roots, logarithms and exponentials have polynomial working precision; in particular one may use \(\Delta=A_+\delta/[\sqrt{z_0+\delta}(\sqrt{z_0+\delta}+\sqrt{z_0})]\). The integers have \(O(m)\) bits, \(e^{-2\pi H_0}\) has inverse-polynomial size, and interval arithmetic refined to the stated relative error terminates at polynomial precision. No primes in the large interval of (6) need to be found or listed.

## Recovering a cut

Choose \(\lambda=\min_d\widetilde M_d/(4s)\), give each row in the \(d\)-family weight \(\lambda |b_d|/\widetilde M_d\), and give all other rows weight zero. These are rational weights bounded by one. For all sufficiently large graphs the calibration and (2) imply, uniformly at every even candidate,
\[
        \left|\frac{\Re F(q)}{\lambda}-{\rm cut}(h)\right|
           \ll s^{-8}\sum_d|b_d|=O(s^{-6}).
\]
In particular the error is less than \(1/8\). Use \(\rho=\min(1/4,\lambda/4)\), of polynomial inverse. The gap in the actual score between an optimum coloring and any strictly smaller cut is at least \(3\lambda/4\). An optimizing candidate therefore decodes a maximum cut by the \(n\) divisibility tests. Bounded small instances can be solved exhaustively.

A polynomial-time candidate-returning selector for (1) would solve simple MAX-CUT. A bounded-error randomized selector in expected polynomial time would put the decision problem in RP by verifying the cut and imposing a polynomial timeout. The input is a known square, the support is succinct, and the required tolerance has polynomial inverse. The result applies to the first positive cusp mode with its full error terms; a constant-error or polynomial-list reduction for the corrected score would require a further argument. [Decision and verification for MAX-CUT](max-cut-in-even-modulus-selection-with-coprime-cusp-rows.md#recovering-the-discrete-optimum)
