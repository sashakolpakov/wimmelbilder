# Rational centering for two-modulus minimum intervals

Write \(B=\varphi(n)\), \(L=\lceil\log_2(2n)\rceil\), for odd \(n\ge3\). Reveal the raw minimum and all its indices among \(n\) independent positive geometric waits of mean \(B\). Unless all sites tie, select a neighboring minimum and survivor using the layer data. After subtracting the raw minimum from the survivor reading and twice that minimum from the two-site reading, the physical pair is
\[
                  G'-B\bmod a,\qquad G'-2B\bmod b,                     \tag{1}
\]
for coprime written \(a,b\ge2\). Here \(G'\) is one fresh positive geometric wait of mean \(B\), independent of the usable layer. The ordinary layer sampler also handles the all-tie outcome with a null record. This note gives an exact source for (1) from a rational centering certificate, then constructs a family of near-critical modulus pairs available on a *single* such wait. [Two-modulus minimum intervals and their factor receiver](two-modulus-minimum-intervals-and-totient-recovery.md) · [Exact minimum layers](minimum-layers-and-the-surviving-centered-waiting-path.md)

## A rational change of center

Choose integers \(t,s\) with \(s\ge1\), \(\gcd(s,ab)=1\). Suppose the following three correction residues are known:
\[
         \rho=[tB]_s,\qquad [(t-s)B]_a,\qquad [(t-2s)B]_b .
\]
Brackets denote the least nonnegative representative. Put \(f(x)=(tx-\rho)/s\) and \(\lambda=t/s\). The integer \(H=G'-f(B)\) has an exact sampler of expected bit cost
\[
        (1+\sqrt{|\lambda|})\operatorname{poly}
        \bigl(L,\log(2+s+|t|)\bigr).                                   \tag{2}
\]
Now \(sH-\rho=sG'-tB\). Add the appropriate correction and multiply by \(s^{-1}\) in each modulus to obtain (1). This takes polynomial work in the written lengths, in addition to the cost of obtaining the corrections. Direct verified factorization and known-parameter sampling provide the alternative cost bound whenever it is smaller. One \(H\) supplies every pair sharing the same \(s,t,\rho\) and having the stated corrections available. In particular \(t\equiv s\bmod a,\ t\equiv2s\bmod b\) makes the last two corrections zero. The integer-shift case \(s=1\) allows any supplied residues sufficient to compute \((t-1)B\bmod a,(t-2)B\bmod b\).

For (2), let \(\beta=n/(L+1)\le B\). A complete search through \(X\) finds the partial totient \(x_X\) with \(0\le x_X-B\le nL/X\) at bit cost \((1+\sqrt X)\operatorname{poly}(L)\); at \(X=\lceil\sqrt n\rceil\) the factorization is complete. Start at \(X_0=\lceil(1+|\lambda|)(L+1)^2\rceil\), capped at that complete cutoff. If the cap is reached, draw with \(B\) known. Otherwise take the bracket \([\max(\beta,x_{X_0}-nL/X_0),x_{X_0}]\), and let \(F_0\) be the ceiling of the maximum of \(f\) at its two endpoints. Throughout that bracket \(0\le F_0-f(x)\le\beta+1\), for either sign of \(t\). [Complete small-prime search](unconditional-costs-for-critical-mixed-clock-residues.md#one-threshold-and-complete-small-prime-searches)

Propose \(J\sim\operatorname{Geom}(1/n)\), intending to return \(J-F_0\). Write \(z_x=F_0-f(x)\), \(v_x=1-1/x\). For sufficiently large \(n\) the target-to-proposal ratio is the support indicator \(J-1\ge z_B\) times the value at \(x=B\) of
\[
             R_x(J)=\frac n{x}\frac{v_x^{(J-1-z_x)_+}}{v_n^{J-1}} .
\]
Since \(v_x\le v_n\) and \(z_x\le\beta+1\le n\), \(R_x\le (L+1)v_n^{-n}\le8(L+1)\). Use this upper bound for rejection, with finite small inputs handled directly. The smooth comparison extends across the kink. On either side its log derivative is \(-1/x\), with the added term \(\lambda\log v_x+(J-1-z_x)/(x(x-1))\) on the positive-exponent side. Thus the normalized ratio has derivative bounded by \(\operatorname{poly}(L)(1+|\lambda|+J/n)/n\). At later dyadic cutoffs hold \(J\) and one uniform threshold fixed. Support ambiguity confines \(J-1\) to at most \(2|\lambda|nL/X+2\) sites about the true boundary, at proposal mass at most \(1/n\) each. The derivative guard and \(1/X\) numerical tolerance bound the probability of another search by \(\min(1,\operatorname{poly}(L)(1+|\lambda|)/X)\) after averaging over the mean-\(n\) proposal. Sum the \(\sqrt X\) costs at these reach probabilities, and finish the held comparison exactly when the factors become known, including equality at the support boundary. There are \(O(L)\) mean proposals. The real powers at intermediate rational arguments use logarithms with a clipped exponential. Their absolute precision and guard bits cost polynomial work in the written lengths and \(\log(2+J)\), with geometrically decreasing excess threshold precision. These are the signed shifted-geometric comparisons with the affine \(f\) in place of an integer multiple of \(x\). [Shifted geometric sampler and bit costs](interval-sums-after-minimum-layers-and-cycle-recovery.md#compensating-the-independent-increments)

For example, whenever a written \(s^2\) divides \(n\), \(s\mid B\) by prime valuations. For \(a=b+s\), with \(\gcd(b,s)=1\), take \(t=2s+b\). Then all corrections vanish and \(\lambda=2+b/s\). On the original non-prime-power family \(n=3s^2\) with odd \(s>1\) coprime to three, every \(b\asymp s\) coprime to \(s\) gives \(a,b\asymp\sqrt n\) at polynomial bit cost. The integer \(s\) is computed by one square root; its prime factors are unnecessary.

## Many multipliers at one fixed modulus

For a general odd \(n_0\) coprime to three, put \(B_0=\varphi(n_0)\) and choose a public power \(s\) of three. On the padded input \(n'=3s n_0\) the native mean is \(B'=2sB_0\). Fix an odd \(b\asymp\sqrt{n'}\) coprime to three. For every positive \(v\) coprime to \(b\), select \(a\in[b,4b]\) with \(va\equiv s\bmod b\) and \(a\equiv1\bmod3\) by CRT. Take \(t=s+va\). The three corrections vanish, and \(t/s=1+va/s\). Thus every \(v\le s/(4b)\) has a polynomial-cost full pair. For instance, to allow \(V\) such integer positions up to constant factors, take \(s\asymp V^2 n_0\) and \(b\) a power of five within a fixed factor of \(\sqrt{n'}\). Four fifths of the positive indices are coprime to this \(b\), including all dyadic indices. Different choices of \(t\) here use fresh waits.

There is also a joint construction. Let \(K\ge3\) be a multiple of three with \(K\asymp\sqrt{n_0}\). Supply any nonempty list of distinct integers \(\ell_i\in[K,2K]\) coprime to three, and put \(A=\operatorname{lcm}_i\ell_i\). Choose the least power of three \(U\ge100(A+K)^2\) and set \(s=U^2\). Choose \(1\le y\le3A\) with \(A\mid U+y\) and \(3\nmid y\); among three consecutive solutions modulo \(A\) at least two work. Put
\[
 c=K-y,\quad C=(U+c)(U+y),\quad b=C-s=KU+cy,\quad
 a_i=\ell_i(U+c),\quad t=s+C .
\]
The cancellation \(c+y=K\) gives \(|cy|\le 12(A+K)^2\le0.12U\). Hence \(b\asymp KU\) and \(a_i\asymp KU\), both of order \(\sqrt{n'}\). Since \(c,y\) are units modulo three, \(\gcd(C,s)=\gcd(C,b)=1\). Every \(a_i\) divides \(C\); in particular each pair \(a_i,b\) is coprime. The padded input and all parameters have bit length \(O(\log(2n_0)+\sum_i\log(2\ell_i))\).

Now \(t-s=C\) and \(t-2s=b\), and \(t/s=2+b/s\) is bounded by an absolute constant. Draw one \(H=G'-2tB_0\) using (2) on \(n'\). Reducing \(sH\) and inverting \(s\) in the requested moduli returns **every adjusted pair (1) jointly**, including their common \(b\)-residue. Adding back the two raw minimum offsets gives the full physical interval readings for the same selected survivor. The CRT multipliers \(k_i=[a_i^{-1}]_b\) are distinct: \(k_i\equiv (C/a_i)s^{-1}\bmod b\) and the distinct positive \(C/a_i=(U+y)/\ell_i\) are less than \(b\). This sampler needs no value of \(B_0\) or residue oracle for it.

## Which phases the padded records distinguish

For a padded pair let \(N=ab\), \(k=[a^{-1}]_b\), and \(D=2s\). The CRT word divided by \(N\) equals \(-kDB_0/b+(G'-DB_0)/N\) modulo one. At \(N\asymp n'\) its first harmonic has magnitude bounded below by an absolute positive constant, by the geometric characteristic function and \(DB_0\le n'\). Yet for \(t=s+va\) in either construction one has \(kD\equiv2v\bmod b\), and
\[
                  \frac{2v}{b}=\left(\frac ts-1\right)\frac D{ab}.
\]
Thus the numerically distinct multipliers in the bounded-slope menus have effective frequencies \(O(1/n_0)\) per unit of \(B_0\). In the joint construction \(v=C/a_i\). The dyadic factor receiver needs phases for successive doubling frequencies modulo a fixed modulus of the unknown totient. Counting the distinct \(k_i\) or bounding the harmonic magnitudes does not provide those phases. [Receiver and its centered geometric characteristic](two-modulus-minimum-intervals-and-totient-recovery.md#smaller-moduli-from-a-centered-geometric-reference)

The same distinction holds for arbitrary statistics of the whole joint bank. Hold the padded modulus, sites, and arithmetic parameters fixed, and compare the adjusted records for hypothetical native geometric means \(Dz\) and \(D(z+1)\), where \(z\ge1\) is an integer. Couple their Bernoulli trials by common uniforms. At the first success of the faster process the slower succeeds with probability \(z/(z+1)\), so their geometric waits have total variation distance at most \(1/(z+1)\). The translation \(tD/s\) per unit change of \(z\) is an integer. Translating a positive geometric of mean \(D(z+1)\) by \(j\) changes its law in total variation by \(1-(1-1/[D(z+1)])^{|j|}\le |j|/[D(z+1)]\). The triangle inequality gives the bound \((1+|t/s|)/(z+1)\) for \(H\), and therefore for **all its adjusted outputs together** on a usable layer. At \(z=B_0\) this is \(O(1/B_0)\) for the joint construction. If the layer itself is included, couple raw Bernoulli rows until the first faster nonempty row. At \(z=B_0\) the expected number of these rows is at most \(1/(1-e^{-1})\); the chance of a mismatch in a reached row is at most \(n'/(Dz(z+1))\). Adding this charge gives \(O((1+n_0/B_0)/B_0)\) for the full record. This comparison concerns the stated geometric experiment with the written arithmetic fixed. It does not impose a factoring lower bound. The rational change of center and the padding comparison were developed in discussion with the minimum-interval reviewers.
