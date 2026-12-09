# Factoring from doubled low digits of a concentrated centered norm

Let \(n>1\) be odd, \(M=n^2\), \(L=\lceil\log_2(2n)\rceil\), and \(m=n^3 L\), written in binary. Write \([v]_N\) for the least nonnegative residue and \(e_N(v)=\exp(2\pi i v/N)\). The scalar \(U\bmod M\) has probability proportional to \(\big|\sum_{z^2=1\bmod M}e_M(Uz)\big|^2\). The observable is \(V=[U^2]_M\). At a supplied unit square low \(s\bmod n\), draw \(m\) independent copies of \(V\) conditional on \([V]_n=s\), and condition on their high digits being equal. A query is an ordinary interval of \([0,n)\). Its answer is the membership bit of the common high digit under that conditional law. The same \(m\) is used for every query at this \(n\). [The centered norm as a conic Fourier observable](centered-dual-norms-and-projections-of-conic-fourier-intensity.md)

**Fresh interval bits yield complete integer factorization with expected polynomial overhead and no supplied prime count.** A run uses two related lows, \(s=u^2\bmod n\) and \(4s\bmod n\). Their most probable high digits determine a divisor by a gcd. Conversely, supplied factors give an exact sampler of the common high digit in polynomial expected bit work. The multiplicity and every low and interval have \(O(L)\)-bit descriptions. These are reductions for a normalized conditional experiment, whose equality event may be very rare in independent unconditioned draws. The doubled-low construction was developed jointly with ROOT.

## The unique most probable high digit

Fix a public unit \(u\in[0,n)\) with \(u^2=s\bmod n\). All roots of \(s\) modulo \(n\) are related by multiplication by roots of one. Each root of one lifts uniquely from \(n\) to \(n^2\), since its derivative \(2z\) is a unit. Multiplying \(U\) by that lift preserves its law by permuting the summands of the sign sum, and preserves \(V\) exactly. Thus conditioning each copy on \([U]_n=u\) gives the same observable law as conditioning on \([V]_n=s\). Writing \(U=u+nj\), the high digit of \(V\) is
\[
 y=[\lfloor u^2/n\rfloor+2u j]_n.
\]
This bijection in \(j\) transports both equality and the common value. [Unit-low symmetry and the high-digit formula](bounded-convolution-density-and-factor-recovery.md)

For \(D=p^e\parallel n\), put \(P=n/D\). Let \(r_D(u)\) be the least signed residue of \(2P^{-2}u\bmod D\). On one copy the local weight of \(U\) at \(D^2\) is proportional to \(\cos^2(\pi v/D^2)\), where \(v\) is the least signed residue of \(2P^{-2}U\bmod D^2\). As \(j\bmod D\) varies, \(v\) runs over all lifts of \(r_D(u)\), because \(2P^{-2}n/D=2P^{-1}\bmod D\) is a unit. The CRT coordinates are independent. [Local cosine weights at prescribed lows](lag-conditioned-affine-tests-of-two-centered-digits.md)

The unique maximizer \(U_*(u)\bmod n^2\) satisfies \(2P^{-2}U_*(u)=r_D(u)\bmod D^2\) at every whole \(D\). Indeed \(|r_D(u)|\le(D-1)/2\), and the next possible absolute value is at least \(D-|r_D(u)|\). For a competing local value \(v\), put \(a=\pi |r_D(u)|/D^2,\ b=\pi |v|/D^2<\pi/2\). The loss in log weight obeys
\[
 \log\frac{\cos^2 a}{\cos^2 b}
 =2\int_a^b\tan t\,dt\ \ge\ b^2-a^2
 \ \ge\ \pi^2\frac{D-2|r_D(u)|}{D^3}\ \ge\ \frac{\pi^2}{D^3}.
\]
Conditioning \(m\) independent copies on equality raises their one-copy weights to the power \(m\). Every nonmodal global site differs on some \(D\), so its weight relative to the mode is at most \(e^{-\pi^2m/n^3}=e^{-\pi^2L}\). There are at most \(n-1\) such sites. The common observable high digit therefore equals its unique mode \(y_*(u)\) with probability at least \(1-(n-1)e^{-\pi^2L}>0.99\), uniformly in the low. The integer \(U_*(u)=u+nj_*(u)\in[0,n^2)\) can be reconstructed from \(y_*(u)\) by the displayed bijection.

## The divisor from two modes

Draw \(u\bmod n\) uniformly. Return any proper \(\gcd(u,n)>1\) immediately and restart if \(u=0\). For a unit, put \(u'=[2u]_n\), read the modes at the square lows of \(u,u'\), and form
\[
 H=\frac{U_*(u')-2U_*(u)}{n}\in\mathbb Z.
\]
Reduction of the local mode congruences gives
\[
 2P^{-1}H=\frac{r_D(u')-2r_D(u)}{D}\pmod D.
\]
The integer on the right is zero or \(\pm1\). Consequently \(\gcd(H,n)\) is the product of precisely the whole prime powers on which this centered doubling has zero carry.

To estimate success, define the carries arithmetically for every \(u\), including when a gcd ends the run before a query. For unrestricted uniform \(u\), the \(r_D(u)\) are independent uniform signed residues. A zero carry occurs at \(|r_D(u)|\le\lfloor D/4\rfloor\), with probability \((2\lfloor D/4\rfloor+1)/D\in[1/3,2/3]\). For any two distinct prime divisors the chance of unequal zero-carry bits is at least \(4/9\). Whenever this happens, a unit produces a proper divisor from \(H\), and a nonunit already gives a proper divisor from \(u\). The residue zero has all carries zero. The calculation uses uniform residues before the gcd test. For instance, at \(D=3\) every local unit has a nonzero carry.

Find each mode by binary search on ordinary intervals. At a good low, it suffices that every requested interval bit agrees with membership of the mode with probability at least \(2/3\), with fresh independent answers. Exact conditional bits satisfy this, as do fresh Bernoulli answers whose means differ from the interval probabilities by at most \(1/4\). Amplify each decision by \(O(\log(2L))\) repetitions to error at most \(1/(100L)\). The at most \(2L\) decisions on the two searches then fail with probability at most \(1/50\) when both lows are good.

The reduction tolerates a bad set of up to a \(\beta\)-fraction of the **unit square lows at each queried modulus**, with arbitrary answers there. Conditional on being a unit, \(u^2\) is uniform on those lows because squaring has constant-size fibers, and multiplication by four permutes them. Thus the probability a unit run hits either bad low is at most \(2\beta\), even though the two lows are coupled. A fresh run succeeds with probability at least \(4/9-2\beta-1/50\), for example at least \(1/5\) when \(\beta\le1/10\). The accuracy premise is uniform over intervals at a good low. The cost premise must cover queries at bad lows as well. Always verify a proposed divisor. Remove powers of two and test primality and perfect powers directly, recurse on verified factors, and recompute the same prescribed \(m\) from each residual modulus. The run bound gives polynomial expected total work beyond the polynomial number of calls at each modulus.

## Exact sampling once the mode is known

With the factorization, nearest signed residues and CRT give \(U_*(u)\) directly for a written unit representative \(u\). If only a square low \(s\) is written, choose a random \(t\bmod p\) until \(t^2-s\) is a nonsquare, testing by Euler’s criterion. Exactly \((p-1)/2\) values qualify. Indeed the equation \(y^2=t^2-s\) has \(p-1\) solutions by \((t-y)(t+y)=s\), and two values of \(t\) give zero. In the resulting quadratic field \((t+\sqrt{t^2-s})^{(p+1)/2}\) squares to the norm \(s\), hence lies in the base field since both roots of \(s\) already do. Lift these unit roots uniquely through the prime powers and combine by CRT. Any choice gives the proved observable law.

In fact, a correct modal high digit at the chosen unit representative suffices for an exact full common value there. Recover \(j_*\) from this advice. Propose \(j_*\) with weight one and each other site with weight \(b_0=2^{-4L}\). These are explicit rational proposal weights with an \(O(L)\)-bit normalizer, sampled by choosing the mode or a uniform other site. Accept the mode. On another proposal, obtain verified factors by trial division if necessary, evaluate the powered weight relative to the mode, and accept with this ratio divided by \(b_0\). The gap bound makes the coin valid. Local ratios are at most one and their modal cosine squares are at least \(\cos^2(\pi/(2D))\ge3/4\). Certified evaluation and repeated squaring on \([0,1]\) give absolute output precision \(2^{-v}\) with \(O(v+L+\log m)\) working bits, allowing for division by \(b_0\), the \(r\le L\) factors and binary powering. Comparing to an independent progressively refined uniform fraction has polynomial expected cost. The proposal accepts with probability at least \(1/(1+(n-1)b_0)\), and the probability of entering the numerical trial-division branch in one proposal is at most \(nb_0\). This pays its \(O(n\operatorname{poly}(L))\) work. Return the high digit of the accepted site. The result gives the repeated value in compact form even though writing \(m\) separate copies would take numerical \(m\) work.
