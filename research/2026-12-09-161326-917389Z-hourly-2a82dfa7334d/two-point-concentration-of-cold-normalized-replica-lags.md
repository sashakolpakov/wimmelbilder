# Two-point concentration of cold normalized replica lags

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(b\ge1\) an integer, and \(m=256n^2(L+b)\). Let \(a=D_*\) be the largest whole prime power dividing \(n\), and \(P=n/a\). In the globally normalized two-replica experiment at power \(m\), write \(W=2(J_1-J_2)\bmod n\). Use either all common lows or only unit common lows. Under either of the following normalized laws, the total variation distance of \(W\) from a fair choice between \(P\) and \(-P\bmod n\) is at most \(2^{-b}\):

* condition on \(W\ne0\);
* weight by \(\ell(W)=|1-e^{2\pi i W/n}|^2\) and normalize.

The full normalized triple can be sampled exactly given the factorization. [Conditional and harmonic tilts of global replica lags](conditional-and-harmonic-tilts-of-global-replica-lags.md).

## Separating the largest component

At each whole power \(d\parallel n\), the centered local row \(r\) and digits \(x,y\) have ordinary weight \(w(r,x)w(r,y)\), where
\[
        w(r,z)=\cos^{2m}\!\bigl(\pi(z+r/d)/d\bigr).
\]
The triples are independent before conditioning or marking, and \(W=\sum_{d\parallel n}(n/d)(x_d-y_d)\bmod n\). Write \(q_d=\Pr(x_d\ne y_d)\). In either low convention
\[
             d^{-3}B(d)^{2m}\le q_d\le d^3 B(d)^{2m},
\]
where \(B_A(v)=(\cos(\pi/v)+\cos(\pi/v^2))/2\) for all lows and \(B_U(v)=B_A(v)/\cos^2(\pi/v^2)\) for unit lows. These are the ratios of the largest distinct-digit and unrestricted cosine products: the former is attained at \(|r|=(d-1)/2\), and the latter at \(x=y=0\) and the allowed row nearest zero. Comparison with at most \(d^3\) triples yields the inequalities. [Extremal weights and monotonicity estimates](largest-prime-powers-from-the-logarithm-of-a-replica-deficit.md#the-largest-disagreement-weight)

For \(5\le d<a\), the bound \((\log B)'(v)\ge\pi/(3v^3)\) in that source gives
\[
  \log B(a)-\log B(d)\ \ge\
      \frac{\pi(a-d)(a+d)}{6(ad)^2}\ \ge\ n^{-3/2}.
\]
Here \(a-d\ge2,\ a+d\ge2\sqrt{ad}\), and \(ad\mid n\). When \(d=3<a\), the all-low derivative bound holds from 3 as well. In the unit-low case use \(B_U(3)<0.86<0.89<B_U(5)\); the log gap exceeds \(1/50>n^{-3/2}\) since then \(n\ge15\). It follows for every smaller component that \(q_d/q_a\le n^3\exp(-2m n^{-3/2})\).

Let \(E\) be the event of a disagreement at any component smaller than \(a\). Under the ordinary law \(\Pr(E)\le\sum_{d<a}q_d\) and \(\Pr(W\ne0)\ge q_a\), since a disagreement survives reduction modulo its own whole power. In the harmonic law use \(0\le\ell\le4\) together with \(\ell(W)\ge16/n^2\) for nonzero \(W\). Under either normalized law,
\[
          \Pr_{\rm normalized}(E)
             \ \le\ L n^5 e^{-2m n^{-3/2}}\ \le\ 2^{-b-2}.
\]
The last estimate uses \(n\le2^L\), \(L\le2^L\) and \(2m n^{-3/2}=512\sqrt n(L+b)\). For a prime power there is no smaller component.

## An adjacent switch at the largest component

On \(E^{\rm c}\), the normalized law at \(a\) is exactly the local off-diagonal or harmonic law, respectively: all other components agree, and independence factors out their agreement probabilities. Put \(\alpha=m/a^2\), so \(\alpha\ge256(L+b)\). In a fixed allowed row choose \(z_1=-\operatorname{sign}(r)\) for \(r\ne0\), or \(z_1=1\) at zero. The leading distinct ordered pairs are \((0,z_1),(z_1,0)\). Use one such pair as the weight reference, multiplying by its local mark \(|1-e^{2\pi i/a}|^2\) in the harmonic case.

Among \(x,y\in\{0,\pm1\}\), the distinct pairs with \(|x-y|\ne1\) have digits \(1,-1\) in either order. Relative to the reference their unmarked weight is at most \(e^{-\pi^2\alpha}\): replacing the zero site by the farther sign increases squared distance from the row center by \(1+2|r|/a\ge1\). This uses the log-cosine comparison obtained by integrating \(\tan t\ge t\). For \(M=\max(|x|,|y|)\ge2\), assign a site of magnitude \(M\) to the comparison with \(z_1\); its relative weight is at most \(e^{-\pi^2\alpha M(M-1)}\), since the squared-distance increase is at least \((M-1)(M+1-2|r|/a)\). The other site's weight is at most \(w(r,0)\). There are at most \(8M\) such pairs. In the harmonic case the relative mark contributes at most \(|x-y|^2\le4M^2\), by \(|\sin(jt)|\le |j|\,|\sin t|\) for integral \(j\). The unmarked case obeys these same upper bounds.

Consequently the chance of a nonadjacent switch, conditional on the row in either normalized local law, is at most
\[
     8e^{-\pi^2\alpha}
      +32\sum_{M\ge2}M^3e^{-\pi^2\alpha M(M-1)}
     \ \le\ 2^{12}e^{-\pi^2\alpha}\ \le\ 2^{-b-2}.
\]
For the series bound use \(\alpha\ge1,\ M(M-1)\ge M\), and \(\sum_{M\ge1}M^3 2^{1-M}=52\). The bound is uniform in the row, including the extreme tilt of the row distribution. With only this adjacent switch, \(W=\pm P\bmod n\). Swapping the two replicas preserves either normalized law and exchanges the signs. The two atoms are distinct since \(a\ge3\). Their complement has mass at most \(2^{-b-1}\), which by symmetry is also the distance from the fair two-point law. This proves the claimed bound.

## Access through threshold comparisons

Knowing \(D_*\) suffices to sample the stated approximation to the **lag** by a fair sign. Conversely consider fresh calls returning the single bit \({\bf1}_{\{\|W\|_n\le j\}}\) at a caller-chosen integer threshold \(j\), where \(\|w\|_n=\min_{z\equiv w\bmod n}|z|\). Since \(P<n/2\), each such bit agrees with \({\bf1}_{\{P\le j\}}\) except with probability at most \(2^{-b}\). Set \(b=\lceil\log_2(8L)\rceil\); all calls on the current modulus use the same public \(m\). Binary search over \([0,\lfloor n/2\rfloor]\) uses at most \(L\) adaptive thresholds, hence returns \(P\) with probability at least \(7/8\). The union bound applies conditional on the preceding answers because each call is fresh. This recovers \(D_*=n/P\) on that event. For an input with at least two bases the candidate can be checked as a proper divisor; retry after an invalid split, then recurse to factor, handling primes and prime powers directly. This comparison interface uses multiple questions about independent normalized draws.

The largest-component gap, adjacent-switch estimate and comparison reader were developed in discussion with ROOT and the logarithmic-deficit reviewer.

## One bounded ratio at neighboring frequencies

For the ordinary lag characteristic at the same power, define \(R=(1-\Phi_n(2))/(1-\Phi_n(1))\). The denominator is positive. Dividing the elementary identity \(1-\cos(2v)=(1-\cos v)(2+2\cos v)\) by the mean of the first factor shows that \(R\) is the expectation of \(2+2\cos(2\pi W/n)\) under the normalized harmonic law. Thus
\[
             |R-[2+2\cos(2\pi/D_*)]|\le 4\,2^{-b}.
\]
Both deficits can be extremely small. This observation specifies absolute accuracy of their **joint ratio**.

Take \(b=4L+10\) and request a single reading of \(R\in[0,4]\) to absolute error \(2^{-4L}\). It identifies \(D_*\) deterministically. Indeed \(G(v)=2+2\cos(2\pi/v)\) is increasing on \([3,n]\). On \([4,n]\) its derivative is \(4\pi\sin(2\pi/v)/v^2\ge16\pi/n^3\), and \(G(4)-G(3)=1\). Evaluate \(G\) at integer arguments to error \(2^{-4L}\) and binary search for the closest value to the reading. The resulting errors and the concentration error sum to less than half the minimum spacing. In the reverse direction, knowing the largest whole component gives the requested ratio accuracy by evaluating \(G(D_*)\) with guard bits, even without the remaining factors. This identifies a bounded two-frequency scalar whose measurement to polynomially many absolute bits would suffice for all-input factorization. Individual additive readings of the two characteristics do not provide that accuracy after division.
