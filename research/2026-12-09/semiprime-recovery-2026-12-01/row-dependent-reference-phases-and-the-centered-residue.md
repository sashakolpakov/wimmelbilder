# Row-dependent reference phases and the centered residue

On the balanced displacement line, a public phase can be chosen as a function of the row coordinate \(h\). The phase can be evaluated after summing all rows, even when its integer power is comparable to \(|h|\). This gives a computable test for a dyadic congruence of the centered row residue. The infinite average that selects exactly the divisor rows is a separate operation. [Full displacement line and dyadic completion](summing-a-full-line-of-displaced-factor-readings.md) · [Earlier controls with a common reference phase](optimal-controls-on-rational-product-frequency-bands.md)

## The character of a row

Let \(N\ge3\) be odd, \(X=\sqrt N\), and \(k\) the least power of two at least \(X\). Write \(A=X/k\), \(e(u)=\exp(2\pi i u)\), and fix an integer \(D\ge1\). Sum over \(h,j\in\mathbb Z\) with \(hj\equiv N\bmod k\), so \(h,j\) are odd. Put
\[
 t=(N-hj)/k,\quad x=h/X,\quad y=j/X,\quad
 w=t/X=A(1-xy),\quad u=t/h=A(1/x-y).
\]
Give the pair the positive weight
\[
 V(h,j)=F(x,y)g(x),\qquad
 F(x,y)=\exp[-\pi((x+w)^2+y^2+D^2w^2)],\qquad g(x)=\exp(-1/x^2).
\]
Set \(g(0)=0\) when integrating. This taper controls the reciprocal at the origin. It is at least \(e^{-2}\) at \(|h|=p,q\) for \(N=pq,\ p<q<2p\). The readout mark is \(e(hz)\) for a rational \(z\).

For each \(h\), \(j\) lies in one class modulo \(k\). Increasing \(j\) by \(k\) decreases \(t\) by \(h\). There is a unique centered residue \(\rho_h\equiv t\bmod |h|\) with \(|\rho_h|<|h|/2\), since \(h\) is odd. It satisfies \(k\rho_h\equiv N\bmod |h|\). Thus \(e(au)=e(a\rho_h/h)\) for every integer \(a\). As a character of \(a\), its order is exactly
\[
                       |h|/\gcd(|h|,N).
\]
The mean over \(0\le a<R\) tends to one on the rows \(|h|\mid N\) and to zero everywhere else. Absolute summability allows the limit to pass through the row sum. Each surviving row keeps its entire weight \(V_h=\sum_j V(h,j)\). For \(N=pq,\ p<q<2p\), the \(t=0\) term alone gives \(V_h\ge e^{-2-5\pi/2}\) for \(h=\pm p,\pm q\). For the four known rows \(h=\pm1,\pm N\), substitute \(j=N/h+kn,\ t=-hn\) to compute their full unary Gaussian sums by direct or Poisson summation. The limit thus has useful frequencies; the following prices concern finite measurements.

## Evaluating a reciprocal mark

For rational \(\beta\) one can compute \(\sum V(h,j)e(hz+\beta u)\) with absolute error \(2^{-b}\) in work polynomial in the numerical \(1+|\beta|,D,b,\log N\) and the bit lengths of \(\beta,z\). The factor \(e(-\beta Ay)\) is a linear mark. It suffices to complete the symbol
\[
                         F(x,y)g(x)e(\beta A/x).
\]
Here and below the expression at \(x=0\) is defined by its zero limit on the real axis. The full-line proof gives \(|F(x,y)|\le C e^{-c((\Re x)^2+(\Re y)^2)}\) on \(|\Im x|,|\Im y|\le c_0/D\). For real \(x\ne0\), take a complex disk about \(x\) of radius
\[
              r=c_1\min\{D^{-1},\, |x|,\, x^2/(1+|\beta|)\}
\]
with \(c_1>0\) sufficiently small. At every \(v\) in the disk, \(\Re(v^{-2})\ge c/x^2\) and \(|\beta\Im(v^{-1})|\le C\). Cauchy's estimate for the \(m\)-th \(x\) derivative therefore costs at most \(m!r^{-m}\) times the Gaussian bound and \(C e^{-c/x^2}\). Derivatives of every fixed order vanish at \(x=0\). Using \(r^{-1}\le C(1+D+|\beta|)(1+x^{-2})\) and
\(\sup_{s\ge0}(1+s)^m e^{-cs}\le C^{m+1}m!\), the integral of the absolute derivative over the real plane is at most
\[
                 C^{m+1}(1+D+|\beta|)^m(m!)^2 .
\]
The same bound holds after a fixed \(y\)-contour shift of magnitude \(c_0/(2D)\). Shift in \(y\) and integrate by parts \(m\) times in \(x\), choosing \(m\) of order \(\sqrt{|\xi|/(1+D+|\beta|)}\) with a small constant. The Fourier transform is bounded by
\[
        C\exp[-c\sqrt{|\xi|/(1+D+|\beta|)}-c|\nu|/D] .
\]
With \(P=b+\lceil\log_2(2N(1+D+|\beta|))\rceil+10\), the dyadic Kloosterman completion thus needs only \(|\xi|\le C(1+D+|\beta|)P^2,\ |\nu|\le CDP\) about the translated frequency centers. The spacings are \(A>1/2\), the prefactor is \(N/k^2\), and each complete sum is at most \(k\). Absolute constants in the cutoffs absorb these factors and the summed tails.

For individual Fourier integrals to accuracy \(2^{-C_2P}\), discard \(|x|<1/\sqrt{C_3P}\) using \(g(x)\), and \(|x|,|y|>C_3\sqrt P\) in either outer coordinate using the Gaussian. On the remaining two rectangles the disk radii above and the reciprocals of the retained frequencies are bounded below by an inverse polynomial in \(P,D,1+|\beta|\) (use \(1/(1+|\xi|+|\nu|)\) for the latter bound). Taylor quadrature on panels of a fixed fraction of this radius in each coordinate, through degree \(O(P)\) in each variable, gives geometric accuracy by the same Cauchy bounds. The reciprocal and the exponential on these panels can be evaluated by truncated series at polynomial bit precision. This proves the price, including summation guard bits. The constants \(C_2,C_3\) can be chosen successively large.

The proof also prices a simultaneous restriction \(h\equiv v\bmod s,\ t\equiv l\bmod s\) for dyadic \(s\), in work polynomial also in \(s\). Indeed the second condition replaces the original congruence by \(hj\equiv N-kl\bmod ks\), with odd right side. The first condition is an average of \(s\) linear marks on \(h\). The Fourier spacings become \(A/s\); extra modes and guard bits have polynomial cost. The denominator defining \(t\) stays \(k\).

## Rounded powers that range across a whole row period

For a dyadic \(s\ge1\), \(0\le a<s\), choose at each signed row the integer \(n_h(a)=\lfloor a h/s\rfloor\). Its magnitude can be of order \(X\). Nevertheless the joint reading with reference \(e(n_h(a)u)\) costs polynomial work in \(s,D,b,\log N,\operatorname{bits}(z)\), since
\[
                      e(n_h(a)u)=e(at/s)e(-\{ah/s\}u).
\]
Split \(h,t\) into classes modulo \(s\). The first phase becomes constant and the reciprocal parameter in the second has magnitude less than one. All \(s\) such readings and their average fit the same polynomial price.

There is an exact formula for that average on each row. Put \(v=\rho_h/h\); for \(s>1\) let \(d\equiv\rho_h h^{-1}\bmod s\). For \(s=1\) set \(d=0\). As \(a\) varies, \(r=ah\bmod s\) runs through all representatives \(0,\ldots,s-1\). Since \(n_h(a)\) is an integer and \(a\rho_h\equiv rd\bmod s\), one obtains
\[
       \frac1s\sum_{a=0}^{s-1}e(n_h(a)u)
          =\frac1s\sum_{r=0}^{s-1}e((d-v)r/s).
\]
At \(\rho_h=0\) this is one. If \(s\nmid\rho_h\), the geometric-sum formula bounds its modulus by \(\pi |v|\): the numerator has modulus \(|\sin(\pi v)|\), and \(s|\sin(\pi(d-v)/s)|\ge1\) because \(|v|<1/2\) and \(d\not\equiv0\). If \(s\mid\rho_h\), its modulus is at least \(2/\pi\) by the same formula and continuity at zero. Thus nonzero multiples of \(s\) survive this average.

## A signed combination that tests the centered residue

One can impose \(s\mid\rho_h\) itself with a known weight. Choose an integer \(P_0\ge C(b+\log(2N)+\log(2s)+1)\) and use the row multiplier
\[
                    \cos^{2P_0}(\pi u)\,\mathbf1_{s\mid\rho_h}.             \tag{1}
\]
It is exactly one on divisor rows and nonnegative throughout. To price it, expand the indicator using \(s^{-1}\sum_{a\bmod s}e(a\rho_h/s)\). Here \(\rho_h=t-h\operatorname{round}(u)\); half-integers cannot occur. In a fixed class of \(h\bmod s\), put \(\theta=\{ah/s\}\). The summand of (1) becomes
\[
 e(at/s)e(-\theta u)J_\theta(u),\qquad
 J_\theta(u)=\cos^{2P_0}(\pi u)e\!\left(\theta(u-\operatorname{round}u)\right).
\]
The function \(J_\theta\) is periodic of period one. On \([-1/2,1/2]\) it is \(\cos^{2P_0}(\pi u)e(\theta u)\); the endpoint values and all derivatives through order \(2P_0-1\) vanish there. Expanding the cosine power gives a convex combination of frequencies \(l+\theta,\ |l|\le P_0\). Integration by parts \(P_0\) times gives \(|\widehat J_\theta(n)|\le((P_0+1)/|n|)^{P_0}\) for \(n\ne0\). Retaining \(|n|\le8(P_0+1)\) incurs uniform error \(O((P_0+1)8^{-P_0+1})\). The coefficients are explicit binomial averages of \(\sin(\pi(l+\theta-n))/(\pi(l+\theta-n))\), using one at zero. Split also by \(t\bmod s\) and apply the reciprocal evaluator with \(\beta=n-\theta\). The original positive mass is \(O(N)\) by the real Gaussian bound. Hence truncation and numerical errors can together be kept below \(2^{-b}\) in polynomial work in \(s,D,P_0,\log N,b,\operatorname{bits}(z)\).

For this finite combination some nondivisor rows still carry substantial mass. Let \(D,s,P_0\le\exp(CQ_N)\), \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), and \(U=\max(1,D,\sqrt{P_0})\). Take \(\gg U\) disjoint \(h\)-intervals of length \(cX/U\) in \([X,1.2X]\), each paired with a \(j\)-interval of the same length centered at \(N/h_{\rm center}+4cX/U\). Take \(c>0\) sufficiently small. On \(hj\equiv N\bmod ks\) in these rectangles, \(s\mid t\), \(0<|t|/h<1/(8U)\), and consequently \(\rho_h=t\ne0\). Both \(V(h,j)\) and \(\cos^{2P_0}(\pi u)\) are bounded below by absolute positive constants. Per rectangle the dyadic count has main term \(\gg X/(sU^2)\) and error \(O(\sqrt{ks}\log^2(2ks))\), which is smaller uniformly in this range for sufficiently large \(N\). At \(z=0\) the total surviving mass on nondivisor rows is therefore \(\gg X/(sU)\). Parseval in \(z\) gives the same lower bound for their squared \(L^2\) norm, since each row has only positive contributions. This finite sieve computes a particular part of the original line; isolating its divisor rows at quarter cost remains open. [Dyadic rectangle count](affine-cosets-of-product-phase-readings.md)
