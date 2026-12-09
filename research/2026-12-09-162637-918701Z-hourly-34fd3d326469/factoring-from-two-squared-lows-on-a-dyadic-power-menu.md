# Factoring from two squared common lows on a dyadic power menu

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). For a public power \(m\ge1\), the observation is the single residue \(Y=u^2\bmod n\). Here \((u,J_1,J_2)\) has globally normalized weight \(|F_n(u+nJ_1)F_n(u+nJ_2)|^{2m}\), with \(F_n(v)=\sum_{\sigma^2=1\bmod n^2}e^{2\pi i v\sigma/n^2}\). Either take all \(u\bmod n\) or restrict to units. In the all-low case, first draw the root low from this globally normalized law and then square it. [Definition and sampler for the square-low marginal](sampling-the-globally-tilted-common-low-at-binary-power.md)

**Theorem.** After a fixed trial-division range and prime-power recognition, a public list of at most \(2L+1\) dyadic powers \(m\le n^2\) contains one at which two independent observations \(Y,Y'\) give a proper factor by \(\gcd(Y-Y',n)\) with probability at least an absolute positive constant. The same menu and algorithm work in both low conventions. They need no choice of square root and no relation between the two low draws.

## A central lower bound for either row law

For a whole power \(D=p^e\parallel n\) and \(P=n/D\), let \(r=[2P^{-2}u]_{\mathrm{signed},D}\). The local rows are independent across \(D\). Each allowed centered row has probability proportional to \(Z(r)^2\), where
\[
   Z(r)=\sum_{|z|\le(D-1)/2} w(r,z),\qquad
   w(r,z)=\cos^{2m}\!\left(\pi(z+r/D)/D\right).
\]
Allowed rows are all centered integers in range, or only those coprime to \(p\). Set
\[
      H=\min(D,\max(1,D^2/\sqrt m)),\qquad K=\max(1,D/\sqrt m).
\]
When \(H\ge8\), every allowed \(|r|\le H/4\) has probability at least \(c/H\), for example \(c=2^{-21}\). Indeed \(c_0K\le Z(r)/w(r,0)\le4K\) with \(c_0=e^{-\pi^2/8}/8>1/64\). These digit-sum estimates apply to every signed row, including zero. The upper bound uses the Gaussian tail outside the nearest neighbors. The lower bound uses the origin for \(K\le8\) and the interval \(|z|\le K/8\) otherwise. [Row proof, equation (3)](unit-low-row-bounds-and-a-two-draw-factorization.md#uniform-bounds-on-a-signed-row)

Write \(b(r)=w(r,0)^2\). If \(H=D\), the sum of \(b\) over all centered rows is at most \(D\). Otherwise \(H\ge8\) gives \(H=D^2/\sqrt m\); the upper bound \(b(r)\le e^{-2\pi^2r^2/H^2}\) yields a sum at most \(2H\) by integral comparison. Also \(H\le D^2/\sqrt m\) in both cases. At \(|r|\le H/4\) the inequality \(\log\cos t\ge-t^2\) for \(|t|\le\pi/3\) gives \(b(r)\ge e^{-\pi^2/4}>1/16\). Thus a central allowed row has raw mass at least \(c_0^2K^2/16\), and the full row normalizer in either convention is at most \(32K^2 H\). This proves the common lower bound.

## Matching squares on one component and separating them on another

Fix \(A=128\). Trial divide through \(2A\), removing full powers of the found bases. Work on the remaining modulus, again called \(n\), if it has at least two distinct bases. Write \(d\) for its smallest whole prime power. Then \(2A<d\le\sqrt n\). The public menu is all powers of two from \(1\) through \(n^2\), meaning \(2^j\le n^2\). It includes an entry satisfying
\[
             d^4/(2A^2)<m\le d^4/A^2 .
\]
One can take the largest dyadic power at most the right endpoint in the proof. At this entry \(A\le H_d\le\sqrt2 A\), since the width there is \(d^2/\sqrt m<d\). The width is nondecreasing as a function of the whole power, so every other \(D\) has \(H_D\ge A\).

For two independent draws, the rows on \(d\) both have magnitude one with probability at least \((2c/H_d)^2\ge(c/A)^2\). In this event their squares match modulo \(d\). Fix a different \(D=p^e\) and put \(H=H_D\). Require its first row to be a positive unit in \([H/16,H/8]\) and its second to be a positive unit in \([3H/16,H/4]\). Each interval has length \(H/16\ge8\) and contains at least \(H/48\) integers coprime to \(p\): an interval of length \(T\ge8\) contains at least \(T-1\) integers and at most \(T/p+1\) multiples of \(p\). These central unit sites are available in both low conventions. The probability of the two requirements is at least \((c/48)^2\), independently of the event on \(d\).

The two unit rows on \(D\) have different squares. Indeed their representatives \(r,r'\) are positive, distinct and less than \(D/2\). If \(D\mid(r-r')(r+r')\), the odd prime \(p\) cannot divide both factors because \(p\nmid r\). Hence one of \(r\pm r'\) would be divisible by \(D\), contradicting the intervals. On each whole power, squaring the CRT row relation multiplies \(u^2\) by the same unit \(4P^{-4}\) in both draws. Therefore \(d\mid Y-Y'\) while \(D\nmid Y-Y'\) on the joint event. Its probability is at least
\[
                       \gamma=(c/A)^2(c/48)^2>0 ,
\]
an absolute constant. The argument does not rely on distinct squares for unrestricted nonunit rows; it uses the probability of actual unit windows in the unrestricted law.

Draw fresh pairs at the menu entries and accept only verified proper gcds. Each sweep succeeds with probability at least \(\gamma\), so at most \(O(L/\gamma)\) observations are needed in expectation per split. Recurse with trial division and prime-power recognition on the subproblems. The number of verified splits is \(O(\log n)\), and every queried power has \(O(L)\) bits. Conversely the factors give exact square-low draws in polynomial expected bit work by sampling the ordinary local triples, assembling the common low, and squaring it. [Factored local sampler](conditional-and-harmonic-tilts-of-global-replica-lags.md#local-weights-and-monotone-row-envelopes)

The squared-low receiver, width menu and central-unit separation were developed in discussion with ROOT.
