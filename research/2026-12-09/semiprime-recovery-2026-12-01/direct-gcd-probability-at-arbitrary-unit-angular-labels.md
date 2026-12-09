# Direct gcd probability at arbitrary unit angular labels

Let \(N\ge3\) be composite, \(H\ge1\) an integer height, and \(k\ne0\) an integer with \((k,N)=1\). Set
\[
 K=|k|,\qquad m=|N-k|,\qquad
 b=2+\lceil\log_2(2NHm(1+K))\rceil .
\]
In particular \(m>0\). For a draw from the exact spatial conditional law at angular label \(k\), every prime \(p\mid N\) satisfies
\[
 \Pr_{H,k}(p\mid h)\ll
 \begin{cases}
    \min(1,b^2/p),&K\le H/2,\\
    \min(1,b^5/p),&K>H/2 .
 \end{cases}                                                     \tag{1}
\]
The constants are absolute. The height and the angular label can be chosen separately on each input. The earlier direct-gcd estimate gives \(O(1/H)\) on balanced semiprimes at their matched height in the range \(1+K/H\le H/10^7\). The argument here keeps the divisor branches at arbitrary heights and uses the prime count away from sine zeros for large \(K/H\). [Earlier matched-height bound](staged-angular-masks-and-spatial-factor-recovery.md) · [High-frequency prime count and normalization](high-angular-spatial-refresh-from-factored-offsets.md)

## Divisor branches

Write \(W(x)=(x^{-1/2}+x^{1/2})e^{-\pi(x+1/x)}\) and \(\operatorname{sinc}(t)=\sin(\pi t)/(\pi t)\), continued by \(1\) at zero. The unnormalized row weight is \(H^{-2}W(h/H)^2c_h(m)^2\operatorname{sinc}^2(k/h)\), where \(c_h\) is the Ramanujan sum. Use its positive expansion over \(h=aj,\ a\mid m\), and put \(v=a/H\). The individual weights are
\[
 z(a,j)=v^2\mu(j)^2\rho_a(j)W(vj)^2\operatorname{sinc}^2(k/(aj)),
 \qquad
 \rho_a(j)=\prod_{\substack{\ell\mid a,\ \ell\ {\rm prime}\\\ell\nmid j}}(1-2/\ell).
\]
They sum to the row weight over all representations of \(h\). Since \(p\mid N\) and \((k,N)=1\), we have \(p\nmid m\). Thus in *every* branch \(p\mid h\) holds exactly when \(p\mid j\). Also \(0\le \mu(j)^2\rho_a(j)\le1\). The \(i\)-th distinct odd prime is at least \(i+2\). Whenever the prime 2 is absent, the product over \(t\) odd primes is thus at least \(2/((t+1)(t+2))\gg b^{-2}\), since \(t\le\log_2(2m)\). [Positive expansion and branch estimates](spatial-fourier-sampling-from-a-factored-angular-offset.md)

## Central labels

Assume \(K\le H/2\). For \(v\le2\) set \(J=\lceil1/v\rceil\). There are \(\gg J\) even squarefree \(j\) in \([J,16J]\). Indeed for \(j=2u\) there are at least \(15J/4-1\) odd candidates for \(u\) in \([J/2,8J]\), and at most \(8J\sum_{i\ge1}(2i+1)^{-2}\le2J\) have an odd prime square divisor. In this range \(1\le vj\le48\), so \(W(vj)^2\) has a positive absolute lower bound. Also \(K/(aj)\le1/2\), hence the squared sinc is at least \(4/\pi^2\). The prime 2 is absent from \(\rho_a(j)\), giving \(\sum_j z(a,j)\gg v^2J/b^2\gg v/b^2\). In the numerator the squared sinc is at most one. The elementary bound \(W(x)^2\ll e^{-x}\) gives
\[
               \sum_{p\mid j} z(a,j)
               \ll v^2\sum_{l\ge1}e^{-vpl}\le v/p .
\]
The last inequality uses \(e^{vp}-1\ge vp\).

For \(v>2\), use \(j_0=1\) when \(a\) is odd and \(j_0=2\) when \(a\) is even. Then \(j_0\) is squarefree, the product has no factor at 2, and \(K/(aj_0)\le1/(2vj_0)<1/4\). Since \(W(x)^2=(x+2+1/x)e^{-2\pi(x+1/x)}\asymp x e^{-2\pi x}\) for \(x\ge2\), this one term gives \(\sum_jz(a,j)\gg v^3e^{-2\pi vj_0}/b^2\). The numerator is at most \(C v^3p\,e^{-2\pi vp}/(1-e^{-2\pi vp})^2\), by summing the geometric derivative on \(j=pl\). For \(p\ge3\), the resulting branch ratio is \(O(b^2/p)\), since \(p^2e^{-4\pi(p-2)}\) is bounded. For \(p=2\) the probability bound by one suffices. Summing the branch inequalities proves the first line of (1).

## High labels

Assume \(K>H/2\). Rescale all weights by \((K/H)^2\), leaving the conditional law unchanged. With \(x=vj\) the new weight and total are
\[
 z_*(a,j)=\frac{v^2}{\pi^2}\mu(j)^2\rho_a(j)\,x^2W(x)^2
                \sin^2(\pi K/(aj)),\qquad Z_*=\sum_{a\mid m,j\ge1}z_*(a,j).
\]
For \(1/v\ge b^2\), the fixed-label prime count gives \(\sum_j z_*(a,j)\gg v/b^5\). It counts \(j=2\ell\) with \(1/v<\ell\le2/v\) prime and \(\|K/(2a\ell)\|\ge1/(100b)\). For those rows \(2<x\le4\) and \(\rho_a(j)\gg b^{-2}\). The estimate already charges the squared sine and the logarithmic prime density. Since \(x^2 W(x)^2\ll e^{-x}\), the branch hit mass again is \(O(v^2\sum_{l\ge1}e^{-vpl})=O(v/p)\). These branches together contribute at most \(O(b^5/p)\) of the total probability. [Proof of the prime count](high-angular-spatial-refresh-from-factored-offsets.md)

The global lower bound \(Z_*\ge e^{-C_0 b^2}\) applies even when \(H<b^2\). In detail, let \(R=\max(H,b^2)\). For sufficiently large \(b\) a prime \(R<r\le2R\) does not divide \(K\), since the sum of the prime logarithms in the interval is \(\gg R\), whereas \(\log K\le b\). Here \(|c_r(m)|\ge1\) and \(|\sin(\pi K/r)|\ge2/r\). The rescaled \(r\)-row therefore has mass at least \(4W(r/H)^2/(\pi^2 H^4)\), which suffices because \(1\le r/H\le2b^2\) and \(\log H\le b\). For the finitely many smaller \(b\), any prime \(r>K\) gives positive total mass, so an absolute change to \(C_0\) covers them.

It remains to sum over \(v>b^{-2}\). If \(p>C_1b^4\) for a sufficiently large absolute \(C_1\), then \(pv>1\). The hit mass in such a branch is \(O(v^2e^{-pv})=O(e^{-pv/2})\). There are at most \(m\) divisors, and \(\log m\le b\). Dividing their total hit mass by the preceding lower bound thus gives
\[
     O\!\left(\exp\{C_0 b^2+b-p/(2b^2)\}\right)
         \ll e^{-p/(4b^2)}\ll b^2/p .
\]
For \(p\le C_1b^4\) the trivial bound by one is already \(O(b^5/p)\). This proves (1), including heights much larger or smaller than \(p\).

## Several draws and the readout

Suppose the \(i\)-th height and unit label are chosen using the full earlier history and the fresh row has the stated conditional law given that history. If \(b_i\le B\) and the expected number of draws is at most \(R_0\), then the probability of any proper row gcd is bounded by
\[
     \min\!\left(1,\ C R_0 B^5\sum_{p\mid N,\ p\ {\rm prime}}\frac1p\right).
\]
Indeed the decision to take each draw is known before that draw. Apply (1) conditional on reaching it and sum its hit probability. A gcd equal to \(N\) is included in the upper count and yields no proper split. For approximate draws with conditional total variation errors \(\epsilon_i\), add \(\mathbb E\sum_{i\ {\rm reached}}\epsilon_i\) before taking the minimum. The exact-law assertion takes all \(\epsilon_i=0\).

On balanced semiprimes, \(B,R_0\le L_N[1/4,O(1)]\) give probability at most \(N^{-1/2+o(1)}\) for any direct proper row gcd. Here \(B\) bounds the **bit lengths** of the heights and labels, allowing their numerical values to be much larger. This is a statement about the conditional distributions and requires no supplied factorization of \(m\). The case \(k=0\) has a different spatial law. A nonunit \(k\) can itself give a proper gcd, and operations combining several records have their own success probabilities.
