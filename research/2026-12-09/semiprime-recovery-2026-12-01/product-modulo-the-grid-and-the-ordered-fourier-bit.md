# Testing rectangular gates for the next ordered Fourier bit

Let \(N=pq\) with distinct odd primes, and let \(W\) be the power of two with \(p<W<2p\). Write \(n=[N]_W\). A uniform \(j\in\{1,\ldots,p-1\}\) gives the coarse address \(Y=\lfloor Wj/p\rfloor\) and the half-bin bit \(b=\lfloor 2Wj/p\rfloor-2Y\). Consider any two cyclic intervals \(I,J\subseteq\mathbb Z/W\) and the gate
\[
         B(Y)=1_I(Y)\,1_J([nY]_W).
\]
The endpoints can be chosen after seeing the full input. The test below uses \(N,W\) and the requested advantage \(\gamma\) alone. It returns a verified factor whenever either orientation of this gate predicts \(b\) with advantage at least \(\gamma\). This includes aligned dyadic rectangles.

### The correlation convention

Put \(m=(p-1)/2\). Let \(\phi\) be \(+1\) on \(1,\ldots,m\), \(-1\) on \(m+1,\ldots,2m\) and zero elsewhere on the grid. Then \(\Phi_p(Y)=\phi([-pY]_W)\) gives \((-1)^b\) at each occupied address and zero at every empty address. Each occupied address occurs once, and each sign occurs \(m\) times. The two signed predictions are \(\pm(2B-1)\). Their better success probability on occupied addresses is exactly \(1/2+|\sum_Y B(Y)\Phi_p(Y)|/(p-1)\). Thus advantage \(\gamma\) implies
\[
          \left|\mathbb E_{Y\bmod W} B(Y)\Phi_p(Y)\right|
                  \ge \gamma(p-1)/W\ge\gamma/2 .
\]
The last bound uses \(W\le2(p-1)\). The earlier weak-prediction reduction handles a general score callable at requested addresses. Here the interval structure yields a direct test without score queries. [Weak prediction of the ordered Fourier bit](weak-prediction-of-the-next-ordered-fourier-bit.md)

### A short congruence independent of the endpoints

For \(0<\gamma\le1/2\), take natural logarithms and set
\[
 H=\left\lceil128(1+\log(1/\gamma))/\gamma\right\rceil,\qquad
 K=\left\lceil4(2+\log H)^2/\gamma\right\rceil .
\]
An advantage of at least \(\gamma\) forces integers \(a,b_1,k\) with
\[
 |a|,|b_1|<H,\qquad 0<|k|\le\min(K,W/2),\qquad
                        a+b_1 n\equiv-kp\pmod W.                  \tag{1}
\]
When \(H>W/2\), one can simply scan all \(W<2H\) possible residues. In that case (1) also holds with \(b_1=0,\ k=1\) and \(a\) a least-absolute representative of \(-p\).

Suppose \(H\le W/2\), write \(e_W(x)=\exp(2\pi i x/W)\), and smooth each interval by convolution against the probability weights
\[
     F_H(x)=\frac{1}{WH}\left|\sum_{i=0}^{H-1}e_W(ix)\right|^2 .
\]
They sum to one by orthogonality. The smoothed indicators take values in \([0,1]\). At \(d=\|x\|_W>0\) the finite geometric sum gives \(F_H(x)\le\min(H/W,W/(4Hd^2))\). Translating a cyclic interval by \(x\) changes its indicator on at most \(2d\) grid points, also at the wraparound. Consequently its normalized \(L^1\) smoothing error is at most
\[
  \sum_{1\le d\le W/2}\frac{4d}{W}\min\!\left(\frac HW,\frac{W}{4Hd^2}\right)
       \le \frac{4+\log H}{H}.
\]
Indeed the contribution from \(d\le W/H\) is at most \(2/H+2/W\), and the remaining harmonic tail is at most \((1+\log H)/H\). Since \(n\) is a unit modulo \(W\), both \(Y\) and \(nY\) are uniform in the correlation with zero extension. Replacing both indicators changes that correlation by at most \(2(4+\log H)/H\le\gamma/4\). For the displayed choice of \(H\), the last inequality follows from \(\log H\le\log129+2\log(1/\gamma)\).

Use normalized Fourier coefficients. Expanding \(F_H\) shows that smoothing keeps the frequencies \(\|a\|_W<H\) with multiplier \(1-\|a\|_W/H\) and eliminates all others. The unsmoothed interval has constant coefficient at most one and nonconstant coefficients bounded by \(1/(2\|a\|_W)\). Thus each smoothed interval has coefficient absolute sum at most \(2+\log H\). The product has terms at \(a+b_1n\), and its correlation still has magnitude at least \(\gamma/4\). Some such term must therefore see a coefficient of \(\Phi_p\) of magnitude at least \(\gamma/[4(2+\log H)^2]\). The coefficient at zero vanishes. At frequency \(v\), its magnitude is \(|\widehat\phi(-vp^{-1})|\). Subtracting the two interval sums that define \(\widehat\phi\) bounds this magnitude by \(1/\|vp^{-1}\|_W\) when \(v\ne0\). Taking the signed representative \(k\) proves (1), with the same conclusion if the correlation uses the opposite Fourier sign.

### Testing and coverage

Enumerate the triples in (1). For each, solve \(kx\equiv-(a+b_1n)\bmod W\) and test the gcd with \(N\) of every ordinary residue \(0\le x<W\) obtained. Only verified proper divisors are returned. The true residue is \(p\) itself. At one \(n\) the number of residues tried, counting duplicates, is \(O(H^2K(1+\log K))\) because
\[
       \sum_{1\le k\le K}\gcd(k,W)\le K(1+\lfloor\log_2 K\rfloor).
\]
At each valuation \(j\) there are at most \(K/2^j\) integers and each contributes at most \(2^j\). Enumeration, congruence solving, and verification take polynomial bit work in \(\log N\) and \(1/\gamma\), including a sweep of the dyadic widths if the good width is unknown. The search may also find a factor on inputs for which the proposed gate has small advantage.

For balanced pairs \(p/2<q<2p\), each \(n,p\) permits at most two positive \(q<2W\), since \(q\equiv np^{-1}\bmod W\). Summing over odd \(n\) bounds the number of ordered pairs at this width that admit **any** qualifying rectangle by \(O(WH^2K(1+\log K))\). There are \(\gg W^2/(\log W)^2\) distinct ordered prime pairs just with both primes in \((W/2,W)\), by the prime number theorem. In particular for \(\gamma^{-1}=W^{o(1)}\) the qualifying fraction among balanced pairs is at most \(W^{-1+o(1)}\). This count already allows the two intervals to vary independently from one input to the next.

A restricted positive example is \(q\equiv1\bmod W\). Then \([nY]_W=[-r]_W\) with \(r=[-pY]_W\). Taking \(I\) to be the full grid and \(J=[3W/4,W)\) selects exactly \(1\le r\le W/4\), where every occupied sign is positive. The signed gate has advantage \(W/[4(p-1)]\). This class also has a direct gcd test against the possible partners \(1\bmod W\) in the balanced range.

For comparison, consider an arbitrary fixed table \(F_W(Y,[nY]_W)\) with scores in \([-1,1]\). For each fixed odd \(n\) its restriction is a single score independent of the factorization. The previous fixed-subspace bound limits its qualifying periods to \(O((1+\log W)^2/\gamma^2)\) at that \(n\), giving \(O(W(1+\log W)^2/\gamma^2)\) ordered balanced pairs for the entire table. At odd \(Y\) the two coordinates determine \(n\) exactly, so scores belonging to different \(n\)'s can indeed be different. The table bound requires the table to be fixed across inputs. The congruence in (1) allows full input dependence in the rectangle endpoints.
