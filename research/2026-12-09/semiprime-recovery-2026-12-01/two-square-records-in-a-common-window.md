# Drawing two square records in a common random window

Let \(N=pq\) with \(p<q<2p\) distinct odd primes, \(A=2\lceil\sqrt N\rceil<N/2\), and \(R(x)=\#\{s\bmod N:s^2=x\}\). A classical polynomial-work procedure can return a proper factor or two distinct offsets and square roots at those offsets of the same window. Its reference law for the window start is within \(O(A^{-1/2})\) in total variation of uniform. This gives two records on one start without a search through \(\sqrt N\) integers. The size of the resulting factor harmonic can be computed exactly.

## Joint law and generation

Use the convention that a root \(s\) at offset \(i\) in the window starting at \(r\) satisfies \(s^2=r+i\bmod N\), where \(0\le i<A\). Define
\[
 Z_r=\sum_i R(r+i),\qquad D_r=\sum_{i\ne j}R(r+i)R(r+j).
\]
The reference law is uniform on ordered tuples \((r,i,j,s,t)\) with \(i\ne j,\ s^2=r+i,\ t^2=r+j\). Its start law is proportional to \(D_r\). Conditional on the start, it draws two uniform root records subject to their offsets differing.

Propose \(i,j\) uniformly with \(i\ne j\) and set \(h=j-i\). If \(h\) has a proper gcd with \(N\), return the factor. Otherwise require two fair bits to both equal one and independently test a uniform residue for coprimality. Reject the proposal unless both tests pass. On acceptance draw a fresh uniform unit \(u\) by rejection and put
\[
       s=(h/u-u)/2,\qquad t=(h/u+u)/2,\qquad r=s^2-i\bmod N.
\]
The denominators are units and \(t^2-s^2=h\). For a unit \(h\) there are \(\varphi(N)\) possible pairs \((s,t)\), parametrized bijectively by \(u=t-s\). The acceptance probability for this \(h\) is \(\varphi(N)/(4N)\).

For an exact coupling on a factoring branch, continue after finding a factor, accepting that proposal with probability \(T_h/(4N)\), where \(T_h\) counts the pairs \((s,t)\). Sample a uniform such pair by the Chinese remainder theorem. Locally the number of ordered \((u,v)\) with \(uv=h\) is \(\ell-1\) at a unit and \(2\ell-1\) at zero, using the two coordinate axes with their common point counted once. Thus
\[
 T_h=N\rho(h),\qquad \rho(h)=
 (1-1/p+\mathbf1_{p\mid h})(1-1/q+\mathbf1_{q\mid h}).
\]
Each tuple has the same proposal times acceptance probability. The probability of completing a shadow round is bounded below by \(\varphi(N)/(4N)\), uniformly positive. The actual worker can stop immediately upon finding a factor. Its no-factor conditional law need not coincide with the full reference. The conic parametrization at a prescribed gap was previously available. [Fixed-gap source](paired-conic-measurements-and-factor-frequencies.md)

## Start bias and signal strength

Under a uniform start, \(\mathbb E Z_r=A\) and \(\mathbb E R(r+i)R(r+j)=\rho(j-i)\) even at equality. For the variance, \(\rho(0)\le4\), and \(\rho(h)\le1\) at unit gaps. At a nonzero nonunit gap \(|h|<A\), \(\rho(h)<2\). There are at most \(4A/p\le16\) such signed gaps, each with at most \(A\) ordered offsets. Thus \(\mathrm{Var}(Z_r)\le19A\). Also \(0\le Z_r^2-D_r\le4Z_r\). By Cauchy–Schwarz,
\[
 \mathbb E|Z_r^2-A^2|\le
  \sqrt{\mathrm{Var}(Z_r)\, \mathbb E(Z_r+A)^2}=O(A^{3/2}).
\]
Consequently \(\mathbb E D_r=A^2+O(A^{3/2})\), and the total variation of the start from uniform is \(\tfrac12\mathbb E|D_r/\mathbb E D_r-1|=O(A^{-1/2})\). The joint law is also within \(O(A^{-1/2})\) of the experiment drawing a uniform start followed by two independent uniform root records there. To see this, outside a set of uniform-start probability \(O(1/A)\) we have \(Z_r\ge A/2\), and the chance of coincident offsets on such a start is at most \(4/Z_r\). Assign an arbitrary dummy outcome on empty starts in this comparison.

For one generated pair, the bounded complex reading \(e^{2\pi i k(j-i)/N}\) has exact reference mean
\[
     \sum_{0<|h|<A}\frac{(A-|h|)\rho(h)}{\mathbb E D_r}\,
                   e^{2\pi i kh/N}.
\]
In particular its coefficient at \(p\) is \(\Theta(1/A)\), since \(2p\le A\le4p\). The total probability of seeing a nonunit gap is \(O(1/A)\). The procedure can generate a fresh start and a pair in expected polynomial work. Repeating it at a requested *previous* start would require a further acquisition result. A bounded reading of window intensity at constant Fourier accuracy also requires controlling its normalization and fluctuations. [A sufficient intensity measurement](factor-harmonics-at-every-window-start.md)
