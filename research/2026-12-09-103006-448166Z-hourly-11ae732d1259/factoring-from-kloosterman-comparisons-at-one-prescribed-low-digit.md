# Factoring from Kloosterman comparisons at one prescribed low digit

Let \(n>1\) be odd, \(r=\omega(n)\ge2\), \(L=\lceil\log_2(2n)\rceil\), and \(M=n^2\). Fix **any** unit \(a_0\bmod n\), including \(a_0=1\), using its least nonnegative representative. For \(j\bmod n\) query the comparison \([\,|K_M(a_0+nj)|\ge n\,]\), where
\[
 K_M(a)=\sum_{x\in(\mathbb Z/M)^\times}
        \exp\!\left(\frac{2\pi i}{M}\bigl(x+(a/2)^2x^{-1}\bigr)\right).
\]
Fractions in the phase are modular. Every query has first Kloosterman argument one. For \(a_0=1\) the second argument ranges along the affine progression \((1+2nj)/4\bmod n^2\).

Write \(S(j)=\log(|K_M(a_0+nj)|/n)\) and encode a reply as \(Y\in\{-1,1\}\), positive for YES. All expectations below take \(j\) uniform on \(\mathbb Z/n\) at the **prescribed** \(a_0\), including any fresh independent randomness in the reply. Either of the following promises suffices for a verified split.

* For effective absolute \(\tau,\eta>0\), the probability of an incorrect comparison with \(|S(j)|>\tau\sqrt r\) is at most \(\eta\).
* For supplied \(0<\varepsilon\le1\), \(\big|\mathbb E[Y S(j)]\big|\ge\varepsilon\sqrt r\).

The expected call count and the expected overhead are polynomial in \(L\) for the first promise and in \(L,1/\varepsilon\) for the second, also charging the encoding of \(\varepsilon\). Neither the prime factors nor \(r\) are inputs to the splitter. The full-grid one-bit theorem uses a guarantee on uniform units modulo \(n^2\). A single fixed low digit has conditional weight \(1/\varphi(n)\) in that distribution, so a full-grid exceptional set may include this entire fiber. Here both the accuracy and the average cost of the calls are specified on the fiber. [Full-grid one-bit reduction and Fourier energy search](one-bit-square-modulus-kloosterman-comparisons-and-factorization.md)

## Local distributions and conditional means

For analysis write \(n=\prod_i d_i\), with \(d_i=p_i^{e_i}\) its exact prime-power components. Put \(s_i=d_i^2\), \(u_i=(M/s_i)^{-1}\bmod s_i\), \(t_i=2u_i(n/d_i)^2\bmod n\). The square-modulus stationary formula and CRT give
\[
 S(j)=\sum_i f_i(j),\qquad
 c_i(j)=\cos(4\pi a_0 u_i/s_i+2\pi t_i j/n),\qquad
 f_i(j)=\tfrac12\log(2+2c_i(j)).
\]
Indeed \(K_M(a)/n\) is the product of \(2\cos(2\pi a u_i/s_i)\). The varying parts of the angles in turns are \(j(n/d_i)u_i/d_i\), independent uniform translated \(d_i\)-point grids by CRT. Since \(s_i\) is odd the factors never vanish. [Stationary formula at prime powers and composite squares](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

On each translated grid, \(\mathbb E c_i=0,\ \mathbb E c_i^2=1/2\), since \(d_i\ge3\) is odd and \(2(n/d_i)u_i\) is a unit modulo \(d_i\). The function \(\tfrac12\log(2+2c)-c/4\) is increasing for \(-1<c\le1\). Pairing independent copies shows its covariance with \(c\) is nonnegative, so \(\operatorname{Cov}(f_i,c_i)\ge1/8\) and \(\operatorname{Var}(f_i)\ge1/32\). For \(x\ge0\), counting the grid points on the two arcs around the cosine zeros gives
\[
       \Pr(f_i<-x)\le C(e^{-x}+1/d_i).
\]
The smallest absolute doubled cosine on the full \(s_i\)-grid is at least \(2/s_i\). Thus on the nonempty range \(1/d_i\le e^{-x/2}\), giving an exponential tail and \(\mathbb E |f_i|^4\le C'\) uniformly.

Let \(\mu_i=\mathbb E f_i,\ \mu=\sum_i\mu_i\). The odd-grid product \(\prod_{v\bmod d}(1+w e^{2\pi i v/d})=1+w^d\) yields
\[
 \mu_i=d_i^{-1}\log|2\cos(2\pi a_0u_i/d_i)|,\qquad
 |\mu|\le \sqrt r\left(\sum_{d>P_0}\frac{(\log d)^2}{d^2}\right)^{1/2}
       \ll \sqrt r\,\frac{\log(2P_0)}{\sqrt{P_0}}
                                                               \tag{1}
\]
when the smallest prime exceeds \(P_0\ge2\). Here \(|\mu_i|\le(\log d_i)/d_i\), and the integers \(d_i\) are distinct. In particular \(|\mu|\ll\sqrt r\) without any growing cutoff. The conditional mean may have either sign. [The exact mean on every low digit](square-modulus-kloosterman-thresholds-averaged-over-the-high-digit.md)

Independence and the centered fourth-moment expansion give \(\mathbb E(S-\mu)^4\ll r^2\). Together with (1) and the variance bounds this gives \(\mathbb E S^4\ll r^2,\ r/32\le\mathbb E S^2\ll r\). Interpolation yields \(\mathbb E|S|\ge(\mathbb E S^2)^{3/2}/(\mathbb E S^4)^{1/2}\ge b\sqrt r\) for an absolute \(b>0\). Under the comparison promise, the loss in \(\mathbb E[YS]\) relative to \(\mathbb E|S|\) inside the margin is at most \(2\tau\sqrt r\). Errors outside cost at most \(2\sqrt{\eta\,\mathbb E S^2}\). Taking \(\tau,\eta\) sufficiently small yields the second promise with a fixed positive \(\varepsilon\).

## A factor frequency on the high digit

Set \(B=C+2\log(1/\varepsilon)\), and clip \(f(c)=\tfrac12\log(2+2c)\) from below at \(-B\), extending the clipped function to \(c=-1\). Integration of the grid tail up to \(2\log d_i\) gives
\[
 \|f_i-\max(f_i,-B)\|_2^2
       \le C'\left(e^{-B}+\frac{(\log d_i)^2}{d_i}\right).            \tag{2}
\]
The clipped function has Lipschitz constant at most \(e^{2B}\). Its degree-\(D\) Bernstein polynomial \(P\), after scaling \([-1,1]\) to \([0,1]\), has uniform error at most \(e^{2B}/\sqrt D\), by the variance bound for the binomial average defining that polynomial. Choose \(D=\lceil C_1e^{4B}/\varepsilon^2\rceil=O(\varepsilon^{-10})\). Test primes through \(P_0=C_2(D+1)>2D\) before making any calls. On a hit return a verified factor. On a miss, (1) gives \(|\mu|\le\varepsilon\sqrt r/4\). Moreover (2) and Bernstein approximation give \(\|f_i-P(c_i)\|_2\le\varepsilon/8\). Absolute constants \(C,C_1,C_2\) suffice in these choices since \(\log(2P_0)/\sqrt{P_0}=O(\varepsilon^5\log(2/\varepsilon))\) with an arbitrarily small prefactor on increasing \(C_2\). Integer upper cutoffs of order \(\varepsilon^{-10}\) implement the trial division.

Write \(G(j)=\mathbb E[Y\mid j]\), and center each polynomial block at its exact fiber mean to form \(U=\sum_i(P(c_i)-\mathbb E P(c_i))\). Independence gives
\[
    \|S-\mu-U\|_2\le\varepsilon\sqrt r/8,\qquad
    \|U\|_2\ll\sqrt r,\qquad |\mathbb E[UG]|\ge\varepsilon\sqrt r/2.
\]
The last inequality uses \(|G|\le1\) and the weighted promise. The polynomial and its means are used only to prove a frequency exists. Translation of a local angle changes the phases of its Fourier coefficients, preserving their addresses. On \(\mathbb Z/n\), the centered \(U\) is supported in at most \(2Dr\) frequencies \(h t_i\), \(1\le|h|\le D\). Each has gcd \(n/d_i\) with \(n\), since \(p_i>P_0\), \(u_i(n/d_i)\) is a unit modulo \(d_i\), and \(n/d_i\) is coprime to \(d_i\). Parseval and Cauchy–Schwarz imply
\[
    \max_{i,h}|\widehat G(h t_i)|\ge c\varepsilon/\sqrt{Dr}.
\]
All such gcds give verified proper splits when \(r\ge2\).

## Query distribution, precision and recursion

Apply the one-bit paper's capped interval-energy search on \(\mathbb Z/n\) with amplitude threshold \(c\varepsilon/\sqrt{D L}\). Its independent records use \(j\) uniform and \(t\) sampled from dyadic signed distance bins, including zero. Both \(j\) and \(j-t\bmod n\) are marginally uniform. At each address \(x\) call the comparison at \(a_0+n(x\bmod n)\). Both calls are uniform on the prescribed fiber and all their parameters are units. Independent reply coins, also for coincident addresses, estimate the correlations of \(G\). For each interval \(I\) the Dirichlet kernel satisfies \(|D_I(t)|/(n\nu(t))=O(L)\) for the bin proposal \(\nu\). One polynomial-size bank controls all nodes to the squared-threshold accuracy by Hoeffding's inequality and a union bound. Parseval bounds the number of retained intervals per level, and the search enforces that cap on every round. With constant probability the singleton of a useful frequency survives. Taking gcds of the reported addresses with \(n\) and repeating independently on a miss yields the stated expected bounds. The entire bank can be generated before testing any address, so its cost is charged under the stipulated per-fiber average even when a verified split ends the implementation early.

Primality testing, removal of powers of two and exact perfect-power preprocessing reduce full factorization to recursive verified splits. At every recursive odd composite \(d\) requiring calls the scalar procedure uses modulus \(d^2\) and must meet its accuracy and average-cost promises on the chosen fiber modulo \(d\). The constant choice \(a_0(d)=1\) works throughout without any low-digit search. A promise supplied only at the initial input gives its split. Given the factors, the CRT cosine product itself supplies a fixed-gap comparison at every unit. The local \(2/s_i\) lower bound permits absolute log-sum error less than \(\tau/2\) with \(O(L+\log r+\log(1/\tau))\) bits per local cosine up to an absolute constant factor.

For a uniform expected scalar cost on these fibers of \(\exp(O((\log d)^{1/4}(\log\log d)^{3/4}))\), the same bound at the initial \(n\) holds for full factorization under the first promise. It also holds under the weighted promise when \(1/\varepsilon\) is at most that scale and the written precision parameters are charged. The density of YES answers averaged over \(j\) and the correlation of a reply at its supplied \(j\) are distinct quantities in these contracts.
