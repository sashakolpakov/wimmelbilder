# Factorization from one-bit square-modulus Kloosterman comparisons

For odd \(n>1\), set \(M=n^2\) and \(e_d(x)=\exp(2\pi i x/d)\). At a unit \(a\bmod M\) consider
\[
 K_M(a)=\sum_{x\in(\mathbb Z/M)^\times}
              e_M\!\left(x+(a/2)^2 x^{-1}\right).
\]
Division by two and inversion are modulo \(M\). A single comparison with **the threshold \(n\)** suffices for a verified factoring reduction. There are effective absolute constants \(\tau,\eta>0\) for which the following promise is enough. For each odd input with \(r=\omega(n)\ge2\), draw \(a\) uniformly from the units. Including any fresh randomness of the answer, require
\[
 \Pr\!\left(
   \left|\log\frac{|K_M(a)|}{n}\right|>\tau\sqrt r
   \ \text{and the bit answers }[\,|K_M(a)|\ge n\,]\text{ incorrectly}
       \right)\le\eta .                                           \tag{1}
\]
Inside the displayed margin either answer is allowed. Persistent errors on a set of units of small constant density are permitted. The condition also holds if the same error guarantee is given outside the narrower fixed multiplicative gap \([e^{-\tau}n,e^\tau n]\). The reduction uses polynomially many calls in expectation and expected polynomial bit work outside the calls. Conversely, supplied factors suffice to give the bit with that fixed gap on every unit in polynomial bit time. If each call on a uniform unit has expected cost \(\exp(O((\log n)^{1/4}(\log\log n)^{3/4}))\), the same expected bound holds for complete factorization. This proof uses the square-modulus stationary formula, moment estimates and Fourier search developed for magnitude readings. [Magnitude reduction and its component estimates](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

## The signed logarithm has substantial correlation with the bit

Use \(M=\prod_{i=1}^r s_i\), \(s_i=p_i^{2e_i}\) for \(p_i^{e_i}\parallel n\), and \(u_i=(M/s_i)^{-1}\bmod s_i\). These quantities are used in the analysis. For unit \(a\) one has
\[
 \frac{K_M(a)}n=\sum_{z^2=1\bmod M}e_M(az)
               =\prod_{i=1}^r 2\cos(2\pi a u_i/s_i).
\]
Indeed expanding the phase at \(x=x_0+nj\) makes the sum over \(j\bmod n\) vanish unless \(x_0^2=(a/2)^2\bmod n\). Each surviving \(x_0\) has a unique lift \(y\) with that squared value modulo \(M\), and the constant phase is \(2y\bmod M\). The two choices per odd prime-power block give the product. Each cosine is nonzero. Extend the signed logarithm to the entire additive group by setting
\[
 c_i(a)=\cos(4\pi a u_i/s_i),\qquad
 f_i(a)=\tfrac12\log(2+2c_i(a)),\qquad S(a)=\sum_i f_i(a).
\]
On units \(S=\log(|K_M|/n)\). Throughout the argument \(\mathbb E\) without a qualifier uses the uniform additive group. The \(f_i\) are independent by the Chinese remainder theorem. They satisfy
\[
 \mathbb E f_i=\frac{\log 2}{s_i},\qquad
 \operatorname{Var}(f_i)\ge1/32,\qquad \mathbb E|f_i|^4\le C .
\]
For the mean use the product of \(|1+e_{s_i}(2x)|\) over \(x\bmod s_i\), equal to 2. For the variance, \(f_i-c_i/4\) is increasing in \(c_i\) and \(\operatorname{Var}(c_i)=1/2\), giving \(\operatorname{Cov}(f_i,c_i)\ge1/8\). For the fourth moment the upper tail ends at \(\log2\). The fraction with \(f_i<-t\) is \(O(e^{-t}+1/s_i)\) by counting grid sites in the two short arcs about the zeros. Since \(|2\cos(2\pi x/s_i)|\ge2/s_i\), the bound is \(O(e^{-t})\) throughout the nonempty range. These estimates are uniform also when \(p_i\) occurs repeatedly.

The total mean is bounded since \(s_i\ge p_i^2\). Independence and the fourth moment expansion for the centered summands give \(\mathbb E S^4\le C_4r^2\), while \(r/32\le\mathbb E S^2\le C_2r\). Hence for an absolute \(b>0\),
\[
            \mathbb E|S|\ \ge\
            \frac{(\mathbb E S^2)^{3/2}}{(\mathbb E S^4)^{1/2}}
                    \ge b\sqrt r.                                 \tag{2}
\]
Trial division first removes primes \(p\le P_0\) for a sufficiently large fixed cutoff to be specified below. On a remaining input \(0\le\mathbb E S\le(\log 2)\sum_{j>P_0} j^{-2}\).

Encode the comparison by \(+1\) for yes and \(-1\) for no. Before every call, take \(\gcd(a,n)\) and immediately return a proper divisor if found. For analysis extend the response on these proper-gcd addresses by the true sign of \(S\), choosing \(+1\) at zero. On multiples of \(n\) the algorithm uses \(+1\) without a call. Let \(G(a)\) be the mean of this extended binary response, so \(|G|\le1\). Outside the margin, the unconditional probability of a wrong sign is at most \(\eta+1/n\). Comparing the correlation with (2), the margin costs at most \(2\tau\sqrt r\), and the errors outside cost at most \(2\sqrt{C_2r(\eta+1/n)}\) by Cauchy–Schwarz. Thus
\[
       \mathbb E[(S-\mathbb E S)G]\ \ge\ \tfrac12 b\sqrt r          \tag{3}
\]
by taking \(\tau,\eta\) sufficiently small and \(P_0\) sufficiently large. Bounded small inputs can also be split directly. This comparison applies to a deterministic answer function as well as to fresh random responses.

## A finite set of frequencies suffices

For a fixed \(B>1\) replace \(f(c)=\tfrac12\log(2+2c)\) by \(f_B(c)=\max(-B,f(c))\), with \(f_B(-1)=-B\). On each block \(\|f_i-f_B(c_i)\|_2\le\sqrt C/B\) by the fourth moment bound. The clipped function is Lipschitz on \([-1,1]\) with constant at most \(e^{2B}\). There is a single real polynomial \(P\) of fixed degree \(D\) approximating it uniformly to \(e^{2B}/\sqrt D\). For example, after mapping \([-1,1]\) to \([0,1]\), its Bernstein polynomial at \(t\) averages the function at \(\operatorname{Bin}(D,t)/D\). The standard deviation at most \(1/(2\sqrt D)\) gives the stated error.

Choose \(B\) and then \(D\) so that the two errors sum to at most \(b/8\). Form the trigonometric polynomial
\[
                     U(a)=\sum_i \{P(c_i(a))-\mathbb E P(c_i)\}.
\]
Subtracting each exact full-grid mean centers that block's residual. The independent residuals are then orthogonal, so \(\|S-\mathbb E S-U\|_2\le b\sqrt r/8\). In particular \(\mathbb E[UG]\ge 3b\sqrt r/8\) and \(\|U\|_2\le C_3\sqrt r\). Neither \(U\) nor its means need to be computed by the algorithm.

Take \(P_0>2D\) in addition to its earlier requirement. The Fourier support of \(U\) is contained in at most \(2Dr\) addresses
\[
        \mathcal H=\{\,2j u_i(M/s_i)\bmod M:1\le i\le r,\
                                               1\le |j|\le D\,\}.
\]
Every such address has gcd \(n/p_i^{e_i}\) with \(n\), a proper factor. With \(\widehat G(t)=\mathbb E_a G(a)e_M(-ta)\), Parseval and Cauchy–Schwarz now give
\[
 \frac{3b}{8}\sqrt r\ \le\ \mathbb E[UG]
    \le \max_{t\in\mathcal H}|\widehat G(t)|\sqrt{2Dr}\,\|U\|_2 .
\]
Thus some factor-revealing address has amplitude at least \(\gamma/\sqrt r\) for an effective absolute \(\gamma>0\).

## Recovery and reverse precision

Use the interval-energy search on \(M\) addresses with threshold \(\theta=\gamma/\sqrt L\), where \(L=\lceil\log_2(2M)\rceil\ge r\). For an interval \(I\), put \(D_I(t)=\sum_{k\in I}e_M(-kt)\). The energy \(\sum_{k\in I}|\widehat G(k)|^2\) is the uniform expectation of \(G(x)G(x-t)\operatorname{Re}D_I(t)\). Draw \(x\) uniformly, and importance-sample \(t\) by giving equal mass to zero and to each nonempty dyadic bin of \(\min(t,M-t)\). Within a bin use the uniform distribution. For the resulting \(\nu\), \(|D_I(t)|/(M\nu(t))=O(L)\) including at zero. Two independent bit calls, also when their addresses coincide, therefore give a bounded unbiased energy estimate after multiplying their signs by \(\operatorname{Re}D_I(t)/(M\nu(t))\). Both addresses have uniform marginal law before the gcd test.

One polynomial-size bank of independent pairs gives simultaneous additive error at most \(\theta^2/8\) on all fewer than \(2M\) nodes of a binary interval tree with probability at least \(3/4\), by Hoeffding and a union bound. Reserve part of this tolerance for numerical evaluation of the geometric sum as in the magnitude reduction. Keep children with estimated energy at least \(\theta^2/2\). All ancestors of the useful frequency survive. On this event each retained node has energy at least \(3\theta^2/8\), so each level has at most \(8/(3\theta^2)\) retained nodes since \(\|G\|_2\le1\). Enforce a rounded-up cap even on bad banks, test all retained singleton addresses by gcd, and repeat after a miss. The actual search either follows the extended-response experiment or obtains an earlier verified factor. Each independent round succeeds with probability at least \(3/4\). The bank can be generated in advance to charge the cost of each call under the stipulated uniform-unit input law. Primality, perfect-power preprocessing, removal of powers of two, and recursive verified splits give full Las Vegas factorization. [Interval estimator, bit guards and average-cost accounting](factorization-from-magnitudes-of-square-modulus-kloosterman-sums.md)

Conversely, given the factors of \(n\), evaluate the CRT cosine product in logarithmic form. The local lower bound \(2/s_i\) allows additive error below \(\tau/4\) in the **sum of logarithms** using \(O(\log n+\log L+\log(1/\tau))\) working bits per block, with absolute constant guard factors. The sign of that approximation is correct whenever \(|K_M(a)|\) lies outside \([e^{-\tau}n,e^\tau n]\). This supplies the fixed-gap comparison on every unit and hence satisfies (1). Exact decisions at a tie or arbitrarily close to the threshold are unnecessary for this equivalence.

## An inverse-polynomial correlation on uniform units suffices

Let \(0<\varepsilon\le1\) be supplied. For every input at which calls are made, it suffices that the binary reply \(Y\in\{-1,1\}\) satisfy
\[
               \mathbb E_{\rm unit}[Y S]\ \ge\ \varepsilon\sqrt r.   \tag{4}
\]
The expectation includes fresh reply randomness. The expected call count and overhead are polynomial in \(L,1/\varepsilon\) and the encoding length of \(\varepsilon\). A reciprocal polynomial in \(L\) suffices for polynomial overhead. At the factoring target, the same transfer holds even for \(1/\varepsilon\le L_n[1/4,O(1)]\), since every additional cost above the calls is polynomial in \(L,1/\varepsilon\) and the number of calls obeys the same bound. Doubling permutes the unit residues of each odd prime power, so the identity \(|2\cos t|=|\sin(2t)/\sin t|\) gives local product one and \(\mathbb E_{\rm unit}S=0\). Condition (4) measures signed prediction advantage weighted by \(|S|\). Its left side is exactly \(\mathbb E_{\rm unit}[|S|(2\mathbf1_{\{Y=\operatorname{sgn} S\}}-1)]\), for either convention at zero. An unweighted success rate gives equal credit to answers arbitrarily near the threshold and to those far from it. The reduction here assumes the weighted bound.

Integrating the exponential lower-tail estimate above gives
\[
 \|f_i-f_B(c_i)\|_2^2
   =\int_0^\infty 2t\,\Pr(f_i<-B-t)\,dt\le C e^{-B}.
\]
Choose \(B=C_0+2\log(1/\varepsilon)\) with \(C_0\) large enough to make the local \(L^2\) error at most \(\varepsilon/16\). A Bernstein polynomial of degree \(D=\lceil(16e^{2B}/\varepsilon)^2\rceil=O(\varepsilon^{-10})\) then makes the uniform error at most \(\varepsilon/16\). Integer upper bounds obtained from these estimates suffice. After centering each block as above, the polynomial \(U\) satisfies \(\|S-\mathbb E S-U\|_2\le\varepsilon\sqrt r/8\) and \(\|U\|_2\le C_3\sqrt r\).

Before calls, test primes through \(P_0=C_1(L^2+D+1/\varepsilon)\), rounding upwards, with \(C_1\) a sufficiently large absolute constant. A proper divisor found here gives the split directly. Otherwise, on the remaining composite input the full-grid unit density is at least \(1-\sum_i1/p_i\ge1-r/P_0\ge3/4\). For the analysis give proper-gcd addresses the true sign as before, making their contribution to \(\mathbb E[SG]\) nonnegative. Multiples of \(n\) contribute at worst \(-\sqrt{C_2r/n}\), since their full-grid density is \(1/n\). Also \(|\mathbb E S|\le(\log2)\sum_{j>P_0} j^{-2}=O(1/P_0)\). Because \(n>P_0^2\) here, the two losses together are at most \(\varepsilon\sqrt r/4\). It follows from (4) that \(\mathbb E[(S-\mathbb E S)G]\ge\varepsilon\sqrt r/2\) and hence \(\mathbb E[UG]\ge3\varepsilon\sqrt r/8\).

All the at most \(2Dr\) Fourier addresses of \(U\) still give proper gcds since \(P_0>2D\). The preceding Parseval bound yields an address with \(|\widehat G|\ge c\varepsilon/\sqrt{Dr}\) for an absolute \(c>0\). Using the threshold \(c\varepsilon/\sqrt{DL}\) in the same capped interval-energy search proves the claimed costs. Neither trial division nor any oracle query requires the value of \(r\).
