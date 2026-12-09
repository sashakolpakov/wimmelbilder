# Fourier prefix masses for binary masks with perturbed dyadic dilations

Let \(M=2^t\), let \(N\ge3\) be odd, and let \(e_N(r)=\exp(2\pi i r/N)\). In a product of \(t\) two-tap Fourier factors prescribe signs \(\epsilon_i\in\{-1,1\}\) and strides
\[
  a_i=a\,2^i+\sum_{j=1}^s b_j c_{ij}\pmod N,\qquad
  \gcd(a,N)=1 .
\]
The public integers \(a,b_j\) may be as large as \(N\), including for \(s=1\). Set \(U_j=\sum_i |c_{ij}|\), \(B=\prod_j (1+2U_j)\). There is a classical exact sampler for a numerical \(k\) with mass proportional to \(\prod_i |1+\epsilon_i e_N(a_i k)|^2\), with a zero-spectrum test. The expected bit cost is polynomial in \(1+M/N,\log N,t,B\) for fixed \(s\). In particular a public perturbation by Hamming weight, \(a_i=a2^i+b\), costs polynomial time when \(M\le N\). This includes arbitrary signs and arbitrary \(N\)-dependent \(b\). If the public gcd test returns a proper factor the factoring application can use it immediately. [Unperturbed Walsh sampler by positive interpolation](walsh-odd-grid-sampler.md)

## Prefix sums after removing the common dilation

Change coordinates to \(k'=ak\bmod N\), and set \(\beta_j=[a^{-1}b_j]_N\). Let \(x_i\) denote the digits of \(x<M\), \(w_x=\prod_i\epsilon_i^{x_i}\). Each ordered pair \(x,y<M\) contributes \(w_x w_y e_N(k' d)\) to the squared magnitude, where
\[
       v=x-y,\quad h_j=\sum_i c_{ij}(x_i-y_i),\quad
       d=v+\beta\cdot h .
\]
Summing over \(0\le k'\le z\) multiplies \(w_xw_y\) by \(z+1\) for \(d=0\bmod N\), and otherwise by
\[
            (1-e_N((z+1)d))/(1-e_N(d)).
\]
For each fixed \(h\), the possible \(d\)'s lie in one translate of \([-(M-1),M-1]\). There are at most \(B\) values of \(h\). Only \(O(1+M/N)\) nearest multiples of \(N\) meet each translated interval. All bounds on bit work below concern prefix sums in \(k'\). Mapping the final address back by \(a^{-1}\) preserves every gcd.

### Binary sums with a bounded difference

Fix the final vector \(h\), an interval of values of \(v\), and an integer frequency \(u\). We can compute the sum over this class of
\[
             w_xw_y e_N(uv)\,v^j,\qquad 0\le j\le L ,
\]
to any absolute precision in bit work polynomial in \(t,B,\log N,L\) and the number of requested bits. For \(v<0\) swap \(x,y\), change the signs of \(h,u\), reflect the bounds and insert the sign of \(v^j\). Count zero once.

For \(0\le v\le v_0<M\), scan the binary digits of \(x,y\) from least to most significant. One subtraction borrow emits the bits of \(x-y\) and its final zero borrow enforces nonnegativity. A second subtraction borrow compares these emitted bits with \(v_0\) by computing \(v_0-v\); its final borrow must also vanish. Track the partial counter vector, with at most \(B\) possibilities. On choosing a digit pair \(\xi,\eta\), update the counters by \((c_{ij}(\xi-\eta))_j\). If the emitted bit is \(\nu\), multiply the weight by
\[
 \epsilon_i^{\xi+\eta} e_N(u2^i\nu)
 \sum_{j=0}^L (2^i\nu)^j Z^j/j!
 \pmod {Z^{L+1}},
\]
with the exponential series interpreted with constant term one. Its final coefficient of \(Z^j\) times \(j!\) is the desired moment. Subtract two upper-bound sums for an interval. This counts the exponents through the carries without listing their supports. Intermediate unsigned path totals are at most \(M^2\), and moments before factorial scaling are bounded by \(M^{L+2}\). Rounding the phases and allowing polynomially many guard bits therefore gives the promised absolute precision. One can equivalently update raw moment \(j\) by the binomial expansion of \((v_{\rm old}+2^i\nu)^j\), using integer binomial coefficients. The total error amplification is bounded by the unsigned path count times a polynomial in \(t,B,L\) times \((1+M)^{O(L)}\), by expanding the same positive transitions on each remaining suffix.

### Reciprocal away from its poles

Count singleton multiples of \(N\) with the interval calculation at \(j=u=0\). In the other cells write \(d=n_0N+\sigma r\), where \(\sigma=\pm1\) and \(1\le r\le(N-1)/2\). Split positive distances into dyadic integer intervals whose endpoints \(l,u'\) satisfy \(l\le u'\le 2l\), clipped at the boundaries. Expand \(f(r)=1/(1-e_N(\sigma r))\) about their midpoint \(c\). On the complex circle of radius \(3l/4\) about \(c\), the real part remains between \(l/4\) and \(N-l/4\), and the imaginary part is \(O(N)\). Since
\[
 |1-e^{2\pi i(x+iy)/N}|^2
 =(1-e^{-2\pi y/N})^2+4 e^{-2\pi y/N}\sin^2(\pi x/N),
\]
one has \(|f|\le C_0N/l\) there for an absolute \(C_0\). The real cell has half-width at most \(l/2\). A Taylor polynomial of degree \(L=O(1+b+\log N+\log M)\) consequently approximates \(f\) uniformly to \(2^{-b-2}/M^2\) by Cauchy's estimate and the geometric tail with ratio at most \(2/3\). Multiply by \(1-e_N((z+1)d)\) exactly at the level of sums. Use the moment procedure twice, with \(u=0,z+1\); the phase \(e_N((z+1)\beta\cdot h)\) is public. On the cell, \(r-c\) is an affine function of \(v\), so all polynomial terms are available. There are \(M^2\) ordered pairs in total and each contributes to only one final cell. This prices the uniform approximation even through cancellations in the spatial signal.

To construct the Taylor polynomial, expand the exponential about \(c\) in the variable \((r-c)/l\), then invert the resulting series through degree \(L\). The constant denominator has size at least \(2l/N\). Raw moments, translations, powers of \(N\), factorials through \(L\), and coefficient growth from truncated inversion all have polynomial bit length in \(b,t,\log N,\log(B+1)\). For example the Taylor inversion uses at most \(L\) divisions along a path by the center denominator, and the sum of the absolute exponential coefficients in the scaled variable is bounded by an absolute constant. Offsets used on a nonempty cell may be reduced by the corresponding multiple of \(N\) and are in any case of bit length \(O_s(\log N+t+\log(B+1))\). Allocating the remaining numerical error across the polynomial number of intermediate evaluations gives certified absolute prefix error \(2^{-b}\).

The total spectrum on the odd grid is an integer multiple of \(N\) by folding the integer spatial coefficients and applying Parseval. Compute it with absolute error \(1/4\), detect a zero total, and otherwise use the normalized prefix masses for inverse-CDF sampling. A uniform real within \(O(2^{-b})\) of one of the at most \(N\) boundaries has probability \(O(N2^{-b})\). Adaptive precision starting at \(O(\log N)\) bits thus yields exact sampling in the stated expected work. In particular \(B,1+M/N\le\exp(O(Q_N))\) suffice when \(t=O(\log N)\).

The success probability is the actual mass of addresses with a proper gcd. The carry calculation supplies samples for a prescribed tape. For ordinary Walsh signs at \(M\le N\) this mass is below inverse-quarter scale on most balanced prime pairs even after optimizing the word. A perturbation tied to the input changes the spectrum and requires its own incidence calculation. [Balanced incidence calculation](walsh-balanced-frequency-incidence.md)
