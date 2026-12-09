# Labeled displacement lines across factor ratios

For every odd semiprime with distinct factors, a public sum of labeled displacement readings contains both factor frequencies with equal coefficients bounded above and below by absolute constants. The entire sum, including the contributions from nearby products, is computable at a prescribed label to absolute error \(2^{-b}\) in polynomial work in \(D,b,\log N\) and the label bit length. Here \(D\ge1\) is a numerical width parameter. For an average over \(s\) equally spaced dyadic reference phases, the cost also depends polynomially on \(s\). The single-scale calculation gave the displacement reading for balanced factors. The earlier all-ratio calculation established the factor amplitudes for a different reading. [Single-scale line](summing-a-full-line-of-displaced-factor-readings.md) · [Earlier all-ratio factor labels](equal-strength-fourier-labels-at-every-factor-ratio.md)

## A public scale for each possible larger factor

Take \(H_0=\lceil\sqrt N\rceil\) and \(H=2^iH_0\) for \(0\le i\le\lceil\log_2(N/H_0)\rceil\). Put \(J=N/H\) and take \(k\) to be the least power of two at least \(\max(2,J)\). Then \(1/2<J\le H\), \(1/4<J/k\le1\), and \(H/k\ge J/k\). For \(e(u)=\exp(2\pi i u)\) and rational labels \(z_h,z_j\), the reading is
\[
 S_{H,D}(z_h,z_j)=
 \sum_{hj\equiv N\bmod k}
 \exp\!\left[-\pi\left\{\left(\frac{h+t}{H}\right)^2+
                     \left(\frac{j}{J}\right)^2+
                     D^2\left(\frac{t}{H}\right)^2\right\}\right]
 e(h z_h+j z_j),\qquad t=(N-hj)/k .
\]
The sum is over integer \(h,j\). It sums an entire line of displacement coefficients. Give the first Gaussian reading at \((m,j)\) exponent \(-\pi((m/H)^2+(j/J)^2/2)\) and its reference at \((u,v)\) exponent \(-\pi(D^2(u/H)^2+((v+k)/J)^2/2)\). The product harmonic \(N\) and displacement \((h,k)\) impose \(m=h+t,\ u=t,\ v=j-k,\ hj+kt=N\). Marking \(h\) uses the displacement. Marking \(j\) uses the first reading's coordinate.

Sum the real parts of \(S_{H,D}(z,0)+S_{H,D}(0,z)\) over the displayed scales and multiply by \(\exp(2\pi)/2\). For \(N=pq\), \(p<q\) primes, remove the explicitly known \(t=0\) contributions with \(|h|=1,N\). Then the remaining **part at \(t=0\)** is exactly
\[
 A_N\{\cos(2\pi pz)+\cos(2\pi qz)\},\qquad
 A_N=\sum_H\{G(p/H)+G(q/H)\},\qquad
 G(v)=\exp[-\pi(v-v^{-1})^2].
\]
The signs of each ordered divisor pair combine to give twice a cosine. Reading both coordinates gives the same weight to both frequencies for each orientation. The identity \(H J=N\) gives \(G\) after normalization. The term to subtract from the normalized sum is \(\sum_H[G(1/H)+G(N/H)](\cos(2\pi z)+\cos(2\pi Nz))\).

Since \(q\ge H_0\) and the last height is at least \(N\), some height satisfies \(2^{-1/2}\le q/H\le 2^{1/2}\). Therefore \(A_N\ge \exp(-\pi/2)>0.20\). For the upper bound, for each fixed \(d=p,q\) at most two heights have \(m\le|\log_2(d/H)|<m+1\) for any integer \(m\ge0\). For \(m\ge1\) their individual weights are at most \(\exp[-\pi(2^m-2^{-m})^2]\). This summable bound is uniform in \(N\). In the balanced range \(p<q<2p\), already \(1\le q/H_0<\sqrt2\), so a single scale has the same lower bound. Even semiprimes and prime squares admit direct parity and integer square-root tests.

## Cost of the readings

Set \(x=h/H,\ y=j/J,\ a=J/k\). Then \(w=t/H=a(1-xy)\) and the weight is \(F(x,y)=\exp[-\pi((x+w)^2+y^2+D^2w^2)]\). The single-scale strip estimate holds uniformly for \(a\in(1/4,1]\). Indeed, \(|\Im w|\le(c/D)(|\Re x|+|\Re y|)\) when \(|\Im x|,|\Im y|\le c/D\). The real parts satisfy \((\Re x+\Re w)^2+D^2(\Re w)^2\ge(\Re x)^2/2\). Taking \(c>0\) small leaves an integrable Gaussian bound. Shifting the contours gives \(|\widehat F(u,v)|\le C\exp[-c'(|u|+|v|)/D]\).

Poisson summation modulo \(k\) gives
\[
 \frac{N}{k^2}\sum_{a',b'\in\mathbb Z}
 K_k(a',b'N)\,
 \widehat F\big(H(a'/k-z_h),\,J(b'/k-z_j)\big),
\]
where \(K_k(a',c')=\sum_{r\bmod k}^{*}e((a'r+c'r^{-1})/k)\). Oddness of \(N\) ensures the reduced residues in this sum. Both Fourier spacings are greater than \(1/4\). It suffices to retain modes for which both arguments of \(\widehat F\) have absolute value at most \(C D(b+\log(2ND))\), choosing \(C\) to absorb the prefactor and \(|K_k|\le k\). This gives polynomially many modes per scale, including when \(H/J\) is large. The dyadic square-root evaluation of \(K_k\) and the Taylor quadrature for each Fourier integral are given in the single-scale proof. All scale parameters are rational with \(O(\log N)\) bits. An additional \(O(\log\log(3N))\) guard bits covers the sum of the \(O(\log N)\) readings.

Averaging \(e(\eta t)\) over \(\eta=l/s,\ 0\le l<s\), for dyadic \(s\), imposes \(hj\equiv N\bmod ks\). The denominator in \(t\) remains \(k\). Both Fourier spacings now exceed \(1/(4s)\). The same proof gives polynomial bit work in \(D,s,b,\log N\) and the label bit lengths. Thus the complete readings fit \(L_N[1/4,O(1)]\) when the numerical and precision parameters fit that scale.

For an individual arbitrary rational reference phase \(\eta\), the half-modulus construction in the companion proof costs \(O(\sqrt k)\) times a polynomial in \(D,b,\log N\) and the bit lengths of the labels. In the periodization step use \(h/H,j/J\) and the broad Gaussian \(\exp[-\pi((h/H)^2+(j/J)^2)/16]\). Its mass on the integer grid is \(O((1+H)(1+J))=O(N)\). The same strip estimate after division by the broad Gaussian gives the previous truncation and precision bounds. On an affine class \((h,j)^{\mathsf T}=B(n+c)\) the imaginary part of the theta matrix becomes \(B^{\mathsf T}\operatorname{diag}(H^{-2},J^{-2})B/16\). Its entries and the linear characteristics have polynomial bit length. The real quadratic phase is still \(-\eta hj/k\). At the height matched to \(q\), \(J\) and \(k\) are within absolute constant factors of \(p\), so the explicit enumeration costs \(O(\sqrt p)\) times the polynomial. [Arbitrary-phase evaluation](arbitrary-reference-phase-for-the-displacement-line.md)

The \(t=0\) signal distinguishes both factor labels at every ratio. Every product \(hj=N-kt\) with \(s\mid t\) also passes the dyadic phase average. For the original balanced line their positive weight from \(t\ne0\) at label zero is at least a constant times \(\sqrt N/(Ds)\) throughout the quarter-cost range for \(D,s\). Recovering the equal-amplitude factor part from the complete readings at the target cost remains open.
