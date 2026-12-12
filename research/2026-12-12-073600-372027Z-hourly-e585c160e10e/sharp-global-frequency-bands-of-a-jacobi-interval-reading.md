# Sharp global frequency bands of a Jacobi interval reading

A contiguous interval of global Fourier frequencies couples all Chinese-remainder coordinates of a Jacobi panel. If the interval stays an angular distance \(\Delta\) from zero, its signed contribution to a sharp physical interval sum can be estimated with \(O(\Delta^{-2}\varepsilon^{-2}\log^2(2P))\) point evaluations at constant confidence. Here \(P\) is the period and \(\varepsilon\) is the requested absolute error. Both intervals can have numerical length comparable to \(P\). The proof uses summation by parts at the two physical endpoints. The Jacobi application leaves one real signed reading on a low-frequency arc. Differences of neighboring readings on that same arc can already be estimated.

## Two endpoint evaluations per draw

Let \(P\ge2\) be an integer and \(w:\mathbb Z/P\mathbb Z\to\mathbb C\) satisfy \(|w|\le1\). Suppose a named value can be evaluated to any requested absolute precision. Put \(e(z)=\exp(2\pi i z)\) and use
\[
 \widehat w(k)=P^{-1}\sum_{x\bmod P}w(x)e(-kx/P),\qquad
 D_I(k)=\sum_{x=a}^{a+W-1}e(kx/P).
\]
The endpoints are ordinary integers, \(W\ge1\), and may cross a period boundary. For \(1\le A\le B<P\) define
\[
 T_{A,B}(I)=\sum_{k=A}^{B}\widehat w(k)D_I(k),\qquad
 d=\min(A,P-B),\quad \Delta=d/P.                              \tag{1}
\]
The arc is sharp and need not have a reflected partner. Both its real and imaginary parts can be returned.

Set \(b_j=(1-e(j/P))^{-1}\), \(c_B=b_B\), and \(c_j=b_j-b_{j+1}\) for \(A\le j<B\). For any integer \(h\) put
\[
 K_j(h)=P^{-1}\sum_{k=A}^j e(kh/P).
\]
The following is an exact finite identity:
\[
 T_{A,B}(I)
 =\sum_{j=A}^B c_j\sum_{h\bmod P}K_j(h)
          \big[w(a-h)-w(a+W-h)\big].                          \tag{2}
\]
Indeed \(D_I(k)=[e(ak/P)-e((a+W)k/P)]b_k\), and \(b_k=\sum_{j=k}^B c_j\). Substitute the definition of \(\widehat w\) before changing variables to the two endpoint displacements. In particular, (2) works with \(A=B\).

Two rational sampling envelopes suffice. At \(j=B\) take \(u_B=P/d\). For \(j<B\) let \(m_j=\min(j,P-1-j)\), \(J=2^{\lfloor\log_2 m_j\rfloor}\), and take \(u_j=P/J^2\). Since \(m_j\ge d\), all these assignments are defined. The identity
\[
 c_j=\frac{i\sin(\pi/P)}
          {2\sin(\pi j/P)\sin(\pi(j+1)/P)}\qquad (j<B)
\]
and \(\sin(\pi s/P)\ge 2\min(s,P-s)/P\) for \(0\le s\le P\) give \(|c_j|\le u_j\), including the terminal estimate \(|b_B|\le P/(4d)\). At most \(2J\) indices are in a dyadic class \(J\). Summing the geometric majorant from \(2^{\lfloor\log_2 d\rfloor}\) gives \(U=\sum_j u_j\le 9P/d\).

At \(h=0\) take \(v_0=1\). For \(h\ne0\), represented in \([1,P-1]\), put \(s=\min(h,P-h)\) and \(v_h=2^{-\lfloor\log_2 s\rfloor}\). The geometric progression gives
\[
 K_j(0)=(j-A+1)/P,\quad
 K_j(h)=\frac{e(Ah/P)(1-e((j-A+1)h/P))}{P(1-e(h/P))}\quad(h\ne0).
\]
Thus \(|K_j(h)|\le v_h\) uniformly in \(j\), and \(V=\sum_h v_h\le 1+2(1+\log_2 P)\). Draw \(j,h\) independently with probabilities \(u_j/U\) and \(v_h/V\). Return
\[
 Y=UV\,\frac{c_j}{u_j}\frac{K_j(h)}{v_h}
                   \big[w(a-h)-w(a+W-h)\big].                  \tag{3}
\]
Then \(\mathbb E Y=T_{A,B}(I)\) and \(|Y|\le2UV\). This replaces the enumeration of the global frequencies by two evaluations of the physical function.

## Precision, confidence and bit work

For \(0<\varepsilon\le1\) and \(0<\zeta<1/2\), Hoeffding's inequality on the two real coordinates gives absolute complex error at most \(\varepsilon\) with probability at least \(1-\zeta\), using
\[
 n=O\left(\varepsilon^{-2}\Delta^{-2}\log^2(2P)
                                    \log(2/\zeta)\right)        \tag{4}
\]
independent draws. Use a sufficiently large constant for sampling error \(\varepsilon/2\) and reserve the rest for numerical evaluation.

Intersect each dyadic class of \(j\) with \([A,B-1]\), and keep \(B\) as a separate entry. Each class is a union of at most two integer intervals whose endpoints and lengths follow by integer arithmetic. The \(h\) classes are formed in the same way, with the middle residue counted once when \(P\) is even. Choose a class in proportion to its length times its rational envelope, then draw a uniform index from that class. The rational weights admit common denominators of \(O(\log(2P))\) bits, being dyadic except for the factor \(d\) at the terminal. Uniform sampling from a written integer interval by binary rejection takes an expected constant number of attempts. No table of fine-grid probabilities or trigonometric sampling decision is needed.

Reduce all phase numerators modulo \(P\) before evaluation. For nonzero arguments used in a reciprocal, \(|1-e(s/P)|\ge4/P\), and the two sines in \(c_j\) are each at least \(2/P\). Also \(u_j,v_h\ge1/P\), \(UV=O(P\log(2P))\), and \(|w|\le1\). Hence evaluating the elementary functions and named values in (3) with \(C(1+\log P+\log(1/\varepsilon))\) fractional guard bits gives error below \(\varepsilon/4\) per draw, for a fixed sufficiently large \(C\). This follows directly from the displayed rational formulas: they have a fixed number of operations, with every numerator and inverse nonzero denominator bounded by a fixed power of \(2P\). Use the separate exact formula at \(h=0\), and accumulate rounded draws as dyadic integers with \(O(\log(2n))\) additional integer bits. The per-draw bit work outside the two named evaluations is polynomial in the input bit lengths, \(\log(2P)\), \(\log(1/\varepsilon)\), and \(\log(2n)\). Formula (4) charges numerical inverse absolute precision. The confidence cost is logarithmic. A hard runtime bound with the stated confidence follows by capping each integer rejection at \(O(\log(n/\zeta))\) attempts and allocating \(\zeta/2\) to the probability of any cap.

## One real low-frequency reading for the native threshold

Take an odd composite \(N\) coprime to six and write \(X=\lfloor\sqrt N\rfloor\), \(T=\lfloor\sqrt N/8\rfloor\). The public coprime sampler holds a uniform unit \(u\bmod N\) and returns \(t=\lceil C_0\log N\rceil\) factored rows \(H_i=R_i b_i c_i\), where all \(3t\) components are pairwise coprime and lie in \([T,2T]\). The private endpoint primes \(b_i,c_i\) occur to exponent one. Define the period and the soft all-negative weight by
\[
 P=8\prod_i H_i,\qquad
 w(x)=\mathbf1_{x\ {\rm odd}}2^{-t}\prod_{i=1}^t(1-(H_i/x)).
\]
Here the symbols are evaluated on positive odd representatives and extended periodically; \(w\) vanishes on all even residues. The period is deliberately allowed to contain prime powers. It has \(O((\log N)^2)\) bits. A single value is obtained exactly with the ordinary Jacobi algorithm. The sampler and its uniform bound after previous rows are handled by the published construction. [Coprime Jacobi probes and the soft interval signal](https://github.com/sashakolpakov/wimmelbilder/blob/e8df802c00dddd46e315b8bc053e4ad8cf314558/research/2026-12-12-072121-420278Z-hourly-f9ad4ba21541/pairwise-coprime-jacobi-probes-and-common-center-windows.md)

For the least prime divisor \(p\), the event \((u/p)=-1\) has probability \(1/2\) and implies \(w(p)=1\). With sufficiently large \(C_0\), the total weight below \(p\) is less than \(1/4\) with high probability on that event. The public proof obtains this by iterating a uniform conditional bound on external squarefree cores and bounding native positive cores individually. Therefore a prefix sum on \([1,y]\) is below \(1/4\) for \(y<p\) and at least one for \(p\le y\le X\) on a favorable bank. The gap suffices for binary search with absolute error \(1/4\). Pairwise coprimality and the private primes give \(\widehat w(0)=2^{-t-1}\), since every nonempty row subset has a nonprincipal factor of mean zero and half of all physical residues are odd.

Choose any integer \(1\le K<(P-1)/2\). For the real physical weight, conjugate symmetry gives the exact identity
\[
 \sum_{x\in I}w(x)
   = 2^{-t-1}W
       +2\Re\sum_{k=1}^K\widehat w(k)D_I(k)
       +T_{K+1,P-K-1}(I).                                     \tag{5}
\]
The middle term on the right uses just one side of zero, and the last band includes the Nyquist frequency. In particular choose a dyadic \(D\ge4\), \(K=\lfloor P/D\rfloor\), with \(D=\exp(O(Q))\) and \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\). Formula (4) evaluates the last term to constant absolute error in \(\exp(O(Q))\) expected bit work. Real error at most \(1/16\) in the one-sided sum and \(1/16\) in the complementary band gives total error at most \(3/16\). Thus one signed scalar on at most a \(1/D\) fraction of the global frequencies is sufficient per prefix. Its acquisition at that cost remains a separate condition. This argument works even though the fraction of frequencies can decrease as \(\exp(-cQ)\).

Threshold comparisons at \(5/8\) recover \(p\) on a favorable bank. Use \(O(\log N)\) queries and allocate inverse-polynomial joint failure probability across the adaptive comparisons, using fresh randomness and per-query guarantees conditional on the supplied interval. Verify the alleged divisor before accepting it, and restart on an unsuccessful bank. The probabilities above give a constant expected number of independent banks if the missing scalar has the stipulated accuracy and cost on every queried input. Repetition on composite cofactors then needs at most \(O(\log N)\) verified splits; the factors 2 and 3 and primality tests can be handled directly.

## Signed changes and individual low-frequency pieces

An addressed change in the remaining arc can be measured even arbitrarily close to DC. For any contiguous set of frequencies \(J\), define \(K_J(h)=P^{-1}\sum_{k\in J}e(kh/P)\). It has the same rational envelope \(v_h\) used in (3), including when \(0\in J\). The band reading for the single physical site \(z\) is \(\sum_h K_J(h)w(z-h)\). If two physical intervals differ on \(m\) sites, choose one changed site uniformly, retain its sign of inclusion, and use one harmonic-envelope draw of \(h\) to estimate the difference. One draw has absolute magnitude at most \(mV\). This gives cost \(O(m^2\varepsilon^{-2}\log^2(2P)\log(2/\zeta))\) named evaluations with the same bit guards. Intersecting intervals and sampling the changed sites uses only their endpoints. In particular adjacent prefix changes are signed at constant absolute accuracy with polynomial bit work, even when the parent prefix is long. Two translates of the same width separated by \(s\) have \(m\le2\min(W,|s|)\). A sequence of such local readings still needs its length and numerical accumulation error charged if used to reconstruct a distant prefix.

There is a different, deterministic certificate for the literal signed contribution of a low-frequency subinterval in the coprime bank. It also applies anywhere else in the spectrum. Put
\[
 \alpha_i=\frac{1}{\sqrt{b_i c_i}}
   \prod_{p^e\parallel R_i,\ e\ {\rm odd}}p^{-1/2}
   \prod_{p^e\parallel R_i,\ e\ {\rm even}}(1-1/p).
\]
The two products are the maximum normalized Fourier magnitude of the leading Jacobi component, by the prime Gauss and lifted unit-indicator formulas. If \(J\) consists of \(L\) consecutive global addresses or \(L\) distinct successive addresses of an affine progression with stride invertible modulo \(P\), then
\[
 \sum_{k\in J}|\widehat w(k)D_I(k)|
 \le {W\over 2^{t+1}}
     \left[\prod_{i=1}^t(1+\alpha_i)+
              L\prod_{i=1}^t(\alpha_i+H_i^{-1})\right].         \tag{6}
\]
To see this, expand the soft product over row subsets \(S\). Each omitted row forces zero frequency modulo its entire \(H_i\). There are at most \(1+L/\prod_{i\notin S}H_i\) eligible addresses along the progression. Each coefficient of that constituent has magnitude at most \(2^{-t-1}\prod_{i\in S}\alpha_i\), including the odd indicator. Multiply by \(W\) and sum over \(S\); the two products in (6) result. This proof uses the lifted grid \(8\prod_i H_i\). On the radical grid \(8\operatorname{rad}(\prod_i H_i)\), the same statement uses \(\operatorname{rad}(H_i)^{-1}\) in place of \(H_i^{-1}\). Frequencies introduced by lifting and absent from the radical grid have coefficient zero. [Local Gauss formulas and the lift](https://github.com/sashakolpakov/wimmelbilder/blob/ee7d1dfe25dff64fe766986ab41af5a628ffebd1/research/2026-12-12-071530-757910Z-hourly-588e0cf3114e/fourier-sampling-for-the-soft-jacobi-factor-panel.md)

In the public construction \(H_i\ge T^3\) and \(\alpha_i\le1/T\). For \(L\le T^t\) the bracket in (6) is at most \((1+1/T)^t+(1+1/T^2)^t\). For \(W\le X\) and the sufficiently large constant \(C_0\) used above, returning zero for **any one** such arc gives error \(o(1)\). The low arc in (5) can have \(\lfloor P/D\rfloor\) addresses, a much larger inventory. The certificate for a named subinterval and the signed change under a short shift give no bound on the entire low arc at unit accuracy.

## Finite verification

A separate floating-point checker formed the physical odd Jacobi bank and its full FFT, then summed the two finite proposal indices in (3) to check the mean without sampling error. It used a held-out one-row example of period 680, including a singleton frequency band, the two antipodal edges and physical intervals crossing the period. All 15 endpoint comparisons agreed to within \(3.37\cdot10^{-15}\). Six full low-arc reconstructions and six signed low-arc translations agreed to within \(1.72\cdot10^{-15}\) and \(8.06\cdot10^{-16}\), respectively. A second two-row example with an imprimitive leading component checked 36 interval or unit-stride progression bounds on the lifted period 360,360. It also compared Fourier coefficients on the radical period 120,120. The prespecified tolerance was \(10^{-9}\). These examples check the algebra and scale factors; the confidence guarantee follows from the uniform envelope in (3).
