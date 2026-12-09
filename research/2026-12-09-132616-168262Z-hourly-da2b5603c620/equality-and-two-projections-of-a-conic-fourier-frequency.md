# Equality and two projections of a conic Fourier frequency

Let \(n>1\) be odd, \(M=n^2\), \(\lambda\) a unit modulo \(M\), and \(T(d)=\{(X,Y)\bmod d:X^2+\lambda Y^2=1\}\). On frequencies \(f\bmod M\) in two coordinates take probabilities proportional to \(\left|\sum_{z\in T(M)}e_M(f\cdot z)\right|^2\), where \(e_d(v)=\exp(2\pi i v/d)\). Fix a unit \(u\bmod n\) or draw it uniformly from the units. Draw \((X,Y)\) uniformly in \(T(n)\) and form the canonical low pair \(w=[u(X,\lambda Y)]_n\). Both \(u,w\) are public, so the torus point is recoverable. This is the angular law at the unit-square norm low \(u^2\bmod n\). The torus draw has expected polynomial bit cost without factoring \(n\). [Conic low-frequency law and torus sampler](one-complete-high-digit-of-the-conic-fourier-intensity.md)

Supply a matrix \(A\in\mathbb Z^{2\times2}\) before the torus draw. At the **same full low pair \(w\)** take \(m\ge1\) conditionally independent high pairs \(h\in(\mathbb Z/n)^2\), writing \(f=w+nh\). We study two experiments. The first conditions all \(m\) projected pairs \(Ah\) to be equal and returns their common value. The second conditions all \(m\) full pairs \(h\) to be equal and returns the projection of their common value. In each case the conditional law is normalized at the sampled \(w\). The angle retains its prescribed prior. Redrawing different angular lows per copy, or postselecting the sampled angle by the probability of equality, defines a different joint experiment.

Put \(L=\lceil\log_2(2n)\rceil\) and \(N=n/\gcd(n,\det(A)^L)\), with \(N=1\) when \(\det A=0\). This is the product of all whole prime powers of \(n\) at which \(A\) is invertible. For the first experiment one powered stationary scalar on \(N\) suffices, with expected polynomial overhead in the input bits and \(\log(2m)\). Conversely the common projected pair recovers that scalar. In particular \(N=1\) gives an unconditional exact sampler at every binary multiplicity. For squarefree \(n\) both experiments have the same law. At general \(n\) the second experiment can observe a partially reduced scalar. The following proofs and the determinant-zero example arose in joint discussion with ROOT.

## A radial digit and its visible modulus

Lift \((X,Y)\) to a norm-one point \((\widetilde X,\widetilde Y)\bmod M\) by the linearized norm equation. Set \(\eta=(w-u(\widetilde X,\lambda\widetilde Y))/n\bmod n\), \(c=X\eta_1+Y\eta_2\bmod n\), \(a_0=u+nc\), and \(\ell(h)=Xh_1+Yh_2\). At this unit low the density relative to uniform on \(h\) is
\[
             |F_n(a_0+n\ell(h))|^2/2^{\omega(n)},\qquad
             F_n(z)=\sum_{s^2=1\bmod M}e_M(zs).
\]
Indeed the stationary points in the tangent-lift sum are precisely the local sign multiples of \((X,Y)\). The high stationary digit is \(J=c+\ell(h)\bmod n\), with scalar \(U=u+nJ\). At a given \(\ell\), the high pair is uniform on its fiber. One can draw it as \((X,\lambda Y)\ell+(-Y,X)t\) with uniform \(t\bmod n\), since the two columns have determinant one. This linear sampling of a fiber works modulo every divisor of \(n\). The stationary law on a unitary block uses the CRT scaling in (2). [Unit-low stationary phase and canonical carries](one-complete-high-digit-of-the-conic-fourier-intensity.md)

Compute an integral Smith form \(PAV=\operatorname{diag}(s_1,s_2)\) with unimodular multipliers, using zero invariant factors when necessary. Write \(h=Vx\), \((\alpha_1,\alpha_2)=(X,Y)V\), and set
\[
  g_i=\gcd(n,s_i),\qquad b_i=g_i/\gcd(g_i,\alpha_i),\qquad
  K=\operatorname{lcm}(b_1,b_2),\qquad D=n/K .
 \tag{1}
\]
In these coordinates the kernel of \(A\) in coordinate \(i\) consists of multiples of \(n/g_i\). Hence \(\ell(\ker A)=D\mathbb Z/n\), since \(\gcd(n,\alpha_i n/g_i)=n/b_i\). The observation \(Ah\) determines \(\ell(h)\bmod D\): solve its two Smith congruences for any representative. For a given residue of \(\ell\bmod D\), the uniform conditional image can be produced by drawing a uniform lift \(\ell\bmod n\), drawing the uniform tangent \(t\), and returning the projection. Indeed the images of the uniform fibers at two exact radial values differing by \(D\) are identical as distributions, since a translation by an element of \(\ker A\) relates the fibers.

## Equality of the projected pairs

Fix a whole prime power \(B=p^e\parallel n\) and write \(C=n/B\). Relative to uniform on high pairs at \(B\), the single-copy local weight is one plus a cosine. Its two nonconstant modes as functions of \(\ell(h)\) have frequencies \(\pm2C^{-1}\bmod B\), both units, with phases determined by \(C^{-2}a_0\bmod B^2\). Average the modes along a fiber of \(A\). Both vanish unless the radial image of its kernel is zero modulo \(B\), or equivalently \(B\mid D\). If \(B\mid D\), the whole local weight descends unchanged. Every fiber of the map to the image has equal size. Thus the conditional law after equality is obtained by raising each surviving image weight to the \(m\)-th power and normalizing. On the other components the image is exactly uniform for every \(m\).

The active product is \(D_+=n/\gcd(n,K^L)\), computable by modular powering without the factors. It contains \(N\). For a prime dividing \(D_+/N\), one has \(p\mid s_2\) because \(p\mid\det A\) and \(s_1\mid s_2\) in Smith form (including rank-deficient matrices). Activity requires \(p\mid\alpha_2\). If the matrix is zero all images are trivial. Otherwise the second column of \(V\) is primitive and \(\alpha_2=0\bmod p\) is a line through the origin. It meets the conic over \(\mathbb F_p\) in at most two points. Reduction of the uniform angle is uniform on the field conic, which has \(p-\chi_p(-\lambda)\) points. Consequently
\[
             \mathbb E_{X,Y}\sum_{p\mid D_+/N}p
              \ \le\sum_{p\mid n}\frac{2p}{p-1}=O(L).
\]
Trial-divide the known integer \(D_+/N\) to completion, removing whole powers at each found prime. The trial index need run only through its largest prime divisor. Hence this discovery costs polynomial expected bit work even for large exponents. On each discovered component use the exact factored binary-power scalar sampler, choose the uniform tangent, and project. On the inactive product use a uniform pair and project. [Factored powered-scalar sampler](equality-powers-of-centered-digits-and-physical-differences.md)

For clarity, on any unitary block \(B\) being treated as fully active, use \(C=n/B\) and reduce
\[
 C^{-2}(a_0+n\ell)=u_B+B(c_B+C^{-1}\ell)\pmod {B^2},\qquad
 u_B=[C^{-2}u]_B,\quad c_B=(C^{-2}a_0-u_B)/B\bmod B .
 \tag{2}
\]
The inverse in the numerator is modulo \(B^2\). This scaling follows by CRT in the sign sum. A common powered stationary digit \(J_B\) at modulus \(B\) and low \(u_B\) gives the required \(\ell=C(J_B-c_B)\bmod B\). Use this on \(B=N>1\) with a single scalar draw, and on the known active prime powers. Combine all projected outputs by CRT. Conversely \(A\) is invertible modulo \(N\), so from the common output one obtains \(h\bmod N\), its radial value, and \(J_N\) by (2).

For a supplier returning **uniform unit lows** with their scalars on \(N\), one can draw this pair first. Set \(u=C^2u_N\bmod N\) and choose an independent uniform unit component of \(u\) modulo \(C=n/N\). This gives exactly the prescribed global uniform unit low before the independent torus draw. For a written \(u\), the scalar query must instead accept its prescribed \(u_N\). These reductions charge the scalar call at the same \(m\).

## Equality of the full pairs before projection

Raising the full-pair density to the \(m\)-th power first gives the powered stationary scalar at \(n\) and an independent uniform tangent. By (1) the resulting projected-pair law is equivalent to the reduction of its stationary digit \(J\) modulo \(D\), with the same low \(u\), angle, and carry \(c\). In one direction (1) recovers \(\ell\bmod D\) from the pair. In the other, subtract \(c\) from the supplied \(J\bmod D\), take a uniform lift of the difference and a uniform tangent, and project. Within each radial residue modulo \(D\), all exact lifts give the same uniform image law even when their powered probabilities are unequal.

Here is the residual local density. Write \(B=p^e\parallel n,\ C=n/B,\ d=\gcd(B,D)\), and \(A_t=2^{-m}\binom{2m}{m+t}\) for \(-m\le t\le m\). The density of \(J\bmod d\) relative to uniform at the residue \(x\) is
\[
 \frac{\displaystyle\sum_{\substack{|t|\le m\\ B/d\mid t}}
       A_t e_{B^2}(2t C^{-2}u)\,e_B(2t C^{-1}x)}
      {\displaystyle\sum_{\substack{|t|\le m\\B\mid t}}
       A_t e_{B^2}(2t C^{-2}u)} .
 \tag{3}
\]
The numerator follows by expanding the \(m\)-th power of the local \(1+\cos\) and averaging \(J=x+d v\). The characters surviving this average are exactly those with \(B/d\mid t\), since \(2C^{-1}\) is a unit. The denominator is the same local power averaged over all \(J\bmod B\), and is at least one by Jensen. Formula (3) uses stationary \(J\). Using \(\ell\) instead introduces its public shift \(c\). All components of \(J\) are independent before and after the local powers at a fixed low. In the projected-first experiment the raw equality probability at fixed \(w\) is \(|\operatorname{im} A|^{1-m}\) times the product of these denominators over only the fully active prime powers. This exhibits the potential change in the angular law under joint postselection.

If \(d=1\) there is only one radial residue. If \(B/d>m\), the numerator and denominator both reduce to \(A_0\) and the marginal is uniform. If \(d=B\), the entire powered digit remains. For squarefree \(n\), only \(d=1,B\) occur, proving equality of the two experiments in this case. For a partial reduction \(1<d<B\), nonconstant harmonics can survive. Take \(n=p^2\), \(\lambda=1,\ (X,Y)=(0,1)\), \(A=\operatorname{diag}(1,p)\) and \(m=p\). Then \(B=p^2\) and \(d=p\). Both modes \(t=\pm p\) in (3) are nonzero at distinct nonconstant frequencies. Equality of the projected pairs alone gives a uniform image.

For numerical \(m\), remove all primes through \(m\) in the complement of \(N\) with their entire powers by trial division. On these blocks use full powered scalars with their known primes and project. On any remaining prime outside \(N\), a strictly partial reduction has \(B/d\ge p>m\) and hence is uniform. Only fully active primes there can matter, and their discovery costs expected polynomial work by the angular bound. Together with one scalar call on \(N\), this gives \(\operatorname{poly}(m,L,\text{matrix bits})\) expected overhead.

For binary \(m\), let \(g=\gcd(n,s_2)\). The whole prime powers at which \(0<v_p(s_2)<v_p(n)\) form the known product \(E=\gcd(n,\gcd(g,n/g)^L)\), with \(v_p(0)=\infty\). If \(E\) is supplied factored, use full powered scalar draws and the uniform tangent on that part and project. Elsewhere outside \(N\), \(s_2=0\bmod B\). Whenever \(\alpha_2\) is a unit at \(p\), (1) gives \(d=1\). Factor only the full powers there supported on \(\gcd(n,\alpha_2)\) by the same angular line bound, and treat them using their factorizations. On the other blocks outside \(N\) the projected law is uniform. With the one scalar on \(N\), this costs polynomial expected work in \(L,\log(2m)\) and the written inputs, plus the cost of factoring \(E\) if needed. In particular if \(n\mid s_2\), both \(N=1\) and \(E=1\), giving a factorization-free expected polynomial bit sampler at binary \(m\), including for every rational rank-one matrix. A determinant vanishing modulo \(n\) alone need not give this property.

## A determinant-zero example carrying a semiprime factor

For distinct odd primes \(p<q\) put \(b=pq,\ n=b^k\) with \(k\ge2\), and take \(A=b I_2\). At \(k=2\) its determinant is zero modulo \(n\). At every \(k\) its invertible cofactor \(N\) is one. Every projected-first component is uniform since both rows vanish modulo each input prime and \((X,Y)\) is primitive there. In the full-first experiment \(K=b,\ D=n/b\) at every angle, since \(\alpha=(X,Y)\) is primitive. Thus the common output gives the powered stationary digit \(J\bmod n/b\) and \(U=u+nJ\bmod n^2/b\).

Use independent uniform unit lows \(u\), fresh angles, and \(m=n^3L\). The powered digit equals its mode at each low except with probability at most \((n-1)e^{-\pi^2 L}\). Put \(P_*=p^k,Q_*=q^k\). At the mode,
\[
                  2U\equiv Q_*^2 r+P_*^2 s\pmod {n^2/b},
\]
where \(r,s\) are the centered reductions at \(P_*,Q_*\) of \(2Q_*^{-2}u,2P_*^{-2}u\), respectively. For unrestricted uniform lows these residues are independent uniform centered integers of lengths \(P_*,Q_*\). The exact integer on the right has absolute value less than \((n^2/b)(b/P_*+b/Q_*)/2\). [Modal word at prime powers](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)

At \(k=2\) and a fixed bound \(q/p\le R\), this gives \(O_R(1)\) integer lifts per sample. Enumerate their Cartesian product for a fixed batch of seven. For the correct choice the integer vector is \(Q_*^2 r+P_*^2 s\). The passive modal-lift receiver applies to these coprime interval lengths without an aspect-ratio loss in its probability estimates. In detail, the probability of an annihilating relation of sup norm at most \(T=K_0P_*^{1/4}\) is at most \((2\lfloor T\rfloor+1)^7/(P_*Q_*)=O_{K_0}(P_*^{-1/4})\) because \(Q_*\ge P_*\). The short-relation lattice has covolume \(O(P_*Q_*)\). Minkowski's second theorem then bounds its fifth minimum by \(O(P_*Q_*/T^4)=O(Q_*/K_0^4)\), below the \(cQ_*\) scale of an extraneous relation when \(K_0\) is large. The rectangle event in the passive proof has a first minor of magnitude at least \(P_*Q_*/8\), with coprime first two entries of \(r\). Conditional on these choices, failure of primitivity of the two-column lattice has probability at most
\[
 (1+Q_*^{-1/2})^5(\zeta(5)-1)
       +\log_2(P_*Q_*)\,(2/\sqrt {Q_*})^5 < 1/5
\]
for sufficiently large \(P_*\), uniformly in \(Q_*\ge P_*\). Neither coprimality in the rectangle nor this divisor sum assumes the interval lengths themselves are prime. On the resulting constant-probability event the integer-plane enumeration includes \(r\). Its inner gcd of minors is \(P_*^2\), so taking the gcd with \(b\) gives \(p\). Verify every candidate on every choice of lifts. [Passive plane recovery and its work on unfavorable batches](factoring-a-semiprime-from-independent-modal-lifts.md)

For the uniform-unit model the total variation cost of replacing unrestricted lows is at most \(7(1/p+1/q)\), and nonmodal words cost at most \(7(n-1)e^{-\pi^2 L}\). Both losses tend to zero as \(p\) grows. As in the passive proof, one advancing trial divisor per batch covers bounded \(p\). The bounded-ratio reduction has linear bit-length inflation at \(k=2\), preserving a quarter-scale cost bound at the supplied binary multiplicity.

For an unrestricted semiprime ratio take instead \(k=\lceil\log_2(2b)\rceil+2\). Then \(b/P_*+b/Q_*<1\), so the least signed representative modulo \(n^2/b\) is the desired integer without guessing any wraps. The preceding uniform plane and gcd estimates give polynomial overhead in \(\log b\), with \(\log n=O((\log b)^2)\). This last choice preserves a polynomial-cost implication. Both reductions concern the specified normalized full-first measurement.
