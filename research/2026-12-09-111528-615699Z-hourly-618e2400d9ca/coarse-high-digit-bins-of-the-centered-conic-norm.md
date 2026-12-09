# Coarse high-digit bins of the centered conic norm

Let \(n>1\) be odd, \(M=n^2\), \(L=\lceil\log_2(2n)\rceil\), and \(e_m(v)=\exp(2\pi i v/m)\). At any unit \(\lambda\bmod M\), let \(f\) have the normalized Fourier intensity of the conic \(x^2+\lambda y^2=1\bmod M\). Its centered dual norm \(D(f)=f_1^2+\lambda^{-1}f_2^2\bmod M\) has the law of \(U^2\bmod M\), where
\[
 \Pr(U=u)=\frac1{M2^{\omega(n)}}\left|\sum_{z^2=1\ (M)} e_M(uz)\right|^2.
\]
Use least nonnegative representatives, written \([v]_m\). Partition \([0,n)\) into \(B\) integer bins with endpoints \(\lfloor in/B\rfloor\), \(0\le i\le B\). For every fixed \(0<\varepsilon<1/3\) and \(1\le B\le n^{1/3-\varepsilon}\), there is an exact sampler of the joint law of
\[
             u_0=[U]_n,\qquad \operatorname{bin}\!\left(\left\lfloor [U^2]_M/n\right\rfloor\right)
\]
in expected \(\operatorname{poly}_\varepsilon(L)\) bit operations on unfactored input. Thus one may return the complete low digit \([u_0^2]_n\) of the centered norm along with its high-digit bin. The extra digit \(u_0\) belongs to the displayed auxiliary scalar coupling. The sampler uses rare full factorizations and needs no prior count of the distinct prime factors. [Centered-norm law](centered-dual-norms-and-projections-of-conic-fourier-intensity.md)

## The conditional spectrum, including nonunit low digits

For the proof only, let \(Z\bmod M\) range over the CRT addresses taking one of \(0,2,-2\) at each whole prime power \(p^{2e}\parallel M\). Write \(a_Z\) for the number of nonzero choices. Squaring the two-term local root sums gives
\[
             M\Pr(U=u)=\sum_Z 2^{-a_Z} e_M(uZ).
\]
The reductions of the addresses modulo \(n\) are distinct since \(p\) is odd. Only \(Z=0\) vanishes modulo \(n\). Thus \(u_0\) is exactly uniform and, writing \(U=u_0+nj\), the conditional mass of \(j\) is \(n^{-1}\sum_Z 2^{-a_Z}e_M(u_0Z)e_n(jZ)\).

Draw \(u_0\) uniformly and put \(g=(u_0,n)\), \(h=n/g\), \(c=\lfloor u_0^2/n\rfloor\), and \(y_0=[c]_g\). If \(h=1\), then \(u_0=0\) and the high digit is zero. Otherwise the high digit of \([U^2]_M\) is exactly \(y=y_0+g t\), where
\[
 t=c'+v j\bmod h,\qquad c'=(c-y_0)/g,\qquad v=2u_0/g\in(\mathbb Z/h)^\times.
\]
Use the canonical representative for \(t\). Summing over the \(g\) lifts of \(j\bmod h\) retains just \(g\mid Z\). Equivalently, the local choice in \(Z\) must be zero at every \(p\mid g\). Each retained term of \(h\Pr(t\mid u_0)\) equals
\[
  2^{-a_Z}e_M(u_0Z)e_h(-k c')e_h(kt),\qquad
                         k=(Z/g)v^{-1}\bmod h .                                  \tag{1}
\]
Here \(Z/g\bmod h\) is independent of the chosen representative. The constant coefficient is one and all the other coefficients have modulus at most one.

Put \(b=(h,g^L)\), computable by modular powering and a gcd, and \(a=h/b\). The integer \(b\) contains the entire powers in \(h\) of the primes dividing \(g\), so \((a,b)=1\). Modulo \(b\) the retained \(k\) are zero, since their \(Z\) vanish at the entire corresponding prime powers in \(M\). At each \(p^e\parallel a\), division of \(Z\) by \(g v=2u_0\) in (1) gives precisely \(0,\pm u_0^{-1}\bmod p^e\). Form the unit \(s\bmod h\) with \(s=u_0^{-1}\bmod a\) and \(s=1\bmod b\), omitting modulus-one conditions. The frequency addresses therefore satisfy
\[
 k(k-s)(k+s)=0\bmod h,\qquad k=0\bmod b.                                \tag{2}
\]
Conversely (2) gives exactly the support, since \(0,s,-s\) are distinct modulo every odd prime of \(h\). This test uses only \(n,u_0\).

## A computable bound on every cumulative probability

Put \(K=\lfloor h^{1/3}\rfloor\) and \(\|k\|_h=\min_{j\in\mathbb Z}|k-jh|\). Any interval of \(K\) consecutive integers contains at most \(512L\) roots of the monic cubic in (2), and they can all be listed in \(\operatorname{poly}(L)\) bit work. Here are the constants and the full-modulus lattice argument. For \(K<32\) directly check the sites. Otherwise cover the interval by at most 33 translated intervals of integer radius \(X=\lfloor K/16\rfloor\). In each, let \(P(x)\) be the translated cubic, monic with other coefficients reduced modulo \(h\). For \(v_0=4L\), use scaled coefficient vectors of
\[
 h^{v_0-i}x^jP(x)^i,\qquad 0\le i<v_0,\quad 0\le j<3,
\]
where degree \(t\) is scaled by \(X^t\). In dimension \(m=3v_0\) the triangular determinant is \(h^{3v_0(v_0+1)/2}X^{m(m-1)/2}\). LLL yields a nonzero polynomial whose scaled norm multiplied by \(\sqrt m\) is at most
\[
  \sqrt m\,2^{(m-1)/4} h^{(v_0+1)/2}X^{(m-1)/2}<h^{v_0}.
\]
Indeed after division by \(h^{v_0}\) the bound is at most \(\sqrt m\,h^{1/3}2^{-7(m-1)/4}<1\). At any modular root in the interval the value is divisible by \(h^{v_0}\) and smaller in magnitude. Thus all such sites are integer zeros. Extract them by rational polynomial factorization and verify the interval and congruence. The polynomial degrees and coefficient bit lengths are polynomial in \(L\). The count follows from \(33(m-1)<512L\). Periodic wraps may be handled by unrolling the integer interval. [Lenstra, Lenstra and Lovász, polynomial factorization and lattice reduction](https://doi.org/10.1007/BF01457454)

List the addresses \(0<\|k\|_h\le K\) and apply the \(b\)-condition in (2). On a miss, every prefix \([0,T)\subseteq[0,h)\) of sites has probability within
\[
                   \eta_h=\min(1,4096 L^2/K)
\]
of \(T/h\). Indeed a single nonzero coefficient contributes at most \(1/(2\|k\|_h)\) by geometric summation with normalization \(1/h\). On each signed half, the blocks \(iK<|k|\le(i+1)K\) for \(i\ge1\) contain at most \(512L\) sites from the support. Summing \(1/i\) proves the bound. In particular the same error applies to each physical bin boundary since \(y=y_0+gt\) is increasing in canonical \(t\).

## Exact choice, rare full computation, and expected work

Use an independent uniform binary fraction \(V\in[0,1)\) for inverse cumulative sampling. On a nonzero address hit invoke the full computation below. On a miss, read \(5L\) bits of \(V\), use their interval midpoint \(V_*\), and locate the bin of \(y_0+g\lfloor h V_*\rfloor\) by integer arithmetic. For its two endpoints compute the corresponding *uniform* cumulative probabilities by counting sites in the progression \(y_0+gt\) below each endpoint. Return that bin if both probabilities have distance greater than \(\eta_h+2^{-5L}\) from \(V_*\). The true cumulative probabilities then bracket \(V\). Otherwise invoke the full computation. This uses a constant number of boundary queries even with binary \(B\). Conditional on \(u_0\) and a miss, invocation has probability at most \(2(B+1)(\eta_h+2\cdot2^{-5L})\), by the union bound on fixed uniform boundary values.

For the hit probability, conditional on \(g\) the residue \(u_0/g\) is uniform on \((\mathbb Z/h)^\times\). Each nonzero choice of local labels in (2) then gives a uniform point of its multiplicative orbit modulo \(h\). In fact the address is \((u_0/g)^{-1}\) times the CRT residue with values \(0,\pm g^{-1}\) on the active prime powers of \(a\) and zero on \(b\). For orbit gcd \(q\), hits are impossible when \(q>K\). Otherwise their probability is at most \(2K/(q\varphi(h/q))\ll LK/h\). This uses surjectivity of unit reduction and \(v/\varphi(v)\ll\log(2v)\). There are at most \(3^{\omega(n)}\) choices. Also \(\mathbb E g^\beta\le\sum_{d\mid n}d^\beta\Pr(d\mid u_0)\le\tau(n)\) for \(0<\beta<1\). The elementary bounds \(3^{\omega(n)},\tau(n)=n^{o(1)}\) now give total full-computation probability at most
\[
              n^{-2/3+o(1)}+B n^{-1/3+o(1)}+O(B 2^{-5L}).                     \tag{3}
\]
The estimates cover arbitrary prime powers in the input.

On invocation, factor \(n\) completely with fresh coins using Lenstra and Pomerance's unconditional expected \(L_n[1/2,1+o(1)]=n^{o(1)}\) algorithm. Enumerate the at most \(3^{\omega(n)}\) CRT addresses. Formula (1) now computes every cumulative probability by a finite geometric sum per retained address, using the integer prefix length for the zero mode. For nonzero \(k\) the geometric denominator has magnitude at least \(4/h\). After division by \(h\), \(O(L+v)\) working bits with an absolute guard constant suffice for error at most \(2^{-v}\) after summing all terms. Reduce the rational angles modulo their periods before trigonometric evaluation. Compare the true CDF to the *same* fraction \(V\) by binary search on the bin indices, including when some cumulative values coincide. [Lenstra and Pomerance, main theorem on complete factorization](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=1)

Start this search at precision \(5L\), refining whenever comparison intervals overlap. For any fixed \(u_0\), the unconditional probability that some boundary comparison remains ambiguous at precision \(v\) is \(O((B+1)2^{-v})\), even though invocation and the choice of boundaries may depend on \(V\). This bound sums over all true CDF endpoints only for the analysis. There are \(O(1+\log B)\) comparisons per search. At initial precision the full computation costs \(n^{o(1)}\) in expectation with fresh factorization randomness. Its cost multiplied by (3) is bounded for fixed \(\varepsilon\). Precision refinements contribute at most \(3^{\omega(n)}\operatorname{poly}(L)(B+1)2^{-5L}\) in expectation by the same unconditional tail. All ordinary draws and the initial cubic listing cost expected polynomial bit time. The one-third exponent enters through the width of these root-listing intervals. The argument asserts the stated range with a fixed positive slack.
