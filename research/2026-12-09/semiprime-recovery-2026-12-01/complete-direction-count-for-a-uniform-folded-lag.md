# All proper-factor directions in the rectangle for a uniform lag

For a balanced semiprime \(N=pq\), the probability that the folded-window rectangle contains a direction giving a proper factor is
\[
       \Pr(\mathcal F)\asymp \frac{H_0E}{G}+\frac{E^2}{\sqrt N}.             \tag{1}
\]
The probability is over one uniform odd lag on a fixed input. The first term gives the order of the previously counted short-denominator event. The second captures additional directions admitted by the width of the actual rectangle. It can dominate on a wide grid. The area condition for the polynomial-time search keeps the sum \(O(N^{-1/4})\). [Rotation and rectangle construction](rotation-spacing-for-joint-folded-harmonic-bins.md) · [Earlier short-denominator count](factor-size-bands-for-folded-fourier-readings.md#how-often-a-fresh-random-lag-provably-gives-a-divisor)

## The event and the hypotheses

Let \(p,q\) be distinct odd primes with ratio between \(1/2\) and \(2\), and let \(K=\lceil\sqrt{2N}\rceil\). The grid denominator \(D\) is a power of two with \(D/\sqrt N=N^{o(1)}\). Fix a dyadic \(L\mid D\), put \(G=D/L\), and assume the public search parameters satisfy
\[
   2\le H_0\le T<\min(p,q),\qquad G\ge2T,\qquad
   2KH_0/T+3(G/T)^2\le N^{1/4}/16.                                      \tag{2}
\]
The rotation construction supplies integer \(H_0,T\) satisfying these bounds in its stated regime. Write \(M=H_0-1\), \(E=\lfloor G/T\rfloor\). Draw \(u\) uniformly among odd residues mod \(D\), independently of any earlier reading. Let \(b\) be the least-absolute representative of \(u^{-1}\bmod G\). Inversion permutes the odd residues, so each of the \(G/2\) odd values of \(b\bmod G\) is equally likely. Here \(G\ge4\), and the endpoints \(\pm G/2\) are even.

The declared integer rectangle has strict bounds
\[
  |z|<X(b)=1+\left\lfloor\frac{KH_0+|b|E}{G}\right\rfloor,\qquad
  |e|<Y=E+1 .
\]
Define \(\mathcal F\) by the existence of a pair in this rectangle with \(1<\gcd(Gz+b e,N)<N\). This is exactly the proper-gcd condition tested at slope \(bG^{-1}\bmod N\), since \(G\) is a unit modulo \(N\). Condition (2) gives \(X(b)Y\le2KH_0/T+3(G/T)^2\). Thus both coordinate bounds are below either prime for sufficiently large balanced inputs. The content of any qualifying pair is a unit modulo \(N\), so dividing by it gives a primitive pair in the same rectangle with the same gcd. The existing primitive-direction search detects \(\mathcal F\). We count only gcds furnished by directions inside these bounds. [Primitive-direction search](zero-bin-distance-and-rectangular-lag-search.md#a-polynomial-work-search-over-a-rectangle-of-lags)

## Upper bound for every direction

A proper hit gives \(Gz+b e=\ell h\ne0\), with \(\ell=p\) or \(q\). We may negate both coordinates so \(h>0\). If \(e=0\), a proper gcd would require \(\ell\mid z\), impossible for \(0<|z|<X(b)\). Thus \(0<|e|\le E\). Using the actual bound on \(z\) gives
\[
  1\le h\le H_\ell=\left\lfloor\frac{KH_0+GE}{\ell}\right\rfloor,\qquad
  0<\|hu\ell\|_G\le E ,
\]
where \(\|v\|_G\) is the distance to a multiple of \(G\). Indeed \(hu\ell\equiv e\bmod G\) and \(E\le G/2<G\).

For fixed \(h\) divisible by \(G\) this latter event is empty. Otherwise write \(2^w=\gcd(h,G)\). The reduced odd residue \((h/2^w)u\ell\bmod G/2^w\) is uniform on the odd residues of that modulus. There are at most \(2\lfloor E/2^w\rfloor\) possible nonzero signed residuals after division, each residue having mass \(2^{w+1}/G\). Thus the probability for one \(h\) is at most \(4E/G\), including any tie at distance \(G/2\). A union bound over the two primes yields the finite upper estimate
\[
  \Pr(\mathcal F)\le\frac{4E}{G}(H_p+H_q)
  \le4(1/p+1/q)\left(\frac{KH_0E}{G}+E^2\right).                      \tag{3}
\]

## Two lower bounds

Set \(c_0=5/4-\pi^2/8>0\). For positive integers \(U,V\), at least \(c_0UV\) pairs \(a\le U,c\le V\) are odd, positive and coprime. There are at least \(UV/4\) positive odd pairs, and at most \(UV\sum_{d\ge3,\ d\ {\rm odd}}d^{-2}=UV(\pi^2/8-1)\) discarded pairs.

First take such pairs \(h\le M,e\le E\). Their ratios \(e/h\bmod G\) are distinct, since the absolute cross determinant is less than \(ME<G\) and the fractions are reduced. Each determines a lag by \(uq\equiv e/h\bmod G\). Then \(qh=b e+Gz\), where \(|Gz|\le KH_0+|b|E\). Since \(h<p\), we have \(\gcd(Gz+b e,N)=q\). This recovers the earlier bound
\[
                      \Pr(\mathcal F)\ge 2c_0 ME/G.                       \tag{4}
\]

For a second family, set
\[
                 J=\left\lfloor\frac{GE}{16q}\right\rfloor,\qquad
                 C=\lfloor E/4\rfloor .
\]
Assume for now \(J,C\ge1\), \(JC<G/2\) and \(2J<p\). For each odd coprime pair \(a\le J,c\le C\), prescribe the class \(b=q a c^{-1}\bmod G/2\). The cross-determinant argument with modulus \(G/2\) makes all these classes distinct. Of its two odd lifts modulo \(G\), at least one has \(|b|\ge G/4\), because the lifts are half a period apart. Choose such a lift. Put \(h=2a,\ e=2c\). The half-modulus congruence ensures \(z=(qh-b e)/G\) is integral, even though only one large lift of \(b\) was required. Moreover
\[
  |Gz|\le 2qJ+2|b|C\le GE/8+|b|E/2\le |b|E .
\]
Thus the pair lies inside the declared rectangle, and \(Gz+b e=2qa\) has gcd \(q\) with \(N\) since \(2a<p\). Counting at least one distinct lag per half-modulus class gives
\[
                     \Pr(\mathcal F)\ge 2c_0 JC/G .                       \tag{5}
\]
The two lower bounds need no disjointness assumption.

For sufficiently large inputs under (2), \(JC\le GE^2/(64q)<G/2\), because \(E^2\le N^{1/4}/48\) and \(q\asymp\sqrt N\). Also \(GE\le D\,O(N^{1/8})=o(N)\), so \(2J<p\). If \(E\ge8\) and \(GE/q\ge32\), then \(C\ge E/8\) and \(J\ge GE/(32q)\). Bound (5) is consequently at least \(c_0 E^2/(128q)\). If \(GE/q<32\), then \(E^2/q<32E/G\), already covered in order by (4). If \(E<8\), the inequalities \(G<(E+1)T\) and \(T<\min(p,q)\) give \(GE/q<E(E+1)\le56\), so (4) covers this case too. Since \(M\ge H_0/2\), taking the larger lower bound and using (3) proves (1).

## Effect on the exponent

Under (2), \(E/G\le1/T\) and \(E^2\le(G/T)^2\). It follows from (3) that \(\Pr(\mathcal F)=O(N^{-1/4})\) throughout this balanced regime. At fixed error, choose \(L=2\), \(D\asymp\sqrt N\), \(T\asymp\sqrt N\) as in the rotation construction, and \(A\) of order \(cN^{1/4}\) for a sufficiently small fixed \(c>0\), so \(H_0\asymp A\). Taking, for example, the least power of two \(D\ge 2\lceil\sqrt N\rceil\) gives \(G\ge2T\). Then (2) holds, \(E\asymp1\), and (4) gives \(\Pr(\mathcal F)=\Theta(N^{-1/4})\).

For comparison, at fixed \(L,A\) and fixed error take \(D\asymp\sqrt N\,W\) with \(W\to\infty,\ W=N^{o(1)}\). The original short-denominator event has probability \(\Theta(N^{-1/2})\), by (4)'s construction and the per-denominator upper bound. Now \(E\asymp W\), and (1) gives \(\Theta(W^2/\sqrt N)\) for the whole rectangle. Increasing \(E\) therefore improves this particular wide-grid probability. Even the optimized choice above still takes order \(N^{1/4}\) independent uniform lags to get a proper direction. This exceeds \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\). The count concerns the specified rectangle and uniform-lag law. Other lag choices, out-of-box computations and other factoring methods have separate success events.
