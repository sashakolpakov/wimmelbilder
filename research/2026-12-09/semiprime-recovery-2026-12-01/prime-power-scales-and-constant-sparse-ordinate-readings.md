# Twenty-four short points on scaled conics

Let \(N=pq\) for distinct primes \(p<q\), \(n=\lceil\log_2(24N)\rceil\) and \(P=n^8\). A deterministic polynomial-bit schedule produces conics indexed by a scale \(h\) and a prime \(r\in[P,2P]\), \(r\equiv5\bmod12\). After a small-prime test, one scale works simultaneously for every index except possibly one. On that scale there are **between one and 24 primitive nonaxial short square points**, counted up to simultaneous sign. The upper bound counts points even when several have the same ordinate. Consequently \(O(\log n)\) exact signed counts per such form recover its entire half-ordinate histogram. A public arithmetic procedure that supplies the counts at the target cost remains open.

## The public scales

Trial-divide through \(256P\), returning a proper divisor when found, and write \(256P<p<q\) for the remaining case. Sieve through \(256P\), and take the first prime \(H\in(64P,128P)\), which exists by Bertrand's postulate. Try
\[
 h=H^j e,\qquad 0\le j\le n,\quad H^j\le N,\qquad
 e\in\{1\}\cup\{\text{odd primes at most }2H\}.
\]
For this attempt omit \(r=e\) if it occurs. All other prime indices are coprime to \(hN\). Choose \(c_0\in\{2,6\}\) so \(-c_0N\) is a square modulo \(r\). Exactly one works since \((3/r)=-1\). Put
\[
 s=c_0h^2N,\quad M=\lfloor2\sqrt{s/3}\rfloor,\quad
 b^2\equiv-s\bmod r^2,\qquad
 F(x,y)=r^2x^2+2bxy+(b^2+s)y^2/r^2.
\]
Compute a fixed root \(b\) by trial residues modulo the small prime and a Hensel lift. All these forms have \(O(n)\)-bit coefficients since \(h\le2HN\). The point \((1,0)\) is the known axial point. A short point here has \(\gcd(x,y)=1,\ y>0,\ F(x,y)=m^2,\ 1\le m\le M\); the condition \(y>0\) selects one sign on each nonaxial ray.

To identify a successful attempt in the proof, put \(L=\sqrt{q/p}\) and choose \(j\) largest with \(H^j\le L\). Then \(v=L/H^j\in[1,H)\). Use \(e=1\) for \(v=1\) and \(e=3\) for \(1<v<2\). For \(v\ge2\), Bertrand applied to \(\lfloor v\rfloor\) gives an odd prime \(v\le e<2v\). Thus the tested schedule contains one \(h\) with
\[
 L\le h\le3L,\qquad
 2\le A/q\le54\quad(A=c_0h^2p),\qquad
 M\le6\sqrt2\,q,\qquad rM<N .                                  \tag{1}
\]
The same \(h\) handles both possible \(c_0\)'s.

For existence, Gauss reduction on \(A u\equiv b v'\bmod r\), with squared length \(Au^2+qv'^2\), gives length squared at most \(2r\sqrt{s/3}\) by the planar covolume bound. Both coordinates are nonzero: every nonzero axial vector costs at least \(r^2q>2r\sqrt{s/3}\). The integers
\[
 m=(Au^2+qv'^2)/r,\quad X=Au^2-qv'^2,\quad
 y=2uv',\quad x=(X-by)/r^2
\]
give \(F(x,y)=m^2\). For integrality use \(A(Au^2+qv'^2)\equiv0\bmod r\) and \(A(X-by)=(Au-bv')^2-(b^2+s)v'^2\equiv0\bmod r^2\). Divide the coordinates and height by their common coordinate content, which divides \(m\), and choose the sign with \(y>0\). The unknown diagonal coefficient \(A\) occurs only in this existence proof. [Earlier scaled-conic argument](small-ordinates-on-scaled-conics-and-prime-residue-lists.md)

## Why the point count is constant

Fix the successful \(h\) and an unomitted \(r\). For any short point set \(X=r^2x+by\). From \(X^2+sy^2=(rm)^2\), \(s\equiv2\bmod4\), and primitivity, \(y=2t\) is even, \(X,m\) are odd, and \(1\le t\le r/\sqrt3<r\). The positive integers
\[
 D=(rm+X)/2,\qquad E=(rm-X)/2
\]
have sum \(rm\), product \(s t^2\), and residues \(bt,-bt\bmod r\). Each is strictly below \(rM<N\). Since \(p,q>256P\) divide none of \(c_0ht\), the two input primes divide different sides. Write the sides as \(qw,pu\), so
\[
           wu=c_0h^2t^2,\qquad w<rM/q<9r<H.                   \tag{2}
\]

For every prime \(\ell\mid t\), at most one side is divisible by \(\ell\). At \(2\) this follows from the odd sum. At odd \(\ell\), a common divisor would divide \(X=D-E\), then \(r^2x=X-2bt\); since \(r\nmid t\), this contradicts primitivity. Allocate each entire prime power of \(t\) to \(k\) if its prime divides \(w\), and to \(l\) otherwise. Then \(kl=t\), \(\gcd(k,l)=1\), and (2) gives
\[
             w=c_1 k^2,\qquad u=c_2 l^2,\qquad c_1c_2=c_0h^2.
\]
This allocation also works for primes of \(t\) that divide \(c_0e\). The inequality \(c_1<H\) implies \(H\nmid c_1\), hence \(c_1\mid c_0 e^2\). This gives at most \(\tau(c_0)\tau(e^2)\le12\) choices, also when \(e=1\), \(e=3\), or \(e=H\).

For each fixed \(c_1\), choose the sign \(v'=\pm l\) so that \(q c_1k\equiv bv'\bmod r\). Exactly one sign works because \(qw\equiv\pm bt\bmod r\) and \(k,l,b\) are units there. This places \((k,v')\) in an index-\(r\) lattice with metric \(\operatorname{diag}(qc_1,pc_2)\), covolume \(\Delta=r\sqrt{s}\), and squared length
\[
               qc_1k^2+pc_2v'^2=rm\le rM<2\Delta/\sqrt3 .
\]
The last inequality is strict because \(s/3\) has odd valuation at \(p\). Independent lattice vectors span area at least \(\Delta\). Thus two distinct unoriented short directions have acute angle strictly greater than \(\pi/3\). Three lines in a half-turn have a consecutive gap at most \(\pi/3\), so at most two directions occur. Each gives at most one point: coprimality and \(k>0\) fix the representative and hence \(t,w\); precisely one of \(qw,pu\) is \(bt\bmod r\), which fixes \(D,E\) in order, and then \(x=(D-E-2bt)/r^2\). The total number of points is at most \(2\cdot12=24\).

## Recovering the histogram from signed counts

Set \(D_0=\lfloor r/\sqrt3\rfloor\), and let \(x_t\) count all short points of half-ordinate \(t\), \(1\le t\le D_0\). On the successful scale \(\sum_t x_t\le K=24\). Label the bins by distinct elements of \(\mathbb F_2^d\) with \(d=\lceil\log_2D_0\rceil\), \(B=2^d\). A Walsh mask indexed by \(u\) has signs \(\chi_v(u)=(-1)^{u\cdot v}\) on bin labels \(v\). The required reading is the single integer \(\sum_v\chi_v(u)x_v\). [Prior signed-count model](short-signed-scans-of-square-point-directions.md)

One deterministic selection uses \(m_*= \lceil40K^2\log(2B)\rceil\) rows with repetition, with natural logarithm. If \(S_v\) is the sum of character \(v\) on the rows selected so far, put \(z=1+1/(4K)\). Select a row minimizing \(\sum_{v\ne0}(z^{S_v}+z^{-S_v})\) after its addition. A uniform row multiplies the expected potential by \((z+z^{-1})/2\), so the greedy choice does at least as well. Using \(\log\cosh a\le a^2/2\) and \(1/(5K)\le\log z\le1/(4K)\) gives
\[
 \max_{v\ne0}\frac{|S_v|}{m_*}
     \le \frac{5K\log(2B)}{m_*}+\frac1{8K}\le\frac1{4K}.
\]
All potentials can be compared as exact rationals in polynomial bit work; one can increase \(m_*\) to \(40K^2\lceil\log_2(2B)\rceil\) for an integer row budget. The cross-correlation of two columns is the mean of their nonzero difference character. Thus correlating the measured vector with each column and dividing by \(m_*\) estimates the associated count within \(K/(4K)=1/4\). Rounding gives all counts. Even with \(E_*\) wrong readings clipped to \([-K,K]\) and \(L_*\) known missing readings filled by zero, recovery holds when \(2E_*+L_*<m_* /(4K)\). These statements concern integer counts of the indicated points. The cost of acquiring them is separate from the polynomial cost of choosing the masks and decoding.

## Prime recovery and costs

Use the recovered positive bins as candidate ordinates. For each \(t\), list the residues
\[
 \pm bt/(c_1 k^2)\pmod r,\qquad
        c_1\mid c_0e^2,\quad k\mid t,\quad r\nmid c_1 k .
\]
Equation (2) and the side residues put \(q\bmod r\) in this list. At most \(24\tau(t)\) residues are produced per bin. On the successful scale there are at most 24 bins, so the mean list size is \(P^{o(1)}\), uniformly by the divisor bound for \(t\le2P\). Sieve, divisibility tests and modular inversion have polynomial bit cost.

Apply the [integer CRT list decoder](small-ordinates-on-scaled-conics-and-prime-residue-lists.md) separately to each scale, with an empty list at \(r=e\). With \(k_0\) tested prime indices, \(S=k_0\lfloor\log_2P\rfloor\asymp P\) by the fixed-progression prime number theorem. For full readings on the successful scale the agreement fraction is at least \(1-1/k_0\). This exceeds the decoder's threshold \(4\sqrt{\lceil\log_2(2N)\rceil J/S}\) for large \(N\), where \(J\) is the mean list size. A gcd verifies every returned divisor. Finite smaller inputs can be handled directly.

There are polynomially many scales and prime indices, with \(O(\log n)\) counts per form. Discard a decoded histogram with a negative entry or mass above 24. On every other scale the schedule still uses the same finite numbers of calls and the same verification; correctness requires successful readings only on one balanced scale. To infer an expected factoring bound, charge calls on all attempted forms, including unsuccessful attempts and any preparation or training. For independently renewed whole trials of expected bit cost \(W_N\), a lower bound \(\pi_N>0\) on the probability of sufficient readings yields expected cost at most \(W_N/\pi_N\). A public procedure attaining \(W_N/\pi_N=\exp(O(n^{1/4}(\log n)^{3/4}))\) is the remaining requirement.
