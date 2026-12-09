# Normalizing lattice periods for coherent divisor windows

Supply a full-rank affine integer lattice in the physical operand plane, in the form
\[
 x=x_0+a z,\qquad y=y_0+s z+B w,\qquad z,w\in\mathbb Z,\quad a,B>0.
\]
The vertical period \(B\) comes with its prime-power factorization. All parameters, including the signed shear \(s\), are binary integers. A written basis and offset can be put into this form by integer Hermite normal form; obtaining the factorization of the resulting \(B\) is a separate input cost. Use the ordered cap \(2\le x<y<N,\ xy\ge N\).

There is a refinement of the possible rows into at most \(2^j\) disjoint progressions, where \(j\le\omega(B)\) counts primes with two surviving local classes. It retains every word with \(xy=N\). Every progression has the same physical row step \(A\ge\sqrt B\); its vertical period remains \(B\). Consequently the periodic-row divisor-window receiver has \(\sqrt B/A\le1\) on every branch, for every shear and every projection step \(a\). A factor from the initial gcd checks can terminate the calculation earlier. The local root algorithm is the one used for quadratic congruences on a line. The new estimate relates its periods to the physical row step. [Quadratic root classes](fine-line-sums-with-factored-quadratic-congruences.md) · [Periodic-row divisor windows](divisor-windows-from-periodic-rows.md)

## The local lower bound on the period

For a true word the parameter \(z\) necessarily satisfies
\[
 F(z)=(x_0+az)(y_0+sz)-N
       =as z^2+(a y_0+s x_0)z+x_0y_0-N\equiv0\pmod B .
\]
Conversely the congruence makes the product of **every** word on that row equal to \(N\) modulo \(B\). A later comparison on that row may have product strictly greater than \(N\).

For each supplied prime \(\ell\mid B\), check \(\ell\mid N\). If so, \(\ell<N\) gives a verified factor, and \(\ell=N\) certifies a prime input given the supplied prime factorization. Thus take \(\gcd(B,N)=1\) for the refinement. For \(\ell^e\Vert B\), write
\[
 v=\min(e,\operatorname{ord}_\ell(as),\operatorname{ord}_\ell(a y_0+s x_0),
                         \operatorname{ord}_\ell(x_0y_0-N)),\quad
 h=e-v,\quad t=\operatorname{ord}_\ell(a)
\]
with infinite valuation at zero. We have \(v\le2t\). Indeed \(v>0\) forces both \(x_0,y_0\) to be units at \(\ell\). If \(\operatorname{ord}_\ell(s)\ne t\), the middle coefficient has valuation \(\min(t,\operatorname{ord}_\ell(s))\). Otherwise the leading coefficient has valuation \(2t\). The argument includes \(s=0\) and the case \(v=e\).

When \(h=0\), retain one class of period one. Otherwise divide out \(\ell^v\) and solve the primitive quadratic \(U z^2+V z+W=0\bmod\ell^h\). We give the periods explicitly. An insoluble condition rejects the entire lattice.

* If \(\ell\mid U\) and \(V\) is a unit, the simple linear root mod \(\ell\) lifts uniquely through \(\ell^h\). Keep its class modulo \(\ell^h\). If both coefficients vanish mod \(\ell\), primitivity makes \(W\) a unit and there are no roots.
* If \(\ell=2\) and \(U,V\) are odd, test both binary residues and lift each root by the odd derivative. Retain the successful classes separately modulo \(2^h\).
* In the remaining cases \(U\) is a unit. For odd \(\ell\) take \(z'=2Uz+V,\ D=V^2-4UW\). For \(\ell=2\) take \(z'=Uz+V/2,\ D=(V/2)^2-UW\). In both cases one has an invertible affine change and \(z'^2=D\bmod\ell^h\). If \(D=0\bmod\ell^h\), the single class is zero modulo \(\ell^{\lceil h/2\rceil}\) in \(z'\). Otherwise an odd valuation of \(D\) is insoluble. For valuation \(2u<h\), put \(n=h-2u\), divide by \(\ell^{2u}\), and solve a unit square in \(z'/\ell^u\). At odd \(\ell\), the at most two unit roots have period \(\ell^n\); hence the \(z'\)-classes have period \(\ell^{u+n}\). At two, for \(n=1,2\) a soluble target gives the one odd unit class and period \(2^{u+1}\) in \(z'\). For \(n\ge3\), a single unit root \(v_0\) gives the two classes \(\pm v_0\bmod 2^{n-1}\), from the valuations of the two factors of a difference of odd squares. Thus the period in \(z'\) is \(2^{u+n-1}\). Undoing the unit affine change preserves each period.

In all soluble cases we obtained one or two distinct residues modulo the same \(\ell^{r_\ell}\), with \(h/2\le r_\ell\le h\). At two this follows from \(1\ge n/2\) for \(n\le2\), and \(n-1\ge n/2\) for \(n\ge3\). Use the displayed periods even when the union could be merged into a single shorter period. For example, the odd solutions of a unit square equal to one modulo eight may be represented by the two classes modulo four. These choices simultaneously give the two-class count and the period bound.

Set \(M=\prod_{\ell\mid B}\ell^{r_\ell}\). For every \(\ell^e\Vert B\), \(2(t+r_\ell)\ge v+(e-v)=e\). In particular
\[
                            B\mid(aM)^2,\qquad A=aM\ge\sqrt B .
\]
This includes \(B=1\), with \(M=1\). The local calculation uses polynomially many bit operations in the written lengths and the numerical lift depths \(e\le\log_2 B\). Unit square roots at odd primes can use Tonelli–Shanks with a verified random nonresidue, at Las Vegas expected polynomial cost. The dyadic lifts retain at most four exact unit roots per level. [Local root algorithms and costs](fine-line-sums-with-factored-quadratic-congruences.md)

## Applying the receiver and charging the branches

Enumerate the Cartesian product of the local choices, solving by CRT for \(z=z_*+M n\) on each branch. There are exactly \(2^j\) classes modulo \(M\), counting the empty product once. Precompute the CRT coefficients; the enumeration costs \(2^j\operatorname{poly}(\text{written lengths})\) including the printed residue and affine data for each branch. The branches in physical coordinates are
\[
 x=x_0+a z_*+A n,\qquad y=y_0+s z_*+sM n+B w .
\]
The bit lengths of these data are polynomial in the input since \(M\mid B\). For every such \(x\) the actual \(y\)-values form the full residue class displayed: an interval \(N/x<y\le N/x+B\) contains one class member. It is a comparison word when the physical bounds \(x<y<N\) hold. The periodic-row theorem uses this property only in its interior comparison case and treats the endpoints by windows and direct tests. Each refinement keeps the whole physical row of the original coset on its selected \(x\)'s. It introduces no additional vertical gaps.

Suppose a coherent direction in the common-power bank of that theorem has positive total squared mass on the original lattice cap and at least a fraction \(\eta>0\) of it lies on \(xy=N\). The branches retain all true mass and at most the original total mass. By additivity on disjoint rows, some branch of positive mass has true fraction at least \(\eta\) for the very same direction. Run the window receiver with that threshold on each enumerated branch until a divisor is verified or all have been tested. The expected local preprocessing cost above and \(2^j\) times the polynomial periodic-row cost pay also for unsuccessful and empty branches. The guarantee uses no coefficient vector and pays no loss of \(\eta\) from splitting. The inputs are the written bank, the coset and the prime-power factorization of its vertical period. The recovery guarantee requires the stated visibility.

The progression completion uses a unit step modulo \(N\). A proper \(\gcd(A,N)\) is already a verified divisor; if \(N\mid A\), a branch has at most one \(x\) in the proper physical range and can be tested directly. To report a pair belonging to a specified mask one must check that mask on \((x,N/x)\); an early gcd certifies a divisor alone. Further masks are admissible for the geometric argument when they preserve its local row-comparison hypothesis on the charged progressions. An arbitrary mask can remove all of a row's comparison words. A family of supplied cosets or filters must pay its entire acquisition and branch-testing costs, except for computations actually reused. The half-list CRT procedure for interval moments on a line prices a different query; printing or testing every branch here incurs the full listed inventory.
