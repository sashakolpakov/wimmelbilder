# Divisor windows from periodic rows of the product cap

Keep the positive profiles \(f_i=d^{-E}(r-t_i)^{-P}\), the common binary powers \(P\ge E\ge N\), and the precision parameter \(D\) of the full-cap window theorem. Supply a progression \(x\equiv c\pmod a\), \(a\ge1\), and a positive integer \(H\). Let \(\Omega'\) be a subset of the proper ordered cap \(2\le x<y<N,\ xy\ge N\) in this progression. Assume the following row condition. At every progression integer \(2\le x<\sqrt N\) with \(N/x+H<N\), at least one word in \(\Omega'\) has
\[
                          N/x<y\le N/x+H.                       \tag{1}
\]
For instance, a single residue class of \(y\) modulo \(H\) in each row satisfies (1) after the product and box restrictions, even when its residue varies with \(x\). Its least representative strictly above \(N/x\) is within \(H\).

Suppose some combination of the written profiles has positive squared mass on \(\Omega'\), with fraction at least \(2^{-b}\) on true pairs in \(\Omega'\). The cost of finding a verified divisor is polynomial in the written bank and progression data, \(b\), and \(1+\sqrt H/a\). In particular it is independent of the numerical strides when \(H\le a^2\). The algorithm uses the promise (1) only in its proof. It tests candidate divisors against \(N\), so the varying row residue itself need not be evaluated. Other restrictions must establish (1) or supply an alternative argument. [Full-cap window theorem, including \(D\) and the pole centers](divisor-windows-from-the-centers-of-coherent-product-profiles.md)

Preprocess an even input or a perfect square directly. If \(a\ge N\), at most one proper smaller coordinate meets the progression and division tests it. Otherwise \(\gcd(a,N)>1\) supplies a proper factor. Hence assume \(N\) odd and \(a\) a unit modulo \(N\). For exact smaller-coordinate bit length \(h+1\) put
\[
       X=2^h,\quad W=2^{\lfloor h^2/L\rfloor},\quad
       L=\operatorname{bitlen}(N),\quad \kappa=\sqrt H/a .
\]
In any band \(X\le p<2X,\ p\le\sqrt N,\ q=N/p\), the estimates in the full-cap theorem give \(p/\sqrt q\le 8W\) and \(p/(W\sqrt E)=O(N^{-1/4})\). A block of \(W\) consecutive *progression indices* has the form \(x=c'+at,\ 0\le t<W\). The small-root construction applies to \(t+c'a^{-1}\pmod N\) with the identical dimension and short-vector bound, since the unknown divisor still has exact length \(h+1\). Clip and verify all candidates. This works also when the entire progression slice of a band fits one block. [Small-root lattice and precision proof](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

## Distinct comparison words on sheared rows

Take a true word \((p,q)\) with \(|F(p,q)|\ge2^{-b/2}\|F\|_\infty/N\). The choice is possible by the mass promise; all suprema and ray maxima here are taken on \(\Omega'\). Write \(d_*=q-p,\ \lambda_*=p d_* /(p+q)\). The full-cap angular variable \(v=\log(4xy/d^2)\) on the real hyperbola still satisfies \(dx/dv=\lambda(v)/2\). Throughout a unit neighborhood of the true \(v_*\), \(x,y,d,\lambda\) lie between half and twice their central values.

Use the proof quantity
\[
       u=2^{17}\left[k\left(\frac a{\lambda_*}+\frac H{d_*}\right)
                         +\sqrt{H/q}+\sqrt{D/E}\right].        \tag{2}
\]
Assume \(u\le1\). Consider any pole without a center within distance \(u\) of \(v_*\), including a pole \(t_i\ge1\). Use \(k\) equally spaced midpoint angles in the segment from \(u/3\) to \(u/2\) on its uphill side. Their spacing is \(u/(6k)\) for \(k\ge2\). At each midpoint choose a progression integer \(x\) within \(a\) of the real coordinate. Its real hyperbola angle differs by at most \(4a/\lambda_*\): the available interval of this angular radius on either side remains inside the unit neighborhood, and \(dx/dv\ge\lambda_*/4\) there. Thus \(x\) is proper, \(x<\sqrt N\), and \(N/x+H<N\), since \(p\ge\lambda_*\ge 2^{17}ka\), \(q\ge 2^{34}H\) and the real coordinates are within a factor two of \(p,q\).

Choose a comparison word using (1). Its further angular displacement is at most \(4H/d_*\), since \(|\partial v/\partial y|\le2/d\) and increasing \(y\) increases the gap. Its radial log loss in \(f_i\) is at most \(EH/q\). Equation (2) puts the resulting angles in disjoint neighborhoods of the midpoints, all at uphill displacement between \(u/4\) and \(3u/4\). Consequently the words have distinct rays, including when the chosen second coordinates do not vary monotonically. The log derivative bound in the full-cap proof gives a gain at least \(Eu^2/128-EH/q>D\) on every comparison. For a pole \(t_i\ge1\) both endpoints have positive denominator and all intermediate angles do also.

These comparisons exhibit \(k\) populated rays; their existence alone also follows by using the segment in either direction. The Cramer bound on the \(k\)-th distinct-ray maximum for \(F\) therefore forces one column with \(t_i<1\) and \(|v_i-v_*|\le u\). Use \(X_i\) from equation (1) of the full-cap theorem. Integrating \(dx/dv\) gives, with \(C=2^{17}\),
\[
 \frac{|p-X_i|}{a}\ \le\
 C\left[k+k\frac H a\frac p q+
              \frac{\sqrt H}{a}\frac p{\sqrt q}
                 +\frac p a\sqrt{D/E}\right].                 \tag{3}
\]
Here \(\lambda_*/d_*=p/(p+q)\le p/q\). The bound allows the middle terms to be large when a complete progression slice of the same band is already inexpensive.

## Searching the public intervals

For each center and length, cover the interval in (3) by aligned progression-index blocks, after intersecting it with the full band. For public endpoints, replace \(p\) by \(2X\), \(1/q\) by \(2X/N\), and round outward, including the at most one physical unit lost in taking \(\lfloor X_i\rfloor\). For any \(X\le\sqrt N\), the whole band has at most \(O(1+X/a)\) indices and
\[
 \min\left(\frac X a,\ \frac{kH}{a}\frac{X^2}{N}\right)
       \le \frac{\sqrt{kH}}a\,\frac{X^{3/2}}{\sqrt N}
       =O(\sqrt k\,\kappa W).                                 \tag{4}
\]
This uses the inequality \(X^{3/2}/\sqrt N=O(W)\) on every allowed band. The \(p\sqrt{D/E}/a\) term contributes \(O(\sqrt D/(aN^{1/4}))\) blocks. Thus (3) costs at most
\[
     O\left(1+\frac{k}{W}+(1+\sqrt k)\kappa+
                              \frac{\sqrt D}{aN^{1/4}}\right)   \tag{5}
\]
blocks per center and length, whether or not that band contains the true word.

For clarity the endpoint tests needed when \(u>1\) also have a public schedule. Put \(K=4C\). At least one of \(\lambda_*<Kka,\ d_*<KkH,\ q<K^2H,\ E<K^2D\) holds. The weak versions of these bounds may all be used.

* If \(N\le K^2D\), direct division is polynomial work. If \(\lambda_*\le Kka\), then \(\min(p,d_*)\le3Kka\). Test the progression points in the two intervals \(p\le3Kka\) and \(\sqrt N-3Kka\le p\le\sqrt N\) by division. There are \(O(k+1)\) such points, since \(\sqrt N-p\le d_*\).
* In each band, allow a search of the **whole** progression slice whenever its number of aligned blocks is at most \(C_1(1+(1+\sqrt k)\kappa)\), for an absolute constant. If \(q\le K^2H\), this suffices since \(p/a\le K\kappa p/\sqrt q\le 8K\kappa W\). If \(d_*\le KkH\) and \(q\ge2p\), then \(q\le2KkH\), and the same test suffices with the \(\sqrt k\) term.
* Also allow the progression slice with \(\sqrt N-KkH\le p\le\sqrt N\) under that same block cap. This interval contains the true word whenever \(d_*\le KkH\). If \(q<2p\) in its true length band, either the whole slice or this restricted slice has \(O(1+\min(p/a,KkH/a)/W)\) blocks. This is \(O(1+\sqrt{Kk}\,\kappa\sqrt p/W)\). In these balanced bands \(\sqrt p\le\sqrt2\,p/\sqrt q\le 12W\). Thus the relevant restricted search fits the cap as well. For example, \(C_1=1024(K+1)^2\) absorbs band-end rounding and both estimates.

All cap tests use the actual counts of aligned index blocks, computable by integer endpoints; fair upper rounding of the public radicals or a fixed-factor enlargement gives the same invoice. Bands that would exceed a cap are skipped only in these endpoint arms. Equation (4) pays for the center intervals on every band. This proves the claimed cost including failed tests, without querying a real-valued profile or finding the largest guarded mass. A factor found by any arm is verified by exact division.

## Actual congruence branches

The branch \(x\equiv c\pmod m,\ xy\equiv N\pmod{m^2}\) for \(\gcd(c,m)=1\) has \(a=m,\ H=m^2\). On every candidate row \(x\) one may take the next strictly larger \(y\equiv N x^{-1}\pmod{m^2}\). This gives (1) and \(\kappa=1\) for arbitrary binary \(m\). The same cost applies to a lattice row \(x=c+az,\ y=y_0+sz+Hw\) whenever \(H\le a^2\), uniformly in the shear \(s\). More general supplied integer lattice cosets reduce to this range after a finite residue calculation using the supplied factorization of the vertical period. [Lattice-period normalization and charged CRT classes](normalizing-lattice-periods-for-coherent-divisor-windows.md)

A useful branch is retained if the factor lies in it and the stated relative visibility holds there. Selecting that operand class, or proving that an affordable collection of branches contains a visible one on every input, is a separate arithmetic requirement. A filter giving a small absolute Gram error on the full cap does not by itself give relative visibility on a rare guarded branch.
