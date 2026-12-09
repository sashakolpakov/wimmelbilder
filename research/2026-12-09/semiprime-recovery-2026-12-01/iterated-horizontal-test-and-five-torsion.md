# Iterating the two-line test

Use the notation of [the two-line construction](two-horizontal-lines-on-one-elliptic-curve.md), including its clean locus where \(a\ne0\), its original triple \(P,Q,-P-Q\), and its second triple \(U,V,-U-V\) with \(U=2P,\ V=P-Q\). This computation identifies every clean hit of the test that compares \(2U\) and \(U-V\). It also gives an explicit CRT incidence for the acquired two-line source.

On the second line put \(d'=X_U-X_V,\ h'=(2X_U+X_V)/d',\ t'=4Y_U^2/(d')^3,\ r'=t'/h'\). Substitution in the two-line formulas gives
\[
 r'=\frac{(r-1)^2}{r^3-r+1},\qquad h'=\frac1{rr'},\qquad t'=\frac1r .
\]
The second application of the ordinate test requires \(h'=-r'/((r'-1)(r'^2+1))\), or \(r'^3+(r-1)r'^2+r'-1=0\). Its numerator over \((r^3-r+1)^3\) is
\[
 -r\,F(r)G(r),\quad F=r^4-r^3+r^2-r+1,\qquad G=r^4-r^3+2r^2-2r+1 .
\]
The point \(U-V=P+Q\) always has ordinate \(-Y\). Thus an equality here recovers the inverse of the original line. The two possible abscissa coincidences are visible in the normalized coordinates
\[
 \frac{X_{4P}-x}{d}=
 \frac{-r^2F(r)}{(r-1)^3(r^2+1)},\qquad
 \frac{X_{4P}-z}{d}=
 \frac{-(r^2-r+1)G(r)}{(r-1)^3(r^2+1)} .
\]
Indeed one can calculate \(X_{4P}/d=(d'/d)((h')^2/t'-2(h'+1)/3)\). The clean source excludes the second coincidence since
\[
 \frac{-3a}{d^2}=\frac{(r^2-r+1)G(r)}{(r-1)^2(r^2+1)^2}.
\]
Every surviving hit hence satisfies \(4P=-P\) and \(P\) has order five. The two tested points have distinct abscissas since the original line has three distinct abscissas.

The polynomial \(F=\Phi_{10}\) has four roots over \(\mathbb F_\ell\) for \(\ell>7\) congruent to \(1\bmod 5\) and none for \(\ell>7\) in the other residue classes modulo five. Every such root passes all the original clean gates for every \(s\ne0\). To check the exceptions, the absolute resultants with \(F\) of \(r,\ r-1,\ r^2+1,\ r^2-r+1,\ G,\ r^3-r+1,\ 2r^2-2r+1\), the numerators and denominators of \(h,h-1\), and the degree-six discriminant numerator from the two-line construction belong to \(\{1,5,2401\}\). These finite identities also follow by taking remainders modulo \(F\). Consequently on independent uniform \(r,s\bmod\ell\), the unconditional mass of the clean later equality is exactly \(4(\ell-1)/\ell^2\) in the first residue class and zero in the others. Choosing \(r,s\bmod N\) uniform gives independent local raw laws. For \(p,q>7\) tending to infinity the probability that this ordinate gcd gives a proper divisor on a two-line clean seed is
\[
 \left(1+O(p^{-1}+q^{-1})\right)
 \left(\frac{4\,\mathbf1_{p\equiv1\ (5)}}p+\frac{4\,\mathbf1_{q\equiv1\ (5)}}q\right).
\]
Here a failed initial clean gate is outside the event, including a factor already revealed there. One may require \(X_{2U}-X_{U-V}\) invertible at both primes before testing the ordinate; this removes only \(O(1/\ell)\) of otherwise generic nonhits and no clean hits. The result concerns one fixed comparison. In particular the planted pair and this next reading do not establish an all-input quarter-time factoring bound.
