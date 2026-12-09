# Two distinct horizontal triples on one elliptic curve

Start with the [horizontal pair source](horizontal-pairs-and-elliptic-coordinate-tests.md) at \(N=pq\), with distinct odd primes tending to infinity. Let \(P=(x,Y)\), \(Q=(z,Y)\) on \(E:y^2=X^3+aX+b\). Here \(a=-(x^2+xz+z^2)\) and \(b=Y^2-x^3-ax\). The third horizontal point has abscissa \(-x-z\) and is \(-P-Q\). The following comparison of the finite points \(U=2P\) and \(V=P-Q\) can have equal ordinates and different abscissas. Its equality locus has a rational parametrization over the integers localized at its stated denominators. This yields both an actual proper-gcd event on the original source and a different sampler on which two horizontal triples are present together.

## A genuine off-diagonal ordinate reading

Let \(d=x-z,\ h=(2x+z)/d,\ s=2Y/d,\ t=4Y^2/d^3=s^2/d\). For the coordinate derivation suppose \(6dYh\) is a unit. The change from \(x,z,Y\) to \(s,h,t\) is invertible on the locus \(st\ne0\) in characteristic exceeding three, with
\[
 d=s^2/t,\qquad Y=s^3/(2t),\qquad x=d(h+1)/3,\qquad z=d(h-2)/3.
\]
The tangent slope at \(P\) is \(sh/t\) because \(3x^2+a=d^2h\). The chord through \(P,-Q\) has slope \(s\). The addition formulas give
\[
 \frac{X_U}{d}=\frac{h^2}{t}-\frac{2(h+1)}3,\quad
 \frac{X_V}{d}=t-\frac{2h-1}{3},\qquad
 \frac{Y_U}{Y}=-1+\frac{2h}{t}\left(h+1-\frac{h^2}{t}\right),\quad
 \frac{Y_V}{Y}=-1+2(h-t).
\]
Thus \(Y_U=Y_V\) is equivalent to \((t-h)(t^2+h^2)+ht=0\). Introduce \(r=t/h\). For nonzero \(h,r\) equality holds precisely when
\[
              h=-\frac{r}{(r-1)(r^2+1)},\qquad t=rh.                 \tag{1}
\]
The factors \(r-1\) and \(r^2+1\) cannot vanish on the indicated local locus. Substitution gives
\[
   \frac{X_U-X_V}{d}=\frac{r(1-r)}{r^2+1},\qquad
   \frac{Y_U}{Y}=\frac{Y_V}{Y}=-\frac{(r-1)^2}{r^2+1}.
\]
Consequently the new abscissas are different. Outside the roots of \(r^2-r+1\) the new ordinate also differs from \(Y\), and it always differs from \(-Y\) on this locus in odd characteristic.

A comparison with doubling both original points helps distinguish the two tests. The image line through \(2P,2Q,2(-P-Q)\) has slope \(3a/(2Y)\) wherever the doubled abscissas differ. In fact the identity
\[
 Y_{2P}-Y_{2Q}=\frac{3a}{2Y}(X_{2P}-X_{2Q})
\]
follows even when the two abscissas agree, by the tangent formulas with denominators \(2Y\). Thus, whenever \(6aY\) is a unit modulo \(N\), that comparison gives the same gcd as the abscissa test. Equation (1) concerns the different matrix with rows \((2,0)\) and \((1,-1)\).

## Cost and local mass

On (1), \(a/d^2=-(h^2-h+1)/3\) and \(b/d^3=t/4+(h+1)(h-2)(2h-1)/27\). In these normalized coordinates direct expansion gives
\[
 \frac{4a^3+27b^2}{d^6}
 =-\frac{r^3(16r^6-43r^5+72r^4-86r^3+72r^2-35r+8)}
 {16(r-1)^2(r^2+1)^4}.
\]
The restrictions that the original triple have three distinct abscissas remove the possible values \(h=0,1\). For the second triple \(U,V,-U-V\), the other two normalized differences are
\[
 \frac{2X_U+X_V}{d}=-\frac{r^3-r+1}{(r-1)(r^2+1)},\qquad
 \frac{X_U+2X_V}{d}=-\frac{2r^2-2r+1}{(r-1)(r^2+1)}.
\]
All these requirements, together with \(a\ne0\) and \(Y_U\ne\pm Y\), exclude \(O(1)\) values of \(r\) uniformly over every sufficiently large prime.

For independent raw \(x,z,Y\) at a prime \(\ell\), exactly \((\ell-1)(\ell-O(1))\) of the \(\ell^3\) seeds give a clean hit: take any good \(r\), any nonzero \(s\), and use (1) with the inverse formulas. The map is injective since \(r,s\) are recovered from the raw seed. The other possible equality seeds on the valid locus contribute at most \(O(\ell)\); equality still obeys (1). On the other side the required initial unit gates and \(X_U-X_V\ne0,Y_U-Y_V\ne0\) have total probability \(1-O(1/\ell)\). These assertions follow from the bounded-degree displayed rational formulas after clearing denominators. Hence on the original exact-uniform source the event that a direct ordinate gcd gives a proper divisor with distinct abscissas at both primes and no earlier factor has probability
\[
          (1+O(1/p+1/q))(1/p+1/q)
\]
when following just the stated input, doubling, subtraction and abscissa gates. A simultaneous two-prime clean hit gives gcd \(N\). The probability is for exact uniform residues; one-shot bit-capped sampling changes it by its public acceptance factor.

There is also a polynomial-bit sampler for the equality locus. Select independent uniform \(r,s\) modulo \(N\), evaluate (1) and the inverse formulas, testing each named nonzero numerator or denominator by gcd; report a proper gcd when one occurs and discard a globally zero gate. The two resulting triples have different ordinates and each consists of three distinct points. Admission is \(1-O(1/p+1/q)\) under exact uniform sampling. The curve varies with \(r\): the rational \(j\)-invariant has a pole at \(r=0\) since \(a/d^2\to-1/3\) and the displayed discriminant vanishes there. The common change of scale from \(s\) leaves the isomorphism class unchanged. On this new source the second equality is imposed at both primes. The incidence of a further independent factor-revealing measurement is open. This construction does not yield an all-input quarter exponent.
