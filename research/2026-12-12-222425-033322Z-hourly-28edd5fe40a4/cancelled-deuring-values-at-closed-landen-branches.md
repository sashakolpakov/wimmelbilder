# Cancelled Deuring values at closed Landen branches

Alexander Kolpakov — Thanksgiving 2026

Three explicit Legendre parameters turn the cancelled Deuring ratio into a local quadratic character. The ordinary values can be computed by ring arithmetic once the local splitting condition is known. An exact report on a mixed pair of primes would itself split the modulus. At the literal parameter \(\sqrt{-1}\) one component of the logarithmic derivative can instead be computed on the ordinary locus without selecting a character. The distinction is visible even at small moduli.

## The projective value

Write \(D_m(Z)=\sum_j\binom mj^2 Z^j\). For an odd prime \(r\mid n\), let \(d=(r-1)/2\), \(b=(n/r-1)/2\), \(H=D_d\bmod r\). Lucas's congruence gives the polynomial identities
\[
 D_{(n-1)/2}=H D_b^r,\qquad D'_{(n-1)/2}=H'D_b^r\pmod r.
\]
This applies at repeated prime factors as well. The cancelled native value is the projective point \([H(\lambda):H'(\lambda)]\). A finite value has affine coordinate \(R=H/H'\). Here \(H(0)=1,\ H(1)=(-1)^d\), and \(H\) has simple roots. Indeed the coefficient recurrence gives \(Z(1-Z)H''+(1-2Z)H'-H/4=0\). At a double root away from \(0,1\) its lowest nonzero term gives a contradiction because \(\deg H=d<r\). The raw pair at \(\lambda\) can have a zero common factor even when the cancelled pair is regular. At \(n=35,\lambda=-1\), the raw pair modulo 5 is \([0:0]\), whereas the cancelled value is 4. The cancelled value modulo 7 is 0. The earlier raw-polynomial audit also explains why Taylor coefficients at zero before the native prime do not determine the selected quotient. [Native-action archive](https://github.com/sashakolpakov/wimmelbilder/blob/61f6a452bbca3c3f2f6239b20ec9092007a7b9b4/research/2026-12-12-203638-037261Z-hourly-542ff88cfbc6/frobenius-image-evidence/hasse-derivatives/README.md)

## Three degree-two calculations

For \(r>3\), in \(\mathbb F_r[s]\) one has
\[
 H(s^2)=(1+s)^{r-1}H\left(\frac{4s}{(1+s)^2}\right).
\]
To see this, take \(F(x)={}_2F_1(1/2,1/2;1;x)\), whose coefficients are \(\binom{2j}j^2/16^j\). Through degree \(r-1\) they reduce to the coefficients of \(H\). Use the classical Landen identity \(F(4s/(1+s)^2)=(1+s)F(s^2)\) together with \((1+s)^{r-1}\equiv(1+s)^{-1}\bmod s^r\). Both polynomial sides have degree at most \(r-1\). Also \(H(1-z)=(-1)^d H(z)\), by the same differential equation, its coefficient recurrence through degree \(d\) and the value at 1. [NIST DLMF, Landen transformations](https://dlmf.nist.gov/19.8#ii)

For a native quadratic sign \(\chi_r\), the following entries are equalities in the indicated algebra, at primes \(r>3\) coprime to the discriminant in the first column. The denominator \(H'(\lambda)\) is a unit at every entry.

| CM discriminant | Parameter and algebra | \(R\) if \(\chi_r(\Delta)=+1\) | \(R\) if \(\chi_r(\Delta)=-1\) |
|---|---|---|---|
| \(-4\) | \(\lambda=-1\) | \(4\) | \(0\) |
| \(-7\) | \(s^2+3s+4=0,\ \lambda=s^2=(1\pm3\sqrt{-7})/2\) | \(8s+12\) | \(0\) |
| \(-8\) | \(u^2=2,\ s=u-1,\ \lambda=s^2=3-2u\) | \(4u-8\) | \(0\) |

For \(-4\), reciprocity \(H(z)=z^dH(1/z)\) at \(z=-1\) gives \(H=0\) for odd \(d\), and \(2H'=-dH\) for even \(d\). For \(-7\), put \(\mu(s)=4s/(1+s)^2\). The displayed quadratic gives \(\mu=s^2,\ \mu'=s(1-s)/(1+s)\) at the chosen point. At an inert prime \((1+s)^{r-1}\ne1\), forcing \(H=0\). At a split prime the multiplier is 1. Differentiation gives \((2s-\mu')H'=-H/(1+s)\), whence \(R=-s-3s^2=8s+12\). Its square is \(-112\), a unit. Simplicity rules out a simultaneous zero.

For \(-8\), take \(\nu=1-\mu\). At \(s=u-1\) one has \(\nu=s^2,\ \nu'=-2s\). The multiplier is \((-1)^d(1+s)^{r-1}=\chi_r(-2)\). At a split prime differentiation gives \(R=-4s(1+s)=4u-8\), whose norm is 32. At an inert prime \(H=0\), and simplicity again gives \(H'\ne0\). The \(j\)-values of the three parameters are respectively \(1728,-3375,8000\), by direct substitution.

These formulas give an actual binary-cost evaluation if the same local sign is known at every relevant prime. For example, a supplied unit square root of the discriminant modulo \(n\) certifies the positive case. A Jacobi symbol of \(+1\) alone does not give that certification. On a squarefree semiprime with negative Jacobi symbol the two sites have opposite signs. In the table's quadratic algebra the determinant of multiplication by the output is zero at the inert prime and a unit at the split prime. Its gcd with \(n\) recovers a factor. Generating an affirmative certificate for a single sign and acquiring the mixed CRT value are different operations. The three fixed probes do not separate primes both congruent to 1 modulo 56.

The same differentiation applies to a supplied closed correspondence of the form \(H(x)=c_rG(x)^{r-1}H(f(x))\), with \(c_r\) independent of \(x\). The formula may be read in an étale local parameter at a written point. If \(f(x)=x\) there, \(C=c_rG^{r-1}\) is a unit, and \(G'/G\) is a unit, then
\[
       R=(f'-C^{-1})G/G'.
\]
Indeed \((1-Cf')H'=-C(G'/G)H\), and simplicity makes \(H'\) a unit in the residue field. A closed formula for the correspondence leaves the native power in \(C\) to be evaluated or otherwise determined. When several Landen and level transformations are composed, the product of the differential multipliers and the derivative of the composite are evaluated by the usual chain rule, with the cost of the supplied branches and their algebra included.

## The literal square-root address

At \(\lambda^2=-1\) one has \(1/\lambda=-\lambda\). Differentiating reciprocity on the ordinary locus gives
\[
    \frac{H'(\lambda)}{H(\lambda)}-\frac{H'(-\lambda)}{H(-\lambda)}
      =-\frac{1}{2\lambda}.
\]
Thus the coefficient of \(\lambda\) in \(H'(\lambda)/H(\lambda)\) equals \(1/4\) in the full quadratic algebra on the ordinary locus. Cross-multiplication makes the identity valid also at poles, where this coefficient assertion need not be defined. The remaining constant coefficient is not supplied.

There is no nonsingular characteristic-zero CM Legendre parameter with \(\lambda\notin\mathbb Q\) and \(\lambda^2=a\in\mathbb Q^\times\). Indeed a CM \(j\) is an algebraic integer. The formula
\[
 j(\lambda)=256(1-\lambda+\lambda^2)^3/(\lambda^2(1-\lambda)^2)
\]
shows, at every finite place away from 2, that both \(\lambda\) and \(1-\lambda\) have valuation zero: a positive valuation of either produces a pole, and a negative valuation of \(\lambda\) also produces a pole. Conjugating supplies the same for \(1+\lambda\). Hence \(a,1-a\) are rational units away from 2. In the reduced fraction \(a=u/v\), the three pairwise coprime numbers \(u,v,v-u\) have absolute values powers of 2. At least two have absolute value 1, giving \(a=-1,2,1/2\). Inversion identifies the last two for \(j\).

For \(a=-1\) the good ordinary reductions \((r,\lambda,t)=(5,2,-2),(13,5,-2)\) have distinct Frobenius fields \(\mathbb Q(i),\mathbb Q(\sqrt{-3})\). For \(a=2\), use \((7,3,4),(17,6,6)\) and the fields \(\mathbb Q(\sqrt{-3}),\mathbb Q(\sqrt{-2})\). In each case the prime-field trace \(t\) is obtained by the elementary Legendre cubic point count. A characteristic-zero CM field injects into the endomorphism algebra of both ordinary reductions, which is precisely the corresponding imaginary quadratic Frobenius field. This contradiction settles the remaining cases. The result concerns a rational characteristic-zero radicand. It leaves open input-dependent congruences and reductions of higher-degree parameters. [Deuring reduction theorem](https://math.rice.edu/~av15/Files/Deuring.pdf)

## Coverage using a larger algebra

There is a conditional all-input reduction if the proposed evaluator accepts arbitrary specified finite free algebras and returns a unimodular projective pair for the cancelled value at every native residue field. This assumption is stronger than a scalar or prescribed quadratic-address evaluator. For a supplied negative fundamental discriminant \(\Delta\), put \(P=H_{\Delta}^{\mathrm{class}}\), \(h=\deg P\), \(B=L^2(1-L)^2,\ T=256(1-L+L^2)^3\). Form the algebra with defining polynomial \(B^hP(T/B)\). Its degree is \(6h\) and its leading coefficient \(256^h\) is a unit at odd moduli, so it can be made monic. At every prime \(r>3,\ r\nmid\Delta\), all residual roots are smooth Legendre parameters. Deuring reduction makes all their curves ordinary if \(\chi_r(\Delta)=1\) and supersingular if it is \(-1\). Thus the determinant of multiplication by the first coordinate of the reported projective pair is zero modulo an inert prime and a unit modulo a split prime. This conclusion survives repeated roots in the reduction of the class polynomial. In a finite-dimensional commutative algebra over a field, an element is a unit exactly when it is so in every residue field. Changing either local representative by a unit has no effect on the gcd test. [Deuring reduction theorem](https://math.rice.edu/~av15/Files/Deuring.pdf)

Strip small primes and perfect powers first. If \(n\) has distinct native bases \(p,q\), the real character \((\cdot/pq)\) is nonprincipal. Under ERH, Bach's theorem guarantees a positive integer \(b=O((\log n)^2)\), coprime to \(pq\), outside its kernel. Try \(\Delta=-4\) and the fundamental discriminants of \(\mathbb Q(\sqrt{-b})\) for integers throughout this range. A proper gcd found while constructing the menu is already a factor. If \((-1/pq)=1\), the negative squareclass of the successful \(b\) has symbol \(-1\) modulo \(pq\); if \((-1/pq)=-1\) the first candidate suffices. The determinant test will split two sites without having to identify them in advance, also when \(n\) has repeated prime factors. Constructing each class polynomial has cost polynomial in numerical \(|\Delta|\): enumerate reduced forms, use the exponentially convergent complex \(j\)-expansion at their points and round the integral coefficients using certified enclosures. Reduced-form points satisfy \(\Im\tau\ge\sqrt3/2\); there are polynomially many forms and \(\log(2+|j(\tau)|)=O(\sqrt{|\Delta|})\), hence polynomially many bits of working precision suffice. Each remaining determinant and gcd has polynomial bit cost in the written input. Under ERH the full menu therefore costs polynomial in \(\log n\) outside the stipulated evaluator. A supplied small separating discriminant suffices without ERH. This construction prices the helpers and the factor test. It does not implement the hidden-characteristic projective evaluation. [Bach, *Explicit bounds for primality testing and related problems*, Theorems 2–3](https://doi.org/10.1090/S0025-5718-1990-1023756-8) · [Enge, complex-analytic class-polynomial computation](https://arxiv.org/abs/cs/0601104)

## Finite checks

The registered checker compared full Landen polynomial identities at 52 primes from 5 through 251. At the 51 primes other than 7, it verified each of the three native ratios and invertibility of the derivative, including split quadratic algebras. The ordinary \(\sqrt{-1}\) coefficient was checked at 49 primes; the cross-multiplied identity was also checked at the two supersingular primes. Across 57 composite inputs and 342 native address cases, the raw Lucas factor was a unit in 259 cases, identically zero in 73, and a nonzero zero divisor in 10. The \(-15\) class-polynomial check included inert reductions at 7, 11 and 13 with repeated roots. All of these computations used the named small residue primes to grade the identities. They did not obtain the native reduced pair at an unknown prime.

