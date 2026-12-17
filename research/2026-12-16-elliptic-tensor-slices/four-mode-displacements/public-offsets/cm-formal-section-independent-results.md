# Independent native check of the literal elliptic multiplication coefficient

The complete prime-field jets of \([N](t)\) and their ordinary and quadratic substitutions agree with the modulus-only finite solver on all 40 frozen inputs. This checks 160 coefficient pairs, 320 scalar coordinates, all 40 first nonzero degrees and their gcds, and all 40 counts of nonzero coefficients. The grader used the supplied prime factors and took 0.404 CPU seconds for the native computations. It does not provide an input-only compressed coefficient algorithm.

## A local group-law computation

Work on \(E:y^2=x^3-x\) at the identity with \(t=-x/y\). Set \(z=t^4,\ X=t^2 x,\ Y=t^3 y\). The formal origin arc has \(X=(1+\sqrt{1+4z})/2,\ Y=-X\). The grader computes this square root by Newton iteration over the native field. All computations retain exactly \(1+\lfloor(N-1)/4\rfloor\) powers of \(z\).

For regular intermediate multiples with normalized coordinates \((X,Y),(U,V)\), the scaled chord slope \(m\) is \((V-Y)/(U-X)\) when the denominator is a unit. If the leading abscissas agree instead, use \(m=(U^2+UX+X^2-z)/(V+Y)\), including the tangent case. The sum has coordinates \(m^2-X-U,\ m(X-X_{\rm sum})-Y\). At a native prime \(p\mid N\), use binary double-and-add to obtain \(Q=[q]P\) and \([p-1]Q\), where \(q=N/p\). Since \(q<2p\) on this finite panel, none of the intermediate binary multipliers is a multiple of \(p\). This ensures that the selected intermediate denominators are units.

For the final sum those points are nearly opposite. With \((X,Y)=[p-1]Q\), \((U,V)=Q\), \(H=U-X,\ R=V-Y,\ S=R^2-(X+U)H^2\), the *actual* returned formal parameter is
\[
 t([N]P)=t\,\frac{SH}{RS-RXH^2+YH^3}.
\]
The final denominator has nonzero constant coefficient since \(R\) does. No inverse of \(H\), division by \(N\), division polynomial, or formal logarithm is used.

The grader first computes every coefficient, then checks that all observed nonzero exponents are multiples of \(p\). To substitute \(t=U/(1-cU)\), put \(V_0=U^p\); then \(t^p=V_0/(1-c^pV_0)\). Evaluate the tabulated native coefficients by Horner in \(V_0\) through degree \(q\). For \(c=a+bs\), \(s^2=D\), arithmetic takes place directly in the two-coordinate algebra, including nilpotent and split specializations. This calculation uses no ordinary-field root extraction or binomial sum for the substitution.

## Frozen observations

| Cohort | Inputs | Split at \(c=0\) | Split at \(c=1\) | First quadratic arc | Second quadratic arc | First nonzero degree/leading gcd splits |
|---|---:|---:|---:|---:|---:|---:|
| One ordinary and one supersingular prime | 24 | 0 | 23 | 24 | 24 | 24 |
| Two ordinary primes | 8 | 1 | 0 | 0 | 0 | 8 |
| Two supersingular primes | 8 | 0 | 0 | 0 | 0 | 8 |

At \(N=4{,}819=61\cdot79\), the linear-arc coefficient is 474, reducing to 47 and 0. The first quadratic coefficient is \(1580+1422s\) with coordinate gcd 79. The single mixed \(c=1\) miss was \(391=17\cdot23\). Across the eight supersingular products the first nonzero degrees ranged from 49 to 2,209, although the degree-\(N\) coefficient vanished for all four arcs.

## A conditional all-ratio receiver

For an arbitrary mixed product \(N=rs\), with \(s\) ordinary and \(r\) supersingular, the reduction at \(s\) of the literal degree-\(N\) coefficient equals \(P(c^s)\), where \(P\in\mathbb F_s[X]\) has degree exactly \(r-1\). Indeed \([N](t)=\sum_{j\ge1}\gamma_j t^{sj}\) at \(s\), with \(\gamma_1\ne0\). After the substitution the term \(j=1\) gives the indicated top coefficient; all \(j>1\) have lower degree. The reduction at \(r\) vanishes for every \(c\) because all exponents after substitution are multiples of \(r^2\nmid N\).

One logarithmic-degree public algebra suffices. Draw a uniform monic \(f\) of degree \(m=2\lceil\log_2 N\rceil+2\) over \(\mathbb Z/N\), use \(c=S\) in \((\mathbb Z/N)[S]/f\), and receive the \(m\) coordinates of this single formal coefficient. At \(s\) the events of containing a particular irreducible factor of degree \(j>m/2\) are disjoint even across different degrees. For degree \(j\) there are at least \(s^j/(2j)\) such monic irreducibles (by the finite-field Möbius count in this range), and at most \((r-1)/j\) divide \(P(S)\). As \(s^j>2r\) by a large margin for the chosen \(m\), summing the good probabilities \(s^{-j}\) gives an absolute positive constant. The factor divides \(P(S^s)\) exactly when it divides \(P(S)\). Whenever a good large factor is present, the surviving coefficient is nonzero at \(s\); all coordinates remain zero at \(r\), so their gcd with \(N\) gives \(r\). This is a receiver assuming access to the high-degree coefficient over the written algebra. No extension-degree or factor-label oracle is used by the verifier.
