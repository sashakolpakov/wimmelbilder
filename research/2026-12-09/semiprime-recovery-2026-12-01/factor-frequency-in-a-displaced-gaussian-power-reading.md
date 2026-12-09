# The factor frequency in a displaced Gaussian power reading

The ordinary \(N\)-th Fourier coefficient of a squared Gaussian reading can be computed in polynomial bit time when two further Fourier labels specify a displacement. The computation sums a Gaussian along one integer line. An original factor pair contributes to this coefficient precisely when one of its signed coordinates equals the specified displacement coordinate. This distinction concerns which terms the computed coefficient contains. The coefficient can be nonzero even when neither coordinate is a factor. [The original Gaussian factor reading](equal-strength-fourier-labels-at-every-factor-ratio.md)

## The three exact Fourier averages

Let \(N\ge2\), \(e(t)=\exp(2\pi i t)\), and
\[
 W(x)=\tfrac12 e^{2\pi}\exp(-\pi\|x\|^2/N),\qquad
 F_a(\alpha,w,z)=\sum_{x=(m,j)\in\mathbb Z^2}W(x)e(a m j\alpha+mw+jz).
\]
The phase speeds \(a,b\), the harmonic \(C\), and the displacement \(v=(h,k)\) are signed integers. Allow rational marks \(\eta,\xi\). With ordinary normalized Lebesgue measure on the three unit circles, form
\[
 I=\int F_a(\alpha,w,z)\,
       \overline{F_b(\alpha,w+\eta,z+\xi)}
       e(-C\alpha-hw-kz)\,d\alpha\,dw\,dz .
\]
For \(a=b=1\) and \(\eta=\xi=0\) the integrand before demodulation is the squared modulus. The Gaussian sums are absolutely convergent, including their product. Integrating first in \(w,z\) selects the second index \(x-v\). Integration in \(\alpha\) then gives exactly
\[
 I=\sum_{\substack{m,j\in\mathbb Z\\
              a m j-b(m-h)(j-k)=C}}
      W(m,j)W(m-h,j-k)e\bigl(-(m-h)\eta-(j-k)\xi\bigr).                 \tag{1}
\]
In particular the prefactor in each summand is \(e^{4\pi}/4\). No radial multiplier is applied to the output coefficient.

## Computing a displacement when the speeds agree

Suppose \(a=b\ne0\). If \(a\nmid C\) the answer is zero. Otherwise the equation in (1) is
\[
                         km+hj=C/a+hk.                                  \tag{2}
\]
For \(v\ne0\) set \(g=\gcd(|h|,|k|)\). The line contains an integer point exactly when \(g\mid C/a+hk\). Extended Euclid then gives one such point \(x_0\) and all the others are \(x_0+t d\), \(t\in\mathbb Z\), with \(d=(h,-k)/g\).

The identity
\[
 \|x\|^2+\|x-v\|^2=2\|x-v/2\|^2+\|v\|^2/2
\]
reduces (1), up to a constant phase and a nonnegative prefactor at most \(e^{4\pi}/4\), to
\[
 \sum_{t\in\mathbb Z}e^{-\pi s(t-t_0)^2}e(\theta t),\quad
 s=2\|d\|^2/N,\quad t_0=-\langle x_0-v/2,d\rangle/\|d\|^2,\quad
 \theta=-d_1\eta-d_2\xi .
\]
The exponential in the prefactor is determined by the squared distance from \(v/2\) to the line, a rational number. For \(s\ge1\) sum directly near \(t_0\). For \(s<1\), Poisson summation gives
\[
 s^{-1/2}\sum_{\nu\in\mathbb Z}
 e^{-\pi(\nu-\theta)^2/s}e((\theta-\nu)t_0).
\]
In either sum, clipping at distance \(R\) from its center costs \(O(R+1)\) terms and incurs absolute error \(O((1+\sqrt N)e^{-cR^2})\) for an absolute \(c>0\). Indeed \(s\ge 2/N\), and on the chosen side the Gaussian parameter is at least one. Thus \(R\asymp\sqrt{B+\log(2N)+1}\) with a sufficiently large constant gives error below \(2^{-B-1}\). Rational phases can be reduced modulo one before numerical evaluation, and a sufficiently large negative real exponent can be discarded at the same error budget. Rounding the retained elementary terms with \(O(B+\log(2N)+\log(2R))\) guard and output bits suffices. The bit cost is polynomial in \(B\) and the binary input lengths.

For \(v=0,\ a=b\), the coefficient vanishes unless \(C=0\). At \(C=0\) the two coordinates separate into unary Gaussian sums. When \(a=b=0\), the same separation holds for any displacement at \(C=0\), and the other harmonics vanish. This also gives polynomial bit cost in the exceptional cases.

## Unequal speeds and the arithmetic test for a factor pair

Write \(A=a-b\ne0\). The equation in (1) becomes
\[
                      (A m+b h)(A j+b k)=A C+a b h k.                   \tag{3}
\]
For nonzero right side \(D\), each signed divisor \(d\) of \(D\) gives at most one pair, by testing \(d\equiv b h\pmod{|A|}\) and \(D/d\equiv b k\pmod{|A|}\). With a supplied factorization of \(|D|\), (1) costs \(O(\tau(|D|))\) terms, with polynomial bit cost per term including \(\lceil\log_2(2\tau(|D|))\rceil\) summation guard bits. Computing that factorization is a separate expense. For \(D=0\) there are at most two coordinate lines with an integral fixed coordinate. Sum each by the unary procedure and subtract their intersection once if both exist.

Now take \(N=pq\) with distinct primes. Consider an ordered, signed proper-factor pair \((m,j)\) with \(mj=N\). For \(b\ne0\), (1) retains it exactly when
\[
             km+hj=L,\qquad L=(C-(a-b)N)/b+hk .                        \tag{4}
\]
A nonintegral \(L\) rules it out. If \(k\ne0\), the original factor \(m\) must be an integral root of \(k m^2-Lm+hN=0\). Test the discriminant for being a square, test exact division, and verify \(|m|\) as a proper divisor of \(N\) and (4) with \(j=N/m\). If \(k=0,\ h\ne0\), test \(j=L/h\) directly. These tests cover both signs and both orders. In the main case \(a=b=1,\ C=N\), (4) reduces on \(mj=N\) to \((m-h)(j-k)=0\). Thus the factor contributions come exactly from the axes of the second row. Deleting both axes of that row deletes all such contributions. The zero displacement and \(b=0\) cases only test the original product constraint \(C=(a-b)N\) on the factor pairs.

## How many displacements suffice?

For any explicitly generated bank with \(b\ne0\) and \((h,k)\ne(0,0)\), testing (4) costs polynomial bit time per entry in addition to the bank generation cost. If such a bank covers a proper-factor pair on every input, these tests already give a factoring algorithm with that same overhead. In particular, a guaranteed \(O(\log N)\)-entry bank generated in polynomial time would give polynomial-time factoring on the promised semiprimes.

There is a direct population bound for affine parameterizations. Fix \(X\) and a list of \(H\) choices in which \(a,b,h,k,C\) are each affine functions of \(N\) with rational coefficients fixed throughout \(X\le p<q\le2X\). Use an entry only where its values are integral, \(b\ne0\), and its displacement is nonzero. Consider the orientation \(m=P,j=Q,N=PQ\). Equation (4), after multiplication by \(b\), is a polynomial equation in \(P,Q\) of total degree at most six. It is a nonzero polynomial for every entry that can be used. Indeed, if it vanished identically, set \(Q=t/P\) with \(P,t\) indeterminates. The coefficients of \(P\) and \(P^{-1}\) in the resulting Laurent polynomial would force \(b(t)k(t)=b(t)h(t)t=0\). This would give identically zero displacement. Reversing signs or exchanging the coordinates gives the same argument.

A nonzero bivariate polynomial of total degree \(d\) has at most \(d|S|\) zeros on \(S^2\) for a finite set \(S\) of rational numbers. To see this, take the coefficient of its highest power \(Q^i\). It vanishes at at most \(d-i\) values of \(P\); the other fibers have at most \(i\) roots each. Taking \(S\) to be the primes in \([X,2X]\) gives \(O(H|S|)\) covered prime pairs across all four orientations. The prime number theorem gives \(|S|\asymp X/\log X\). Thus the covered fraction is \(O(H\log X/X)\), which tends to zero for \(H=O(\log X)\). This estimate allows the affine coefficients to change between dyadic ranges. For more general input-dependent choices, (4) gives the per-entry verification and charges the cost of producing the choices.
