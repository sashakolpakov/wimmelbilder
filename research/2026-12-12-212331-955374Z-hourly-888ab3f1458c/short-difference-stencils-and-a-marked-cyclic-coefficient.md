# Short difference stencils and a marked cyclic coefficient

Alexander Kolpakov — Thanksgiving 2026

A cyclic system of numerical dimension \(n\) can encode the quadratic characters at the prime factors of \(n\). Here we compute one coordinate for a family of shorter difference operators by reversing the polynomial elimination. With difference order \(d\), the operational determinant has size \(d\), even when the cyclic length is supplied in binary. We determine which prime powers divide that determinant, compute its quotient at bounded precision, and count the native zero values of the resulting marked coordinate. A short difference operator can give a different answer from the high-order operator at the same address. [The local residue and the high-order cyclic system](https://github.com/sashakolpakov/wimmelbilder/blob/0e64a8d6d13c6fbd54266cc4ecad3b3afeb86536/research/2026-12-12-210920-401648Z-hourly-7f682abbac1e/a-single-local-residue-and-a-cyclic-linear-system-for-integer-factorization.md)

## Computing a coordinate with an order-d determinant

Let \(n>1\) be odd, \(d\ge1\), and use the cyclic algebra \(\mathbb Q[S]/(S^n-1)\). For the computations below remove small primes through \(d+1\) first, returning a proper factor on contact. Thus every native prime \(r\mid n\) satisfies \(r-1>d\), and \(d<n\). Define
\[
 F=X^n-1,\qquad D=(X-1)^d-n,\qquad K_d=n/(n-(S-1)^d).
\]
Write \([S^j]\) for the coefficient in the canonical representative of degree less than \(n\). Given \(0\le j<n\), the algorithm computes \(n[S^j]K_d\) modulo \(n^B\) in bit work polynomial in \(d,B,\log n\). The same bound gives \([S^0]K_d V\) for the following marked vector, with a unit \(a\) lifted to an integer, charging the bit length of the supplied lift in addition to the stated cost. Put \(L=(n-1)/2\), set \(V_0=1-a^L\), set \(V_{-j}=(a-1)a^{(j-1)/2}\) for odd \(0<j<n\), and set the remaining entries to zero. The subscripts are cyclic. These coefficients sum to zero over the integers. This choice of lift matters because the separate coefficients of \(K_d\) need not be integral.

For the local determinant calculation write \(n=r^v m\) with \(r\nmid m\). Among the \(n\)-th roots of unity in an algebraic closure of \(\mathbb Q_r\), precisely the \(r^v\)-th roots reduce to 1. At \(\zeta=1\) the valuation of \(D(\zeta)\) is \(v\). For \(\zeta\) of order \(r^i\), \(1\le i\le v\), one has \(v_r(\zeta-1)=1/\varphi(r^i)\), by the Eisenstein polynomial \(\Phi_{r^i}(1+X)\). Consequently
\[
 v_r(D(\zeta))=d/\varphi(r^i)<v .
\]
There are \(\varphi(r^i)\) such roots at that level. All other roots have unit \(D(\zeta)\). This proves
\[
 v_r\big(\operatorname{Res}(D,F)\big)=v(d+1).
\]
In particular the resultant is nonzero and its quotient by \(n^{d+1}\) is a unit modulo \(n\).

For the weighted output with \(V(1)=0\), Fourier inversion gives
\[
 [S^0]K_d V = \frac1n\sum_{\zeta^n=1}K_d(\zeta)V(\zeta).
\]
The \(\zeta=1\) term vanishes. For all other \(\zeta\), each summand after division by \(n\) has valuation at least \(-d/(r-1)>-1\), since \(V\) has integer coefficients. The sum is rational and its valuation is integral, so it is integral at \(r\). For an individual coefficient the same holds after multiplying by \(n\), since \(K_d(1)=1\) and the other eigenvalues of \(K_d\) have positive valuation. In particular \(n[S^j]K_d\equiv1\pmod r\).

To compute the result let \(Y\) denote the canonical representative of \(K_d V\). Over \(\mathbb Q[X]\) there is a polynomial \(H\) of degree less than \(d\) satisfying
\[
                 nV+DY=FH,\qquad Y(0)=\frac{-H(0)-nV(0)}{D(0)} .
\]
In the rank-\(d\) algebra with defining polynomial \(D\), compute the multiplication matrix of \(F\) and replace its first column by the coefficients of \(nV\). The ratio of the two determinants, with the replacement determinant on top, is \(H(0)\). Its denominator before cancellation is \(\operatorname{Res}(D,F)\). Because \(D(0)=(-1)^d-n\) is a unit at every native prime and \(Y(0)\) is integral there, the numerator is divisible by \(n^{d+1}\). Compute both determinants modulo \(n^{B+d+1}\), divide their canonical representatives by \(n^{d+1}\), and invert the second result modulo \(n^B\). This gives the marked coordinate. For the individual output take \(V=nS^{(-j\bmod n)}\). The inputs \(F,V\) modulo the monic \(D\) use binary powers and, for the mark, a binary geometric sum. In particular the mark polynomial is
\[
 1-a^L+(a-1)X^2a^{L-1}\sum_{i=0}^{L-1}(X^2/a)^i .
\]
Only the unit \(a\) requires inversion here. Determinants can be taken on integral lifts of the small matrices and then reduced. Their entries have \(O((B+d)\log n)\) bits. This proves the claimed bit bound without constructing a length-\(n\) vector. It is an instance of the classical norm description of a resultant in a quotient algebra. [Bostan, Flajolet, Salvy and Schost, *Fast Computation of Special Resultants*](https://cs.uwaterloo.ca/~eschost/publications/BoFlSaSc05.pdf)

## Computing with one extra digit

There is also a direct cancellation in the same small algebra. This argument emerged in an independent arithmetic review. Write \(t=X-1\), so that \(t^d=n\), and set
\[
 W=\sum_{j=0}^{n-1}(1+t)^j,\qquad U=W/n,\qquad F=ntU.
\]
The coefficient of \(t^{k-1}\) in \(U\) before reduction is \(\binom{n-1}{k-1}/k\) for \(1\le k\le n\). If \(r^u\mid k\) with \(u>0\), then \(k-1\ge r^u-1\ge u(r-1)>ud\). Reducing \(t^{k-1}\) supplies the factor \(n^{\lfloor(k-1)/d\rfloor}\), which cancels every native prime in the denominator. When \(k>1\) contributes to the constant coefficient, \(d\mid k-1\) and this factor has strictly higher \(r\)-valuation than \(k\), also when \(u=v_r(k)=0\). Thus the reduced coefficients of \(W\) are all divisible by \(n\) as integers, and the reduced constant coefficient \(U_0\) is 1 modulo each \(r\mid n\).

Compute \(W\) by binary summation modulo \(n^{B+1}\), divide its reduced coefficients by \(n\), and work henceforth modulo \(n^B\). Since \(t^{dB}=0\), the inverse is the finite sum
\[
 U^{-1}=U_0^{-1}\sum_{j=0}^{dB-1}(1-U/U_0)^j .
\]
For the zero-sum mark, reduce \(V(1+t)=\sum_{i<d}v_i t^i\) at the extra precision. Its unreduced constant is zero, so \(n\mid v_0\), and division by \(t\) gives
\[
 V/t=\sum_{i=1}^{d-1}v_i t^{i-1}+(v_0/n)t^{d-1}\pmod {n^B}.
\]
For \(V=nX^e\), use \(V/t=t^{d-1}(1+t)^e\). In either case \(H=(V/t)U^{-1}\) in the small algebra. Convert its canonical coefficients in \(t\) to \(H(0)\) in the original \(X\)-coordinate by evaluating their polynomial at \(t=-1\), then apply the displayed formula for \(Y(0)\). Each computation uses polynomial work in \(d,B,\log n\) at precision at most \(n^{B+1}\), including binary powering for the two sums. Conditioning this procedure on the small-prime guard requires only trial divisions through \(d+1\).

## The short Taylor computation

An independent procedure computes the same quantities with a short series. It is enough here that \(r-1>d(B+1)\) for all native primes. For a cyclic weight \(V\) write
\[
 P(z)=\sum_{j=0}^{n-1} V_{-j}z^{n-1-j}.
\]
With \(V_{-j}=1\) at a single index this means \(P(z)=z^{n-1-j}\). The coefficient of \(X^{s-1}\) in
\[
 \frac{nP(1+X)}{(1+X)^n-1}-\frac{P(1)}X
\]
is \(-\sum_{\zeta^n=1,\;\zeta\ne1} V(\zeta)/(\zeta-1)^s\). Indeed summing \(\zeta^{-j}/(z-\zeta)\) gives \(nz^{n-1-j}/(z^n-1)\), and the \(\zeta=1\) pole is removed explicitly. Expanding the other eigenvalues of \(K_d\) geometrically therefore gives \(n[S^0]K_d V\) as \(P(1)\) plus the sum of these coefficients at \(s=kd\) multiplied by \(n^k\), \(k\ge1\). For the zero-sum mark omit the initial term and multiply by \(n^{k-1}\) to obtain the unscaled answer. In the latter series each term of index \(k\ge B+1\) has valuation at least \((k-1)v-kd/(r-1)>(Bv)-1\). The bound increases with \(k\), and each term is rational. Thus truncation after \(B\) terms suffices modulo \(n^B\). Normalize the denominator by \(nX\) before inverting its unit series. Through degree \(dB\) the coefficients of this denominator are \(\binom{n-1}{i}/(i+1)\), with all required small denominators invertible by the guard. The resulting calculation also has polynomial cost in the written parameters and \(d,B\).

## How often can the short coordinate vanish?

For \(d=1\), on \((a(a-1),n)=1\) and with every prime factor at least five, one gets
\[
                (a-1)[S^0]K_1V\equiv 2a^{(n+1)/2}-a-1\pmod n .
\]
For example the first Taylor term is \(P'(1)=-\sum jV_{-j}\); summing the differentiated geometric progression gives the formula. For any exponent \(k\), the roots of \(2x^k=x+1\) in \(\mathbb F_r^*\) have distinct ordered nontrivial ratios. If both \(x\) and \(tx\) are roots with \(t\ne1\), then \((t^k-t)x=1-t^k\), which determines at most one \(x\). The number of roots \(s\) satisfies \(s(s-1)\le r-2\). A uniform unit therefore gives a local zero with probability \(O(r^{-1/2})\). The high-order sign coordinate instead vanishes on every native square.

There is a corresponding algebraic check for each fixed \(d\). Suppose \(r>2d+1\), and exclude \(a=0,1\) as above. Set \(z=1+X\), \(k=d-1\), and write the following as truncated rational Taylor expressions over \(\mathbb Q\):
\[
 H=\frac{X}{z\log z},\qquad
 F_j(a)=[X^k]\frac{H z^j}{z^2-a}\quad(j=0,1).
\]
For the zero-sum mark its reduction modulo \(r\) is
\[
       [S^0]K_d V=F_1(a)+aF_0(a)-a^{L+1}(F_1(a)+F_0(a)).
\]
To see this, the normalized cyclotomic denominator through degree \(d\) reduces to \(\log(1+X)/X\) because \(n=0\bmod r\). Also
\[
 P(z)=(1-a^L)z^{n-1}+(a-1)(z^n-a^L z)/(z^2-a).
\]
Use \(z^n=1\bmod (r,X^{d+1})\) and cancel \(X=z-1\) in the first Taylor term. All later terms vanish by the preceding bound with \(B=1\).

Away from zeros of the denominator, a zero therefore requires \(a^L=R_d(a)\), where
\[
 R_d(a)=\frac{F_1(a)+aF_0(a)}{a(F_1(a)+F_0(a))}.
\]
Its degree is \(O(d)\), since the denominator of each extracted coefficient divides \((1-a)^d\). In characteristic zero it has a simple pole at zero. Indeed \(F_1(0),F_0(0)\) are integrals over \(0\le t\le1\) of \(\binom{t-2}{k},\binom{t-3}{k}\), respectively, by \(X/\log(1+X)=\int_0^1(1+X)^t\,dt\). These integrals are nonzero and have the same sign. At infinity the numerator tends to \(-[X^k]H\), which is nonzero by the same integral with \(t-1\); the denominator remains bounded. Thus \(R_d\) cannot be a monomial. The conclusions persist at all sufficiently large primes for fixed \(d\), or can be tested after reduction using these explicit rational coefficients. Native exceptions in this last assertion are not covered by a characteristic-independent constant for varying \(d\).

For any such native field let \(D'\) bound the reduced degree of \(R_d\). Its divisor has a finite nonzero zero or pole over the algebraic closure. There are at most \(2D'\) multipliers \(t\in\mathbb F_r^*\) that can preserve this divisor, since the orbit of that one point must lie in its support. For every other \(t\), clearing the nonzero rational equation \(R_d(tX)=t^L R_d(X)\) gives at most \(2D'\) common addresses. Counting ordered pairs yields \(s(s-1)\le 2D's+2D'r\). The omitted roots of the displayed unreduced denominator contribute at most \(O(d)\) additional addresses. Thus the native zero count is \(O(d+\sqrt{dr})\) on the stated good primes. For bounded \(d\) on balanced semiprimes this bounds the success probability of a direct gcd of the short coordinate on a uniform guarded address. The claim prices precisely that coordinate and gcd rule. The large-order projection in the earlier result uses \(M\ge 2v r^v\) at every native site; substituting a very large \(d\) into this rank-\(d\) contractor does not give the requested input-bit cost.

## Executable checks

Against dense rational cyclic inversions, the rank-\(d\) method passed 360 individual-coefficient comparisons and 7,122 marked comparisons. Under the stronger Taylor guard both methods agreed in 160 individual and 3,880 marked comparisons. All 420 prime-exponent Sidon checks passed. The largest observed root set had size four.

A separate registered sign comparison retained every admissible address on its eight small inputs at widths passing the first-term Taylor guard. Of 1,940 trials, 960 had a mixed high-order sign target. The short-coordinate gcd returned a proper divisor in 310 trials, including 154 of those mixed cases. On a fixed 239-bit composite, widths 1, 2, 4 and 6 were tested at eight public addresses each, with precision \(n^2\). The two independent binary computations agreed on all 32 residues. All 32 gcds were one, including the eight calls with a mixed sign target. The production contractions used only the unfactored modulus, width, address and precision; the known native primes graded the outcome separately. These fixed tests are finite comparisons with the dense system and the native formula. They give no estimate of the population success rate beyond the proved uniform-address bounds.

The one-extra-digit implementation matched the determinant on all 360 small individual coefficients and 7,122 small marked coefficients. It also reproduced all 32 marked residues on the 239-bit input and agreed at 40 additional prescribed individual positions.
