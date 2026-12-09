# Factor recovery from three detuned Fejér readings

Write \(C_j=(1-3^{-j})\zeta(j)\). Fix the orders \((18,2)\) in the positive Fejér reading
\[
 R_H(\alpha)=4\sum_{\substack{x,y\ge1\\3\nmid xy}}x^{-18}y^{-2}K_H(xy\alpha),
 \qquad K_H(t)=H^{-1}\left|\sum_{j=0}^{H-1}e^{2\pi ijt}\right|^2 .
\]
Fix \(k\ge2\) integral and \(\gamma>1/(2k)\). For every sufficiently large power of three \(H\), put \(P=H^k\). Suppose a source returns \(R_H(d/P)\) to raw absolute error one on all but at most \(C_0 P^{1-\gamma}\) unit strides modulo \(P\). A randomized source may instead achieve this accuracy with probability at least \(3/4\) on each good stride on fresh calls. The exceptional set can depend on \(H\). Require a uniform call budget and effective constants, including the initial aperture cutoff. Then there is a Las Vegas reduction of complete factorization to this source with polynomial input-bit overhead. For \(P=H^2\) the condition is \(\gamma>1/4\).

The reduction uses three correlated strides near the same reduced fraction \(a/b\). The first scaled detuning \(u=Hb(d/P-a/b)\) ranges over an interval of fixed positive length. The three readings remove its dependence through an exact Fourier average. The resulting arithmetic integer has scale \(m^{20}\) on a target \(m\). The centered order-\((10,2)\) receiver uses scale \(m^{10}\). The prime-padding and finite-field arguments below adapt those of the [centered Fejér receiver](prime-padded-fejer-readings-and-factor-recovery.md) and the [fixed-order grid receiver](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md).

## A uniform finite-aperture estimate

Take \((a,b)=1\), \(3\nmid b\), \(H\ge\max(2,b^2)\) and \(\alpha=a/b+u/(Hb)\), with \(|u|\le1\). Write \(\operatorname{sinc}(z)=\sin(z)/z\), with value one at zero. Define
\[
 G(t)=\sum_{3\nmid j,\ j\ge1}j^{-2}\operatorname{sinc}^2(\pi jt),\qquad
 T_b(u)=\sum_{3\nmid d,\ d\ge1} d^{-16}k_d^{-2}G(k_d u),\qquad
 k_d=d/(d,b).
\]
Then
\[
 \left|\frac{b^2}{4H}R_H(\alpha)-T_b(u)\right|\le24\,b^2/H. \tag{1}
\]
To see this, the coefficient of \(K_H(n\alpha)\) in \(R_H/4\) is \({\bf1}_{3\nmid n}n^{-2}\sum_{d\mid n}d^{-16}\le2n^{-2}\). For \(b\nmid n\) and \(n|u|\le H/2\), the distance to the nearest integer is at least \(1/(2b)\), so \(K_H(n\alpha)\le b^2/H\). The other nonmultiples contribute at most \(8|u|\) before the normalization \(b^2/H\), by \(K_H\le H\) and the inverse-square tail. Thus the normalized contribution of nonmultiples is at most \(4b^4/H^2+8|u|b^2/H\).

For \(n=bj\), the normalized kernel is \(K_H(ju/H)/H\) against the weight \({\bf1}_{3\nmid j}j^{-2}\sum_{d\mid bj}d^{-16}\). If \(|ju/H|\le1/2\), replacing this kernel by \(\operatorname{sinc}^2(\pi ju)\) costs at most \(H^{-2}\) pointwise. Indeed \(0\le\csc^2 x-x^{-2}\le\pi^2/12<1\) for \(0<|x|\le\pi/2\), by \(|\sin x|\ge2|x|/\pi\) and \(1-\sin x/x\le x^2/6\). The remaining two kernels lie in \([0,1]\). The weighted error is at most \(4/H^2+8|u|/H\), with an empty outer range at \(u=0\). Since \(d\mid bj\) exactly when \(k_d\mid j\), the replacement sum equals \(T_b(u)\). These bounds give (1).

## An exact average at three offsets

Put \(W(t)=t^2G(t)\). Its absolutely convergent series
\[
 W(t)=\frac{1}{2\pi^2}\sum_{3\nmid j,\ j\ge1}\frac{1-\cos(2\pi jt)}{j^4}
\]
gives a Lipschitz constant at most \(\zeta(3)/\pi<1\). All \(k_d\) are ternary units. The three translates of \(W(k_du)\) by \(k_d\ell/3\), \(0\le\ell\le2\), have mean \(C_4/(2\pi^2)\), since every cosine frequency \(jk_d\) is prime to three. Consequently
\[
 \frac13\sum_{\ell=0}^2 (u+\ell/3)^2T_b(u+\ell/3)
 =\frac{C_4 C_{20}}{2\pi^2} A(b),
 \qquad
 A(b)=\sum_{e\mid b}\frac{J_4(e)}{e^{20}}. \tag{2}
\]
Here \(J_4(e)=e^4\prod_{p\mid e}(1-p^{-4})\). In fact \(u^2 T_b(u)=\sum_d d^{-16}k_d^{-4}W(k_d u)\), which is globally Lipschitz with constant at most \(\zeta(16)<2\). The constant from the average is proportional to \(\sum_d d^{-20}(d,b)^4=C_{20} A(b)\), by \(\sum_{e\mid t}J_4(e)=t^4\). The sums indexed by \(d\) here are over positive ternary units.

The identical measurement can be made with residual values \(R_H-C_{18}V\), where \(V=4\sum_{3\nmid n,\ n\ge1}n^{-2}K_H(n\alpha)\). Add back \(C_{18}V\) at each stride before (1). The exact rational \(V/\pi^2\) costs polynomial bit time. If a normalized ratio is supplied, multiply by the computed \(V\) and charge the precision required for raw error one. [Evaluation of the Fejér majorant](adaptive-fejer-evaluation-on-uniform-strides.md)

## Correlated ternary strides

Remove factors two and three from the factorization input. For a target \(m\) prime to six, choose a fixed integer \(B>\max(32,12/(k\gamma-1/2))\). Use the least power of three \(H\ge(2m)^B\), set \(P=H^k\), and put
\[
 R=\left\lfloor\frac{\sqrt H}{4096m^{11}}\right\rfloor .
\]
When \(m=n,n^2\) are required at the same stage, choose \(H\) from \(n^2\) once and compute \(R\) separately for each target. For sufficiently large \(m\), \(R>m\) and \(R\ge\sqrt H/(8192m^{11})\). Draw a uniform prime \(r\in[R,2R)\), set \(b=mr\), and draw a uniform unit \(a\bmod b\). Draw a uniform unit integer \(d_0\) satisfying
\[
 \frac1{12}\le u=Hb(d_0/P-a/b)\le\frac16 .
\]
These draws use primality tests, gcds and exact rational interval endpoints in expected polynomial bit work. There are at least \(R/(4\log R)\) eligible primes for all sufficiently large \(R\), \(b/\varphi(b)\le1+\log_2 b\), and the last interval contains at least \(P/(32Hb)\) units when \(P/(12Hb)\ge12\). [Prime counting and interval sampling](prime-padded-fejer-readings-and-factor-recovery.md#sampling-strides-and-rounding-one-integer)

For \(\ell=0,1,2\), choose \(s_\ell\) to be a nearest multiple of three to \(\ell P/(3Hb)\), breaking ties deterministically. Query \(d_\ell=d_0+s_\ell\) and use its actual detuning \(u_\ell=Hb(d_\ell/P-a/b)\). Every stride is a unit, and
\[
 |u_\ell-u-\ell/3|\le 3Hb/(2P),\qquad 0<u_\ell<1.
\]
The latter inequalities hold for sufficiently large \(m\), since \(P\ge H^2\) and \(b^2/H\le2^{-22}m^{-20}\). The entire triple lies in \((0,P)\). In particular none of the shifts requires a search for another reduced numerator.

On three raw readings \(\widehat R_\ell\) accurate to one, compute
\[
 \widehat K=\frac{2\pi^2 m^{20}}{C_4 C_{20} A(r)}
    \cdot\frac13\sum_{\ell=0}^2 u_\ell^2\frac{b^2}{4H}\widehat R_\ell .
\]
By (1), each normalized reading differs from \(T_b(u_\ell)\) by at most \(25b^2/H\). The change in \(u_\ell^2T_b(u_\ell)\) on replacing \(u_\ell\) with \(u+\ell/3\) is at most \(3Hb/P\le3b^2/H\). In (2), \(A(b)=A(m)A(r)\) with \(A(r)=1+(1-r^{-4})r^{-16}\). Thus
\[
 |\widehat K-m^{20}A(m)|\le 20\cdot28\,m^{20} b^2/H<1/16 .
\]
All rational inputs and fixed even zeta values can be used with \(O(\log H+\log m)\) precision bits, allowing a further absolute error of \(1/16\) before rounding. An accurate raw reading has magnitude at most \(16H+1\). The result is the integer \(K_m=m^{20}A(m)\).

For each fixed \(\ell\), a possible \(d_\ell\) identifies at most one pair \((r,a)\). Indeed distinct reduced fractions \(a/(mr)\) have separation at least \(1/(4mR^2)\), and every output is within \(1/(HmR)\) of its own fraction. The neighborhoods are disjoint for \(8R<H\). Within a pair the translation \(d_0\mapsto d_\ell\) is injective. The maximum probability of one stride in each marginal law is consequently at most
\[
 \frac{4\log R}{R}\frac{2}{R\varphi(m)}\frac{64HmR}{P}.
\]
The union bound for three correlated queries puts their exceptional-hit probability at
\[
 O\!\left(C_0 H^{1/2-k\gamma} m^{11}(1+\log_2 m)\log H\right).
\]
This is less than \(1/12\) beyond an effective threshold with the choice of \(B\) above. For a randomized source, take a constant number of fresh calls at each of the three strides and use their median, making each good-stride failure probability at most \(1/48\). The probability that the entire triple rounds correctly exceeds \(3/4\). Repeat with fresh independent triples and take the median of the rounded integers when a smaller error probability is required. This analysis permits fixed exceptional sets per aperture, or conditional guarantees that preserve these sampling and good-stride bounds after prior calls.

## Splitting from the rounded integers

For \(p^a\parallel m\), the local factor of \(A(m)\) is \(1+(1-p^{-4})\sum_{i=1}^a p^{-16i}\). Its contribution to \(m^{20} A(m)\) is \(p^{4a-4} A_a(p^2)\), where
\[
 A_a(X)=X^{8a+2}+(X^2-1)\sum_{i=0}^{a-1}X^{8i}.
\]
Here \(K_m<2 m^{20}\), by \(A(m)\le\zeta(16)\). The primitive-twelfth-root calculation in the fixed-order grid proof gives \(\Phi_{12}(X)\mid A_a(X)\) for \(a\equiv1\bmod3\). Since \(\Phi_{12}(p^2)=p^8-p^4+1=\Phi_{24}(p)\), the integer \(K=K_n K_{n^2}\) contains \(\Phi_{24}(p)\) for every \(p^a\parallel n\) with \(3\nmid a\). [Local polynomial and cube layers](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md)

Here is the change of base field needed for index 24. In a block \(c\) with at least two distinct primes and one designated \(p\) as above, first use the scalar gcd and power-of-two ladder from the fixed-order receiver. It splits the block with constant probability if \(\ell-1\mid K\) at some prime \(\ell\mid c\). Also run the tensor trial. Form a random monic **quartic** quotient over \(\mathbb Z/c\mathbb Z\), then independent random monic cubic and quadratic quotients over that base. Raise a uniform element of their tensor algebra to the \(K\)-th power. Put its six base coefficients in a \(3\times2\) matrix. Take the gcd of \(c\) and all four base coordinates of every two-by-two minor.

At \(p\), require the quartic and the two polynomials over its residue field to be irreducible. The product subgroup of the cubic and quadratic subfields inside \(\mathbb F_{p^{24}}^\times\) has index
\[
 \frac{(p^{24}-1)(p^4-1)}{(p^{12}-1)(p^8-1)}=\Phi_{24}(p).
\]
All \(K\)-th powers are simple tensors or zero. At a different prime \(\ell\) with \(\ell-1\nmid K\), require the quartic to be irreducible and the two other polynomials to split into distinct linear factors over \(\mathbb F_{\ell^4}\). In the resulting product bases the six entries before powering are independent uniform field elements. Conditional on four of them being nonzero, their powered values are uniform on a subgroup of size at least two since \(\ell^4-1\nmid K\). Their two-by-two determinant differs from zero with probability at least \(1/2\). Rank is unchanged by the two basis transformations. The two field patterns are independent by CRT, and have uniformly positive probabilities. In particular the degree-four irreducible count over \(\mathbb F_p\) is \((p^4-p^2)/4\). Thus the tensor trial finds a divisor containing \(p\) and missing \(\ell\) with constant probability when no prime qualifies for the scalar case. All polynomial quotient rings have fixed rank. [Cyclotomic subfield method and scalar ladder](fixed-order-angle-grids-and-cyclotomic-factor-recovery.md#a-local-splitting-trial)

Use gcd saturation to retain full prime powers on each side of a split, test prime powers exactly, and set aside exact cubes. At the next layer take the cube root of the product of the set-aside cubes and multiply the recorded exponent by three. The \(O(1+\log L)\) layers for input bit length \(L\) use at most \(s=2(1+\lceil\log_3 L\rceil)\) integer requests, with total target bit length \(O(L)\). Amplify each request to error at most \(1/(10s)\) by independent triples. Handle inputs below the fixed thresholds directly. Allow bounded-size responses under the uniform call budget, counting timeouts and malformed outputs as failed candidates. Cap a full attempt at ten times an effective expected-work bound for the ideal correct-integer run, counting sampling, all scheduled calls and splits. Up to the first incorrect median the two runs can be coupled. The union bound and Markov's inequality give success probability at least \(4/5\). Verify primality and the full product before returning and restart unsuccessful attempts. All query-index lengths are \(O_{k,B}(\log(2m))\). Thus a uniformly capped quarter-exponent source gives the corresponding expected quarter-exponent factorization time. This reduction leaves the source as a separate operation. [Verified restart and uniform budget](prime-padded-fejer-readings-and-factor-recovery.md#how-many-good-samples-are-needed)

Applying the same three-offset average to the original orders \((10,2)\) gives \(\sum_{e\mid b}J_4(e)e^{-12}\). Its local cleared polynomial is \(T^{2a+1}+(T-1)\sum_{i<a}T^{2i}\), with \(T=p^4\) and the index starting at zero. For \(T\ne-1\) this equals \([T^{2a}(T^2+T+1)-1]/(T+1)\). A root on the unit circle must satisfy \(|1+2\cos(\arg T)|=1\), forcing \(T=\pm i\) or \(-1\). At \(T=\pm i\) the numerator vanishes only if \(T^{2a+1}=1\), and at \(T=-1\) the original polynomial is \(-1-2a\). Hence these original-order polynomials have no cyclotomic factor. Another arithmetic recovery from that averaged observable remains open here.
