# One transverse high digit at binary equality powers

Let \(n>1\) be odd, \(M=n^2\), and let \(\lambda\) be a unit modulo \(M\). Put
\[
 T(N)=\{(x,y)\bmod N:x^2+\lambda y^2=1\},\qquad
 S_M(f)=\sum_{r\in T(M)}e_M(f\cdot r).
\]
The conic Fourier law gives \(f\in(\mathbb Z/M)^2\) probability proportional to \(|S_M(f)|^2\). Write \(f=w+n(i,j)\), using canonical \(w\in[0,n)^2\). Supply \(m\ge1\) in binary and \(A,B\bmod n\) with \(\gcd(A,B,n)=1\), **before drawing the low frequency**.

There is an exact sampler, of expected bit cost polynomial in \(\log(2n),\log(2m)\) and the input length, for the following experiment on every odd \(n\).

1. Draw \(w\) from the original low-frequency marginal conditioned on \(w_1^2+\lambda^{-1}w_2^2\) being a unit modulo \(n\).
2. At that fixed \(w\), draw \(m\) independent full high pairs from the original conditional law and condition those pairs to be equal.
3. Return \(w\) and the single common projection \(Ai+Bj\bmod n\).

The normalized equality law in step 2 is chosen separately at each \(w\); the first step keeps its stated marginal. This differs from drawing all low and high pairs independently and imposing a global equality event, which reweights low frequencies by their collision probabilities. The output represents one common projection compactly, without writing \(m\) copies. The source extends the first-power transverse projection and uses the direct binary-power local sampler, not a scan through the powered Fourier spectrum. [First-power projection and the low-frequency marginal](one-complete-high-digit-of-the-conic-fourier-intensity.md) [Binary-power local sampling and alias formula](equality-powers-of-centered-digits-and-physical-differences.md)

## The low draw and the prime exceptions

Draw \(u\) uniformly from \((\mathbb Z/n)^\times\), draw \((X,Y)\) independently and uniformly from \(T(n)\), and set
\[
                     w=u(X,\lambda Y)\pmod n.                         \tag{1}
\]
The original unconditioned low marginal is obtained by the same construction with unrestricted uniform \(u\). Its dual norm is \(u^2\), so restricting \(u\) to units gives exactly step 1. A uniform conic point is obtained by drawing a uniform unit \(\alpha\) in \((\mathbb Z/n)[s]/(s^2+\lambda)\) and returning \(\alpha/\bar\alpha\). This homomorphism onto the norm-one group has constant fibers. Unit rejection in this ring has inverse-polynomial mean work in \(\log(2n)\), as does ordinary rejection for \(u\in(\mathbb Z/n)^\times\). Neither operation factors \(n\).

Set
\[
                         d=\gcd(n,AY-BX).                            \tag{2}
\]
Factor \(d\) by trial division, stopping when its running cofactor is one, and remove from \(n\) the whole prime powers of every prime found. For \(p\mid n\), the line \(AY-BX=0\bmod p\) meets the conic in at most two points: its defining form is nonzero modulo \(p\), since \(\gcd(A,B,n)=1\). Reduction of a uniform conic point is uniform at \(p\), where the conic has \(p-\chi_p(-\lambda)\ge p-1\) points. Therefore
\[
       \Pr(p\mid d)\le\frac{2}{p-1},\qquad
       \mathbb E\sum_{p\mid d}p\le 3\omega(n)=O(\log(2n)).             \tag{3}
\]
Trial division through the largest exposed prime, including divisions through its exponent, costs at most \(\sum_{p\mid d}p\) times a bit polynomial. Thus this potentially numerical step has polynomial expected cost on every input. A partial power in \(d\) exposes its prime; all of that prime's power in \(n\) is then known. No claim about average input integers is needed.

## Why an unexposed projection is uniform at every power

For the proof fix a whole prime power \(P=p^e\parallel n\), and put \(h=n/P\) and \(\kappa=h^{-2}\bmod P^2\). The local additive-character coordinates of the full frequency are \(\kappa f\bmod P^2\). Let \(v=[\kappa w]_P\) componentwise and write their local high pair as \((I,J)\). The relation to the global high pair is
\[
 (I,J)=c+\kappa h(i,j)\pmod P,\qquad
 c_\ell=(\kappa w_\ell-v_\ell)/P\pmod P.                             \tag{4}
\]
Since \(u\) is a unit, the critical conic points at \(v\) are precisely \(\pm(X,Y)\bmod P\). Choose opposite lifts of these points to \(T(P^2)\), and let \(a_0\bmod P^2\) be the phase at the positive lift with frequency \(v\). Summing the tangent lifts gives a local amplitude
\[
                2P\cos\!\left(2\pi\frac{a_0+P(IX+JY)}{P^2}\right).
                                                                    \tag{5}
\]
The lifts are constructible once \(P\) is known by one linear congruence using the unit gradient. Formula (5) is used locally only at exposed prime powers. CRT factors the complete amplitude, so conditioning \(m\) high pairs to be equal gives independent local pairs with weights equal to the \(m\)-th powers of the local squared amplitudes.

Put \(z=IX+JY\bmod P\). A bijective normal-and-tangent parametrization is
\[
                (I,J)=(zX-tY,\ z\lambda Y+tX)\pmod P.                \tag{6}
\]
Its determinant is \(X^2+\lambda Y^2=1\bmod P\). The powered weight depends only on \(z\), while \(t\) is exactly uniform and independent of \(z\). Consequently
\[
           AI+BJ=(AX+B\lambda Y)z+(BX-AY)t\pmod P
\]
is exactly uniform whenever \(p\nmid d\), for every binary \(m\). Relation (4) preserves uniformity of the requested global projection. The sampler can therefore draw one uniform projection modulo the entire untouched cofactor, without its factorization and without evaluating any of its collision normalizers.

## Direct local sampling at exposed powers

At an exposed \(P\), all quantities in (4)--(6) are known. It remains to sample the normal coordinate with weights
\[
              \cos^{2m}\!\left(\pi\left(\frac{2a_0}{P^2}
                                                    +\frac{2z}{P}\right)\right).
                                                                    \tag{7}
\]
Let \(r\) be the least signed residue of \(2a_0\bmod P\), put \(\eta=r/P\), and set \(c_0=(2a_0-r)/P\bmod P\). Under the bijection \(x=c_0+2z\bmod P\), with signed representatives \(|x|\le(P-1)/2\), (7) becomes
\[
                  w(x)=\cos^{2m}(\pi(x+\eta)/P),\qquad |\eta|<1/2.
                                                                    \tag{8}
\]
The maximizing site is zero. The direct dyadic Gaussian envelope proves a constant-acceptance rejection sampler for (8). Explicitly, let \(D=\max(1,\lceil P/\sqrt m\rceil)\), determined by integer square comparisons. Use envelope one for \(|x|<2D\), and \(2^{-2i}\) on \(2^iD\le |x|<2^{i+1}D\), \(i\ge1\), truncated to the signed grid. The bound
\[
       w(x)/w(0)\le
       \exp\!\left(-\pi^2m(|x|^2-|x|)/P^2\right)
\]
verifies the envelope. Its mass is \(O(D)\), while the true relative mass is \(\gg D\), by using zero for bounded \(D\) and the sites \(|x|\le P/(16\sqrt m)\) otherwise. Draw a bin by its exact integer length times its rational envelope height, then a uniform site and the weight-to-envelope acceptance coin.

No cosine in (8) vanishes; its distance from a zero is at least \(\pi/(2P^2)\). Compute a relative log weight by subtracting the two log weights before exponentiation. The proved binary-power precision bound uses \(O(b+\log(2m)+\log(2P))\) working bits to enclose an acceptance probability to absolute \(2^{-b}\). Values below the exponential cutoff can be enclosed by zero and that cutoff's exponential. Lazy comparison with a fresh uniform binary fraction makes the output exact with polynomial expected work. This directly includes all local aliases of the binomial power. Replacing its normalizer by the central binomial coefficient is not part of this algorithm. [Detailed envelope and exact comparison proof](equality-powers-of-centered-digits-and-physical-differences.md)

Invert \(x=c_0+2z\), draw \(t\) uniformly, use (6), undo (4), and retain \(Ai+Bj\bmod P\). Combine these residues with the uniform untouched component by CRT. For every sampled representation (1) of a given \(w\), this implements the same projected equality law: the unexposed components are uniformly projected, and the exposed components are sampled from their full powered law. Together with (3), the fixed polynomial local cost establishes the claimed expected bit bound.

## A polynomial observable, including a shifted norm

More generally supply an integer polynomial \(F(s,t)\) of numerical degree \(D\ge1\), and put
\[
                    H(s,t)=tF_s(s,t)-\lambda sF_t(s,t).
\]
Suppose the gcd of \(n\) and all coefficients of \(H\) is one. The same powered experiment has an exact sampler for \((w,F(f_1,f_2)\bmod n^2)\), in expected work polynomial in \(D\), the polynomial's input length, \(\log(2n)\) and \(\log(2m)\).

Indeed Taylor expansion modulo \(n^2\) gives
\[
       F(w+n(i,j))=F(w)+n\big(F_s(w)i+F_t(w)j\big)\pmod{n^2}.
\]
Use \(A=F_s(w),B=F_t(w)\) and expose primes through \(\gcd(n,H(w))\). By (1), \(H(w)=\lambda u(AY-BX)\bmod n\). At each \(p\mid n\), the law of \(w\bmod p\) is uniform on the \((p-1)|T(p)|/2\) points with nonzero square dual norm: the representation by a unit scalar and a conic point has exactly two preimages. The nonzero polynomial \(H\bmod p\) has degree at most \(D\) and at most \(Dp\) zeros in the plane. Hence
\[
                  \Pr(p\mid H(w))\le\frac{3D}{p-1}.
\]
This replaces (3) by \(O(D\log(2n))\); all other steps are unchanged. A gradient that vanishes at a hit prime causes no difficulty, since the entire local high pair is sampled there.

In particular, fixed \(c,d\bmod n^2\) with \(\gcd(c,d,n)=1\) permit the shifted dual norm
\[
                       (f_1+c)^2+\lambda^{-1}(f_2+\lambda d)^2\pmod{n^2},
\]
because its angular derivative is \(2(ct-d\lambda s)\bmod n\). Separate runs of this source do not provide joint values of different observables on the same powered word.

The fixed-projection theorem does not permit arbitrary low-adapted directions. Choosing \(A=X,B=Y\), for example, would align with the normal and make (2) equal to \(n\) every time, destroying the expected-cost bound. Nor does the source give two projections of the same powered high pair. The centered dual norm has identically zero angular derivative and requires the normal coordinate; its concentrated modal-carry receiver remains a distinct supplier problem. [Doubled-low factor recovery](factoring-from-doubled-lows-of-a-concentrated-centered-norm.md)
