# A single local residue and a cyclic linear system for integer factorization

Alexander Kolpakov — Thanksgiving 2026

The occupied weights of \((1+X)^n\) in characteristic \(r\mid n\) generate the lattice \(r^{v_r(n)}\mathbb Z\). We give a base-ring scalar that tests this spacing without naming any individual occupied weight. It has two descriptions: a Laurent residue at the public point \(T=1\), and one coordinate of a cyclic linear system modulo \(n^2\). The system gives an executable factor-blind algorithm of dimension \(n\). We also give short calculations of whole families of global coefficients and of the real average of the same cyclic operator. Computing the selected native coordinate in \(L_n[1/4,O(1)]\) work remains open. [The shifted-power support lattice](https://github.com/sashakolpakov/wimmelbilder/blob/1a045865b748f75a96459fc038cac1ee6b1174d6/research/2026-12-12-205018-146180Z-hourly-ca282a592afd/exceptional-divisors-and-a-marked-branch-value-on-the-native-frobenius-curve.md#a-support-lattice-for-two-shifted-powers)

## The coefficient selected by the local pole

Let \(n>1\) be odd. At a prime divisor \(r\) write \(h=r^v\), \(v=v_r(n)\), \(m=n/h\). Over a native field of characteristic \(r\), put \(Z=T-1\). The complete negative part of the Laurent expansion of
\[
                       Q_n(T)=\frac{T^n}{T^n-1}
\]
at \(T=1\) is the **single monomial** \(Z^{-h}/m\). Indeed \(T^m/(T^m-1)=(mZ)^{-1}+O(1)\), and raising to the \(h\)-th power gives the assertion since \(m^h=m\) in the field. Consequently any public mark \(W(Z)\) regular at zero satisfies
\[
        \operatorname{res}_{T=1} Q_n(T)W(T-1)\,dT
                          =m^{-1}[Z^{h-1}]W(Z).                         \tag{1}
\]
For instance \(W=Z^j/(1-Z^d)\), \(0\le j<d\), tests \(h-1\equiv j\bmod d\). One binary-sized mask tests an entire union of weight classes: with \(2^L>n\) and independent signs \(s_i\in\{1,-1\}\) use
\[
       W(Z)=\tfrac12\left(\sum_{j<2^L,\ j\ge0} Z^j
                                +\prod_{i=0}^{L-1}(1+s_i Z^{2^i})\right).
\]
Each coefficient is zero or one according to the sign product on its binary digits. Two distinct maximal prime powers have different addresses \(h-1\), so their selected bits differ with probability one half. The mask has \(O(L)\) arithmetic gates. Formula (1) is a local expansion in the native field. Computing the rational circuit or evaluating it at regular arguments supplies a different operation.

A mark of fixed rational degree suffices. For a unit \(a\bmod n\) with \(1-a\) a unit use the differential
\[
      \Omega_{n,a}=Q_n(T)\left(\frac{dT}{T}
                              -(1-a)\frac{dT}{T^2-a}\right).
\]
Its residue at 1 is
\[
                c_r(a)=\frac{1-\chi_r(a)^v}{m}\pmod r,                 \tag{2}
\]
where \(\chi_r\) is the quadratic character. In (1) the \(dT/T\) term contributes \(1/m\), since \(h-1\) is even. Write \(t^2=a\) in a splitting field and use \((2t)^{-1}((T-t)^{-1}-(T+t)^{-1})\) for the other kernel. The coefficient of \(Z^{h-1}\) in \((1+Z-t)^{-1}\) is \((1-t^h)^{-1}\), and \(t^h=\chi_r(a)^v t\). Subtraction gives (2). In characteristic zero the bracket vanishes at 1, so the differential is regular there. At the excluded specialization \(a=1\bmod r\) the bracket instead specializes as a rational differential to \(dT/T\), with residue \(1/m\) after multiplication by \(Q_n\).

Knowing one base residue modulo \(n\) that agrees with (2) at every native prime gives a verified gcd. Remove small primes, primes and perfect powers first. On the residual composite at least one valuation is odd, and there are at least two distinct prime divisors. At any even valuation the residue is always zero. At two odd valuations, independent native square classes give opposite zero tests with probability one half before guards. Sampling uniform units, taking proper gcds from the \(1-a\) guard and resampling a total nonunit at all sites give success bounded below by an absolute positive constant after removing small primes. This gives the same target bound for complete verified recursion if the local residue operation can be acquired within that bound. The factorization itself computes a valid scalar by native powering and CRT.

## A base-ring computation with two digits of precision

Use the cyclic algebra \(\mathbb Q[S]/(S^n-1)\), with multiplication by \(S\) the cyclic shift. Choose the public exponent \(M=2n^3\), and put
\[
           A=n-(S-1)^M,\qquad K=n A^{-1}.
\]
The inverse exists: on every complex \(n\)-th root of unity \(\zeta\), \((\zeta-1)^M=-(2|\sin(\arg\zeta/2)|)^M\) for this exponent and odd \(n\). The following local computation also works for powers of two \(M\ge n^2\): an equality \((\zeta-1)^M=n\) with \(|\zeta|=1\) would force \(\zeta^M=1\) by complex conjugation, hence \(\zeta=1\), which fails the equality.

In \(\mathbb Z_r[S]/(S^n-1)\) take the idempotent
\[
                        e=\frac1m\sum_{j=0}^{m-1}S^{hj}.
\]
It projects onto the summand where \(S^h=1\). On this summand \((S-1)^h\) is divisible by \(r\). On the complement, \(S-1\) is invertible: modulo \(r\), the complementary factor \(1+S^h+\cdots+S^{(m-1)h}\) evaluates to the unit \(m\) at 1. Since \(M\ge2vh\), the restriction of \(A\) to the first summand is \(n\) times a unit congruent to 1 modulo \(r^v\); on the complement it is a unit. In particular all rational coefficients of \(K\) have denominators prime to \(n\), and \(K\equiv e\bmod r^v\). In squarefree degree two, \(n=pq\), the inverse of its constant coefficient is exactly \(p+q\) modulo \(n\). Both summands of that integer are recovered by the quadratic formula.

For an all-input sign test set \(b=a^{(n-1)/2}\bmod n\) and write the right-hand side as the cyclic vector
\[
 V_{-j}=(a-1)\mathbf 1_{j\ {\rm odd}}a^{(j-1)/2}
                              +(1-b)\mathbf 1_{j=0},\qquad 0\le j<n .
\]
Omit the odd term at even \(j\). This is one base-ring vector with a binary geometric-sum circuit. The constant coordinate of \(KV\) reduces to (2). To verify it, in the quadratic algebra at \(r\) let \(c=1/m\), \(w=t^h=\epsilon t\), \(\epsilon=\chi_r(a)^v\), and \(C=c\sum_{j<m}w^j=C_R+t C_I\), where the sum starts at zero. Here \(C_I\) is exactly the odd-index contribution of \(e\) against \(a^{(j-1)/2}\) in the physical cyclic indices. The identity \((w-1)C=c(bt-1)\) gives \((a-1)C_I=(b-\epsilon)c\) by comparing coordinates, including when \(a^n=1\). Thus the zeroth coordinate is \((a-1)C_I+(1-b)c=(1-\epsilon)c\).

One can actually compute this number without factoring \(n\). Form the numerical dimension-\(n\) circulant \(A\) by binary cyclic powering modulo \(n^2\). Solve \(AY=nV\pmod{n^2}\), for example by integer Smith normal form. Solutions exist because \(KV\) is integral at all primes of \(n\). All solutions have the same reduction modulo \(n\): on the first native summand the equation fixes \(Y\bmod r^v\), and on the complement the matrix is a unit. Lifting the modular circulant entries to integers and solving rationally also works. At \(r\) any lifted matrix has the form \(A(I+r^v B)\) with \(B\) integral, since \(A^{-1}\) has denominators dividing \(r^v\) locally. Thus the rational solution for a lift is integral at \(r\) and agrees modulo \(r^v\). This construction keeps the precision small; its matrix dimension is still numerical in \(n\).

## Which whole sets of modes can be contracted

At the different center \(T=0\), even astronomically indexed coefficients of the same differential are accessible. For \(J\ge0\),
\[
 [T^J](\Omega_{n,a}/dT)=-\mathbf1_{n\mid J+1}
 -\frac{1-a}{a}\sum_{\substack{k\ge1,\ nk\le J\\k\equiv J\bmod2}}
                           a^{-(J-nk)/2}.                                \tag{3}
\]
The last sum is geometric, with ratio \(a^n\) between consecutive eligible indices. Binary addition and powering sum it even when the ratio minus one is a nonunit.

For a whole progression \(J=A+st\), \(0\le t<L\), with \(A,s\ge0\) and optional weight \(w^t\), there is a direct division-free ring algorithm for the geometric sums. The congruence in the first term of (3) is solved by an ordinary integer gcd. Split \(t=e+2i\), \(e=0,1\), and set \(J_0=A+se\). The first eligible positive \(k\) is \(k_0=1\) for odd \(J_0\) and 2 for even \(J_0\). For each \(i\) there are \(\lfloor(2si+J_0+(2-k_0)n)/(2n)\rfloor\) eligible terms. The second sum in (3) reduces, up to the known factor \(w^e a^{(nk_0-J_0)/2}\), to the following weighted triangle with \(x=w^2a^{-s}\) and \(y=a^n\):
\[
    B(N,A,B_0,d;x,y)=\sum_{0\le i<N} x^i\sum_{0\le j<\lfloor(Ai+B_0)/d\rfloor} y^j.
\]
Here \(N\) is the number of positions of parity \(e\). Write \(A=q d+A'\), \(B_0=c d+B'\) with ordinary nonnegative remainders. Removing the bottom \(qi+c\) sites in each column leaves the same triangle with slope \(A'\), offset \(B'\), weight \(x y^q\) and overall multiplier \(y^c\). The removed part costs binary work: with \(G_N(x)=\sum_{0\le i<N}x^i\) its value is
\[
 G_c(y)G_N(x)+y^cG_q(y)\sum_{0\le j<i<N} x^i(y^q)^j.
\]
The strict diagonal triangle is evaluated by binary concatenation. Splitting at width \(u\) leaves two such triangles and one rectangle, each with a monomial translate. For the remaining normalized triangle put \(H=\lfloor(A'(N-1)+B')/d\rfloor\). If \(H=0\) its sum is zero. Otherwise the complement in the \(N\)-by-\(H\) rectangle, counted row by row, is \(B(H,d,d-B'+A'-1,A';y,x)\) with the current two weights. The denominators therefore follow the Euclidean algorithm. All ring operations in this summation after obtaining the unit \(a^{-1}\) are additions, subtractions and multiplications. The bit cost is polynomial in the written parameters, including for \(a^n=1\) or a nonunit geometric ratio minus one.

More generally take any bounded rational polytope \(P\) in fixed dimension, a nonnegative affine integer address \(J(x)\) on its lattice points, and an optional monomial weight in fixed base-ring units with affine integer exponents. The entire weighted sum of (3) over \(P\cap\mathbb Z^d\) is computable in polynomial bit work, allowing a proper factor as an early output. This includes binary-length arithmetic progressions. For the first term impose \(J(x)+1=nk\); for the second impose \(J(x)=nk+2j\) with \(k\ge1, j\ge0\) and add the unit weight \(a^{-j}\). Both are bounded fixed-dimensional lattice sums, counting every occurrence of an address. [Barvinok and Woods, *Short rational generating functions for lattice point problems*](https://arxiv.org/abs/math/0211146)

For clarity about modular specialization, use the signed unimodular-cone form of the short generating function in the lattice of the affine span, with primitive denominator directions. Its size and all exponent bit lengths are polynomial for fixed dimension. For \(B\) denominator directions in dimension \(D\), first test the primes up to \(2+D(B+1)\) for factors. For the other inputs a direction \(v\) gives a nonzero polynomial \(v\cdot(1,s,\ldots,s^{D-1})\) at each native prime. Scan \(0\le s\le (D-1)B\) for simultaneous unit dot products, returning a proper nonunit gcd on contact. If every failed candidate has a zero dot product modulo \(n\), at any one native prime the root count bounds the failures by \((D-1)B\). Hence the scan terminates. In intrinsic lattice coordinates the weights are still known units. Substitute each weight \(u_i(1+z)^{w_i}\), \(w=(1,s,\ldots,s^{D-1})\). A denominator with unit constant is invertible in series; a zero constant gives a simple zero with unit leading coefficient. Any other constant exposes a factor. Every summand has at most \(D\) pole factors. Compute its Laurent constant with bounded-order binary powering and series division and sum the constants. The original finite generating polynomial shows the resulting value is exactly the required specialization. Zero-dimensional and empty polytopes are immediate. This computation contracts the stated mode sets before any primes are known.

The contrast with the selected local residue can also be checked by summing over roots of unity. In characteristic zero the poles \(\zeta^n=1\) have residues \(1/n\) times the bracket evaluated after writing it in \(dT/T\) coordinates, away from collisions with quadratic poles. For a supplied odd divisor \(d\mid n\) and \(a^d\ne1\), their sum over \(\mu_d\) is
\[
             \frac{d}{n}\left(1-
                 \frac{(a-1)a^{(d-1)/2}}{a^d-1}\right).
\]
This follows by summing \(\zeta/(\zeta^2-a)\) over \(\mu_d\). The whole \(d=n\) sum therefore costs only binary powers when \(a^n-1\) is a unit, using a gcd guard otherwise. At \(d=h\) precisely the roots reducing to 1 at \(r\) are included. Then \(d/n=1/m\) is an \(r\)-adic unit, and specialization gives (2). The all-roots sum omits this native choice of subgroup.

## Real concentration and the arithmetic cost

The real constant coefficient of \(K\) is a second whole-spectrum contraction. More generally use \(M=2nk\), with positive odd \(k\), so that
\[
 c_0=\frac1n\sum_{j=0}^{n-1}\frac{n}{n+(2\sin(\pi j/n))^M}.
\]
On the half-grid the summand changes from near 1 to near zero at \(j/n=1/6\). Outside a window of \(O(1+(b+\log n)/k)\) sites around each crossing, replace every summand by its limiting value with absolute error at most \(2^{-b-2}\). Indeed \(|\log(2\sin\pi x)|\ge c\,|x-1/6|\) on \(0<x\le1/2\) for an absolute \(c>0\), by its simple zero at \(1/6\) and compactness away from the endpoints. The value at zero is exact. Count the replaced sites arithmetically. The remaining real sines and powers are computable with interval arithmetic and polynomially many bits in \(b,\log n,\log M\), using logarithms and exponential tails or guarded binary powers. This prices the full real average without a scan over \(n\) roots.

For \(M=2n^3\), every grid point is at least \(1/(6n)\) from either crossing since \(n\) is odd. The mean is within \(\exp(-c' n^2)\) of \((1+2\lfloor n/6\rfloor)/n\) for all sufficiently large \(n\). The two rationals are distinct: the latter lies strictly between zero and one and its reduced denominator divides \(n\), whereas \(c_0\) has denominator coprime to \(n\). Their distance is at least \(1/(n\,\mathrm{den}(c_0))\). Hence the exact real rational \(c_0\) has \(\Omega(n^2)\) reduced denominator bits even though its required native residue needs only \(O(\log n)\) bits. This distinguishes reconstructing the full rational from computing its modular residue directly.

There is also a limitation on reducing the shift itself to a small algebra. Among distinct prime pairs in \([X,2X]\), all but an \(O(D^2\log X/X)\) fraction have both \(\operatorname{ord}_q(p)>D\) and \(\operatorname{ord}_p(q)>D\). For fixed \(p\), every exceptional \(q\) divides \(\prod_{j=1}^D(p^j-1)\), which has \(O(D^2)\) distinct prime divisors in this interval by size. Count both orientations and use the prime number theorem. Now in any \(\mathbb F_p\)-algebra of dimension at most \(D\), an element \(U\) with \(U^{pq}=1\) has only eigenvalue 1 in the regular representation. Any other eigenvalue would be a primitive \(q\)-th root of degree greater than \(D\). Thus \(U-1\) is nilpotent and the image of the native idempotent \(e\) is 1 (its defining average is the identity on the generalized eigenvalue-1 summand). The same holds at \(q\). For the stated typical inputs every such exact small algebra quotient loses the complementary summand, even for input-dependent choices of quotients. This restriction leaves open an algorithm contracting the single marked coefficient without representing the cyclic shift in that way.

## Finite checks

A factor-blind circulant solve supplied the only arithmetic input to the tested sign coordinate. On \(n=35,a=2\) it returned 21, whose gcd with 35 is 7. The full run tested 372 unit addresses on ten odd composite moduli and made 724 native comparisons with independent expanded Laurent computations. The direct solve gave 224 proper gcds, 85 total gcds and 63 unit gcds for this finite address list. It also tested the separate literal specialization at \(a=1\) in a native field. A second suite checked 1,063 cyclic coefficients against local idempotents and recovered the six distinct-prime semiprimes in its declared set from \(c_0\) alone. These controls measure the coordinate and its precision. The proofs and the implementation both leave the dimension-\(n\) contraction as the missing step at the requested complexity.

Independent controls compared finite-pole Laurent expansions on 37 indices. Real interval arithmetic checked 48 full-grid means against the short transition window, and five small exact rational inversions verified the different denominator behavior. The division-free progression implementation passed 650 triangle enumerations and 350 comparisons with formal division at zero. For \(n=1000036000099\), it summed a progression of \(2^{158}+23\) addresses in binary form and reproduced the result 88637271692 after splitting the progression into two parts.
