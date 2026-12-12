# Native signs and the joint norm kernel in the fixed biquadratic field

Let \(N>1\) be squarefree, odd and coprime to six, with \(w=\omega(N)\). Put \(F=\mathbb Q(\sqrt3)\), \(K_1=\mathbb Q(\theta)\) with \(\theta^2=-2N\), \(K_2=\mathbb Q(\theta\sqrt3)\), and \(L=FK_1\). All ideals belong to maximal orders. Write \(j_i\) for extension to \(L\), \(N_i\) for relative ideal norm to \(K_i\), and \(K=\ker(N_1,N_2)\) on ordinary ideal classes.

The joint norm kernel has exactly \(2^{w-1}\) elements. The ratio of the native scalar generators of its two principal norms identifies it with the sign vectors at the primes of \(N\), modulo simultaneous sign. A uniform class in the joint fiber of any supplied preimage therefore gives a nontrivial gcd with probability \(1-2^{1-w}\). There is also a direct conversion of one uniform joint-fiber draw into one uniform quadratic half, and conversely, when one half and one preimage are supplied. Both conversions cost expected polynomial time in the written input. The statements concern ideal classes, so any ideal representative of a sampled class is admissible.

## Computable relative signs

The real quadratic field \(F\) has class number one by the Minkowski bound \(\sqrt{12}/2<2\). Its totally positive units are powers of \(\epsilon=2+\sqrt3\). The units in both imaginary quadratic fields are \(\{\pm1\}\). A factor-free maximal integral basis of \(L\) is \(1,\sqrt3,z,\sqrt3z\), where \(z=(1+\sqrt3)\theta/2\) satisfies \(z^2=-N\epsilon\). This order has relative discriminant \((-4N\epsilon)\). At every prime of \(F\) over \(\ell\mid N\), the polynomial \(z^2+N\epsilon\) is Eisenstein and its discriminant has valuation one. There can be no local index there or away from \(2N\). At the dyadic prime \(\pi=1+\sqrt3\), any proper integral overorder would contain a local element \((a+z)/\pi\), with \(a\in O_{F,\pi}\): take a nonzero element killed by \(\pi\) in the quotient and scale its necessarily unit coefficient of \(z\). Integrality of its norm requires \(a^2\equiv-N\epsilon\pmod{\pi^2}\). But \((\pi^2)=(2)\), and \(O_F/(2)=\mathbb F_2[u]/(u^2)\), with \(\sqrt3=1+u\). Here \(-N\epsilon=1+u\), while every square is zero or one. This proves maximality at two as well. The absolute discriminant is \(12^2\cdot16N^2=2304N^2\). Thus native ideal arithmetic can use rational lattices of rank four. In particular, \(j_i N_i I=I\,\tau_i(I)\), with \(\tau_i\) the automorphism fixing \(K_i\), and contracting this product to \(K_i\) recovers the relative norm by integer linear algebra. This also works for fractional ideals by clearing and recording denominators.

Take \(U\in K\), represented by an integral ideal of norm coprime to \(N\). Find generators \(N_i U=(\beta_i)\) by Gauss reduction of principal imaginary quadratic ideals. Their absolute element norms both equal the absolute ideal norm of \(U\). Write \(\sigma_i\) for reduction modulo \(N\) sending the imaginary quadratic generator to zero. Both \(\sigma_i(\beta_i)\) are units, and
\[
 \kappa(U)=\left[\sigma_1(\beta_1)/\sigma_2(\beta_2)\right]
 \quad\in\quad \{a\bmod N:a^2=1\}/\{\pm1\}.                 \tag{1}
\]
This defines a homomorphism on classes. Indeed, replacing \(U\) by \((\gamma)U\), with both ideals native units, makes \(\gamma\) a local unit at all primes above \(N\). In the semilocal ring with rational denominators coprime to \(N\) the displayed basis permits reduction \(z\mapsto0\) into \((\mathbb Z/N)[\sqrt3]\). Both \(\tau_i\) act on this ring by \(\sqrt3\mapsto-\sqrt3\). Hence both numerator and denominator in (1) pick up the same scalar \(u\bar u\) from the reduction of \(\gamma\). The possible choices of quadratic generators change only the global sign.

Any supplied ideal class has a native-unit representative without factorization. For integral \(I\) in the inverse class, choose \(a\) uniformly in \(I/NI\). The ideal \((a)I^{-1}\) is integral; test its norm for coprimality with \(N\), rejecting zero. Locally the successful residues avoid the maximal ideals of \(O_L/NO_L\) under a free rank-one identification. Their fraction is at least \(\prod_{\ell\mid N}(1-1/\ell)^4\ge (w+1)^{-4}\), inverse polynomial in the input bit length, and an absolute constant for semiprimes. Clearing arbitrary rational denominators to obtain the initial integral \(I\) does not affect its class. The rank, number of products, and expected gcd trials are bounded. A proper gcd encountered there can also be output immediately.

For any \(T\in\mathrm{Cl}(K_1)[2]\), represented by a native-unit ideal \(J\) of norm \(a\) and \(J^2=(\alpha)\), one has \(j_1T\in K\), with \(N_1j_1J=J^2\), \(N_2j_1J=(a)\). Thus (1) includes the usual native sign \([\sigma_1(\alpha)/a]\). For each \(\ell\mid N\), put \(T_{i,\ell}=(\ell,\theta_i)\), where \(\theta_1=\theta,\ \theta_2=\theta\sqrt3\), and write \(s_1=2,s_2=6\). More generally for any \(d\mid N\) use \(T_{i,d}=(d,\theta_i)\). The latter is the product of these ramified ideals over the primes dividing \(d\), whether or not the factorization of \(d\) is supplied. A native-unit representative is
\[
 J=((d+\theta_i)/d)T_{i,d},\qquad
 a=\mathrm{Nm}J=d+s_iN/d,\qquad J^2=(d-s_iN/d+2\theta_i).
\]
The scalar ratio \((d-s_iN/d)/(d+s_iN/d)\) has sign \(-1\) exactly at the prime divisors of \(d\). For \(j_2T_{2,d}\) equation (1) gives its inverse, which has the same signs. Hence both extensions generate every native sign. For \(N=35\) and \(d=5\) in \(K_1\), the ratio is \(-9/19=29\bmod35\), and its two gcds give seven and five. This calculation describes possible classes. Computing \(T_{i,d}\) uses a supplied divisor \(d\).

## What a joint draw would contribute

For \(X\in\mathrm{Cl}(L)\), multiply the lifted norms to the three quadratic subfields. At the ideal level the group-ring sum of the three operators \(1+\tau_i\) equals two plus the full Galois norm. The absolute norm ideal is principal. The norm to \(F\) also has principal class, hence
\[
 X^2=j_1N_1X\,j_2N_2X.                                        \tag{2}
\]
In particular \(K\) has exponent at most two. For supplied odd-order \(h_i\) with odd halves \(k_i\), the class \(Y=j_1k_1\,j_2k_2\) satisfies \(N_iY=h_i\). Here the cross norm of an extended ideal is its rational absolute norm. The class \(Y\) is the unique odd preimage. Any supplied additional preimage \(X\) gives the computable \(U=X/Y\). Under the uniform distribution on the whole pair fiber this is uniform in \(K\). Computing (1) for \(U\) needs only two quadratic generators. Common half equations project differently: if \(B^2=(\gamma)A\), the two projected generators of the ratio have the same scalar reduction \(u\bar u\), and the projected halving ideals both have absolute norm \(\mathrm{Nm}_{L/\mathbb Q}B\). Comparing those records alone gives synchronized tags. Constructing \(Y\) by extension supplies one preimage, and (2) removes the entire fiber ambiguity on squaring.

There is an exact comparison for a shared terminal ideal of norm \(n\), including \(n=bt\). Use native-unit ideal representatives and write \(a_i=\mathrm{Nm}\,g_i\), \(w=\mathrm{Nm}\,W\). If \(N_i[X]=[g_i]^2\), let \(U=X/(j_1g_1j_2g_2)\); then \(N_iX=(\beta_i)a_{3-i}g_i^2\). For any realization \(J=(\alpha)XW^2\), the two projected ideals \(N_iJ\) have the same norm \(n\) and supplied halves \(B_i=g_iN_iW\). Since \(B_i^2\overline{N_iJ}\) is generated by \(n/[(N_i\alpha)\beta_i a_{3-i}]\), its native scalar divided by \(\mathrm{Nm}B_i=a_i w\) is
\[
 r_i=\frac{n}{\sigma_i(N_i\alpha)\,\sigma_i(\beta_i)\,a_1a_2 w}\pmod N.
\]
Thus \([r_2/r_1]=\kappa(U)\), independent of the chosen \(J,W\) and of any factorization of \(n\). In particular starting from \(X=j_1g_1j_2g_2\) synchronizes both returns for every such terminal even when the two initial halves were sampled independently. A nontrivial \(\kappa\) carried by an independently produced preimage survives the same transformation.

More generally, in an overfield \(L'\supseteq L\) the cross norm of an extended \(K_1\)-ideal to \(K_2\) is its rational norm raised to \([L':L]\). The self-norm of the same extension back to \(K_1\) raises its class to the even power \([L':K_1]\). Conjugation on either normal quadratic subfield preserves it. These operations alone therefore cannot transfer an odd change of hidden half from one quadratic class to the other.


## An exact count of the kernel

An ideal class \([I]\in K\) has a representative invariant under complex conjugation after principal rescaling. Indeed \(I\tau_i I=(\beta_i)\), with \(\tau_i\) as above. Since \(\tau_1\tau_2\) is complex conjugation, this gives
\[
                     \bar I=(\bar\beta_2/\beta_1)I.            \tag{3}
\]
The multiplier in (3) has relative element norm one to \(F\), by equality of the two absolute norms. Hilbert 90 gives \(\bar\beta_2/\beta_1=u/\bar u\), so \((u)I\) is invariant. This step rules out an additional ambiguous class from a nontrivial relative unit norm. It is the specific use of having *both* principal norms. The distinction between invariant classes and invariant ideal representatives is classical. [Lemmermeyer, Proposition 1](https://arxiv.org/pdf/1309.1071).

An invariant fractional ideal is a product of a class extended from \(F\) and primes ramified in \(L/F\), each with exponent zero or one. At split primes the two valuations are equal, inert prime ideals are already extended, and the square of a ramified prime is extended. Every ideal extended from \(F\) is principal. By the maximal-order calculation the ramified places at finite primes are precisely the dyadic prime and the primes above \(\ell\mid N\).

* Over two there is one quartic prime \(R_2\) with total ramification index four and residue degree one. Its norm to \(K_2\) is the unique ramified prime \(T_{2,2}\), and \(j_1T_{1,2}=j_2T_{2,2}=R_2^2=j_F(\pi)\) is principal.
* If \(\ell\mid N\) splits in \(F\), there are two quartic primes over it, each of ramification index two and residue degree one over \(\mathbb Q\). Each has norm \(T_{2,\ell}\) to \(K_2\). Their product is \(j_1T_{1,\ell}=j_2T_{2,\ell}\).
* If \(\ell\mid N\) is inert in \(F\), there is one quartic prime of ramification index two and residue degree two over \(\mathbb Q\). It equals \(j_1T_{1,\ell}=j_2T_{2,\ell}\) and has relative norm \(T_{2,\ell}^2=(\ell)\).
* Three ramifies in both \(F\) and \(K_2\) and is unramified in \(L/F\). Thus \(j_2T_{2,3}=j_F(\sqrt3)\) is principal, including when the latter ideal splits further upstairs.

These local conclusions use only the tower law and the explicit discriminants. In \(K_2\), the classes of \(T_{2,2}\) and all \(T_{2,\ell}\) for \(\ell\mid N\) are independent: a nonempty subset has squarefree norm \(m\mid2N\), and its principality would give \(x^2+6Ny^2=m<6N\) with integers \(x,y\). This forces \(y=0\), contrary to \(m>1\) being squarefree. Applying the norm to \(K_2\) now eliminates \(R_2\) and forces both or neither of the two primes over each split native \(\ell\). Thus \(K\) is generated by the classes \(j_1T_{1,\ell}\) for \(\ell\mid N\). Their product is principal because \((\theta)=T_{1,2}\prod_{\ell\mid N}T_{1,\ell}\) and \(j_1T_{1,2}\) is principal. Equation (1) maps these generators to the individual sign flips, whose only relation modulo simultaneous sign is their full product. It follows that
\[
          \kappa:K\ \xrightarrow{\ \sim\ }          \{a\bmod N:a^2=1\}/\{\pm1\},\qquad |K|=2^{w-1}.       \tag{4}
\]
In particular, for a semiprime the nonidentity class is the same extension from either native prime in either imaginary field.

## Converting one exact sample

In the imaginary quadratic field \(K_i\), every two-torsion class is represented by a product of ramified prime ideals. Complex conjugation acts by inversion, and the multiplier relating an ideal to its conjugate has absolute norm one if it generates their ratio. Hilbert 90 therefore gives an invariant representative. As above, its class is generated by the ramified primes. The only relation between these classes is their full product \((\theta_i)\): any nonempty proper subset has squarefree norm \(1<m<s_iN\) and cannot be principal by the same binary norm argument. Consequently the kernel of \(j_1\) on two-torsion consists of the two classes generated by \(T_{1,2}\), and the kernel of \(j_2\) there comprises the four classes generated by \(T_{2,2},T_{2,3}\). Equation (4) and the explicit local principalizations give both claims, including the exact cardinalities. These assertions cover capitulation.

Suppose a uniform quartic class \(X\) is supplied over a norm pair with a specified preimage \(Y\), and let \(U=X/Y\). Read a representative \(z_0\) of \(\kappa(U)\) and take \(d=\gcd(N,z_0+1)\). The elementary ideals \(T_{i,d}\) have extensions equal to \(U\) by (4). Switching the sign representative replaces \(d\) by \(N/d\), which gives the same image. To sample uniformly from \(\mathrm{Cl}(K_i)[2]\), multiply \(T_{i,d}\) by a uniform element of the known auxiliary kernel of \(j_i\). One fair bit suffices in \(K_1\) and two in \(K_2\). Multiplication by any supplied half now gives one exact uniform half of that target. Conversely, dividing a uniform quadratic half by a specified half gives uniform quadratic two-torsion, whose extension is uniform in \(K\). Multiply by \(Y\) to sample its entire joint fiber. Neither direction factors \(d\), computes a class number, or searches for a generator of a positive-rank quartic unit group.

Given the factors of \(N\), a fair independent subset of its native primes immediately samples \(K\) by the displayed generators. Conversely independent uniform draws from the identity fiber produce independent uniform relative sign patterns. Each pair of distinct native primes remains unsplit after \(r\) draws with probability \(2^{-r}\). Refining a list of divisors by gcd against each draw separates all factors in \(O(1+\log w)\) expected samples by a union bound, with primality certification detecting completion. For semiprimes the expected number of draws is two. A procedure returning any mixed class on a given input already gives a split by (1).

An independently obtained quartic lift can therefore provide exactly the missing relative sign. The public product of supplied quadratic halves gives one particular lift and synchronizes the common-terminal comparison. The computation here transfers randomness across the two descriptions; an input-only construction of a fresh lift at the quarter-scale target cost remains open.

