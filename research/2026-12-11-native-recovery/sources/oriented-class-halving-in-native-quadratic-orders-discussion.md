# Modular roots and class halves in native quadratic orders

Let \(M\) be odd and positive, \(v=2M\), \(\theta^2=-v\), and \(O=\mathbb Z[\theta]\). The input is a written invertible fractional \(O\)-ideal \(C\) locally equal to \(O\) at the primes dividing \(2M\). Write \(m=\operatorname{Nm} C>0\) for its rational lattice norm. There are mutually inverse expected-polynomial-bit maps between the following finite sets.

* Roots \(r\) of \(r^2=m\bmod M\).
* Proper ideal classes \(H\) with \(H^2=[C]\).

The forward map gives an ideal of the specified class and a principal generator certifying its square. Both directions use arithmetic in the written order, including prime powers in \(M\). The signs at the odd primes and a normalization at two specify the maps. Rational residues below always have invertible denominator at the indicated modulus.

## A conic point with the prescribed residue

Multiply \(C\) by a positive rational scalar \(s\) to get an integral primitive ideal \(A\). Clear denominators in the written basis and divide by the integer content of the resulting ideal. The scalar is a unit at \(2M\). The Hermite normal form is \(A=(a,b+\theta)\), where \(a=s^2m\) and \(c=(b^2+v)/a\) is integral. Indeed if the second HNF diagonal is \(h\), stability under \(\theta\) forces \(h\) to divide both the first diagonal and the off-diagonal. Primitivity gives \(h=1\). Take the odd lift \(r_a\) of \(sr\bmod M\). Then \(r_a^2=a\bmod v\).

Let \(F\) be the symmetric matrix with rows \((a,b),(b,c)\). Choose \(u\equiv-r_a/a\bmod v\) and take
\[
  V=\begin{pmatrix}c&-b&u\\-b&a&0\\0&0&-1\end{pmatrix}.
\]
The matrix \(T=v^{-1}V^t\operatorname{diag}(F,-1)V\) is integral, with top block \(\operatorname{adj}F\), upper right column \((u,0)^t\), and bottom diagonal \((au^2-1)/v\). Its determinant is \(-1\) and its signature is \((2,1)\). Each image vector \((X,Y,Z)^t\) of \(V\) satisfies \(aX+bY\equiv r_a Z\bmod v\). This is the Gauss unimodular construction with the prescribed modular root. [Simon, sections 4–6](https://www.numdam.org/item/10.5802/jtnb.543.pdf#page=14)

Reduce \(T\) by a unimodular \(W\) to \(\operatorname{diag}(1,1,-1)\). Simon’s indefinite ternary reduction applies with the known determinant \(-1\). Alternatively \(T_+=v^{-1}V^t\operatorname{diag}(F,+1)V\) is positive, has determinant one and bounds the absolute bilinear form of \(T\) by Cauchy–Schwarz. Compute an LLL basis for \(T_+\). If its first vector \(e\) is isotropic for \(T\), extended gcd gives \(f\) with \(e^tTf=1\). Reduce \(f^tTf\) to zero or one by adding a multiple of \(e\). The plane is unimodular, and its orthogonal complement has generator \(g\) of norm one. For \(f^tTf=1\) the basis \(f,g,e-f\) diagonalizes. For \(f^tTf=0\) use \(e+g,f-g,e-f+g\). Otherwise the first squared Gram–Schmidt length for \(T_+\) is at least one since \(e^tTe\) is a nonzero integer. The next two squared lengths are at least \(1/2,1/4\) by the LLL inequalities. Their product with the first is one, bounding all three above by absolute constants. Size reduction bounds the full lengths, hence the transformed entries of \(T\). There are only finitely many bounded integer matrices of this signature and determinant. Each is integrally equivalent to the odd indefinite unimodular form of this signature, so exhaustive search for a diagonalizing basis on this bounded list costs an absolute constant. All variable-height operations here take polynomial bit time. [Simon’s unimodular reduction](https://doi.org/10.1090/S0025-5718-05-01729-1)

Choose \(t\) uniformly modulo \(M\) and apply \(VW\) to \((1-t^2,2t,1+t^2)^t\). Its last coordinate \(Z(t)\) is a quadratic polynomial. The last row of \(VW\) is the negative last row of \(W\), nonzero modulo every prime. The transformation taking a linear functional on the three displayed coordinates to the coefficients of a quadratic in \(t\) has determinant of absolute value four. At most two slopes modulo each odd prime make \(Z(t)=0\). Test \(\gcd(Z(t),M)=1\) and retry. For \(k=\omega(M)\) the success probability is at least \(1/(2k+1)\) by multiplying \(1-2/p_i\) and using \(p_i\ge2i+1\). The conic has \(Z\ne0\) over the reals since \(F\) is positive definite. The resulting
\[
       \kappa_0=\frac{aX+(b+\theta)Y}{sZ}
\]
has norm \(m\), is a local \(O\)-unit at each odd \(p\mid M\), and has scalar part \(r\bmod M\). At two, \(O_2\) is the maximal order of a ramified quadratic field with uniformizer \(\theta\). The odd norm makes \(\kappa_0\) a unit there. Both rational coordinates are thus dyadic integers. This provides the local control directly from the conic parameter.

## Normalization at two and the class half

For \(\kappa=A+B\theta\) of this norm, \(A\) is odd. Normalize \(A\equiv1\bmod4\). If it is three modulo four, multiply by
\[
             \lambda_2=\frac{2+\theta}{2-\theta}
                   =\frac{2-M}{2+M}+\frac{2}{2+M}\theta .
\]
Its norm is one, its scalar part is minus one modulo four, and its second coordinate is even. Its scalar part is one modulo \(M\), and it is a local unit at every prime dividing \(2M\). Products reduce on scalar parts modulo \(M\) since \(\theta^2=-2M\).

Put \(D=C/(\kappa)\) and compute \(K=O+D\). Since \(\operatorname{Nm}D=1\), \(D\bar D=O\), so \(K=D\bar K\). The ideal \(K\) is locally \(O\) at \(2M\) and is invertible elsewhere where the written order is maximal. Consequently
\[
                 K^2=C\left(\frac{\operatorname{Nm}K}{\kappa}\right).
\]
The independent quadratic reviewer suggested this ideal-sum construction and its equivariance when the two inputs share a norm element. HNF sums and lattice indices provide the class and its displayed principalizer.

For two admissible normalized \(\kappa_1,\kappa_2\) at the same \(C,r\), set \(\lambda=\kappa_2/\kappa_1\). At each odd \(p\mid M\) it has residue one in the residue field, so \(\eta=1+\lambda\) is a unit even if the local order is nonmaximal. At two, \(m=A^2+2M B^2\bmod4\) fixes the parity of \(B\). Together with \(A=1\bmod4\) this gives \(\kappa_2-\kappa_1\in(\theta)^3 O_2\). Thus \(\eta\) has dyadic valuation two, is nonzero, and \(\eta/\bar\eta=\lambda\). For the two resulting ideals the quotient \(U=K_2(\eta)/K_1\) is conjugation invariant. It equals the unit ideal at odd \(p\mid M\) and \(2O_2\) at two. At every other prime \(O\) is maximal and unramified. Conjugation invariance gives equal exponents in a split pair or a rational prime power at an inert prime. Thus \(U\) is rational principal by equality at all localizations, proving \([K_1]=[K_2]\). The same argument with a shared \(\kappa\) shows that every good ideal \(H\) satisfying \(H/\bar H=C/(\kappa)\) has class \([K]\).

## The inverse and the ramified signs

Given a class half, take a good representative \(H\). Reduce its primitive binary form and use the unimodular first column \((1,t)\) until the new leading coefficient is coprime to \(2M\). The primitive form has at most one forbidden finite slope modulo each odd \(p\mid M\) by rank one, and at least one good slope at two. Uniform slopes cost polynomial expected work. Find a generator \(s_0\) of \(H^2/C\) by binary Gauss reduction. Equivalently a shortest nonzero element of this principal ideal for the field norm is a generator since the least nonzero norm in \(O\) is one. Then \(\kappa=\operatorname{Nm}H/s_0\) has norm \(m\) and \(H/\bar H=C/(\kappa)\). It is a unit at \(2M\). The only order units are \(1,-1\). Choose the sign of \(s_0\) giving scalar part \(1\bmod4\), and read the scalar part of \(\kappa\) modulo \(M\). This squares to \(m\) and its forward image is \([H]\). Replacing \(H\) by \((b_0)H\) for another good representative multiplies \(\kappa\) by \(\bar b_0/b_0\) before sign selection. This norm-one factor has scalar part one modulo \(M\). At two it has scalar part one modulo four and even second coordinate, by writing \(b_0=u+w\theta\) with \(u\) odd and dividing by its odd norm. Hence the inverse depends only on the class. Applied to the forward certificate it returns the original \(r\).

Let \(d\mid M\) be unitary and let \(r'\) agree with \(-r\) at the full prime powers of \(d\) and \(r\) at those of \(M/d\). Set \(\eta_d=d+\theta\) and \(\lambda_d=\eta_d/\bar\eta_d\). Its scalar part is \((d^2-v)/(d^2+v)\), and its second coordinate is \(2d/(d^2+v)\). At \(p^e\parallel d\) cancel \(p^e\) in the first fraction to get \(-1\bmod p^e\). At prime powers of \(M/d\) it equals one. The second coordinate is integral at all these primes. At two the scalar part is one modulo four and the second coordinate is even. Thus \(\lambda_d\kappa_r\) is admissible for \(r'\). The invertible ambiguous ideal \(I_d=(d,\theta)\) has norm \(d\) and \(I_d^2=dO\) by \((d,v/d)=1\). At \(p\mid d\) one has \((\eta_d)_p=(I_d)_p\) by containment and the norm valuation \(v_p(d^2+v)=v_p(d)\). At the other primes of \(2M\) both are units. The stable quotient \(K_{r'}(\eta_d)/(K_r I_d)\), using these norm elements, is locally trivial at \(2M\) and rational principal elsewhere as above. We obtain
\[
                            [K_{r'}]=[K_r][I_d].
\]
Changing every odd sign gives the known class \(I_M\). The exact \(d\) is \(\gcd(M,r+r')\), including repeated odd primes.

## Norm-preserving twists and relations for existing classes

For a good ideal \(J\) of norm \(m\), take any good invertible \(I\) and put \(B=JI/\bar I\). The same normalized \(\kappa\) at root \(r\) is admissible for \(J,B\). The good ideal \(K_J I\) has quotient by its conjugate \(B/(\kappa)\), so \(K_B/(K_J I)\) is rational principal when using this shared \(\kappa\). Independence of the conic choice gives \([K_B]=[K_J][I]\) also for independently run extractions. This accounts for the representation information carried by the twist.

For a constructive application, let \(M=N\) or \(17N\) in the native paired-label sampler, \(N\) odd and prime to 34. Start with an already held class, choose a good reduced-and-adjusted integral representative \(C_0\) also prime to 17, and write \(c_0=\operatorname{Nm}C_0\). Its splitting character at \(c_0\bmod136N\) is positive since inert primes occur with even norm valuation and ramified places are excluded. The one-prime or two-prime progression algorithm produces a factored split norm \(m_0\equiv c_0\bmod136N\) and an ideal \(J_0\) of that norm. The norm of \(C_0/J_0\) has the explicit root one modulo \(M\). The forward map gives \(C_1\) and a principal certificate with \([C_0]=[J_0][C_1]^2\). Re-reduce \(C_1\), recording the scalar, and repeat. After \(k\) steps,
\[
                [C_0]=[C_k]^{2^k}\prod_{j=0}^{k-1}[J_j]^{2^j}.
\]
Every correction ideal has norm supported on one or two known primes. Good reduced-and-adjusted representatives have polynomial bit size by the slope bound. Each certificate can be verified on the individual equality. A bound \(k=O(\log(2M))\) suffices to leave only odd order in the terminal power, by the elementary reduced-form count. Expected work averaged over the original paired label is polynomial in \(k\) and input length by the uniform progression bound. An individually prescribed exceptional label retains the cost given by that bound. Corrections at different stages can introduce new ideal columns. The number of independent relations thereby obtained on a previously fixed set of columns remains an additional question. [Native factored progressions and label costs](/tmp/native-genus-lifts-of-written-units-and-factored-norm-intertwiners-discussion.md)

## Deterministic slopes and multiplication of marks

The forward and inverse maps themselves can be made deterministic in polynomial bit time. The earlier odd-discriminant halving argument uses a three-value CRT selection that applies here too. For \(Z(t)\) above, each odd \(p\mid M\) has a good value among \(0,1,2\). Start with \(T=M\). At \(j=0,1,2\) compute \(V=\gcd(T,Z(j)^e)\) for \(e=\lceil\log_2(2M)\rceil\) using a modular power. Set \(t=j\) on the full block \(T/V\) by CRT, then replace \(T\) by \(V\). The three assigned blocks are coprime and exhaust \(M\). This yields \(Z(t)\) coprime to \(M\). For finding a good representative in the inverse map, the leading form at \((1,t)\) has a good value among these three modulo every odd prime, also at least one good value among \(0,1\) modulo two. Apply the same selection modulo \(2M\). An additional coprimality constraint at 17 in the native correction iteration uses the same finite grid, since a primitive form gives a nonzero polynomial modulo 17. The deterministic statement applies to class halving and inversion with written inputs. The auxiliary prime progression search used for the recursive application still has its own expected-time bound. [Three-value CRT in odd-discriminant marked halving](/tmp/odd-discriminant-marked-halving-discussion.md)

For \(m_i=\operatorname{Nm}C_i\), let \(b_i=(m_i-1)/2\bmod2\) and write \(\mathcal K(C_i,r_i)\) for the output class. The pair product satisfies
\[
 \mathcal K(C_1,r_1)\mathcal K(C_2,r_2)=
 \mathcal K(C_1 C_2,(-1)^{b_1b_2}r_1 r_2).
\]
Indeed normalized \(\kappa_i=A_i+B_i\theta\) have \(B_i\equiv b_i\bmod2\). Their product has scalar part \(1-2M B_1 B_2\bmod4\). Multiplication by the sign in the formula restores the dyadic normalization while leaving the generated principal ideal unchanged. The two output ideals multiply to a good ideal whose quotient by its conjugate is \(C_1 C_2/(\kappa_1\kappa_2)\). Uniqueness for this norm element proves the identity. In a known principal relation, comparison of the product mark to the normalized scalar part of the principalizer thus gives the ramified unitary divisor by an ordinary gcd.
