# Coherent prime-power square witnesses for one reciprocal field

Fix a monic reciprocal irreducible binary polynomial \(h\) of degree \(2k\). In the large-radix construction, \(N=3^a n\) is the padded odd input, \(s\) is a power of two, \(m=s^2\), \(T=\kappa N\), \(k\ge4\), and \(m\ge100k\). The integer field is represented by its monic reciprocal polynomial \(F\) of degree \(2k\), with \(F\bmod2=h\), \(F(m)=T\), and coefficient height at most \(B\). Write \(F(Y)=Y^k f(Y+Y^{-1})\), and write \(g^-(u)=(-1)^k g(-u)\) for the monic reflection of a degree-\(k\) polynomial. An ordinary reciprocal square witness \(G(X)=X^k g(X+X^{-1})\) satisfies \(F(X^2)=G(X)G(-X)\) exactly when \(f(u^2-2)=g(u)g^-(u)\). [Native parameters, integral coordinates and trace identity](affine-reciprocal-field-sampling-and-finite-field-square-tests.md).

Supply distinct primes \(\ell>4(k+1)\) with \(\ell\nmid 2m(m+1)T\), and put \(P=\prod\ell\). Call \(g\) a **coprime witness** at \(\ell\) if the trace identity holds over \(\mathbb F_\ell\) and \(\gcd(g,g^-)=1\). There is an exact sampler for \(F\), uniform in the entire height box conditioned on the existence of a coprime witness at every supplied prime. It returns a uniform coprime witness at each prime conditional on \(F\), independently across primes. Each selected witness determines one polynomial over \(\mathbb Z_\ell\) for this same integer \(F\). Later requests may choose the prime and precision based on any earlier output. Setup takes expected work polynomial in the written input under the height safeguard below. A response modulo \(\ell^e\) takes polynomial work in the input and \(e\log\ell\).

## Selecting the first residue

Put \(v=s+s^{-1}\bmod\ell\), which is nonzero. The evaluation condition on \(g\) is \(g(v)g(-v)=(-1)^kT/m^k\), a nonzero element of \(\mathbb F_\ell\). Choose \(g(v)\) uniformly among nonzero values, set \(g(-v)\) by the product and interpolate a uniform monic \(g\) of degree \(k\) at these two sites. Each permitted \(g\) has the same proposal probability.

Condition on the two prescribed values. The free interpolation directions include \(u^2-v^2\) and \(u(u^2-v^2)\). Fix a complementary set of coordinates and expose the coefficient of the odd direction first. Since \(\ell\) is odd, at most one choice makes \(g(u)-g(-u)\) identically zero. Otherwise that difference has at most \(k\) roots in the algebraic closure and is independent of the coefficient of the even direction. A common root of \(g,g^-\) must be among these roots and cannot be \(v\) or \(-v\), where \(g\) has prescribed nonzero values. At each other root the coefficient of the even direction enters with nonzero slope, so at most one of its \(\ell\) values gives a common root there. In particular,
\[
                 \Pr\{\gcd(g,g^-)=1\}\ \ge\ 1-(k+1)/\ell\ >\ 3/4 .             \tag{1}
\]
This estimate holds for every allowed pair of prescribed values.

Discard \(g\) if the gcd fails. For a coprime \(g\), factor it and let \(b\) count the distinct reflection orbits of its monic irreducible factors. Each orbit has two members. In \(gg^-\) their multiplicities are equal. A coprime witness of the same \(f\) puts the whole multiplicity on exactly one of the two members, giving \(2^b\) choices even when an irreducible occurs repeatedly in \(g\). Every choice preserves degree and the required product at \(v\). Retain \(g\) with probability \(2^{-b}\). Thus each eligible \(f\) contributes the same mass, with equal mass for its individual coprime witnesses conditional on \(f\).

Let \(\tau(g)\) count the monic divisors of \(g\). On the coprime event \(S\), \(2^b\le\tau(g)\). Divisor counting at the two prescribed sites gives \(\mathbb E\tau(g)\le8(1+\lfloor k/2\rfloor)\). By Cauchy–Schwarz the total acceptance is at least \(\mathbb E[\mathbf1_S/\tau(g)]\ge\Pr(S)^2/\mathbb E\tau(g)\). There are \(O(k)\) proposals in expectation per prime, each with polynomial expected bit cost. [Divisor estimate and finite-field factorization cost](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#complete-local-identities-in-expected-polynomial-work).

To impose the integer height, use \(F=F_0+2X(X-m)(mX-1)E\) with the \(k-1\) free reciprocal coefficients of \(E\). At each prime this parametrization is bijective onto the evaluation hyperplane. Combine the selected fields by CRT on \(E\), lift each coordinate uniformly to the enclosing interval of side length divisible by \(P\), and impose the final height test. On failure redraw everything, including the prime residues. The inner cube in each CRT class has constant relative volume when \(B\ge100k\max(\|F_0\|_\infty,P(m+1)^2)\). Future precision has no effect on this cutoff. [CRT box and height rejection](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#simultaneous-local-tests-on-one-integer-field).

## Returning any later precision

Hold \(H(u)=f(u^2-2)\) for the accepted \(F\). Start at a supplied prime with the ordered monic factors \((g,g^-)\) of \(H\bmod\ell\). Suppose \((A,D)\) is their lift modulo \(\ell^j\), and choose \(j<j'\le2j\). Take monic integer representatives of degree \(k\), form \(C=(H-AD)/\ell^j\bmod\ell^{j'-j}\), and solve
\[
                    D U+A V=C,\qquad \deg U,\deg V<k
\]
over \(\mathbb Z/\ell^{j'-j}\mathbb Z\). Modulo \(\ell\) this linear map of dimension \(2k\) is injective by coprimality, so its determinant is a unit at every precision. The factors \(A+\ell^jU,\ D+\ell^j V\) are the unique extensions modulo \(\ell^{j'}\). Reflecting both factors and interchanging them also extends the same ordered pair, since \(H\) is even. Uniqueness shows that the new second factor is the reflection of the first.

Double precision up to the requested \(e\) and return \(X^k A_e(X+X^{-1})\bmod\ell^e\) from the first factor. Exact modular linear algebra suffices. A cache answers a smaller subsequent request by reduction. This constructs one compatible inverse system of ordinary reciprocal witnesses at each supplied prime, including at fields having repeated factors within one side of the trace identity.

## Support under random prime selection

On the multiplier cover event choose one mathematical integral witness \(G\) giving a proper gcd against \(n\), **before** drawing the auxiliary primes. The cover gives such a \(G\) of height at most \(H_G=1+2(1+\kappa)m+3(m^2+1)\) with probability at least \(0.99\). Take \(B\ge(2k+1)H_G^2\) in addition to the preceding height guard. Both \(G\) and its associated \(F\) reduce to \(h\) modulo two, so they are irreducible over \(\mathbb Q\). Their monic trace polynomials \(g,f\) are also irreducible there. Indeed a monic trace factor of degree \(i\) gives a polynomial factor after substitution and multiplication by \(X^i\). If \(g=g^-\) and \(k\) is odd, \(u\) divides \(g\). For even \(k\), equality would give \(g(u)=q(u^2)\) and \(f(Y)=q(Y+2)^2\). Both cases contradict irreducibility. Thus \(R=\operatorname{Res}(g,g^-)\ne0\). [Planted integral witness and height](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#integral-coordinates-and-an-exact-height-cutoff).

Write \(L=\lceil\log_2(2N)\rceil\). The expansion of \(X^{-k}G(X)\) in \(X^i+X^{-i}\), whose trace polynomials satisfy \(D_i=uD_{i-1}-D_{i-2}\) with \(D_0=2,D_1=u\), gives \(\|g\|_\infty\le(k+1)2^{k+1}H_G\). Hadamard's inequality for the Sylvester matrix then gives \(\log(2|R|)=O(k(k+\log(k+2)+\log H_G))=O(L^2)\), uniformly in the planted choice. At every prime avoiding \(R\), the integral \(g\) reduces to a coprime witness, and its branch at all later precisions is the reduction of that same integral \(g\).

For fixed \(a_0\ge0\), choose \(t\le L^{a_0}\) distinct primes uniformly without replacement from \([Y,2Y]\), \(Y=\lceil L^{C_0}\rceil\), \(C_0>a_0+3\), excluding divisors of \(2m(m+1)T\). The interval has \(\gg Y/\log Y\) primes. The public exclusions remove \(O(L/\log Y)\), and \(R\) removes at most \(O(L^2/\log Y)\). Thus the conditional probability of losing the fixed witness at one or more chosen sites is \(O(tL^2/Y)<0.01\) for sufficiently large \(N\). Rejection of uniform integers by primality, gcd and repetition tests samples the menu in expected polynomial work. The sampler never needs \(R\) or the planted witness. [Prime number theorem](https://dlmf.nist.gov/27.12.E5).

For example \(t=\lfloor\sqrt L\rfloor\) and \(Y=\lceil L^6\rceil\) give \(\log P=o(L)\). With probability at least \(0.99^2\) over the multiplier and the subsequent prime menu, the conditional source has a factor-bearing integral witness in its support. The setup only conditions on residues modulo squarefree \(P\), so the native endpoint square count applies to this source as well. With \(B\) also at least \(P^2m^6\), its probability of a global square is at most \(O(Pm^2\sqrt{k/B})=O(\sqrt{k}/m)\), even if every later prime-power witness is queried. Taking the maximum of the stated lower bounds for \(B\) keeps \(B=N^{o(1)}\) when \(\log P=o(L)\). The support guarantee concerns existence of the planted choice in this law. [Endpoint square count after conditioning](affine-reciprocal-field-sampling-and-finite-field-square-tests.md#simultaneous-local-tests-on-one-integer-field).

## Every odd prime away from the prescribed evaluations

The sampler and its \(O(k)\) mean proposal count extend to every odd \(\ell\nmid m(m+1)T\). The finite-field estimate below holds down to \(\ell=3\) whenever the two prescribed values are nonzero. The native factor of three in \(N\) already excludes that prime from its menu. Fix the same prescribed nonzero values at \(\pm v\), and write \(g(u)=E(u^2)+uO(u^2)\). These values fix \(E(v^2),O(v^2)\), which cannot both vanish. The two polynomials are independent and uniform subject to those values and their leading-coefficient conditions. For \(d=\lfloor k/2\rfloor\ge2\), one of them, denoted \(A\), is monic of degree \(d\). The other, denoted \(C\), has degree at most \(D=d-1\) for even \(k\) and \(D=d\) for odd \(k\).

The gcd test is equivalent to \(E(0)\ne0\) and \(\gcd(E,O)=1\). Indeed a common root outside zero gives a common root of \(E,O\) by squaring, and the converse follows in the algebraic closure. Because \(v^2\ne0\) and the free degree permits interpolation at one more site, \(\Pr(E(0)=0)=1/\ell\). The factor \(y-v^2\) cannot divide both polynomials. For every other monic irreducible of degree \(j\le d-1\) apart from \(y\), CRT interpolation gives divisibility probability \(\ell^{-j}\) for each of \(A,C\), independently. With at most \(\ell^j\) monic irreducibles of degree \(j\), omitting the two linear factors bounds this part of the failure probability by \(1/(\ell-1)-2/\ell^2\). If an irreducible of degree \(d\) divides both, then \(A\) is that irreducible and \(C=cA\) for some scalar \(c\), possibly zero. Given \(A\), the prescribed value of \(C(v^2)\) allows at most one such polynomial, since \(A(v^2)\) and \(C(v^2)\) cannot both be zero. Its probability is at most \(\ell^{-D}\le1/\ell\). Combining the bounds gives
\[
   \Pr\{\gcd(g,g^-)=1\}\ \ge\
   1-\frac2\ell-\frac1{\ell-1}+\frac2{\ell^2}\ \ge\ \frac1{18}.
\]
This holds for every prescribed nonzero pair. The same multiplicity correction and divisor bound therefore still give \(O(k)\) trials per site, and the subsequent ordered lifting procedure applies verbatim.

## Keeping a factor-bearing field for a prescribed menu

For any finite menu of those primes, the planted-support guarantee can be made deterministic *conditional on the multiplier cover event*. Begin the existence argument with a planted integral \(G_*\) of height at most \(H_G\) and trace \(g_*\). At each \(\ell\), choose a coprime monic \(\tilde g_\ell\) with exactly the two values \(g_*(v),g_*(-v)\). Their product is nonzero, and the preceding bound guarantees a choice. Write \(M=m+1\), so \(v=M/s\bmod\ell\). Over \(\mathbb F_\ell\) the difference \(\tilde g_\ell(u)-g_*(u)\) is divisible by \(2(s^2u^2-M^2)\), with quotient \(H_\ell\) of degree at most \(k-3\). Define \(V_\ell(X)=X^{k-3}H_\ell(X+X^{-1})\), reciprocal of formal degree \(2k-6\). Lift the \(k-2\) independent coefficients of all \(V_\ell\) by centered CRT and reflect them, giving an integral \(V\) of the same symmetry with \(\|V\|_\infty\le P/2\).

With \(Q_m(Y)=(Y-m)(mY-1)\), set
\[
       \tilde G(X)=G_*(X)+2XQ_m(X^2)V(X),\qquad
       \tilde F(X^2)=\tilde G(X)\tilde G(-X).
\]
The identity \(X^2[s^2(X+X^{-1})^2-M^2]=Q_m(X^2)\) gives the prescribed trace \(\tilde g_\ell\) at every supplied prime. The added term is even in its coefficients, reciprocal of formal degree \(2k\), and has no constant or leading term. Thus \(\tilde G\) is monic reciprocal and has the original binary reduction. Its values at \(s,-s\) are exactly \(G_*(s),G_*(-s)\), so \(\tilde F\) has the prescribed evaluation \(T\), the same binary reduction \(h\), and the same proper factor readout. Furthermore
\[
       \|\tilde G\|_\infty\le H_G+M^2P,\qquad
       \|\tilde F\|_\infty\le(2k+1)(H_G+M^2P)^2,
\]
by \(\|Q_m\|_1=M^2\). Raising \(B\) to include this last bound preserves \(B=N^{o(1)}\) for \(\log P=o(\log N)\) with the native parameters and earlier choices of \(B\). The resulting source contains \(\tilde F\) and, jointly, the local branches agreeing with \(\tilde G\) at every later precision. This gives at least \(0.99\) probability of support over the multiplier alone for every such menu. The proof uses \(G_*\) to establish membership. The sampler itself uses only the written data, and its global-square frequency still satisfies the preceding upper bound.

The small-prime interpolation and deterministic coefficient correction were developed with the independent quadratic auditor.
