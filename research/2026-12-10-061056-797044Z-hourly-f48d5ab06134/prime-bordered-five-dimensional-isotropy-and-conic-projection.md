# Prime-bordered five-dimensional isotropy and the remaining conic projection

This note acquires a rational isotropic vector for a concrete class of five-dimensional forms, using an explicitly named prime-progression input. It does not acquire the original conic point or a useful-coordinate incidence bound. ROOT proposed the test; the rank-eight completion was independently checked at outline by the norm-one reviewer. No numerical experiment was performed.

## 1. Input and exact prime border

Let \(Q\) be an indefinite symmetric integral \(5\times5\) matrix with odd nonzero determinant \(\Delta\) and Smith invariants
\[
                         (1,1,1,1,|\Delta|).
\tag{1}
\]
Negate \(Q\), if necessary, so its signature is \((4,1)\) or \((3,2)\). This does not change its zeros. From this point, \(Q\) and \(\Delta=\det Q\) denote the normalized matrix and its determinant. Put \(D=|\Delta|\).

The analytic input is the fixed-progression source in [Prime suppliers from a fixed zero-free half-plane, Section 2](prime-suppliers-from-a-fixed-zero-free-half-plane.md). Given a written unit class modulo \(M\), it returns a verified prime in that class, of \(O(\log(M+2))\) bits, in expected polynomial bit work without factoring \(M\). That source invokes its stated uniform Dirichlet zero-free theorem. The present result composes with that input; it does not independently prove that analytic theorem.

Draw \(X\) uniformly modulo \(D\), in five coordinates, until
\[
             s=X^{\mathsf T}\operatorname{adj}(Q)X,\qquad\gcd(s,D)=1.
\]
At every odd \(r\mid D\), \(Q\bmod r\) has rank four, so its adjugate is nonzero symmetric rank one. Its quadratic form is therefore \(c_rL_r(X)^2\), with \(c_r\ne0\) and \(L_r\) a nonzero linear form. This uses local congruence diagonalization, not an identification of the two Smith transformations as an isometry. CRT gives exact acceptance
\[
 \varphi(D)/D=\prod_{r\mid D}(1-1/r)\ge(1+\log_2D)^{-1}.
\tag{2}
\]
The product is not computed. Prime powers do not alter the unit events; \(D=1\) is vacuous.

Choose a prime in the unit CRT class
\[
                  p\equiv3\pmod8,\qquad2p\equiv-s\pmod D,
\]
and set
\[
 z=(2p+s)/\Delta,\qquad
 Q_6=\begin{pmatrix}Q&X\\X^{\mathsf T}&z\end{pmatrix}.
\tag{3}
\]
Then \(z\) is integral and
\[
                         \det Q_6=z\Delta-s=2p.
\tag{4}
\]
Its Schur complement has sign \(\operatorname{sgn}(2p/\Delta)\), so both normalized input signatures give signature \((4,2)\). All entries have polynomial bit length. Only the known primes \(2,p\) divide the determinant.

This replaces Castel's short prime-completion search by a prime of polynomially enlarged numerical size. Its bit length remains small; the deferred short-completion probability estimate is not used.

## 2. Two explicit binary complements

Let \(\epsilon_v(A)\) denote the Hasse invariant at a place \(v\). The positive forms
\[
                    B_0=\operatorname{diag}(1,2p),\qquad
                    B_1=\operatorname{diag}(2,p)
\tag{5}
\]
have determinant \(2p\); their Hasse invariants differ by \((2,p)_v\), equal to \(-1\) exactly at \(2,p\). Choose \(B\) with
\[
                         \epsilon_p(B)=\epsilon_p(Q_6).
\tag{6}
\]
Rational diagonalization, valuations at the known prime \(p\), and Legendre symbols compute this test. Numerators and denominators of the diagonal entries need not be factored.

At odd primes other than \(p\), \(Q_6\) is integral unimodular and has Hasse invariant one. Its real invariant is \(-1\). Reciprocity and (6) give
\[
                 \epsilon_v(Q_6)\epsilon_v(B)=(-1,-1)_v
                 \quad\text{at every place}.
\]
For binary \(B\),
\(\epsilon_v(-B)=\epsilon_v(B)(-1,-1)_v(-1,2p)_v\).
The cross term is \((2p,2p)_v=(-1,2p)_v\). Consequently
\[
 Q_8=Q_6\perp(-B),\quad \operatorname{sign}(Q_8)=(4,4),\quad
 \det Q_8=(2p)^2,\quad \epsilon_v(Q_8)=1.
\tag{7}
\]
These are the invariants of four hyperbolic planes. Rational classification proves \(Q_8\simeq H^{\perp4}\). The required local choice is acquired from two forms; no class-group algorithm is used.

## 3. Integral reduction and its actual invoice

Apply Simon's known-prime minimization, Algorithm 3, retaining all transformations. Only \(2,p\) occur, each initially of determinant valuation two. The operations preserve rational hyperbolicity, including whole-form rescalings, and preserve trivial determinant squareclass in dimension eight.

The output determinant is one. At \(2\), Proposition 10 permits terminal valuation at most one, hence zero by even parity. At an odd prime, terminal valuation two would have an anisotropic binary scaled radical, since otherwise Lemma 8 removes it. Its six-dimensional unit part would have Witt index two, since otherwise Lemma 9 removes it. The nonzero second Witt residue contradicts hyperbolicity. Thus no determinant factor remains.

There are only a constant number of valuation drops. The operations use fixed-size linear algebra and square roots over the known finite fields; transformation bit lengths are polynomial. We do not split a rational hyperbolic plane and then ask to factor an incidental denominator-cleared determinant.

For the integral unimodular output, use Simon's exact indefinite reduction and unimodular Algorithms 1 and 2. Fix the reduction parameter \(c=199/200\), so \(193/196<c<1\) as required by the small-rank theorem. Recursive dimensions are \(8,6,4,2\). In this range the reduction returns a zero directly or among sums of two Gram--Schmidt vectors. The higher-dimensional fallback involving additional determinant factorizations is never reached. A primitive zero in a unimodular lattice has a pairing row of gcd one, so Bezout and integral basis changes split each hyperbolic block. Pullback yields a rational four-dimensional totally isotropic subspace \(W\) of \(Q_8\).

The exact reduction is an imported published polynomial-time primitive; the small-rank guarantee is Simon's separate Theorem 6 for dimensions at most nine. This uses that precise range, not the broad draft complexity claim in his general-dimensional introduction. Constantly many local reductions, fixed-size linear algebra, known-prime square roots and polynomial transformation bounds give expected polynomial bit work in the original written input.

Let \(E\) be the original five-coordinate subspace. Rational row reduction computes
\[
                          \dim(W\cap E)\ge4+5-8=1.
\tag{8}
\]
Any nonzero vector in the intersection, with denominators cleared and content removed, is an integral zero of \(Q\) of polynomial written size. This is the actual source theorem for (1), under the stated prime input. No uniform distribution on points, heights, primitive lines, or orientations is asserted.

## 4. The acquired lift and its exact residual

For positive odd coprime \(N,\ell\), take
\[
                         Q=\operatorname{diag}(1,\ell,-N,1,1).
\tag{9}
\]
It satisfies (1). The explicit border
\[
                         X=(0,1,1,0,0)^{\mathsf T},\qquad s=\ell-N
\]
is already a unit modulo \(N\ell\). The acquired zero satisfies
\[
                         Nw^2=x^2+\ell z^2+u^2+v^2,
\tag{10}
\]
with \(w\ne0\) by positivity. The residual is exactly \(u^2+v^2\); no step prices \(u=v=0\).

A nonzero zero of the quaternion norm form
\[
                         u^2+\ell z^2-N(v^2+\ell t^2)
\tag{11}
\]
would give
\[
 (x,z',w)=(uv+\ell zt,zv-ut,v^2+\ell t^2),\qquad
                         x^2+\ell z'^2=Nw^2,\quad w>0.
\tag{12}
\]
Conversely a conic point gives a zero of (11), with \(t=0\). Its determinant is \((N\ell)^2\); acquiring that zero is the original conic problem in another presentation. Adding \(e h^2\) instead leaves
\[
 \operatorname{Norm}_{\mathbb Q(\sqrt{-\ell})/\mathbb Q}
 \frac{u+z\sqrt{-\ell}}{v+t\sqrt{-\ell}}
                         =N-\frac{e h^2}{v^2+\ell t^2}
\tag{13}
\]
when the denominator norm is positive.

All choices above use public data and independent coins. If \(\ell\) was acquired from released \(y=Y^2\bmod N\) through a source preserving the conditional private root fiber, these operations preserve that fiber. They do not supply a second modular root.

## 5. The more directly readable five-variable test

Consider
\[
                    \widetilde Q=\operatorname{diag}(1,\ell,-N,-N,-N).
\tag{14}
\]
A primitive zero with \(\gcd(z,N)=1\) returns \(xz^{-1}\), a root of \(-\ell\bmod N\); a proper coordinate gcd gives a factor. An arbitrary isotropic-vector theorem gives no probability for these events.

Its Smith invariants are \((1,1,N,N,N\ell)\). The literal initial minimization scales the first two coordinates by \(N\), then divides the form by \(N\), giving
\[
                    \widetilde Q_1=\operatorname{diag}(N,N\ell,-1,-1,-1).
\tag{15}
\]
Every pulled-back zero has \(x,z\) divisible by \(N\). Primitive normalization escapes only through common content in the other three coordinates, or a proper gcd. The next modular minimization chooses an isotropic line for the ternary sum of squares modulo \(N\); its transformation constrains the three old negative coordinates modulo \(N\) to a scalar multiple of that line. A unit scalar retains the bad chart; a whole-\(N\) scalar permits cancellation. No distribution for the subsequent output scalar is proved here.

When the original conic is soluble and \(\ell\equiv3\pmod4\) is prime, (14) has Witt index exactly one. The conic form is \(H\perp\langle N\ell\rangle\), hence (14) is \(H\perp N\langle\ell,-1,-1\rangle\). The ternary residual is anisotropic because \(\ell\) is not a sum of two rational squares. An isotropic rational two-plane in (14) is therefore unavailable. This is scoped to the displayed form and transformations, not a success bound over different acquired lines.

## Primary bindings and remaining operation

[Castel, Solving quadratic equations in dimension 5 or more without factoring](https://msp.org/obs/2013/1-1/obs-v1-n1-p11-s.pdf), Algorithm 2.19/Theorem 2.20 and its intersection argument, printed pp.227--231. Downloaded PDF: 756423 bytes, SHA-256 b0e47dfb5b59801909f3e871f52876fe163c7ba3b292e1c76ed1171b8db46889. The deferred general complexity analysis is not imported.

[Simon, Quadratic equations in dimensions 4, 5 and more](https://simond.users.lmno.cnrs.fr/maths/Dim4.pdf), Algorithms 1--3, Lemmas 5/8/9 and Proposition 10, printed pp.3--7. Downloaded PDF: 225510 bytes, SHA-256 d6f05535e58c846757ea636c1197ca93f2daef564670e50655a73b9ee5b101d3. The small-rank statement is [Simon, Formes quadratiques unimodulaires réduites en petite dimension, Theorem 6](https://simond.users.lmno.cnrs.fr/maths/Det1.preprint.pdf). The underlying polynomial reduction is [Simon, Solving quadratic equations using reduced unimodular quadratic forms, Math. Comp.74 (2005),1531--1543](https://doi.org/10.1090/S0025-5718-05-01729-1); its full proof is not recertified here.

The remaining target operation is a paid conic projection or useful-coordinate incidence theorem. This note supplies neither that operation nor an all-input \(L_N[1/4,O(1)]\) factoring conclusion.

## Addendum: a transverse eight-dimensional completion already contains the root

Assume \(N>1\). This separately audits a direct three-coordinate completion of (14), avoiding its initial singular minimization. Let
\[
             M_8=\begin{pmatrix}\widetilde Q&T\\T^{\mathsf T}&B\end{pmatrix}
\tag{16}
\]
be any integral symmetric completion, with \(B\) of size three. Let \(C\) be the bottom three rows of \(T\), pairing the three original \(-N\) coordinates with the auxiliaries.

Modulo \(N\), eliminate the couplings of the invertible head block \(\operatorname{diag}(1,\ell)\). Only the auxiliary block changes; the remaining six-dimensional block is
\[
                  \begin{pmatrix}0&C\\C^{\mathsf T}&B'\end{pmatrix}.
\]
Its determinant is \(-(\det C)^2\), independently of \(B'\), as a polynomial identity requiring no inverse of \(C\). Thus
\[
                          \det M_8\equiv-\ell(\det C)^2\pmod N.
\tag{17}
\]
If \(M_8\) is rationally hyperbolic, its positive integral determinant is an exact integer square \(d^2\), found by integer square root. A proper \(\gcd(\det C,N)\) is a verified factor. If that gcd is one, (17) already gives
\[
                              d(\det C)^{-1}\pmod N
\]
as a square root of \(-\ell\), before any isotropic-subspace call. If the gcd is \(N\), this formula supplies no root; that singular branch needs its own argument. For rational completions whose entry denominators are units modulo \(N\), (17) holds directly in that localized ring. The exact rational square root \(d\) also has unit denominator, so the same modular division applies. Nonunit denominators must first pass their own gcd test.

For example, take \(C=I_3\), zero head couplings, and \(B=\operatorname{diag}(0,0,-k)\), \(k\ge1\). The signature is \((4,4)\) and the determinant is \(\ell(Nk-1)\). The progression source can make \(Nk-1\) prime, but that does not make the determinant a square. Imposing the square condition would already acquire the root by (17); that extra condition has not been priced.

A transverse hyperbolic completion is therefore sufficient for the missing root, but remains unacquired. This conclusion is restricted to the displayed completion format. It gives no general obstruction to other point sources or to a useful distribution on the singular branch.
