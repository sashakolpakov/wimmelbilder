# Random scalar shifts in finite-algebra power tests

A frequent singularity among scalar translates of a finite-algebra power test already implies a useful ordinary scalar exponent test. The reduction works over arbitrary finite free commutative algebras, including algebras with nilpotents. Its input is a success-density promise; it does not construct an exponent satisfying that promise on every integer.

Let \(N>1\) be odd and composite, let \(L=\lceil\log_2(N+1)\rceil\), and fix an integer \(E\ge2\). Suppose there are a finite free commutative unital \(R=\mathbb Z/N\mathbb Z\)-algebra \(A\) of rank \(r\ge1\), elements \(u,v\in A\), and a supplied rational \(0<\eta\le1\) such that
\[
 \Pr_{c\in R}\left[\det m_{(c+u)^E-(c+v)}\text{ is not a unit in }R\right]\ge\eta.       \tag{1}
\]
Here \(m_z\) denotes multiplication by \(z\) on the free module \(A\), and \(c\) is uniform on all of \(R\). The algebra, its two elements and the exponent are fixed before \(c\) is drawn.

**Theorem.** Under (1), a randomized algorithm using only \(N,E,r,\eta\) finds a verified proper divisor of \(N\) in expected work
\[
 \widetilde O(1+rL/\eta)\,
 \operatorname{poly}\bigl(L,\log(E+1),\log(r+1),\operatorname{bits}(\eta)\bigr).           \tag{2}
\]
The polynomial has an absolute fixed exponent. In particular, if \(r,\eta^{-1},\log(E+1),\operatorname{bits}(\eta)\le\exp(O(Q))\), where \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\), the bound is \(L_N[1/4,O(1)]\). No algebra arithmetic or singularity oracle is used by this algorithm. The role of the algebra is to prove that its public exponent has enough scalar annihilation density.

## The local norm bound

Fix a prime \(p\mid N\) and a residue field \(K=\mathbb F_{p^f}\) of \(A/pA\). Write the images of \(u,v\) in this field with the same letters. Their Frobenius orbits have sizes \(a,b\mid f\), and the monic orbit polynomials
\[
 Q_u(T)=\prod_{i=0}^{a-1}(T+u^{p^i}),\qquad
 Q_v(T)=\prod_{i=0}^{b-1}(T+v^{p^i})                    \tag{3}
\]
are irreducible over \(\mathbb F_p\). Each has distinct roots. Put
\[
 M=E-1,\qquad \alpha_p=\frac{\gcd(M,p-1)}{p-1}.        \tag{4}
\]

If the two orbits coincide, then \(a=b\) and \(v=u^{p^j}\) for some \(j\). An equality \((c+u)^E=c+v\), with \(c\in\mathbb F_p\) and \(c+u\ne0\), implies
\[
                 Q_u(c)^M=1.                         \tag{5}
\]
There are \(\gcd(M,p-1)\) possible nonzero values in (5), each with at most \(a\) preimages under \(Q_u\). The zero case adds at most \(a\) starts. Consequently the number of solutions is at most
\[
             a\gcd(M,p-1)+a.                         \tag{6}
\]
Only a necessary norm condition is used; no inverse norm map is assumed.

If the orbits are disjoint, \(Q_u,Q_v\) are coprime. Taking the norm from \(K\) gives the necessary equation
\[
             Q_u(c)^{Ef/a}=Q_v(c)^{f/b}.               \tag{7}
\]
Both values must be nonzero at a solution of the original equation. Let \(D\subseteq\mathbb F_p\) omit the zeros of \(Q_uQ_v\). At most two points are omitted, since either irreducible polynomial has an \(\mathbb F_p\)-root only when its degree is one. Multiplicative-character orthogonality bounds the number of solutions to (7) in \(D\) by
\[
 \frac1{p-1}\sum_{\chi}\sum_{c\in D}
       \chi\!\left(Q_u(c)^{Ef/a}Q_v(c)^{-f/b}\right).  \tag{8}
\]
In fact (8) equals that number.

For a character of order \(d\), the rational function in (8) is a \(d\)-th power over the algebraic closure exactly when \(d\) divides both \(Ef/a\) and \(f/b\). Hence the total number of exceptional characters, including the principal character, is
\[
             \gcd(Ef/a,f/b,p-1)\le f/b.               \tag{9}
\]
For every other character, reduce the two exponents modulo \(d\) to representatives in \(\{0,\ldots,d-1\}\). The resulting monic polynomial is not a \(d\)-th power and has at most \(a+b\) distinct geometric roots. The multiplicative Weil bound therefore gives a complete-sum bound \((a+b-1)\sqrt p\). Restricting to \(D\) changes it by at most two. The relevant estimate counts distinct roots, not the potentially large polynomial degree. This form is stated in [Babai--Gál--Wigderson, Theorem 3.7](https://people.cs.uchicago.edu/~laci/papers/span1.pdf#page=14), citing W. M. Schmidt, *Equations over Finite Fields*, Theorem 2C, p.43.

The exceptional terms contribute at most \((f/b)p/(p-1)\). Since \(p\ge3\) and \(a+b\le2f\), (8) is at most \(4f\sqrt p\). Thus the disjoint-orbit count is uniform in the binary exponent \(E\).

The finite algebra \(A/pA\) has finitely many residue fields, whose degrees sum to at most \(r\). An element is a nonunit exactly when its image is zero in at least one of them. Nilpotents do not change this criterion. Summing (6) and the disjoint-orbit bounds yields
\[
 q_p:=\Pr_{c\in\mathbb F_p}
       [(c+u)^E-(c+v)\text{ is a nonunit in }A/pA]
       \le r\alpha_p+\frac{5r}{\sqrt p}.              \tag{10}
\]
Indeed the same-orbit terms contribute at most \(r\alpha_p+r/p\), while the other fields contribute at most \(4r/\sqrt p\). This proves the local estimate without identifying any residue field algorithmically.

## From singularity density to a scalar factor

First test integer perfect powers. A nontrivial perfect-power representation gives a verified proper divisor immediately. Otherwise a composite \(N\) has at least two distinct prime divisors.

Set
\[
                B=\left\lceil(20rL/\eta)^2\right\rceil.             \tag{11}
\]
Search for prime divisors through \(\min(B,\lfloor\sqrt N\rfloor)\). Bostan--Gaudry--Schost's [Lemma 13, pp.1790--1791](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf#page=14) finds a prime factor at most a cutoff \(b\), or proves that none exists, in
\[
 O\!\left(\mathsf M_{\rm int}(\sqrt b\log N)
       +\log b\,\mathsf M_{\rm int}(\log N)\log\log N\right)       \tag{12}
\]
bit operations. Its ring-invertibility conditions are checked and their failures are handled by factor search. The cutoff in (11) therefore costs the amount allowed in (2). If the search reaches \(\sqrt N\), it finds a factor of this composite input.

Suppose the search has not found a factor. All primes dividing \(N\) then exceed \(B\). A uniform \(c\bmod N\) is uniform modulo every such prime. Applying the union bound, (1), and (10), with \(\omega(N)\le L\), gives
\[
 \eta\le r\sum_{p\mid N}\alpha_p
             +5r\sum_{p\mid N}p^{-1/2},\qquad
             S:=\sum_{p\mid N}\alpha_p\ge\frac{\eta}{2r}.          \tag{13}
\]
There is no need to locate a particular witnessing prime.

For a uniform unit \(x\bmod N\), test \(\gcd(x^M-1,N)\). Also write \(M=2^s m\) with \(m\) odd and test the successive powers
\[
                 \gcd(x^{m2^j}-1,N),\qquad 0\le j\le s.           \tag{14}
\]
One initial binary exponentiation followed by successive squaring acquires the whole list in \(O(\log(E+1))\) modular multiplications and gcds.

The local terminal events \(x^M=1\bmod p\) are independent and have probabilities \(\alpha_p\). Each \(\alpha_p\) is either one or at most one half. If some are one and some are not, the terminal test has a mismatch with probability at least one half. If none is one, the probability of at least one hit is at least \(1-e^{-S}\). The probability of hits at all primes is at most half the probability of at least one hit: choose a prime with maximal hit probability and use another prime, whose probability is at most one half. Thus a terminal mismatch has probability at least \((1-e^{-S})/2\).

If all \(\alpha_p=1\), then \(M\) is a multiple of every \(p-1\). The successive-square test (14) applies. For each odd prime, after raising to the odd part \(m\), the time when the local power first reaches one has maximum atom at most one half. These times are independent at distinct primes. With probability at least one half two times differ, giving a proper gcd at an intermediate stage. The argument uses only reductions modulo distinct primes. Repeated prime powers can produce an earlier proper gcd and cannot invalidate such a mismatch.

In all cases a unit trial succeeds with probability at least
\[
                 \frac14\min(1,S)\ge\frac{\eta}{8r}.               \tag{15}
\]
To avoid any assumption about generating units, draw a uniform raw residue and compute its gcd with \(N\) first. A proper gcd finishes the task; a unit proceeds to (14); only the zero residue has gcd \(N\). If the conditional unit-trial success probability is \(\theta\), the raw trial succeeds with probability at least \((1-1/N)\theta\). Thus \(O(r/\eta)\) fresh trials suffice in expectation. All returned factors are verified by division. This proves (2).

## The actual AKS power test

Take the explicit algebra
\[
 A=(\mathbb Z/N\mathbb Z)[X]/(X^r-1),\qquad
 E=N,\quad u=X,\quad v=X^N.                            \tag{16}
\]
Then the tested element is exactly
\[
               (X+c)^N-X^N-c.                        \tag{17}
\]
These are the polynomial defects used in [Agrawal--Kayal--Saxena, Step 5 of the algorithm](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n2-p12.pdf#page=4). Binary powering acquires (17) in polynomial work in numerical \(r\) and \(\log N\), and the multiplication determinant is also available in polynomial work in these quantities.

The theorem applies if the norm of (17) is nonunit for at least an \(\eta\) fraction of **all scalar shifts modulo \(N\)**. It then gives a factor using the scalar exponent \(N-1\). It covers whole-modulus norm gcds as well as immediately separating ones. A high probability that the entire defect is zero is an even stronger sufficient premise.

AKS itself does not establish this premise. Its primality theorem guarantees a failed polynomial identity on an appropriate short list when the input is composite. A nonzero defect may be a unit in the algebra; failure of the identity does not imply singularity. A short fixed list of shifts is also a different distribution from the full uniform scalar law in (1). For example, modulo \((X^2-1,35)\), the defect at \(c=1\) is \(8(1+X)\). Its individual nonzero coefficients are units, though its multiplication map is singular. Coefficient gcds, polynomial equality and the norm test are distinct operations, each with its own coverage question.

The argument places no étaleness condition on (16). It therefore remains valid if the cyclic polynomial has repeated factors locally. For monic \(H\), the older cyclic-thickening identity \(\det(m_G\mid R[X]/H^k)=\det(m_G\mid R[X]/H)^k\) follows from the filtration by powers of \(H\): its \(k\) successive quotients are all \(R[X]/H\), with the same induced multiplication map, so a compatible basis makes the matrix block triangular. This identity was recorded in *The first transition and a precise AKS thickening test* (Round 48, Section 5). It is a special case of the same principle that nonunit detection depends on residue fields.

## Scope and robustness

If an auxiliary procedure reports singularity with probability at least \(\eta\), but its false-positive probability is at most \(\varepsilon\), replace the premise by \(\eta-\varepsilon>0\). A shift distribution of density at most \(K\) relative to uniform gives a uniform-density guarantee \(\eta/K\). Total-variation error at most \(\varepsilon\) gives \(\eta-\varepsilon\). These are debits to actual event mass, not permissions to identify an approximate scalar with a nonunit.

A fixed exponent may be discovered using earlier data, but it must be fixed before the fresh uniform shifts to which (1) is applied. Allowing a different exponent or different elements for each shift is outside this theorem. The hypothesis \(E\ge2\) cannot be dropped: \(E=1,u=v\) makes every defect zero while its scalar exponent is zero.

The theorem supplies one proper factor under its density premise. Complete factorization requires renewed premises on the remaining composite factors, or another independently proved coverage theorem. In particular it does not furnish an all-input \(L_N[1/4,O(1)]\) algorithm. It shows that a proposed frequent-success finite-algebra source of the stated form already guarantees enough ordinary scalar exponent structure; paying to construct the algebraic event is unnecessary once that guarantee has been proved.
