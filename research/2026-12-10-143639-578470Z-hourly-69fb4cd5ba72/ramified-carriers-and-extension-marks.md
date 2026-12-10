# Ramified carriers and their extension marks

The carrier below is genuinely allowed to meet the marking modulus. Its transported norm-one quotient can then have a nontrivial scalar sign pattern. The exact cancellation identifies which pattern, and distinguishes a written partial carrier from the publicly constructible full-modulus carrier. No prime supplier, maximal-order oracle, or factorization of the input is assumed.

## 1. A unitary divisor gives an explicit sign

Let \(N>1\) be odd, \(c\ge1\), \(\gcd(c,N)=1\), \(D=cN\), and
\[
       K=\mathbb Q(\theta),\qquad \theta^2=-D,
       \qquad O=\mathbb Z[\theta].
\]
Let \(g\mid N\) be a positive **unitary** divisor, so \(\gcd(g,N/g)=1\), and define
\[
                             J_g=(g,\theta).
\]
Then
\[
 J_g^2=g(g,\theta,-D/g)=gO,
       \qquad [O:J_g]=g.                                    \tag{1}
\]
The Bezout identity between \(g\) and \(D/g\) proves this directly; thus \(J_g\) is invertible even when \(N\) has repeated prime factors. Its basis and index are explicit. The index of a supplied HNF basis already reveals \(g\), so a proper \(J_g\) is not a factor-free encoding of this partial divisor.

Take a written
\[
  \alpha=gx+y\theta\in J_g,
  \qquad P=\frac{N_{K/\mathbb Q}(\alpha)}g
                =gx^2+(D/g)y^2.                             \tag{2}
\]
Assume \(P\) is a good rational prime, in particular \(P\nmid2D N\). More generally the cancellation below requires only \(\gcd(P,N)=1\). In the prime case \(\mathfrak p=(\alpha)J_g^{-1}\) is an integral invertible prime ideal of norm \(P\), and \(\mathfrak p\ne\bar{\mathfrak p}\). The supplied principal power is exactly (1).

Although \(\alpha\) has nonunit mark when \(g>1\), its norm-one quotient has the following expression with a permitted denominator:
\[
 \gamma=\frac{\alpha}{\bar\alpha}
   =\frac{gx^2-(D/g)y^2+2xy\theta}{P}\in O[1/P],
 \qquad (\gamma)=\mathfrak p/\bar{\mathfrak p}.              \tag{3}
\]
Thus no overorder is required to evaluate it. Extend the original map \(\theta\mapsto0\pmod N\) to \(O[1/P]\). Its value is
\[
          e_g=\frac{gx^2-(D/g)y^2}{P}\pmod N,
       \qquad e_g\equiv-1\pmod g,
       \qquad e_g\equiv 1\pmod{N/g}.                       \tag{4}
\]
For the first congruence, \(D/g\) is a unit modulo \(g\), and (2) makes \(y\) a unit there. The second follows in the same way using \(x\) modulo \(N/g\). These are full prime-power congruences, not just congruences modulo the radical. In particular \(e_g^2=1\pmod N\) and
\[
                   \gcd(e_g+1,N)=g.                         \tag{5}
\]
When \(1<g<N\), (4) is a useful mixed sign, but its divisor was already present in the written carrier. For \(g=N\) the sign is always \(-1\); for \(g=1\) it is always \(+1\). Changing the ray condition on \(x,y\) cannot change these conclusions while \(P\) remains coprime to \(N\).

If a proposed divisor \(g\mid N\) is not unitary, some prime divides both \(g\) and \(D/g\), hence divides every value (2). Such a form cannot return a prime coprime to \(N\). The invertible good-prime transport in this display therefore does not hide a nonunitary split.

## 2. Any supplied integral overorder has a paid factor-or-mark test

Let \(A\supseteq O\) be a supplied integral order in this same quadratic field, represented by a rational basis and integral multiplication table. It is automatically stable under conjugation, since \(\bar a=\operatorname{Tr}(a)-a\) and integral traces are rational integers. Consider
\[
                         B=A/(NA+\theta A).                  \tag{6}
\]
Multiplication by \(\theta\) on the rank-two lattice \(A\) has determinant \(D=cN\). If its Smith invariants are \(d_1,d_2\), then
\[
       |B|=\gcd(d_1,N)\gcd(d_2,N)=N.                       \tag{7}
\]
For each \(p^e\parallel N\), the nonnegative valuations of \(d_1,d_2\) sum to \(e\), because \(p\nmid c\); their truncations at \(e\) have the same sum. This proves (7) without factoring \(N\) algorithmically. Smith normal form computes the quotient in polynomial bit work from the supplied basis.

If this additive quotient is not cyclic, its first nontrivial invariant factor is a proper divisor of \(N\). If it is cyclic, the unital ring \(B\) is canonically \(\mathbb Z/N\mathbb Z\): in a finite cyclic additive ring, the element one generates the additive group. For example, writing \(1=ku\) and \(u^2=au\) for an additive generator \(u\), the identity \(1\cdot u=u\) gives \(ka=1\pmod N\), so \(k\) is a unit. Solving for coordinates of one gives the canonical map in polynomial work.

On the cyclic branch this map extends the original mark, sends \(\theta\) to zero, and is conjugation-invariant. Every element already in \(O[1/P]\) retains its old value. Consequently (3) always has value (4) in every such extension. A supplied overorder may independently expose a factor through its noncyclic quotient; computing that overorder has not been supplied by (6).

## 3. The full-N support has no extra relative marks from roots

Now take the public carrier \(J_N=(N,\theta)\). Suppose any finite list of good transports
\[
             J_N\mathfrak p_i=(\alpha_i),
                 \alpha_i=Nx_i+y_i\theta                    \tag{8}
\]
is supplied, with distinct rational prime norms \(P_i\). Equation (3) gives explicit elements \(\gamma_i\) of norm one, each with ideal \(\mathfrak p_i/\bar{\mathfrak p}_i\) and mark \(-1\). Extending these ideals to the maximal order preserves their primeness and orientation because the primes are good.

For **every** \(z\in K^\times\) with \(z\bar z=1\) and principal fractional ideal supported on those maximal-order prime pairs, the valuations are \((v_i,-v_i)\). Therefore
\[
                        z=\varepsilon\prod_i\gamma_i^{v_i},
                    \qquad \varepsilon\in O_K^\times.       \tag{9}
\]
The anti-profile lattice has an explicit integral basis already; this is stronger than having a finite-index relation matrix. It covers roots of arbitrary products whenever those roots actually lie in \(K\), and any intermediate integral order. Such roots cannot acquire support at a different finite prime, since their powered valuations there are zero.

An imaginary quadratic maximal order has only \(\{1,-1\}\) as units unless the field is \(\mathbb Q(i)\) or \(\mathbb Q(\sqrt{-3})\). This elementary classification follows because an integral unit has absolute value one, hence integer trace in \(\{-2,-1,0,1,2\}\). In the first exceptional field \(cN\) is a rational square. Since \(c,N\) are coprime, \(N\) itself is a square. In the second, \(cN=3s^2\) for an integer \(s\); coprimality implies either that \(N\) is a square or that it is three times a square. The latter case is detected by \(\gcd(3,N)\), with the prime input three handled separately.

After these elementary preexits, (9) has only global-sign marks in every cyclic extension-mark branch from §2. Thus the prime transports (8), arbitrary field roots on their support, and any supplied integral overorder do not enlarge this support's relative marked image beyond \(\{1,-1\}\). This is an exact statement about this full-carrier family, not about arbitrary ramified carriers or arbitrary newly acquired field elements.

The absolute carrier class also has a simple boundary. Since \((J_NO_K)^2=NO_K\), principality \(J_NO_K=(\beta)\) implies \(\beta^2/N\in O_K^\times\). On the nonexceptional branch it gives \(\beta^2=\pm N\). For nonsquare \(N\), the positive sign is impossible in an imaginary quadratic field. The negative sign occurs exactly when \(K=\mathbb Q(\sqrt{-N})\), equivalently \(c\) is a rational square. Conversely, if \(c=a^2\), then \(\theta/a\) is integral with square \(-N\), and \(J_NO_K=(\theta/a)\). This known normalization still gives no mixed relative mark in (9).

## 4. What remains a genuine acquisition problem

The partial carrier \(J_g\) proves that allowing the carrier to meet \(N\) can matter: the mark-one argument for carriers prime to \(N\) would be wrong here. But the family provides no factor-free construction of a proper \(g\), and the public choice \(g=N\) has the exact global-sign limitation above. A prime ideal already in a productive ambiguous class may encode that partial carrier without displaying its ramified representative; acquiring and certifying such a class is a separate task, not supplied by (1) or (2).

Prescribed-class prime transport would positively acquire \(\mathfrak p=(\alpha)J^{-1}\) once \(J\) is written. It preserves the class \(-[J]\); it does not select an unknown productive \(J\). Introducing a new twisting ideal \(Q\) gives \(JQ\mathfrak p=(\alpha)\), with an additional class/profile column. Eliminating that column requires an acquired relation for \(Q\), or an actual closing cycle. Neither cancellation of the displayed norm nor a ray condition alone removes it.

All computations asserted here are polynomial in the written integer and ideal data: Bezout, ideal products/inverses, norm verification, modular inversion, HNF/SNF, and gcd. Prime realization is an explicit conditional input; no numerical interval is enumerated. A maximal order was used only to prove the whole-support statement (9), not as an algorithmic oracle. This record makes no general lower bound and no all-input target-cost factorization claim.
