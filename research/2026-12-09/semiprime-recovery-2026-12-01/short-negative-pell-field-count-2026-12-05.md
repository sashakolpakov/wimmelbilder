# Distinct fields with short norm-minus-one units in an interval

Fix \(0<\alpha<1/4\) and \(5/6+2\alpha/3<\gamma\le1\). Suppose \(X^\gamma\le H\le X\), put \(U=\lfloor X^\alpha\rfloor\), and let \(W=\sqrt{X+H}-\sqrt X\). Count positive fundamental discriminants \(D\in(X,X+H]\) whose positive fundamental unit has norm \(-1\) and is of the form \((t+b\sqrt D)/2\), with \(t,b>0\) integral and \(b\le U\). The count is
\[
  \left(\frac54\,\alpha S_0\kappa+o_{\alpha,\gamma}(1)\right)W\log X,
\tag{1}
\]
where \(S_0,\kappa>0\) are given below. The asymptotic is uniform in the stated range of \(H\). In particular these are distinct maximal-order real quadratic fields with regulator at most \((1/2+\alpha)\log X+O(1)\). No squarefreeness restriction on the unit coefficient is imposed.

## Three parity cases

A positive integral unit of norm \(-1\) satisfies \(t^2-Db^2=-4\). If \(D\) is odd, then \(D\equiv1\bmod4\) and \(t,b\) have the same parity. When both are odd, use \(x=t,v=b\), so \(x^2+4=Dv^2\). When both are even, put \(t=2x,b=2v\), giving \(x^2+1=Dv^2\). In the second case \(v\) is odd and \(x\) even by the equation modulo four.

If \(D=4d\) with \(d\) squarefree and \(d\equiv2,3\bmod4\), use \(t=2x,v=b\). The equation \(x^2-dv^2=-1\) is impossible for \(d\equiv3\bmod4\). For \(d\equiv2\bmod4\), both \(x\) and \(v\) are odd. Conversely each of these three equations in the stated parity yields the corresponding integral norm-minus-one unit when the quotient is squarefree.

The three counts therefore use the common model \(Q=(x^2+c)/v^2\) squarefree, with \(v\) positive odd, \(Q\in(Y,Y+J]\), and the following parameters.

| Case | \(c\) | Parity of \(x\) | \(Y,J\) | Upper bound \(V_0\) on \(v\) |
| --- | ---: | --- | --- | ---: |
| Odd \(D\), odd \(b\) | \(4\) | odd | \(X,H\) | \(U\) |
| Odd \(D\), even \(b\) | \(1\) | even | \(X,H\) | \(\lfloor U/2\rfloor\) |
| \(D=4d\), \(d\equiv2\bmod4\) | \(1\) | odd | \(X/4,H/4\) | \(U\) |

The quotient automatically has the required residue at two. In the first row it is \(5\bmod8\), in the second it is \(1\bmod4\), and in the third it is \(2\bmod8\). No quotient in the table has a square divisor at two.

## Squarefree sieve with all denominator powers

Every odd prime divisor of \(v\) must be \(1\bmod4\). Conversely for each such \(v\), the equation \(x^2\equiv -c\bmod v^2\) has \(2^{\omega(v)}\) roots for either \(c\). The roots are simple at the primes of \(v\), so the number is unchanged when a prime exponent in \(v\) increases. Each root has one lift of the required parity modulo \(2v^2\). With that representative \(x_0\), put \(x=x_0+2v^2 n\). The quotient is the integral quadratic
\[
               4v^2n^2+4x_0 n+(x_0^2+c)/v^2.
\tag{2}
\]
Its discriminant is \(-16c\). The real interval in \(n\) has length
\[
  \frac{\sqrt{(Y+J)v^2-c}-\sqrt{Yv^2-c}}{2v^2}
  =\frac{\sqrt{Y+J}-\sqrt Y}{2v}+O(1/(v^3\sqrt X)).
\tag{3}
\]

Let \(\chi_4\) denote the nonprincipal character modulo four. At an odd prime \(q\nmid v\), the root count \(\rho_v(q^2)\) for (2) is \(1+\chi_4(q)\), by the invertible substitution for \(x\) and the simple roots of \(x^2+c\). At \(q\mid v\), the quotient polynomial is linear modulo \(q\), with coefficient \(4x_0\ne0\). Its one root lifts uniquely modulo \(q^2\). At two the root count modulo four is zero. For squarefree \(d\), this gives \(\rho_v(d^2)\le 2^{\omega(d)}\le\tau(d)\). The local product for the squarefree quotient is
\[
 S_v=S_0\prod_{q\mid v}\frac{1-q^{-2}}{1-2q^{-2}},
 \qquad
 S_0=\prod_{q\equiv1\ (4)}(1-2q^{-2})>0.
\tag{4}
\]
These counts are independent of the progression representative and hold for every exponent of each prime in \(v\).

Choose \(0<\beta<1/2\) such that
\[
              \alpha+\beta<\gamma-1/2,\qquad 1-2\beta<\gamma-1/2 .
\tag{5}
\]
The interval for \(\beta\) is nonempty by the condition on \(\gamma\). Truncate squarefree Möbius inversion at \(d\le Z=\lfloor X^\beta\rfloor\). Each root class of (2) contributes the interval length in (3) divided by \(d^2\), with \(O(1)\) counting error. Summing over \(d\), denominators, and their original root classes costs \(O(UZ\log(2U)\log(2Z))\), using \(\sum_{n\le B}\tau(n)\ll B\log(2B)\). Replacing the truncated local series by \(S_v\) costs \(O(W\log^2(2U)\log(2Z)/Z)\), since \(\sum_{d>Z}\tau(d)/d^2\ll\log(2Z)/Z\). The radical correction in (3) contributes \(O(X^{-1/2})\), since \(\sum_v\tau(v)/v^3\) converges. Up to these errors the main term in each row is
\[
     \frac{\sqrt{Y+J}-\sqrt Y}{2}
            \sum_{\substack{v\le V_0\\q\mid v\Rightarrow q\equiv1\ (4)}}
                  \frac{2^{\omega(v)}S_v}{v}.
\tag{6}
\]

For the omitted terms \(d>Z\) with \(d^2\mid Q\), put \(k=Q/d^2\) and \(w=vd\), so \(x^2-kw^2=-c\). There are \(O(X/Z^2)\) possible \(k\), all nonsquare since neither \(x^2+1\) nor \(x^2+4\) can be square for the large \(x\) in the intervals. When \(c=1\), the elements \(x+w\sqrt k\) are positive units of norm \(-1\) in \(\mathbb Z[\sqrt k]\). Any ratio of two increasing such units is a norm-one unit greater than one in the same order. Its coefficients in \(1,\sqrt k\) are positive integers, so the ratio exceeds two. When \(c=4\), the parity gives \(k\equiv1\bmod4\) and \(w,x\) odd. The elements \((x+w\sqrt k)/2\) are positive norm-minus-one units in \(\mathbb Z[(1+\sqrt k)/2]\). For a ratio \(r>1\) of two such units, \(r-r^{-1}\) is a positive integer multiple of \(\sqrt k\). Since nonsquare \(k\equiv1\bmod4\) is at least five, this ratio also exceeds two. Thus for each \(k\) there are \(O(\log X)\) possible elements, since all are \(O(U\sqrt X)\). No maximal-order requirement is used for these auxiliary orders.

Each such element determines \(x,w\) and has at most \(\tau(w)\ll_\epsilon X^\epsilon\) factorizations with the required denominator \(v\). Consequently the omitted absolute incidence count is \(O_\epsilon(XZ^{-2}X^\epsilon\log X)\). For sufficiently small fixed \(\epsilon>0\), (5) makes both this error and the small-root error \(o(W)\) uniformly, since \(W\asymp H/\sqrt X\). This completes the sieve for all three rows.

## Evaluation and distinctness

Write \(2^{\omega(v)}S_v=S_0 g(v)\) for the split-prime denominators and extend \(g\) multiplicatively by zero off them. At a split prime \(q\), \(g(q^a)=g(q)=2(1-q^{-2})/(1-2q^{-2})=2+O(q^{-2})\) for every \(a\ge1\). For \(\Re s>1\),
\[
                    \sum_{v\ge1}g(v)v^{-s}=\zeta(s)L(s,\chi_4)E(s).
\]
With \(z=q^{-s}\), the local factor of \(E\) is \((1+(g(q)-1)z)(1-z)\) at \(q\equiv1\bmod4\), is \(1-z^2\) at \(q\equiv3\bmod4\), and is \(1-2^{-s}\) at two. Its coefficient series \(E(s)=\sum_{n\ge1}e(n)n^{-s}\) converges absolutely for \(\Re s>1/2\), since the linear coefficient at split primes is \(g(q)-2=O(q^{-2})\). Put \(\kappa=L(1,\chi_4)E(1)>0\).

The hyperbola split at \(\sqrt B\) and bounded partial sums of \(\chi_4\) give
\[
                  \sum_{n\le B}(1*\chi_4)(n)=L(1,\chi_4)B+O(\sqrt B).
\]
Convolving with \(e\) gives \(\sum_{v\le B}g(v)=\kappa B+O_\sigma(B^\sigma)\) for any fixed \(1/2<\sigma<1\). The square-root error is bounded by \(\sqrt B\sum_{n\le B}|e(n)|/\sqrt n\), and the omitted main-term tail by \(B\sum_{n>B}|e(n)|/n\); both are \(O_\sigma(B^\sigma)\). Partial summation yields \(\sum_{v\le U}g(v)/v=\kappa\log U+O(1)\), also with \(U\) replaced by \(\lfloor U/2\rfloor\). In (6) the three factors before the reciprocal sums are \(W/2,W/2,W/4\). Together they give (1) for the total number of units in the table.

Every counted unit is fundamental for large \(X\). If \(\lambda>1\) generates the maximal-order unit group modulo sign, a counted norm-minus-one unit is \(\lambda^j\) for positive odd \(j\), with \(N(\lambda)=-1\). Writing \(\lambda\) in the maximal-order trace coordinates gives \(\lambda+\lambda^{-1}=b_0\sqrt D\) with integral \(b_0\ge1\), hence \(\lambda>\sqrt D/2\). If \(j\ge3\), the unit exceeds \(D^{3/2}/8\), while the counted unit is less than \(U\sqrt D\). This is impossible for the stated \(\alpha\) and large \(X\). Thus \(j=1\), and uniqueness of the unit and its trace coordinates makes the three-row count a count of distinct discriminants.

## Scope

At dyadic width the theorem gives \(\asymp_\alpha\sqrt X\log X\) distinct fields with this norm and coefficient condition. Fouvry and Klüners use a squarefree sieve for short units of both signs, while Koymans and Pagano count negative Pell solvability without a height restriction. The proof above keeps the sign, all discriminant parity cases, the coefficient cap, and the short interval explicit. [Fouvry–Klüners, Proposition 6](https://math.uni-paderborn.de/fileadmin-eim/mathematik/AG-Computeralgebra/Publications-klueners/pell6.pdf#page=24) · [Koymans–Pagano, Theorem 1.1](https://archive.mpim-bonn.mpg.de/id/eprint/4777/1/mpim-preprint_2022-54.pdf)

The resulting ambient interval density is of order \(X^{-1/2}\log X\). This is a theorem about field counts and exact short units. A distributional transfer to the factoring source, and the probability of its joint matching and saved-root event, remain open.
