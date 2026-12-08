# Holonomic unit counts and modular window isolation

Date: 2026-12-07. This note concerns exact ordinary coefficient sequences as the modulus varies. It gives no running-time lower bound for evaluating a count at one supplied input.

## 1. Counts at every positive modulus

Fix an integer \(a\ne0\), and define
\[
K_a(1)=1,\qquad K_a(n)=\#\{0\le x<n:\gcd(x^2-a,n)=1\}\quad(n\ge2).
\]
These definitions include even moduli and primes dividing \(a\). CRT makes \(K_a\) multiplicative. For \(e\ge1\),
\[
K_a(2^e)=2^{e-1},\qquad
K_a(p^e)=
\begin{cases}
p^{e-1}(p-1),&p\mid a,\\
p^{e-1}(p-1-(a/p)),&p\nmid a,
\end{cases}
\]
where \(p\) is odd and \((a/p)\) is the Legendre symbol. Indeed the unit condition depends only on reduction modulo \(p\), each allowed residue has \(p^{e-1}\) lifts, and \(x^2=a\) has respectively one or \(1+(a/p)\) roots modulo an odd prime. Modulo two it always has exactly one root. In particular \(1\le K_a(n)\le n\) for every positive \(n\).

## 2. No fixed characteristic-zero holonomic ordinary series

Bell--Bruin--Coons, Theorem 1.6, classifies multiplicative complex sequences with D-finite ordinary generating series: apart from eventually zero sequences, they have the form \(f(n)=n^k\chi(n)\), for an integer \(k\) and a periodic multiplicative function \(\chi\), at every positive integer \(n\). Here D-finite means satisfying a nonzero homogeneous linear differential equation with polynomial coefficients. [Primary source, PDF p.2](https://arxiv.org/pdf/1003.2221)

Suppose \(F_a(z)=\sum_{n\ge1}K_a(n)z^n\) were D-finite over \(\mathbb C(z)\). Positivity rules out eventual zero. Let \(T\) be a positive period of the classified function \(\chi\). Since \(K_a(1)=1\), we have \(\chi(1)=1\). Choose a prime \(p\ge5\) with
\[
p\equiv1\pmod{4|a|T}.
\]
Such primes exist arbitrarily far out by Dirichlet's theorem. Quadratic reciprocity gives \((a/p)=1\): every odd prime factor of \(|a|\) is a residue at \(p\), the negative sign is harmless because \(p=1\bmod4\), and if \(a\) is even the chosen modulus forces \(p=1\bmod8\). Periodicity gives \(\chi(p)=1\). Consequently
\[
p-2=K_a(p)=p^k.
\]
For \(k\le0\) the right side is at most one; for \(k\ge1\) it is at least \(p\). Both alternatives are impossible. Thus \(F_a\) is not D-finite.

Equivalently, there is no nontrivial fixed-order polynomial-coefficient recurrence for \(K_a(n)\) valid for all sufficiently large \(n\). The D-finite/P-recursive correspondence is also recalled in the primary paper on PDF p.3. Finite changes of coefficients cannot repair the obstruction, since their ordinary series differ by a polynomial. The conclusion extends to any characteristic-zero coefficient field: a proposed differential equation uses only finitely many constants, and their finitely generated field over \(\mathbb Q\) embeds into \(\mathbb C\), preserving the equation for these integer coefficients.

The only prime-existence input here and below is existence in a reduced arithmetic progression. [Dirichlet's theorem, Theorem 18.1](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf)

## 3. An elementary modular isolation theorem for \(K_1\)

Write \(K=K_1\). Fix an odd prime \(\ell\), an integer \(d\ge0\), a target offset \(j\in\{0,\ldots,d\}\), and \(\beta\in\mathbb F_\ell\). There are arbitrarily large positive integers \(n\equiv\beta\pmod\ell\) such that
\[
K(n+j)\ne0\pmod\ell,\qquad K(n+i)=0\pmod\ell\quad(0\le i\le d,\ i\ne j).
\]

First, every \(r\in\mathbb F_\ell\) has a positive representative \(W\equiv r\pmod\ell\) with \(K(W)\ne0\pmod\ell\). For \(r=0\), use \(W=\ell\), giving \(K(W)=\ell-2\). If \(\ell=3\), use \(W=1,2\) for the two nonzero residues, with \(K(1)=K(2)=1\). For \(\ell\ge5\), let \(H=\mathbb F_\ell^\times\setminus\{2\}\). Its size exceeds half the size of the multiplicative group, so \(H\cap rH^{-1}\ne\varnothing\) for every nonzero \(r\). Hence \(r=uv\) with \(u,v\in H\). Choose distinct odd primes \(s\equiv u\) and \(t\equiv v\pmod\ell\), and set \(W=st\). Then
\[
K(W)=(s-2)(t-2)\ne0\pmod\ell.
\]
The primes can be distinct even when \(u=v\), since each reduced progression contains infinitely many primes.

Choose such a \(W\) for \(r=\beta+j\). For every \(i\ne j\), choose distinct odd primes
\[
q_i\equiv2\pmod\ell,\qquad q_i>d,\qquad q_i\nmid W.
\]
These choices are possible by Dirichlet's theorem after excluding finitely many primes. CRT prescribes a prime \(p\) by
\[
p\equiv1\pmod\ell,\qquad
p\equiv W^{-1}(j-i)\pmod{q_i}\quad(i\ne j).
\]
This is a reduced residue class modulo \(\ell\prod_{i\ne j}q_i\): the \(q_i\) are distinct from \(\ell\), \(W\) is invertible modulo each, and \(0<|j-i|\le d<q_i\). Dirichlet therefore supplies arbitrarily large such primes \(p\), which we take odd and not dividing \(W\). Put \(n=Wp-j\), taking \(p\) large enough that every \(n+i\) is positive.

Then \(n\equiv\beta\pmod\ell\), and multiplicativity yields
\[
K(n+j)=K(W)K(p)=K(W)(p-2)\equiv-K(W)\ne0\pmod\ell.
\]
For \(i\ne j\), the prime \(q_i\) divides \(n+i\). If its exact exponent there is \(e_i\ge1\), its local count factor is
\[
K(q_i^{e_i})=q_i^{e_i-1}(q_i-2)\equiv0\pmod\ell.
\]
Multiplicativity therefore gives \(K(n+i)=0\pmod\ell\), even if that entry has repeated prime factors. This proves the isolation theorem.

## 4. Recurrence consequences and limits

Let \(c_0,\ldots,c_d:\mathbb Z\to\mathbb F_\ell\) be \(\ell\)-periodic functions. If
\[
\sum_{i=0}^d c_i(n)K(n+i)=0\pmod\ell
\]
for all sufficiently large \(n\), isolate offset \(j\) at residue \(\beta\). The only surviving term forces \(c_j(\beta)=0\). Since \(j,\beta\) were arbitrary, every coefficient function is zero.

For polynomial coefficients \(P_i\in\mathbb F_\ell[X]\), the precise conclusion is that each \(P_i\) vanishes as a function on \(\mathbb F_\ell\), equivalently \(X^\ell-X\) divides \(P_i\). In particular coefficients of degree less than \(\ell\) must be zero polynomials. Without that degree restriction there are universal vacuous recurrences, such as \((n^\ell-n)K(n)=0\pmod\ell\); these are not excluded.

This also gives a proof for \(K_1\) in characteristic zero independent of the multiplicative D-finite classification. Clear denominators in a proposed nonzero rational polynomial recurrence to obtain integer coefficient polynomials of maximum degree \(D\). Choose an odd prime \(\ell>D\) that does not divide all their integer coefficients. Reduction modulo \(\ell\) gives the forbidden recurrence with a nonzero coefficient polynomial of degree less than \(\ell\).

Allowing arbitrary characteristic-zero constants does not evade this rational argument. At fixed order, degree and starting index, the recurrence conditions form a homogeneous linear system with rational entries in finitely many unknown coefficients. Its row space has a finite rational basis. Rank is unchanged by extending the coefficient field, so a nonzero solution over an extension field implies a nonzero rational solution.

These are exact statements about a single sequence on all sufficiently large positive integers. The modular theorem is specific to \(K_1\) and odd output primes. It uses both even and odd input integers and does not give the same conclusion on a restricted promise domain. No quantitative bound on the first isolating window is asserted. No result here bounds the work of arbitrary direct count algorithms, input-dependent differential systems, or growing finite-prefix representations. In particular this does not establish or exclude an all-input classical expected \(L_N[1/4,O(1)]\) evaluator.

Verification: symbolic proof review only; no numerical fixture was run.
