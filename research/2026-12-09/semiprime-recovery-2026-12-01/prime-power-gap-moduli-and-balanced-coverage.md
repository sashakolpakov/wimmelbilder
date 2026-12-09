# Factoring a counted family with prime powers dividing the factor gap

For distinct odd primes \(p<q\), the classical Fermat variables \(x=(p+q)/2,\ y=(q-p)/2\) satisfy \(x^2-y^2=N=pq\). If a known modulus \(W\) divides \(q-p\), this gives a congruence for \(x\) at roughly twice the bit length of \(W\). The procedure below tries a public list of moduli and checks each candidate by an integer square test. On \(X\le p<q\le2X\) it finds
\[
       \gg \frac{X^{3/2}Y}{(\log X)^2\log Y}
\]
distinct inputs even with \(q-p>X/(\log X)^2\), where \(Y=\exp(\Theta((\log X)^{1/4}(\log\log X)^{3/4}))\) is specified below. All attempts together take \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) bit operations. This counts the reach of a restricted Fermat search.

## A schedule determined by the input

Put \(n=\lceil\log_2(24N)\rceil,\ d=\lceil\log_2(n+2)\rceil,\ m=\lceil(nd^3)^{1/4}\rceil\), and \(Y_N=2^m\). Sieve the odd primes \(\ell\le Y_N\). Return a proper factor if \(\ell\mid N\). For each remaining prime try
\[
       W=2^k\ell^j,\qquad 0\le k\le n,\quad 1\le j\le n,\qquad
       N^{1/4}/3\le W\le3N^{1/4}.
\]
The inequalities can be tested by integer fourth powers. Let \(W'=W/\gcd(2,W)\). For integer \(y\), \(W\mid2y\) is equivalent to \(W'\mid y\). On a factor pair the consequent restriction is exact:
\[
           W\mid(q-p)\quad\Longleftrightarrow\quad
           x^2\equiv N\pmod{(W')^2}.
\]
Equivalently one can use the even trace \(T=2x\) and \(T^2\equiv4N\bmod W^2\). Existence of a modular square root alone does not assert the gap condition for the true factors.

For each square root modulo \((W')^2\), test every lift \(x\) in \([\sqrt N,2\sqrt N]\) by exact integer arithmetic. If \(x^2-N=y^2\), check \(1<x-y<N\) and return the divisor \(x-y\). All balanced pairs above have their Fermat \(x\) in the interval. Conversely a verified divisor on the stated semiprimes corresponds to their unique nontrivial positive factor pair and requires \(W\mid q-p\).

There are at most eight square-root classes for each \(W'\). At the odd prime one can compute roots modulo \(\ell\) by a finite-field square-root algorithm or simply by trying all residues; every unit root lifts uniquely through the powers of \(\ell\). At the power of two, retain the roots at the preceding exponent and test their two lifts. An odd unit has at most four roots at each exponent, since for two odd roots \(a,b\) one of \(a-b,a+b\) has 2-adic valuation one and their product is divisible by the modulus. Exponents at most two can be checked directly. Combine the local classes by CRT, omitting the dyadic component if \(W'\) is odd. The lower bound on \(W\) gives \((W')^2\ge\sqrt N/36\), so there are at most 37 interval lifts per class. Sieve, brute base roots, lifting, all \(j,k\) and verification cost \(Y_N^2\operatorname{poly}(n)\) bits of work or less. On exhaustion the schedule reports no factor.

## How many inputs the schedule finds

For the counting argument only, put \(n_0=\lceil\log_2(24X^2)\rceil,\ d_0=\lceil\log_2(n_0+2)\rceil\), and \(Y=2^{\lceil(n_0d_0^3)^{1/4}\rceil-1}\). Thus \(2Y\le Y_N\) for every input in the dyadic family. For each prime \(\ell\in(Y,2Y]\), choose \(j\) largest with \(U_\ell=\ell^j\le\sqrt X\), and choose \(k\) least with \(W_\ell=2^k U_\ell\ge\sqrt X\). For sufficiently large \(X\), \(j\ge1\), both indices are at most \(n\), and
\[
     U_\ell>\sqrt X/(2Y),\qquad
     \sqrt X\le W_\ell<2\sqrt X.
\]
Since \(X^2\le N\le4X^2\), this \(W_\ell\) belongs to the schedule for every such \(N\). There are \(\gg Y/\log Y\) choices of \(\ell\) by the ordinary prime number theorem.

Fix one \(W_\ell\) and distribute the \(J\asymp X/\log X\) primes in \([X,2X]\) among its invertible residue classes. They are all units since \(2Y<X\). If their class counts are \(J_a\), Cauchy–Schwarz gives
\[
   \#\{p<q:p\equiv q\bmod W_\ell\}
     =\tfrac12\bigl(\textstyle\sum_a J_a^2-J\bigr)
     \ge \tfrac12\bigl(J^2/\varphi(W_\ell)-J\bigr)
     \gg X^{3/2}/(\log X)^2 .
\]
Among these, each \(p\) has at most \(1+X/(W_\ell(\log X)^2)\) partners within distance \(X/(\log X)^2\). Removing all such pairs costs \(O(X^{3/2}/(\log X)^3)\), uniformly in \(\ell\). This argument uses no prime-distribution estimate in a growing modulus. On the retained pairs a consecutive Fermat scan from \(\lceil\sqrt N\rceil\) takes \(\gg X/(\log X)^4\) increments, because \(x-\sqrt N=(q-p)^2/(4(x+\sqrt N))\).

Each positive gap \(q-p\le X\) is divisible by at most two selected \(W_\ell\)'s. Three distinct odd cores \(U_\ell\) are pairwise coprime and have product greater than \(X^{3/2}/(2Y)^3>X\) for large \(X\). Summing the lower bound over \(\ell\) and dividing by two proves the claimed coverage. Distinct ordered prime pairs with \(p<q\) give distinct inputs.

For scope, on this dyadic family the entire tested catalogue has \(X^{o(1)}\) moduli. For any one of them \(W\ge\sqrt X/3\), and each \(p\) has at most \(1+X/W=O(\sqrt X)\) partners in its residue class. The preliminary small-prime tests are empty for large \(X\). Thus this schedule finds at most \(X^{3/2+o(1)}\) balanced inputs. Its covered fraction is \(X^{-1/2+o(1)}\); the all-input quarter-exponent goal remains open. [Related real-height coverage count](thin-height-counts-on-scaled-conics.md)
