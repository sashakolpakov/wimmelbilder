# Functional degree of polynomial residue rows

Let \(x=c+az,\ y\equiv P(z)\pmod B\), where \(P\in\mathbb Z[Z]\) has written degree at most \(d\), \(a,B\ge1\), and \(\gcd(aB,N)=1\). The divisor-window algorithm forms \(F=(c+aZ)P-N\) and searches for a true pair \(xy=N\). Its root radius depends on the degrees of the monic congruences derived from \(F\). One can first find the minimum degree representing the **values** of \(P\) on all integers, separately on coprime parts of the unfactored period. The computation is deterministic and polynomial in the numerical degree and the written bit lengths. [Polynomial-row algorithm and mixed root radius](divisor-windows-for-polynomial-residue-rows.md)

## Truncation in the falling-factorial basis

Write \(\Delta P(z)=P(z+1)-P(z)\), \(b_i=\Delta^iP(0)\), and \((Z)_i=Z(Z-1)\cdots(Z-i+1)\), with \((Z)_0=1\). Newton's polynomial identity gives
\[
          P(Z)=\sum_{i=0}^d b_i\binom Zi
              =\sum_{i=0}^d u_i(Z)_i,\qquad u_i=b_i/i!\in\mathbb Z .
\]
Integrality follows, for example, by expanding each ordinary monomial using \(Z(Z)_i=(Z)_{i+1}+i(Z)_i\). Evaluations at \(0,\ldots,d\) and their finite differences give the exact \(b_i\) before division. Their heights are bounded by the coefficient bit length plus \(O((d+1)\log(d+2))\).

For a positive modulus \(D\), let \(s\) be the largest \(i\ge1\) with \(D\nmid b_i\), or zero if every positive-order difference vanishes. Truncate the displayed sum after \(s\), obtaining an ordinary integer polynomial \(P_s\). Since \(\binom zi\) is integral also at negative integers \(z\), \(P_s(z)\equiv P(z)\pmod D\) everywhere. If \(s>0\), any polynomial of smaller degree has zero \(s\)-th difference and cannot give these same values modulo \(D\). For a constant function we use degree bound zero, including the zero function and \(D=1\). This construction keeps the original modulus throughout.

## Minimum degrees on coprime parts of the period

Start at \(n=B\) and visit \(i=d,\ldots,1\). At \(n>1\) put
\[
 g_i=\gcd(n,b_i),\qquad
 D_i=\gcd\!\left(n,(n/g_i)^{\operatorname{bitlen}(n)}\bmod n\right).
\]
Record \(B_i=D_i\) if \(D_i>1\), and continue with \(n/D_i\). Record the final remainder as \(B_0\) if it exceeds one. Each \(D_i\) takes precisely the full prime powers of \(n\) that fail to divide \(b_i\). The recorded \(B_s\) are therefore pairwise coprime, have product \(B\), and group the prime powers by their minimum degree \(s\). The formula uses gcds and repeated squaring alone.

At \(B_s\), use \(F_s=(c+aZ)P_s-N\). Put \(g_s=\gcd(B_s,\text{coefficients of }F_s)\). Evaluating \(a^{s+1}F_s(-c/a)=-Na^{s+1}\) proves \(g_s\mid a^{s+1}\). The monic preparation in the polynomial-row algorithm either detects impossibility or partitions \(B_s/g_s\) into coprime moduli \(M\) with monic constraints of degrees \(1\le j(M)\le s+1\). All these moduli across all \(s\) remain coprime. One mixed lattice tests them together, with scale
\[
             S=a\prod_M M^{1/j(M)}
               \ \ge\ \max\!\left(a,\prod_s B_s^{1/(s+1)}\right).
\]
Indeed \(\prod_s g_s^{1/(s+1)}\le a\), by the valuation bound at each prime and disjointness of their supports. With \(B=1\) all products are empty. The same per-block proof gives a deterministic search in \((1+N^{1/4}/S)\operatorname{poly}(\text{input bits},d)\) bit operations including misses. One may also compute the former scale using the supplied \(P\) and use the better radius. Certified logarithms to constant total additive error suffice to choose within a constant factor, with the rounding cost given in the divisor-window proof. The actual scale also depends on coefficient contents and local monic degrees.

For an example take \(d\ge2,\ B=2^{\lfloor d/2\rfloor},\ a=1,\ c=0\), odd \(N\), and \(P(Z)=Z+(Z)_d\). The written \(ZP-N\) is monic of degree \(d+1\), giving \(S=B^{1/(d+1)}\) in its original preparation. Every \((z)_d\) is a multiple of \(d!\), which is divisible by \(B\). The functional representative \(P_1=Z\) gives \(S=\sqrt B\).

## How much scale can a vacuous congruence report?

Suppose \((c+az)P(z)\equiv N\pmod B\) for **every** integer \(z\). Replacing \(P\) by \(P_s\) preserves its values modulo \(B_s\), coefficient-content division reduces the modulus by the same factor, and the preparation removes only a unit. Every resulting monic \(Q(z)\) therefore vanishes modulo its \(M\) at every integer. If \(j=\deg Q\), its \(j\)-th difference is \(j!\), hence \(M\mid j!\). In particular a dyadic \(B\) gives
\[
                S/a\le 2^{\nu_2(j!)/j}<2
\]
if a monic block survives, and \(S=a\) otherwise. This bounds the scale after changing representatives. Equality with the scale computed from the originally written coefficients is unnecessary.

For general \(B\), each prime appears in at most one final modulus. Since \(\nu_p(j!)<j/(p-1)\), this gives \(S/a\le\prod_{p\le d+1}p^{1/(p-1)}\le4(d+1)^2\). For the last inequality, the primes in \(2^{k-1}<p\le2^k\) divide \(\binom{2^k}{2^{k-1}}\). Their total \(\sum\log p/(p-1)\) is at most \(2\log2\). Sum up to \(\lceil\log_2(d+1)\rceil\). This is a bound on the stated monic radius for an unrestricted congruence on the progression.

## Exact inverse rows at a growing degree

For odd \(N\), let \(B=2^J>N^2\) with the least such \(J\), \(L=\operatorname{bitlen}(N)\), and set \(a=2^{\lceil J/(d+1)\rceil}\). In each odd class \(c\bmod a\) use an integer \(v\equiv c^{-1}\pmod B\) and the polynomial of degree at most \(d\) given by
\[
                  P_c(Z)=Nv\sum_{i=0}^{d}(-av Z)^i\pmod B ,
\]
with ordinary integer coefficient representatives. The geometric-series identity gives \((c+az)P_c(z)\equiv N\pmod B\) for every \(z\), since \(B\mid a^{d+1}\). Thus the sole condition on actual divisor coordinates in a class is \(x\equiv c\bmod a\). On \(2\le x,y<N\) the product congruence forces exact equality, and every proper divisor pair belongs to its designated row family. Constructing the entire list costs \(2^{O(1+L/(d+1))}\operatorname{poly}(d,L)\) bit operations. [Inverse-graph polynomial cover and finite geometric sum](polynomial-covers-of-a-dyadic-inverse-graph.md)

For \(Q=(\log N)^{1/4}(\log\log N)^{3/4}\), already \(d=\lceil L/Q\rceil\) puts this catalog within \(\exp(O(Q))\) work. On an odd nonsquare composite the ordered proper cap has a factor pair in at least one class. Every positive profile on a nonempty class has true mass fraction one. A witness algorithm at the quarter budget under that visibility condition, with the cost of unsuccessful class tests charged, would therefore recover a verified divisor on every such input. Squares and even composites are handled directly, and primality testing and recursion give complete factoring with polynomial overhead. This implication identifies the acquisition problem that remains even when the written degree and the number of inverse pieces are both affordable.
