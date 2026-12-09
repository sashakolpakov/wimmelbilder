# Translating a cubic preserves a local zero and rescues the other prime

Let \(N=pq\) be a product of distinct odd primes, with both prime ratios less than two. Take a monic integral cubic \(f\) with good reduction (three distinct geometric roots) at both primes. For any odd integer \(r\ge3\) define
\[
 A_r(t)=[X^{r-1}]f(X+t)^{(r-1)/2}.
\]
There is a constant-success factor test when precisely one prime has \(A_\ell(0)=0\bmod\ell\). It uses the single public integer polynomial coefficient \(A_N(t)\) at a uniform \(t\bmod N\). The usual Hasse-invariant criterion identifies the zero condition with supersingularity of \(y^2=f(x)\) at a good odd prime. The proof below needs only coefficient identities. [Silverman, Chapter V, Theorem 4.1](https://www.math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=165)

## Two local factors

Write \(a=(p-1)/2,\ b=(q-1)/2\). Since \((N-1)/2=a+pb\), the power over \(\mathbb F_p[t]\) factors as \(f(X+t)^a(f(X+t)^b)^p\). The only exponent in \([0,3a]\) congruent to \(N-1=-1\bmod p\) is \(p-1\). Hence
\[
                   A_N(t)=A_p(0) A_q(t)^p \quad\text{in }\mathbb F_p[t].
\]
In obtaining this identity one uses \(A_p(t)=A_p(0)\). Indeed \(\binom{i}{p-1}=0\bmod p\) for \(p\le i\le3a<2p-1\), so translation of the low factor cannot change its coefficient at \(p-1\). Interchange \(p,q\) for the other identity. At an actual residue \(t\bmod p\) the \(p\)th power can be omitted.

## Nonvanishing of the other factor under translation

Let \(\ell,r\) be distinct odd primes, \(r<2\ell\), and \(m=(r-1)/2<\ell\). If \(f\) is good at \(\ell\), then \(A_r(t)\) is a nonzero polynomial modulo \(\ell\) of degree at most \(m\). To see this, write \(f^m=\sum_i c_iX^i\). The coefficient at \(t^{i-2m}\) in \(A_r(t)\) is \(c_i\binom{i}{2m}\) for \(i\ge2m\). Let \(L\) be the first multiple of \(\ell\) greater than \(2m=r-1\). It exceeds \(r\), since \(r\ne\ell\) and \(r<2\ell\). For \(2m\le i<L\), the higher base-\(\ell\) digits of \(i\) and \(2m\) agree and the units digit of \(i\) is at least that of \(2m\). Lucas's coefficient identity makes \(\binom{i}{2m}\) nonzero in this interval.

If \(A_r\) vanished identically we would have \(f^m=A+X^L B\) with \(\deg A<2m\). The differential operator \(D(P)=fP'-mf'P\) kills \(f^m\). It commutes with multiplication by \(X^L\), and \(\deg D(A)\le 2m+1<L\). Thus \(D(A)=D(B)=0\). Any nonzero solution \(P\) has order at every simple root of \(f\) congruent to \(m\bmod\ell\), by comparing the leading local coefficients. Each order is at least \(m\), hence \(\deg P\ge3m\). Both pieces have smaller degree and cannot both vanish. This proves the claim.

Suppose \(p\) has zero Hasse invariant and \(q\) nonzero. The first identity forces \(p\mid A_N(t)\) for every \(t\), and the nonvanishing lemma gives
\[
       \Pr[\gcd(A_N(t),N)=p]\ \ge\ 1-\frac{p-1}{2q}.
\]
This is a raw probability with no tests of unknown primes. On a balanced dyad of ratio \(\sqrt2\) it is at least \(1-1/\sqrt2\), regardless of which prime has zero Hasse invariant. An explicit public input class is \(N=3\bmod4\) with \(f=X^3-X\): the coefficient at \(\ell-1\) is zero for \(\ell=3\bmod4\) and is a nonzero signed \(\binom{(\ell-1)/2}{(\ell-1)/4}\) for \(\ell=1\bmod4\). Similarly \(f=X^3+1\) applies to \(N=2\bmod3\) with good primes greater than three. Multiple random translations may be sampled independently using only \(N\). The proof prices the success probability; computing the actual scalar is a separate operation.

## How far binary matrix powering goes

Fix a translation over a field \(K\) of characteristic zero or at least five, with a squarefree cubic reduction. For \(j\ge0\) put \(b_j=[X^{2j}]f(X+t)^j\). Reverse the cubic by setting \(g(w)=w^3 f(t+1/w)\). Then \(g(0)=1\), \(d=\deg g\) is two or three, and \(b_j=[w^j]g(w)^j\). In degree two, \(f(t)=0\) and \(f'(t)\ne0\). In degree three, \(f(t)\ne0\).

Let \(w=z g(w)\) denote its unique branch at zero with \(w(0)=0\). Lagrange inversion gives the constant-term generating series
\[
      G(z)=\sum_{j\ge0}b_jz^j=\frac1{1-zg'(w)}
                              =\frac{g(w)}{g(w)-wg'(w)} .
\]
For example in characteristic zero, \(G=z w'/w=1+z(\log g(w))'\), and Lagrange inversion of \(\log g(w)\) gives \([z^j]\log g(w)=[v^j]g(v)^j/j\) for \(j>0\). The resulting equality of series is integral over the universal cubic coefficients, so it also holds after reduction in the indicated characteristics.

Under \(z=w/g(w)\), both \(w=0\) and \(w=\infty\) map to \(z=0\). The displayed \(G\) has finite values \(1\) and \(-1/(d-1)\) at those points. They are distinct, so \(G\notin K(z)\). Elimination of \(w\) from \(zg-w=0\) and \(Y(g-wg')-g=0\) gives a nonzero resultant of degree at most \(d\) in each of \(z,Y\). Its irreducible factor \(\Phi(z,Y)\) for this branch has \(Y\)-degree \(d\): the function field extension \(K(w)/K(z)\) has prime degree \(d\), and \(G\) is outside \(K(z)\).

If a dimension-\(R\) constant matrix produces \(b_j=u^\mathsf T C^jv\) for \(0\le j\le L\), it gives a rational approximant \(P(z)/Q(z)\) of numerator and denominator degrees at most \(R\), with \(Q(0)=1\). The nonzero polynomial \(Q^d\Phi(z,P/Q)\) vanishes to order at least \(L+1\) and has degree at most \(d(R+1)\). Hence
\[
                      R\ge\left\lceil\frac{L+1}{d}\right\rceil-1 .
\]
This also applies after reducing a composite-modulus prefix representation at a good prime at least five. Thus the fixed-matrix binary powering evaluator used for folded cyclotomic readings does not extend to the full Hasse coefficient prefix. The bound is compatible with a different algorithm for the single requested index, a digit-dependent representation, or a nonlinear recurrence.

The complementary cheap case can be identified exactly for a monic cubic. The reversal has degree at most one exactly when \(f(t)=f'(t)=0\). Then \(f(X+t)=X^2(X+c)\), and \(b_j=c^j\) for every \(j\); binary powering evaluates it. If this double-root condition holds at one input prime alone, one of \(\gcd(f(t),N)\), \(\gcd(f'(t),N)\) already exposes a prime. If it holds at both, the middle coefficient is a single modular power, whose gcd with \(N\) is already given by \(\gcd(c,N)\) for \(j>0\).

The fast matrix-factorial and Cartier–Manin coefficient algorithms in the literature have explicit polynomial index costs or require the input characteristic. Average-polynomial algorithms charging all primes up to a bound do not give the individual hidden-prime operation. A fast supersingular separator for polynomial factorization over a known finite field uses its known Frobenius. These are distinct from an evaluator for \(A_N(t)\bmod N\) in \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\) bit operations. [Bostan, Gaudry and Schost](https://specfun.inria.fr/bostan/publications/BoGaSc07.pdf) · [Harvey and Sutherland](https://math.mit.edu/~drew/conm13352.pdf) · [Doliskani, Narayanan and Schost](https://cs.uwaterloo.ca/~eschost/publications/supersingular_drinfeld_factoring.pdf)

## Existing all-input coefficient benchmark

The [public cutoff proof](../wimmelbilder/notes/binomial-public-cutoff-density.md) already gives a stronger coverage guarantee for a different coefficient: one prescribed random cutoff \(B\le\lfloor\sqrt N\rfloor\) has probability at least \(1/4\) that the exact residue \(1-(-1)^B\binom{N-1}{B}\) yields a proper factor of any distinct odd semiprime. An older [central-coefficient construction](../round80_public_central_family.md) also covers all such inputs. A further short carry calculation uses \(\binom{2N}{N}\bmod N\) first. If its gcd is proper, finish. If the gcd is \(N\), then \(p<q<2p\) (now ordering \(p<q\)), and \(\binom{N-1}{(N-1)/2}\) is divisible by \(p\) alone. Modulo either input prime \(\ell\), Lucas splits this middle coefficient into the two central coefficients of rows \(p-1,q-1\); the upper row has one carry precisely at the smaller prime in this range.

If the first gcd is one, then \(q>2p\) and every base-\(p\) digit of \(q\) is at most \((p-1)/2\), by the absence of a carry in doubling \(q\). For uniform \(K\in[0,N-1]\), \(\binom{N-1}{K}\) is always a \(q\)-unit, since \(N-1=(p-1)q+(q-1)\). At \(p\), its status is that of \(\binom{q-1}{\lfloor K/p\rfloor}\). Write \(q=bp+a\), with \(b\ge2\) and \(1\le a\le(p-1)/2\). In the \(b\) full \(p\)-blocks of \([0,q-1]\), a last digit at least \(a\) forces a carry. The success probability is at least \(b(p-a)/(bp+a)>2/5\). These at most two accesses use only modulus \(N\), but the earlier one-cutoff method already gives a constant-success all-input target with smaller indices. Neither calculation evaluates the coefficients at the quarter budget. Even inputs and squares are disposed of by division by two and integer square root.
