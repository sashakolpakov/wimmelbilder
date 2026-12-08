# Raw HNF residue masses and Hecke actions

At fixed level the complete table of triangular Hermite normal form residue masses is polynomial-time equivalent, with Las Vegas arithmetic, to the single exact divisor sum \(\sigma(N)\). The conversion from a supplied divisor sum uses a finite residue recurrence and works even when the divisor list is large. At level eleven, the exact weight-two Hecke trace admits no fixed characteristic-zero linear readout from this table. [Full Hecke cosets and universal representatives](hecke-trace-dimension-and-universal-support.md)

## The exact residue recurrence

Let \(m\ge1\) be the level. For \(a,d>0\) with \(ad=N\), use the column HNF representatives
\[
               \begin{pmatrix}a&b\\0&d\end{pmatrix},
               \qquad 0\le b<a .
\]
For \(0\le u,v,\beta<m\), let \(C_{u,\beta,v}\) count representatives with \((a,b,d)\equiv(u,\beta,v)\pmod m\). Put
\[
 A_{u,v}=\sum_{\substack{ad=N\\a\equiv u,\ d\equiv v\ (m)}}1,
 \qquad
 B_{u,v}=\sum_{\substack{ad=N\\a\equiv u,\ d\equiv v\ (m)}}a .
\]
In a pair with \(a=m h+u\), the interval \([0,a-1]\) has \(h+\mathbf1_{\beta<u}\) entries of residue \(\beta\). Therefore
\[
          C_{u,\beta,v}=\frac{B_{u,v}-uA_{u,v}}{m}
                             +\mathbf1_{\beta<u} A_{u,v}.       \tag{1}
\]
The division in (1) is exact. For output modulo \(R\ge1\) one may keep \(A,B\) modulo \(mR\), divide the least representative of \(B-uA\bmod mR\) by \(m\), and finish modulo \(R\). This works even when \(m\) is not a unit modulo \(R\).

Given the prime powers \(p^e\parallel N\), initialize a table on residue pairs by \(A_{1,1}=B_{1,1}=1\) and all others zero, with the indices interpreted modulo \(m\). For each new prime power, use a fresh zero table. For every old pair \((u,v)\) and \(0\le j\le e\), add
\[
     A_{u,v}\ \text{and}\ p^j B_{u,v}
            \quad\text{at}\quad (u p^j,\ v p^{e-j})\pmod m
\]
to the two new tables. A split of each prime exponent between \(a\) and \(d\) is unique, which proves the update by induction. Residue multiplication is on all pairs, including nonunits when \(p\mid m\).

There are \(m^2\) states and \(\sum_{p^e\parallel N}(e+1)\le2\log_2 N\) exponent alternatives across the updates. The exact entries are bounded by \(N^2\) because they count divisors or sum their values. Constructing all \(m^3\) output entries by (1) takes bit work polynomial in numerical \(m\) and \(\log N\), without enumerating the divisors of \(N\). The modular version also charges \(\log R\). Summing the \(C\) table returns \(\sigma(N)\). Conversely one exact supplied \(\sigma(N)\) gives the prime powers by Bach–Miller–Shallit in expected polynomial bit work in \(\log N\), after which the same recurrence constructs the table. The polynomial equivalence concerns exact data at fixed level. It also preserves the target scale for an explicit table at \(m\le L_N[1/4,O(1)]\), conditional on acquisition of the exact scalar. [One supplied divisor sum and coprime refinement](weighted-divisor-coefficients-and-singleton-primes.md)

## A fixed linear readout already fails at level eleven

At level \(m=11\), consider prime indices \(p=11t+2\). The only HNF diagonal pairs are \((1,p)\) and \((p,1)\). The first contributes one entry at \((u,\beta,v)=(1,0,2)\). The second contributes \(t+\mathbf1_{\beta<2}\) at each \((2,\beta,1)\). Consequently the raw table as a vector satisfies
\[
                           C(p)=C(2)+tV
\]
for a constant vector \(V\) independent of \(p\). Any fixed linear readout of these tables therefore yields an affine function of \(t\).

The Hecke trace on \(S_2(\Gamma_0(11))\) at a prime \(p\ne11\) is \(a_p\) for its normalized generator \(f=\eta(z)^2\eta(11z)^2\). Write \(P(q)=\prod_{n\ge1}(1-q^n)\), so \(f=qP(q)^2P(q^{11})^2\). Euler's pentagonal identity gives
\[
           P(q)=1-q-q^2+q^5+q^7-q^{12}+O(q^{15}).
\]
It yields \(a_2=-2\). The coefficient of \(q^{12}\) in \(P(q)^2\) is zero, since the contributions from \(q^{12}\) and \(q^5q^7\) cancel. Multiplying by \(P(q^{11})^2=1-2q^{11}+O(q^{22})\) gives \(a_{13}=4\). A fixed linear readout would now give \(a_{79}=a_2+7(a_{13}-a_2)=40\). For this level-eleven form the good-prime coefficients are Frobenius traces of the corresponding elliptic curve, so \(|a_{79}|\le2\sqrt{79}<18\). [Euler's pentagonal identity](https://dlmf.nist.gov/27.14#E4) · [Level eleven form and good-prime bound](https://wstein.org/edu/Fall2003/252/references/ribet-galois_reps/bulletins.pdf)

The contradiction concerns exact readouts in characteristic zero. Small-characteristic readouts, grouping the integral representatives after continued-fraction or Heilbronn reduction, nonlinear readouts using the full index, and direct scalar evaluations are outside the test. For the raw HNF table the remaining acquisition is the exact divisor sum itself, or the count and weighted divisor residues in (1) at the requested precision.
