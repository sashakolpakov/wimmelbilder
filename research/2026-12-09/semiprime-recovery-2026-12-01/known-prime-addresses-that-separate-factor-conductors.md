# Prime-address measurements that separate a factor from incorrect candidates

There is a classical source of \(O(\log(N/\delta))\) labeled rows which,
with probability \(1-\delta\) on a good spatial table, distinguish a
proper hidden conductor from **all** incorrect candidate squareclasses
by a constant fraction of the rows. Each address is a known prime,
each mask can be evaluated on a specified candidate in polynomial
bit work, and generating the data has polynomial expected bit cost.
The result applies to balanced and unbalanced inputs with the same
margin. The outstanding operation is finding a matching candidate.

## The prime-address law

Take odd composite \(N\), \(n=\lceil\log_2(2N)\rceil\), \(K=n^6\),
\(Y=2^K N\). The following reference input is a uniform unit
\(x\) modulo \(N\). Draw \(k\) uniformly from \(0,\ldots,K-1\), and
draw \(j\) uniformly from \(2^k,\ldots,2^{k+1}-1\). Write
\[
                         W=[x]_N+Nj .
\]
Accept if \(W\) is prime and an independent coin with success
probability \(N2^k/W\) succeeds. This rational coin is sampled exactly
by uniform integer rejection; its success probability is between \(1/2\)
and one. Testing primality takes polynomial work in the written length
\(O(n^6)\). [Agrawal, Kayal and Saxena](https://annals.math.princeton.edu/2004/160-2/p12)

For each prime \(\ell\in(N,Y)\), its band \(k\), quotient \(j\) and
unit residue \(x\) are unique. Its probability per proposal, including
acceptance, is \(N/(K\varphi(N)\ell)\). Thus, putting
\({\cal H}=\sum_{N<\ell<Y,\ \ell\ {\rm prime}}1/\ell\), the acceptance rate
and the conditional distribution are exactly
\[
       Z_U=\frac{N{\cal H}}{K\varphi(N)},\qquad
       \Pr_U(W=\ell\mid{\rm accepted})=\frac1{\ell{\cal H}}.
\]
No totient or harmonic normalizer is needed by the worker.
Mertens' estimate gives \({\cal H}=5\log n+O(1)\), since
\(\log Y=\Theta(n^6)\) and \(\log N=\Theta(n)\). In particular the
reference acceptance costs \(O(K/\log n)\) proposals for large \(N\).
The large numerical values of the addresses cost polynomially many
bits; listing the primes up to \(Y\) would be a different cost.
[Mertens' estimates](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)

## A uniform disagreement bound for the actual rows

For an odd squarefree divisor \(s>1\) of \(N\), the target label is
\(\chi_s(W)=(W/s)\). For any odd candidate \(1<h<N\), use
\(f_h(W)=(W/h)\). Both signs are nonzero for accepted addresses.
If \(sh\) is nonsquare, their product is the nonprincipal real Dirichlet
character \(\chi=(\,\cdot\,/(sh))\) of modulus \(D=sh\le N^2\).
Imprimitive characters are allowed. Uniformly over these moduli,
\[
          \Pr_U\{ f_h(W)\ne \chi_s(W)\mid{\rm accepted}\}
                        \ \ge\ 3/10-o(1).
\]

Here is the one-sided estimate that makes prime-only sampling possible.
For \(\sigma=1+1/\log Y\), period cancellation and partial summation
give \(0<L(\sigma,\chi)\le\log D+3\): use the harmonic sum up to \(D\),
then use partial sums of absolute value at most \(D\) for the tail
starting after that complete period. Positivity follows from the real
Euler product. Its logarithm gives
\[
         \sum_{\ell\le Y}\frac{\chi(\ell)}{\ell}
                    \le \log\log(2D)+O(1).
\]
Indeed prime powers of exponent at least two contribute \(O(1)\)
absolutely. Replacing the weights \(\ell^{-\sigma}\) below \(Y\) by
\(1/\ell\) costs
\((\log Y)^{-1}\sum_{\ell\le Y}\log(\ell)/\ell=O(1)\).
Above \(Y\), partial summation with Chebyshev's prime-count upper bound
gives an absolute \(O(1)\) tail, since
\(\int_{\log Y}^{\infty}\exp(-v/\log Y)\,dv/v=O(1)\).
These constants are absolute and effective.

Removing the primes through \(N\) costs at most
\(\log\log N+O(1)\) by Mertens. Consequently the signed harmonic sum
on our interval is at most \(2\log n+O(1)\). No prime in this interval
divides \(sh\), so the disagreement probability is half of one minus
the signed harmonic sum divided by \({\cal H}\). This proves the
displayed lower bound and in particular gives a uniform \(1/4\) bound
for sufficiently large \(N\). It uses an upper bound for \(L\), so an
exceptionally small real \(L\)-value poses no loss. Small inputs below
a fixed effective threshold can be covered by trial division.

## Exact sign records on a good table

The existing spatial source draws public units \(u_i\), fair bits \(b_i\)
and a uniform unit \(r\), and uses
\(x=r^2\prod_i u_i^{b_i}\bmod N\). On a full-rank table with column
count equal to the number of distinct prime factors, \(x\) is uniform
on the units: its squareclass is uniform and \(r^2\) is uniform on
the subgroup of squares. Each selected nonzero tag is the exact sign
\(\chi_s(x)\) of its associated nonempty squarefree conductor \(s\).
The lift preserves \(\chi_s(x)=\chi_s(W)\). Thus the retained record
contains a known prime \(W\) and a true binary label for the row.
Quadratic reciprocity in the reverse direction gives the explicit
candidate mask
\[
            f_h(W)=(-1)^{((W-1)/2)((h-1)/2)}(h/W).
\]
Evaluating it uses one known-prime Legendre symbol and the public
modulo-four sign. The integer \(h\) can be composite.
[Spatial source and good-table probability](padding-two-character-spectra-and-reading-their-ratio.md)

If \(s<N\), then \(h=s\) agrees on every record. For
\(m=\lceil64\log(2N/\delta)\rceil\) independent accepted rows,
Hoeffding's inequality and a union bound show that, with probability
at least \(1-\delta\), every \(1<h<N\) with \(sh\) nonsquare
disagrees on more than \(1/8\) of the rows: its lower-tail probability
is at most \(\exp(-m/32)\). If \(sh\) is square, squarefreeness of
\(s\) implies \(h=s z^2\); hence \(1<\gcd(h,N)<N\).
The gap holds simultaneously for candidates proposed after seeing the
whole transcript. Even fewer than \(m/16\) altered labels preserve a
strict empirical gap between the true candidate and these false ones.

On inputs with at least two distinct prime factors, use two different
nonzero tags on one good table. At least one conductor is a proper
divisor. Each tag uses the same accepted addresses and needs its own
candidate score. The prior setup succeeds with probability at least
\(9/(32n)\) per attempt. Suppose that on the proper-conductor good
data a classical search returns an odd \(1<h<N\) of empirical
disagreement at most \(1/8\) with probability at least \(\rho\).
Take the combined data-failure probability at most \(\rho/4\).
If \(C\) bounds expected data generation plus one such search on the
proper good branch, cap each tag's complete attempt at
\(\lceil4(C+1)/\rho\rceil\) steps, including on bad tables.
Markov's inequality loses at most \(\rho/4\) on the proper good branch.
Thus one table and both capped attempts split with probability at least
\((9/(32n))\rho/2\). Check each gcd and restart on failure.
This gives expected quarter work if \(C\) and \(1/\rho\) are quarter-sized.
Prime powers, even factors and recursive subproblems are handled by
ordinary polynomial preprocessing and verified splitting. The statistical
guarantee is established before invoking any such search algorithm.

## An unconditional semiprime source without a hidden table event

For \(N=pq\) with distinct odd primes, select a Jacobi-negative unit
\(d\) and name \(p\) by \((d/p)=+1\). In one channel sample \(H=\ker
\chi_p\) uniformly using \(x=d^e r^2\) with a fair bit and uniform
unit; in the other sample \(U\) uniformly. Choose the channel by a
fair coin and record \(V=+2\) for \(H\) and \(-2\) for \(U\).
Use the same \(W\), primality screen and thinning coin in either
channel. The density of \(H\) relative to \(U\) on the units is
\(1+\chi_p(x)\). If \(Z_M\) is the mixed acceptance rate, this
implies \(Z_U/2\le Z_M\le3Z_U/2\). Accepted mixed rows can be
generated in polynomial expected bit work for every choice of the
naming unit. [Exact subgroup sampler](a-labelled-sample-for-one-mixed-root.md#a-sample-from-one-local-square-subgroup)

For a candidate measure the bounded loss
\[
          D_h=2\mathbf1_{\{\mathrm{uniform\ channel}\}}-V f_h(W).
\]
Its mean conditional on acceptance is
\[
 \mathbb E_M D_h=
       \frac{Z_U}{Z_M}
       \left[1-\mathbb E_U\{\chi_p(W)f_h(W)\mid{\rm accepted}\}\right].
\]
In fact the accepted signed measure from \(V\) is the accepted uniform
measure weighted by \(\chi_p\), and the channel-flag term supplies its
uniform mass. The target mean is zero. Every \(h\) with \(ph\)
nonsquare has mean at least \(1/3\) for sufficiently large \(N\).
The loss is in \([-2,4]\). With \(\lceil3000\log(2N/\delta)\rceil\)
fresh accepted mixed rows, all empirical means are within \(1/12\)
of their expectations with probability at least \(1-\delta\), by
two-sided Hoeffding and a union bound. Any odd \(1<h<N\) scoring
below \(1/6\) then gives a proper gcd, and \(h=p\) meets that
threshold. In this version each row has a known channel label; the
true Legendre sign at that prime address need not be known individually.

This refines the existing logarithmic-sample separation for other
functions of the hidden factor, and the simpler integer-address
experiment which accepts arbitrary random lifts. The useful feature
here is the known prime modulus of every candidate mask and the common
constant gap over the entire search range. A search over all \(h<N\)
would still take order \(N\) score evaluations. The proved price covers
generating the measurements and evaluating specified candidates.
[Integer-address experiment](same-record-folded-masks-and-local-character-signs.md#what-the-complete-addresses-actually-distinguish) · [Earlier mixed-root scores](paired-conic-measurements-and-factor-frequencies.md)
