# Exact unit scalars in Gaussian quotients of unknown period

Let \({\cal O}=\mathbb Z[i]\). A binary bound \(B\ge2\) is given for a positive integer \(m\). Suppose a fallback computation can determine \(m\) in \(B^{O(1)}\) work. There is an exact sampler of a written Gaussian integer \(\alpha\) whose reduction is uniform on \(({\cal O}/m{\cal O})^\times\), in polynomial **expected** work in \(\log B\). Both coordinates of the output have polynomial bit length. When \(m=1\) there is one residue. The ordinary branch uses only \(B\).

For example \(m\) can be the additive order of a supplied point \(P\) in an abelian group with an endomorphism acting as \(i\) and squaring to negation. Testing successive multiples computes \(m\) on the fallback. The output \(\alpha P\) is then uniform on the generators of the cyclic \({\cal O}\)-module \({\cal O}P\), with polynomial expected work in group and endomorphism operations and in the remaining bit arithmetic. One may also require \(\alpha\equiv1\bmod 2{\cal O}\) when \(m\) is even. These assertions use the Gaussian factorization sampler of Lebowitz-Lockard and Pomerance and the exact correction method for integer generator exponents. [Lebowitz-Lockard and Pomerance, Theorem 2](https://math.dartmouth.edu/~carlp/kalai.pdf#page=6) · [Integer exponents at an unknown period](exact-uniform-generators-of-a-subgroup-of-unknown-order.md)

## A Gaussian pool and its residue counts

Set \(L=\lceil\log_2(2B)\rceil\), \(k=32L\) and \(X=(2B)^{4k+16}\). Generate a factored nonzero Gaussian integer uniformly on the disk of norm at most \(2X^2\), using the cited algorithm and multiplying its answer in a half-open quadrant by a uniformly random Gaussian unit. Keep the square box \(1\le a,b\le X\) for its two coordinates. This keeps at least a constant fraction since the disk has at most \((2\lfloor\sqrt2X\rfloor+1)^2\) points and contains the entire box. Next retain only \(a+ib\) for which no rational prime \(\ell\le B\) divides its norm. The Gaussian factors supply the rational prime divisors: their norms are rational primes or squares of rational primes. The input length for the factored disk sampler is \(O(\log X)\), and its expected cost is polynomial in this length.

Let \(\rho_\ell\) be the fraction of pairs modulo \(\ell\) on which \(a^2+b^2=0\). It is \(1/2\) at 2, \((2\ell-1)/\ell^2\) at an odd split prime and \(1/\ell^2\) at an inert prime. Indeed the equation gives one line at 2, two distinct lines at split primes, and just the origin at inert primes. Thus \(\rho_\ell\le2/\ell\) and \(1-\rho_\ell\ge(1-1/\ell)^2\). For \(m\le B\) put \(D_m=\prod_{\ell\le B,\ \ell\nmid m}(1-\rho_\ell)\). A Gaussian residue modulo \(m\) is a unit exactly when its norm is a unit. Hence the number of units modulo \(m{\cal O}\) is
\[
       K_m=m^2\prod_{\ell\mid m}(1-\rho_\ell)
                  =m^2D_1/D_m .
\]

Write \(N_\beta\) for the number of pool members equal to a specified unit \(\beta\bmod m{\cal O}\). We show
\[
        \left|\frac{m^2N_\beta}{X^2}-D_m\right|\le D_m/8 .
\]
For any subset of primes \(\ell\le B,\ell\nmid m\) with squarefree product \(d\), there are \(b_d=d^2\prod_{\ell\mid d}\rho_\ell\le 2^{\omega(d)}d\) norm-zero pairs modulo \(d\) that meet all of its conditions. Each can be joined to \(\beta\) by CRT. The number in the box for each resulting pair modulo \(md\) differs from \((X/(md))^2\) by at most \(2X/(md)+1\), by multiplying two ordinary interval counts. Apply the two Bonferroni truncations of orders \(k-1,k\). In either one the total normalized lattice-count error is at most
\[
        (B+1)^k2^k\left(\frac{2B}{X}+\frac{B^{k+2}}{X^2}\right)
        \le\frac1{16B^2}.
\]
Here there are at most \((B+1)^k\) subsets, and \(d\le B^k\). For the independent product the difference of the truncations is at most \((2eL/k)^k\le1/(16B^2)\), using \(\sum_{\ell\le B}\rho_\ell\le2\log B\). The product itself lies between those truncations. Since \(D_m\ge\prod_{j=2}^B(1-1/j)^2=1/B^2\), the claimed estimate follows.

In particular the pool size \(S\) is at least \(7X^2D_1/8\). For its efficiency, \(\sum_{\ell\le B}1/\ell\le e\log(1+\log B)\) follows by comparison with the Euler product of \(\zeta(1+1/\log B)\). The lower bound on \(1-\rho_\ell\) implies \(D_1\ge(1+\log B)^{-4e}\). Thus a uniform pool draw costs polynomial expected work in \(\log B\). Its reduction \(\nu_m\) satisfies \(\nu_m(\beta)=N_\beta/S\ge7/(9K_m)\) on every unit, by the two count bounds, including the \(m=1\) bound for \(S\).

## Exact output and module action

Put \(v=\lceil\log_2(2X)\rceil\), \(g=2^{-6v}\), and \(T=6v+2L\). On a branch of probability \(1-g\) return the product of \(T\) independent uniform pool members. Each has complex modulus at most \(\sqrt2 X\), so the two coordinates of the product have at most \(2+Tv\) bits including sign. Denote the uniform unit law by \(U_m\). Since \(\nu_m\ge U_m/2\), convolution under multiplication gives
\[
      \nu_m^{*T}=(1-2^{-T})U_m+2^{-T}R_m^{*T},
      \qquad R_m=2\nu_m-U_m.
\]
In particular each point probability differs from \(1/K_m\) by at most \(2^{-T}\le g/(2B^2)\).

On the branch of probability \(g\) determine \(m\). Enumerate the box, test norm divisibility by all integers from 2 to \(B\), and tally the retained pairs by residue modulo \(m{\cal O}\). This computes all \(N_\beta\) and \(S\) exactly. Compute the \(T\)-fold convolution of these integer counts by ordinary multiplication of Gaussian residues. Sample a canonical unit representative with probabilities
\[
     A_m(\beta)=\frac{1/K_m-(1-g)\nu_m^{*T}(\beta)}g .
\]
These sum to one and are at least \(1/K_m-1/(2B^2)>0\). Clear denominators by \(K_m S^T\) and draw using integer weights. Return 1 in the one-residue case on this branch. The mixture has exactly the required uniform reduction.

The box scan uses \(O(X^2B)\) integer divisibility tests on \(O(v)\)-bit numbers, while the convolution takes \(O(TB^4)\) updates on counts of \(O(1+Tv)\) bits because \(S\le X^2\). The common denominator and integer weights have the same polynomial bit-length bound up to a constant factor. The gate \(g\le(2X)^{-6}\) pays for this computation. It also pays for determining \(m\) in \(B^{O(1)}\) work since \(\log X\) grows quadratically in \(\log B\). The ordinary work is polynomial in \(\log B\).

For the module assertion, let \(I=\{\gamma\in{\cal O}:\gamma P=0\}\), which contains \(m{\cal O}\). Reduction of units from \({\cal O}/m{\cal O}\) onto \(({\cal O}/I)^\times\) is surjective. In the Gaussian integers one can factor these ideals for the proof: at retained prime powers every unit lifts to a unit, and one can set the other prime-power components to 1 by CRT. Equal-sized fibers give a uniform unit modulo \(I\). Since \({\cal O}/I\to{\cal O}P\) by evaluation on \(P\) is a module isomorphism, its unit elements give precisely the module generators.

If \(2\mid m\), reduction also covers \(({\cal O}/2{\cal O})^\times=\{1,i\}\). Keeping draws congruent to 1 there costs two attempts on average. They give the uniform law on the kernel of this reduction. Its images on module generators, and its further projections under automorphisms commuting with the Gaussian action, are uniform on the corresponding reachable orbits by transitivity. For an element of unknown odd or even order bounded by \(B\), one can instead use twice its order as the fallback period, with bound \(2B\), to impose the same congruence. Computing \(\alpha P=aP+b(iP)\) for the two signed integer coordinates costs polynomially many group operations by binary multiplication.
