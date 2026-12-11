# Factoring from the sizes of two fixed norm-one groups

Let \(A>1\) be odd. The number of solutions of \(x^2+y^2=1\bmod A\), even when supplied only modulo \(A\), determines the complete factorization of \(A\) in randomized expected polynomial time. A fixed cyclic quartic field gives a second equivalence. Its norm-one group has size \(J(A)\), and a single residue modulo \(A^2\) suffices. An oracle supplying \(J(b)\bmod b\) at chosen odd inputs \(b\) also suffices. All groups used for factor extraction are finite rings given by fixed integer multiplication tables.

## The quartic group and its local orders

Put \(B=\mathbb Z[\sqrt2]\), \(D=B[w]\) with \(w^2=-(2-\sqrt2)\), and let conjugation fix \(B\) and send \(w\) to \(-w\). Write \(\nu=\omega\chi_{-4}\), where \(\omega\) is the even quartic character modulo 16 with \(\omega(5)=i\). This is a faithful Frobenius character of the fixed cyclic quartic field of \(D\). For example, with \(\zeta=\exp(2\pi i/16)\) take \(w=\zeta-\zeta^{-1}\). Its stabilizer consists of 1 and 7 modulo 16, precisely the kernel of \(\nu\). The discriminants of the displayed quadratic equations have only dyadic prime factors, so these presentations are étale at every prime of \(A\).

Define \(T(A)=\{u\in D/AD:u\bar u=1\}\). For \(p^e\Vert A\) its local order and its Sylow 2-subgroup are as follows, with \(C_n\) cyclic of order \(n\).

| \(\nu(p)\) | \(\#T(p^e)\) | Sylow 2-subgroup |
|---|---:|---|
| \(1\) | \(p^{2e-2}(p-1)^2\) | \(C_{2^{v_2(p-1)}}^2\) |
| \(-1\) | \(p^{2e-2}(p+1)^2\) | \(C_{2^{v_2(p+1)}}^2\) |
| \(i,-i\) | \(p^{2e-2}(p^2+1)\) | \(C_2\) |

In the first two rows \(B/pB\) is a product of two copies of \(\mathbb F_p\). Over each copy the quadratic extension splits in the first row and stays inert in the second. In the last row \(B/pB=\mathbb F_{p^2}\), with inert quadratic extension. Over a residue field of size \(q\) these norm kernels are cyclic of order \(q-1\) or \(q+1\), respectively. The norm on units is onto at each prime power. This follows over the residue field by cyclicity or the split product, and at higher layers from \(N(1+p^j v)\equiv1+p^j\operatorname{Tr}(v)\bmod p^{j+1}\) and surjectivity of trace. Each additional layer contributes \(p^2\) to the total kernel. Reduction preserves the Sylow 2-subgroup since the reduction kernel is a \(p\)-group and the local norm-one elements lift.

It follows by CRT and deletion of finite Euler factors that
\[
 J(A)=|T(A)|=A^2\prod_{p\mid A}|1-\nu(p)/p|^2
       =A^2\left|\frac{L(1,\nu\,{\bf1}_{(\cdot,A)=1})}{L(1,\nu)}\right|^2 .
\]
This is the square input \(N=A^2\) in the [written quartic order calculation](/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md). The finite group description gives a direct algorithm once \(J(A)\), or a suitable multiple, is supplied.

## A single exponent separates every prime power

Let \(E>0\) be any odd multiple of the odd part of \(J(A)\). Sample a uniform \(z\in(D/AD)^\times\) by rejecting nonunits among independent uniform coefficient vectors. In the fixed basis a unit is recognized by a determinant coprime to \(A\), and its inverse is computed by the adjugate. The acceptance probability is at least \(\prod_{p\mid A}(1-1/p)^4\ge(1+\log_2 A)^{-4}\). Indeed, the \(j\)-th smallest prime divisor is at least \(j+1\). Then \(t=z/\bar z\) is uniform on \(T(A)\). The kernel of this homomorphism is \((B/AB)^\times\) because 2 is invertible. Surjectivity of the norm makes its image and \(T(A)\) have the same cardinality.

Powering to \(E\) sends this sample uniformly onto the Sylow 2-subgroup. Its components at distinct prime powers are independent. For every \(0\le j\le4\lceil\log_2(2A)\rceil\) compute the gcd of \(A\) and the four coordinates of \(t^{E2^j}-1\). The gcd contains exactly the full prime powers whose local component has order at most \(2^j\). An element of 2-power order equal to the identity modulo \(p\) is already the identity modulo \(p^e\) by the \(p\)-group reduction kernel. Repeated squaring therefore gives a partition of \(A\) into products of whole prime powers.

For a uniform point of \(C_{2^a}^d\), where \(a\ge1\), the largest atom of the base-two logarithm of the order is \(1-2^{-d}\) for \(d=1,2\). This follows by counting the \(2^{dj}\) points of order dividing \(2^j\), \(0\le j\le a\). At distinct primes the two order values coincide with probability at most \(3/4\). After \(k\) independent samples the probability that any two prime powers are still together is at most \(\binom{\omega(A)}2(3/4)^k\). Intersect the gcd partitions on every sample and stop once every block is certified to be a prime power, using exact integer roots and polynomial-time primality testing. This takes \(O(\log(2\omega(A)))\) samples in expectation, with expected bit cost polynomial in \(\log A+\log E\). The same initial exponent and original finite ring serve throughout, including when \(A\) has repeated prime factors.

## Precision of the quartic count

The table computes \(J(A)\) directly from the factorization. Conversely, \(J(A)\le A^2(1+\log_2 A)^2\) by \(|1-\nu(p)/p|\le1+1/p\) and the same ordered-prime bound. One \(J(A)\bmod A^2\) gives \(O(\log^2(2A))\) positive lifts in this range. The product of their odd parts is an admissible \(E\) of \(O(\log^3(2A))\) bits.

A uniform oracle returning \(J(b)\bmod b\) yields the exact value by changing the input. Choose distinct small odd primes \(\ell\nmid A\) until their product exceeds the bound on \(J(A)\). At each \(b=A\ell\) reduce the answer modulo \(\ell\). The table gives \(J(\ell)\equiv1\bmod\ell\), so multiplicativity returns \(J(A)\bmod\ell\). CRT recovers \(J(A)\). Only \(O(\log(2A))\) primes are needed, including discarded divisors of \(A\). Sieving to \(O(\log^2(2A))\) suffices by the elementary Chebyshev bound. Each auxiliary input adds \(O(\log\log(3A))\) bits to the bit length of \(A\).

## A Gaussian count of size \(O(A\log A)\)

Use the quadratic ring \(\mathbb Z[i]/A\), with \(\chi=\chi_{-4}\). Its norm-one group is the set of all pairs \((x,y)\bmod A\) with \(x^2+y^2=1\bmod A\). Its cardinality is
\[
 H(A)=\prod_{p^e\Vert A} p^{e-1}(p-\chi(p))
     = A\prod_{p\mid A}(1-\chi(p)/p)
     =\frac{4A}{\pi}L(1,\chi\,{\bf1}_{(\cdot,A)=1}).
\]
The local order follows from the same split and inert quadratic counts, and the last equality uses \(L(1,\chi)=\pi/4\). The group and its local structure are classical. [Grau, Oller-Marcén, Rodríguez and Sadornil, §2](https://arxiv.org/abs/1401.4708).

Here \(0<H(A)\le A(1+\log_2 A)\). A single residue \(H(A)\bmod A\) gives \(O(\log(2A))\) positive candidates. Use the product of their odd parts as \(E\) and run the same sampling and squaring proof with two coordinates. Each prime has a nontrivial cyclic Sylow 2-subgroup, giving separation probability at least \(1/2\) for every prime pair per sample. Thus the residue of this fixed binary quadratic solution count and full integer factorization are equivalent under randomized expected polynomial-time reductions. The direct evaluation supplied by the local product in either equivalence takes the factorization as input.
