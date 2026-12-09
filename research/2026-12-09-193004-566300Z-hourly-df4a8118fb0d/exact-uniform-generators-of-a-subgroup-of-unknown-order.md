# Exact uniform generators of a subgroup of unknown order

Given a group element \(P\) and a binary integer \(B\ge2\) with \(m=\operatorname{ord}(P)\le B\), one can sample an exponent \(J\) such that \(J\bmod m\) is exactly uniform on \((\mathbb Z/m)^\times\). In particular \(P^J\) is an exact uniform generator of \(\langle P\rangle\). There is no supplied order or order factorization. The algorithm uses polynomial expected bit work and group operations in \(\log B\), counting multiplication and equality as group operations and assuming access to the identity. The output exponent has polynomial bit length on every branch. For \(m=1\) the residue group has one element. The expensive branch of the construction determines the order explicitly.

The same statement applies to a supplied tuple under simultaneous powering, using a bound on its order in the direct product. For instance the product of bounds on the separate orders suffices. This samples precisely the compatible generator powers of the tuple, including when the orders have common factors.

## A computable pool for all possible orders

Put \(L=\lceil\log_2(2B)\rceil\), \(k=16L\), and \(X=(2B)^{2k+8}\). The pool consists of the integers \(j\in[1,X]\) with no prime divisor at most \(B\), including 1. An ordinary trial draws a uniform integer in \([1,X]\) together with its factors by Kalai's algorithm and retains it if all the prime factors exceed \(B\). Kalai's expected number of primality tests is \(O(\log^2 X)\). The integers tested have polynomial bit length, and exact polynomial-time primality testing can be used. Uniformity after retention gives a uniform pool member. [Kalai, *Generating Random Factored Numbers, Easily*](https://doi.org/10.1007/s00145-003-0051-5)

Here is an elementary uniformity bound with enough room to pay for the trials. For \(m\le B\) let
\[
    D_m=\prod_{\substack{p\le B\\p\nmid m}}(1-1/p).
\]
For each unit \(a\bmod m\), let \(N_a\) be the number of pool members that are \(a\bmod m\). Then
\[
       \left|\frac {m N_a}{X}-D_m\right|\le D_m/8 .
\]
Indeed apply the two Bonferroni inequalities through orders \(k-1,k\) to exclusion of the primes \(p\le B,\ p\nmid m\). For a subset of product \(d\), the joint count in this progression differs from \(X/(md)\) by at most one by CRT. After multiplication by \(m/X\), the total floor error in either truncation is at most \(B(B+1)^k/X\), since a sorted subset of size at most \(k\) can be padded to a word of length \(k\). The truncations for the independent product \(D_m\) differ by at most
\[
     \frac{(\sum_{p\le B}1/p)^k}{k!}
        \le \left(\frac {eL}{k}\right)^k .
\]
Here \(\sum_{i=2}^B 1/i\le\log B\le L\). Both error terms are at most \(1/(16B)\) with the displayed parameters. Finally \(D_m\ge\prod_{i=2}^B(1-1/i)=1/B\), proving the bound. The inequalities include \(m=1\), when the single count is the whole pool size \(S\).

For the expected cost of generating a pool member we need a stronger lower bound on \(D_1\). For \(s=1+1/\log B\) one has \(1/p\le e/p^s\) for \(p\le B\). The Euler product and the integral estimate for \(\zeta(s)\) give \(\sum_{p\le B}1/p\le e\log(1+\log B)\). Since \(-\log(1-1/p)\le2/p\), it follows that \(D_1\ge(1+\log B)^{-2e}\). The ordinary retention probability is \(S/X\ge7D_1/8\). Each retained draw therefore costs polynomial expected work in \(\log B\).

All pool members are units modulo every \(m\le B\). Their residue law \(\nu_m\) satisfies
\[
   \nu_m(a)=N_a/S\ \ge\ \frac79\frac{D_m}{mD_1}
       =\frac7{9\varphi(m)}\ \ge\frac1{2\varphi(m)} .
\]
This common lower bound holds without computing \(m\), any \(N_a\), or the pool size.

## An exact correction with a bounded expected cost

Let \(v=\lceil\log_2 X\rceil\), \(g=2^{-4v}\), and \(T=4v+L\). With probability \(1-g\), draw \(T\) independent pool members and return their integer product. Write \(U_m\) for the uniform law on the units modulo \(m\). That product has residue law \(q_m=\nu_m^{*T}\), where convolution uses multiplication. The preceding bound gives \(\nu_m=\tfrac12 U_m+\tfrac12 R_m\) for a probability distribution \(R_m\). Uniform measure is invariant under multiplication by a unit, hence
\[
   q_m=(1-2^{-T})U_m+2^{-T}R_m^{*T},\qquad
   |q_m(a)-U_m(a)|\le2^{-T}\le g/(2B)
\]
at every unit residue \(a\). The ordinary output has at most \(1+Tv\) bits.

On the branch of probability \(g\), find \(m\) by multiplying successively by \(P\) from the identity until the first return. This uses at most \(B\) group multiplications and equality tests. Enumerate the units modulo \(m\). Calculate \(N_a\) and \(S\) exactly on this branch by checking every \(j\le X\) for divisors in \([2,B]\) and tallying the surviving residues. Compute the \(T\)-fold convolution of the integer count vector, using unit multiplication modulo \(m\). The resulting counts have common probability denominator \(S^T\) and give all \(q_m(a)\). Sample a canonical unit with the rational probabilities
\[
              A_m(a)=\frac{U_m(a)-(1-g)q_m(a)}g
\]
and return it as the exponent, using 1 as the representative when \(m=1\). These probabilities sum to one. Each is at least \(1/\varphi(m)-1/(2B)>0\) by the pointwise error bound. The two output branches therefore combine to give \(U_m\) exactly modulo \(m\).

Computing the counts needs \(O(XB)\) trial divisions on \(O(v)\)-bit numbers. The convolution uses \(O(TB^2)\) integer updates on \(O(1+Tv)\)-bit counts, with index arithmetic modulo \(m\). Clearing the common denominators in \(A_m\) and choosing a rational categorical outcome costs polynomial time in \(B,T,v\), or explicitly \(O(B^2\operatorname{poly}(T,v))\) by cumulative integer weights with common integer denominator \(\varphi(m)S^T\), since \(g^{-1}=2^{4v}\). The full terminal work is \(O((XB+TB^2)\operatorname{poly}(v,T))\) apart from the counted group operations. Multiplication by \(g\le X^{-4}\) bounds its expected contribution. The pool generator and ordinary exponent multiplication cost polynomial expected time in \(\log B\), as \(v,T=O(L^2)\). Fast exponentiation of the returned integer gives the claimed group element at the same scale. Its canonical residue or the order itself is not an output of the general sampler.

On the generators of a fixed cyclic subgroup this operation draws from the same uniform law from every initial generator. More generally suppose a finite group of automorphisms \(\Gamma\) acts on the ambient group and only the \(\Gamma\)-orbit of the output is observed. The generators \(P^a\) project onto a single orbit under powering by units modulo \(m\). To check this action, if \(P^{a'}=\gamma(P^a)\), then \(P^{a'b}=\gamma(P^{ab})\) for every \(b\), and a unit \(b\bmod m\) has an inverse on these elements. Thus the unit group acts transitively on the projected set. All its fibers from the exponent group have the same size. The projected output is uniform on the reachable set, and a repeated refresh from any of its members has that same law. The size and arithmetic information of this set depend on the supplied starting element.
