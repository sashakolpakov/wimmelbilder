# Two collisions in the odd part of a quadratic class group

Take an odd integer \(N>3\) and \(u=1\) or \(2\). In the order
\(O=\mathbb Z[\sqrt{-uN}]\), two independent collisions after removing the power-of-two part of the class group suffice for a verified factor attempt, provided the four original ideals carry independent uniform square roots of their norms modulo \(N\). The argument works for nonmaximal orders and arbitrary multiplicities of the prime factors of \(N\). Its cost after the collisions is polynomial in the relevant bit lengths. The earlier two-capture argument at discriminant \(-8N\) established the case \(u=2\). The case \(u=1\) below and the shrinking-parent input give one collision procedure for both orders. [Earlier two-capture argument](https://github.com/sashakolpakov/wimmelbilder/blob/e02ea9128dbbdcbc9a76c8bd9c6fde13cc39099c/research/2026-12-11-native-recovery/sources/factoring-from-a-few-certified-odd-power-captures-discussion.md)

## The ambiguous forms that survive the gcd tests

Write \(D=uN\). A reduced primitive positive form of discriminant \(-4D\) has coefficients \([A,2B,C]\), with \(|2B|\le A\le C\) and \(AC-B^2=D\). Take the usual canonical convention \(B\ge0\) on the identified boundary edges. A class equal to its inverse has \(B=0\), \(2|B|=A\), or \(A=C\). Indeed inversion changes the sign of the middle coefficient, and an interior reduced representative is unique. The boundary identifications are the standard ones of definite form reduction. [Binary quadratic forms and reduction](https://crypto.stanford.edu/pbc/notes/numbertheory/form.html)

Each case gives two positive integers with product \(D\).

| Condition | First factor | Second factor |
| --- | --- | --- |
| \(B=0\) | \(A\) | \(C\) |
| \(2|B|=A\) | \(A/2\) | \(2C-A/2\) |
| \(A=C\) | \(A-|B|\) | \(A+|B|\) |

Test each integer by gcd with \(N\). If neither gives a proper factor, one of the integers contains \(N\) in full and the other divides \(u\). This follows prime by prime even when \(N\) contains a square. If no integer on either side contained any prime of \(N\), their product could not be \(uN\).

For \(u=1\) the only possible pair is \(1,N\), up to ordering. On the diagonal \(B=0\) this is the principal form. On the edge \(2|B|=A\), reduction implies \(2C-A/2\ge3A/2\), so \(A/2=1\). This gives \([2,2,(N+1)/2]\), primitive precisely for \(N\equiv1\bmod4\). On the edge \(A=C\), the pair \(1,N\) would require \(N-1\le(N+1)/2\), impossible for \(N>3\).

For \(u=2\), both boundary products have factors of the same parity, whereas \(2N\equiv2\bmod4\). The only surviving forms have \(B=0\). They are \([1,0,2N]\) and \([2,0,N]\). Thus for either order there is **at most one nonidentity ambiguous class** on which both gcds fail. This assertion concerns the observable gcd tests. The full group of ambiguous classes may be much larger.

## Preserving a root through public arithmetic

For this construction a marked ideal has an integral invertible ideal \(I\) of norm \(n\) prime to \(N\), and a saved root \(z^2=n\bmod N\). Conditional on all public records, the roots in distinct fresh records are independent and uniform among the roots of their respective norms. The public arithmetic and the choice of collisions must use only public records. In particular the public records can include the square of a private random choice and all data used to build the ideal from it.

Here is the explicit reduction rule needed for this input. Write \(\theta=\sqrt{-D}\). The product \(H\) of two integral invertible ideals of unit norm modulo \(N\) has an integer basis in Hermite normal form. Division by its integer content \(d\) leaves \(I_0=(a_0,r+\theta)\). Indeed for a basis \((A,0),(B,C)\) of an integral ideal in coordinates \(1,\theta\), stability under multiplication by \(\theta\) gives \(C\mid A,B\), so its content is \(C\). Hence \(H=dI_0\) and \(d^2a_0=\operatorname{Nm}H\). All these denominators are units modulo \(N\).

Let \((s,t)\) be the first column of the proper unimodular change of variables giving the canonical reduced form of \(I_0\), with leading coefficient \(a\). The element \(\gamma=a_0s+(r+\theta)t\) has norm \(a_0 a\). Multiplication of \(H\) by \(\bar\gamma/(d a_0)\) produces the canonical ideal of norm \(a\), using the matching oriented ideal convention. Evaluation at \(\theta=0\bmod N\) supplies a public multiplier
\[
                q=(a_0s+rt)/(d a_0)\pmod N,\qquad
                q^2=a/\operatorname{Nm}H\pmod N.
\]
The argument also applies to reducing a single ideal, including a product \(I_a\bar I_b\) formed before its first canonical reduction. If the output norm is a nonunit, then \(a\le2\sqrt{D/3}<N\) for this range of inputs, so the gcd gives a proper factor. Conjugating an ideal supplies its inverse class with unchanged norm. Products multiply the saved roots and the public multiplier. Two appearances of a given saved root can be replaced by its public square. Thus a binary powering circuit can keep its root as a public unit times a product of the distinct saved roots indicated by a vector over \(\mathbb F_2\). Class identities, gcd tests, and tag vectors remain public throughout.

In particular, at a principal reduced class the resulting saved expression squares to one. If its tag vector is nonzero, it is uniform on the \(2^{\omega(N)}\) roots of unity modulo \(N\), conditional on the public calculation. All but \(1,-1\) give a proper factor by taking the gcd of the root minus one with \(N\). This gives success probability \(1-2^{1-\omega(N)}\) for \(N\) with at least two distinct prime divisors. Primes and perfect powers can be detected before invoking this procedure. The earlier marked birthday worker gives detailed reduction and tag conventions. [Imaginary class worker with exact reduction](https://github.com/sashakolpakov/wimmelbilder/blob/e02ea9128dbbdcbc9a76c8bd9c6fde13cc39099c/research/2026-12-11-native-recovery/sources/factoring-from-a-few-certified-odd-power-captures-discussion.md#binary-class-arithmetic-with-a-public-scalar-mark)

## Two independent collisions

Let \(G=\operatorname{Pic}(O)\). Take \(k\) with \(2^k>10D\), so \(2^k>|G|\) by counting reduced forms using their leading and middle coefficients. Choose any odd positive integer \(F\) before generating the fresh records. For two fresh records \(g_i,g_j\) with the same public key \(g^{F2^k}\), form \(w=(g_i/g_j)^F\). Its \(2^k\)-th power is publicly verified to be principal. Its tag has a one in both original positions. Two disjoint pairs give \(w_1,w_2\) in the power-of-two subgroup with independent tag vectors.

If either class is principal, perform the private root comparison. Otherwise find each order \(2^{e_i}\) by repeated squaring, with \(1\le e_i\le k\). Its last nonidentity power \(s_i=w_i^{2^{e_i-1}}\) is ambiguous. Apply the two gcd tests to both \(s_i\). If they yield no factor, the classification proves \(s_1=s_2\). Relabel so \(e_1\le e_2\), and replace
\[
                    w_1\ \longleftarrow\ w_1 w_2^{\,2^{e_2-e_1}}.
\]
Its order has strictly decreased, since its \(2^{e_1-1}\)-th power is \(s_1s_2=1\). This elementary change of generators is invertible modulo two on the two tag vectors, even when the orders coincide. Thus each current record retains a nonzero tag. Repeating decreases \(e_1+e_2\) at every step. Within \(2k\) replacements there is a proper factor or a principal class with a nonzero tag. It takes \(O(k^2)\) ordinary class operations after receiving the two collision records. Factors encountered during public reduction are earlier successes on the same sample path.

## What the running time requires

Let \(G_{\mathrm{odd}}\) be the odd-order part of \(G\), and put \(J=|G_{\mathrm{odd}}^F|\). The keys in one independent stream lie among at most \(J\) possibilities. For any independent identically distributed keys on at most \(J\) values, their probability of being all distinct in a block of length \(t\le J+1\) is at most \(\prod_{i=0}^{t-1}(1-i/J)\). The elementary symmetric sum of the individual probabilities is maximized at equal probabilities, for example by averaging two unequal entries. Consequently the first collision costs \(O(1+\sqrt J)\) expected fresh records. Restarting the block yields the second disjoint collision at the same cost. An unbiased class sampler and the numerical value of \(J\) are unnecessary for this upper bound.

The [shrinking-parent sampler](protected-imaginary-ideal-classes-from-shrinking-rational-parents.md) supplies the requisite marked records with inverse-polynomial acceptance for at least one of the two choices of \(u\), using verified factorizations of integers at most \(2\lceil N^{7/8}\rceil\). The stream cost is charged, including unsuccessful trials. Interleaving independent streams avoids identifying the good choice. For that choice the expected number of smaller-input factorizations is \(O((1+\sqrt J)\operatorname{poly}(\log N))\). Other operations cost a polynomial in \(\log N\) and \(\log(2F)\) per record or arithmetic step. Cost to acquire \(F\) must also be charged.

For example, one can sieve odd primes up to \(Y\) and give each prime in \(F\) an exponent \(\lceil\log_2(10D)\rceil\). This takes \(\operatorname{poly}(Y,\log N)\) bit operations and kills the corresponding Sylow components. For \(Y\ge2\), the exact residual size \(J\) is the largest divisor of \(|G|\) all of whose prime divisors exceed \(Y\). Indeed the exponent contains a sufficiently high power of each odd prime at most \(Y\), and acts invertibly on every larger-prime Sylow component. If the odd image left at the same good choice of \(u\) has size \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\), the claimed scale for this step follows. Extending it to all inputs by recursive use requires the same step bound at the smaller inputs. To account for an unrestricted proper split, first complete the factorization of the current integer using the splitting procedure with a smaller-input oracle. There are at most \(2\log_2 N\) nodes in its verified factor tree, including composite children close in size to their parent. Every oracle request anywhere in this tree is at most \(N^\alpha\) for a fixed \(7/8<\alpha<1\), above a fixed base cutoff. With \(L=\lceil\log_2(2N)\rceil\) and \(Q(L)=L^{1/4}(\log(2+L))^{3/4}\), the expected cost satisfies \(1+T(L)\le e^{O(Q(L))}(1+T(\alpha L+O(1)))\) under the stated uniform bound. This uses fresh recursion conditional on each public request. Iterating sums a geometric series in the exponent. No all-input bound for the odd image or alternative method of acquiring those two collisions is established here. [Shrinking integer-factorization recurrence](https://github.com/sashakolpakov/wimmelbilder/blob/dcced784cc6a398debe5cba07bfc67cc9da9e2ff/research/2026-12-11-210935-836811Z-hourly-37bb3ab4ceef/factoring-with-factored-neighbors-in-a-short-window.md)

A reproducible finite check enumerates primitive ambiguous forms for both \(u\) and every odd \(5\le N\le4095\), including prime powers and squares. The lists of surviving forms agree exactly with the formulas in all 4,092 orders. The proof of the count above applies for every odd \(N>3\).
