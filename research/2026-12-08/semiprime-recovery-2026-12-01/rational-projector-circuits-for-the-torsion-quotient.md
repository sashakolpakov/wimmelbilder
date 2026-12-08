# Rational projector circuits for the torsion quotient

In the torsion action associated to an odd integer \(N>1\), the characters of the unit scalings have multiplicities given by divisor sums at their conductor quotients. An exact rational circuit for the normalized invariant projector, using only additions, subtractions and multiplications from written scalar constants and unit permutations, also carries an arithmetic readout in the denominators of its constants. Extracting this readout takes polynomial bit work in the circuit description and \(\log N\). The circuit construction from unfactored \(N\) remains unresolved. [The torsion action and its fixed-point counts](torsion-quotient-and-burnside-divisor-sum.md)

## Character multiplicities after the shear

Use the same permutations of geometric points of \(\mu_N^2\), now on the vector space of functions on that finite set with coefficients in \(\mathbb C\) or \(\mathbb Q\). Let \(V\) be the invariant space of the shear \((x,y)\mapsto(x,xy)\), and let \(U_N=(\mathbb Z/N)^\times\) act by \(x\mapsto x^u\). On the part where \(x\) has order \(d\mid N\), a shear orbit is determined by \(x\) itself and by \(y^d\in\mu_{N/d}\). For each value of \(y^d\) the unit action on the permitted \(x\)'s is the regular permutation representation of \(U_d\), pulled back along \(U_N\to U_d\). Thus over \(\mathbb C\)
\[
 V\simeq\bigoplus_{d\mid N}\mathbb C[U_d]^{\oplus N/d}.
\]
If a character \(\chi\) of \(U_N\) has conductor \(f\mid N\), its multiplicity is
\[
   \dim V_\chi=\sum_{\substack{d\mid N\\ f\mid d}}N/d=\sigma(N/f).
   \tag{1}
\]
Indeed, the regular representation of \(U_d\) contains a character of \(U_N\) once precisely when it factors through \(U_d\). The conductor condition follows by taking the least required exponent at each prime power in the CRT decomposition. The trivial character gives \(\sigma(N)\). For \(d=N\), the entire primitive-\(x\) part of \(V\) is one regular \(U_N\)-orbit.

## Extracting an order multiple from the circuit

Let \(P_u\) denote the unit permutation operator on \(V\), and suppose a rational straight-line circuit with operations \(+,-,\times\), generators \(P_u\), and written rational constants outputs an operator \(E\) whose image is unit invariant and which is the identity on unit invariants. Scalars act as scalar multiples of the identity. A generating list for \(U_N\) can be used as the operator inputs, and the circuit can reuse intermediate algebra elements without expanding them. Let \(D\ge1\) be the product of the denominators of all written constants.

On the primitive regular orbit, apply \(E\) to one delta vector. Every output coordinate is in \(\mathbb Z[1/D]\), since this ring contains the input matrix entries and is closed under the circuit operations. All output coordinates on that orbit are equal by invariance. Their sum is one. To see this, each unit permutation preserves the coordinate sum, so a circuit of these permutations scales the sum by the same scalar by which it acts on the constant vector. That scalar is one. Consequently \(1/\varphi(N)\in\mathbb Z[1/D]\), and every prime dividing \(\varphi(N)\) divides \(D\). In particular
\[
                      M=D^{\lceil\log_2 N\rceil}
\]
is a positive integer multiple of \(\varphi(N)\). Its binary length is \(O(1+\log N\sum_i\log(2d_i))\) for the written denominators \(d_i\). It is obtained by integer products and powering, without factoring any denominator or evaluating a circuit gate on \(V\). An explicit expanded linear combination for \(E\) would need at least \(\varphi(N)\) distinct unit permutations, since its action on the delta vector must reach all regular coordinates. The denominator readout applies even when the circuit avoids that expansion.

There is a separate readout when the promised circuit output is the canonical unnormalized sum \(\sum_{u\in U_N}P_u\). Replace every permutation input by \(1\) and evaluate the augmented scalar circuit modulo a known prime \(q>\max(N,D)\). Uniform sampling in a dyadic interval above \(\max(N,D)\), deterministic primality tests and the prime number theorem give expected polynomial bit work in \(\log N+\log D\) to find \(q\). The literal denominators are invertible modulo \(q\) and the least output representative is exactly \(\varphi(N)\). The modular evaluation pays only polynomial work in the written circuit size and \(\log N\), including for circuits with large exact intermediate integers. The same evaluation can use the composite modulus \(D(N+1)+1\), since it is coprime to every denominator and exceeds \(\varphi(N)\).

A written multiple \(M\) of the unit-group exponent of \(N\) suffices for complete factorization in expected polynomial bit work in \(\log M+\log N\). For an odd residual divisor with at least two distinct prime factors, take a uniform unit, raise it to the odd part of \(M\), and square repeatedly while testing the gcd of each value minus one with the residual divisor. The local element orders after the first powering are powers of two and are independent at distinct prime powers by CRT. For a uniform element of a cyclic \(2\)-group of order at least two, each possible 2-adic order exponent has probability at most \(1/2\). For the local orders at any two distinct prime powers, they therefore differ with probability at least \(1/2\), and some test yields a proper divisor. Gcd rejection samples units in polynomial expected time and may itself yield a split. The original \(M\) is still a multiple of the exponent of each residual divisor by surjectivity of unit reduction. Exact perfect-power tests and deterministic primality verification handle the leaves, and there are \(O(\log N)\) splittings. This is the usual supplied-order-multiple reduction. [Bach–Miller–Shallit, §2, Theorem 3](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=3)

Conversely, a written exponent multiple \(M\) and a generating list \(u_1,\ldots,u_t\) give a short normalized projector circuit. For each \(i\) use \(M^{-1}\sum_{a=0}^{M-1}P_{u_i}^a\), represented by binary doubling of geometric sums. Each needs \(O(\log M)\) gates, maintaining the power and the partial sum together. As the units commute, the product of these cyclic averages is the full average on \(U_N\). The factorization of \(N\) supplies \(M=\varphi(N)\) directly, with no need to factor \(p-1\) at any prime divisor \(p\) of \(N\). The random-list guarantee in the torsion note gives the generating list with high probability.

## Cost boundary

The input to the readout is a promised exact circuit, with scalar divisions occurring only through written rational constants. The argument does not apply to arbitrary matrix inverses, circuits given only over a finite field, an unknown normalization of the sum, or a scalar invariant-count formula. The geometric-sum construction with a supplied \(M\) does not construct a circuit from unfactored \(N\) alone. Formula (1) describes the character decomposition without obtaining its conductor-indexed multiplicities.

The generic group-structure construction of Sutherland, Corollary 3, supplies a Monte Carlo basis algorithm with \(O(|U_N|^{1/2})\) group operations after instantiation on \(U_N\). The known unit sampling and modular multiplication implement its group interface, but its stated guarantee at \(|U_N|=\varphi(N)\) does not certify \(L_N[1/4,O(1)]\). This use of the upper bound gives no obstruction to a method using the arithmetic of the particular modulus. [Sutherland, Proposition 4 and Corollary 3](https://arxiv.org/pdf/0809.3413#page=18)
