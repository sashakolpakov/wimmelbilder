# Rational Artin symbols from one or two primes in prescribed progressions

Let \(D\ge1\) be a known integer. Suppose a homomorphism \(\rho:(\mathbb Z/D)^\times\to G\) into an explicitly computable group can be evaluated at known primes exceeding a given bound \(H\ge2\). There is a Las Vegas reduction that evaluates \(\rho(c)\) at any supplied rational integer \(c\) coprime to \(D\). It uses at most two prime evaluations. Its other expected bit cost is polynomial in \(\log(2D),\log H,\log(2+|c|)\). The primes it submits have \(O(\log(2D)+\log H)\) bits. Group multiplication and the prime evaluations are charged at their own cost. When \(D=1\), the value is the identity.

## Generating a representative

Take \(X=\lceil(2HD)^C\rceil\) with a sufficiently large effective absolute constant \(C\). For a unit \(a\bmod D\), a slot is a uniformly chosen integer \(X<n\le2X\) in that progression. The list has at most \(2X/D\) members, and a uniform choice uses an interval of integer indices. Each trial makes a fair choice between two procedures.

1. Take one slot in the progression \(c\bmod D\). Return its prime if it passes deterministic primality testing.
2. Draw a uniform unit \(b\bmod D\) by gcd rejection. Take independent slots in the progressions \(b,cb^{-1}\bmod D\). Return the pair if both entries pass primality testing.

Restart after a failed trial. Each returned product is congruent to \(c\bmod D\). The possibility of a repeated prime in the second procedure respects this identity. Multiply its one or two evaluations in \(G\). Congruence also handles negative \(c\).

Apply Thorner and Zaman's abelian Chebotarev estimate to \(\mathbb Q(\zeta_D)/\mathbb Q\) with the full Galois group as the abelian subgroup. The base is rational and each character conductor is at most \(D\). At both endpoints the relative error is less than a small absolute constant for the above choice of \(C\). In the absence of an exceptional character the number of primes in every reduced progression and band is \(\gg X/(\varphi(D)\log X)\). If an exceptional real character \(\xi\) occurs, the same bound holds in every class with \(\xi(a)=-1\). Indeed the exceptional term there adds an increasing logarithmic integral. Its cumulative size at either endpoint is \(O(X/\log X)\) before division by \(\varphi(D)\). The error from endpoint subtraction can therefore be made smaller than the ordinary band main term. In this rational-base application the exceptional character is nontrivial, since the trivial character has the Riemann zeta function with its possible Euler deletions and has no such near-one real zero. [Thorner and Zaman, Theorem 1.4, p. 1042](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5)

A slot in each of these classes is prime with probability \(\gg1/\log X\). If \(\xi(c)=-1\), the first procedure suffices. If \(\xi(c)=1\), a uniform \(b\) has \(\xi(b)=\xi(cb^{-1})=-1\) with probability one half, after which the two independent slots succeed together with probability \(\gg1/(\log X)^2\). This gives an expected \(O((\log X)^2)\) trials. Uniform unit rejection costs at most \(O(1+\log D)\) draws in expectation, by the Euler product. Neither the decision to restart nor the stopping rule depends on identifying an exceptional character.

## A written abelian number field

Let \(L/\mathbb Q\) be an abelian number field, given with an integral order \(B\) stable under its Galois group and a list of the group actions in the supplied basis. Set \(D=|\operatorname{disc} B|\). At a rational prime \(l\nmid D\) compute the Frobenius action on \(B/lB\) by powering every basis vector to its \(l\)-th power and compare the results to the supplied integral actions. This quotient agrees with the reduction of the maximal order since \(l\) is prime to the index. For such an abelian extension the action is the reduction of its unique Frobenius element at \(l\). Uniqueness also follows from the free transitive action on geometric embeddings at an unramified prime. The comparison and composition of actions have polynomial bit cost in the tables and \(\log l\). [Lenstra and Stevenhagen, Theorem 3](https://pub.math.leidenuniv.nl/~lenstrahw/papers/artin2.pdf#page=9)

The conductor-discriminant formula for the abelian field makes its conductor a divisor of \(D\). Rational Artin reciprocity thus gives a homomorphism on \((\mathbb Z/D)^\times\). Applying the prime representative algorithm evaluates it for an unfactored rational integer prime to \(D\) with expected polynomial bit cost in the input. The field discriminant in this application may contain primes introduced by the choice of order. The eligible inputs are defined using the written \(D\). The output is the product of the local Frobenius elements with their multiplicities.

## Power residue characters of arbitrary cyclotomic ideals

Supply \(m\ge2\), \(O=\mathbb Z[\zeta_m]\), a nonzero integral ideal \(I\) prime to \(m\) by an integer basis, and \(Q=[O:I]\). At a prime \(P\mid I\) the local character \(\chi_P\) on its residue field of order \(q\) has value equal to the lift of \(x^{(q-1)/m}\) to \(\mu_m\). The restriction to rational numerators is the homomorphism
\[
 \rho_I(c)=\prod_{P^e\parallel I}\chi_P(c)^e\qquad ((c,Q)=1).
\]
It depends only on \(c\bmod Q\), since every residue characteristic divides \(Q\). For example, at \(m=8\) and a prime over 3 the field has size 9, and the local restriction to \(\mathbb F_3^\times\) has order two. Every residue degree must be kept in the construction.

Use the deterministic signed Jacobi product algorithm on \(I\). It covers arbitrary numerical \(m\), all multiplicities, and every local residue degree. Its ideal computation uses the full Galois orbit, and its sign is normalized separately at every residue field. [Direct phase recovery, arbitrary-ideal section](/tmp/direct-phase-recovery-for-jacobi-products-at-arbitrary-character-order-discussion.md)

For the proof at each \(P\), fix the additive character of the absolute trace against a primitive root of unity of order equal to its residue characteristic. Define \(g_{i,P}=-\sum_{x\ne0}\chi_P(x)^i\psi_P(x)\) for \(i\ne0\bmod m\) and \(g_{0,P}=1\). In particular these are the positive-exponent convention and the negative Gauss normalization. Use the computable cocycle
\[
 C(i,j)=\prod_{P^e\parallel I}(g_{i,P}g_{j,P}/g_{i+j,P})^e .
\]
It is 1 if either index is 0 modulo \(m\). If both are nonzero and their sum is 0 it is \(Q\rho_I(-1)^i\), where \(\rho_I(-1)=1\) for odd \(m\), and \(\rho_I(-1)=(-1)^{(Q-1)/m}\) for even \(m\). For all other pairs it is the signed Jacobi product. These identities follow by summing the two Gauss factors over fibers of addition. In the inverse-pair case each local unsigned product is \(q\chi_P^i(-1)\).

Take any known prime \(l>m\) prime to \(Q\). Set \(U_t=\prod_{P^e\parallel I}(g_{1,P}^{t}/g_{t,P})^e\). The recursion \(U_1=1\), \(U_{s+t}=U_sU_t C(s,t)\) prices \(U_l\bmod lO\) by a binary addition chain. All indices on Gauss factors are reduced modulo \(m\). In the proof, raising to \(l\) in characteristic \(l\) scales the additive-character argument by \(l\) and raises the multiplicative character to its \(l\)-th power. Since \(l\) is odd, this gives
\[
     g_{1,P}^{l}\equiv \chi_P(l)^{-l}g_{l,P}\pmod l.
\]
The factor \(g_{l,P}\) is a unit modulo \(l\) by the nonzero inverse-pair identity. The congruence descends from the field containing the additive characters to \(O/lO\), since extensions of integral ideals contract in rings of integers. Consequently \(U_l\equiv\rho_I(l)^{-l}\bmod lO\). The \(m\) candidate roots are distinct in this quotient and powering them by \(-l\) permutes them. Comparing their explicit residues recovers \(\rho_I(l)\). [Earlier prime-order cocycle with inverse-character convention](/tmp/jacobi-characters-on-arbitrary-cyclotomic-ideals-discussion.md)

Taking \(D=Q,H=m\) now evaluates \(\rho_I(c)\) in expected bit time polynomial in numerical \(m\), the ideal basis bits and the bits of \(c\). The calculation covers a numerator divisible by primes dividing \(m\) provided it is prime to \(Q\). For an oriented ideal \((N,\zeta_m-u)\) the rational character is the product of the oriented local characters over the full input multiplicities. It is one element of \(\mu_m\). Recovering separate local values, or evaluating a sum of these characters over a numerical interval, requires additional information.
