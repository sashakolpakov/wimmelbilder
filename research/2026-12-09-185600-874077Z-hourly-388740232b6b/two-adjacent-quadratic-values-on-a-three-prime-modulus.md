# Two adjacent quadratic values on a three-prime modulus

Let \(n=p_1p_2p_3\) be the product of three distinct odd primes. At coincident reference lines, draw a line with weight equal to its intersection depth with the reference, then draw a uniform primitive generator \(z\). Take a binary quadratic \(Q\) with \(A=Q(v_0)\) a unit and discriminant a nonzero square modulo each prime. One may fix \(v_0=(1,0)\) and \(Q(z)=z_1^2-z_2^2\). Write \(X=Q(z)/A\bmod n\). For every unit \(y\) with Jacobi symbol \(+1\), a sampler of one scalar multiple of \(X\) **conditioned to lie at either of two adjacent values** decides whether \(y\) is a square modulo \(n\), with constant error and constant expected calls. The multiplier and interval are chosen from the input and public randomness. The modulus stays fixed.

## What the shifted Jacobi symbol measures

Write \(\chi_p\) for the Legendre symbol extended by zero and \(J=\prod_{p\mid n}\chi_p\). At a single prime the three output categories have masses \(3(p-1)/(4p)\) on the nonzero squares, \((p-1)/(4p)\) on the nonsquares and \(1/p\) on zero. Each category is uniform within its support. Thus the full law \(\mu\) and its conditioning \(\mu_U\) on units have the point masses
\[
 \mu(x)=\frac1n\prod_{p\mid n}(1+\tfrac12\chi_p(x)),\qquad
 \mu_U(x)=\frac1{\varphi(n)}\prod_{p\mid n}(1+\tfrac12\chi_p(x))
 \quad(x\ \text{a unit}).
\]
The CRT makes all three local choices independent. Unit conditioning by gcd rejection accepts with probability \(\varphi(n)/n\ge (2/3)^3\). [Local quadratic law, equation (3)](binary-quadratic-values-on-a-critical-projective-line.md#the-local-value-law)

For every unit \(y\) one has
\[
 \mathbb E_\mu J(X+y)=-\frac1{8n},\qquad
 \mathbb E_{\mu_U}J(X+y)=-J(y)\mu_U(y).
\]
Indeed, over \(\mathbb F_p\), \(\sum_x\chi_p(x+y)=0\) and \(\sum_x\chi_p(x)\chi_p(x+y)=-1\). For the latter identity, on \(x\ne0\) the summand is \(\chi_p(1+y/x)\), which runs over all arguments except \(1\). On removing \(x=0\), the first sum changes to \(-\chi_p(y)\) and the second is unchanged. Multiplying the local means proves both identities. More generally for any law on units invariant under multiplication by squares, on an individual sign class \(s\in\{\pm1\}\) the local shifted mean is \(-(\chi_p(y)+s)/(p-1)\). Only the class of \(y\) contributes to the product, yielding the same second identity even for dependent signs.

Consequently the unit-filtered means for square and two-negative \(y\) are \(-27/(8\varphi(n))\) and \(-3/(8\varphi(n))\). The factor of nine is visible in their ratio to the mean at \(y=1\). An ordinary empirical mean measures an additive signal of order \(1/\varphi(n)\). The raw signed mean has no dependence on this distinction. Multiplication and inversion of units, integer powers and branches observing only Jacobi symbols of those words also give identical transcripts for either choice of the Jacobi-positive multiplier, by multiplicativity.

There is a further statistic available from ordinary unit samples. Conditional on \(J(X)=+1\), the law is a mixture of uniform squares with weight \(2/3\) and uniform Jacobi-positive units with weight \(1/3\). Both components can be sampled without factoring. Conditional on \(J(X)=-1\), the three single-negative patterns each have mass \(9/28\) and the triple-negative pattern has mass \(1/28\). In particular, for any bounded computable test \(f\), its mean on the all-negative coset can be estimated using
\[
 \mathbb E_{---} f
   =\tfrac92\,\mathbb E_{J=-1,\,\mathrm{Haar}} f
     -\tfrac72\,\mathbb E_{\mu_U\mid J=-1} f .
\]
The conditional native draws here cost a constant expected number of ordinary draws because \(\mu_U(J=-1)=7/16\). This is a bounded signed estimator and requires no all-negative representative.

## The adjacent-value experiment

Choose a uniform unit \(U\) and set \(b=yU^2\bmod n\). Normally let \(v=1\). If \(3\mid n\) and \(y=1\bmod3\), instead choose \(v=2\bmod3\) and \(v=1\bmod n/3\) by CRT. Resample \(U\) until \(b-v\) is a unit, tested by gcd. At every \(p\ge5\), at most \(2/(p-1)\le 1/2\) of the possible \(U\) give equality modulo \(p\). At 3 the prescribed comparator always differs from \(b\). Independence gives acceptance at least \(1/8\), including when \(y=1\).

Put \(a=(b-v)^{-1}\bmod n\). The addresses \(av,ab\) are consecutive, and both are units, so their canonical representatives do not wrap. Request \(aX\) conditional on its belonging to the ordinary two-site interval beginning at \(av\bmod n\). Equivalently, apply the written form \(aQ/A\) to the same generator and condition the resulting scalar. If \(y\) has \(j\) negative local signs, \(j=0\) or \(2\), the point mass at \(b\) is \(3^{3-j}/(8n)\). The conditional probability of seeing the second site is therefore

| Comparator | \(y\) square | \(y\) two-negative |
| --- | ---: | ---: |
| \(v=1\) | \(1/2\) | \(1/10\) |
| \(v=2\bmod3,\ v=1\bmod n/3\) | \(3/4\) | \(1/4\) |

A fixed number of independent conditional draws distinguishes the two columns with success at least \(2/3\) by comparison with the corresponding row midpoint. A length-\(H\) interval containing both addresses suffices at \(O(H)\) expected conditional calls, by retaining only the two distinguished values. Indeed all raw point masses lie between \(1/(8n)\) and \(27/(8n)\), also after multiplication by a unit. For ordinary unconditioned draws, the probability of the two-site event is instead \(\Theta(1/n)\). The probabilities in the table require only a sample from the normalized interval law. No estimate of its normalizing mass or test of the local signs of the returned sample is used.

## An ordinary sampler with three prescribed prime residue classes

Suppose the three primes of \(n\) occur one each in the residue classes \(5,11,23\bmod24\), with no prime values supplied. In that order, write a 1 for a negative Legendre sign. The supplementary laws for \(-1,2\) give sign vectors \(011,110\), respectively. Quadratic reciprocity gives \((-3/p)=(p/3)=-1\) in all three classes, hence the vector \(111\). The first two vectors span the even subspace of \(\mathbb F_2^3\), and the third completes a basis. A table of eight products \((-1)^i2^j(-3)^k\), \(i,j,k\in\{0,1\}\), thus gives a written representative of each labelled sign vector. The labels used here are residue classes modulo 24.

Draw the three signs independently with negative probability \(1/4\), look up their representative \(C\), and draw \(Y\) uniformly modulo \(n\). Return \(CY^2\bmod n\). At each prime, \(Y=0\bmod p\) with probability \(1/p\). Otherwise \(Y^2\) is a uniform nonzero square, independent of \(C\). The local zero events are independent of all three selected signs, so after any subset of them occurs the surviving signs still have the required product law. This includes the event of zero at just one unknown prime without an identification step. The output has exactly the full law \(\mu\), in polynomial expected bit work. Using a uniform unit \(Y\) instead gives \(\mu_U\). This residue-class construction arose in the independent review.
