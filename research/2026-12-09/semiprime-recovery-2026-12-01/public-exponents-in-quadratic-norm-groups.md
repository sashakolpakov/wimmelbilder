# A public exponent test and the inputs it covers

Let \(N=pq\) with distinct odd primes. This is a classical \(p-1\) or \(p+1\) method with a public choice of exponent and an exact success calculation. The [earlier mixed-unit test](cyclotomic-products-and-mixed-unit-residues.md) used a particular unit with different local 2-orders. The [earlier Blum group test](reciprocal-norm-incidence-continuation-2026-12-04/proofs/blum-common-divisor-input-regimes-and-paid-prefix.md) used the common odd part of \(p+1,q+1\). Here the draw is uniform on both local norm-one groups, including the identity. [Williams, A \(p+1\) method of factoring](https://doi.org/10.1090/S0025-5718-1982-0658227-7)

One motivation is the constant-polynomial case of the half-product. On Blum inputs put \(h=(p-1)(q-1)/2\). At an inert input prime \(\ell\), a quadratic unit \(u\) of rational norm \(1\) or \(-1\) satisfies \(u^{2(\ell+1)}=1\). The identity \(N+1-h=(p+1)(q+1)/2\) gives \(u^h=u^{N+1}\) there. At a split input prime \(u^h=1\), componentwise. For both-inert inputs, the full local evaluation of this particular half-product is thus available by binary powering. Unrestricted norm-one elements modulo \(N\) give a larger source for testing public exponents.

## A pointwise sufficient condition

Handle factors two and three by gcd. Choose public positive integers \(B,K,J\), put \(b=\lceil\log_2(N+1)\rceil\), and form the odd integer
\[
 M=\operatorname{oddpart}\left(B!\prod_{k=1}^{K}(N^{2k}-1)\right)^b .
\]
For \(\ell\in\{p,q\}\), \(\varepsilon\in\{-1,1\}\), put \(s=\ell-\varepsilon\) and \(O=\operatorname{oddpart}(s)\). If at least one of the four choices satisfies
\[
                         O/\gcd(O,M)\le J,                          \tag{1}
\]
one trial succeeds with probability at least \((4/5)^6/4\). No knowledge of the choice is used. Since \(\ell^{2k}\equiv1\bmod O\), a prime \(r\mid O\) is covered to its full multiplicity if \(r\le B\) or \(r\mid (N/\ell)^{2k}-1\) for some \(k\le K\). These are exactly the covered primes. Removing powers of two preserves the gcd with \(O\). The final power \(b\) pays for their full multiplicities.

Draw \(d,x,y\) independently uniformly modulo \(N\). Test the gcds of \(d\) and \(x^2-dy^2\) with \(N\), return a proper factor when possible, and restart if either gcd is all of \(N\). In \(A=(\mathbf Z/N)[T]/(T^2-d)\), take \(z=x+yT\), \(\bar z=x-yT\) and \(u=z/\bar z\). Compute \(v=u^M\). For each \(j=1,\ldots,J\), start with \(v^j\) and square successively, testing the gcd of \(N\) with the norm of \(v^{j2^i}-1\) for \(i=0,\ldots,b\). Use independent trials and return only verified proper divisors.

Conditional on legal \(d,z\), meaning \(d\) fixed with unit discriminant and a uniform \(z\) in the unit group, \(u\) is independent and uniform at the two primes in the cyclic norm-one groups of orders \(\ell-(d/\ell)\). Indeed \(z\mapsto z/\bar z\) maps the quadratic field's multiplicative group onto its norm-one subgroup. In the split algebra it is \((z_1,z_2)\mapsto(z_1/z_2,z_2/z_1)\). The local norm of \(w-1\) vanishes exactly at \(w=1\) in either group. In the split group this follows from \((t-1)(t^{-1}-1)=-(t-1)^2/t\).

Fix a choice witnessing (1). Conditional on \(d\) a unit, its sign at \(\ell\) matches \(\varepsilon\) with probability \(1/2\). Write \(s=2^a O\), take the tested \(j=O/\gcd(O,M)\), and \(i=a-1\). The gcd of \(Mj2^i\) with \(s\) is exactly \(s/2\). Uniformity gives identity at that prime with probability \(1/2\), independently of the other identity test. Thus exactly one prime gives identity with probability \(1/2\). Earlier successful tests only help. Since \(p,q\ge5\), the probability of unit \(d\) is at least \((4/5)^2\), and the probability of unit \(z\) given \(d\) is at least \((4/5)^4\). This proves the claimed unconditional success per trial on the covered inputs.

Writing \(M\) costs polynomial work in \(B,K,\log N\), since its bit length is \(O(b(B\log(2B)+K(K+1)\log N))\). The sweep uses \(O(\log M+Jb)\) quadratic-ring operations with gcds of polynomial-size integers. For \(B,K,J\le\exp(CQ_N)\) this proves expected \(\exp(O_C(Q_N))\) classical bit work whenever (1) holds.

## What the test covers on balanced inputs

For a fixed \(C\), let \(Y=\sqrt X\) and take both primes in \([Y,\sqrt2Y]\), distinct, with equal weight on the possible pairs. Uniformly for \(B,K,J\le\exp(CQ_{2X})\), outside a fraction \(\exp(-\Omega(\sqrt{\log X}))\) of those inputs, **all four** numbers \(p\pm1,q\pm1\) have a prime divisor larger than \(R=\exp(\sqrt{\log X})\) that divides neither \(M\) nor any tested \(j\). The assertion is asymptotic for sufficiently large \(X\) depending on \(C\).

First, few integers below \(2Y+1\) are \(R\)-smooth. Rankin's bound with \(\sigma=1-1/\log R\) gives
\[
 \Psi(2Y+1,R)\le(2Y+1)^\sigma
                      \prod_{r\le R,\ r\ {\rm prime}}(1-r^{-\sigma})^{-1}
       \le Y\exp(-\Omega(\sqrt{\log X})).
\]
The product is \((\log R)^{O(1)}\), since \(r^{-\sigma}\le e/r\), the higher powers are summable for \(\sigma\ge3/4\), and the sum of reciprocal primes is \(O(\log\log R)\). Dividing the shifted count by the number of primes in the interval, of order \(Y/\log Y\), retains the displayed exponential decay.

For a fixed surviving \(p\) and sign, choose one \(r>R\) dividing \(p-\varepsilon\). If \(r\mid M\), then \(q^{2k}\equiv1\bmod r\) for some \(k\le K\). There are at most \(K(K+1)\) such residue classes modulo \(r\). Their total number of integer representatives in the interval is \(O(K(K+1)(Y/r+1))\), so the fraction of allowed \(q\)'s is \(\exp(-\Omega(\sqrt{\log X}))\). One can use the largest permitted \(K\) to cover every smaller adaptive choice. Interchange \(p,q\) and take the union over four signs.

On any remaining input and for either sampled local sign, choose its uncovered prime \(r\). Identity at that component at some tested exponent requires that the \(r\)-primary component of its uniform element already be the identity. This costs probability at most \(1/r\) for the whole sweep. The raw gcd exits have probability \(O(1/p+1/q)\) by counting \(d=0\) and zeros of its quadratic norm locally. Thus the specified worker, even with \(\exp(O(Q_{2X}))\) fresh trials, has balanced-input averaged success \(\exp(-\Omega(\sqrt{\log X}))\). This bound assumes the uniform source and the stated exponent family; it does not describe other element choices or factoring algorithms.
