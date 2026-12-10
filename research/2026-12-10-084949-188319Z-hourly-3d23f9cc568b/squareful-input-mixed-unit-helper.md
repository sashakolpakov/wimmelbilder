# A mixed-unit helper for arbitrary odd composite inputs

Ordinary extension, 2026-12-04 UTC. This extends the published semiprime helper lemma to the ACTUAL order of discriminant cN when N can have repeated prime factors. It does not acquire a unit, conductor or principalizer. The new public policy omits the old Jacobi gate and always mixes the one-prime and two-prime branches equally.

## Actual orders and the global-sign obstruction

Let N be odd with at least two distinct prime divisors. A complete factorer first handles primes, even numbers and nontrivial perfect powers by exact polynomial preprocessing; prime-power inputs are not sent to this lemma. Let c be known, positive, squarefree, coprime to N, with D=cN=1 mod8 and nonsquare. Both helper families below guarantee nonsquare D, since c has a prime not dividing N.

Put B=Z[(1+sqrt D)/2] and O=Z[sqrt D]. B is NOT asserted maximal. Since B/2B=F2 x F2, its only unit is1, so every B-unit belongs to Z+2B=O. Conversely an O-unit is a B-unit. Their unit groups and positive norm-one periods coincide. Scalar evaluation sends sqrt D to0, or omega to1/2, modulo odd N.

Let epsilon=x+y sqrt D be the least norm+1 unit greater than1 in O. Then x,y>0; D=1 mod8 implies x odd and4|y. Set

    A=(x-1)/2, B0=(x+1)/2, gcd(A,B0)=1,
    A B0=D(y/2)^2.

For ANALYSIS ONLY write D=d f^2 with d squarefree. The odd f is supported on N. There are complementary squarefree divisors d_- d_+=d and positive integers z_-,z_+ such that

    A=d_- z_-^2, B0=d_+ z_+^2,
    z_- z_+=f y/2.                                  (1)

No step computes any of these hidden quantities.

If x=+1 mod N, then B0=1 mod N. All prime divisors of N occur only in A, hence d_+|c. If d_+=1, then gcd(z_+,f)=1, so (1) gives f|z_-. Thus

    eta=z_+ +(z_-/f)sqrt D

is a unit of the ACTUAL order O, with norm+1 and eta^2=epsilon. It is strictly between1 and epsilon, contradicting minimality. Therefore d_+ is nontrivial and (d_+/p)=+1 for every prime p|N.

If x=-1 mod N, then A=-1 mod N and d_-|c. If d_-=1, then gcd(z_-,f)=1 and f|z_+. Consequently eta=z_-+(z_+/f)sqrt D belongs to O, has norm-1 and squares to epsilon. If the equation Norm eta=-1 is insoluble in O, this is impossible. Therefore d_- is nontrivial and (-d_-/p)=+1 for every prime p|N.

We have proved, without squarefreeness of N,

    [no O-unit of norm -1] and [epsilon has global scalar +/-1 modN]
      => some nontrivial d0|c has d0 or -d0
         quadratic-residue at EVERY prime divisor of N.       (2)

A prime congruent to3 mod4 dividing D excludes norm-1 units by reduction of their norm equation. The divisibility by f above is essential: a half-unit in the maximal order alone would not contradict minimality in B. Global scalar signs make its complementary coordinate coprime to f, which is exactly what supplies that divisibility.

For odd N, a scalar x with x^2=1 mod N and neither global sign yields a proper gcd(x-1,N). At every odd prime power the only square roots of1 are+1 and-1. An odd power of epsilon retains the same nonglobal prime-power signs, as does an overall minus sign. No such conclusion is granted to arbitrary even powers.

## Actual public sampler and its prime law

Put n=ceil(log_2 N), X=(10^6(n+3))^64. Use the published weighted prime sampler: draw ell uniformly in[1,X], check primality, gcd with N and the stated residue, then accept with exact rational probability

    floor(log_2 ell)*ell*(X-ell)/(ceil(log_2 X)*X^2).

There is NO Jacobi(c/N) gate. With equal probability choose:

1. One prime c=N mod8.
2. Independent primes r=3 mod8 and s=3N mod8. Reject r=s; otherwise c=rs.

Factor-prime gcds return a proper factor. Both branches give cN=1 mod8, known squarefree c<=X^2, and gcd(c,N)=1 on continuation. Pair rejections and all failed prime proposals are charged in expected polynomial work.

For any two distinct hidden prime divisors p,q of N, the four characters attached to -1,2,p*,q* are independent. Their products have discriminant at most8pq<=8N. The same pinned-W calculation as in the published helper note therefore applies: conditional on any prescribed odd residue mod8, EACH of the four Legendre vectors ((ell/p),(ell/q)) has probability at least0.24. Every raw prime sampler has acceptance at least a constant/log X. Deleting ALL primes dividing N costs at most (log N)/4 in the logarithmic weight, since the weight is at most1/4; this fits the inherited error50(n+3)X^(31/32) and preserves the conservative0.24 bound. This deletion includes input primes other than the two selected for analysis. The selected p,q are proof parameters, never algorithmic inputs.

The comparison process may reject a would-be factor prime and continue. The actual process agrees until that prime supplies a factor. Thus the conclusions are factor-OR-helper statements, not survival-conditioned laws. Independent Legendre vectors already imply r!=s, so rejecting equal primes cannot reduce that event's probability.

## Uniform constant good mass

The following three analysis cases are exhaustive; the algorithm does not determine the case.

* If N has prime divisors of both residues1 and3 mod4, choose p=1 mod4 and q=3 mod4. On the one-prime branch require (c/p)=-1, an event of probability at least2(0.24). Both c and-c fail at p, and q excludes norm-1 units. Equation(2) forces the fundamental unit scalar to be nonglobal.
* If all prime divisors of N are3 mod4, choose two of them. Require opposite Legendre signs of c on the one-prime branch, again of probability at least2(0.24). Negation flips both signs, so neither c nor-c is a residue at both. An input prime excludes norm-1 units.
* If all prime divisors of N are1 mod4, then N=1 mod4. On the pair branch r,s are both3 mod4. Require their Legendre vectors at two selected input primes to be linearly independent over F2. The six ordered independent pairs have total probability at least6(0.24)^2>1/3. The vectors of r,s,rs are all nonzero and negation changes neither coordinate. Every nontrivial signed helper divisor fails at a selected prime, while a helper prime excludes norm-1 units.

After the fair branch choice, the first two cases have good mass at least0.24, and the third has good mass greater than1/6. Hence uniformly

    Pr(earlier proper factor OR mixed fundamental positive unit of B)>=1/6. (3)

In particular N mod4 is never used to identify two unknown input-prime residues when other primes or repeated exponents may be present.

## Cost and exact composition scope

The numerical bound c<=poly(n), not merely a bit bound, is explicit. If a later worker requires N>64c, its complementary trial-division branch costs at most8sqrt c. All prime tests, weighted rejections, pair restarts, gcds and exact finite randomness are charged by the inherited prime law with its Jacobi gate removed. Removing that gate CHANGES the helper policy; no old distributional incidence is transferred automatically.

Equation(3) composes with a POINTWISE actual order-source incidence/readout lower on every mixed setup. It does not multiply an unrelated marginal event. The separate proper-order sampler, class-period formula, genus count, inverse-ideal compiler and scalar transport must be justified for nonfundamental discriminants before a general-input factorer follows. Epsilon, f, the maximal order and a principalizer remain unacquired.

The published `notes/real-fundamental-unit-mixed-sign-helper-source.md`, hash7a805d53b8f9, owns the squarefree-semiprime lemma and exact W sampler. Its whole text was read in the preceding audit and relevant passages reread here. New content is the actual-order conductor divisibility on a GLOBAL branch and the public mixture for arbitrary odd N with at least two distinct prime divisors. This root derivation is initially pending independent whole review; it is not a complete recursion or improved exponent. No sample, unit experiment, factor call, Lean build or repository edit occurred.
