# Binary quadratic values on a critical projective line

Over \(\mathbb Z/n\), for odd \(n\), fix primitive columns \(v_0,v_1\). Draw a projective line with weight \(\sqrt{D_0D_1}\), \(D_i=\gcd(n,\det(z,v_i))\), then draw a uniform primitive generator \(z\) of that line. The observation is one value \(Q(z)\bmod n\) of a written homogeneous binary quadratic. Its local distributions are independent. On the part of \(n\) where the references differ modulo every prime, an exact polynomial-cost sampler of the full line is available and one can evaluate \(Q\) directly. We treat the remaining component, where the two references have common reductions. [Critical line law and local counts](two-reference-fractional-tilts-of-cyclic-ideal-depths.md) · [Primitive generators and linear observations](linear-observations-of-critical-two-reference-ideal-depths.md)

Suppose \(A=Q(v_0)\) is a unit on this component. Where the discriminant vanishes modulo each prime there is an exact sampler on **any odd modulus**, with no factor count or radical. Where the discriminant is a unit, there is an exact sampler given the squarefree radical if, at each common depth \(t\), at most two prime bases have that depth. This includes every \(n=(pq)^a\) for distinct unknown odd primes, with no additional input. The expected bit cost is polynomial in the written data. The quadratic may be split at some regular primes and anisotropic at others.

## The local value law

Complete \(v_0\) to a basis \((v_0,e_2)\) of determinant one using Bezout. Write \(q(s)=Q(sv_0+e_2)=As^2+Bs+C\), \(\Delta=B^2-4AC\). At \(p^a\parallel n\) on the common component let \(1\le t=\min(a,v_p(\det(v_0,v_1)))\le a\). Lines outside the common reduction have weight one and total weight \(p^a\). Conditional on this event a primitive generator is \(u(sv_0+e_2)\), with \(s\) uniform modulo \(p^a\) and \(u\) an independent uniform unit. On every line reducing to the common reference, \(Q\) takes unit values with the square class of \(A\). Unit scaling of the generator makes it uniform on that entire local class, since at odd \(p\) a unit is a square modulo \(p^a\) exactly when its reduction is a square modulo \(p\).

Let \(c_p\) be the probability of the outside event and set \(v=p^{-1/2}\). The depth table gives
\[
 c_p^{-1}=
 \begin{cases}
 t+1-(t-1)/p,&a=t,\\
 (t+1)(1-v^2)+2(v+v^2-v^{a-t+1}),&a>t.
 \end{cases}                                                     \tag{1}
\]
For \(a=t\) both endpoint depths contribute one after division by \(p^a\), and each interior depth contributes \(1-1/p\). For \(a>t\) the total on the common depth categories is \((t+1)(1-1/p)\). Each of the two arms contributes \((1-v^2)\sum_{s=1}^{a-t-1}v^s+v^{a-t}=v+v^2-v^{a-t+1}\). In particular
\[
       1-v^2 \ \le\ c_p^{-1}/(t+1)\ \le\ 1+2v.                 \tag{2}
\]

If \(p\nmid\Delta\), put \(\chi=(\Delta/p)\). There are \(1+\chi\) roots of \(q\) modulo \(p\), and
\(\sum_s(q(s)/A\mid p)=-1\), using the Legendre symbol extended by zero. Indeed completion of the square reduces the sum to that of \((s^2-d\mid p)\) with \(d\ne0\). The equation \(s^2-y^2=d\) has \(p-1\) solutions by its factorization. On each root class \(s=s_0\bmod p\), the map \(s\mapsto q(s)\) takes the \(p^{a-1}\) lifts bijectively to the multiples of \(p\) modulo \(p^a\). Its derivative is a unit, so each solution for a specified multiple lifts uniquely one digit at a time. Multiplication by \(u^2\) preserves the resulting uniform measure on the multiples. The three probabilities, in order of positive and negative unit square class relative to \(A\), then multiples of \(p\), are
\[
   1-\frac{c_p}{2}\left(1+\frac{2+\chi}{p}\right),\qquad
   \frac{c_p}{2}\left(1-\frac{\chi}{p}\right),\qquad
   \frac{c_p(1+\chi)}{p}.                                      \tag{3}
\]
Within each category of positive mass the value is uniform. At a supplied prime these probabilities admit polynomial-cost absolute enclosures from (1).

If \(p\mid\Delta\), the quadratic \(q(s)/A\) modulo \(p\) is a squared linear polynomial. With probability \(c_p/p\) draw \(s\) uniformly in its single root class \(s=-B/(2A)\bmod p\), draw an independent uniform unit \(u\), and return \(u^2q(s)\bmod p^a\). Otherwise return \(A\) times a uniform square unit. This uses direct evaluation on the root class and includes every higher discriminant valuation.

## Producing the exceptional components

The whole prime-power support of an integer \(x\) in \(n\) is \(\gcd(n,\gcd(n,x)^L)\), where \(L=\lceil\log_2(2n)\rceil\). Thus the common component and its two discriminant components are computable without factoring. On the part where \(p\mid\Delta\), a uniform residue exposes each prime independently in its gcd with probability \(1/p\). Trial-factor this gcd and recover the full power in the modulus at each exposed prime. The number of trial divisions is bounded, up to bit factors, by one plus the sum of the prime bases in the gcd, so its expectation is polynomial in \(L\). At each exposed prime retain it with probability \(c_p\). Fill its root class by the preceding formula. On the complementary component use one uniform unit squared and multiply by \(A\). CRT gives the entire value, for arbitrarily many prime powers and arbitrary reference overlap.

For \(p\nmid\Delta\), use a reference unit value with probability \(r_t=1-1/[2(t+1)]\) on the positive class and probability \(1-r_t\) on the negative class, uniform within each. Write \(g=1/(t+1)\). The ratio of the actual negative probability to its reference mass is at least \((1-v^2)/(1+2v)\ge1-3v\) by (2). The actual positive probability is at least
\[
            1-\frac g2\frac{1+3/p}{1-1/p}
              =r_t-\frac g2\frac4{p-1}\ \ge\ (1-2/p)r_t,
\]
since \(g/(2r_t)\le1/3\) and \(p\ge3\). Thus (3) contains the reference law with coefficient \(1-\eta_p\), where \(\eta_p=\min(1,3/\sqrt p)\). With probability \(\eta_p\), draw from the remaining three category masses after subtracting this part and dividing by \(\eta_p\). At a supplied prime this costs polynomial expected bit work by (1), (3) and lazy absolute comparisons with uniform random bits. Unit classes admit direct rejection using the Legendre symbol, and the multiples of \(p\) admit direct uniform sampling. For \(a=t\) one has \(c_p\ge g\), giving a negative ratio at least \(1-1/p\). One may then take \(\eta_p=2/p\).

The independent \(\eta_p\)-flags cost polynomial expected work. In each dyadic range \(P<p\le2P\) open with probability \(\min(1,4L/2^{\lfloor(\log_2 P)/2\rfloor})\). This dominates the chance of any flag by the union bound and is \(O(\min(1,L/\sqrt P))\). On opening, a Pollard–Strassen range search lists every base there in \(O((1+\sqrt P)\operatorname{poly}(L))\) bit work. Thin to the actual nonempty probability divided by the opening probability. On success sample the independent flags conditional on nonemptiness, using the positive probabilities for the first selected prime followed by fresh flags. A nonzero conditional normalizer is at least \(1/n\). Summing over \(O(L)\) ranges proves the cost. This procedure need only visit the regular common component. Uniform global units are sampled by gcd rejection, with inverse acceptance at most \(1+L\). [Prime-range operations and conditional independent flags](exact-selection-of-prime-divisors-from-interval-occupancy-coins.md)

## Drawing the reference signs without a labelled prime split

Consider an unflagged block on which \(t\) is constant, with exactly two prime bases and known radical \(R=pq\). Put \(r=r_t\). With probability \(2r-1\) square a uniform unit of the block. With respective probabilities \(2(1-r)^2\) and \(2r(1-r)\), take a uniform unit of Jacobi sign \(+1\) and \(-1\), computed modulo \(R\). Multiply the output by \(A\). Each sign restriction accepts with probability one half. The four local sign patterns have probabilities \(r^2,r(1-r),r(1-r),(1-r)^2\) in the order \(++,+-,-+,--\). Conditional on a pattern the local units are uniform and independent. This proves the desired law on the unflagged block, including its higher digits. With one unflagged prime base the radical supplies that prime, so draw the reference sign and a unit in its class directly. At \(a=t=1\) the three mixture weights are \(1/2,1/8,3/8\).

Given a squarefree radical \(R\), stratify the bases by their depth \(t\) through gcd and exact division. Set \(d=\gcd(n,\det(v_0,v_1))\). Successive passes record \(\gcd(R,d)\), then divide \(d\) by that gcd. Pass \(j\) records the bases of depth at least \(j\). Quotients of consecutive records give the radicals for exact \(t\), and taking whole supports gives their moduli in \(n\). The same procedure with \(n\) in place of \(d\) separates unequal ambient exponents if desired. Remove the flagged powers before drawing the unflagged units. In a stratum promised to contain at most two bases, a primality test on its radical distinguishes the singleton case. For \(n=(pq)^a\), the maximal integral perfect-power root of \(n\) is \(pq\), taking the exponent one when necessary. Hence the radical is obtained by integer root tests.

There is a further factor-free input check with two common bases and no supplied radical. Write \(n=p^a q^b\) and \(d=p^t q^u\), with both depths positive. If \(t/a\ne u/b\), enumerate \(1\le i,j\le L\), form \(G=\gcd(d^j,n^i)\), and test the quotients \(d^j/G,n^i/G\). At \(jt=ia\) exactly one nontrivial quotient is a pure power of \(q\), yielding its base by a prime-power test. The enumeration costs polynomial bit work. If the valuation pairs are proportional, gcd, products, exact quotients and integral perfect roots of these two inputs preserve proportionality. This split test can therefore leave a common composite base with unequal exponents. A supplied squarefree radical still handles it.

## A factor-revealing case and a limit of the sign mixture

On a common component \(H\) where \(Q(v_0)\) vanishes modulo every base, suppose the coefficients of \(Q\) do not all vanish modulo any such base. Independent draws of \(Q(z)\) then suffice to factor \(H\) by gcds on the same modulus. Every common-reduction line gives zero modulo \(p\). Outside that reduction the affine polynomial \(q(s)\) is a nonzero constant or a nonzero linear polynomial modulo \(p\), so the output is nonzero modulo \(p\) with probability at least \(c_p(1-1/p)\). By (2), \(c_p^{-1}\le (t+1)(1+2/\sqrt p)\ll L\). Also \(c_p^{-1}\ge1+1/3\), since the positive-depth lines contribute at least \(1/3\) in units of \(p^a\) (the central category at \(t<a\), or the endpoint at \(t=a\)). Thus the inclusion probability of each base in \(\gcd(H,Q(z))\) is at least \(1/4\), and its exclusion probability is \(\Omega(1/L)\). Prime decisions are independent. Refining \(H\) by the whole supports of these gcds and testing for prime-power blocks factors it in \(O(L\log(2L))\) expected draws, by the pair-separation union bound. [Prime-power refinement from common-line observations](linear-observations-of-critical-two-reference-ideal-depths.md#factoring-the-visible-overlap)

The three-way sign construction has a specific boundary. On a coincident squarefree block of three bases with \(\Delta\) split and nonzero at all of them, (3) shows that conditional on unit output the three signs relative to \(A\) are independent, each positive with probability \(3/4\). Any mixture of square units and uniform units of either Jacobi sign gives mean zero to the statistic \(\mathbf1_{\text{three negative}}-\frac13\mathbf1_{\text{one negative}}\). The true mean is \(-1/8\), and the statistic has range length \(4/3\), giving total variation distance at least \(3/32\) for this class of proposals.

The two-base sign mixture arose independently in discussions of scalar quadratic values and partially masked pairs. The norm-form discussion independently derived the coincident-reference difference-of-squares law on \((pq)^a\) and a factor readout for its joint observation with a coordinate.
