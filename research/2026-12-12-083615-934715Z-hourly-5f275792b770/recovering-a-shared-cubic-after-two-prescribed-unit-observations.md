# Recovering a shared cubic after two prescribed unit observations

Let \(N>1\) be odd. Draw \(A,B\bmod N\) independently uniformly, and put \(f(x)=x^3+Ax+B\). Each observation uses a fresh uniform address \(t\bmod N\) and two fresh uniform units \(U,V\). At every \(p^e\parallel N\), the output is \(f(t)U^2\bmod p^e\) when \(p\nmid f(t)\) and \(V\bmod p^e\) otherwise. One gcd and CRT perform the update without factoring \(N\). For any two prescribed output units we give an exact expected-polynomial-bit sampler of the entire conditional experiment, including both hidden addresses. Requiring those addresses to coincide changes the operation: the conditional cubic at one prescribed common address supplies a verified split with constant probability on every odd modulus having at least two distinct prime divisors.

For an arbitrary number of prescribed outputs, an elliptic trace calculation also prices the conditional law of the cubic coefficients after integrating out the addresses. The distinction matters when the number of observations exceeds the number of free coefficients. Throughout, \(\chi_p\) denotes the quadratic character over \(\mathbb F_p\), zero at zero, and \(L=\lceil\log_2(N+1)\rceil\). Write \(\operatorname{supp}_N(z)=\gcd(z^L,N)\), which collects every full \(p^e\parallel N\) for which \(p\mid z\). Compute the power modulo \(N\).

## Reversing one observation

Fix an address \(t\) and a desired unit \(r\). Before the observation, \(z=f(t)\) is uniform and independent of \(A\). Draw \(A,z_0\bmod N\) uniformly and draw a uniform unit \(U\). Put \(G=\operatorname{supp}_N(z_0)\) and reconstruct
\[
 z=z_0\bmod G,\qquad z=rU^{-2}\bmod N/G,\qquad
 B=z-t^3-At\bmod N.                                           \tag{1}
\]
Set \(V=r\bmod G\) and fill \(V\bmod N/G\) with an independent uniform unit. Moduli one are omitted. For a free address, first draw \(t\) uniformly.

Indeed at each prime power, the two original branches \(p\mid z\) and \(p\nmid z\) both give a uniform output after averaging \(z,U,V\) within the branch. Conditioning on \(r\) preserves their probabilities, independently across primes. In the zero branch \(z\) remains uniform among multiples of \(p\). In the other branch the conditional pair is exactly uniform \(U\) and \(z=rU^{-2}\); \(V\) stays uniform. Equation (1) gives the actual joint posterior and uses no supplied square root of a written unit. It also gives the law of a single field value \(z\) under one observation when the intercept and slope will be chosen later.

## Finding the address collisions for two observations

Write \(r,r'\) for the two targets, \(t,t'=t+\Delta\) for the two addresses, and \(s_p=\chi_p(rr')\). Given \(t,t'\), average over \(A,B\). At a prime where \(\Delta\) is a unit the two field values are independent uniform, by the invertible affine map \((A,B)\mapsto(f(t),f(t'))\). The two outputs are therefore independent uniform units there. At a prime where \(p\mid\Delta\), the two field values agree. Their common zero has probability \(1/p\) and independent uniform replacements. A nonzero value produces two independent uniform elements of its sign coset. Relative to two independent uniform units, the likelihood of the prescribed pair on this branch is
\[
                1+(1-1/p)s_p.                                 \tag{2}
\]
This likelihood applies to the full outputs modulo \(p^e\). Square scrambling is uniform within the entire unit sign coset and erases the higher digits of each field value separately.

The conditional probability \(q_p\) of an address collision \(p\mid\Delta\) is consequently
\[
 q_p=\frac{p+(p-1)s_p}{p^2+(p-1)s_p}
   =\begin{cases}(2p-1)/(p^2+p-1),&s_p=+1,\\
                  1/(p^2-p+1),&s_p=-1 .
     \end{cases}                                                \tag{3}
\]
All these flags are independent in the posterior. Given them, \(\Delta\bmod p^e\) is uniform among the multiples of \(p\) on a collision and uniform among the units otherwise. The first address \(t\) is uniform independently of the flags and of \(\Delta\).

The flags can be generated exactly at small expected cost. Draw two independent uniform residues \(D_1,D_2\bmod N\) and factor only \(H=\gcd(D_1D_2,N)\) by trial division. A prime is proposed with probability \(q_p^*=1-(1-1/p)^2\), independently across primes. Both cases of (3) satisfy \(q_p\le q_p^*\). For each listed prime compute \(s_p\) by modular powering and retain it with probability \(q_p/q_p^*\), independently. The number of trial divisors used to factor \(H\) is at most \(1+\sum_{p\mid H}p\) apart from the \(O(L)\) exact divisions removing powers. For example, stop trial division when the remaining cofactor is one or when the trial divisor exceeds its square root. Its expectation is at most \(1+\sum_{p\mid N}p q_p^*\le1+2\omega(N)\). All rational coins have polynomial bit length. This accounting permits an expensive trial division on an infrequent draw.

At each retained prime extract \(p^e\parallel N\) by division and draw a uniform multiple of \(p\bmod p^e\). On the complementary modulus \(C\) draw a uniform unit. CRT gives the desired \(\Delta\), after which one draws \(t\) and sets \(t'=t+\Delta\). The complement may contain unknown primes because they all have unit differences. Unit draws have expected polynomial cost by \(N/\varphi(N)\le1+\omega(N)\).

## Recovering the cubic and both witnesses

On \(C\), reverse the two field values \(z,z'\) independently by (1), retaining their scramblers; the independently sampled slopes in the one-observation description are unnecessary. Choose the shared coefficients by interpolation,
\[
 A=(z'-z)\Delta^{-1}-(t^2+tt'+t'^2),\qquad B=z-t^3-At\pmod C. \tag{4}
\]
This is the inverse affine bijection on the whole ring \(\mathbb Z/C\mathbb Z\). It therefore retains the joint distribution of both observed values, including any locally nonunit \(z\) or \(z'\).

At a retained \(p^e\), first choose \(c=f(t)\bmod p=f(t')\bmod p\). If the two prescribed signs differ, take \(c=0\). If they agree, take \(c=0\) with probability \(1/(2p-1)\), and otherwise draw \(c\) uniformly with the required nonzero field sign. These weights follow directly from (2): the relative likelihood given \(c\) is one at zero, four at a matching nonzero sign, and zero at any other nonzero sign. Draw \(A\bmod p^e\) uniformly, then \(B\bmod p^e\) uniformly subject to \(B=c-t^3-At\bmod p\). Even if \(t,t'\) agree modulo a higher power, the output likelihood given \(A,B\) depends only on \(c\); these are the correct higher digits.

To return the scramblers as well, at a zero assign the prescribed value to \(V\) and draw \(U\) uniformly. At a nonzero value \(z_i=f(t_i)\bmod p^e\), draw \(U_i\) uniformly among the two roots of \(r_i/z_i\), and \(V_i\) uniformly on units. With the retained prime known, a nonresidue search and Tonelli–Shanks followed by Hensel lifting produce the two roots in expected polynomial bit cost. Use fresh independent random choices for the two observations. Applying CRT to (4) and these known prime powers gives the complete posterior over \(A,B,t,t',U,V,U',V'\). All written inputs pair with positive conditional mass, since a simultaneous zero on each affected field has positive prior probability. The supplier needs expected polynomial work in \(L\), even when \(N\) contains repeated prime factors.

## Conditioning on a common address

Fix an address \(t\) and force \(t'=t\). The posterior local branch for \(c\) is the one above at every prime. Given the factorization, this law is therefore sampled by the same known-prime routine. Conversely, assume that a procedure returns just \(f(t)\), or coefficients determining it, from this conditional law on prescribed outputs. Take \(r=1\) and a uniform unit \(r'\). Its Legendre signs are independent fair bits at the distinct primes. If there are at least two distinct primes, the probability of seeing both signs is \(1-2^{1-\omega(N)}\ge1/2\). Every negative prime divides \(f(t)\). At a positive prime \(p\), the conditional probability of \(p\nmid f(t)\) is \(1-1/(2p-1)\ge4/5\). Thus \(\gcd(f(t),N)\) is proper with probability at least \(2/5\), without knowing the sign pattern. Verification and recursion recover all prime powers; a pure prime power can be recognized by integer roots and primality tests. The argument works even with mean cost promised over this random \(r'\) at each supplied modulus. In the free-address construction the same conditioned residue law is needed only on the listed collision primes from (3).

## Many observations with the address values integrated out

Keep the same two free cubic coefficients. For any written \(m\ge1\), prescribe \(m\) unit outputs \(r_i\) at independent free addresses. There is a polynomial expected bit algorithm in \(m,L\) to draw the conditional **coefficients** \(A,B\). At a prime \(p\), relative to a uniform coefficient pair, its unnormalized local weight is
\[
 W_p(A,B)=\prod_{i=1}^{m}\left(1+\chi_p(r_i)\frac{S_p(f)}p\right),
 \qquad S_p(f)=\sum_{x\bmod p}\chi_p(f(x)).                    \tag{5}
\]
This follows by averaging each independent address and its scramblers. All higher coefficient digits stay uniform conditional on their first digits. For small primes \(p\le U_0\), where \(U_0\) is the least power of two above \((100m(L+1))^2\), trial-divide \(N\), enumerate the \(p^2\) local coefficient pairs, and sample their rational weights exactly. One positive pair always exists, since \(f(x)=x^3\) has \(S_p=0\). Even direct enumeration of the character sums here costs polynomial work in \(m,L\).

For the rough complementary modulus, propose a uniform pair \(A,B\). For each dyadic band \(P<p\le2P\), \(P\ge U_0\), use rational \(d=2\cdot2^{-\lfloor(\log_2 P)/2\rfloor}\), so \(2/\sqrt p\le d\le 3/\sqrt P\). By Hasse and the singular cubic formulas, the product \(W\) of (5) over all primes in the band lies between \((1-d)^{mL}\) and \(E=(1+d)^{mL}\). The rejection probability \(1-W/E\) is at most \(2mLd\). Open the band with probability \(2mLd<1\), and only on opening list its prime divisors by deterministic block products and polynomial multipoint evaluation through \(2P\), at cost \(O(\sqrt P\,\operatorname{poly}(L))\). For each listed prime the trace is computed by Schoof or the singular formula. On opening reject with probability \((1-W/E)/(2mLd)\). Independent bands accept the full proposal with probability \(\prod W/\prod E\). The probability of any rejection is at most \(2mL\sum d<1/2\), using the geometric sum over the dyadic sizes and the chosen \(U_0\). Each possible band opening costs polynomial expected work, and there are \(O(L)\) bands. Repeat after rejection. All exponents and rational bit lengths are polynomial in \(m,L\). CRT combines this draw with the small components. The construction adapts the archived elliptic product coin to a posterior over curve coefficients. [Square-class marginals of three consecutive residues](https://github.com/sashakolpakov/wimmelbilder/blob/c60326839cbfc91fe2156cf0c80143a42c7245b2/research/2026-12-09-193004-566300Z-hourly-df4a8118fb0d/square-class-marginals-of-three-consecutive-residues.md)

For the resulting posterior curve one can draw any number of new forward observations. Recovering all the past addresses would additionally require their conditional laws at this curve. At a given prime this is a weighted incidence problem on \(y^2=r_i f(t_i)\), including the zero branch with weight one. Equations (3) and (4) bypass that calculation for two free addresses by sampling the addresses and the curve jointly. For three or more distinct addresses, prescribing the cubic values generally imposes more than two affine conditions on \(A,B\).

## Finite verification

The finite check compared 413,622 curve and address configurations at moduli \(9,15,25,35,45\), with forward probabilities obtained by enumerating both unit scramblers. It verified the single reverse construction, collision probabilities, local interpolation weights and probability of a proper gcd on the mixed-sign semiprime fixtures. At \(N=35,r=1,r'=2\), the posterior collision probabilities at 5 and 7 were \(1/21\) and \(13/55\). With a prescribed common address, the probability of a proper gcd was exactly \(12/13\). The computations used integer and rational arithmetic.

The free-address posterior and its comparison with the common-address factor test developed from the project's question about which elliptic correlations survive when a physical address is retained. The curve-marginal construction addresses the separate case in which only the coefficients and future observations are requested.
