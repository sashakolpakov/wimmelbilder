# Factoring from unit bits of fixed elliptic central binomials

Fix the integral curve \(E:V^2=U(U-1)(U-36)\) and the rational point
\[
 (x,y,z)=(24,143,17)/145,\qquad P=(36x^2,36xyz).
\]
The triple satisfies \(x^2+y^2=1\) and \(36x^2+z^2=1\). Write \(U([j]P)=A_j/D_j^2\) in lowest terms, \(D_j>0\). We use one sequence of positive integers
\[
 B_H=\frac{D_{H+1}\cdots D_{2H}}{D_1\cdots D_H}\qquad(H\ge1).
\]
For an input composite \(N\), access to the single bit \(\mathbf1_{\gcd(B_H,N)>1}\) at adaptively chosen binary indices suffices for a deterministic verified split. After removing a fixed finite set of primes, the algorithm uses \(O(\log p_*)\) bits of this kind, where \(p_*\) is the least prime divisor of \(N\). Every queried \(H\) is \(O(p_*^2)=O(N)\). Apart from the bit supplier, the work is polynomial in \(\log N\). Primality testing and recursion give a full factorization with polynomially many calls. The size and cost of evaluating the bits are distinct quantities.

## Integrality and local values

Here \(U(P)=(144/145)^2\) has 29-adic valuation \(-2\). The discriminant of the displayed equation is \(16\cdot36^2\cdot35^2\), a unit at 29. Thus \(P\) lies in the kernel of good reduction at 29 and differs from the identity. This kernel is torsion-free by the formal logarithm on \(29\mathbb Z_{29}\). In particular every positive multiple of \(P\) has finite abscissa.

For any prime \(p\), on this integral Weierstrass equation a negative abscissa valuation equals \(-2e\), the ordinate valuation equals \(-3e\), and the parameter \(t=-U/V\) has valuation \(e>0\). These assertions follow by comparing the lowest valuation in the equation. The points with such a parameter of valuation at least \(e\), together with the identity, form the formal subgroup \(E_e\) for every \(e\ge1\). In fact the integral formal group law and inverse preserve \(p^e\mathbb Z_p\). This neighborhood of the identity exists also at primes of bad reduction. Thus the inverse image of \(E_e\) under \(j\mapsto [j]P\) is a subgroup of \(\mathbb Z\). If it has positive generator \(r_e\), the indices with \(v_p(D_j)\ge e\) are exactly the positive multiples of \(r_e\). A subgroup with no positive index contributes zero.

Put \(C(u)=\lfloor2u\rfloor-2\lfloor u\rfloor\in\{0,1\}\). The contribution of level \(e\) to \(v_p(B_H)\) is \(C(H/r_e)\), obtained by subtracting the two interval counts of multiples of \(r_e\). Only finitely many levels occur for the first \(2H\) denominators. Hence \(v_p(B_H)\ge0\) at every prime, proving the claimed integrality. This proof uses the positive reduced denominators themselves, including the primes appearing in the initial point.

Remove \(2,3,5,7,11,13,17,29\) by trial division. These contain the prime divisors of the discriminant, the initial denominators, and the numerator of \(V(P)\). For every remaining prime \(p\), the curve has good reduction, \(P\) is integral with nonzero ordinate, and its order \(h_p\) over \(\mathbb F_p\) is at least three. The first formal level is reached at \(h_p\). Set \(c_p=v_p(D_{h_p})\ge1\). On \(p\mathbb Z_p\) the formal logarithm preserves valuations for odd \(p\). It follows that \(v_p(D_{h_p j})=c_p+v_p(j)\), and that all indices indivisible by \(h_p\) have zero valuation. Consequently
\[
 v_p(B_H)=c_p C(H/h_p)+\sum_{s\ge1} C\bigl(H/(h_p p^s)\bigr). \tag{1}
\]
This local formula is the usual good-reduction valuation law. [Stange, *Integral points on elliptic curves and explicit valuations of division polynomials*, §§5–6](https://arxiv.org/abs/1108.3051)

## Two first occurrences of a nonunit

Let \(h=\min_{p\mid N} h_p\). When \(1\le H<h\), (1) gives \(v_p(B_H)=c_p\mathbf1_{2H\ge h_p}\) for every \(p\mid N\). Thus the unit bit switches exactly once on this initial interval, at \(H_0=\lceil h/2\rceil\).

Starting at 1, replace \(H\) by \(\max(H+1,\lfloor3H/2\rfloor)\) until a nonunit occurs. The step immediately after any \(H\le H_0-1\) lands below \(h\), since its endpoint is at most \(\max(H_0,\lfloor3(H_0-1)/2\rfloor)<h\). This proves that the first successful step is still in the monotone interval. Binary search between successive tested endpoints gives \(H_0\). No estimate of a hidden prime or order is needed for stopping.

The two candidates for \(h\) are \(2H_0-1\) and \(2H_0\). For each candidate \(j\), compute the ordinary single division polynomial \(\psi_j(P)\bmod N\) and its gcd with \(N\). At each \(p\mid N\) this value is zero precisely when \(h_p\mid j\). The standard division-polynomial recurrences use logarithmically many stages on a bounded window of neighboring indices, and all fixed rational denominators, including \(2V(P)\), are units here. Any proper gcd supplies a split. Some gcd exceeds one because the actual \(h\) is among the two candidates. If no split occurs, some candidate has gcd \(N\), so all \(h_p\) divide it. Every \(h_p\ge h\ge3\) and \(j\le h+1<2h\), which forces \(h_p=j=h\) at every site. The same argument applies to every prime multiplicity of \(N\).

With this known common \(h\), take \(H=hk\). The first carry in (1) vanishes, leaving exactly \(v_p\binom{2k}{k}\) by the factorial valuation formula. For \(1\le k<p_*\) the bit for \(B_{hk}\) is therefore one exactly when \(2k\ge p_*\). Apply the same geometric bracketing and binary search in \(k\). Its first nonunit is \(k_0=(p_*+1)/2\), giving the verified divisor \(2k_0-1\). For the index bound, \(h\le h_{p_*}\le (\sqrt{p_*}+1)^2\) by Hasse. The first stage stays below \(h\) and the second below \(hp_*\). Only two individual division-polynomial evaluations are required per split. Proper powers can also be handled by standard integer root tests.

## Comparisons and acquisition scope

For ordinary central binomials the second search alone already recovers \(p_*\). The same two searches apply to the integer Gaussian binomial \({2H\brack H}_2=\prod_{j=1}^H(2^{H+j}-1)/(2^j-1)\). After removing 2 and 3, use \(h_p=\operatorname{ord}_p(2)\ge3\) and the odd-prime lifting formula \(v_p(2^{jh_p}-1)=v_p(2^{h_p}-1)+v_p(j)\). Modular exponentiation supplies the two individual order tests. The fixed elliptic sequence realizes the construction on the rational two-circle seed.

Given both the prime bases of \(N\) and the corresponding orders \(h_p\), (1) determines every unit bit by integer floor tests. Since \(c_p>0\), its numerical value is unnecessary. An oracle for factoring arbitrary integers can also obtain the \(h_p\) by finite-field point counting, factoring each group order, and reducing that order by scalar tests. Supplying just the factorization of \(N\) does not include the factorizations of those group orders. The receiver uses only unit decisions. It gives no bit-cost bound for computing the full residue \(B_H\bmod N\) at binary indices.

## Covering the primes by individual indices

Fix any finite exceptional prime set \(S\) containing the primes removed above. Suppose a list of positive integers \(m_i\), chosen from \(H\) alone, covers every prime of \(B_H\) outside \(S\) by the prime divisors of the individual \(D_{m_i}\). Then for all sufficiently large \(H\) the sum of the binary lengths of the \(m_i\) is \(\Omega(H)\).

Indeed, Siegel's theorem gives only finitely many \(S\)-integral points on this affine elliptic curve. The multiples of \(P\) are distinct, so for every sufficiently large prime index \(d\) there exists a prime \(q_d\notin S\) dividing \(D_d\). The reduction order of \(P\) at \(q_d\) divides \(d\) and exceeds one, hence equals \(d\). For \(H<d\le2H\) its denominator first occurs at index \(d\), giving \(q_d\mid B_H\). Covering this prime requires \(d\mid m_i\) for at least one \(i\). The product of the list entries is therefore divisible by every prime in \((H,2H]\). The prime number theorem gives the claimed sum of binary lengths. For base 2, any prime dividing \(2^d-1\) has multiplicative order \(d\) when \(d\) is prime, giving the same estimate for a universal list of individual Mersenne terms. A fixed exceptional prime can have only one such order. This argument concerns an input-independent cover of all prime divisors and imposes no upper bound on the sizes of the witness primes \(q_d\). [Silverman, *The Arithmetic of Elliptic Curves*, Corollary IX.3.2.1](https://doi.org/10.1007/978-0-387-09494-6_IX)
