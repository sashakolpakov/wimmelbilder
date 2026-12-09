# Counting the support of univariate quadratic phases at a prime power

Supply an odd prime \(p\), \(D=p^e\) with \(e\ge1\), and a list
\[
        H(x)=\sum_{j=1}^S c_j e_D(P_j(x)),\qquad
        e_D(t)=\exp(2\pi i t/D),\qquad x\in\mathbb Z/D,
\]
where \(c_j\in\mathbb Q(i)\) are written in binary and each \(P_j\) is an integral polynomial of degree at most two, including its affine and constant terms. There is an exact count of \(\{x:H(x)\ne0\}\), an emptiness decision, and an exact uniform sampler on this support when nonempty. Each uses expected bit work polynomial in \(S,\log D\) and the written input lengths. The counting algorithm is Las Vegas. Its only randomized arithmetic step is finding a square root of a known nonzero square modulo \(p\). Positivity of \(H\) is unnecessary. For a nonnegative mark the sampled points are exactly its positive sites, each with equal probability.

## Two precisions determine vanishing

Set \(q=D/p\). At a supplied \(x\), aggregate the coefficients of terms with the same exponent \(P_j(x)\bmod D\), assigning zero to any unoccupied residue. In each class modulo \(q\) check whether these aggregates are equal at all \(p\) lifts. The value \(H(x)\) vanishes precisely when every class passes.

Indeed the minimal polynomial of \(\zeta_D\) over \(\mathbb Q(i)\) is \(\Phi_D(T)=\sum_{k=0}^{p-1}T^{kq}\). All unit powers of \(\zeta_D\) are conjugate over \(\mathbb Q(i)\) by CRT at \(4,D\). A polynomial of degree less than \(D\) is divisible by \(\Phi_D\) exactly when it is \(\Phi_D\) times a polynomial of degree less than \(q\), giving the equal-aggregates test. Only the two partitions of the list by exponent equality modulo \(q\) and \(D\) matter. Use occupied buckets and their counts. If a class has fewer than \(p\) occupied lifts then their aggregates must all be zero. This test uses exact Gaussian-rational arithmetic and never loops through the \(p\) lifts. It also applies to \(e=1\), with just one class modulo \(q=1\).

## Computing the collision sets

For each pair \(i,j\) and each \(a\in\{e-1,e\}\) compute the set
\[
                P_i(x)-P_j(x)=0\pmod {p^a}.
\]
It is a union of at most two residue classes modulo powers of \(p\), viewed as subsets of \(\mathbb Z/D\). Call such a class a ball. Precision \(a=0\) gives the whole space. At positive precision remove the common power of \(p\) in all coefficients, capped at \(a\). If the modulus becomes one the equation holds everywhere. Otherwise write the resulting primitive polynomial as \(Ax^2+Bx+C\) and the remaining modulus as \(p^b\).

* If \(p\mid A\) and \(p\nmid B\), the unique root modulo \(p\) has unit derivative at every lift, giving one root modulo \(p^b\) by Hensel lifting. If \(p\) divides both \(A\) and \(B\), the primitive constant term is a unit and the set is empty.
* If \(p\nmid A\), set \(y=2Ax+B\) and \(\Delta=B^2-4AC\). The condition is \(y^2=\Delta\bmod p^b\). For \(\Delta=0\bmod p^b\) the single ball is \(y=0\bmod p^{\lceil b/2\rceil}\). Otherwise an odd valuation of \(\Delta\) gives no solution. At valuation \(2s<b\), test whether \(\Delta/p^{2s}\) is a square modulo \(p\). If it is, find one unit square root and lift it to \(u\bmod p^{b-2s}\). The two balls are \(y=\pm p^s u\bmod p^{b-s}\). The invertible affine change from \(x\) to \(y\) pulls each one back to a ball.

All precisions are at most \(e\le\log_2 D\). For the root acquisition at a nonzero square \(d\bmod p\), choose \(t\bmod p\) until \(t^2-d\) is a nonsquare, as checked by Euler's criterion. Exactly \((p-1)/2\) choices work, by counting \((t-y)(t+y)=d\). In the resulting quadratic field the element \(t+\sqrt{t^2-d}\) has norm \(d\). Its \((p+1)/2\)-th power squares to \(d\) and belongs to the base field, since both roots of \(d\) already lie there. Binary powering, checking the answer and lifting its unit derivative take polynomial expected bit work. The method returns actual residue classes at every precision.

## Counting and drawing a rank

Deduplicate the \(O(1+S^2)\) balls and include the whole space. Any two are disjoint or one contains the other, as membership fixes consecutive low base-\(p\) digits. For each ball \(B_0\) take the set remaining after removing all its maximal proper listed subballs. These disjoint sets partition the space. On each such set every listed collision predicate is constant. Its size is \(|B_0|\) minus the sum of the sizes of those children. More generally its count in any canonical prefix \([0,T]\) is the same difference of prefix counts for the balls, each obtained by integer division in an arithmetic progression.

Skip zero-size sets. Find a representative of each remaining set by bisection on its prefix counts, and use the two-precision test to mark it as zero or nonzero throughout. Sum the sizes of all nonzero sets to obtain the exact support count \(N\). When \(N>0\), draw a uniform integer rank from \(1,\ldots,N\) and bisect on the combined nonzero prefix counts. This returns a uniform support point even when \(N=1\). Comparing balls, finding their maximal subballs, evaluating representatives and unranking all take polynomial bit work in the stated parameters. Their cost is independent of \(D/N\).

## A supplied linear statistic

The construction also applies to \(r\)-vectors when the phase list is supplied in the form \(P_j(x)=P_*(x)+f_j(z)\), with \(z=a_0+\sum_i a_i x_i\bmod D\) and each \(f_j\) univariate of degree at most two. The common phase contributes a nonzero factor. With \(g=\gcd(D,a_1,\ldots,a_r)\), the image of the statistic is the ball \(z=a_0\bmod g\). Include it in the list and keep only its part of the partition. Every image point has \(gD^{r-1}\) preimages, so multiplying the restricted support count by this number gives the count of vectors.

For sampling, choose a uniform surviving \(z\). If \(g=D\), all \(x\) then occur uniformly. Otherwise some \(a_j/g\) is a unit modulo \(D/g\). Draw the other coordinates uniformly modulo \(D\), solve the linear equation for \(x_j\bmod D/g\), and choose its lift modulo \(D\) uniformly among the \(g\) choices. This produces the exact uniform law on each fiber and costs polynomially in \(r\) as well.

## What changes when the modulus has many primes?

Even for **one variable and affine-linear phases**, counting support on supplied factored odd squarefree moduli is \(\#\mathrm P\)-hard under a polynomial-time reduction with one exact count. Given a three-CNF formula, assign one distinct odd prime \(p_i\) to each Boolean variable and put \(n=\prod_i p_i\). The first polynomially many primes and their product can be generated in polynomial bit work by sieving. As in Plaisted's prime-per-variable encoding, each word \(x\bmod n\) assigns one residue to each variable. Here we enforce the Boolean alphabet by an explicit nonnegative penalty. [Plaisted, *New NP-hard and NP-complete polynomial and integer divisibility problems*](https://doi.org/10.1016/0304-3975%2884%2990130-0)

Put \(g_{i,a}(x)=2-e_{p_i}(x-a)-e_{p_i}(a-x)\), zero precisely when \(x=a\bmod p_i\). Add \(g_{i,0}g_{i,1}\) for every variable. For each clause add the product of the \(g_{i,a}\) at its literals, choosing \(a\in\{0,1\}\) to be that literal's satisfying value. The sum \(H\) is nonnegative. Its zeros are exactly the Boolean satisfying assignments with one CRT word per assignment. Expanding uses at most nine terms per variable and 27 per clause, all with integer coefficients and affine-linear exponents modulo \(n\), since \(e_{p_i}(t)=e_n((n/p_i)t)\). Therefore \(n-|\operatorname{supp} H|\) is the desired assignment count.

Uniform support sampling for such affine-linear lists on a supplied factored odd squarefree \(n\) still takes at most \(S\) proposals on average when the support is nonempty. To test if a value \(\alpha=\sum_j c_j e_n(v_j)\) is zero, sum \(|\sum_j c_j e_n(uv_j)|^2\) over all units \(u\bmod n\) symbolically. These are squared magnitudes of its conjugates over \(\mathbb Q(i)\), so the sum is zero precisely for \(\alpha=0\). Expansion gives the exact rational number \(\sum_{i,j}c_i\overline{c_j}\,c_n(v_i-v_j)\), where \(c_n(k)=\prod_{p\mid n}(p\,\mathbf1_{p\mid k}-1)\) by CRT. Thus no conjugates need be enumerated. For a list with phases \(a_jx+b_j\), use this test on the combined coefficients \(d_a=\sum_{j:a_j=a}c_j e_n(b_j)\), with slopes grouped modulo \(n\). If all vanish the support is empty. Otherwise Parseval gives \(\mathbb E_x |H(x)|^2=\sum_a |d_a|^2\) and Cauchy gives \(\|H\|_\infty^2\le S\sum_a |d_a|^2\). The uniform probability of a nonzero value is at least \(1/S\). Rejection using the pointwise test is exact.

Growing dimension gives another counting obstruction even at \(D=3\). Encode Boolean inputs by \(x(x-1)=0\) in \(\mathbb F_3\), give each AND or NOT gate its own output with the corresponding quadratic or linear equation, and require the final output to equal one. Each satisfying input has exactly one extension to the wires. For the resulting list of polynomial equations \(F_j=0\), the nonnegative sum \(\sum_j (2-e_3(F_j)-e_3(-F_j))\) vanishes exactly on their common solutions. Its complementary support count therefore counts satisfying inputs of the original circuit in polynomial time given the support count oracle.

The collision-set algorithm and the squarefree counting comparison were developed in discussion with ROOT.
