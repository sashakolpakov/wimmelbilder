# Elliptic trace densities from a cubic at an unfactored modulus

An exact sample can carry a separate coefficient of elliptic-curve trace size at every unknown prime dividing an integer. The following sampler uses a cubic evaluation, two uniform units and a gcd. It also allows a prescribed physical input to the cubic. Comparing two such inputs after averaging the coefficients of a shared cubic identifies exactly where a correlation survives. Evaluating the resulting one-sample density to inverse-polynomial relative error would suffice for complete factorization. The sampler and the density evaluator have different costs.

## One output unit

Let \(N>1\) be odd, \(L=\lceil\log_2(N+1)\rceil\), and \(f(T)=T^3+AT+B\) with written coefficients modulo \(N\). Write \(t\) for a uniform residue modulo \(N\), and draw two independent uniform units \(U,V\). Put \(z=f(t)\bmod N\) and \(G=\gcd(z^L,N)\), computing the power modulo \(N\). Each full prime power of \(N\) lies in \(G\) exactly when its prime divides \(z\). Return the unique unit \(R\) satisfying
\[
                 R=zU^2\bmod (N/G),\qquad R=V\bmod G.          \tag{1}
\]
A modulus equal to one imposes no restriction. The same construction works with \(t\) supplied. All steps have polynomial expected bit cost in \(L\). Indeed \(N/\varphi(N)=\prod_{p\mid N}p/(p-1)\le1+\omega(N)\) by ordering the distinct primes, so unit rejection suffices. Formula (1) uses the two known coprime blocks, even when the individual primes are unknown.

Let \(\chi_p\) be the quadratic character on \(\mathbb F_p\), extended by zero at zero. For a unit \(r\bmod N\) define the relative density \(D_f(r)=\varphi(N)\Pr(R=r)\). Then
\[
        D_f(r)=\prod_{p\mid N}\left(1+\chi_p(r)S_p(f)/p\right),
        \qquad S_p(f)=\sum_{t\bmod p}\chi_p(f(t)).               \tag{2}
\]
At \(p^e\parallel N\), a nonzero value of \(f(t)\bmod p\) in (1) selects its quadratic sign and is uniform among all units with that sign. The squaring map on units has kernel of size two at every odd prime power. A zero value instead gives an independent fair sign and a uniform unit. Thus the expected sign at \(p\) is \(S_p/p\), and CRT makes the local units independent. In particular, repeated prime exponents affect the number of output units, while each distinct prime supplies one factor in (2).

For nonsingular \(E_f:y^2=f(x)\), direct point counting gives \(S_p=\#E_f(\mathbb F_p)-p-1\), the negative of the Frobenius trace. For \(p\ge5\) a singular monic cubic with a double root has the form \((x-c)^2(x-d)\) over \(\mathbb F_p\); if \(c\ne d\), omission of \(c\) from a complete shifted character sum gives \(S_p=-\chi_p(c-d)\). A triple root gives zero. The resulting uniform bound \(|S_p|\le2\sqrt p<p\) for \(p\ge5\) follows from Hasse's theorem in the smooth case. At a named prime, Schoof's point-counting algorithm and the singular formulas compute \(S_p\) in polynomial time in \(\log p\). Direct counting covers \(p=3\). [Schoof, *Elliptic curves over finite fields and the computation of square roots mod p*](https://pages.cs.wisc.edu/~cs812-1/Schoof85.pdf)

A related archive construction uses the trace of \(y^2=x^3-x\) in the joint sign counts for three consecutive addresses. Its product coin handles local factors within \(O(p^{-1/2})\) of one by occasionally identifying the primes in a prescribed size range. For (2) itself, (1) gives the physical sample for any written short cubic without such a search. The archived coin remains applicable when one wants a positive coin for the relative density at a specified \(r\), subject to its known envelope and small-prime factors. Estimating a coin's mean to the precision used below incurs an additional sample cost. [Square-class marginals of three consecutive residues](https://github.com/sashakolpakov/wimmelbilder/blob/c60326839cbfc91fe2156cf0c80143a42c7245b2/research/2026-12-09-193004-566300Z-hourly-df4a8118fb0d/square-class-marginals-of-three-consecutive-residues.md)

## What two prescribed addresses reveal

Take uniform independent \(A,B\bmod N\) shared by two uses of (1), with independent scrambling and zero replacement. For prescribed \(t,t'\), return the product of the two output units. Its relative density is exactly
\[
        \prod_{p\mid\gcd(t-t',N)}
                   \left(1+(1-1/p)\chi_p(r)\right).              \tag{3}
\]
At a prime where the two addresses differ, the affine map from \((A,B)\) to \((f(t),f(t'))\) has invertible determinant. The two values are independent uniform field elements, so their scrambled signs have zero product mean. Where the addresses agree, the values agree. Their sign product is one for each nonzero value, and has mean zero at the shared zero because the replacements are independent. The product of the scrambled units is uniform within its selected sign coset, which proves (3) over arbitrary prime powers.

For a unit difference, (3) is the uniform law. A difference selecting a nonempty proper subset of the prime bases already gives a proper gcd. If all prime bases divide the difference, (3) contains all the local factors, including when the difference vanishes only modulo the radical. At literally coincident addresses with \(f(t)\) a unit the two outputs even give a known global square root \(f(t)U_1U_2\) of their product. With independent uniform addresses each prime survives in (3) with probability \(1/p\). For a single address and a fixed cubic, the event \(p\mid f(t)\) that activates its zero-replacement block has probability at most \(3/p\). These statements identify the incidence available from the displayed gcds.

There is an exact averaged version. For independent uniform addresses and fixed \(f\), the product of the two outputs has local bias \(S_p(f)^2/p^2\). For uniform \(A,B\) the complete second moment is
\[
           \mathbb E_{A,B} S_p(f)^2=p-1.                         \tag{4}
\]
In the double sum over field addresses, distinct addresses contribute zero by the same affine bijection. Each of the \(p\) coincident pairs contributes \(1-1/p\). Consequently the unconditional product law has coefficient \((p-1)/p^2\) at each prime. It can be sampled directly in polynomial expected time using (1). The two-address calculation explains why this nonzero average persists even though every prescribed unit difference gives exactly uniform output.

A product of traces can be quite different from the collection of their rational local coefficients. As an example, suppose \(N=pq\) with distinct primes \(11\le p<q\le2p\). The single ordinary complete sum \(\sum_{t\bmod N}(f(t)/N)\) equals \(S_pS_q\) by CRT. Both local absolute values are less than \(p\), since \(2\sqrt{2p}<p\) here. Its gcd with \(N\) is therefore either one or \(N\). In contrast, each nonzero reduced rational \(S_p/p\) has denominator exactly \(p\).

## Precision that exposes the denominators

Assume an evaluator supplies \(\log D_f(r)\) on requested units to absolute error \(1/(16N^2)\). Equivalently, relative error \(1/(32N^2)\) in a positive density value suffices, with ordinary guarded logarithms. The same recovery works with a common additive offset in the logarithms for a fixed cubic, since only nonzero Walsh frequencies are read. Such an offset must have a representation on which subtraction to the stated absolute precision is paid. Strip 2 and 3 and account for their powers first. On the residual modulus every local factor in (2) is positive.

Choose \(h\) with \(16(L+1)^2\le2^h<32(L+1)^2\). Draw uniform independent units \(b,u_1,\ldots,u_h\). Query all \(r_v=b\prod_i u_i^{v_i}\) for \(v\in\{0,1\}^h\). Set \((-1)^{w_{p,i}}=\chi_p(u_i)\). CRT makes the \(w_p\) independent uniform \(h\)-bit vectors, so with probability at least \(7/8\) they are all distinct and nonzero by a union bound. In the normalized Walsh transform of \(\log D_f(r_v)\), the entry at \(w_p\) is then
\[
                c_p=\chi_p(b)\operatorname{atanh}(S_p/p).       \tag{5}
\]
To see this, expand each \(\log(1+\varepsilon z)\) for \(\varepsilon=\pm1\) into \(\tfrac12\log(1-z^2)+\varepsilon\operatorname{atanh}(z)\). Every normalized coefficient inherits the uniform absolute input error. Since the derivative of \(\tanh\) is at most one in absolute value on the real line, \(\tanh(c_p)\) can be approximated to total error less than \(1/(4N^2)\) including rounding. Distinct reduced fractions of denominators at most \(N\) are at least \(1/N^2\) apart. Continued fractions therefore give the unique rational within this tolerance when it exists. If \(S_p\ne0\) this rational has denominator \(p\), irrespective of the unknown trace sign. Ignore zero, check all candidate denominators by primality and division, and extract every available full prime power. [Walsh isolation for long Legendre prefix means](https://github.com/sashakolpakov/wimmelbilder/blob/c60326839cbfc91fe2156cf0c80143a42c7245b2/research/2026-12-12-081424-110045Z-hourly-5b959337ddb8/square-root-accuracy-for-long-legendre-prefix-means.md)

For every \(p\ge5\), (4) and \(S_p^2\le4p\) give \(\Pr(S_p\ne0)\ge(p-1)/(4p)\ge1/5\) over uniform \(A,B\). Choosing fresh curves and fresh probes, each batch recovers each fixed prime with probability at least \(7/40\) for exact-to-tolerance replies. This per-prime bound follows by independence of the hashing units and the cubic. After \(O(\log(2L))\) batches all primes appear with probability at least \(3/4\) by a union bound. Verify their product with multiplicities and repeat independent groups if needed. A probabilistic evaluator with independent failure probability at most \(1/3\) on each requested entry can be amplified by medians to keep batch failure below \(1/32\). The resulting number of evaluator calls and all external bit work are polynomial in \(L\), with usual polynomial-length numeric reports. Given the factorization, the local point counts compute the exact rational product (2) and its logarithm to the same precision in polynomial time. Thus a uniform quarter-cost evaluator of these log densities would yield factoring at that cost. The exact sampler (1) does not supply these numerical values.

For the averaged pair law following (4), the same Walsh argument works without varying the cubic. Each rational \((p-1)/p^2\) has denominator \(p^2\), giving a simple \(O(N^{-4})\) log-error tolerance by rational reconstruction with denominator bound \(N^2\). Alternatively its magnitude \(g(p)=1/p-1/p^2\) is already a monotone label. For \(5\le p\le N\), successive \(g(p)\) are separated by at least \(1/[4(N+1)^2]\), since \(-g'(x)=(x-2)/x^3\). A log error \(1/[32(N+1)^2]\) therefore suffices using binary search among integer candidates after applying \(\tanh\). This gives a fixed-law version of the same sampling-versus-density distinction.

## Finite arithmetic checks

A protocol fixed before implementation used \(N=9,15,25,35,45\) and included repeated roots and reductions singular at only one base. Across 286,820 equally weighted triples \((t,U,V)\), the integer output histograms agreed with (2). At \(N=35,\ f(x)=x^3+x+1\), the local sums are \(S_5=3\) and \(S_7=-3\), illustrating the sign of the Frobenius trace in (2). Fifteen prescribed-address comparisons agreed with (3) using all pairs \((A,B)\) modulo each fixture. At \(N=35,t=0,t'=1\), the distribution was exactly uniform. At \(t'=5\) its relative density at one was \(9/5\), and at \(t'=0\) it was \(117/35\). Direct counts at \(p=5,7,11,13\) also verified (4). These are exact finite comparisons. The sampler, address calculation and trace-denominator decoder were developed in discussion with the long Legendre prefix project.
