# Repeated primes from one common square after an equality

Let \(n>1\) be odd and \(L=\lceil\log_2(2n)\rceil\). Choose \(x,y\) independently and uniformly modulo \(n\), condition on \(x^2=y^2\bmod n\), and return the single common value \(Y=x^2\bmod n\). Each call starts with a fresh pair. This is the equality experiment for two independent all-low square observations at replica power \(m=1\), since the original root low is then uniform. Squaring a uniform root includes the actual multiplicity of each square. [Uniform root lows and the squarefree projection](linear-projections-of-square-collisions-on-squarefree-moduli.md)

**Same-modulus result.** For \(0<\delta<1\), \(O(\log(2L)+\log(1/\delta))\) observations and polynomial additional bit work give a list of verified primes \(p\) with \(p^2\mid n\). With probability at least \(1-\delta\) the list contains every such prime. Completeness is a probabilistic guarantee. Conversely, given the complete repeated-prime list, the common square has an exact sampler of polynomial expected bit cost even if the remaining squarefree cofactor has no supplied factorization.

**Squared-modulus result.** On an input \(n\) with at least two different prime bases, one observation from the experiment at modulus \(n^2\) gives a verified proper factor of \(n\) with probability at least \(4/9\). This result applies to arbitrary valuations and requires only the returned square. Known factors give the reverse sampling algorithm.

## Local counts

At \(p^e\parallel n\) put \(k=\lceil e/2\rceil\). If \(v_p(x)=j<k\), there are \(p^{e-j}(1-1/p)\) possible \(x\), and for each one there are \(2p^j\) choices of \(y\). Indeed, after dividing the square congruence by \(p^{2j}\), the two units must agree up to sign modulo \(p^{e-2j}\). In this category \(x\) is uniform on the exact valuation stratum. Each such \(j\) therefore has weight \(2(1-1/p)\) after dividing all pair counts by \(p^e\). The zero-square category consists of both coordinates divisible by \(p^k\). Its weight on this scale is \(p^{2\lfloor e/2\rfloor-e}\), and it returns zero modulo \(p^e\). The local weights sum to \(1+e(1-1/p)\) in both parities. CRT makes the local experiments independent. With the factors supplied, these rational weights, a uniform draw from the selected valuation stratum, squaring and CRT give the exact output in polynomial expected bit work.

Thus ordinary rejection starting from independent uniform roots has mean waiting time
\[
             \frac{n}{\prod_{p^e\parallel n}(1+e(1-1/p))}.
\]
The number of equality pairs in the original sample space is \(\sum_{s\bmod n}\gcd(s,n)\), from the invertible change \(s=x-y,\ t=x+y\) and \(st=0\bmod n\). The observation bounds above count draws from the normalized conditional law.

## Separating prime bases on the original input

For one observation compute \(g=\gcd(Y,n)\). Write \(V_p=v_p(g)\). It is \(2j\) in the \(j<k\) category and \(e\) in the zero-square category. The flag \(V_p/e<1/2\) selects precisely \(0\le j<e/4\). Its probability is
\[
            \beta_{p,e}=\frac{2\lceil e/4\rceil}{e+p/(p-1)} .
\]
For all \(e\ge2\) this lies in \([1/3,2/3]\). For the lower bound use \(e/[2(e+3/2)]\) when \(e\ge3\), and check \(e=2\) directly. For the upper bound use \((e+3)/[2(e+1)]\) when \(e\ge5\), and substitute \(e=2,3,4\) in the formula. Consequently for any repeated base \(p\) and any different base \(q\), their flags differ with probability at least \(1/3\), regardless of the bias of the flag at \(q\). This uses CRT independence.

Take \(T\) independent observations with \(L^2(2/3)^T\le\delta\), obtaining \(g_1,\ldots,g_T\). With probability at least \(1-\delta\), each repeated base differs in its flag from every other base on at least one observation, by a union bound. The algorithm need never know which flags differed. It writes \(n,g_1,\ldots,g_T\) as products of powers of a common list of pairwise coprime integers greater than one. If primes \(p,q\) occur in the same list element, only that element contributes either valuation. It follows that \(v_p(g_j)/v_p(n)=v_q(g_j)/v_q(n)\) for every \(j\). On the separation event, each repeated base must therefore be the sole prime in some list element. Test each element for primality or for being a power of a prime by integer-root and primality tests. Keep each base so found for which \(p^2\mid n\), and obtain its full valuation by division. This verification also applies when the separation event fails.

Here is a construction of the common coprime list using \(O((T+1)L)\) gcd computations and exact divisions, including the searches for overlapping supports. Start from the list \(\{n\}\) and insert one divisor \(g_j\) at a time. For each old element \(b\), form \(c=\gcd(g_j,b^L)\). These \(c\)'s multiply to \(g_j\), since every valuation of \(n\) is at most \(L\). If \(c=1\), retain \(b\). Otherwise extract \(B=\gcd(b,c^L)\). Keep \(b/B\) if greater than one, and refine \(B,c\), which have exactly the same prime support.

For any common-support pair \(B,C>1\), let \(G=\gcd(B,C)\), \(U=B/G,\ V=C/G\), so \((U,V)=1\). Split \(G\) into
\[
      G_U=\gcd(G,U^L),\qquad G_V=\gcd(G,V^L),\qquad
      G_0=G/(G_U G_V).
\]
Keep \(G_0>1\) as a list element if present. Recurse on \((G_U,U)\) if \(U>1\) and on \((G_V,V)\) if \(V>1\). The child supports are disjoint from each other and from \(G_0\), and each child pair again has common support. Recover the exponents of both parent integers using \(B=G_0G_UG_V U\) and \(C=G_0G_UG_V V\). This updates all earlier decompositions when an old \(b\) is refined. The sum of the base-two logarithms of the child input products is at most \(\log_2(BC)-\log_2 G\), with \(G\ge2\). Hence one refinement uses \(O(1+\log_2(BC))\) gcds and divisions. Across the old list, \(\sum_b\log_2 b\le\log_2 n\) and \(\sum_b\log_2 c=\log_2 g_j\). There are at most \(L\) old elements. This proves the operation count. The temporary powers have \(O(L^2)\) bits and the exponent bookkeeping uses polynomial bit work.

For the converse, remove the full known repeated prime powers and use the local sampler above on them. On the remaining squarefree odd cofactor \(s>1\), the conditional number of second roots at a given first root \(w\) is \(2^{\omega(s)-\omega(\gcd(w,s))}\). Propose uniform \(w\bmod s\), factor \(h=\gcd(w,s)\) by trial division, and accept with probability \(2^{-\omega(h)}\). Even fully enumerating trial candidates until the remaining factor is one costs at most \(1+\sum_{p\mid h}p\) candidates up to an absolute constant. The mean is \(O(1+\omega(s))\) since each \(p\mid s\) is hit with probability \(1/p\). Acceptance has mean \(\prod_{p\mid s}(1-1/(2p))\ge\prod_{p\mid s}(1-1/p)\ge1/(1+\omega(s))\), the last inequality following by ordering the distinct primes. Dividing the unconditional expected work per attempt by the acceptance probability pays for every search. Square the accepted \(w\) and use CRT with the known components. The case \(s=1\) needs no extra draw. [Squarefree sampler and search costs](linear-projections-of-square-collisions-on-squarefree-moduli.md#exact-weights-and-gcd-costs)

## One observation at \(n^2\)

Take \(p^a\parallel n\). At the observation modulus \(p^{2a}\), each depth \(0\le j<a\) has scaled weight \(2(1-1/p)\) and the zero-square category has weight one. Put \(d=\gcd(Y,n)\), using the original \(n\). The probability that \(p^a\nmid d\) is
\[
        \frac{\lceil a/2\rceil}{a+1/[2(1-1/p)]}\in[1/3,2/3].
\]
For even \(a\ge2\) the numerator is \(a/2\) and the added denominator term lies in \([1/2,3/4]\). For odd \(a\ge1\) the numerator is \((a+1)/2\), which also gives both bounds, including \(a=1\). For any two distinct bases these flags are independent. The minimum of \(b(1-c)+(1-b)c\) on \([1/3,2/3]^2\) is \(4/9\). When the flags differ, \(d\) contains an entire prime power of \(n\) and omits at least part of another. Thus \(1<d<n\). Fresh calls and recursion after prime and perfect-power tests give complete factorization with polynomial overhead and a constant expected number of normalized observations per proper split. The ordinary independent-pair rejection cost at this observation modulus is \(n^2/\prod_{p^a\parallel n}(1+2a(1-1/p))\).

One-bit projections illustrate the role of returning \(Y\). For \(n=pq\) with distinct odd primes \(p<q\), the exact zero-atom probability at modulus \(n^2\) is
\[
             z=\frac{p}{3p-2}\frac{q}{3q-2}
               =\frac{n}{9n-6(p+q)+4}.
\]
An absolute reading within \(1/(100n)\) recovers \(p+q\) by rounding \((9n+4-n/z)/6\), since \(z\ge1/9\). For an ordinary interval bit on a fresh record there is a different calibration. For every prescribed unit stride and offset modulo \(n^2\), the bit probability differs by \(O(1/p)\) from that of a public mixture that chooses \(0\) with probability \(1/9\) and otherwise draws a uniform residue modulo \(n^2\).

Indeed, each prime-square component of \(Y\) is zero or uniform on the unit squares. Given a nonempty subset of nonzero components with prime product \(C\), write \(Y=(n/C)^2 v\). Then \(v\bmod C^2\) is uniform on the unit squares, since \((n/C)^2\) is an invertible square at the active primes. After a unit stride and translation, the admissible indices along this progression are periodic modulo \(C\) in the \(C^2\)-grid, since unit square status lifts from each odd prime to its square. Every block of \(C\) indices has mass \(1/C\). A cyclic interval induces a consecutive interval of indices whose fraction of the \(C^2\)-grid differs from its original length fraction by at most \(2/C^2\). Completing blocks of length \(C\) bounds the absolute difference in probability from that length fraction by \(O(1/C)\). Now \(C\ge p\) and \(z=1/9+O(1/p)\). It follows that \(t\) adaptive unit-stride interval bits, each using an independent fresh record, couple to the public mixture’s bits with failure probability \(O(t/p)\). For a bounded ratio \(q/p\) this is \(O(t/\sqrt n)\). Conditioning several tests on the same returned square changes this experiment.

The valuation flag, the coprime-list implementation, and the fresh-bit calibration were developed in the root discussion.
