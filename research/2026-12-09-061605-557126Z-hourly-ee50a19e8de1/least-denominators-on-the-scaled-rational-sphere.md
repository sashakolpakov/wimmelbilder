# Least denominators on the scaled rational sphere

Let \(n>1\) be odd and \(r\ge1\). A nonaxial rational point on
\(x_0^2+n\sum_{i=1}^r x_i^2=1\) has primitive integer coordinates
\((z,v_1,\ldots,v_r)/h\), with \(h>0\), \(v\ne0\), and
\[
z^2+n\|v\|^2=h^2.
\]
Write \(H(n)\) for the least such denominator and \(H_{\rm u}(n)\) for the least one subject to \(\gcd(h,n)=1\). Both minima already occur with one auxiliary coordinate.

## Exact minima

For all odd \(n>1\),
\[
 H(n)=\min_{de=n}\frac{d+e}{2},\qquad
 H_{\rm u}(n)=\min_{\substack{de=n\\(d,e)=1}}\frac{d+e}{2},
\]
where \(d,e\) are positive. Indeed, \(h-z,h+z>0\), and their product is divisible by \(n\). Take \(d=\gcd(n,h-z)\) and \(e=n/d\). Then \(d\mid h-z\) and \(e\mid h+z\), so \(d+e\le2h\). If a prime divided both \(d\) and \(e\), it would divide \(2h\). Thus \(\gcd(h,n)=1\) makes this a coprime pair.

Conversely every divisor pair gives the primitive point
\[
 h=(d+e)/2,\qquad z=(e-d)/2,\qquad v=(1,0,\ldots,0).
\]
Its height is coprime to \(n\) exactly when \(d,e\) are coprime. Equality at the minimum forces \(d=h-z\) and \(e=h+z\) in the lower bound, so every minimizing point has \(\|v\|^2=1\). An **exact minimum supplied as a scalar** therefore yields a witness with \(z=\sqrt{h^2-n}\) and first auxiliary coordinate one.

## A factor from an approximate witness

Fix \(C>1\). A witness for either version gives the integer coordinates of a nonaxial point whose denominator is at most \(C\) times the corresponding minimum. First suppose \(2h\le n\). If \(g=\gcd(h,n)>1\), then \(1<g<n\). Otherwise \(h\pm z\) are positive and strictly below \(n\). Their product is a multiple of \(n\), so \(1<\gcd(n,h-z)<n\). In this second case each prime power of \(n\) divides exactly one of \(h-z,h+z\).

To guarantee this height bound on arbitrary factoring inputs, first strip powers of two and trial-divide through \(2C\). Use polynomial-bit primality and integer-root tests to finish primes and to recurse on the base of any perfect power, retaining multiplicity. Every remaining composite has at least two distinct primes and a coprime split \(n=de\) with \(d,e>2C\). Its existence already gives
\[
 C H(n)\le C H_{\rm u}(n)\le C(d+e)/2<n/2,
\]
since \(C(1/d+1/e)<1\). Hence either kind of approximate witness supplies a verified proper factor. Recursion completes the factorization with \(O(L)\) witness calls, where \(L\) is the original input bit length. Trial division costs \(O((1+C)\operatorname{poly}(L))\) bit operations in total. For growing guarantees use an upper bound on \(C\) over all calls. In particular \(C=\exp(o(L))\) preserves subpower overhead, and \(C\le\exp(O(L^{1/4}(\log L)^{3/4}))\) preserves that smaller budget. The work of producing the witnesses is charged separately.

## An approximate witness from the prime factorization

With a complete factorization, finding the best split amounts to maximizing \(d\le\sqrt n\) among attainable divisor products. Use one item \(a_i=p^e\) per full prime power for the coprime version, and \(e\) copies of \(a_i=p\) for the unrestricted version. There are at most \(L\) items. Since \(d+n/d\) decreases up to \(\sqrt n\), a multiplicative approximation from below to the largest such \(d\) suffices.

Choose an integer \(K\ge L/\min(C-1,1)\), for instance by rounding this bound up for rational \(C\). For a fixed real \(C>1\) one may use a fixed rational guarantee between \(1\) and \(C\). Give item \(a\) the integer score
\[
 q(a)=\lfloor K\log_2 a\rfloor=\operatorname{bitlength}(a^K)-1.
\]
Process items one at a time. For each attainable score sum keep the **smallest** product with that score and square at most \(n\), starting with product one at score zero. Form the next table by skipping or including the new item. A discarded larger product can never admit a continuation that the retained one cannot also take. All bounds and comparisons use integers.

Let \(d_*\) be the optimal divisor, \(s_*\) the score of its items, and \(d_0\) the product retained at \(s_*\). Then
\[
 d_* / 2^{L/K}\le 2^{s_*/K}\le d_0\le d_*.
\]
Return the largest retained product \(d\) and form the point for \(d,n/d\). Since \(2^{L/K}\le C\), both \(d\le d_*\) and \(n/d\le Cn/d_*\), which give the requested height bound. The table has at most \(1+KL\) scores, and computing any score uses at most \(1+KL\) bits for the integer power. This gives polynomial bit cost in \(L\) and \(1+1/(C-1)\), plus writing the \(r\) coordinates. Thus complete factoring and the fixed-\(C\) coordinate-witness task have polynomial-overhead reductions in both directions. For an exact optimum, direct enumeration instead costs up to \(\tau(n)\) divisor candidates in the unrestricted case or \(2^{\omega(n)}\) in the unitary case, with polynomial work per candidate.

## Feasible heights and a near-square case

For an **attained approximate height** \(h\), a coordinate-free extraction can search the integers \(1\le s\le\lfloor h^2/n\rfloor\) and test whether \(h^2-ns\) is a square \(z^2\). A witness guarantees at least one hit. When \(2h\le n\), the same gcd test works on any hit, using just \(n\mid(h-z)(h+z)\). On balanced distinct semiprimes with factor ratio bounded by a fixed constant, \(H_{\rm u}(n)=O(\sqrt n)\). Thus for fixed \(C\) this search uses \(O(1)\) square tests and \(2h\le n\) for sufficiently large \(n\). The general cost is numerical in \(h^2/n\). A numerical estimate of the minimum has no feasibility guarantee for this search.

A direct positive case uses only \(n\). From \(h=\lceil\sqrt n\rceil\), test \(h^2-n\) for being a square at each successive height, also requiring \(\gcd(h,n)=1\) for the unitary version. The first hit is the exact minimum in the requested family by the divisor-pair identities. A minimum within \(T\) of the start therefore takes at most \(T+1\) square tests. Any hit with \(h\le C\sqrt n\) also certifies a \(C\)-approximate witness since every nonaxial height is at least \(\sqrt n\).
