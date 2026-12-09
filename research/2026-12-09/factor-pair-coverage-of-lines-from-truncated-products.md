# How many factor pairs can lines selected from truncated products reach?

Consider distinct odd primes \(x,y\in[R,2R)\), with \(R=2^n\), and their products \(N=xy\). A search may use the bottom \(\ell\) bits of \(N\), with \(1\le\ell\le2n\), and \(b\) additional bits chosen with complete knowledge of the product. For each such key the search has a menu of at most \(E\) nondegenerate **integer lines with their intercepts**. Count a product as covered if one of its two ordered prime pairs belongs to some allowed line. The earlier modular-coordinate procedure gives one reason to study complete line menus. Its decoding can use the full input; the bound here applies when the stated limited information selects all the lines. [Lifting modular labels to integer lines](cofactor-orders-in-row-dependent-modular-coordinates.md)

## Upper bound at every retained precision

Put \(T=N\bmod 2^\ell\), which is odd. Divide the two coefficients of \(p y+q x=k\) by their common gcd, discarding the line if the gcd does not divide \(k\), and divide \(k\) by the same gcd otherwise. This step uses an integer equality. Swap coordinates so that \(p\) is odd. Every point on the line with this product residue satisfies \(q x^2-kx+pT=0\bmod 2^\ell\). Subtract the equation for any odd solution \(x_0\); one obtains \(2^\ell\mid (x-x_0)(q(x+x_0)-k)\). If \(q\) is odd, at least one factor is zero modulo \(2^{\lceil\ell/2\rceil}\), and each factor selects one residue class there. If \(q\) is even, an actual solution forces \(k\) odd. Then \(x=x_0\bmod 2^\ell\). Since \(p\ne0\), each \(x\) selects at most one integer \(y\) on the line even when the retained modulus is shorter than the operand range. This adapts the earlier inverse-graph intersection lemma to exact integer lines. [Primitive affine intersection proof](polynomial-covers-of-a-dyadic-inverse-graph.md#affine-congruences-allowing-either-orientation)

Consequently each line covers at most \(2\lceil R/2^{\lceil\ell/2\rceil}\rceil\) ordered pairs at a fixed residue. For a pool of \(H\ge2\) distinct primes, divide the union bound over \(2^{\ell-1}\) residues, \(2^b\) advice strings and \(E\) lines by \(\binom H2\). Unique factorization identifies these unordered pairs with distinct products. Taking all primes in the box gives \(H\asymp R/n\) by the prime number theorem. The covered fraction is at most the smaller of one and

\[
 O\!\left(2^b E\, n^2
       \left[2^{\ell-2n}+2^{\ell/2-n}\right]\right).
\]

In particular, with \(\ell=2n-s\) it is \(O(2^b E\,n^2\,2^{-s/2})\). A uniform coverage probability \(\rho>0\) therefore requires \(s\le2b+2\log_2 E+4\log_2 n+2\log_2(1/\rho)+O(1)\). These are bits in the complete line-selection key. Reading the high bits of \(N\) itself costs only polynomial work. [Prime counting asymptotic, DLMF §27.2](https://dlmf.nist.gov/27.2)

The same expectation bound holds for menus randomized independently of the actual operands conditional on their key, or for a random tape independent of all inputs with a separate menu per key. The union over advice already allows an input-specific choice. An adaptive procedure with only identical miss replies before its first hit has a common all-miss transcript for each key and tape, so its first \(E\) lines obey the bound. Revealing input-dependent discriminants, coordinates, or factors on misses can change this information model. Expected work alone also requires a separate truncation and tail bound.

## Eight lines attain the one-half exponent on a prime population

Set \(\ell=n\) and \(S=2^{\lceil n/2\rceil}\), so \(R\mid S^2\). The following menu covers every pair \(x\equiv y\bmod S\). Enumerate the odd square roots \(a\) of \(T\bmod S\), using one canonical representative of each class. There are at most four. Indeed, for a fixed root \(a_0\), the product \((a-a_0)(a+a_0)\) is divisible by \(S\), and for odd \(a,a_0\) one of these factors has valuation one. Thus \(a\equiv\pm a_0\bmod S/2\) when \(S\ge4\). The small moduli are immediate. Incremental lifting and checking at each new bit visits at most eight candidate residues per level.

For each root use the integer lines \(x+y=k\) with

\[
 2R\le k<4R,\qquad k\equiv T a^{-1}+a\pmod R .
\]

There are at most two intercepts per root and eight lines overall. For a pair with \(x\equiv y\equiv a\bmod S\) we have \((x-a)(y-a)=0\bmod R\). It follows that \(T=a(x+y)-a^2\bmod R\), which proves coverage. Given the full product, each line is checked by solving \(X^2-kX+N=0\) and verifying the factors. Generating all eight lines uses only the residue, and the factor verification uses the full product.

Let \(H_a\) denote the sizes of the prime pool in the classes modulo \(S\). The fraction of distinct prime pairs captured is at least

\[
 \frac{\sum_a H_a(H_a-1)}{H(H-1)}
 \ \ge\ \frac{H^2/S-H}{H(H-1)}
 \ \ge\ \frac1{2S}\quad(H\ge2S).
\]

This uses Cauchy–Schwarz and holds for every such pool. For the full dyadic pool it gives \(\Omega(R^{-1/2})\) coverage. Combined with the \(O(n^2 R^{-1/2})\) upper bound for constant menus at \(\ell=n,\ b=0\), the exponent is sharp up to logarithmic factors in \(R\). The numerator is a count of actual distinct semiprimes. No distribution of prime pairs in prescribed arithmetic progressions is assumed. This quantifies an accessible close-congruence family and the scope of line reuse across inputs. A factor-search theorem at \(L_N[1/4,O(1)]\) on every input would still need a more informative selection rule or a different search.
