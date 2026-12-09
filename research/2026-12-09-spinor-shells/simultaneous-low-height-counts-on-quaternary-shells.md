# Simultaneous low-height counts and sampling on quaternary shells

Fix an odd integer \(n\ge3\) and a positive numerical bound \(B\). For every \(1\le D\le B\) with \(4\mid nD+1\), put \(H(D)=(nD+1)/4\). Consider the signed, ordered integer points
\[
                  z^2+n(x_1^2+x_2^2+x_3^2)=H(D).
\]
All ordinary counts, and all counts with \(\gcd(z,x_1,x_2,x_3)=1\), can be computed together in \(O(B\,\operatorname{polylog}(2nB))\) deterministic bit work. For any specified \(D\) in this range, one can also sample either law exactly uniformly, or report an empty shell, in the same expected bit bound. Entries with nonintegral height may be returned as zero. The input \(n\) can be unfactored.

## Square tests and the ordinary counts

Write \(s=x_1^2+x_2^2+x_3^2\). Every point has \(z\ne0\) and
\[
          k=(4z^2-1)/n\ge1,\qquad D=k+4s.
\]
Indeed the shell equation gives the integer \(k=D-4s\), and \(z=0\) would force \(n\mid1\). For each \(1\le k\le B\) test whether \(1+nk\) is an even square by an integer square root. On success record \(z_k=\sqrt{1+nk}/2>0\) and set \(A_k=2\) for its two signs. Otherwise set \(A_k=0\). These \(B\) tests involve \(O(\log(2nB))\)-bit integers.

Let \(r_i(t)\) count signed, ordered representations of \(t\ge0\) by \(i\) squares, including \(r_i(0)=1\). Write \(S=\lfloor B/4\rfloor\). The tables through \(S\) for \(i=1,2,3\) are the truncated coefficients of \(\Theta(X)^i\), where \(\Theta(X)=1+2\sum_{1\le u\le\sqrt S} X^{u^2}\). The whole-shell count at \(D\) is the coefficient of \(X^D\) in
\[
       \left(\sum_{k=1}^B A_kX^k\right)
       \left(\sum_{t=0}^S r_3(t)X^{4t}\right).                 \tag{1}
\]
The nonnegative products can be computed by packing coefficients as digits in a power-of-two base greater than \(16(B+2)^4\), multiplying integers, and unpacking digits. Indeed the total coefficient sum of a theta power here is at most \((1+2\sqrt S)^3\), and the first factor in (1) has total mass at most \(2B\). The same bounds apply to the shortened products below. They prevent carries even in the untruncated arithmetic. Each product on arrays of length \(M\) costs \(O((1+M)\operatorname{polylog}(2B))\) bit operations. [Harvey and van der Hoeven, integer multiplication](https://annals.math.princeton.edu/2021/193-2/p04)

## Primitive counts in arithmetic progressions

For a successful \(k\) and a positive residual \(s\), the number of triples giving a primitive quaternary point over the specified positive first coordinate \(z_k\) is
\[
       \sum_{a\mid z_k,\ a^2\mid s}\mu(a) r_3(s/a^2).           \tag{2}
\]
This is Möbius inversion on the common divisors of all four coordinates. Since \(s>0\), only \(a\le\lfloor\sqrt S\rfloor\) occur. Compute their Möbius values by a sieve. If \(s=0\), the sole triple is zero, and primitive points occur just when \(z_k=1\). Initialize the primitive count at \(D=k\) with \(A_k\) for such entries. The following convolutions use only strictly positive residuals.

For a successful \(k\), the condition \(a\mid z_k\) is exactly \(nk\equiv-1\pmod{4a^2}\). This follows from \(4z_k^2=1+nk\), including even \(a\). Omit \(a\) when \((n,2a)>1\) since there are no solutions. Otherwise put \(q_a=4a^2\) and take the unique representative \(k_a\in[1,q_a]\) of \(-1/n\bmod q_a\). Only \(k=k_a+q_ai\) can contribute. Substituting \(s=a^2t\) gives \(D=k_a+q_a(i+t)\). If \(k_a\le B\), put \(J_a=\lfloor(B-k_a)/q_a\rfloor\) and form the product
\[
       \left(\sum_{i=0}^{J_a} A_{k_a+q_ai} X^i\right)
       \left(\sum_{t=1}^{J_a} r_3(t) X^t\right).                \tag{3}
\]
For each \(0\le j\le J_a\), add \(\mu(a)\) times its coefficient at \(j\) to the count at \(D=k_a+q_aj\). This includes both signs of \(z_k\). Formula (2) proves that the final counts are nonnegative and exact. For example, at \(n=3,D=5\) the twelve points with \(z=\pm1\) and residual one are primitive, while the two points with \(z=\pm2\) and residual zero contribute only to the ordinary count.

Over all \(1\le a\le\sqrt S\), the sum of the lengths of the two input arrays and of their full products is
\[
                O\left(\sum_{a\le\sqrt S}(1+B/(4a^2))\right)
                  =O(B).
\]
Together with the square tests this proves the claimed joint cost. Each signed partial sum has only \(O(\log(2B))\) bits by the preceding coefficient bounds and the number of summands. All indexed lookups and scatter additions can alternatively be made by sorting records on the coefficient index and merging. This costs only logarithmic overhead and avoids expanding any short array to length \(B\) for each \(a\).

## Exact normalization, first coordinate and completion

Fix \(D\). To recover the weights of *individual* signed-root pairs at this height, initialize the zero-residual contribution for \(k=D\) under the chosen law. In the ordinary case scan successful \(k<D\) with \(D-k\) divisible by four and use the weight \(A_k r_3((D-k)/4)\). In the primitive case use the same progressions as (3). For each \(a\) with \(D\equiv k_a\bmod q_a\), visit \(k=k_a+q_ai<D\) and add
\[
                    A_k\mu(a)r_3((D-k)/q_a)
\]
to the weight for that \(k\). Their total number of visits is \(O(B)\) by the same sum of lengths. These final weights count physical completions, so sampling uses nonnegative integers. A zero total certifies emptiness. Otherwise draw an exact uniform integer below their sum, select \(k\) by cumulative weights, and give \(z_k\) an independent fair sign.

It remains to sample the ternary completion at this \(z\) and \(s=(D-k)/4\). The all-zero triple is forced at \(s=0\). For \(s>0\), assign each signed first coordinate \(|u|\le\sqrt s\) the ordinary weight \(r_2(s-u^2)\). For the primitive law, set \(d_u=s-u^2\). If \(d_u=0\), use the weight \(\mathbf1_{\gcd(z,u)=1}\). If \(d_u>0\), use
\[
             \sum_{a\mid z,\ a\mid u,\ a^2\mid d_u}
                          \mu(a)r_2(d_u/a^2).                    \tag{4}
\]
Evaluate all such weights together by looping over \(a\le\sqrt s\) dividing \(z\), tested by division, and visiting the signed multiples of \(a\) in the \(u\)-range. The work is \(O(\sqrt{1+B}\log(2B))\) visits, since the count for one \(a\) is at most \(1+2\sqrt s/a\). Draw \(u\) by its resulting integer weights.

For the next signed coordinate \(v\) use the same rule on \(d_u\), with \(r_1\) replacing \(r_2\) and common divisor condition \(a\mid z,u,v\). When \(d_u-v^2=0\), the primitive weight is \(\mathbf1_{\gcd(z,u,v)=1}\). At positive remaining squared norm, the final coordinate has two equally likely signs whenever that norm is a square, and at zero it is forced. These weights at each stage are counts of the corresponding completions, so the product of conditional probabilities is exactly the reciprocal of the full shell count under the chosen law. Sequential integer draws have expected polynomial bit overhead without an inverse-mass factor. This includes primitive quaternary points whose last three coordinates have a nontrivial common divisor coprime to \(z\).

## Range covered by the low heights

On the height-search family one has \(D=n+6-16j\). Thus the algorithm handles all positive tail heights with \(D\le B\) together. The single always-nonempty split height \(j=1\) for odd inputs with at least two distinct prime divisors has \(D=n-10\). Substituting that value into this particular invoice gives a numerical cost in \(n\). [Quaternary shells and height search](quaternary-shell-emptiness-and-height-search.md)

There is also a count of the inputs on which the low heights can furnish a point. For \(X\le n\le2X\) and any nonempty shell with \(D\le B\), some odd integer \(k\le B\) and even positive integer \(w=2|z|\le\sqrt{2Xk+1}\) satisfy \(w^2\equiv1\pmod k\). For each such \(k\) there are at most \(\tau(k)\) residue classes by the odd prime-power root classification and CRT, also covering \(k=1\). Each class supplies at most \(1+\sqrt{2Xk+1}/k\) integers \(w\), each determining \(n\). Hence the number of covered inputs, even allowing \(D\) to depend on \(n\), is
\[
                O\big((\sqrt{XB}+B)\log(2B)\big).
\]
Here \(\sum_{k\le B}\tau(k)\le B(1+\log B)\) counts factor pairs, and partial summation gives \(\sum_{k\le B}\tau(k)/\sqrt k=O(\sqrt B\log(2B))\). Taking two distinct primes between \(\sqrt X\) and \(\sqrt{2X}\) already gives \(\gg X/(\log X)^2\) balanced semiprimes in this interval by the prime number theorem. For \(B=X^{o(1)}\) the fraction of balanced semiprimes having a point at any covered height is therefore at most \(X^{-1/2+o(1)}\). [Prime number theorem, DLMF 27.2.3](https://dlmf.nist.gov/27.2.E3)
