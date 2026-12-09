# Counting and sampling reflected binomial product failures on translated progressions

Let \(n=pq\) for distinct odd primes \(p<q\), with a supplied rational bound \(q/p\le R\). Write \(C_u=\binom{2u}{u}\) and \(S_n=\{0<u<n:n\nmid C_u C_{n-u}\}\). Suppose \(u_j=A+wj\), \(0\le j<H\), is a supplied arithmetic progression of interior sites and \(\gcd(w,n)=1\). Without the prime factors as input, one can count \(S_n\) on this progression exactly and draw a uniform member when the count is positive. The count and empty-set decision are deterministic. Including the exact draw, the expected bit cost is
\[
             O\!\left(\left(1+\frac{H\sqrt R}{n^{1/4}}\right)
                     \operatorname{poly}(L)\right),
\]
where \(L\) is the total input bit length. In particular, for fixed \(R\) a progression with \(O(n^{1/4})\) entries costs polynomial bit time even if it contains just one failure. This also applies to ordinary intervals by taking \(w=1\). The progression is supplied; the cost of finding a progression that contains a failure is a separate question. [Definition and global count of reflected product failures](factoring-from-failures-of-a-reflected-binomial-product.md)

## Finding a prime contact anywhere in a tile

We may replace \(R\) by \(\min(R,n)\). An empty progression has count zero. If \(w<0\), reverse its order, and handle a singleton directly by gcd and the carry test below. Work in the index coordinate \(j\). At a tile center \(j_0\), form the public residue \(a=[A w^{-1}+j_0]_n\). For \(j=j_0+x\) and either prime \(r\mid n\),
\[
        r\mid u_j\qquad\Longleftrightarrow\qquad r\mid x+a .
\]
The multiplier \(u_j/r\) can be arbitrary. Both primes have size at least \(\sqrt{n/R}\). Put \(V=\lfloor n^{1/4}/(32\sqrt R)\rfloor\), computable by integer comparisons after clearing the denominator of \(R\). For \(V\ge1\) use consecutive tiles of at most \(2V+1\) indices and a middle index of each as its center.

Here is the lattice estimate with the smaller prime included. Let \(\ell=\lceil\log_2(n+1)\rceil,\ t=\ell+2,\ d=2t\). Use coefficient rows of the following polynomials after substituting \(Vx\) for \(x\):
\[
 n^{t-i}(x+a)^i\quad(0\le i<t),\qquad x^j(x+a)^t\quad(0\le j<t).
\]
The degrees are \(0,\ldots,d-1\), so the lattice determinant is \(n^{t(t+1)/2} V^{d(d-1)/2}\). LLL returns a nonzero integer combination \(G(Vx)\) whose coefficient norm is at most \(2^{(d-1)/4}\) times the \(d\)-th root of this determinant. Recover the integer polynomial \(G(x)\) by unscaling. If \(|x_0|\le V\) and \(r\mid a+x_0\), every unscaled row at \(x_0\) is divisible by \(r^t\), and
\[
 \frac{|G(x_0)|}{r^t}
 \le \frac{\sqrt{2t}\,2^{(2t-1)/4}n^{(t+1)/4}V^{\,t-1/2}}{r^t}
 \le \sqrt{2t}\,2^{(2t-1)/4}32^{-t+1/2} n^{1/8}R^{1/4}<1 .
\]
For the strict inequality use \(R\le n<2^{t-2}\) and \(\sqrt{2t}\le2^{t/2}\) for \(t\ge2\). Thus \(G(x_0)=0\). Polynomial-time rational polynomial factorization lists the integer roots of \(G\). Keep only roots in the tile and test \(\gcd(A+w(j_0+x_0),n)\). A contact supplies a proper factor because the tested physical site is interior. Every tile costs \(\operatorname{poly}(L)\) bit operations, including basis construction, reduction and root verification. This uses the linear approximate-divisor lattice with a translated monic polynomial. [Explicit lattice basis and norm bound](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

At \(V=0\) use one gcd per index. In both cases the number of tests or tiles is \(O(1+H\sqrt R/n^{1/4})\), including the effect of the integer floor. Stop the search once either prime is found. If neither occurs, \(S_n\) is empty on the progression. Indeed, for \(r\mid n\) and \(r\nmid u\), the lowest digits of \(u,n-u\) are nonzero opposites modulo \(r\). One is above \((r-1)/2\), hence doubling that operand has a carry and \(r\mid C_u C_{n-u}\). Apply this at both primes.

## Exact counts after a contact

Given the split, the component failing at \(r\in\{p,q\}\) is supported on \(u=rv\), \(1\le v<s=n/r\). The two central binomials are both units modulo \(r\) exactly when every base-\(r\) digit of both \(v\) and \(s-v\) is at most \(h_r=(r-1)/2\). This follows from the carry formula for \(v_r\binom{2u}{u}\) and the shift of digits by multiplication by \(r\). The two prime components are disjoint in \(0<u<n\).

For a direct counting algorithm, compute the unique \(j_r\in[0,r)\) with \(j_r\equiv-Aw^{-1}\pmod r\). The candidate indices are \(j=j_r+r z\) in \([0,H)\). Scan these indices at both primes, testing the two digit strings at each. This visits at most \(2+H/p+H/q\le 2+2H\sqrt R/\sqrt n\) candidates, within the stated cost even for variable \(R\). Count the successful candidates and use their uniform integer rank for an exact draw in a second scan. No rejection depending on the failure count is needed.

There is a shorter calculation for long progressions and bounded \(R\). Write \(s=ar+t_0\), \(0\le t_0<r\). A pair of integers whose digits are all low adds without a carry. Hence in \(v=br+e\) one must have \(0\le b\le a\), all digits of \(b,a-b\) low, and
\[
       \max(0,t_0-h_r)\le e\le\min(h_r,t_0).
\]
Conversely these conditions make the digits of \(v,s-v\) all low. They give disjoint ordinary intervals for \(v\) indexed by admissible \(b\), clipped to \(1\le v<s\). At \(r=q\) there is only \(b=0\), and at \(r=p\) there are at most \(1+\lfloor R\rfloor\) choices before testing digits. On the progression of candidate indices, \(v=(A+w j_r)/r+w z\). Each retained interval for \(v\), together with \(0\le j_r+r z<H\), therefore gives an integer interval for \(z\) by floor and ceiling division. Add its length to the count. Choosing an interval proportionally to its length and then a uniform integer in it gives the exact conditional law. This second method costs \(O((1+R)\operatorname{poly}(L))\) after the split, independently of \(H\). The scan already proves the uniform stated bound.
