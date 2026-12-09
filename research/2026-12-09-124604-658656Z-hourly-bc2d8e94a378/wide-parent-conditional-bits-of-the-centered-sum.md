# Exact child decisions in wide intervals of the centered sum

Let \(n>1\) be odd, \(L=\lceil\log_2(2n)\rceil\), \(s=\lceil\log_2(4L)\rceil\), \(b=2^{-s}\), and \(e_n(t)=\exp(2\pi i t/n)\). Given a parent interval \(I\) of length \(H\) and a contained child \(C\) of size \(h\), we sample the bit for membership in \(C\) conditional on membership in \(I\). For ordinary half-intervals the algorithm takes expected polynomial bit work at every address if \(n^{2/3+\delta}\le H\le n^{1-\delta}\), for each fixed \(\delta>0\). For alternate sites the same result extends from \(n^{2/3+\delta}\) through \(n\). Neither result needs the prime count. With the count supplied and at most four, a separate algorithm reaches \(H\ge n^{2/3}\) even for binary unit strides; with at most two it reaches \(H\ge\sqrt n\). The question and the conditional constructions arose in joint discussion with ROOT.

## The conditional law

Use the sum modulo \(n\) of \(s\) independent centered digits whose phases cancel. Its density relative to uniform, the squared-root sign expansion, and its realization by independent unit-low norm observations are given in [Recovering mixed Fourier frequencies from uniform-address scores](mixed-fourier-frequencies-from-uniform-address-scores.md). Explicitly,
\[
 f(t)=\sum_{k\in\mathcal A} b^{a(k)}e_n(kt),\qquad
 \mathcal A=\{k\bmod n:k(k-2)(k+2)=0\bmod n\}.
\]
Each whole prime power dividing \(n\) receives one of the three labels \(0,\pm2\), and \(a(k)\) counts the nonzero labels. The three choices are distinct at every odd prime. Consequently \(S=\sum_k b^{a(k)}=(1+2b)^{\omega(n)}<2\), where the sum runs over \(\mathcal A\). The real product formula gives \(f(t)\ge(1-2b)^{\omega(n)}\ge1-2b\omega(n)\ge1/2\). Write
\[
 q=h/H,\quad \mu=H^{-1}\sum_{t\in I}f(t),\quad
 T_k=H^{-1}\left(\sum_{t\in C}e_n(kt)-q\sum_{t\in I}e_n(kt)\right).
\]
The target probability \(P\) satisfies \(\mu(P-q)=\sum_k b^{a(k)}\Re T_k\), and \(T_0=0\). In the first algorithm assume \(1/3\le q\le2/3\), as for either half of any parent with \(H\ge2\).

## A rare factorization with a bounded correction

Suppose a positive rational bound \(E\) on \(\max_{k\in\mathcal A}|\Re T_k|\) is available, with polynomial bit length. Let \(F(n)\) bound the expected cost of complete verified factorization. The child bit costs
\[
                 \operatorname{poly}(L)+\min(1,12E)F(n)
\]
in expectation for the intervals treated below, including arithmetic on their ordinary \(O(L)\)-bit parameters and bounds. Open a gate with probability \(\theta=\min(1,12 E)\). On a miss use a \(q\)-coin. On a hit obtain the factors. If \(\theta=1\), draw a uniform \(t\) in \(I\), accept with probability \(f(t)/2\), repeat to acceptance and report \(t\in C\). This takes at most four proposals in expectation.

For \(\theta<1\), use the factors to draw one \(k\) with probability \(b^{a(k)}/S\) by independent local choices of weights \(1,b,b\) and CRT. Independently draw \(t\) by the preceding rejection on \(I\), then draw \(J\) with probability \(1/(2f(t))\) of one. Thus \(\mathbb E J=1/(2\mu)\). The random variable \(V=2J S\Re T_k\) has mean \(P-q\) and \(|V|\le4E\). On this branch output one with probability \(q+V/\theta\), which lies in \([0,1]\). Mixing the two branches gives exactly \(P\). This construction uses just one sampled frequency after factorization. Known factors give \(f(t)\) by a product of \(\omega(n)\) real cosine factors. To evaluate an interval sum use the finite geometric formula, with the zero-frequency limit taken separately. Every nonzero denominator has magnitude at least \(4/n\). Certified dyadic evaluation and independent binary uniform comparisons therefore cost expected polynomial bit work, also allowing \(O(\log(2+1/E))\) guard bits for the final rescaling. Termination follows since a uniform fraction meets a fixed comparison boundary with probability zero.

For an ordinary cyclic parent and consecutive half-child, put \(G=\lfloor n^{1/3}/8\rfloor\), handling bounded small \(n\) by direct enumeration. For \(k\ne0,\pm2\) the integer cubic at the least signed representative is a nonzero multiple of \(n\), hence \(\|k\|_n>G\). More generally, with unit stride \(d=1\) or \(2\), the nonpublic \(z=[dk]_n\) has the same property for \(z(z-2d)(z+2d)\) using its signed representative, giving \(\|dk\|_n>G\) for large \(n\). A progression with that stride has character sum of modulus at most \(n/(2G)\) on every nonpublic mode. Thus \(2n/(HG)\) bounds the nonpublic contribution to the maximum defining \(E\), even when the child uses every second site.

At the public modes \(k=\pm2\), subtract a common phase at the start of \(I\). Its variation on \(I\) is at most \(4\pi H/n\), so \(32H/n\) bounds \(|T_k|\). For a contiguous half-child and \(H\) near \(n\) there is also a bound \(4(n-H+1)/H\). The full period sums to zero, and a string of \(\lfloor n/2\rfloor\) sites at frequency two has geometric sum of modulus at most one, by the sine formula. Extending or shortening either sum costs at most one per site. For an alternate-site child, pair adjacent even and odd sites. For even \(H\) their weights in the contrast are \(+1/2,-1/2\) and the paired phases differ by at most \(4\pi/n\). An unpaired site and the correction from \(1/2\) to \(q\) cost at most two in the unnormalized contrast for odd \(H\). Hence \(8/n+2/H\) suffices. Adding the applicable public bound to \(2n/(HG)\) gives an explicit rational \(E\).

Complete factorization with \(F(n)=n^{o(1)}\) gives the expected-polynomial ranges stated above. The estimates hold for prescribed addresses and therefore also for a uniformly supplied parent address. Arbitrary binary strides can move a mixed mode to low frequency; the small-stride cubic gap just used requires the stated strides. [Lenstra and Pomerance, complete factorization in §10](https://www.cs.umd.edu/~gasarch/TOPICS/factoring/rigorous.pdf#page=28)

## Root windows at a supplied prime count

Supply \(r=\omega(n)\le4\). Now \(I\) and \(C\subseteq I\) may each be a progression interval with its own supplied unit stride, offset and length. A fixed number of explicitly disjoint progression pieces per set also suffices. The algorithm uses expected
\[
 \left(1+\frac{n}{H n^{1/d}}\right)\operatorname{poly}(L)
 \quad\text{bit work},\qquad
 d=2\ (r\le2),\quad d=3\ (3\le r\le4).
\]
Here the child may have any size. For \(r=1\) one can instead list the three global labels directly. The two-interval result applies when the parent and the child themselves have the displayed representations. Intersections producing many progression pieces require an additional representation or sum.

For a progression of unit stride \(u\), the geometric frequency is \(z=uk\). Its support is contained in the roots of the monic cubic \(z(z-2u)(z+2u)\bmod n\). When \(r\le2\) the three monic quadratics obtained by choosing two of its different linear factors cover the entire support, since at most two labels occur across the prime powers. To list the relevant \(k\) with \(\|uk\|_n\le D\), tile the signed \(z\)-range by intervals of radius at most \(n^{1/d}/32\) and translate the polynomial on each tile. The univariate full-modulus small-root theorem lists all roots on each tile in polynomial bit work, taking its slack parameter \(1/L\); multiplication by \(u^{-1}\) and the original cubic test then recover the desired addresses. This costs \((1+D/n^{1/d})\operatorname{poly}(L)\) for fixed \(d\). This uses the window method for even powers of the square-modulus Kloosterman sum. [Short frequency windows](short-frequency-windows-in-square-modulus-kloosterman-powers.md) [Coppersmith, univariate modular theorem](https://static.aminer.org/pdf/PDF/000/192/854/finding_a_small_root_of_a_univariate_modular_equation.pdf#page=5)

For each retained \(k\), the active unitary divisor is \(E_k=n/\gcd(k,n)\) and its count \(a(k)=\omega(E_k)\) is computable. One and prime powers on either side have recognizable counts zero and one. If neither side has either count, \(r=4\) forces two on both sides. [Exact coefficients up to four primes](exact-centered-norm-tests-with-up-to-four-distinct-primes.md)

Take the union of the window lists over the strides of both sets, retaining the zero frequency throughout. On an omitted address every geometric sum on one of the pieces has modulus at most \(n/(2D)\). Since \(S<2\), both \(\mu\) and \(\nu=H^{-1}\sum_C f\) have truncation error at most \(J n/(HD)\) if each set uses at most \(J\) pieces. Add outward rounding error of the same order. Intersect the intervals with \(1/2\le\mu\le2\) and \(0\le\nu\le2\), divide to enclose \(P=\nu/\mu\) in \([0,1]\). The resulting interval has length \(O(\min(1,J n/(HD)))\). Arithmetic costs polynomially many bits per retained term, as in the preceding geometric evaluations.

Compare this enclosure with one independent uniform binary fraction throughout. Start at \(D\) of order \(n^{1/d}\), double up to \(\lfloor n/2\rfloor\) and stop when the bit is decided. At each intermediate stage read enough uniform digits for uncertainty at most \(n/(HD)\). The probability of reaching a subsequent doubled stage is \(O(\min(1,Jn/(HD)))\) for the preceding \(D\), since ambiguity requires the uniform number to lie that close to the fixed \(P\). Multiplying by the next window cost and summing \(O(L)\) stages proves the bound. At the full window only \(3^r\le81\) terms remain; continue with successively finer dyadic guards. The unconditional \(O(2^{-t})\) ambiguity probability at \(t\) fractional bits pays their polynomial arithmetic cost. All constructions return a child decision. They give a conditional draw of the full site only if the further decisions needed to locate it are also priced.
