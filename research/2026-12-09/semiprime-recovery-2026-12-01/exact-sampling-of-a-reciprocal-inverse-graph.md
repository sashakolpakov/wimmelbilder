# Exact sampling of a positive reciprocal reading on the complete inverse graph

Let \(N\ge3\) be odd and let \(M=2^m>N\). The complete canonical inverse graph has one word
\[
 (x,y_x),\qquad 1\le x<M\text{ odd},\qquad
                  y_x=[Nx^{-1}]_M\in\{1,3,\ldots,M-1\}.
\]
Use
\[
 W(x)=\frac1{x^3y_x},\qquad S=\sum_{x\text{ odd}}W(x).        \tag{1}
\]
There is an exact sampler for the normalized law \(W/S\) with expected bit work polynomial in \(m+\operatorname{bitlen}N\). It also gives an exact Bernoulli coin with parameter \(NS/C\), where the public rational constant is
\[
                              C=\frac32-\frac1M.              \tag{2}
\]
No global sum, product-class list, or factor of \(N\) is required. This supplies normalized sampling and coarse integration; fine approximation of \(S\) is a different operation.

## A public positive envelope

Every canonical word has \(xy_x=N+kM\) with an integer \(k\ge0\): the product is positive, congruent to \(N\), and \(0<N<M\). Consequently
\[
                              NW(x)\le x^{-2}.                \tag{3}
\]
Set \(e_1=1\). For \(k=1,\ldots,m-1\), assign \(e_x=2^{-2k}\) to each odd word in \([2^k,2^{k+1})\). There are \(2^{k-1}\) such words, so
\[
 \sum_x e_x=1+\sum_{k=1}^{m-1}2^{-k-1}=C,\qquad
                              NW(x)\le e_x.                  \tag{4}
\]
Sample \(x\) from the explicit law \(e_x/C\), compute \(y_x\) by modular inversion, and accept with probability
\[
                              \frac{N}{x^3y_xe_x}.            \tag{5}
\]
The bound in (4) makes this a legal rational coin. Its accepted, unnormalized mass at \(x\) is exactly \(NW(x)/C\). Thus the accepted word has law \(W/S\), and the total acceptance probability is \(NS/C\).

The word \(x=1,y=N\) is always present and contributes \(1/N\) to \(S\). Therefore
\[
                        \frac{NS}{C}\ge\frac1C>\frac23.       \tag{6}
\]
The expected number of trials is at most \(C<3/2\). This reference is deliberately the known endpoint; the statement does not claim a constant probability of a proper factor.

## Exact fair-bit implementation and bit invoice

The envelope masses have an exact finite rational normalization. Put
\(D=MC=3M/2-1\). In the distribution of blocks, the singleton \(x=1\) has integer mass \(M\), and block \(k\) has integer mass \(2^{m-k-1}\), all divided by \(D\). Draw an integer uniformly from \(0,\ldots,D-1\) using fair-bit rejection, locate its block, and then choose an odd word uniformly within that block. A sequential search over the \(m\) block endpoints is already polynomial work; no word list is written.

For a block word, (5) is the exact rational probability
\(N2^{2k}/(x^3y_x)\); at \(x=1\), it equals one. Numerator and denominator have \(O(m+\operatorname{bitlen}N)\) bits. A uniform integer below the denominator, again by fair-bit rejection, implements the coin exactly. Modular inversion, all products, and both finite random-integer draws have polynomial bit cost. Combining this with (6) proves the expected-polynomial sampler and the exact acceptance coin. It does not rely on random real numbers, logarithmic comparisons, or a numerically expanded power.

## A deterministic coarse cubature

For an integer \(T\ge1\), sum the explicit point readings at odd \(x\le T\), stopping at \(M-1\), and call the result \(S_T\). Equation (3) gives
\[
                    0\le S-S_T\le\frac1N\sum_{x>T}x^{-2}
                                   \le\frac1{NT}.             \tag{7}
\]
As \(S\ge1/N\), choosing \(T\ge1/\varepsilon\) gives relative error at most \(\varepsilon\). This is a deterministic FPTAS, polynomial in \(1/\varepsilon\), \(m\), and the input length. It is not a fine-precision algorithm polynomial in \(\log(1/\varepsilon)\). Exact rational addition of the written point terms is sufficient: its total denominator bit length is at most the sum of the individual denominator bit lengths, polynomial in the number of evaluated points and \(m\). Certified finite-precision positive addition is another implementation.

## Fine accuracy and proper-pair conditioning remain distinct

For a false canonical word, \(xy_x\ge N+M>M\), so
\[
            W(x)\le\frac1{Mx^2},\qquad
                 \sum_{xy_x\ne N}W(x)<\frac2M.                \tag{8}
\]
The exact-pair contribution is
\[
              \sum_{x\mid N}\frac1{Nx^2}
                            =\frac{\sigma_2(N)}{N^3}.         \tag{9}
\]
For example, if \(M=2^{3L+6}\), \(L=\operatorname{bitlen}N\), then (8) gives the strict normalized error \(N^3\sum_{xy_x\ne N}W(x)<1/32\). An additive \(O(N^{-3})\) estimate of \(S\) would therefore recover the intended fine divisor statistic after the appropriate rounding. The acceptance coin instead requires additive accuracy \(O(N^{-2})\) in its parameter to give that estimate; constant-cost generation of the coin does not supply this accuracy for free.

On balanced distinct semiprimes \(N=pq\), with \(p,q\) comparable to \(\sqrt N\), the two proper exact words have total mass
\[
                    \frac1{Np^2}+\frac1{Nq^2}=\Theta(N^{-2}).
\]
For the large modulus just specified, \(S=\Theta(N^{-1})\), while false mass is \(O(N^{-3})\). Thus the exact global sampler outputs a proper exact word with probability \(\Theta(N^{-1})\). Conditioning this sampler simply by rejecting the two known exact endpoints \((1,N),(N,1)\) takes \(\Theta(N)\) original draws in this family. This is a calculation for this acquired sampler and rejection rule, not a general sampling or factoring lower bound.

The low-precision affine-feature primitives can acquire further individually written inverse-affine coset conditionals. They do not, merely by normalizing those conditionals, supply the fine total over all cosets or the rare proper-pair normalizer. The positive operations proved here are the exact normalized global sampler, its public acceptance coin, and the coarse deterministic cubature for the actual reciprocal weight (1).
