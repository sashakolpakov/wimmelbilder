# Finding a multiple from a binary distance reading

Let \(N=pq\) with distinct odd primes, with \(p\) named by the public character-table source. The [previous strip sampler](conditional-frequency-strips-and-divisor-multiples.md) compared the Fourier laws of intervals shifted relative to one another. For the decoder below the first bin is always zero, the second has two outcomes, and constant accuracy in its mean suffices. The width required for a quarter-time algorithm is larger than the one for which this binary measurement has been implemented.

## A signed distance on the side of a triangle

Take an even integer \(U\ge16\), with \(8U\le p\). Use two copies of the interval \(0,\ldots,U-1\), with relative offset \(d\bmod N\). In the random-start averaged power law, condition on the zero horizontal bin. Encode the other, binary Fourier bin by \(+1,-1\). Define \(\operatorname{dist}(d,p\mathbb Z)\) as distance to the nearest ordinary multiple of \(p\). The exact mean for the nonzero-harmonic character comparison law is
\[
 S(d)=\frac{T(d)-a}{1-a},\qquad
 T(d)=\max\!\left(0,1-\frac{\operatorname{dist}(d,p\mathbb Z)}{U}\right),
 \qquad a=U/p.
\]
Indeed, for a uniform harmonic including zero, the conditional mean is the sum of \((1-|r|/U)\mathbf1_{p\mid d+r}\) over \(|r|<U\), by expanding the squared horizontal geometric sum. At most one term is nonzero. The zero harmonic has conditional weight \(U/p\) and binary mean one. Removing it gives the stated formula. The available reference at \(d=2U\) has \(T(2U)=0\), so
\[
 T(d)=\frac{S(d)-S(2U)}{1-S(2U)} .
\]
If both means are read to error at most \(1/256\), the reconstructed \(T\) has error at most \(2/255<1/32\). This uses \(1-S(2U)\ge1\) and \(0\le T\le1\).

Draw a uniform integer \(B_0\) in \([0,N)\). With probability exactly \((2\lfloor U/4\rfloor+1)(q-1)/N\), it lies within \(U/4\) of an integer \(L\) divisible by \(p\) whose gcd with \(N\) is \(p\). The relevant neighborhoods of \(p,2p,\ldots,(q-1)p\) are disjoint and contained in the draw range. The algorithm can proceed on every seed.

At step \(i\) let \(e_i=B_i-2^i L\), an unknown signed integer. When \(|e_i|\le U/4\), the offset \(d_i=B_i+U/2\) has
\[
 T(d_i)=1/2-e_i/U .
\]
Compute \(\widehat e_i=\operatorname{round}(U(1/2-\widehat T(d_i)))\) and keep the unreduced integer \(B_{i+1}=2(B_i-\widehat e_i)\). Only the queried offset needs reduction modulo \(N\). The new error is at most \(2(U/32+1/2)\le U/4\). Clip estimated triangular values to \([0,1]\) to bound work on all seeds. After \(j=\lceil\log_2 U\rceil+1\) steps, round \(B_j/2^j\) and verify its gcd with \(N\).

Independent binary draws with mean within \(1/1024\) of \(S(d)\), uniformly at each requested \(d\), suffice. Averages of \(O(\log(2+j))\) draws per step, including the baseline, keep the total probability of any estimation error larger than \(1/256\) below \(1/4\) on each trial by Hoeffding's inequality. This holds at adaptive offsets conditional on the earlier readings. A good seed then succeeds with probability at least \(3/4\); a failed seed costs the same bounded number of steps. Thus the expected number of draws is \(O((p/U)\log(2U)\log\log(4U))\). The decoder has no knowledge of the favorable seeds or of \(p\).

The compact-table comparison applies to this mean. With the notation of the previous proof, completing the \(p\)-harmonic makes the conditioning mass \(1/U\) for every \(q\)-shift. After removing the zero harmonic, the mass from the unshifted component is exactly \((1-1/q)(1-a)/U\) in the completed ensemble before renormalization. All shifted components together contribute at most \(1/(qU)\). The unshifted, nonzero component is precisely the law used for \(S\). The resulting mean error including the start normalization and table approximation is \(O(1/[q(1-a)]+1/U+\sqrt{UN2^{-t}})\) for \(t=\lceil2\log_2 N\rceil\). Here the desired distribution averages over tables and starts before conditioning on its output bin. The decoder requests fresh independent samples at each chosen offset.

In particular, writing \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), a sampler with this constant accuracy and cost \(\exp(O(Q_N))\) at some \(p\exp(-O(Q_N))\le U\le p/8\) would suffice if the width is specified or belongs to a polynomial-size public schedule. Finitely many small factors can be removed first. If only the smaller-prime orientation is covered, repeat the public naming and run bounded trials for every width, with work also bounded on the other orientations and widths. For an integer constant not supplied in the trial count, geometric scheduling and verified outputs suffice under a uniform asymptotic bound. On balanced inputs the existing unconditional binary-strip procedure reaches \(U\asymp N^{1/4}\). Its calls or early factor exits can be used in the same decoder. At that width \(p/U\asymp N^{1/4}\).

## A polynomial-work search over a rectangle of lags

A complete search can sometimes be paid even when both coordinate ranges are large. Suppose \(p,q\ge N^\beta\), \(\beta>0\) explicitly supplied, and \(X,Y\) are positive integer bounds smaller than either prime. For \(|r|<X,\ |s|<Y\), consider the lag \(r+Bs\) with known integer \(B\) reduced modulo \(N\). If
\[
                         XY\le N^{\beta^2}/4 ,
\]
one polynomial-time lattice calculation followed by rational polynomial factorization finds all primitive directions giving a proper gcd. Dividing a nonzero pair by its content preserves its gcd with \(N\) because the content is a unit. The construction homogenizes the [univariate small-root argument](https://arxiv.org/pdf/1008.1284#page=2).

Take \(m=\max(4,\lceil\log_2 N\rceil)\), and let \(k\) be the nearest integer to \(\beta(m+1)-1/2\), in the balanced application \(0\le k\le m\). For other parameters use \(0\le k\le m+1\) when minimizing the exact inequality below. Use degree-\(m\) homogeneous rows
\[
 N^{\max(k-i,0)}(x+By)^i y^{m-i},\qquad 0\le i\le m.
\]
Scale the column of \(x^j y^{m-j}\) by \(X^jY^{m-j}\). The triangular determinant is \(N^{k(k+1)/2}(XY)^{m(m+1)/2}\). Every integer combination before scaling evaluates at a qualifying pair to a multiple of the relevant prime to power \(k\). LLL and Cauchy–Schwarz bound the absolute evaluation of the first reduced polynomial by
\[
 \sqrt{m+1}\,2^{m/4}N^{k(k+1)/(2(m+1))}(XY)^{m/2}<N^{\beta k}.
\]
For the displayed area bound the strict inequality follows from
\(2\beta k/m-k(k+1)/(m(m+1))\ge\beta^2-\beta(1-\beta)/m\), by completing the square and rounding \(k\). The slack \(4^{-m/2}\) absorbs the LLL and rounding factors. Thus the polynomial vanishes over the integers. Dehomogenize at \(y=1\), list its rational roots, check their primitive coordinates and gcds, and inspect the direction \(s=0\) separately. All bit lengths and the degree are polynomial in \(\log N\). For balanced inputs \(\sqrt N/2\le p,q\), taking \(\beta=1/2-2/\lceil\log_2 N\rceil\) permits \(XY\le N^{1/4}/16\) for sufficiently large \(N\).

## Prescribing both coarse readings

Here is a positive consequence at that area scale. Use the rectangle \(x+By\), \(0\le x<X,\ 0\le y<Y\), with \(B\ge X\) and \(B(Y-1)+X-1<N\). These conditions give distinct addresses modulo \(N\). If the lattice search finds no proper divisor, they are also distinct modulo \(p\). Their covariance for uniform harmonics modulo either modulus is the identity. In the padded comparison law the joint frequency distribution is therefore exactly uniform. **For these fine bin outputs alone, uniform refinement of any prescribed pair of coarse bins already suffices.** This conclusion avoids generating any of the \(XY\) entries.

There is also a way to recover the *public* latent phase distribution under two simultaneous bin conditions, should an additional Fourier measurement depend on it. Prescribe residues \(a\bmod u\) and \(c\bmod v\) of the two bin labels with \(u\mid X,\ v\mid Y\). For \(D_t(z)=t^{-1}\sum_{i<t}\exp(2\pi iiz)\), the likelihood for a public harmonic \(j\bmod N\) is
\[
 |D_u((X/u)j/N-a/u)|^2\,
 |D_v((Y/v)Bj/N-c/v)|^2 .
\]
Its sum over \(j\) is exactly \(N/(uv)\) by injectivity applied to the coarsened grid. The same sum holds for arbitrary real replacements of the two frequency centers. For simplicity take \(X,Y\) dyadic so that \(X/u\) is invertible modulo odd \(N\).

For a factor of length \(H\) use the dyadic envelope of height one at \(z=H\|\theta\|\le1\), and \(4^{-l}\) at \(2^l<z\le2^{l+1}\). It majorizes \(|D_H(\theta)|^2\). In turn this envelope is at most \(25\pi^2/4\) times \(|D_H(\theta)|^2+|D_H(\theta-1/(2H))|^2\). The two squared numerators sum to one and the two sine denominators times \(H\) have absolute values at most \(\pi(z+1/2)\), with limiting values used at zeros. Thus the product envelope sums to at most an absolute constant times \(N/(uv)\).

Sample a pair of shells proportional to its envelope weight times its exact population. Each shell splits into a bounded number of ordinary intervals for a modular linear function of \(j\). Change variable to \((X/u)j\bmod N\); intersections impose an interval on the new index and an interval on its fixed multiple modulo \(N\). Two Euclidean floor sums count these constraints, and prefix counts give uniform rank selection. There are polynomially many shell pairs in \(\log N\). Rejection against the true likelihood takes bounded expected proposals, with polynomial bit work at total variation tolerance \(\epsilon\), since positive envelope heights are at least \((XY)^{-2}\). The calculation draws the public posterior even for events of probability \(1/(uv)\). Transferring any subsequent reading to the hidden-prime law requires checking its enlarged covariance or separately controlling its conditional error.

For a prescribed coarse pair with at least one nonzero coordinate, the \(j=0\), unshifted term of the character comparison vanishes identically. In the completed model all \(q\)-shifts give conditioning probability \(1/(uv)\) by injectivity modulo \(p\). Thus shifted contamination after deleting \(j=0\) is at most \(1/(q-1)\). The same direct-sum projection argument from the previous note transfers the actual output-bin refinement at error \(O(1/q+1/X+\sqrt{uvN2^{-t}})+\epsilon\). This is a statement about output bins. Public and private latent harmonics can still differ.

The search makes both coordinate widths of order \(N^{1/8}\) affordable in polynomial work on balanced inputs. For a generic slope, compulsory collisions from the number of addresses begin only after the area exceeds \(p\). The conditional distance decoder identifies a separate route to quarter time if the arithmetic source can provide a wider, two-strip measurement.

## How often a fresh subgroup slope gives a divisor

The lattice test itself has a quantified positive success event at its affordable width. Draw \(B\) from the [available subgroup](a-labelled-sample-for-one-mixed-root.md), so its residue is uniform among nonzero squares at \(p\) and independently uniform among units at \(q\). Take \(1\le a,b\le M\) with \((M+1)^2\le N^{\beta^2}/4\) and \(M^2<\min(p,q)\). Inspect directions \((-a,b)\). At least \(M^2/2\) pairs have equal signs at \(p\), by counting the two sign classes on the same interval. Nonprimitive pairs account for at most
\[
 M^2\sum_{\ell\ {\rm prime}}\ell^{-2}
 \le M^2\left(\frac14+\sum_{j\ge1}(2j+1)^{-2}\right)
 = M^2\left(\frac{\pi^2}{8}-\frac34\right)<\frac{M^2}{2}.
\]
Thus at least \(cM^2\) primitive ratios \(a/b\), \(c=5/4-\pi^2/8>0\), qualify as squares at \(p\), without an equidistribution assumption. They are distinct modulo \(p\): the absolute value of a nonzero cross determinant is less than \(M^2<p\). If \(B\) hits one at \(p\), its independent coordinate avoids the same ratio at \(q\) with probability \(1-1/(q-1)\). This gives a proper gcd with probability at least \(2cM^2(1-1/(q-1))/(p-1)\). The whole signed box has \(O(M^2/p+M^2/q)\) hit probability by the local point-mass bound. For comparable \(p,q\) and \(M\asymp N^{1/8}\) within the proved area, the actual fresh-slope factor probability is therefore \(\Theta(N^{-1/4})\). This checks an attainable incidence for the paid search and quantifies the remaining loss for this particular slope distribution.

## Checks

On \(N=1000003\cdot1000033\), \(X=Y=8\), \(B=(1000003+2)/3\), the 41-dimensional integer lattice, rational-root extraction and complete primitive-box enumeration agreed on the single direction \((-2,3)\) up to sign. For the public posterior an independent 96-bin enumeration agreed with conditional refinement to maximum floating-point discrepancy below \(9\cdot10^{-16}\). A separate exact rational replay on five small moduli exercised 3,816 doubling tracks with deliberately perturbed baseline and offset means. Every track stayed in its required interval and returned its initial multiple. This replay tests the decoder given controlled mean estimates.
