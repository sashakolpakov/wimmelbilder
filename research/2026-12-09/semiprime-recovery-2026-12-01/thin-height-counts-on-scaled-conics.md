# Thin height counts on scaled conics

The integer heights immediately above the minimum at each ordinate give an exact, computable signed reading. On balanced inputs \(N=pq\), \(X\le p<q\le2X\), a scan of the first height alone finds a mixed point for \(\gg X^{3/2}/(\log X)^3\) distinct inputs. Even after including **all** the public scales and \(X^{o(1)}\) preset height bands of width \(X^{o(1)}\), the corresponding upper bound is \(X^{3/2+o(1)}\). There are \(\asymp X^2/(\log X)^2\) balanced inputs. Thus the fraction detected by the first-height policy is \(X^{-1/2+o(1)}=N^{-1/4+o(1)}\). This is a density over a specified input family.

## The exact reading

Use \(n=\lceil\log_2(24N)\rceil,\ P=n^8\), and trial-divide through \(256P\). The public schedule chooses a prime \(64P<H<128P\), tries \(h=H^je\) with \(0\le j\le n,\ H^j\le N\) and \(e=1\) or an odd prime at most \(2H\). Take prime \(r\in[P,2P]\), \(r\equiv5\bmod12,\ r\ne e\). Choose \(c_0\in\{2,6\}\) with \(-c_0N\) a square modulo \(r\), put \(c=c_0h^2,\ s=cN\), and choose \(b^2\equiv-s\bmod r^2\). The cutoff is \(M=\lfloor2\sqrt{s/3}\rfloor\). With \(y=2t>0\), the square equation is
\[
       (rm)^2=V^2+4st^2,\qquad V=r^2x+2bt.
\]
Every primitive nonaxial short point, oriented by \(y>0\), occurs with \(1\le t\le r/\sqrt3\) and \(\lceil2t\sqrt{s}/r\rceil\le m\le M\). [Form construction and constant point bound](prime-power-scales-and-constant-sparse-ordinate-readings.md)

Given an integer \(B\ge0\), scan from this first possible height through at most \(B\) more integers, respecting \(M\). At each \((t,m)\) test by integer square root whether \((rm)^2-4st^2=V^2\); examine the distinct signs of \(V\). Keep a point exactly when \(V\equiv2bt\bmod r^2\) and \(\gcd((V-2bt)/r^2,2t)=1\). This gives all histogram counts in the band and hence their signed sum for any chosen mask. The cost per form is \(O(P(B+1)\operatorname{poly}(n))\) bit operations for \(B\le\exp(O(n^{1/4}(\log n)^{3/4}))\). The number of forms is polynomial in \(n\). The same enumeration works in any prescribed interval of heights once its integer endpoints are available, with their computation charged separately.

For each true point the positive integers \(D=(rm+V)/2,\ E=(rm-V)/2\) have product \(ct^2N\), sum \(rm\) and respective residues \(bt,-bt\bmod r\). The input primes have valuation one in the product because they exceed \(256P\) and divide none of \(c,t,r\). A point is *mixed* when the two input primes divide different sides; a gcd with \(N\) then returns a proper divisor. Neither input prime can divide \(m\), since that would force it to divide \(V\) and then give incompatible valuations in the square equation. On larger scales \(rM\) can exceed \(N\), and both input primes can be on the same side. The upper bound below counts the mixed event over every scale. For each mixed point one may write its two sides as \(qw,pu\) with \(w,u\) positive and \(wu=ct^2\).

## Upper bound over all scales

At each set of schedule indices, allow tests \(|m-a\sqrt N|\le B_*\). Suppose the number of possible coefficients \(a\) across the dyadic input interval for those indices is \(X^{o(1)}\), and \(B_*=X^{o(1)}\) uniformly. Arbitrary selection within such a common catalogue is allowed. This includes both ends of the height range, with \(a=2t\sqrt c/r\) and \(a=2\sqrt{c/3}\); increasing \(B_*\) by one covers integer rounding. The claim concerns these bands and the gcd readout on true points. An arbitrary input-dependent center with unrestricted range is outside the counting argument.

For a hit, set \(z=\sqrt{q/p}\in[1,\sqrt2]\). Dividing \(rm=qw+pu\) by \(\sqrt N\) gives
\[
   |f(z)-ra|\le\delta,\qquad f(z)=wz+u/z,\qquad
   \delta=rB_*/X,\qquad f''(z)=2u/z^3\ge1/\sqrt2 .
\]
Split \([1,\sqrt2]\) at the minimum of \(f\) if it is internal. On either monotone piece the band is an interval of length at most \(2\sqrt{\sqrt2\,\delta}\). Indeed the variation across an interval of length \(L\) on that side is at least \(L^2/(2\sqrt2)\), while the band allows at most \(2\delta\). For fixed \(p\), \(q=pz^2\) has derivative at most \(4\sqrt2 X\), so there are \(O(1+\sqrt{XrB_*})\) possible integer \(q\)'s.

The input bit lengths take \(O(1)\) different values in this dyadic family. There are polynomially many choices in \(\log X\) for \(H,j,e,r,t,c_0\), and \(h\le2HN\) gives \(ct^2\le X^{4+o(1)}\). The divisor bound leaves at most \(X^{o(1)}\) choices for \(w\), each determining \(u\). Summing also over the catalogued centers and the \(O(X)\) possible \(p\)'s proves the upper bound \(X^{3/2+o(1)}\). No distribution of individual factors in residue classes was used.

## Lower bound from the first height

Put \(Y=\sqrt X\). If \(p\in(x,x+Y]\) and \(q\in(3x/2,3x/2+Y]\) for \(X\le x\le6X/5\), then \(X\le p<q\le2X\) for large \(X\), and \(|2q-3p|\le3Y\). The public scale \(h=3\) is also the balanced scale selected in the existence proof for this range, since \(1<\sqrt{q/p}<2\). Suppose some tested \(r\mid2q+3p\). Then \(-6N\equiv9p^2\bmod r\), so \(c_0=6,\ s=54N\). At \(t=1\) take the two sides \(6q,9p\), with product \(54N\) and sum divisible by \(r\). The sign convention for the public root is immaterial: exactly one side is \(b\bmod r\); use it as \(D\) and the other as \(E\). The fixed-ordinate identity
\[
              D(D-E-2b)=(D-b)^2-(b^2+s)\equiv0\bmod r^2
\]
makes \(x_0=(D-E-2b)/r^2\) integral. It is odd, giving \(\gcd(x_0,2)=1\). The height \(m=(6q+9p)/r\) is below \(M\) for large \(X\), and
\[
       0<m-\frac{2\sqrt{54N}}r
         =\frac{(\sqrt{6q}-\sqrt{9p})^2}{r}
         =\frac{(6q-9p)^2}{r(\sqrt{6q}+\sqrt{9p})^2}
         \ll \frac{Y^2}{rX}<1 .
\]
Thus \(m\) is exactly the first integer height and gives a mixed point. [Fixed-ordinate divisor identities](small-ordinates-on-scaled-conics-and-prime-residue-lists.md)

It remains to count the prime pairs with such a witness \(r\). Write \(P_0=\lceil\log_2(24X^2)\rceil^8\) and use primes \(r\equiv5\bmod12\) in \([5P_0/4,7P_0/4]\). This set \(\mathcal R\) lies in every input's allowed shell for large \(X\), since \(P/P_0=1+O(1/\log X)\). The prime number theorem for this fixed progression gives \(\sum_{r\in\mathcal R}1/r\asymp1/\log P_0\).

For all but \(o(X)\) of the real \(x\)'s in the above interval, both prime sets \(\mathcal A=(x,x+Y]\cap\mathbb P\) and \(\mathcal B=(3x/2,3x/2+Y]\cap\mathbb P\) contain \(\gg Y/\log X\) elements. This follows from Zaccagnini's mean-square theorem for \(\pi(v)-\pi(v-Y)\) at \(Y=\sqrt X\), applied at the two right endpoints; the affine endpoint changes preserve the \(o(X)\) exceptional-measure bound. This reuses the prime-interval input of the earlier coverage argument and adds a congruence averaged over \(r\). [Zaccagnini, main theorem, pp. 225–226](https://matwbn.icm.edu.pl/ksiazki/aa/aa84/aa8432.pdf#page=1) · [Earlier mixed-square norm coverage](mixed-square-norm-coverage.md)

At each such \(x\), let \(A_r(d)\) and \(B_r(d)\) count these two sets by residue modulo \(r\). Orthogonality and the additive large sieve give
\[
 \sum_{r\in\mathcal R}\sum_{d\bmod r}
       |A_r(d)-|\mathcal A|/r|^2
   \ll \frac{Y+P_0^2}{P_0}|\mathcal A|,
\]
and likewise for \(\mathcal B\). Indeed the inner variance multiplied by \(r\) is the sum of the squared exponential sums at \(j/r,\ 1\le j<r\). These frequencies are \(\gg P_0^{-2}\) separated modulo one and each prime set occupies an interval of length \(Y\). [Montgomery and Vaughan, *The large sieve*](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf)

The number of triples \((p,q,r)\) at \(x\) is \(\sum_r\sum_d A_r(d) B_r(-3d/2)\). The map \(d\mapsto-3d/2\) permutes the residues. Center the two counts at their means and apply Cauchy–Schwarz to the product of deviations. The main term is \(|\mathcal A||\mathcal B|\sum_r1/r\), with error
\[
  O\!\left(\frac{Y+P_0^2}{P_0}\sqrt{|\mathcal A||\mathcal B|}\right).
\]
On the good \(x\)'s the ratio of the error to the main term is \(O((\log X)\log P_0/P_0)=o(1)\). Integration therefore gives \(\gg XY^2/((\log X)^2\log P_0)\) triples counted with their endpoint measure.

Each pair contributes on a set of \(x\)'s of measure at most \(Y\). It has at most \(O(\log X/\log P_0)\) witnesses \(r\), because they are distinct prime divisors of the positive integer \(2q+3p\le10X\). Dividing out both multiplicities gives \(\gg XY/(\log X)^3=X^{3/2}/(\log X)^3\) distinct prime pairs, as claimed. The lower bound demonstrates a working restricted observation. Its matching upper exponent leaves the all-input quarter-exponent objective open.

## Centers that vary with the input

The upper bound extends to height centers having arbitrarily many distinct values. Fix \(h,r,t,c_0,w,u\) from the preceding count, and a nonnegative real center \(m_0(v)\) defined on the dyadic product range \(X^2\le v\le 4X^2\). An integer point being tested obeys \(|m-m_0(N)|\le B\). Writing \(T=w+u\), define
\[
 g(v)=\operatorname{clip}_{[0,4]}\frac{r m_0(v)}{T\sqrt v},\qquad
 f(z)=\frac{wz+u/z}{T}.
\]
Extend \(g\) constantly beyond the dyadic range. Let \(V_g\) be its pointwise total variation. For a function supplied on integers, use its actual consecutive values and constant interpolation between integers. Changing isolated input values must be charged. The number of integer pairs \(X\le p<q\le2X\) satisfying the band condition and \(rm=qw+pu\) is
\[
             O\!\left(X^{3/2}\sqrt{1+rB/T+V_g}\right).          \tag{1}
\]

For each such integer pair include the unit square with lower-left corner \((p,q)\). Their interiors are disjoint. Write \((v,z)=(P'Q',\sqrt{Q'/P'})\) for a point of the square. Then \(0\le v-pq\le5X\), \(z\in[1/2,2]\), and the change in \(z\) from the corner is \(O(1/X)\). On this range \(f\) takes values in \([1/2,2]\) and has uniformly bounded first derivative. Clipping at the corner can only reduce its distance from \(f\). Consequently throughout the square,
\[
 |f(z)-g(v)|\ \le\ C(1+rB/T)/X+\omega(v),\qquad
 \omega(v)=\operatorname{Var}_{[v-5X,v]}g .
\]
The integral of \(\omega\) is at most \(5XV_g\). Indeed, with \(W(v)=\operatorname{Var}_{(-\infty,v]}g\), its integrand is \(W(v)-W(v-5X)\), and integration of the difference of translates gives the bound. This argument counts the actual value at a jump.

Uniformly for all the positive coefficients \(w,u\), the set \(\{|f(z)-b|\le d\}\) on the stated range has length \(O(\sqrt d)\). If \(u/T\le1/10\), then \(f'\ge1/2\) there. Otherwise \(f''=2(u/T)/z^3\ge1/40\), and splitting at the minimum gives the assertion by the same convexity calculation used above. The bounded length of the range handles \(d\ge1\). The area differential is \(dv\,dz/z\). Integrating the square-root bound over a product interval of length \(O(X^2)\) and applying Cauchy–Schwarz proves (1).

For example, \(J\) monotonicity pieces of the raw nonnegative height center give \(V_g=O(J)\), independently of its magnitude. To see this, first clip \(r m_0/T\) at \(4\sqrt{4X^2}\), which leaves \(g\) unchanged. Its variation on each monotone piece is \(O(X)\). Multiplication by \(v^{-1/2}\), of supremum and variation \(O(1/X)\), gives variation \(O(1)\) on that piece. The last clipping and the jumps at piece boundaries preserve the \(O(J)\) bound. Integer rounding of a center can instead be charged by increasing \(B\) by one.

Thus allowing \(X^{o(1)}\) specified center functions per tuple, each with \(V_g=X^{o(1)}\) uniformly in the permitted \(w,u\), preserves the \(X^{3/2+o(1)}\) upper bound. Selection from the family may depend on the input. This covers bounded-variation centers even when no small finite catalogue of their numerical values exists. Centers with larger variation and other ways to evaluate a wide range of heights remain open.

## What can be subtracted from the readings

For each tested \(t\), every point with both input primes on the same side of \(DE=ct^2N\) is publicly enumerable on the entire height range. Take each divisor \(a\mid ct^2\), test the two orderings of \(Na,ct^2/a\), and apply the residue, height and primitive-coordinate checks above. The factorization of \(ct^2=c_0 H^{2j}e^2 t^2\) is public by trial division on \(t\le 2P\). Its divisor count is polynomial in \(n\), including for the largest \(j\). The two sides cannot tie because the product has odd valuation at each input prime. The ordering satisfying \(D\equiv bt\bmod r\) determines the point. Each point of this type is counted exactly once.

In particular, there is a polynomial-cost contribution to any signed reading per tested form and finite list of bands with computable endpoints, apart from the cost of evaluating the specified bands and masks. For a collection of bands in the upper bound, its vector of true readings agrees with this public contribution on all inputs except the \(X^{3/2+o(1)}\) that can have a mixed hit. Any use of the numerical pattern of zero or nonzero counts is subject to the same equality of transcripts on the other inputs. This statement compares two readings and gives no upper bound for an independent factoring computation.
