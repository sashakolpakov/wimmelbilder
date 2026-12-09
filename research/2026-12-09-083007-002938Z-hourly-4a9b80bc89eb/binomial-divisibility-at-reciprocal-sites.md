# Binomial divisibility at reciprocal sites across two prime-square thresholds

Let \(n=pq\) for distinct odd primes \(p<q\le4p/3\), supplied without their factors. Write \(B(u)=[n\mid\binom{2u}{u}]\) for integer \(u\ge0\). At positive integer \(x\) use the actual two-site decision
\[
     C(x)=B(x)B(y(x)),\qquad v(x)=\frac{n^2}{4x},\qquad y(x)=\lfloor v(x)+1/2\rfloor .
\]
For \(0<\epsilon<1/2\) there is a deterministic test polynomial in \(1/\epsilon,\log n\) that finds a factor or certifies the following estimate simultaneously on every integer interval \(I\) in \([5n/14,7n/10]\):
\[
 \left|\frac1H\sum_{x\in I}C(x)-\frac14\right|\le\epsilon
 \quad\text{if}\quad H=|I|\ge C_0\,\epsilon^{-2}(1+\log(1/\epsilon))^2 n^{3/4}.
\]
Here \(C_0\) is an absolute constant. The public band contains both \(p^2/2\) and \(q^2/2\) for every allowed ratio. The divisor test and the smoothing estimates below use the two-low-carry construction. [Coarse window averages of two low binomial carries](coarse-window-averages-of-two-low-binomial-carries.md)

## Complementary top digits

The real map \(v\) takes the public band onto itself. Both \(x\) and \(y\) are less than \(p^2\) for sufficiently large inputs, since \(p^2\ge3n/4\). The factorial valuation formula then leaves two possible outgoing carries per prime \(r\). The upper one occurs at integer \(u\) exactly when \(u\ge(r^2+1)/2\); the low test is \(J(u/r)\) with \(J(t)=[\{t\}\ge1/2]\). At \(y\) the upper one occurs exactly when \(v(x)\ge r^2/2\). Hence the upper \(p\)-test at \(x\) complements the upper \(q\)-test at \(y\), and conversely. The absence of a tie follows since \(r^2/2\) cannot be an integer \(x\).

There are three pieces, even when the query crosses both boundaries. On \(x<p^2/2\) the decision is \(J(x/p)J(x/q)\); on \(p^2/2<x<q^2/2\) it is \(J(x/q)J(y/q)\); above \(q^2/2\) it is \(J(y/p)J(y/q)\). Each piece requires just two low tests. The proof does not have to locate their endpoints to give a uniform error bound.

## The estimates on the three pieces

Use the normalized Fejér smoothing \(J_F\) of order \(F\). Its mean is \(1/2\), it has values in \([0,1]\), and its coefficient norm is at most \(2(1+\log F)\). The full \(r\)-grid mean absolute error is at most \(D_r=(2+\log F)/F+4/r\). On an ordinary piece of \(h\) sites the total replacement error for each \(x\)-gate is at most \((h+r)D_r\). On the public band \(|v'|\) is bounded above and below by positive absolute constants, so each integer \(y\) has bounded multiplicity, and these \(y\)'s lie in an interval of length \(O(h+1)\). The total replacement error per \(y\)-gate is \(O((h+r+1)D_r)\). Across the at most three pieces the normalized error is \(O((1+q/H)D_p)\).

On a smoothed piece, the term indexed by \((a,b)=(0,0)\) has coefficient \(1/4\). Every other term is a phase \(e(\alpha x+\beta y)\), \(e(t)=\exp(2\pi i t)\), with \(|a|,|b|<F\). Replacing \(y\) by \(v(x)\) costs \(O(F/p)\) pointwise per unit coefficient. The piecewise coefficient norms are \(O((1+\log F)^2)\).

Run the elementary test for \(|a'q-b'p|\le n^{1/4}\) for \(1\le a',b'<F\): enumerate the integers within two of \(\sqrt{4a'b'n}\) from above and test whether the discriminant is a square, then take gcds with \(n\). The sum \(a'q+b'p\) lies there in the stated small-difference case. Require \(p>100 F\) by using the public lower bound on \(p\), or trial dividing the resulting small inputs. After a negative test, \(\xi=a/p+b/q\) for each nonzero vector has \(n^{-3/4}\le|\xi|<1/20\). Signs of the same kind and single-axis terms obey this bound directly. The low-range source proves these elementary tests including parity.

- In the first piece a nonconstant phase is \(e(\xi x)\). The geometric progression has magnitude \(O(n^{3/4})\).
- In the last piece the phase is \(e(\xi v(x))\). Its derivative is monotone, has magnitude comparable to \(|\xi|\), and stays uniformly below \(1/2\). The first derivative estimate gives \(O(n^{3/4})\).
- In the middle piece the phase is \(e((a x+b v(x))/q)\). If \(b=0\), sum the geometric progression. Otherwise the magnitude of its second derivative is bounded above and below by positive absolute constants times \(|b|/(qn)\). The second derivative estimate on \(h\) sites gives \(O(1+h\sqrt{F/(qn)}+\sqrt{qn})\), which is \(O(1+h\sqrt{F/(qn)}+n^{3/4})\). [Graham and Kolesnik, Theorems 2.1 and 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf#page=7)

Together the errors are bounded by an absolute constant times
\[
 (1+q/H)D_p+(1+\log F)^2
       \left(F/p+\sqrt{F/(qn)}+n^{3/4}/H\right).
\]
For example take \(F=\lceil(C/\epsilon)^4\rceil\) for a sufficiently large absolute \(C\). If the public lower bound \(\sqrt{3n/4}\) on \(p\) is at most \(100F^2\), trial division costs polynomial in \(1/\epsilon\); otherwise the mesh and rounding terms are small enough. Increasing the constants gives the claimed length and accuracy. This computes a joint average for the two actual sites with a common index. In particular the certificate covers a window which contains a change of the unknown higher carry.

## The sparse positive sites near the midpoint

Write \(b_0=(n+1)/2,\ x=b_0+s,\ s\ge0\), and
\[
 E(x)=y(x)+x-n=\left\lfloor\frac{(x-n/2)^2}{x}+\frac12\right\rfloor.
\]
Check the integers from \(\lceil2\sqrt n\rceil\) through \(\lceil2\sqrt n\rceil+2\) for the sum \(p+q\) by a square discriminant. If that test fails, \(q-p>2n^{1/4}\) because \((q-p)^2=(p+q-2\sqrt n)(p+q+2\sqrt n)\). The distances from \(n/2\) to \(p^2/2\) and \(q^2/2\) are \(p(q-p)/2\) and \(q(q-p)/2\). Thus \(0\le s\le n^{3/4}/100\) lies in the middle piece for sufficiently large \(n\). Here \(E(x)<q/2\), is nonnegative and nondecreasing, and
\[
                           C(x)=[\,s\bmod q<E(x)\,].                         \tag{1}
\]
In fact write the low residue of \(x\), when high, as \((q+1)/2+a\), \(0\le a\le(q-3)/2\). Then \(y=n-x+E(x)\) is high modulo \(q\) exactly for \(0\le a<E(x)\), and \(a=s\bmod q\). For \(0\le s<q\), \(E(x)\le s\) because \((s+1/2)^2/x<s+1/2\). At \(s=q\) we have \(E(x)\ge1\) since \(q^2\ge n\) and \(x<n\). The **first positive site for \(s\ge0\) is exactly \(b_0+q\)**. This assertion uses the constant initial factor test and the balance promise.

For \(0\le s\le n^{5/8}\), (1) gives an exact polynomial-bit decision or a factor. Treat \(s\le\sqrt n\) as negative by the preceding argument. On the remaining range a positive site has \(s-a=jq\) with \(1\le j<p\) for an integer \(0\le a<E(x)=O(n^{1/4})\). List offsets giving multiples of a divisor at least \(\sqrt n\) in \([s-E(x)+1,s]\) by subdividing into a constant number of tiles of width \(\lfloor n^{1/4}/32\rfloor\) and using the linear approximate-divisor lattice. Test gcds for every root. A proper gcd gives the factors and an exact decision. If none appears the bit is zero. Empty tiles are skipped. The bit cost for \(s\le n^{5/8}P(\log n)\) stays polynomial for every fixed polynomial \(P\), with polynomially many tiles. [Linear divisor test](semiprime-factorization-from-constant-accuracy-long-window-densities.md)

## Sampling coarse positions of simultaneous positives

For an integer \(T\) with \(4\sqrt n\le T,\ 2T\le n^{3/4}/100\), consider \(T\le s<2T\). Put \(D=T^2/n\). The value \(E(b_0+s)\) is between positive absolute multiples of \(D\). For every integer subinterval \(K\) of this range,
\[
 \left|\sum_{s\in K} C(b_0+s)-\frac1q\sum_{s\in K}E(b_0+s)\right|=O(D).
\]
Indeed on a whole period \(jq\le s<(j+1)q\), bound (1) between its counts with \(E\) frozen at the two endpoints within the period. Those counts are precisely the frozen integer values. Their difference bounds the discrepancy, and the sum of the differences is at most the total variation of \(E\), which is \(O(D)\). There are at most two partial periods, each contributing \(O(D)\) to both sums, since it contains at most \(O(D)\) allowed residues.

Partition the range of \(s\) into \(M\) supplied disjoint consecutive bins. Draw a bin with probability proportional to the sum of \((2s+1)^2\) in it. These positive integer weights use sums of squares and give an exact public sampler in expected polynomial bit work in the written partition and \(\log n\). For \(T/q\) above a sufficiently large absolute constant, its law has total variation distance at most
\[
                     O\left(Mq/T+n/T^2+T/n\right)                            \tag{2}
\]
from the bin containing a uniform simultaneous positive. The bound can use \(q\le\sqrt{4n/3}\) publicly. To prove it, first compare unnormalized counts to \(q^{-1}\sum E\) on the bins. Their total absolute discrepancy is \(O(MD)\) on a reference mass \(\asymp TD/q\). The single-interval bound ensures positive total mass. Next,
\[
 E(b_0+s)=\frac{(2s+1)^2}{2n}\bigl(1+O(T/n+1/D)\bigr)
\]
uniformly on the annulus, by rounding and \(b_0+s=(n/2)(1+O(T/n))\). Relative perturbation of positive weights changes their normalized law by the same order. Normalization cancels the unknown factor \(1/q\). Equally spaced bins also admit inverse cumulative sampling using sums of squares and binary search in the binary length of \(M\).

For instance take \(T=\lfloor n^{5/8}\rfloor\). Polynomially many bins in \(\log n\) are sampled with error \(O(Mn^{-1/8}+n^{-1/4})\). Each full positive address in this example gives a factor by the preceding point test, using \(s<2n^{5/8}\). Formula (2) charges the loss of resolution explicitly when increasing the number of bins. Direct rejection from uniform addresses has acceptance of order \(T^2/(nq)\), as follows from the same whole-annulus count. Acquiring a full positive address at the cost of the coarse sampler would suffice to factor these inputs.
