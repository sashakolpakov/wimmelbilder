# Conditional half-bits in one affine frame of a padded divisor gap

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6, let \(p\) be its least prime, and put \(q=n/p\), \(s=(p-1)/2\). At one auxiliary prime \(m>256n^2\), one public linear change of the two rounded common-rank sites gives a conditional half-circle report for each binary digit of \(q\). The conditioning event may prescribe a single residue or an interval of mass at least \(2^{-j}/(5n)\) for digit \(j-1\). This gives a factor receiver if the conditional reports are supplied. We also give an exact sampler on an unfactored input for a family of conditional reports at adequate oversampling, with its dependence on the coefficient height and the conditioning width.

## An exact physical identity

At address \(nm-1\), use one uniform rank for the gaps on \(nm\) and \(3nm\). Their two physical residues are \(x=\lfloor mX\rfloor,\ y=\lfloor mY\rfloor\), with \(X=\{sV\},\ Y=\{(s-1)V\}\) and \(V\) uniform on the circle. Write \([z]_m\) for the representative in \([0,m)\). The triangular representation gives \(D=[y-x]_m\) uniform and independent of \(W=I-J\), where \(I,J\) are independent uniforms on \([0,s-1)\) and \([0,s)\) in the integers. It gives \(x=W-sD\bmod m\). The underlying gap endpoints are \(mq,3mq\) and their shared upper endpoint is \(mn\). [Padded pair and triangular representation](https://github.com/sashakolpakov/wimmelbilder/blob/c5b3167fb855eb6e2f2ae0d70f22b1c6b587db45/research/2026-12-12-154449-018095Z-hourly-e002bb4d0d53/prime-padded-divisor-gap-reports-in-supplied-affine-rectangles.md).

Consider the numerical residues
\[
           A_m=[3x-y]_m,\qquad B_m=[n(x-y)]_m .
\]
The matrix determinant is \(-2n\), a unit modulo \(m\). Substitution gives
\[
        A_m=2W-pD\bmod m,\qquad B_m=q(A_m-2W)\bmod m .          \tag{1}
\]
In particular \(A_m\) is exactly uniform modulo \(m\), and conditioning on a specified value of \(A_m\) preserves the full law of \(W\). Since \(1-s\le W\le s-2\), one has \(2q|W|<n\). On the continuous circle the corresponding forms are \(A=\{3X-Y\}=\{pV\}\) and \(B=\{n(X-Y)\}=\{qA\}\). Equation (1) controls the numerical rounded pair itself.

Write \(L=\operatorname{bitlen}(n)\). For each \(2\le j\le L\), put \(h=2^{-j}\) and prescribe the residue \(A_m\) nearest to \(mh\), with any fixed tie convention. Its probability is \(1/m\). More generally one may prescribe the consecutive residues satisfying
\[
            h-h/(8n)\le A_m/m < h+h/(8n).                       \tag{2}
\]
The latter event has mass at least \(h/(4n)-1/m\ge31h/(128n)>h/(5n)\), since \(h>1/(2n)\) and \(m>256n^2\). It contains the specified nearest residue. For every admitted \(A_m,W\), the circular distance from \(B_m/m\) to \(\{qh\}\) is at most \(qh/(8n)+n/m<h/4\). As \(q\) is odd, \(\{q/2^j\}\) is at distance at least \(h\) from both boundaries 0 and \(1/2\). Consequently \(\mathbf1_{2B_m\ge m}\) is exactly bit \(j-1\) of \(q\) throughout each event. Bit zero is one. These \(L-1\) half-reports determine \(q\), whose quotient into \(n\) verifies \(p\). One prime and one frame suffice for all the bits. A prime in \((256n^2,512n^2]\) has \(O(\log n)\) bits and can be sampled in polynomial expected bit work by dyadic prime density and primality testing.

The earlier unconditional rectangle algorithm gives a verified factor or the joint event label on general inputs, and completes the unconditional label on semiprimes. It does not condition a rare rectangle for free. Direct rejection on a prescribed \(A_m\) has mean \(m\) trials; for the interval (2) its cost is of order \(n2^j\). The presently supplied canonical first-coordinate sampler conditions on a different physical coordinate. [Canonical conditional sampler](https://github.com/sashakolpakov/wimmelbilder/blob/fa6462fe1a39ac00e345c0263178e973b3fcb42b/research/2026-12-12-155415-035647Z-hourly-4f573bf75db5/full-first-residues-and-conditional-second-site-reports-at-a-common-rank.md).

## Continuous coprime reports

For a supplied integer row \((a,b)\), set \(k=a+3b\) and \(d=(a+b)s-b=((a+b)p-k)/2\). On the continuous orbit \(H=\{aX+bY\}=\{dV\}\). Given \(A=c\), use the regular conditional law \(V=(c+i)/p\), \(0\le i<p\) uniform. If \((k,n)=1\), then \(p\nmid d\), so \(H\) is uniform on \(p\) equally spaced points. The exact count below \(t\) is
\[
                  \lceil pt-dc\rceil-\lceil-dc\rceil .           \tag{3}
\]
Its probability differs from \(t\) by at most \(1/p\) for every \(c\), including endpoint ties. To sample a bin of \(T\) written rational cuts, retain one uniform ticket and test integers up to dyadically increasing heights \(R\) for divisibility into \(n\). In the absence of a divisor through \(R\), reference boundaries are within \(1/R\) of the true ones. A ticket farther than this from every cut is resolved. At the first divisor, which is \(p\), finish the original ticket using (3). Height \(R\) is reached with probability \(O(\min(1,T/R))\), yielding \(O((1+T)\log n)\) expected trial divisions. The precision convention in the next section applies here as well.

For a positive rational interval of \(A\), one may draw \(c\) uniformly within it before the ticket; the reference guarantee holds for every such \(c\). After a repair, the ceilings can be decided using a rational refinement grid for \(c\) containing the interval endpoints and all breakpoints with denominators dividing \(|d|\) times the least common multiple of the cut denominators. Its bit length is polynomial. These conclusions also hold for a prescribed rational \(c\). A proper \(\gcd(k,n)\) is already a verified factor. At \(k=0\), \(H=\{-bA\}\) is known from \(A\). Nonzero multiples of \(n\) include the factor-bearing row \((n,-n)\).

## A finite sampler at adequate oversampling

Let \(m>\sqrt n\) be a supplied prime, \((k,n)=1\), and \(H_m=[ax+by]_m\). Condition on \(\ell\le A_m<u\) for written integers \(0\le\ell<u\le m\). Write \(Q=u-\ell\). For \(T\) internal cutoffs in increasing order on the residue axis, the following exact algorithm returns the containing bin of \(H_m\) on every native input above. Up to a polynomial in the written lengths and \(T\), its expected bit work is bounded by
\[
      1+\sqrt n\,\beta,\qquad
      \beta=\frac{4(|a|+|b|)}m+\frac{24}{Q}.                    \tag{4}
\]
In particular \(m>n^5,\ |a|+|b|\le n^4\) suffices for polynomial expected work on all intervals (2). The smaller pad in (1) already suffices for the deterministic half-bit implication.

To prove the estimate, compare the finite admission event to \(A\in[\ell/m,u/m)\) on the same continuous orbit. Both probabilities equal \(Q/m\). The circular distance between \(A_m/m\) and \(A\) is at most \(3/m\) from the rounding errors in \(3x-y\). Their admission events can differ only inside two endpoint neighborhoods of total measure at most \(12/m\). Changing the conditioning event costs at most \(24/Q\) in any probability. Likewise \(H_m/m\) is within \(\delta=(|a|+|b|)/m\) of \(H\). Under the continuous admission law, (3) gives discrepancy at most \(1/p\) for each prefix. Changing a prefix label by this rounding requires \(H\) to approach zero or its upper endpoint within \(\delta\). A wrapped neighborhood has mass at most \(2\delta+2/p\) by the grid count. Thus each finite conditional prefix probability differs from its uniform length by at most \(5/p+\beta\).

At height \(R\) in the ordered scan use clearance \(5/R+\beta\), inspecting an initial ticket prefix of \(\operatorname{bitlen}(n)+\operatorname{bitlen}(T+1)+8\) bits and measuring distance from its entire dyadic enclosure. On a repair the exact CDF follows from (1):
\[
       p H_m=kW+d A_m\bmod m.                                   \tag{5}
\]
The \(Q\) consecutive values of \(A_m\) are uniform independently of \(W\). For fixed \(w\), reduction of \(H_m\) is one modular affine progression. With slope \(b_0=[dp^{-1}]_m\), offset \(c=[kwp^{-1}]_m\) and integer cut \(t\), the count below \(t\) is
\[
 Q+\sum_{z=\ell}^{u-1}
    \left(\left\lfloor\frac{b_0z+c}{m}\right\rfloor-
          \left\lfloor\frac{b_0z+c+m-t}{m}\right\rfloor\right).
\]
Both floor sums use the Euclidean algorithm: remove integer quotients of slope and offset, then transpose the remaining lattice-point triangle, interchanging the modulus with the reduced slope. This takes \(O(\log(2m))\) quotient steps. Sum over fewer than \(p\) offsets with multiplicity \(\min(s-1,s-2-w)-\max(0,-w)+1\) on the support of \(W\), and divide by \(Qs(s-1)\). Exact repairs therefore cost \(O(pT\operatorname{poly}(\log(2mn)+\log(2+|a|+|b|)))\) bit operations. They finish the retained ticket, extending its binary prefix as necessary. At each additional precision \(j\) the chance of touching one of \(T\) true boundaries is at most \(2T\,2^{-j}\) on the original ticket.

After a previous dyadic stage, the probability of reaching height \(R\) is \(O(\min(1,T/R+T\beta+T2^{-b_1}))\) for the stated initial bit depth \(b_1\). The scan stops by the first dyadic height reaching \(p\); the final repair has probability \(O(\min(1,T/p+T\beta+T2^{-b_1}))\), with a constant covering the initial heights. Summing ordered-scan work and charging the offset enumeration on this same branch gives (4), since \(p\le\sqrt n\). The reference implementation uses this elementary repair and takes no factor input.

Coefficient height matters for the physical grid. For example the public row \((n+m,-n)\) has \(k=m-2n\) coprime to \(n\), while its rounded mark is exactly \(B_m\) at every residue pair. Thus promising \((k,n)=1\) alone for an unrestricted finite-grid conditional supplier would already include the factor receiver. A singleton has \(Q=1\), and (4) gives no general polynomial cost at that conditioning.

## Exact controls

Nine native fixtures, including prime powers and composites with more than two prime bases, used the first prime above \(256n^2\). Across 55 digit positions, 114,864 admitted offset and first-residue checks gave the asserted bit; 174 of those checks used a nearest singleton. Grading each complete bit string recovered the known cofactor. Two fixtures additionally enumerated all 947,208 common-rank atoms and verified (1) and the alternative coprime row on every atom. The receivers in these controls used reference conditional data. They do not acquire the hard reports.

A separate 396 continuous grid counts exercised (3). At the first prime above \(n^5\) for \(n=25,35\), 24 signed-row conditional CDFs agreed with explicit enumeration. The executable repair's floor-sum routine passed 9,240 direct modular-range counts. For \(n=101\cdot103\) and \(m=2^{127}-1\), 96 sampler calls conditioned on the interval (2) around \(1/16\), using public row \((1,2)\). Of these, 72 used ticket clearance and 24 used the ordered-divisor repair. An independent count grouped by the first residue modulo the grading prime and verified all 96 retained tickets. The protocols, standard-library source and output are included with this manuscript.
