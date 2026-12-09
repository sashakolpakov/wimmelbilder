# Square-discriminant charts with a free odd slope

Let \(M=2^m\) with \(m\ge1\), let \(N\) be odd, and write \([w]_D\) for the residue in \([0,D)\). A word is a pair of odd residues \(x,\beta\bmod M\), with \(y=[N/x]_M\). Count each word once before applying any weight. The free-slope squared-coordinate observation from the joint discussion uses the readings
\[
 c=[x+\beta y]_M,\qquad u=c/2,\qquad e=[u^2-N\beta]_M .
\]
The label \(c\) is even, so \(u\) is an ordinary integer in \([0,M/2)\). The full pair \((u,e)\) has an exact count on \(O(m)\) planar affine charts. There is also an exact compiler retaining the **physical canonical \(x\)** together with \(r=[u]_A\) and all of \(e\), for any dyadic \(A\le M/2\), on \(O(m+\sqrt A)\) affine charts. Thus a supplied interval in \(x\) can be imposed directly. Alternatively, keep full \(u,e\) and add the low slope reading \([\beta]_C\) on \(O(m\sqrt C)\) charts for dyadic \(C\mid M\). All chart counts below are multiplied by the cost of the requested measurement on one chart.

For \(m=1\) the unique word has \(x=y=\beta=1,\ u=0,\ e=1\). Assume \(m\ge2\) below.

## Counting the square images

For fixed odd \(x\), as \(\beta\) ranges over the odd residues, \(c\) ranges over the even residues bijectively. Thus \(x\) and \(u\) are independent uniform coordinates under the unweighted word law. Put \(z=[u-x]_M\). Then
\[
 e=[z^2]_M,\qquad x=[u-z]_M,\qquad
 \beta=[(2u-x)x/N]_M=[(u^2-e)/N]_M .
\]
Division here is modular inversion of the odd \(N\). For fixed \(u\), the permitted \(z\)'s are exactly the residues of parity opposite to \(u\). Each root of \(e\) with that parity supplies one word.

The class \(e=0\) has all roots \(z=0\bmod 2^{\lceil m/2\rceil}\), hence \(2^{\lfloor m/2\rfloor}\) roots. For nonzero \(e\) one needs \(\nu_2(e)=2v<m\). Set \(l=m-2v\), \(g=\min(3,l)\). As \(z\) ranges over residues of valuation \(v\), its square ranges over precisely the progression
\[
                      e=2^{2v}\pmod {2^{2v+g}},\qquad 0\le e<M .
\]
Every value there has \(2^{v+g-1}\) roots modulo \(M\). Indeed the odd square map on units modulo \(2^l\) is a homomorphism. Its kernel has \(2^{g-1}\) elements. For \(l\ge3\), \((t-1)(t+1)=0\bmod 2^l\) forces \(t=\pm1\bmod 2^{l-1}\), and all four candidates work. For \(l=1,2\) every odd unit squares to one. Every odd square is \(1\bmod 2^g\), and the kernel count gives the full size of that progression. Each odd root modulo \(2^l\) lifts to \(2^v\) possible \(z\)'s after restoring its factor \(2^v\).

For each listed progression take the product with \(0\le u<M/2,\ u\not\equiv e\bmod 2\) and use its root count as the site multiplicity. For an individual \(e\), its roots can be stored as at most four congruence classes. To compute them, lift the odd roots of \(e/2^{2v}\) one bit at a time, testing both children and retaining at most four at each stage. Restore \(2^v\), and choose the free upper bits uniformly. The zero-square case uses its single class. Sampling a site with its displayed multiplicity and then an equally likely root recovers the law on actual words for any eligible positive weight on \((u,e)\) with nonzero total mass.

There is an independence statement in the other direction. The square modulo \(M\) is periodic in \(z\) modulo \(M/2\), since \(M\mid(M/2)^2\). For every fixed \(x\), \(z=[u-x]_{M/2}\) traverses this entire smaller cycle as \(u\) runs through its range. Thus \(e\) is independent of \(x\), and even of the physical pair \((x,y)\), under the unweighted law. At each named odd \(x\), the multiplicity of a square \(e\) is half its root count modulo \(M\). For a weight depending only on \(e\), one physical operand interval therefore costs just an odd-integer count times the same weighted square histogram. Independence also gives the exact mass fraction for any jointly specified physical set once its number of graph words is available. Computing that physical count is a separate input requirement.

## Keeping the physical operand and low bits of \(u\)

Write \(A=2^k\le M/2,\ r=[u]_A\). For any prescribed \(x,r,e\) with \(x\) odd and \(0\le r<A\), the desired multiplicity equals the number of \(z\bmod M/2\) satisfying
\[
             z\equiv r-x\bmod A,\qquad z^2=e\bmod M.                 \tag{1}
\]
The inverse is \(u=[x+z]_{M/2}\), and the parity required on the full chart then holds automatically. For \(A=1\) use the independent histogram above, retaining the \(x\)-coordinate. Suppose \(k\ge1\).

Put \(z_0=[r-x]_A\). First consider \(v=\nu_2(z_0)\le k-2\). Let \(t=\min(m,k+v+1)\), \(T=2^t\). Squaring on the coset \(z=z_0\bmod A\) has precisely the image \(e\equiv z_0^2\bmod T\) with constant multiplicity \(T/(2A)\) on the smaller cycle. To see this first work modulo \(M\). For two different representatives \(z,z'\) in the coset, \(z+z'\) has valuation \(v+1\), because \(k\ge v+2\). Their squares agree modulo \(M\) exactly when \(2^{m-v-1}\mid z-z'\). This gives the image size \(M/T\), which fills the stated progression, and multiplicity \(T/A\). Reduction of the root parameter modulo \(M/2\) halves this multiplicity while preserving the coset.

Set \(b=\max(v+1,\lceil t/2\rceil)\le k\). For every \(\alpha\bmod 2^b\) of exact valuation \(v\), take one chart in the canonical coordinates \((x,r,e)\) with congruences
\[
 r-x\equiv\alpha\bmod 2^b,\qquad
 e\equiv 2\alpha(r-x)-\alpha^2\bmod T .
\]
Squaring \(r-x\) gives the second affine formula because \(2^{2b}\) is divisible by \(T\). Replacing \(r-x\) by \(z_0\) also preserves the square modulo \(T\) by the coset calculation. These charts each use multiplicity \(T/(2A)\). There are \(2^{b-v-1}=O(1+2^{(k-v)/2})\) choices of \(\alpha\). Summation over \(v\) gives \(O(\sqrt A+k)\) charts.

The two remaining cosets are \(z_0=0\) and \(z_0=A/2\), each imposed by a single affine congruence. For nonzero \(e\) in the progression indexed by \(v\), all its roots lie in the first coset if \(v\ge k\), or in the second if \(v=k-1\). On the indicated chart use half the full root multiplicity. For \(e=0\) put \(Q=2^{\lceil m/2\rceil}\). The congruences \(z=0\bmod Q,\ z=z_0\bmod A\) are compatible exactly when \(\gcd(A,Q)\mid z_0\). A compatible pair gives \(M/(2\max(A,Q))\) sites on the smaller cycle. The additional chart count is \(O(m)\). This treatment includes \(k=1\), when just the two remaining cosets occur, and \(k=m-1\), when \(r=u\) and the invoice reaches \(O(\sqrt M+m)\).

Every feasible site now retains its canonical \(x\), so one can clip it by any written linear inequalities in the retained coordinates and use their polynomial marks. To recover a word, solve the square as above, reduce its classes to the cycle modulo \(M/2\), merge coincident classes, and intersect with \(z=r-x\bmod A\). These operations are dyadic congruence tests on at most four root classes. In particular, for nonzero \(e\) restoring an odd root \(t_0\bmod 2^l\) gives \(z=2^v t_0\bmod 2^{m-v}\) on the full cycle. Choose an intersection class proportionally to its cardinality, then uniform free bits in it. The class cardinalities sum to the multiplicity in (1), and the inverse formulas recover \(u,y,\beta\).

## Full \(u,e\) and additional slope bits

Take \(C=2^j\mid M\) and introduce \(b_0=[\beta]_C\) with its canonical bounds. On each unrestricted square chart split \(u\) by its residue \(\alpha\bmod 2^{\lceil j/2\rceil}\), and impose
\[
                 N b_0\equiv 2\alpha u-\alpha^2-e\pmod C .
\]
This is exactly \(N\beta=u^2-e\bmod C\). The added coordinate is uniquely determined by the other two, so the original site multiplicity is retained. There are at most \(2^{\lceil j/2\rceil}=O(\sqrt C)\) pieces per chart, including \(C=1\). A fixed \(b_0\) or an interval restriction on that reading is an additional affine clip. Word recovery from \(u,e\) preserves the required slope bits. Recovering the full slope at one sampled site costs only modular arithmetic. The chart bound prices joint aggregate access to a slope reading.

For full \(u,e\) there is also an exact physical clip of length \(M/2\) in either single operand at no extra chart cost. The involution \((x,y)\mapsto([x+M/2]_M,[y+M/2]_M)\) at the same odd \(\beta\) preserves \(xy\bmod M\) and \(c\), hence \(u,e\). Each orbit meets the interval exactly once. The resulting mass is half the full mass and a sampled word outside the interval is sent to its mate. This remains true under the additional slope reading. The \(O(m+\sqrt A)\) bound above covers arbitrary physical \(x\) intervals when retaining \(u\bmod A\).

## Bit costs and scope

Every displayed chart has fixed dimension, affine congruences, and boundaries and multiplicities with \(O(m)\) bits after reducing \(N\bmod M\). Charge reading the original input, the number of charts, and all per-chart operations. Integer normal form and fixed-dimensional lattice polynomial summation give exact moments of supplied polynomial marks. For fine relative weights and polynomial Grams use the existing chartwise regularity hypotheses, numerical degrees, coefficient heights, requested precision, and a common pivot frame as required. Exact normalized site sampling assumes a positive total and the eligible positive mass or leverage sampler. Local bit lifting, congruence calculations and the expected fair-bit work after a site draw are polynomial in \(m\). [Fixed-dimensional measurement and sampling costs](joint-folded-labels-at-slopes-with-a-common-dyadic-factor.md#bit-costs-and-eligible-weights) · [Arbitrary-slope conditional reconstruction](compiling-joint-folded-labels-at-arbitrary-dyadic-slopes.md) · [Archived global folded-bank Gram construction](semiprime-recovery-2026-12-01/global-polynomial-banks-on-folded-inverse-sums.md)

These formulas sum over the free odd slope on the same physical word, with any additional slope condition explicitly retained. The low-\(u\) construction acquires \(x,r,e\). A separate guard in the canonical inverse \(y=[N/x]_M\) still requires its own physical intersection count. A lower bound on the mass of a desired divisor pair requires a separate argument. [Physical rectangle bounds under a fixed tuple of slopes](physical-rectangle-bounds-on-folded-label-fibers.md)
