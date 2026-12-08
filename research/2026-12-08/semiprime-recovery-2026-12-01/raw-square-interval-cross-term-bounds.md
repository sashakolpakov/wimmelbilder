# Interval power of unreduced square rays

The power of the unperiodized square sum on an arbitrary circle interval is close to the interval length times the whole-circle power. The bound includes complex cross terms between different naming-table arms.

Let \(N\) be odd and fix a quadratic naming table with \(2^k\) least positive unit representatives \(u_b<N\). Assume the map taking a word \(b\) to its vector of Legendre signs at the distinct primes dividing \(N\) is injective. For example, \(k=\omega(N)\) with an invertible square local sign matrix suffices. Put
\[
 F(\xi)=2^{-k}N^{-1}\sum_b\sigma_b\sum_{y=0}^{N-1}e(\xi u_b y^2),
 \qquad e(z)=\exp(2\pi i z),
\]
where \(\sigma_b=(-1)^{v\cdot b}\) for a nonzero tag \(v\in\{0,1\}^k\), so the terms with \(y=0\) cancel. Distinct positive records \((b,y)\) have distinct integer exponents. Within one arm this follows from positivity of \(y\). An equality across arms would make the ratio of two representatives a rational square and their Legendre sign vectors equal, contradicting injectivity. Consequently \(E=\int_0^1|F(\xi)|^2\,d\xi=2^{-k}(N-1)/N^2\). This argument allows repeated prime factors of \(N\). [The raw source and its resolving bands](unreduced-square-peaks-and-resolving-band-power.md)

## Uniform interval estimate

For any circle interval \(I\), including one that crosses zero, one has
\[
 \left|\int_I |F(\xi)|^2\,d\xi-|I|E\right|
 \ \ll\ \frac1{N^2}\left(
 \log(2N)+\log^2(2N)\left(2^{-k}\sum_b u_b^{-1/2}\right)^2
 \right).                                                   \tag{1}
\]
The normalized power \(\nu=|F|^2\,d\xi/E\) thus differs from the uniform law \(\lambda\) on every interval by \(O(2^k\log^2(2N)/N)\). The leading approximation uses just the interval length and the exact rational \(E\), both computable in polynomial bit work for rational endpoints. It does not require constructing the table arms.

The integral of an exponential with integer difference \(d\ne0\) over the lifted interval has modulus at most \(1/(\pi|d|)\). For any pair of arms \(u,v\), consider the sum of \(1/|uy^2-vz^2|\) over positive \(y,z<N\) with nonzero difference. Write \(y=gY,z=gZ\) with \((Y,Z)=1\). The difference scales by \(g^2\), so dropping the upper bound on \(g\) costs at most \(\sum_{g\ge1}g^{-2}\) times the primitive sum. For a primitive pair with \(H\le Y<2H\) and \(D\le |uY^2-vZ^2|<2D\), one has
\[
 \left|\sqrt{u/v}-Z/Y\right|
 =\frac{|uY^2-vZ^2|}{v Y^2(\sqrt{u/v}+Z/Y)}
 \le\frac{2D}{\sqrt{uv}\,H^2}.
\]
Distinct fractions in this range are spaced by at least \(1/(4H^2)\), since they are reduced and have denominators below \(2H\). Thus there are \(O(1+D/\sqrt{uv})\) pairs for these two dyadic ranges. Dividing by \(D\) and summing over dyadic \(D\) up to \(N^3\) and dyadic \(H\) up to \(N\) gives
\[
 \sum_{\substack{1\le y,z<N\\uy^2\ne vz^2}}
 \frac1{|uy^2-vz^2|}
 \ \ll\ \log(2N)+\frac{\log^2(2N)}{\sqrt{uv}} .
\]
This bound includes \(u=v\) with the diagonal excluded. Multiplying by the coefficient modulus \(2^{-2k}N^{-2}\) and summing the arm pairs proves (1). All zero differences were included in \(E\).

For a union of at most \(B\) intervals, disjointize and sum (1). Its normalized probability error is \(O(B\,2^k\log^2(2N)/N)\), and its total length is computable by sorting the rational endpoints. More generally, a weight \(w\) of bounded variation on \([0,1]\) satisfies
\[
 \left|\int w\,d(\nu-\lambda)\right|
 \ll \operatorname{Var}(w)\,\frac{2^k\log^2(2N)}N .
\]
Indeed the continuous primitive \(C(x)=(\nu-\lambda)([0,x])\) has zero boundary values and is uniformly bounded by the interval discrepancy. Stieltjes integration by parts gives \(-\int C\,dw\). For balanced semiprimes and \(B\) or variation of size \(L_N[1/4,O(1)]\), these discrepancies are \(N^{-1+o(1)}\).

## Evaluation of the close cross terms

For distinct arms \(u,v\), put \(\alpha=\sqrt{u/v}\), which is irrational. Every primitive pair with \(0<|uY^2-vZ^2|<\sqrt{uv}/2\) gives \(|\alpha-Z/Y|<1/(2Y^2)\). By Legendre's criterion its reduced fraction \(Z/Y\) is a continued-fraction convergent of \(\alpha\). There are \(O(\log N)\) convergents with denominator less than \(N\) by Fibonacci growth. They can be listed by exact rational and quadratic-surd comparisons in polynomial bit work. Each complete quotient after the first can be written as the ratio of two linear expressions in \(\alpha\) using adjacent convergents. Its nonzero denominator \(p-q\alpha\), up to sign, has absolute value at least \(1/[v(|p|+q\alpha)]\) by the nonzero integer \(vp^2-uq^2\). While \(q<N\), the convergent numerator satisfies \(|p|\le q\alpha+1=O(N^{3/2})\). The complete quotients are therefore at most polynomial in \(N\), and binary search for their integer parts uses \(O(\log N)\)-bit comparisons. The first quotient is found directly by comparing integer squares with \(u/v\).

For each convergent with \(1\le Y,Z<N\), let \(d=uY^2-vZ^2\) and \(G=\lfloor(N-1)/\max(Y,Z)\rfloor\). Its contribution to the cross integral on \(I=[a,c]\), before the overall coefficients, is exactly
\[
 \sum_{g=1}^G\frac{e(d c g^2)-e(d a g^2)}{2\pi i\,d g^2}.
\]
Keep all listed convergents in this range. Every omitted primitive pair has \(|d|\ge\sqrt{uv}/2\). Summing the earlier dyadic count only over those difference scales bounds the omitted cross contribution by \(O(\log^2(2N)/\sqrt{uv})\), including all common multipliers \(g\).

Each weighted endpoint sum can be evaluated to absolute error \(\eta\) in deterministic bit work polynomial in \(\log N,\log(1/\eta)\), and the written lengths of the rational endpoints. Split \(g\) into \(O(\log N)\) dyadic intervals \(M\le g<2M\) and clip the last at \(G\). On each interval put \(x=(g-M)/M\). Approximate the weight \(g^{-2}=M^{-2}(1+x)^{-2}\) by a Taylor polynomial about \(x=1/2\) of degree \(D=O(\log(1/\eta))\). The function \((1+x)^{-2}\) is bounded on the complex radius-one disk about \(1/2\), giving uniform weight error \(O(\eta/M^2)\) on the interval. Its sum over all the terms is \(O(\eta)\) since \(\sum_M M^{-1}=O(1)\) on dyadic scales.

On each clipped interval express the polynomial in powers of \((g-M)/K\), where \(K\) is its length minus one. Handle \(K=0\) directly. The shifted chirp has a quadratic and a linear phase in \(g-M\), and each monomial is a normalized weight in Hiary's theorem. The converted coefficient one-norm is \(\exp(O(D))\), since \(K/M\le1\) and the Taylor coefficients about \(1/2\) are bounded by Cauchy's estimate. Request error \(2^{-O(D)}\eta/\operatorname{poly}(D+1,\log(2N))\) per theta calculation with constants accommodating this coefficient bound and the count of terms. To absorb the polynomial error prefactor in Hiary's theorem, its internal accuracy parameter may be a sufficiently small fixed power of \(2^{-cD}\eta/[(N+2)(D+2)]\), for a sufficiently large absolute \(c\). The required internal binary precision, including polynomial multiplication, the rational phases, and that accuracy parameter, is polynomial in \(D,\log N,\log(1/\eta)\) and the endpoint bit lengths. There are \(O((D+1)\log N)\) theta calculations per endpoint sum. [Hiary's truncated theta evaluation, Theorem 1.1](https://annals.math.princeton.edu/wp-content/uploads/annals-v174-n2-p03-p.pdf#page=2)

Asking for \(O(\log\log(2N))\) extra precision bits to sum the convergents gives an evaluated cross correction at residual error \(O(\eta+\log^2(2N)/\sqrt{uv})\) per pair, before the overall coefficients. The computation for all distinct pairs charges \(O(4^k)\) pairs. The same-arm contributions remain covered by (1).

## Exact lift collisions of the evaluated pairs

Suppose now that \(N\) is squarefree. For every enumerated primitive pair from distinct arms, the single public gcd \(\gcd(d,N)\) either supplies a proper divisor or certifies that none of its allowed multiples has an exact nonzero lift collision. This includes the enumerated convergents outside the close range.

Indeed injectivity gives a prime \(p\mid N\) where \(u/v\) is a quadratic nonresidue. If \(p\mid uY^2-vZ^2\), then both \(Y\) and \(Z\) vanish modulo \(p\), contradicting primitiveness. Hence \(N\nmid d\). A nonunit gcd is therefore proper. If instead \(\gcd(d,N)=1\), an equality \(g^2d=jN\) with nonzero \(j\) forces \(N\mid g\) because \(N\) is squarefree. But the retained range has \(1\le g\le G<N\). Thus the exact collision is impossible. These gcd checks add polynomial bit work per enumerated pair.

This removes only the exact lift overlaps from the evaluated families after the indicated factor checks. It gives no estimate for nonzero small differences \(g^2d-jN\), and does not enumerate the other primitive families.

## Scope

The periodized phases contain additional shifts \(jN\). Their cross differences can be small when \(u_b y^2-u_{b'}z^2\) is near a nonzero multiple of \(N\). The homogeneous fraction estimate and convergent calculation above do not enumerate those shifted differences. The periodized aggregate at precision that resolves its active cells remains open. [Periodized power and lift overlaps](periodized-quadratic-power-and-fejer-sampling.md)
