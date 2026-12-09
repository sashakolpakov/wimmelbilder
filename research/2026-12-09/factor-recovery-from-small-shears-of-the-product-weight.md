# Factor recovery from small shears of the product weight

A factor-two estimate of a single shape-\(E+1\) sum on the whole ordered operand domain determines the largest proper divisor at most \(\sqrt N\). For odd \(N\), a common smaller exponent and \(O(\log N)\) shear parameters also suffice when combined with small-root recovery. Both reductions evaluate their sums over all legal sites at each query.

For an integer \(N\ge4\) let \(L=\lfloor\log_2 N\rfloor+1\) and \(\Omega=\{(x,y)\in\mathbb Z^2:2\le x\le y<N,\ xy\ge N\}\). Use a positive integer \(E\), a positive rational \(d\), and \(t=1/(1+d)\). Set \(P=x/y\) and define
\[
 R(P)=P^{-1}(1+d/P)^{-(E+1)},\qquad
 S=\sum_\Omega \left(\frac{N}{xy}\right)^E R(P)
   =N^E\sum_\Omega y^{1-E}(x+dy)^{-(E+1)} .
\]
Thus \(S\) is the unmarked shape-\(E+1\) sum at \(t\), times the public factor \(N^Et^{E+1}\). All logarithms below are natural. The source contract is an estimate \(\widehat u\) with \(|\widehat u-\log S|\le A\). A factor-two reading gives \(A=\log2\). A bounded-error log reading of the unscaled shape sum can be shifted by the logarithm of the public factor, with an additional rounding allowance. Computing the shift to fixed absolute precision costs polynomial work in \(L,\log(E+1)\) and the written length of \(d\), using guard bits for the binary exponent. [Shape sum and its available evaluators](changing-the-beta-shape-in-canonical-product-powers.md)

Assume \(N\) composite after a primality test. Let \(x_*\) be the largest divisor of \(N\) in \([2,\sqrt N]\). Each true pair \(xy=N\) is determined by its smaller operand. At a true site \(P_x=x^2/N\). At false sites \(xy\ge N+1\) and \(R(P)\le P^{-1}\le N\), so their combined contribution is at most \(N^3 e^{-E/(2N)}\). Write \(H(x)=\log R(x^2/N)\). Its logarithmic slope comes from
\[
 \frac{d\log R}{d\log P}=\frac{(E+1)d}{P+d}-1=\frac{Ed-P}{P+d}.
\]

## One fixed shear

Take \(d=1/(16N^2)\) and \(E=512N^2\lceil\sqrt N\rceil\). At every true site \(P_x\ge4/N\), so \(R(P_x)\ge\exp[-(E+1)/(64N)]\). The entire false sum is consequently below \(R(P_{x_*})/8\) for \(N\ge4\). Since \(Ed\ge2,\ d\le1\), the logarithmic slope on \(0<P\le1\) is at least \(Ed/4\). For consecutive integers \(x,x+1\le\sqrt N\),
\[
 H(x+1)-H(x)\ \ge\ \frac{Ed}{4}\,2\log(1+1/x)
 \ \ge\ \frac{E}{32N^{5/2}}\ \ge\ 16 .
\]
The combined contribution of all smaller true sites is bounded by \(R(P_{x_*})/(e^{16}-1)\). Therefore \(0\le\log S-H(x_*)<1/4\). A factor-two estimate of \(S\) locates \(H(x_*)\) to within one. Monotone bisection on the integers from 2 to \(\lfloor\sqrt N\rfloor\) identifies it with \(O(L)\) evaluations of \(H\). For example use the largest \(x\) with \(H(x)\le\widehat u+2\). Fixed absolute log-computation error \(1/8\) leaves the decision margins intact. Verify by division. For error \(A\) in place of \(\log2\), multiplying \(E\) by \(\lceil1+A\rceil\) makes the adjacent gaps at least \(16(1+A)\), with the same geometric domination. Now use the threshold \(\widehat u+A+1\). Readings with \(A=O(L)\) thus also suffice with this adjustment.

## Band-dependent shears on the same whole domain

An even composite has the proper factor 2. For the largest-divisor receiver below assume \(N\) is odd, and allow \(A\le cL\) for a supplied constant \(c\). Use the common binary exponent \(E=512NL\,2^{\lceil L/4\rceil}\). For each \(a=2^h\) from \(2\) to \(\lfloor\sqrt N\rfloor\), query the *whole* sum at \(d=a^2/(16N^2)\). Interpret the answer as a candidate reading for the band \([a,2a)\). Every input has a correct band containing \(x_*\).

On the correct band, \(d/P_{x_*}\le1/(16N)\), hence \(R(P_{x_*})\ge\exp[-(E+1)/(16N)]\) and the combined false contribution is below \(R(P_{x_*})/8\). For every \(0<x\le2a\) one has \(P_x/d\le64N\) and
\[
 \frac{d\log R}{d\log P}\ge\frac{E+1}{1+64N}-1\ge\frac{E}{132N}.
\]
Here \(E\ge260N\). Since all true \(x\le x_*\), monotonicity shows on the correct query that
\[
  H(x_*)\le\log S\le H(x_*)+\log(\sqrt N+1).
\]
On every queried band form the candidate interval of integers \(a\le x<2a,\ x\le\lfloor\sqrt N\rfloor\) with \(H(x)\) in the log window \([\widehat u-A-\log(\sqrt N+1),\,\widehat u+A]\). Two monotone bisections with \(1/8\)-accurate log evaluations and a constant allowance at both endpoints produce an enclosing interval, or return empty. For example, outward-rounded answers may include sites within one extra log unit at either end. Because \(H'(x)\ge E/(132aN)\) on the tested band, the returned interval contains at most
\[
 O\!\left(1+\frac{aN(L+A)}{E}\right)
   =O_c(1+2^{h-L/4})
   =O_c(2^{\lfloor h^2/L\rfloor})
\]
integers. The last inequality uses \((h-L/2)^2\ge0\). This size bound holds even on wrong bands, whose readings need not locate a divisor.

Let \(w=\lfloor h^2/L\rfloor\). The interval meets \(O_c(1)\) aligned windows of \(2^w\) consecutive integers. Each fixes all bits above the lowest \(w\) of an \((h+1)\)-bit operand. Apply the uniform unknown-divisor small-root receiver to each such outside pattern, retaining and checking its integer roots. For odd \(N\) it costs polynomial bit work in \(L\) per window, including unsuccessful calls and \(w=0\), and the promised divisor may be composite. A correct band supplies \(x_*\). The full list can retain the largest verified candidate at most \(\sqrt N\). The \(O(L)\) queried shears, their scale conversions and all window tests are charged. [Uniform small-root construction, §2](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md)

For distinct primes \(p<q\) with \(N=pq\) and a known constant bound on \(q/p\), only \(O(1)\) dyadic bands can contain \(p\). The ordered box then has exactly one true site, so \(\log S-H(p)<\log(9/8)\) on the correct band. At factor-two accuracy the log window is of constant width, and \(E=512N\,2^{\lceil L/4\rceil}\) already gives the same constant number of small-root windows per tested band.

The binary query descriptions, log inversions and verification have polynomial bit cost apart from obtaining the indicated global scalar readings. Here \(E+1<2E\), and the two reciprocal affine powers on the convex hyperbola cap fall outside the convex-upper-level evaluator proved for \(A_{\rm shape}\ge2E\). These reductions use fixed parameter evaluations directly. They require no latent-variable integral or sampler, and supply no binary-cost evaluator for this smaller shape. [Existing numerical-power baseline for the smaller shape](changing-the-beta-shape-in-canonical-product-powers.md)
