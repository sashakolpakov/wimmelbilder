# Prime-residue isolation preserving the fine Gaussian source

Modulo-prime isolation is standard. Lu and Oliveira’s Lemma 38 and Appendix A.2.1 give a string-isolation form and credit the argument in Buhrman–Fortnow–Laplante (2001), Lemma 3.1. The present calculation spells out an unknown-cardinality trial on actual divisor coordinates, then checks that its single physical arithmetic progression preserves the available fine Gaussian sums. It does not claim a new general isolation principle. The earlier local [affine-bit isolation note](random-affine-isolation-of-the-divisor-core.md) instead preserves a Boolean consequence system. [Lu–Oliveira, primary paper, Appendix A.2.1](https://www.dcs.warwick.ac.uk/~igorcarb/documents/papers/LO21.pdf#page=30)

## A public trial and its exact isolation probability

Let \(N>1\) be an odd composite, \(L=\operatorname{bitlen}N\), \(B=2^L\), and use the raw digit rectangle
\[
 \mathcal D=\{(x,y):1\le x<B,\ x\text{ odd},\ 0\le y<4B\}.
\]
It is the full folded-digit rectangle in the [computable bank-selection source](computable-bank-selection-on-the-folded-digit-rectangle.md). Its proper exact-pair set is
\[
 \mathcal T=\{(x,y)\in\mathcal D:xy=N,\ 1<x<N,\ 1<y<N\},
 \qquad R=|\mathcal T|.
\]
There is at most one pair for each first coordinate, and \(1\le R\le2\sqrt N\). In particular \(R=1\) is possible for a prime square; the argument does not require two proper pairs. Even inputs, primes and any desired finite initial range are handled by ordinary exact preprocessing. For odd composites \(L\ge4\), so all scales below are already in the explicit prime-count range.

Draw \(j\) uniformly from \(\{5,6,\ldots,2L+5\}\), put \(P=2^j\), draw a uniform prime \(\ell\in(P,2P]\), and draw \(r\) uniformly from \(\mathbb F_\ell\). Retain the single congruence
\[
                         x=r\pmod\ell.                     \tag{1}
\]
First test \(\gcd(\ell,N)\); a nontrivial gcd is an immediate verified factor. In the probability analysis one may nevertheless define the retained-set count \(X\) for every sampled prime. The event “a gcd exit or \(X=1\)” contains the event \(X=1\), so no conditioning of the prime law is needed.

Rosser–Schoenfeld’s Corollary 3, equation (3.8), gives
\[
             \pi(2P)-\pi(P)>\frac{3P}{5\log P}
                         \qquad(P\ge20\tfrac12).             \tag{2}
\]
Here and below logarithms without a subscript are natural. This explicit dyadic lower bound is the only prime-distribution estimate used. [Primary paper, printed p. 69](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=6)

For distinct pairs, their nonzero first-coordinate difference has magnitude below \(N<2^L\). At most \(L\log2/\log P\) primes in \((P,2P]\) divide it. Given \(\ell\), both pairs satisfy (1) with probability \(1/\ell\) if that divisibility holds and with probability zero otherwise. Equation (2) therefore gives
\[
 \Pr(\text{both retained}\mid P)
 \le \frac{5\log2}{3}\frac{L}{P^2}<\frac{2L}{P^2}.
\]
For one pair the probability is \(\mathbb E_\ell(1/\ell)\ge1/(2P)\). Consequently
\[
 \mathbb E[X\mid P]\ge\frac{R}{2P},\qquad
 \mathbb E[X(X-1)\mid P]\le\frac{2LR^2}{P^2}.          \tag{3}
\]
Pointwise \(\mathbf1_{X=1}\ge X-X(X-1)\). If \(8RL\le P<16RL\), (3) implies
\[
              \Pr(X=1\mid P)\ge\frac{R}{4P}
                                      \ge\frac1{64L}.         \tag{4}
\]
There is a dyadic \(P\) in that interval. It lies in the written menu: its lower endpoint is at least 32, and \(P<16RL\le32L\sqrt N\le2^{2L+5}\). Averaging over the \(2L+1\) scales proves
\[
 \Pr(\text{verified gcd exit or exactly one proper retained pair})
                     \ge\frac1{64L(2L+1)}.                   \tag{5}
\]
The unknown \(R\) is used only to prove that one sampled scale is favorable.

Uniform prime sampling is exact: draw an integer uniformly from the \(P\) integers in \((P,2P]\) and apply a deterministic polynomial-bit primality test until success. The accepted prime is uniform and (2) bounds the expected number of tests by \(O(\log P)=O(L)\). Uniform scale and residue draws use exact fair-bit rejection in expected polynomial work. A prescribed polynomial cap with a failure return can also be imposed: the geometric tail from (2) makes the prime-sampling failure probability as small as any specified inverse polynomial, with only polynomial work; conditional on acceptance the prime is still uniform. No numerical interval enumeration or previously supplied factor is used to generate the trial.

## The actual fine source survives the trial

Intersect (1) with odd \(x\). Since \(\ell\) is odd, the result is a single explicitly acquired affine lattice coset, for example \(x=x_0+2\ell u\), with the second coordinate free. Its HNF and the clipped rectangle have polynomial binary size. A numerical prime of magnitude up to \(2^{2L+6}\) therefore introduces no numerical \(\ell\)-class loop. Empty physical support can be detected by the source; if \(r=0\) and \(\ell\nmid N\), no proper pair is retained, which is an allowed unsuccessful trial.

Put \(n=L+2\), take the first \(t=4n\) primes \(p\), and first test their gcds with \(N\). If this already gives a factor, stop. Otherwise define
\[
 m(x,y)=(x-1)^2(y-1)^2,\qquad
 s(x,y)=\frac1t\sum_p\mathbf1_{xy=N\bmod p}-\frac38,
 \qquad a(x,y)=m(x,y)s(x,y).                              \tag{6}
\]
The numerical panel and its \(\sum_p(p-1)=O(t^2\log(t+2))\) allowed affine residue cosets are charged. Each is intersected with (1) by ordinary CRT/HNF arithmetic, including empty or redundant intersections. One does not enumerate residue classes of the isolation modulus \(\ell\).

Since \(|xy-N|<2^{2n}\), a nonzero residual has at most \(\lfloor3n/2\rfloor\) distinct prime divisors: \(k\ge1\) would give \(2\cdot3^{k-1}\le|xy-N|\), and \(\log_2 3>3/2\) supplies this bound. Hence \(s\le0\) on every false site and \(s=5/8\) on every exact pair. The mask makes the two trivial exact pairs have zero coefficient. On the event in which (1) retains exactly one proper pair \(z_*\), \(a\) has precisely one positive site, at \(z_*\), and is nonpositive everywhere else.

For a supplied rational center \(\theta\in\mathbb R^2\), take
\[
 T=128(L+2),\qquad W_\theta(z)=e^{-T\|z-\theta\|_2^2},
 \qquad S(\theta)=\sum_{z\in\mathcal D,\ x=r\bmod\ell}a(z)W_\theta(z),
 \quad G(\theta)=\sum_{z\in\mathcal D,\ x=r\bmod\ell}m(z)W_\theta(z).
                                                               \tag{7}
\]
The quasiconvex-energy moment source applies after every affine substitution, because this energy is a rational convex quadratic. The common-frame construction in the bank-selection note prices fine normalized values of \(G,S\), all required signed polynomial moments, and all MSB-prefix restrictions. Derivatives with respect to \(\theta\) are also covered: each specified derivative is the same Gaussian times an ordinary polynomial mark. Its numerical order, expanded degree and coefficient heights are charged. This does not give an unpriced binary-order jet or a global optimization over centers. [Fine energy moments](../fine-moments-of-quasiconvex-polynomial-energies.md)

## What isolation gives the center geometry

On the singleton event, divide \(S(\theta)\) by the sole positive term \(a(z_*)W_\theta(z_*)\). Its positivity is equivalent to
\[
 \sum_{a(z)<0}\frac{-a(z)}{a(z_*)}
  \exp\big(2T\theta\cdot(z-z_*)-T(\|z\|_2^2-\|z_*\|_2^2)\big)<1.
                                                               \tag{8}
\]
The left side is a finite positive sum of exponentials of affine functions. Thus \(\{\theta:S(\theta)>0\}\) is convex and open; the empty negative sum is harmless. Formula (8) is a proof of shape, not an acquired formula naming \(z_*\).

The positive region has a known constant inradius. If \(\|\theta-z_*\|_2\le1/4\), every other integer site \(z\) satisfies
\[
 \|z-\theta\|_2^2-\|z_*-\theta\|_2^2
 \ge \|z-z_*\|_2^2-\tfrac12\|z-z_*\|_2\ge\tfrac12.
\]
There are at most \(2B^2\) raw sites, \(m(z)<16B^4\), and \(m(z_*)\ge1\). The ratio of all other nonzero-mask Gaussian mass to the true mass is therefore at most
\[
             2^{6L+5}e^{-T/2}<\frac18.                       \tag{9}
\]
The true normalized mass is at least \(8/9\). Since every false agreement score is at least \(-3/8\), (6) gives throughout that ball
\[
                         \frac{S(\theta)}{G(\theta)}
                  \ge\frac89-\frac38=\frac{37}{72}>\frac12.   \tag{10}
\]
Every proper pair lies strictly inside \([0,B]\times[0,4B]\), and this ball does too. Thus intersecting the positive set with that public center rectangle retains inradius \(1/4\), while its outer radius is \(O(B)\) with \(O(L)\)-bit description.

The source supplies finite-accuracy signed evaluations at written centers, not an exact zero-sign oracle, a strong separating hyperplane at arbitrary exterior centers, or a method for locating (8). Convexity and the inradius do not by themselves supply any of those missing operations. If a center is acquired with a certified positive score and charged precision, the existing signed MSB-prefix descent returns a verified proper factor. A center in the inner ball has the uniform margin (10), so only polynomial precision is needed for that receiver.

Put \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). More precisely, a center-location algorithm capped at \(\exp(O(Q_N))\) work on every trial, and succeeding with conditional probability at least \(\exp(-O(Q_N))\) on the singleton trials in (5), would combine with this isolation and verified descent into the intended expected \(\exp(O(Q_N))\) factor search. All center heights, source calls, margins and failed trials must fit that cap on every bucket, including non-singleton and empty ones. Only a proper divisor verified by exact integer multiplication may be returned. The singleton event need not be recognized, but the selector’s success must be proved jointly with it; a separate marginal success estimate does not suffice. Recursive verified splitting would then give complete factorization. No such location or separation algorithm is established here. The acquired result is the actual single-coset isolation experiment together with preservation of the fine physical Gaussian source and its conditional center geometry.
