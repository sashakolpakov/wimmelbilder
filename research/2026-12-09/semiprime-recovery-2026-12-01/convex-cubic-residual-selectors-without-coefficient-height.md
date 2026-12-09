# Convex cubic residual selectors without a coefficient-height promise

This is a fixed-three-parameter extension of [residual-ideal concave parameter selection](residual-ideal-concave-parameter-selection.md). It removes a supplied coefficient box from the convex cubic case by an explicit two-point bound and a fixed tiny regularization. The finite coefficient argument was checked independently by the root and convex-source reviewers. The fine moment oracle, normalized score cuts, and verified signed-prefix extraction are the operations in the linked base theorem. No arithmetic target runs or all-input usefulness claim are made.

Let N>=9 be an odd composite, L=bitlen(N), B=2^L>N, n=L+2, and let
\[
 \mathcal B=[1,B-1]\times[0,4B-1].
 \tag{1}
\]
The physical domain D consists of its integer sites with odd x, optionally intersected with a supplied rational convex polygon and integer lattice coset. Empty or lower-rank pieces retain the base source's handling. Fix one written rational complex polynomial p of numerical degree d, clear its coefficient denominators, and put m(x,y)=|(x-1)(y-1)p(x,y)|^2. Thus m is a nonnegative integer on words and kills the two trivial exact product pairs. Require nonempty support {z in D:m(z)>0}; otherwise no success condition below is asserted. Support nonemptiness is acquired by the base marked source.

Supply a real rational polynomial q0 of total degree at most three. Neither convexity nor a strict-curvature reference is required of q0. For arbitrary real c=(c0,c1,c2), define
\[
 F=xy-N,\quad \psi=F(1,x,y),\quad
 q_c=q_0+c\cdot\psi.
 \tag{2}
\]
Call an original parameter eligible when q_c is convex on the *whole real box* (1). This is stronger than convexity only on a clipped physical domain. Since its Hessian is affine in x,y, eligibility is exactly four 2-by-2 positive-semidefinite vertex tests.

Take t>=4n distinct primes, perform the ordinary gcd exits, and let Z(z) be their agreement count for xy=N modulo each prime. Let G_c=sum_D m exp(-q_c)>0 and
\[
 S_{\rm orig}(c)=\sum_Dm e^{-q_c}(Z/t-2n/t),\qquad
 \alpha={n\over4t}.
 \tag{3}
\]
The hypothesis is the existence of *any real* originally eligible c* for which S_orig(c*)>=0. No magnitude, denominator, or coefficient-height bound on c* is supplied. A nonzero residual has absolute value below 2^(2n) and at most floor(3n/2) distinct prime divisors, by 2*3^(j-1)<=|xy-N|. Accordingly the safe score Z/t-3n/(2t) is nonpositive on every false word. The middle score Z/t-7n/(4t) is at most -alpha there and differs from the original score by +alpha. These are the base theorem's thresholds.

The result is a polynomial-bit algorithm, with the numerical panel inventory and numerator degree charged, which either returns a verified proper factor or certifies that no original c* as above exists. It may return a factor even if the original success condition is absent. It is not a procedure deciding an exact zero eigenvalue or an unpromised zero score.

## An explicit coefficient cap from two physical points

Here is the finite bound in a form useful on other full boxes. Suppose (s,s) and (4s,4s), s>0, belong to the region on which convexity is required. Choose rational M>=1 such that the Hessian of q0 at both points is at most M I in the PSD order. A row-sum bound on its absolute entries suffices; its bit length is polynomial in the written coefficients and the point heights. If q_c is convex there, adding M I instead of the reference Hessian gives two PSD matrices. Write a=s c1, b=s c2. They are
\[
 \begin{pmatrix}M+2a&c_0+2a+2b\\c_0+2a+2b&M+2b\end{pmatrix},
 \qquad
 \begin{pmatrix}M+8a&c_0+8a+8b\\c_0+8a+8b&M+8b\end{pmatrix}.
 \tag{4}
\]
The second diagonals imply a,b>=-M/8. Set A=a+M/8, C=b+M/8 and U=A+C>=0. The determinant inequalities and arithmetic--geometric mean give
\[
 |c_0+2U-M/2|\le3M/4+U,\qquad
 |c_0+8U-2M|\le4U.
 \tag{5}
\]
Subtracting the two expressions inside the absolute values yields 6U-3M/2<=5U+3M/4, hence U<=9M/4. Therefore
\[
 -7M\le c_0\le5M/4,\qquad
 -M/8\le s c_1,s c_2\le17M/8.
 \tag{6}
\]
This bounds every eligible parameter, independently of any score or word count. If eligibility is weakened to Hess(q_c)>=-epsilon I, replace M by M+epsilon throughout. On (1) take s=1: both points lie in the box for the present N. The proper box [2,N-1]^2 could instead use s=2 for N>=9.

The domain hypothesis matters. On only [s,2s]^2, the polynomial (xy-N)(x+y-5s) has PSD Hessian at all four vertices, hence throughout that box. Every nonnegative multiple is eligible, so a coefficient cap of this kind is false for arbitrary clipped boxes. The extension keeps whole-box eligibility even when D is clipped; the base supplied-box theorem remains available under other eligibility domains.

## Fixed regularization, an eligible guard, and a known ball

Choose the following rational public constants:
\[
 \epsilon={\alpha\over1700B^2},\quad
 \bar q_c=q_c+\epsilon(x^2+y^2),\quad
 K=32B^3,\quad J=32B.
 \tag{7}
\]
Use the parameter guard consisting of the four vertex LMIs Hess(q_c)+epsilon I>=0. On this entire guard the actual queried energy has Hess(bar q_c)>=epsilon I, so the fine source receives a strictly convex cubic energy. An originally convex c* lies in the guard with slack epsilon I. The constants satisfy sup_B||psi||_2<=K and
\[
 \|\operatorname{Hess}q_c(z)-\operatorname{Hess}q_{c'}(z)\|_{\rm op}
       \le J\|c-c'\|_2\quad(z\in\mathcal B).
 \tag{8}
\]
For example |F|<=5B^2, while the three Hessian coefficient matrices have operator norms at most 1,10B,10B. Both inequalities therefore have room in their constants.

Define bar G and bar S_mid using bar q and the middle score. The latter is concave in c: its true-word contribution is independent of c because psi=0 there, whereas each nonzero false contribution is a negative coefficient times exp(-c dot psi). With f(c)=bar S_mid(c)/bar G(c), the covariance derivative gives ||grad f||_2<=2K everywhere. Only |middle score|<=1 and the finite positive word law are used; polynomial mask sizes do not enter this Lipschitz constant.

On the real box, x^2+y^2<=17B^2. Varying the regularization strength from zero to epsilon changes a normalized score by at most 2epsilon*17B^2<=alpha/50, again by the covariance identity. Hence an original successful c* has f(c*)>=49alpha/50. Let M be the two-point bound above, and put
\[
 R=8(M+\epsilon),\qquad
 \rho=\min\left\{\tfrac14,{\alpha\over64K},
                         {\epsilon\over4J}\right\}.
 \tag{9}
\]
Every guarded parameter lies in [-R,R]^3 by (6), and c* has distance at least one from that cube's boundary. On the Euclidean radius-rho ball about c*, the guarded Hessian remains at least 3epsilon I/4, by (8); moreover f>=49alpha/50-alpha/32>alpha/2. This is a full known-radius ball inside the eligible positive set, with unknown center. All of log R, log(1/rho), log K and log J are polynomial in L, log t and the bit height of q0. In particular, a rational grid point of polynomial bit height exists in that ball. The algorithm does not enumerate that grid or the physical words.

## Paid separation and search

At a rational query c, first test the four rational 2-by-2 matrices exactly. A failed PSD test supplies a rational vector v with v^T A(c)v<0 in polynomial bit work. One explicit construction for A=[[a,b],[b,d]] uses a negative diagonal if present; if a>0 and det A<0, take v=(-b,a). If a=0, both diagonals are nonnegative and b is nonzero, take v=(-sign(b)(d+1),|b|). The resulting inequality v^T A(c')v>=0 is affine in c' and valid for the entire guard. Its weakened through-query halfspace is a rational central cut. A constant inconsistent inequality certifies the guard empty. Box violations have the usual rational cuts. No algebraic eigenvector or curvature gap is needed.

Only guarded queries reach the fine source. It acquires f and grad(bar S_mid)/bar G using the same current support-minimum normalization and polynomial derivative marks as the base theorem; the common exponential scale cancels. At accuracy alpha/8, if fhat>=-3alpha/8, the safe score has a certified normalized gap at least alpha/2 and the base verified signed-prefix descent returns a proper factor. Otherwise f<-alpha/4. For every point c' with bar S_mid(c')>0, concavity gives
\[
 {\nabla\bar S_{\rm mid}(c)\over\bar G(c)}\cdot(c'-c)>\alpha/4.
 \tag{10}
\]
Since the outer cube has side 2R, approximate each gradient coordinate to alpha/[32*3*max(1,R)]. The cut error anywhere in that cube is at most alpha/16, so the through-query halfspace still retains the entire eligible positive set. The required precision has polynomial bit length. This is a cut from the concave *unnormalized* score; no concavity of the normalized ratio is assumed.

The base rational central-cut ellipsoid construction, now in dimension three, uses O(log(R/rho)) guarded-or-shape queries up to an absolute constant, with polynomial-bit rounding and updates. Start with a ball containing the outer cube. If no factor has been returned after its volume falls below that of a radius-rho ball, an original successful c* cannot exist, by (9). Shape queries use only four matrices. Fine queries pay the numerical panel/coset inventory, the written numerator degree, support-minimum acquisition and all prefix calls exactly as in the base theorem. There is no scalar normalization with numerical exp(|q|) cost, no enumeration of the exponentially many words, and no hidden dependence on the height of an unknown c*.

Consequently, for a written q0 of degree at most three and one fixed scalar numerator, an existential useful *real* convex cubic residual correction is enough for this acquired search-and-factor operation, without a supplied parameter cap. The regularized energy is the actual source used by the algorithm; the conclusion does not assert that rounding preserves convexity of the original unregularized energy. No proof is supplied that an affordable choice of q0 and numerator has such a correction for every N. That all-input arithmetic premise remains separate from the parameter search proved here.
