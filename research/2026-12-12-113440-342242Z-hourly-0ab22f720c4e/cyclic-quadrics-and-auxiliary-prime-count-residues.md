# Cyclic quadrics and auxiliary prime residues of point counts

Alexander Kolpakov — Thanksgiving 2026

Consider an odd unfactored integer \(n>1\), an odd prime \(\ell\nmid n\), and a unit \(b\bmod n\). A smooth quadric in \(\ell\) coordinates admits an exact uniform point sampler in polynomial expected time. For a menu of public squareclass tags, one can sample both the tag word and a point with the word weighted by the size of its fiber. One can also compute the real normalized ensemble count to \(B\) fractional bits by a truncated divisor sum. An auxiliary-prime residue of the *integer* count retains different information. Even its zero status at a suitable shift gives quadratic residuosity. The difference matters when using modular residues to approach the filtered reciprocal divisor sum in the one-row factoring reduction. [One-row partition and its exact precision thresholds](https://github.com/sashakolpakov/wimmelbilder/blob/45bd90d180d58bd9ba02943bf5ac55cc252c7552/research/2026-12-12-111642-587086Z-hourly-50a46c768713/partition-readings-from-a-shared-quadratic-target-mask.md)

## The count modulo the auxiliary prime

Write \(k=(\ell-1)/2\), \(\ell^*=(-1)^k\ell\), and \(\bar x=\ell^{-1}\sum_i x_i\) in \(\mathbb Z/n\). Define
\[
  Q_b(x)=\tfrac12\sum_{i=1}^{\ell}(x_i-\bar x)^2+b^{-1}\bar x^2,
  \qquad A_b=\#\{x\bmod n:Q_b(x)=1\}.
\]
Cyclic coordinate rotation has orbits of length one or \(\ell\). The fixed points are the diagonal vectors with \(x_1^2=b\). Hence
\[
 A_b\equiv \#\{t\bmod n:t^2=b\}
   =2^{s}{\bf1}_{b\ {\rm square}\bmod n}\pmod\ell,\qquad s=\omega(n).
 \tag{1}
\]
Every square unit has precisely two roots at each odd native prime power. In particular, knowing just whether the raw residue is zero decides the square question, for every such \(n\).

The integer count gives a second derivation. The determinant of \(Q_b\) is \(2^{-2k}/(b\ell)\), by separating the constant vector and the coordinate-sum-zero subspace. At a native prime \(p\) put \(\epsilon_p=(\ell^* b/p)\), using the Legendre symbol. The number at \(p\) is \(p^{2k}+\epsilon_p p^k\). Every solution has a nonzero gradient coordinate, so each lift by one digit supplies \(p^{2k}\) solutions. Thus
\[
     A_b=n^{2k}\prod_{p\mid n}(1+\epsilon_p/p^k).                       \tag{2}
\]
For the field count one may diagonalize a nondegenerate form and impose the additive equation by orthogonality. For a nontrivial additive character the separate coordinates contribute the quadratic Gauss sum times the character of each coefficient. Using \(G_p^2=(-1/p)p\) gives the odd-dimensional count above. The same calculation in dimension \(2k\) gives \(p^{2k-1}+(p-1)\epsilon_p p^{k-1}\) at level zero and \(p^{2k-1}-\epsilon_p p^{k-1}\) at any nonzero level for the perpendicular form used below. This is the usual finite-field quadratic form counting formula. [Finite-field counting theorem, section 3.3](https://www.cs.uky.edu/~klapper/pdf/algebraic.pdf)

Modulo \(\ell\), Euler's criterion and reciprocity give \(p^k\equiv(p/\ell)=(\ell^*/p)\). This reduces each native field count to \(1+(b/p)\), in agreement with (1); every lift factor is one modulo \(\ell\).

The original ternary form already shows the distinction at fixed dimension. Write \(C_a=\#\{x^2+y^2-az^2=1\bmod n\}\). Its native field count is \(p^2+p(a/p)\). For \(3\nmid n\), \(C_{-3b}\bmod3\) is the right side of (1) modulo three. For any odd \(n\) the exact dyadic statement is
\[
       C_{-b}\equiv 2^s {\bf1}_{b\ {\rm square}\bmod n}\pmod{2^{s+1}} .
\]
Indeed \(p+(-b/p)\) has 2-adic valuation one exactly when \((b/p)=1\), and otherwise has valuation at least two. All remaining native factors are odd. For two distinct native prime bases the congruence uses modulus eight, irrespective of the exponents. These low-residue observations arose in the independent arithmetic review.

For a public unit offset \(b_0\) and a fair word \(b=b_0\prod_jg_j^{e_j}\), let \(M\) be the matrix whose rows are the binary native Legendre sign vectors of the tags. Put \(r=\operatorname{rank} M\). Averaging (1) modulo \(\ell\) is legitimate since \(2^d\) is a unit there. The resulting residue is \(2^{s-r}\) if the sign vector of \(b_0\) belongs to the row space and zero otherwise. When the column kernel has one proper support with prime product \(D\), membership is precisely \((b_0/D)=1\). The cyclic residue then supplies a sign of a hidden divisor. An integer lift of this sign alone does not identify that divisor.

## One more coordinate gives residues of the factor itself

Keep an extra coordinate \(t\) fixed by rotation and take the unit level of
\[
   P_b(x,t)=\tfrac12\sum_i(x_i-\bar x)^2+\bar x^2-bt^2 .
\]
Write \(A'_b\) for the cardinality. Its rotation-fixed points form the norm-one conic \(z^2-bt^2=1\bmod n\). At \(p\) this conic has \(p-(b/p)\) points, by the same binary formula used in (2), each with \(p^{e-1}\) lifts at \(p^e\). Here use offset one and keep the same tag panel at all auxiliary primes. Rotation and word averaging give
\[
 \mathbb E_e A'_b\ \equiv\
 K=n\sum_{\substack{D\mid\operatorname{rad}(n)\\(g_j/D)=1\ \forall j}}
                      \frac{(-1)^{\omega(D)}}{D} \pmod\ell.            \tag{4}
\]
The congruence means the unnormalized sum of the word counts times \(2^{-d}\) in the auxiliary field. Every term of \(K\) is an integer. In particular the residue is that of the *same integer* at all auxiliary primes even though the ambient dimension changes.

On a panel with a single proper nonempty support, \(K-n=\pm n/D\). Reconstruct \(K-n\) by centered CRT from distinct odd auxiliary primes of product exceeding \(2n\), and verify the absolute value by division. In this case the answer is a proper divisor with either sign and any multiplicities. Sieve small primes until the product test passes, returning an auxiliary prime divisor of the input if found. There are polynomially many such primes and their maximum is polynomial in \(\log n\), for example by the prime number theorem. For a composite with at least two distinct bases, a fresh public panel of \(d\) independent uniform units, with \(d\) uniform in \(1,\ldots,\lceil\log_2(2n)\rceil\), has the required rank event with probability at least \(1/(3\lceil\log_2(2n)\rceil)\) as proved in the one-row source. Other panels need only propose a verifiable answer. Thus a quarter-cost supplier of the *ensemble residue* for these polynomial-dimension smooth quadrics gives all-input expected quarter-scale factoring. Each requested output has only \(O(\log\log n)\) bits. An operation taking only a single fixed word's count would separately have to pay for word averaging. For semiprimes just one tag suffices with constant probability.

The native field count for \(P_b\) is \(p^{2k+1}-\epsilon_p p^k\). Its determinant is \(-2^{-2k}b/\ell\); the even-dimensional nonzero-level formula gives the asserted sign. Thus \(A'_b/n^{2k+1}=\prod_{p\mid n}(1-\epsilon_p/p^{k+1})\). This proves (4) again by Euler's criterion. Over the reals it gives the truncation below with exponent \(k+1\) and an additional sign \((-1)^{\omega(D)}\).

There is a simpler deterministic choice of inputs for the modular reduction, pointed out in the release review. Set \(b=1\) and omit the tags. The fixed locus \(z^2-t^2=1\) has exactly \(\varphi(n)\) points by the bijection \(u=z-t,\ u^{-1}=z+t\). Thus **one fixed-word residue per auxiliary prime suffices**, without any ensemble computation. One can even request the diagonal equation
\[
          x_1^2+\cdots+x_\ell^2-\ell t^2=\ell \pmod n.                 \tag{5}
\]
The same rotation gives exactly the same fixed locus because \(\ell\) is a unit modulo \(n\). CRT to product exceeding \(n\) yields \(\varphi(n)\). Write the recovered multiple of every \(p-1\) as \(2^v m\) with \(m\) odd. Raise each fresh unit to \(m\) and test the successive squarings by gcd. For distinct \(p,q\mid n\), the two 2-adic orders of these sampled field elements have independent distributions, each with largest atom at most \(1/2\). With probability at least \(1/2\) they differ, giving a proper gcd. A nonunit draw can itself split the input. Standard primality and perfect-power preprocessing and recursion cover the remaining cases. Taking auxiliary primes up to \(O(\log n)\) suffices, by the prime number theorem applied to their log product when all are coprime to \(n\); a divisor encountered during that sieve is useful immediately. Hence a uniform algorithm with cost \(L_n[1/4,O(1)]\operatorname{poly}(\ell,\log n)\) for the indicated single residues in (5) suffices for the full target, with polynomially many calls and ordinary randomized postprocessing. Conversely given the prime factors, Euler's formula computes those residues in polynomial time. Equation (5) isolates the missing computation in an explicitly prescribed family.

## How many residue guesses need to be correct

One can weaken the requested residue information in (5). For each auxiliary prime give a list \(S_\ell\) of guesses for the residue, possibly empty or wrong. Set \(A=\log_2(2n)\), \(B_0=\sum_\ell |S_\ell|\log_2\ell\), and \(G=\sum_{\ell:\varphi(n)\bmod\ell\in S_\ell}\log_2\ell\). If \(B_0\ge A\) and \(G>4\sqrt{AB_0}\), the lists already suffice. This is a specialization of the archive's modular polynomial interpolation method. [Scored residue lists](https://github.com/sashakolpakov/wimmelbilder/blob/45bd90d180d58bd9ba02943bf5ac55cc252c7552/research/2026-12-09/divisor-heat-sums-from-scored-residue-lists.md)

Indeed take polynomials of degree less than \(j=1+\lceil\sqrt{2B_0/A}\rceil\) with integral coefficients and require \(f(a)=0\bmod\ell\) for every listed \(a\). Each linear congruence costs index at most \(\ell\). Scale coefficient \(i\) by \(n^i\), so the lattice determinant is at most \(2^{B_0} n^{j(j-1)/2}\). An integer kernel computation followed by LLL gives a nonzero \(f\). For \(0\le x\le n\), Cauchy--Schwarz bounds \(\log_2|f(x)|\), whenever \(f(x)\ne0\), above by
\[
 \tfrac12\log_2 j+(j-1)/4+B_0/j+(j-1)\log_2 n/2
       <4\sqrt{AB_0}.
\]
The product of the good primes divides \(f(\varphi(n))\). The bound therefore forces an integer root. Factor \(f\) over the rationals and test its integer roots as candidate exponents by the verified ladder. The bit work is polynomial in the written list size, the auxiliary bit lengths and \(\log n\). One can use dyadic upper bounds for the logarithms in selecting the dimension, or try all nearby integer dimensions. [Lenstra, Lenstra and Lovász](https://doi.org/10.1007/BF01457454)

For instance, over all primes in \([Y,2Y]\) a single guess at each prime needs a correct log-weight fraction of order \(\sqrt{(\log n)/Y}\), with a sufficiently large constant. Lists of size at most \(cY/\log n\) that always contain the true residue also suffice for small enough absolute \(c\). Enumeration and lattice work remain quarter-scale for \(Y\le L_n[1/4,O(1)]\) if producing the lists has that cost. On a semiprime \(n=pq\), the unconditional list from \(p\bmod\ell\) ranging over units gives \(\varphi(n)\equiv n+1-u-n/u\bmod\ell\). Its size is \((\ell-1+\#\{u:u^2=n\bmod\ell\})/2\), by the involution \(u\mapsto n/u\). On this band those universal lists are too large for the stated sufficient inequality. The distinction identifies a specific gain an auxiliary-prime computation could supply.

## Exact sampling without the native decomposition

Allow \(b=b_0\prod_jg_j^{e_j}\) for supplied units and independent fair prior word bits. The joint law is uniform on the finite pairs \((e,x)\) with \(Q_b(x)=1\). Its word marginal is size biased by (2). The following construction costs \(\operatorname{poly}(\ell,d,\log n)\) expected bit operations, where \(d\) is the number of tags.

Two independent uniform residues modulo \(n\) expose a native prime if either is zero there. Their union is an independent-prime ticket with local probabilities \(u_p=1-(1-1/p)^2\). Trial-divide only the two gcds with \(n\). For either gcd the expected sum of the discovered prime bases is \(s\), since a given \(p\) divides the ticket with probability \(1/p\). Ordinary trial division up to the largest prime of the gcd and repeated exact divisions consequently cost polynomial expected work. Extract native powers only at named bases.

Propose a fresh word. At exposed primes with \(\epsilon_p=-1\), reject it independently with conditional probability \(2/[(p^k+1)u_p]\). This is at most one. The word passes with probability \(\prod_{\epsilon_p=-1}(p^k-1)/(p^k+1)\), the size bias in (2) divided by a constant independent of the word. Its acceptance is at least \(\prod_{p\mid n}(p-1)/(p+1)\ge1/(1+s)\), using the ordered odd primes. This proves the word marginal.

For a fixed accepted word, \(e_0=(1,-1,0,\ldots,0)\) is a written unit-length vector. Use the polar bilinear form with \(B_Q(x,x)=Q_b(x)\). Put \(x=t e_0+y\), with \(t=B_Q(x,e_0)=(x_1-x_2)/2\) and \(y\in H=e_0^\perp\). The constraint is \(t^2+Q_b(y)=1\). The free module \(H\) is just \(y_1=y_2\). At a native prime, the probability \(a_p\) of the closed condition \(t=-1\bmod p\) on a uniform point is
\[
     a_p=\frac{p^k+(p-1)\epsilon_p}{p(p^k+\epsilon_p)}\le u_p .
\]
The expression follows by dividing the zero count for \(H\) by the odd-dimensional total. For the positive sign the maximum over \(k\ge1\) occurs at \(k=1\), where it is \((2p-1)/(p(p+1))\). For the negative sign it is at most \(1/p\). Native lift counts are constant. Draw two fresh gcd tickets, then thin exposed primes independently with probability \(a_p/u_p\). This names exactly the closed prime bases with their proper law.

At a named \(p^v\) draw \(y\bmod p\) uniformly from \(H\) by rejection until \(Q_b(y)=0\). Lift \(y\) uniformly to \(H\bmod p^v\); lift the specified root \(t=-1\bmod p\) uniquely in \(t^2=1-Q_b(y)\). This is smooth since \(2t\) is a unit. Some individual field rejections are expensive. If \(N_0\) is the zero count in \(H\bmod p\), their expected trial count including the probability of visiting this branch is
\[
     a_p\,p^{2k}/N_0 = 1/(1+\epsilon_p/p^k)\le 3/2 .
\]
Thus rare visits pay for this step without any assumption on the size of \(p\).

On the remaining cofactor draw \(v\) uniformly in \(H\) until \(1+Q_b(v)\) is a unit. Return \(t=(1-Q_b(v))/(1+Q_b(v))\), \(y=2v/(1+Q_b(v))\) there. The inverse on the open chart is \(v=y/(1+t)\). Local rejection has probability \((p^{2k-1}-\epsilon_p p^{k-1})/p^{2k}\le2/p\), so the product of acceptance probabilities is at least \(\prod_{i=1}^s(1-2/(2i+1))=1/(2s+1)\). CRT completes the uniform point. This sampler constructs genuine points with hidden prime-power coordinates. It does not query the integer count.

For \(P_b\) use the same seed with extra coordinate zero. In the word sampler replace the bias \(\epsilon_p/p^k\) by \(-\epsilon_p/p^{k+1}\). In the point sampler the perpendicular form has odd dimension \(2k+1\) and exactly \(p^{2k}\) zeros modulo \(p\). The closed probability \(p^{2k}/(p^{2k+1}-\epsilon_p p^k)\) is at most \(u_p\): it is at most \(1/(p-1)\), which is at most \(u_p\) for \(p\ge3\). The expected number of field rejections including branch probability is now \(1/(1-\epsilon_p/p^{k+1})\le3/2\). In the open chart the nonzero-level field count is at most \(p^{2k}+p^k\), so the same unit-rejection bound applies. This gives the full uniform word/point law for the very ensemble in (4).

## A computed real mean and the precision for a divisor

For a fixed offset \(b_0\), let \(Z=\mathbb E_e[A_b]/n^{2k}\). Expansion of (2) and orthogonality of the word bits give
\[
 Z=\sum_{\substack{D\mid\operatorname{rad}(n)\\(g_j/D)=1\ {\rm for\ all}\ j}}
       \frac{(\ell^* b_0/D)}{D^k}.                                     \tag{3}
\]
The empty product is one. For \(k\ge2\), enumerate the squarefree \(D\le Y\) using an ordinary sieve, test \(D\mid n\), and evaluate the indicated Jacobi symbols without factoring \(n\). The omitted absolute sum is bounded by \(Y^{1-k}/(k-1)\). For \(B\) fractional bits, \(Y=2^{\lceil(B+2)/(k-1)\rceil}\) suffices. Round each of the retained terms to \(B+\lceil\log_2(Y+1)\rceil+2\) fractional bits to control summation error. The bit work is \(Y\,\operatorname{poly}(\ell,d,\log n,B,\log Y)\). In particular it is polynomial for \(k\ge B+3\) and quarter-scale for \(B/(k-1)=O((\log n)^{1/4}(\log\log n)^{3/4})\) when the separately charged polynomial parameters also fit the budget.

If just one nontrivial proper \(D\) obeys the mask equations, (3) is \(1\pm D^{-k}\). On balanced two-prime inputs an absolute approximation can take the value one whenever its tolerance exceeds the excess. A uniform \(B\)-bit computation by the displayed truncation at a tolerance smaller than \(D^{-k}\) has a prescribed cutoff larger than \(D\). This explains why raising the dimension pays for many absolute bits of the normalized mean without supplying the required factor. To recover the raw integer by ordinary real rounding one would instead need error below \(1/(2n^{2k})\). This is a precision requirement for that rounding procedure. It is not a lower bound on modular algorithms.

The finite protocol and checker use direct enumeration on eight dimension/modulus pairs. They verified 70 cyclic quadrics and 70 with the additional fixed coordinate, all 46 open-chart images tested, 400 mask panels for both families, the eight diagonal totient residues, and 280 direct low-modulus ternary comparisons. The modular tests identify exactly which square question survives. They do not decide it for a supplied general unit in quarter-scale time.
