# Smooth prime factors and precision of the reciprocal moment

Let \(N\ge3\) be odd, \(L=\operatorname{bitlen}N\), \(M=2^{3L+6}\), and \(y_x=[N/x]_M\) the positive canonical residue at an odd integer \(1\le x<M\). Consider the actual full-permutation sum
\[
 S=\sum_{x\text{ odd},\ 1\le x<M}\frac1{x^3y_x},\qquad Z=NS.
\]
The first result computes a relative approximation by finding small prime factors of the input. The second takes a supplied reading and recovers two comparable prime bases at coarser precision than integer rounding of the full divisor sum requires. All costs below are bit costs. [Full reciprocal-moment definition and exact receiver](divisor-sums-on-the-complete-dyadic-inverse-permutation.md)

## Computing the reading

Write \(D(n)=\sum_{d\mid n}d^{-2}\). Each \(x\mid N\) gives \(y_x=N/x\). Every other word has \(xy_x=N+jM\) with \(j\ge1\). Consequently
\[
 Z=D(N)+R_N,\qquad 0\le R_N<2N/M,\qquad
 \sum_{x>U,\ xy_x\ne N}\frac{N}{x^3y_x}\le\frac{N}{MU}\quad(U\ge1).
\]
These bounds use \(N/(x^3y_x)<N/(Mx^2)\) on false words. In particular \(1\le Z<3\).

For a dyadic accuracy \(0<\epsilon\le1/2\), take \(T=\lceil\sqrt{16L/\epsilon}\rceil\). Write \(N=HC\), extracting into \(H\) the full powers of the primes up to \(T\). The following deterministic implementation may cap the search at \(T_0=\min(T,\lfloor\sqrt N\rfloor)\) and absorb any remaining prime detected by primality testing into \(H\) as well. Its outcome is a fully factored \(H\) coprime to \(C\), with every prime of \(C\) above \(T\). If the cap was active, the remainder after removing the primes through \(T_0\) is prime or one.

To find the least prime divisor through \(T_0\) of a current remainder \(C_0>1\), set \(k=\lceil\sqrt{T_0}\rceil\). Build \(f(X)=\prod_{i=1}^k(X+i)\) modulo \(C_0\) by a product tree. Evaluate it at \(0,k,2k,\ldots,(k-1)k\) by a monic remainder tree. Find the first block with nonunit product and scan its at most \(k\) integers, stopping at \(T_0\). If there is a hit, the first integer with nonunit gcd is itself the least prime divisor, since each of its proper prime divisors is smaller. Remove its full multiplicity by division. A final incomplete block can only create extra work in that block. At most \(L+1\) passes suffice. Fast polynomial arithmetic over the residue ring costs \(\widetilde O(k\operatorname{poly}(L))\) per pass, including scanning and gcds. This is the Pollard–Strassen small-factor search. [Harvey and Hittmeir, §§1.2 and 2, with references to Pollard and Strassen](https://doi.org/10.1007/s40993-022-00387-w)

Compute \(D(H)\) exactly from its prime powers. Multiplicativity and \(-\log(1-u)\le2u\) for \(0\le u\le1/2\) give
\[
 0\le\log D(C)\le\sum_{p\mid C}-\log(1-p^{-2})\le 2L/T^2\le\epsilon/8.
\]
Thus the contribution omitted from \(D(N)\) by keeping \(D(H)\) is at most \((\epsilon/8)Z\). For \(\epsilon\ge4N/M\), return \(D(H)/N\) as the estimate of \(S\). Its relative error is at most \(\epsilon\), and its cost is \(\widetilde O(\epsilon^{-1/4}\operatorname{poly}(L,\log(1/\epsilon)))\). This improves the accuracy dependence of the direct address truncation at \(1/\epsilon\).

For finer precision also add to \(D(H)\) the actual false contributions to \(Z\) through \(U=\min(M-1,\lceil4N/(M\epsilon)\rceil)\), then divide by \(N\). At each odd address use modular inversion and the integer test \(xy_x\ne N\). The remaining false contribution is zero at the cap and at most \(\epsilon/4\) otherwise. Accumulating on a binary grid of mesh at most \(\epsilon/(8(U+1))\) costs only polynomial work per address and adds at most \(\epsilon/8\) absolute error in \(Z\). This gives an all-precision deterministic approximation with the additional cost \(O(U\operatorname{poly}(L,\log(1/\epsilon)))\). The small-prime search may already factor the input at fine accuracy.

## A supplied reading on a residual cofactor

Suppose a fully factored \(H\) coprime to \(C=N/H\) is available, possibly \(H=1\). Charge its acquisition if it was computed. Given a rational reading \(|\widetilde S/S-1|\le\epsilon\), set
\[
 z=N\widetilde S/D(H),\qquad e=3\epsilon+2N/M.
\]
Then \(|z-D(C)|\le e\). For arbitrary \(C\), already \(\epsilon\le1/(16C^2)\) suffices to round \(C^2z\) to \(\sigma_2(C)\), since \(2C^2N/M<1/32\). This reuses the original reading. The single-value divisor-sum reduction then factors \(C\) in expected polynomial additional work. [Bach, Miller and Shallit, §5](https://www.cs.cmu.edu/~glmiller/Publications/Papers/BMS86.pdf#page=7)

Now suppose \(C=p^a q^b\) for distinct odd primes within a factor of two, with positive exponents. Put \(c=a+b\), \(A=\max(a,b)\), \(R=C^{1/c}\). One reading at
\[
                 \epsilon\le R^{-4+2A/c}=C^{-4/c+2A/c^2}
\]
suffices for deterministic polynomial additional work. In particular \((8/9)\log_2 C+O(1)\) relative bits suffice for \(C=p^2q\). The algorithm enumerates the ordered exponents through \(\operatorname{bitlen}C\). On the successful orientation \(a=A\). For each guess, take \(y=(C/x^a)^{1/b}\) and restrict \(x,y\) to \([R/2,2R]\). In \(\tau=\log x\) the exact model is
\[
 \Psi(\tau)=\Big(\sum_{i=0}^a x^{-2i}\Big)\Big(\sum_{j=0}^b y^{-2j}\Big).
\]
At the true base it equals \(D(C)\). It is a positive sum of exponentials in \(\tau\). The \(x^{-2}\) term alone gives \(\Psi''\ge4/x^2\ge1/R^2\). The admissible domain is an interval in \(\tau\). On the two monotone sides of the minimum, \(|\Psi-z|\le e\) cuts out at most one interval each. An interval of log-length \(s\) on either side has variation at least \(s^2/(2R^2)\), by integrating the curvature from its end nearer the minimum. Each piece therefore has physical length at most \(4R^2\sqrt e\).

All endpoints have a polynomial-cost algebraic representation. For example, write \(x=t^b,\ y=\theta t^{-a},\ \theta=C^{1/b}>0\). The model and its derivative with respect to \(\log x\) are Laurent polynomials in \(t\) over the real algebraic field generated by \(\theta\). Clearing positive monomials gives univariate sign conditions of polynomial degree and height. The conditions \(R/2\le x,y\le2R\) can use \(c\)-th powers. Use real root isolation, or real sign decomposition in the fixed number of variables \(t,\theta\) with \(\theta^b=C\). Include either sign of \(\Psi'\) to keep the two monotone pieces separate, and clip each piece to dyadic bands \(2^h\le x<2^{h+1}\). Rational readings with polynomially many bits suffice at the stated precision. The cost includes reading the supplied representation.

## The power-divisor window and the cap on every guess

For \(L_C=\operatorname{bitlen} C\) and \(ah<L_C\), put \(W_a=2^{\lfloor a h^2/L_C\rfloor}\). Any supplied interval of \(W_a\) consecutive integers in that dyadic band can be searched in polynomial bit work for all \(d\) with \(d^a\mid C\). This window uses the multiplicity. Here are uniform constants for the usual power-divisor lattice. [Harvey and Hittmeir, searching one interval and finding integer roots](https://doi.org/10.1007/s40993-022-00387-w) · [Earlier multiplicity-one window](semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md#2-the-small-root-receiver-and-a-uniform-proof)

Enumerate directly if \(W_a<8\). Otherwise divide the window into eight translates \(d=d_0+t\), \(0\le t<X=W_a/8\). Set \(D_0=4L_C,\ m=4h\), so \(am<D_0\). For \(0\le i<D_0\) use coefficient rows of
\[
       C^{\max(0,m-\lfloor i/a\rfloor)}(d_0+T)^i,
\]
scaled by \(T\mapsto XT\). Their degrees give determinant \(C^{a m(m+1)/2}X^{D_0(D_0-1)/2}\). At a target every unscaled evaluation is divisible by \(d^{am}\), including for composite \(d\). LLL and Cauchy–Schwarz bound the base-two logarithm of the short polynomial's absolute value at \(t\), relative to \(d^{am}\), by
\[
 \tfrac12\log_2 D_0+(D_0-1)/4+
 \frac{L_C a m(m+1)}{2D_0}+\frac{D_0-1}{2}\log_2X-amh
 \le\tfrac12\log_2(4L_C)-5L_C+5/4+ah/2-a h^2/(2L_C)<0.
\]
Hence every target is an integer root of the nonzero short polynomial. The lattice dimension is \(O(L_C)\). Its entries, a reduced row and its unscaled polynomial have polynomial bit length. List the integer roots and verify interval membership and divisibility. A constant polynomial has no target. For a window clipped by a band endpoint it suffices to extend it to length \(W_a\) and verify the band on output. The divisibility bound only uses the target's own lower bound \(d\ge2^h\).

Skip bands with \(ah\ge L_C\). On every other band use at most \(2^{12}\) aligned windows per interval piece, skipping the piece if it needs more. This cap pays for every failed exponent guess. On the true band, \(h\ge\log_2 R-2\), \(L_C\le c\log_2 R+1\) give \(W_a\ge R^{a/c}/64\). Indeed, for \(v=\log_2 R\ge2\), \(v-(v-2)^2/(v+1/c)\le5\); smaller \(v\) is immediate. Since \(c\ge2\), \(2N/M\le R^{-4}/32\). At the stated accuracy \(4R^2\sqrt e\le8R^{a/c}\), so the true piece meets fewer than \(2^{12}\) windows. The correct branch finds \(p\). Test primality of candidates, divide out each full multiplicity, and test whether the remaining cofactor is the required power of a prime by exact integer roots and primality testing. Trivial remainders and prime powers can also be handled directly. Off the two-base promise the capped search still costs polynomial additional work and any returned factorization verifies.

The small-prime approximation prices the work to obtain \(S\). The two-base result prices how to use one supplied reading at an explicit accuracy. Inserting the first algorithm at that accuracy still incurs its numerical dependence on \(1/\epsilon\).
