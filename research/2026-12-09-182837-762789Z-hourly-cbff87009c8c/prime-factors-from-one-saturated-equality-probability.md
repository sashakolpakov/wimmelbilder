# Prime factors from one saturated equality probability

Let \(n\ge2\), \(L=\lceil\log_2(2n)\rceil\), and fix the public replication count \(b=16L\). One record starts from a uniform triple \((x,y_1,y_2)\bmod n\) satisfying \(((x-1)y_i)^L=0\bmod n\) for both indices, and reports \(w_i=x+y_i\bmod n\). Draw \(b\) independent records conditioned on equality of their complete ordered pairs. For this common pair observe
\[
                   E=\mathbf1_{(w_2-w_1)^L=0\bmod n}.
\]
The modular power tests equality at every prime base and allows arbitrary higher digits.

**One reading on the original modulus suffices.** An absolute reading of \(\Pr(E=1)\) to \(O(L^2/\log(2L))\) fractional bits yields the complete factorization of \(n\) by deterministic polynomial bit work. Already \(O(L)\) fractional bits give the sum of its distinct prime divisors. Without a scalar reading one can sample \(E\) exactly in polynomial expected bit work. One can also sample the number of failed local equalities conditional on at least one failure at that cost. Returning the actual difference under the same condition gives a factor with constant probability on inputs having at least two prime bases.

## The local probability

Write \(X=2^b\). Modulo \(p\mid n\) a pair of words allows the shared coordinate \(x=1\), with one more choice when both residues agree outside the singleton menu. Replication gives weight \(X\) to those \(p-1\) diagonal sites and weight one to every other site. In the diagonal sum there is one other site. The saturation exponent makes every lift to \(p^e\parallel n\) have the same higher-digit multiplicity. Independence over prime bases by CRT gives
\[
 \Pr(E=1)=\frac{A(X)}{B(X)},\qquad
 A(T)=\prod_{p\mid n}[1+(p-1)T],\qquad
 B(T)=\prod_{p\mid n}[p^2-p+1+(p-1)T].
\]
The roots of \(A\) are \(-1/(p-1)\in[-1,0)\) and the roots of \(B\) are \(-p-1/(p-1)\le-3\). The polynomials are therefore coprime over the rationals. Their coefficient sums are \(A(1)=\operatorname{rad}(n)\le n\) and \(B(1)=\operatorname{rad}(n)^2\le n^2\). [Shared-coordinate projection fibers](coupled-projections-of-modular-lines-with-a-common-coordinate.md#local-fibers-and-exact-sampling)

## Recovering both polynomials from one quotient

Let \(D\) be the largest integer \(d\) with \((d+1)!\le n\), computed by successive multiplication. The ordered prime bases satisfy \(p_i\ge i+1\), so both degrees are at most \(D\le L\). Also \(D=O(L/\log(2L))\), since the last half of the factors of \((d+1)!\) are at least \(d/2\). Let \(K=n^2X^D\). The reduced denominator of the probability is at most \(B(X)\le K\). Given a dyadic reading within \(1/(4K^2)\), continued fractions recover its unique reduced fraction \(u/v\) of denominator at most \(K\) within this tolerance. The true fraction is a convergent, and distinct fractions of bounded denominator differ by at least \(1/K^2\). The number of fractional bits sufficient is \(\lceil 2\log_2 K\rceil+2\).

Use pairs of integer coefficient vectors \((P,Q)\) of degrees at most \(D\) satisfying \(vP(X)-uQ(X)=0\). A basis consists of \((u,v)\) as a constant pair and the \(2D\) vectors \((T^i(T-X),0)\) and \((0,T^i(T-X))\) for \(0\le i<D\). Indeed \((P(X),Q(X))\) is an integer multiple of \((u,v)\), and both polynomials remaining after subtraction are divisible by the monic \(T-X\) over the integers. The basis has polynomially many bits.

The vector \((A,B)\) has Euclidean norm at most \(2n^2\). LLL in rank \(2D+1\) therefore returns a nonzero \((P,Q)\) of norm at most \(2^{D+1}n^2\). The polynomial \(H=PB-QA\) vanishes at \(X\). Every coefficient has magnitude at most \(2^{D+1}n^2(n^2+n)<X\), by the positive coefficient sums and \(b=16L\). Reduction modulo \(X\) makes the constant coefficient zero. Divide by \(T\) and repeat to conclude that \(H\) vanishes identically. Neither \(P\) nor \(Q\) can then be zero. Cancel their polynomial gcd and scale the numerator to have constant term one, recovering \(A\). Factor this univariate polynomial over the rationals in polynomial bit time. For each linear root \(z\) recover \(p=1-1/z\) and divide \(n\) to get the exponent. [Lenstra, Lenstra and Lovász, Proposition 1.11 and polynomial factorization](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)

## A shorter reading for the sum of the prime bases

Set \(s_1=\sum_{p\mid n}p\le n\). The product of distinct primes is at least their sum, by induction starting with one prime. A local failure has probability
\[
                 q_p=\frac{p}{X+p+1/(p-1)}.
\]
Thus \(0\le p-Xq_p\le p(p+1)/X\). Write \(q=1-A(X)/B(X)\), \(a=\sum_p q_p\). Inclusion-exclusion through pairs gives \(a-a^2/2\le q\le a\). Consequently
\[
          0\le s_1-Xq\le\frac{3n^2/2+n}{X}<1/8 .
\]
An absolute error \(1/(8X)\) in the supplied mean permits rounding \(Xq\) to \(s_1\). On a product of two distinct primes their sum and product give both by an integer square root. Square semiprimes can be tested directly.

## Exact random outputs and rare failures

Take the public gate probability \(\eta=n/X\). Since \(q\le a\le\eta\), return success if the gate closes. On opening, factor \(n\) by trial division and return failure with probability \(q/\eta\). This rational is then computable exactly with polynomial bit lengths. The gate pays the \(O(n\operatorname{poly}(L))\) factor search in expectation. Thus the Bernoulli sampler has polynomial expected bit cost. The chance of seeing even one failure in \(T\) independent observations is at most \(Tn/X\).

Let \(J\) count failing prime bases. By independence \(\Pr(J\ge2)\le a^2/2\), whereas \(\Pr(J\ge1)\ge a(1-a/2)>0\). Hence \(\Pr(J\ge2\mid J\ge1)\le a/(2-a)\le\eta\). To sample \(J\) given \(J\ge1\), return one on a closed \(\eta\)-gate. On opening, factor and form the probability polynomial \(\prod_{p\mid n}(1-q_p+q_p z)\) by rational multiplication. For each \(j\ge2\) assign the conditional-on-open probability \(\Pr(J=j)/(\eta\Pr(J\ge1))\), with the residual probability assigned to one. These entries have polynomial bit length. This gives the exact conditional count in polynomial expected bit work.

If the residue \(d=w_2-w_1\bmod n\) is instead supplied given \(J\ge1\), then \(J=1\) with probability at least \(1-\eta\). On an input with at least two prime bases, \(\gcd(n,d^L\bmod n)\) then contains all whole powers except the one failing base. This gives a verified proper divisor and permits recursion. Conversely, with known factors draw the indicators conditional on a failure by selecting the first failing base with weights \(q_p\prod_{\ell<p}(1-q_\ell)\), then drawing independent later indicators. Given the indicators, a passing base has zero difference modulo \(p\) and a failing base has uniform nonzero difference. Higher digits are uniform. CRT gives the exact conditional difference in polynomial expected bit time. This readout requires the residue, while the bit and conditional count admit the unconditional algorithms above.
