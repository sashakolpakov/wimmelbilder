# Dyadic resultant receivers for the cyclic quotient

A ratio of two odd cyclic resultants at \(O(\log N)\) precision determines the exact trace of the quadratic quotient. A single unweighted resultant residue suffices on every distinct-prime semiprime. For a fixed number of distinct prime factors, a second unweighted receiver uses a bounded number of powers of the input. The small modular arithmetic and recurrence reconstruction are paid. A quarter-cost evaluator for the implicit resultants remains open. [The exact constant-coefficient target](one-constant-coefficient-for-all-odd-inputs.md) · [Finite product and resultant identities](finite-product-ratios-and-primitive-projectors.md)

## An odd determinant and a bitwise exponent readout

Let \(N>1\) be odd, let \(u\bmod N\) be a unit, and put \(P_u=\sum_{y\bmod N}X^{uy^2}\), \(R_u=P_uP_1^{-1}\) in the cyclic ring. Determinants below are those of cyclic multiplication, equivalently resultants with first polynomial \(X^N-1\). Write \(n_+,n_-\) for the multiplicities of the signs \(+1,-1\) in the Fourier eigenvalues of \(R_u\). The zero frequency has sign \(+1\), and all other frequency indices pair with their negatives with the same sign, so \(n_+\) is odd and \(n_-\) is even.

Define the two odd integers
\[
 D_0=\operatorname{Res}(X^N-1,P_1),\qquad
 D_-=\operatorname{Res}(X^N-1,P_1-2P_u).
\]
They are odd since both multiplier polynomials reduce to one modulo two. Multiplicativity and the two eigenvalues give
\[
                        -D_-/D_0=3^{n_-}=9^{n_-/2}.             \tag{1}
\]
Thus dyadic residues of the two unit determinants, without their large ordinary integer values or a large leading zero valuation, suffice.

For \(k\ge3\), the order of 9 modulo \(2^k\) is \(2^{k-3}\). Indeed \(v_2(9^{2^j}-1)=j+3\) by successive squaring. Given the target on the right of (1) and an exponent recovered modulo \(2^j\), divide by that exponent's power of 9 and test modulo \(2^{j+4}\). The residual is one if the next bit is zero, and is \(9^{2^j}\) if it is one, at that precision. This recovers the exponent in polynomial bit work. Choose \(2^{k-3}>(N-1)/2\), for example \(k=\lceil\log_2N\rceil+3\). Then \(0\le n_-/2\le (N-1)/2\), so the recovered residue gives \(n_-/2\) exactly, and
\[
             N[X^0]R_u=n_+-n_-=N-4(n_-/2).
\]
This supplies the rational constant coefficient for the all-input split routine. If an exact evaluator supplies both odd cyclic resultants at this precision in uniform expected quarter cost, the complete all-input reduction follows. The receiver uses two evaluations per trial, and a trial outside the split event is charged as well.

## What the Smith form exposes

Alternatively \(P_1+3P_u\) has dyadic elementary divisors of valuation two on the \(+1\) eigenspace and valuation one on the \(-1\) eigenspace. To see this, \(E_u=(1-R_u)/2\) is an idempotent over \(\mathbb Z_2\) and the summands it splits off are free. The factor \(P_1\) acts invertibly, while \(1+3R_u=4-6E_u\) is scalar on each summand. The determinant valuation is \(2N-n_-\). In particular a mere determinant residue at \(O(\log N)\) dyadic precision is zero in this normalization. The Smith information would suffice, but the rank of \((P_1+3P_u)/2\) modulo two is exactly the rank of \(E_u\bmod2\), since \(P_1\) is one there. This identifies the rank calculation required by this route. It does not give a rank evaluator for the implicit cyclic matrix.

A dense resultant implementation has degree \(N\) and its coefficients are formed by visiting the full quadratic-residue list. Producing the unweighted determinant as an ordinary integer would itself use \(\Theta(N\log N)\) bits, because each Gauss eigenvalue has modulus between \(\sqrt N\) and \(N\). Equation (1) needs only its dyadic residue. These are costs of the dense and ordinary-output implementations, rather than lower bounds for modular resultants.

## Unweighted resultants and a small recurrence

Let \(\ell_2\) denote the 2-adic logarithm on odd units, with \(\ell_2(-1)=0\). It is computed at binary precision by changing the sign to land in \(1+4\mathbb Z_2\) and using the convergent logarithm series. The displayed precision of the unit determines the logarithm at that precision. Write \(D_0(n)\) for the unweighted resultant with modulus parameter \(n\).

The complete Gauss magnitude at reduced denominator \(m\mid n\) is \(n/\sqrt m\) for \(P_1\). Conjugate frequencies pair, so
\[
 D_0(n)^2=n^{2n}\prod_{m\mid n}m^{-\varphi(m)}.
\]
Taking the 2-adic logarithm of this integer identity gives
\[
 \frac2n\ell_2(D_0(n))-\ell_2(n)
   =\sum_{p^e\parallel n}\ell_2(p)\sum_{a=1}^e p^{-a}.            \tag{2}
\]
For example, at a uniform local frequency the reduced denominator is \(p^j\) with probability \(\varphi(p^j)/p^e\). Its exponent deficit \(e-j\) has mean \(\sum_{a=1}^e p^{-a}\), since the probability of deficit at least \(a\) is \(p^{-a}\). This proves the right side of (2) with repeated prime factors included.

Suppose \(R\) is a supplied upper bound on the number of distinct primes of \(N\), and take \(R\le\lceil\log_2 N\rceil\). For \(j=1,\ldots,2R\) query the unweighted determinant at \(n=N^j\), and set
\[
 G_j=\frac2{N^j}\ell_2(D_0(N^j))-j\ell_2(N),\qquad G_0=0 .
\]
If \(N=\prod_{i=1}^r p_i^{e_i}\), put \(\lambda_i=p_i^{-e_i}\) and \(W_i=\ell_2(p_i)/(p_i-1)\). Equation (2) gives \(G_j=\sum_i W_i(1-\lambda_i^j)\). The consecutive differences therefore satisfy the finite exponential recurrence
\[
             s_j=G_{j+1}-G_j
                  =\sum_{i=1}^r w_i\lambda_i^j,
             \qquad w_i=W_i(1-\lambda_i),\quad 0\le j<2R.        \tag{3}
\]

The \(r\times r\) leading Hankel matrix with entries \(s_{a+b}\), \(0\le a,b<r\), has determinant
\[
                  \Big(\prod_i w_i\Big)
                  \prod_{i<j}(\lambda_i-\lambda_j)^2 .
\]
The weights are nonzero. For an odd prime \(p\), \(v_2(\ell_2(p))\) equals \(v_2(p-1)\) if \(p\equiv1\bmod4\) and \(v_2(p+1)\) otherwise. Thus each weight has nonnegative valuation at most \(2\log_2 d_i\), where \(d_i=p_i^{e_i}\), using also \(v_2(1-\lambda_i)=v_2(d_i-1)\). A node difference has valuation at most \(\log_2 d_i+\log_2 d_j\), by its nonzero numerator \(d_j-d_i\). The Hankel determinant therefore has valuation at most \(2r\log_2 N\). Larger leading Hankel matrices vanish. Working at \(2R\lceil\log_2(N+1)\rceil\) plus \(O(\log N)\) extra bits identifies \(r\) as the largest size with a nonzero leading determinant at the working precision.

Solve the \(r\)-dimensional linear recurrence system for the monic polynomial
\[
 \Lambda(T)=\prod_{i=1}^r(T-\lambda_i):
 \qquad
 \sum_{b=0}^{r-1}\Lambda_b s_{a+b}=-s_{a+r},\quad 0\le a<r .
\]
Cramer's rule loses at most the stated determinant valuation. One may compute the small integer determinants of modular representatives, divide off the common dyadic valuation, and invert the remaining odd denominator. The true recurrence coefficients are dyadic integers. Multiplying \(\Lambda\) by \(N\) gives integer coefficients because each subset of nodes has denominator dividing \(N\). Their magnitudes are at most \(N\,2^R\), so retain \(b\) bits with \(2^{b-1}>N2^R\); this is \(O(\log N)\) under the stated bound on \(R\), and gives the coefficients exactly as signed integers. Rational polynomial factorization recovers the nodes, whose reciprocals are the prime-power factors of \(N\). Perfect-power extraction and primality checks give the individual primes and multiplicities, and their product is verified.

All arithmetic in this receiver, outside the determinant calls, is polynomial in \(R\) and \(\log N\), including the \(O(R\log N)\) precision and small Hankel determinants. For a fixed bound \(R\), the \(2R\) queried moduli have binary lengths \(O(\log N)\) and the precision is \(O(\log N)\). In particular four unweighted resultant calls suffice for distinct-prime semiprimes, with no balance restriction. If the factors are \(p,q\), the coefficient of \(T\) in the recovered quadratic is \(-1/p-1/q\), so multiplication by \(-N\) gives \(p+q\). For growing \(R\), both the queried lengths and precision must be charged. A quarter-cost guarantee in the size of an input \(N^j\) then leads to an exponent with \((R\log N)^{1/4}\), so this unweighted receiver alone is not an all-input quarter-cost transfer.

## One unweighted determinant on a semiprime

For distinct odd primes \(N=pq\), even the amplified inputs can be avoided in the receiver. Let \(T=(p+q)/2\), \(D=(p-q)/2\), and compute from the single determinant
\[
 F=2\ell_2(D_0(N))-N\ell_2(N)=q\ell_2(p)+p\ell_2(q)
\]
by (2). We show that \(F\bmod2^k\) for \(k=2\lceil\log_2(N+1)\rceil+10\) determines a short list of candidates for \(T\) at polynomial bit cost. The sign of \(D\) has no effect.

If \(N\equiv3\bmod4\), then \(T\) is even and \(D\) odd. Since \(\ell_2(-1)=0\), expand \(\ell_2(p/q)\) as
\(2\operatorname{artanh}(T/D)\), whose series converges for the even argument. With \(T=2z\) this gives
\[
 \frac{F(2z)}4=z\left(\frac{\ell_2(N)}2-1-
       \sum_{j\ge1}\frac{(4z^2/(4z^2-N))^j}{2j+1}\right).
\]
The coefficient of the linear term is odd, and the remaining power-series coefficients are divisible by four. This is an isometry on \(\mathbb Z_2\), since the differences of the higher terms are divisible by four times the difference of the arguments. One-bit lifting recovers \(z\) to the supplied precision minus two bits.

If \(N\equiv1\bmod4\), then \(T\) is odd and \(D\) even. Put \(\delta(T)=1-N/T^2=D^2/T^2\). Expanding \(\ell_2(p/q)=2\operatorname{artanh}(D/T)\) gives
\[
 F(T)=T\ell_2(N)-2T\sum_{j\ge1}\frac{\delta(T)^j}{2j-1},
 \qquad
 F'(T)=\ell_2(N)-4-2G(\delta(T)),\qquad
 G(z)=\sum_{j\ge1}\frac{z^j}{2j+1}.                               \tag{4}
\]
On the odd units \(\delta(T)\in4\mathbb Z_2\). The function \(G\) is an isometry there: in a divided difference its first coefficient is \(1/3\) and all others contribute multiples of four. For \(T,U\) in the same odd class modulo four, the exact difference of their \(\delta\)'s has valuation \(v_2(T-U)+1\), since \(T+U\equiv2\bmod4\). Thus
\[
                      v_2(F'(T)-F'(U))=v_2(T-U)+2.               \tag{5}
\]

Every Taylor coefficient of \(F\) at an odd point \(T_0\) is even. In fact the expansion of \(\delta(T_0+w)\) has integral coefficients, and the power series for the sum in (4) can be expanded around \(\delta(T_0)\in4\mathbb Z_2\) with integral coefficients. Multiplication by \(-2(T_0+w)\) and addition of \((T_0+w)\ell_2(N)\) prove the assertion. Moreover \(F''(T_0)/2=-2N G'(\delta(T_0))/T_0^3\) has valuation one. In particular the remainder after the linear term in \(F(T_0+w)\) is divisible by \(2w^2\) for every even \(w\).

On each odd class modulo four, equation (5) makes the image of \(F'\) one coset modulo sixteen. The scaled map on that class is bijective onto the coset, by lifting one bit at a time. If the coset omits zero, \(F'\) has constant valuation at most three there. Split such a class into its classes modulo eight. On each the linear term dominates the remainder in differences, and \(F\) is a scaled isometry. The usual bit lifting therefore recovers at most one candidate in each such class.

If the derivative coset contains zero, compute its unique stationary argument \(T_*\) by the same lifting of \(F'\). In the other modulo-eight class of that modulo-four branch, every point has \(v_2(T-T_*)=2\), so (5) gives derivative valuation four. Split this other class modulo sixteen to make the linear term dominate. In the central class \(T=T_*+w\), \(w\in8\mathbb Z_2\), Taylor expansion gives
\[
 F(T_*+w)-F(T_*)=2A w^2 B(w),\qquad
 A=F''(T_*)/4\in\mathbb Z_2^*,\qquad B(w)\in1+w\mathbb Z_2[[w]].
\]
Here \(B(w)\equiv1\bmod8\), so it has a unique square root congruent to one modulo four. The map \(w\mapsto w\sqrt{B(w)}\) is a bijective isometry of \(8\mathbb Z_2\). For two arguments, the difference of the square roots is divisible by their difference divided by two, from the difference-of-squares identity and the valuation-one sum of the roots. Multiplying this error by an argument in \(8\mathbb Z_2\) leaves the leading difference unchanged in valuation. The isometry is onto by lifting in successive binary residue classes.

One dyadic square-root congruence therefore handles the stationary class. Divide the observed difference by \(2A\), rejecting this class if it is odd before the division by two. If the resulting target vanishes modulo \(2^m\), its square roots are zero modulo \(2^{\lceil m/2\rceil}\). Otherwise its valuation must be even, \(2b\), and division by \(2^{2b}\) reduces to at most four odd root residues modulo \(2^{m-2b}\). Each gives the original root modulo \(2^{m-b}\), which is at least \(2^{\lceil m/2\rceil}\). Invert the isometry on each such residue of the required central class. With \(m=k-1\) the resulting \(T\) residues determine candidates within \(1\le T\le N\). Verify each by checking that \(T^2-N\) is an integer square and that the resulting \(T\pm\sqrt{T^2-N}\) are proper factors.

All series in these steps converge at polynomial rates in the required binary precision. The Taylor coefficients at \(T_*\) used for \(B(w)\) can be formed by expanding (4) with \(T_*\) supplied to the working binary precision. The inverse square \((T_*+w)^{-2}\) has integral Taylor coefficients, and in the \(j\)-th summand of (4) the coefficient of \(w^d\) contains \(\delta(T_*)^{j-d}\) when \(j\ge d\). Thus the precision loss from removing the factor two is bounded and truncation needs only polynomially many coefficients and summands. The logarithm, derivative lifts, dyadic square-root branches and isometry inversion all take polynomial bit work. This establishes the receiver from a single unweighted determinant residue for all distinct odd semiprimes, without providing the determinant residue itself.

Explicit small cyclic matrix elimination checked 74 toy signed determinant cases. Unweighted determinant residues generated from the proved factored formula supplied seven toy recurrence reconstructions including repeated prime powers, and 55 toy semiprime reconstructions from a single residue including 14 stationary branches. The latter checks test the receivers and do not evaluate the unweighted resultant without the factors.

The root's independent [dense determinant checker](check-dyadic-resultant-trace.py) and [saved report](dyadic-resultant-trace-check-2026-12-07.json) additionally verify the signed determinant identity and bitwise exponent readout for all 50 units on four fixed toy moduli, including a repeated prime power. It forms the actual integer cyclic matrices and compares the recovered trace with the separate reduced-denominator Jacobi formula. The [checked generic algorithms](truncated-resultants-and-the-implicit-square-input.md) still charge the expanded degree and do not supply the missing implicit evaluator.
