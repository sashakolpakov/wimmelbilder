# Approximate polynomial tests of replicas at one common low

Use the globally normalized replica law on an odd modulus \(n>1\) from [Approximate quadratic tests of replicas at one common low](approximate-quadratic-tests-of-replicas-at-one-common-low.md). At the common unit low \(u\) there are \(s\) disjoint digit pairs of power \(m\). Write \(W_i=2(J_{2i-1}-J_{2i})\bmod n\), \(Y=u^2\), and \(\Delta_i=uW_i\bmod n\). Consider interval tests on integer polynomials in the observed tuple
\[
                 \big(Y,(\Delta_i)_{1\le i\le s},
                            (W_iW_j)_{1\le i\le j\le s}\big).
\]
For instance, a test can ask whether \([a\,\Delta_1^2\Delta_2+\beta]_n\) lies in a specified cyclic interval. All quantities in all tests use the same record.

**Corollary.** Supply a degree bound \(b\ge1\) on each polynomial in the displayed tuple, a maximum binary test depth \(d\ge1\), and a rational \(0<\epsilon\le1\). The quadratic-test sampler with the cutoff below has total variation error at most \(\epsilon\) on the adaptive transcript. The queries may use arbitrary integer coefficients, strides and offsets, chosen from previous bits and independent policy randomness. For fixed \(s,d\), expected bit work is polynomial in \(b,m,\lceil\log_2(2n)\rceil,1/\epsilon\) and the written inputs, plus the policy and modular polynomial evaluation costs. This holds for every prime factorization of \(n\). The degree dependence is on the numerical bound \(b\).

Put \(k=2b\), \(L=\lceil\log_2(2n)\rceil\), \(B=1+\lceil2\sqrt m\rceil\), and take
\[
 T=\max\left\{2m,k,\left\lceil
       \left[\frac{4k\,2^d(1+2L)^d B^s}{\epsilon}\right]^2
                                      \right\rceil\right\}.               \tag{1}
\]
Remove the entire powers of primes \(p\le T\) and draw the exact local \(u,W_i\) there. On the remaining cofactor jointly draw a uniform unit \(u\) and independent uniform \(W_i\). CRT reconstructs the coordinates for polynomial evaluation. The quadratic-test construction gives the exact draws on the known powers using their original cofactors and finds all required bases with \(O(T)\) trial divisors. [Construction and precision bounds](approximate-quadratic-tests-of-replicas-at-one-common-low.md#constructing-the-record)

## The prime-power estimate

Each coordinate in the displayed tuple is a homogeneous monomial of degree two in \(z=(u,W_1,\ldots,W_s)\). After substitution, collection of like terms, and removal of a constant phase, every combined Fourier test polynomial \(H(z)\) therefore has only monomials of degrees \(2\) through \(k\). Some or all of them can cancel. For \(D=p^e\parallel n\), the CRT exponent at \(D\) multiplies \(H\) by the unit \((n/D)^{-1}\), which we absorb into its coefficients.

Suppose \(p>T\) and at least one coefficient of \(H\) is nonzero modulo \(D\). Let \(g=p^c\), \(c<e\), be the common \(p\)-power content of those nonlinear coefficients, taking the minimum valuation. Consider the normalized complete sum of \(e_D(H(z)+\ell(z))\), where \(e_N(x)=\exp(2\pi i x/N)\) and \(\ell\) is any linear form. Summing over lifts modulo \(D/g\) annihilates the sum unless every coefficient of \(\ell\) is divisible by \(g\). When this divisibility holds, reduce to modulus \(p^v=D/g\) with polynomial \(G=(H+\ell)/g\). Its reduction \(\overline G\bmod p\) has some degree \(j\) satisfying \(2\le j\le k<p\). Indeed a nonlinear coefficient survives division by \(g\), regardless of the linear mark.

For \(v=1\), the highest homogeneous part \(G_j\) is nonzero at some vector \(w\) over \(\mathbb F_p\). We use the elementary fact that a nonzero polynomial of total degree \(a\) vanishes on a fraction at most \(a/p\) of a finite-field grid with all coordinates in \(\mathbb F_p\). To see this, write it as a polynomial of degree \(h\) in the last coordinate. The leading coefficient has degree at most \(a-h\) in the remaining coordinates. Away from its zeros the last coordinate contributes at most \(h\) roots, giving the claim by induction. Now partition into lines parallel to \(w\). On every line \(\overline G(x+tw)\) has degree exactly \(j\), with leading coefficient \(G_j(w)\). The univariate additive Weil bound gives absolute value at most \((j-1)/\sqrt p\) for each normalized line sum. Its hypotheses hold because \(e_p\) is nontrivial and \(p\nmid j\). The modern proof cited here specializes to a polynomial of degree \(j\) and multiplicative factor \(1\), giving \(j-1\) characteristic values of magnitude \(\sqrt p\). [Weil, *On Some Exponential Sums*](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), [Cochrane and Pinner, Theorem 1.1](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf#page=3)

For \(v\ge2\), sum first over the last digits \(h\in\mathbb F_p^{s+1}\) in \(z=x+p^{v-1}h\). The phase changes by \(e_p(\nabla\overline G(x)\cdot h)\), since second and higher Taylor terms vanish modulo \(p^v\). Only \(x\) with \(\nabla\overline G(x)=0\) survive. Differentiating a degree-\(j\) monomial in a variable of positive exponent produces a nonzero term of degree \(j-1\), since that exponent is less than \(p\). Adding the linear mark cannot remove that term. The grid estimate bounds the surviving fraction by \((j-1)/p\), also bounding the absolute value of the normalized complete sum.

These estimates allow all values of \(u\). Deleting \(p\mid u\) costs at most \(1/p\) in the expectation before division by \(1-1/p\), so in both cases the resulting absolute bound is \(2k/\sqrt p\). On a rough whole power, the true law differs from uniform unit \(u\) and independent uniform \(W_i\) by the product of the \(s\) difference densities in equation (3) of the quadratic-test note. Expanding them adds only linear marks, with total absolute coefficient mass \(C_m^s\le B^s\). Thus for an active rough power the true and surrogate absolute characteristic values are bounded by \(2kC_m^s/\sqrt p\) and \(2k/\sqrt p\), respectively.

## Transcript error

If every rough power is inactive, the remaining constant phase and the identically distributed known powers give equal expectations. Otherwise one active rough power bounds the difference of the two global characteristic values by \(2k(1+C_m^s)/\sqrt T\), using independence and the unit bound for all other factors. This includes polynomials that become constant at only some whole powers.

On fixing the external policy tape, each leaf indicator is a product of at most \(d\) interval indicators or their cyclic complements. Their normalized Fourier coefficient norms are at most \(1+2L\) each. Every product term has one combined polynomial of the type just bounded, even when different tests use different degrees and strides. Summing the bounds for at most \(2^d\) leaves gives total variation at most \(2^{d-1}(1+2L)^d\,2k(1+C_m^s)/\sqrt T\le\epsilon\). Averaging over the tape preserves this bound. The guarantee applies to the transcript for the supplied degree and depth. The polynomial extension was developed in joint discussion.
