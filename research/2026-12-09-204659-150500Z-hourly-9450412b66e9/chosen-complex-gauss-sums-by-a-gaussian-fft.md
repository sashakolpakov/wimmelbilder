# Chosen complex Gauss sums by a Gaussian FFT

Let \(p\ge3\) be a supplied prime and let \(\chi\) be a supplied nontrivial multiplicative character modulo \(p\), extended by zero at multiples of \(p\). Its values are in a specified complex embedding. Assume that a certified approximation to \(\chi(x)\), to \(t\) absolute fractional bits, costs polynomial work in \(t+\log p\) and the written character description. For example, a fixed-order character given by a finite-field power and a specified correspondence of roots of unity has this property. No discrete logarithm on all of \(\mathbb F_p^*\) is an input primitive.

For a supplied integer \(b\ge0\), there is a deterministic algorithm computing
\[
                  G(\chi)=\sum_{x\bmod p}\chi(x)e^{2\pi i x/p}
\]
to absolute error \(2^{-b}\), in \(\sqrt p\,\operatorname{poly}(b+\log p)\) bit work, with the character-description cost included. A short FFT finds a certified nonzero Gaussian transform; a second Gaussian sum gives a ratio for the actual chosen Gauss sum. There is no unresolved root of unity and no complete numerical \(p\)-term sum. For a character of fixed exact order, an additional finite algebraic construction turns this into a reusable exact cache: preparation costs \(\sqrt p\,\operatorname{poly}(\log p)\), and subsequent refinement to \(b\) bits costs only \(\operatorname{poly}(b+\log p)\).

The proof uses ordinary Gaussian Poisson summation and finite Fourier orthogonality. It is independent of the special quartic sign formula used in the [ramified quartic-carry source](coherent-interval-banks-of-a-ramified-quartic-carry.md). The numerical square-root preparation remains charged.

## The ratio with the positive additive character

Write \(e(z)=e^{2\pi i z}\), and for a real \(u\) define
\[
 \Theta(u)=\sum_{n\in\mathbb Z}\chi(n)e^{-\pi n^2/p}e(nu/p),
 \qquad
 S(u)=\sum_{k\in\mathbb Z}\overline{\chi(k)}
                                  e^{-\pi(k-u)^2/p}.       \tag{1}
\]
Both series converge absolutely. The exact identity is
\[
                         \Theta(u)=\frac{G(\chi)}{\sqrt p}S(u).
                                                               \tag{2}
\]
Here and below \(\sqrt p\) is the positive real root. To check the convention directly, split the first sum into residue classes \(n=a+pj\). Poisson summation on this progression gives
\[
 \sum_j e^{-\pi(a+pj)^2/p}e((a+pj)u/p)
       =\frac1{\sqrt p}\sum_{k\in\mathbb Z}
          e^{-\pi(k-u)^2/p}e(ka/p).
\]
The inner finite character sum is
\(\sum_{a\bmod p}\chi(a)e(ka/p)=\overline{\chi(k)}G(\chi)\), including \(k=0\), where both sides vanish. This proves (2), with no choice of a radical branch.

The elementary norm identity
\[
                               |G(\chi)|=\sqrt p           \tag{3}
\]
is essential. It follows by expanding the squared absolute value, substituting \(x=ty\) for nonzero \(y\), and using the nontrivial-character sum. Consequently \(|S(u)|=|\Theta(u)|\). We will find a \(u\) for which these quantities have a fixed positive lower bound, rather than assume a theta value is nonzero.

## A finite FFT supplies that nonzero value

Put
\[
 B=b+\lceil\log_2p\rceil+20,\qquad
 R=\lceil2\sqrt{pB}\rceil,\qquad
 H=2^{\lceil\log_2(4R+4)\rceil}.                           \tag{4}
\]
All these integers have polynomial written length, although \(R\) and \(H\) have numerical size \(O(\sqrt{pB})\). Standard Gaussian tail comparison gives, uniformly in real \(u\),
\[
 \sum_{|n|>R}e^{-\pi n^2/p}<2^{-B},\qquad
 \sum_{|k-u|>R}e^{-\pi(k-u)^2/p}<2^{-B}.                   \tag{5}
\]
For completeness, the latter sum is at most
\(2e^{-\pi(R-1)^2/p}(1+p/(2\pi(R-1)))\). Since \(R-1\ge\sqrt{pB}\), it is at most \(4p e^{-\pi B}<2^{-B}\) for the choice (4). The unshifted bound is the same estimate. Absolute character values are at most one, so these bounds also apply to (1).

Place
\[
                      a_n=\chi(n)e^{-\pi n^2/p},\quad |n|\le R,
\]
at positions \(n\bmod H\) of an \(H\)-entry array, putting zero in every unused position. These positions are all distinct: \(2R+1<H\). An unnormalized FFT computes
\[
              A_j=\sum_{|n|\le R}a_n e(nj/H),\quad 0\le j<H.
                                                               \tag{6}
\]
Finite Parseval gives
\[
            \frac1H\sum_j|A_j|^2=\sum_{|n|\le R}|a_n|^2
                              \ge |a_1|^2=e^{-2\pi/p}.
\]
Thus \(\max_j|A_j|\ge e^{-\pi/p}>1/3\). Approximate every \(A_j\) with certified absolute error at most \(1/64\), and choose an index \(j_*\) maximizing the squared modulus of the resulting dyadic complex values. Comparing these dyadic squares is exact. By (5), for
\[
                              u_*=\frac{p j_*}{H},         \tag{7}
\]
we have
\[
                |\Theta(u_*)|\ge\frac13-\frac2{64}-2^{-B}>\frac14,
                    \qquad |S(u_*)|>\frac14.              \tag{8}
\]
There is no numerical search over \(p\) angles: there are \(H=O(\sqrt{pB})\) FFT outputs.

The constant-accuracy FFT is a bit algorithm. Its inputs have absolute value at most one. Approximating the inputs and twiddle factors with \(O(\log H)\) guard bits bounds the accumulated error by \(O(H\log H)\) times the elementary rounding error; this follows by induction through the butterfly stages. Certified rational-angle sine and cosine evaluation therefore gives the stated \(1/64\) enclosures in \(O(H\log H)\) operations with polynomial-size mantissas. Using more guard bits only changes a polynomial factor. Character evaluations at these working precisions are included in the invoice.

## Fine evaluation and division

Now evaluate just the selected \(\Theta(u_*)\) from its \(|n|\le R\) series, and \(S(u_*)\) from the integers satisfying \(|k-u_*|\le R\), to total absolute error at most \(2^{1-B}\) each. Each contains \(O(R)\) terms. Although \(u_*\) may be close to \(p\), the second sum is centered at \(u_*\); it does not run from zero to that center. Character arguments are reduced modulo \(p\). The rational center \(p j_*/H\), all nearby integers, and all Gaussian exponents have polynomial bit length. Termwise absolute enclosures using \(B+O(\log R)\) bits pay the summation error; (5) pays the omitted tails.

If these approximations are \(A,C\), (8) gives \(|C|>1/8\). Since \(|\Theta/S|=1\),
\[
 \left|\frac AC-\frac{\Theta(u_*)}{S(u_*)}\right|
                         \le16\cdot2^{1-B}.                \tag{9}
\]
Approximate \(\sqrt p\) to absolute error \(2^{1-B}\) as well. Equations (2), (4), and (9) then give an absolute \(2^{-b}\) enclosure for \(G(\chi)\). The denominator guard is a fixed constant; no unknown nonvanishing estimate or rare successful angle is charged implicitly.

The two finite Gaussian series cost \(O(R)\) certified character and exponential evaluations, and the initial FFT costs \(O(H\log H)\). Since \(R,H=O(\sqrt{pB})\), the total bit work is \(\sqrt p\,\operatorname{poly}(b+\log p)\), as claimed. This theorem concerns the specified complex embedding, not merely a polynomial satisfied by the Gauss sum or a \(p\)-adic embedding.

## An exact reusable cache at fixed character order

Suppose now that the exact order \(d\ge2\) of \(\chi\) is fixed and supplied. Put \(D=d\varphi(d)\), and consider
\[
             P(X)=\prod_{s\in(\mathbb Z/d\mathbb Z)^*}
                             \left(X^d-G(\chi^s)^d\right). \tag{10}
\]
This is a monic polynomial in \(\mathbb Z[X]\), of degree \(D\). Indeed, every Gauss sum is an algebraic integer. An automorphism of the \(p\)-th roots of unity multiplies each \(G(\chi^s)\) by a \(d\)-th root of unity, which disappears after the \(d\)-th power. An automorphism of the \(d\)-th roots of unity permutes \(s\). Since \(d\mid p-1\), the two cyclotomic conductors are coprime, and these describe all automorphisms of their compositum. Hence the coefficients in (10) are rational algebraic integers.

All roots of \(P\) have absolute value \(\sqrt p\), so every coefficient is bounded by \(2^D p^{D/2}\). Evaluate the finitely many \(G(\chi^s)\) using the preceding algorithm to \(O_d(\log p)\) bits, multiply the factors in (10) with certified errors, and round the real coefficients to integers once the errors are below \(1/4\). Imaginary parts enclose zero. This acquires \(P\) exactly in \(\sqrt p\,\operatorname{poly}_d(\log p)\) work.

Take its monic squarefree part \(P_0=P/\gcd(P,P')\) over \(\mathbb Q\). It remains integral, and all its roots are among those of \(P\). Distinct roots of \(P_0\) are separated by at least \((2\sqrt p)^{-D^2}\): its nonzero discriminant is an integer of absolute value at least one, while every other root difference has absolute value at most \(2\sqrt p\). Evaluate the chosen \(G(\chi)\) to certified error smaller than one sixteenth of this separation. A rational disk centered at that approximation, with radius twice its error bound, contains this root and no other root of \(P_0\). Thus \(O_d(\log p)\) bits directly supply an isolating disk for the chosen embedding, without a whole-plane subdivision. The exact polynomial and this disk are the cache.

Refining that fixed-degree isolated root to \(b\) absolute bits costs only \(\operatorname{poly}_d(b+\log p)\), without a new \(\sqrt p\)-length sum. Explicitly, the root separation gives \(|P_0'(G(\chi))|\ge p^{-O_d(1)}\), while the other derivatives near that root are bounded by \(p^{O_d(1)}\). An additional \(O_d(\log p)\)-bit approximation enters a certified Newton neighborhood; interval Newton with doubling precision then gives the stated bit bound. Repeated roots in \(P\), coincidences between conjugate descriptions, and real Gauss sums cause no issue because \(P_0\) and its isolating regions are used. The constants here depend on fixed \(d\); no uniform polynomial bound in an unbounded numerical order is asserted.

## Fixed-degree pure monomial sums

For a fixed positive integer \(k\), set \(d=\gcd(k,p-1)\). If \(d=1\), the complete sum \(\sum_{x\bmod p}e_p(a x^k)\) is zero for \(a\ne0\). Otherwise construct a character of exact order \(d\): choose random \(g\in\mathbb F_p^*\), put \(\eta=g^{(p-1)/d}\), and test its exact order using only the prime factors of the fixed integer \(d\). Success probability is \(\varphi(d)/d\). The table \(\eta^j\leftrightarrow e(j/d)\), \(0\le j<d\), evaluates the character by a field power and a table of size \(d\). This requires no factorization of \(p-1\); the fixed numerical \(k\)-cost is included.

For a unit coefficient \(a\), character orthogonality gives
\[
 \sum_{x\bmod p}e_p(a x^k)
       =\sum_{j=1}^{d-1}\chi(a)^{-j}G(\chi^j).              \tag{11}
\]
Prepare the fixed-order caches for the nonprincipal characters in this sum. Thereafter any requested coefficient and absolute precision cost polynomial work. The corresponding mean over nonzero \(x\) is obtained by subtracting one and dividing by \(p-1\), and has absolute value \(O_k(p^{-1/2})\). These are pure monomial phases; (11) does not evaluate a general mixed polynomial such as \(a x^4+b x^2\).

Consequently the selected-prime interval-score and cached positive-race mechanism of the quadratic and quartic carry sources applies to any fixed-degree pure monomial of a unit slope, whenever that monomial is actually the supplied physical observation. One newly exposed selected prime \(q\in(X,4X]\) has preparation cost \(\sqrt q\,\operatorname{poly}_k(\log q)\); the old unresolved strip has size \(O_k(L/\sqrt X)\) and pays it. Other selected slope coordinates are sampled physically. Preparation is outside the retry loop, and subsequent score coins use the fixed-order cache. This is a transfer of a proved local contractor, not an assumption that arbitrary higher carries or joint mixed phases have been acquired.

The numerical \(\sqrt p\) operation is useful behind this explicitly paid rare-search branch. By itself it does not give a quarter-exponent factoring algorithm, a prime-modulus Kloosterman contractor, or the full factor-revealing carry. The nonzero FFT selection and fixed-order algebraic cache were developed in discussion with ROOT and the independent source reviewer.
