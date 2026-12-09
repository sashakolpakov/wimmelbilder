# A fixed starting phase for mixed Pell witnesses

Take distinct odd primes \(p,q\in[\sqrt X,\sqrt{2X}]\) and \(N=pq\). For every fixed rational \(A>1\), apart from \(X^{1/2+1/(2A)+o(1)}\) ordered pairs, there are a squarefree positive \(c\ll_A(\log X)^{2A}\) and a primitive mixed solution
\[
 x^2-cNy^2=z^2,\qquad z<N^{1/4},\qquad
 \log_2(2+|y|)\ll_A X^{199/400}(\log X)^{O_A(1)} .
\]
Here mixed means the two signs of \(x/z\bmod p,q\) differ. This statement allows all odd residue classes of the two input primes and all class numbers. The height bound concerns the fixed starting phase zero. The [continued-fraction enumeration](mixed-square-norm-coverage.md) therefore succeeds at this bit-height cap on the indicated inputs by scanning the helper integers with \(K=1\). Its proved bit cost is polynomial in the numerical cap, the helper limit and \(\log N\). The requested quarter bound would require a bit-height cap \(\exp(O((\log N)^{1/4}(\log\log N)^{3/4}))\).

## The useful helper and the prime interval

The [unconditional helper estimate](prime-power-mixed-pell-witnesses.md) supplies at least one squarefree \(c\ll_A(\log X)^{2A}\), prime to \(N\), with at most two prime factors and \(D=cN\equiv1\bmod8\), outside the exceptional count in the theorem. It supplies this through explicit sufficient events that preclude a unit of norm minus one and make the positive fundamental norm-one unit \(\varepsilon>1\) mixed. Fix any such helper in the proof. Write \(h\) for the ordinary class number and \(R=\log\varepsilon\) for the ordinary regulator of \(F=\mathbb Q(\sqrt D)\). The real quadratic class number formula gives the effective upper bound \(hR\ll\sqrt D\log(2D)\). Choose \(Y\) to be the largest power of two at most \(X^{1/4}/8\), and let \(m=\pi(2Y)-\pi(Y)\). All estimates below hold simultaneously for all allowed helpers. Neither the helper that works nor \(h,R,\varepsilon\) is required by the scan.

## Prime counts in the principal class

Fix \(\delta=1/100\). We use the squarefree-product large sieve and Newton inequalities proved in the [prime-class estimate](composite-denominators-and-mixed-prime-classes.md). At the present scale \(k=\lceil16\log X/\log(2Y)\rceil\) and \(X^{16}\le V=(2Y)^k\le 2X^{16+1/4}\). For any prescribed fixed constant times \(X(\log X)^{2A}\) as conductor bound, the family term of the \(\mathrm{GL}_2\) sieve remains \(<X^{16}\) for all large \(X\). The number of dihedral representations of this bounded conductor with real prime traces of absolute value at most two for which the prime sum over \((Y,2Y]\) exceeds \(mY^{-\delta}\) in absolute value is at most \(X^{(32+1/2)\delta+o(1)}\). Here the sieve zeros coefficients at primes dividing the arithmetic conductor. For the fields under consideration all prime factors of \(D\) lie outside this interval. The estimate counts all indicated representations together. Each arising by unramified induction from such a field has arithmetic conductor exactly \(D\), also when its two archimedean parameters are nonzero. Each exceptional \(D\) gives at most \(X^{o(1)}\) choices of input factors. We can therefore exclude fewer than \(X^{0.4}\) additional pairs to guarantee the trace bound for every such representation used below. [Thorner and Zaman, Theorem 1.1 and (1.3)](https://arxiv.org/pdf/1906.07717#page=2) [Humphries, Theorem 4.1 and Lemma 4.2](https://arxiv.org/pdf/1502.06885#page=15)

For each candidate \(c\), filter rational primes in \((Y,2Y]\) by \(\ell\equiv1\bmod8\) and \((\ell/r)=+1\) for every \(r\mid c\). Since \(8c\) is bounded by a fixed power of \(\log Y\), Siegel–Walfisz and the Chinese remainder theorem give list size \((1+o(1))m/(4\cdot 2^{\omega(c)})\) uniformly. On each of these lists the quadratic large sieve argument of the prime-class estimate, with bias threshold \(1/\log X\), applies verbatim to \(p,q,pq\). The comparable list size is all the coefficient bound requires. The union over the polylogarithmically many \(c\)'s costs \(X^{o(1)}\). Outside \(X^{1/2+o(1)}\) pairs, the further two conditions \((\ell/p)=(\ell/q)=+1\) retain \((1/4+o(1))\) of each filtered list. Since \(\omega(c)\le2\), at least \(m/70\) primes eventually satisfy all conditions for each \(c\). [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html) [Heath-Brown, quadratic large sieve](https://doi.org/10.4064/aa-72-3-235-275)

Such a prime splits in \(F\) and in every unramified quadratic class extension attached to a real ordinary class character. To verify the latter assertion, conjugation inverts ideal classes and thus preserves the subgroup defining the extension. The quadratic extension over \(F\) is Galois of degree four over \(\mathbb Q\). At the odd ramified prime \(p\) the inertia group has order two and surjects onto \(\mathrm{Gal}(F/\mathbb Q)\), since the upper extension is unramified over \(F\). Hence the degree-four group is biquadratic. Its quadratic subfields have radicands supported on primes dividing \(2D\), up to sign. The conditions on \(\ell\) make every such radicand a square modulo \(\ell\) by quadratic reciprocity.

Let \(M_0\) count the two orientations of split prime ideals of principal class with norm in the band. Project onto that class by ordinary character orthogonality. The real characters, including the trivial character, contribute a nonnegative sum at each split ideal, either zero or their full number. At every prime in the previous paragraph they contribute their full number twice. For every nonreal character the induced cusp representation obeys the trace bound, with inert prime trace zero. It follows that for an absolute \(c_0>0\), for example \(1/100\),
\[
 M_0\ \ge\ c_0m/h-mY^{-\delta}.
\]

## Measuring the position of a generator

On principal fractional ideals set \(t((\gamma))=\log|\gamma/\bar\gamma|\bmod 2R\), where the bar denotes quadratic conjugation and the first real embedding is fixed. This is well-defined modulo \(2R\) by the unit theorem. Extend the character \(\exp(\pi i t/R)\) to fractional ideals. Such an extension \(\mu\) exists since the circle group is divisible, or by extending through the cyclic factors of the finite class quotient and taking roots in the circle. Together with the inverse of the prescribed character at the two real places, this is an unramified Hecke character. We only use it in the proof.

For \(1\le j\le J=\lfloor R\rfloor\) and any ordinary class character \(\psi\), the character \(\nu=\mu^j\psi\) is trivial on rational principal ideals, and \(\nu^\sigma=\nu^{-1}\) on ideals. Its two archimedean parameters are opposite and have absolute value \(\pi j/R\le\pi\). They are nonzero, so induction gives a cusp representation. It has arithmetic conductor \(D\), analytic conductor \(O(D)\), and real degree-one prime traces of absolute value at most two. The rational central character is \(\chi_D\). The exceptional-set estimate above therefore applies simultaneously to all these \(j,\psi\). For the sum over principal oriented prime ideals in the band we obtain
\[
 \left|\sum_{I=(\gamma)} e^{\pi ijt(I)/R}\right|
 =\left|\frac1h\sum_{\psi}\sum_{Y<\ell\le2Y}
       \lambda_{\operatorname{AI}(\mu^j\psi)}(\ell)\right|
 \le mY^{-\delta}.
\]
The exponent uses any representative of \(t(I)\). Inert primes have trace zero. Replacing the extension \(\mu\) reindexes the finite characters.

For every prime ideal counted by \(M_0\), \(\beta=\varepsilon\gamma^2\) has norm \(\ell^2\) and generates \(I^2\). Its residue modulo two is \((1,1)\), so its coordinates \(x,y\) in \(x+y\sqrt D\) are integral. The triple \(x,y,\ell\) is primitive because \(I\) has no rational prime ideal factor \((r)\). At both input primes \(\gamma^2/\ell\) has the same sign, equal to the sign of \(\mathrm N\gamma\), since \(\gamma\equiv\bar\gamma\) in the ramified residue fields. Multiplication by \(\varepsilon\) therefore makes the witness mixed. Its phase is \(R+t(I)\bmod 2R\). Multiplying by \(\varepsilon^{2n}\) realizes the representative closest to zero.

## The height bound

If \(h\ge (c_0/2)Y^\delta\), then \(R\ll hR\,Y^{-\delta}\). The mixed unit \(\varepsilon\) already gives \(z=1\) and \(\log(2+|y|)\ll 1+R\). In the remaining case \(M_0\ge c_0m/(2h)\). If \(R<2\) the unit also suffices. Otherwise apply the Erdős–Turán inequality to \(t(I)/(2R)\) modulo one, up to \(J=\lfloor R\rfloor\). The absolute discrepancy of this normalized list is
\[
 \ll (J+1)^{-1}+ hY^{-\delta}\log(2J).
\]
In particular the distance on the physical circle of length \(2R\) from the point \(R\) to the nearest \(t(I)\) is
\[
 \ll 1+RhY^{-\delta}\log(2R).
\]
An empty arc about \(R\) bounds its own normalized length by the discrepancy. If the resulting bound exceeds \(R\), one can use the whole-period distance bound \(R\) directly. [Erdős–Turán inequality for interval discrepancy](https://bibliotekanauki.pl/articles/1391221.pdf#page=1)

For that ideal choose the mixed phase \(s\) nearest zero. The exact relation is \(|y|=\ell|\sinh s|/\sqrt D\), hence \(\log(2+|y|)\ll1+\log(2Y)+|s|\). We have \(2Y<N^{1/4}\), \(hR\ll\sqrt X(\log X)^{O_A(1)}\), and \(Y^{-\delta}\ll X^{-1/400}\). The two class-number cases give the claimed bound. The upper bound on exceptional inputs is dominated by the helper-existence step for fixed \(A\).

One may instead use a single public helper limit and a single bit cap, for example \(\lceil\exp(Q_N)\rceil\) and \(\lceil N^{199/400}\exp(Q_N)\rceil\) respectively, where \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\). These dominate the polylogarithmic factors for every fixed \(A\). For any fixed \(\eta>0\), choosing \(A\) sufficiently large in the proof gives \(O_\eta(X^{1/2+\eta})\) exceptional pairs for the same scanner. Equivalently the upper exceptional exponent is \(1/2+o(1)\). This quantifier does not assert that the helper estimate for a particular fixed \(A\) had that exponent. The resulting fixed-phase height bound is still a power of \(N\).
