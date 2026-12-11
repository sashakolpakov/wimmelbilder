# Individual Legendre characters from low genus in quartic divisor sums

Let \(M>1\) be odd. An exact oracle for the Gaussian quartic divisor sum \(H\) gives a polynomial-query algorithm for evaluating the separate Legendre characters of a family of hidden prime divisors of \(M\). For squarefree \(M\) the family comprises all \(p\mid M\) with \(p\equiv3,5\bmod8\). The algorithm identifies these characters by finite strings of signs on public units. It also constructs units of any prescribed sign pattern on those labelled primes. Its oracle arguments have \(O(\log M)\) bits. Possible collisions of the labels have an explicit probability bound. The conclusion concerns evaluations on units, and does not require computing numerical conductors.

Use the Gaussian coordinates \(w_d\) and phases of the [quartic class-number formula](/tmp/positive-character-values-and-the-written-class-number-at-all-input-primes-discussion.md). For a working modulus \(W\) the [auxiliary-prime twists](/tmp/auxiliary-prime-twists-and-square-class-projections-of-quartic-divisor-sums-discussion.md) compute
\[
  F_W(c)=\sum_{\substack{d\mid W\\d\equiv W\bmod4}}(c/d)w_d
        =\sum_{\substack{n\mid W\ {\rm squarefree}\\n\equiv W\bmod4}} C_n(W)(c/n),
             \qquad (c,W)=1 .
\]
Here \(C_n(W)=\sum_{v:\,nv^2\mid W}w_{nv^2}\). Each evaluation costs at most nine exact \(H\) calls and polynomial expected bit work in \(\log(2W)\). The Gaussian integers \(C_n(W)\) are used for the proof.

## Which singletons survive

Put \(\lambda=1+i\). For squarefree odd \(n>1\) let \(D_n\) be the maximal order of \(\mathbb Q(\sqrt2,\sqrt{-n(2-\sqrt2)})\). For each \(p\mid n\) let \(g_p=1\) at an inert prime of \(\mathbb Q(\sqrt2)\), and \(g_p=2\) at a split prime. The norm formula \(|w_n|^2=2h(D_n)\) and the signs on the order-two ideal classes give
\[
     v_\lambda(w_n)=1+v_2(h(D_n))
                    \ \ge\ 1+\sum_{p\mid n} g_p .
\]
Indeed each \(p\) contributes \(g_p\) independent signs, by the sign isomorphism on \(\operatorname{Cl}(D_n)[2]\). This uses the maximal order at squarefree \(n\). [Invariant-class calculation](/tmp/dyadic-real-cyclotomic-bases-and-polynomial-degree-invariant-class-sampling-discussion.md)

For a singleton inert \(p\), the inequality is an equality. The 2-Sylow group has 2-rank one, hence is cyclic. The quartic Galois generator \(\sigma\) satisfies \(\sigma^2=\tau\), complex conjugation. The norm to the principal ideal base \(\mathbb Z[\sqrt2]\) gives \(I\tau I\) principal for every ideal class. Thus \(\sigma^2\) acts as inversion. If the cyclic 2-Sylow group had order divisible by four, it would have an automorphism whose square acts as inversion on its quotient of order four. Every odd square is one modulo four. Hence this Sylow group has order two and \(v_\lambda(w_p)=2\).

For each \(q^e\parallel W\) put \(A_q=\chi_8(q)q\). The [local Euler formula](/tmp/rumor-power-input-divisor-coordinates-and-two-prime-recovery-discussion.md) gives the multiplier \(C_n(W)/w_n\) as a product. At \(q\mid n\) it has local factor \(\sum_{a=0}^{\lfloor(e-1)/2\rfloor}A_q^a\). At \(q\nmid n\) it has local factor \(A_q^j+(1-z)\sum_{a=0}^{j-1}A_q^a\), \(j=\lfloor e/2\rfloor\), where \(z\) is a fourth root of unity. The latter factor equals one modulo \(\lambda\). In the former factor every summand is one modulo \(\lambda\). For a nonempty eligible \(n\), it follows that \(C_n(W)/\lambda^2\) is Gaussian integral, and that its residue in \(\mathbb F_2\) is one precisely on
\[
     n=p,\quad p\mid W,\quad p\equiv3,5\bmod8,\quad
     p\equiv W\bmod4,\quad v_p(W)\equiv1,2\bmod4 .
\]
Write \(\mathcal P(W)\) for this set of primes. Define \(b_p(c)\in\mathbb F_2\) by \((-1)^{b_p(c)}=(c/p)\). Taking a difference at \(1,c\) cancels the empty kernel \(n=1\) as well. Consequently
\[
     \frac{F_W(1)-F_W(c)}{2\lambda^2}\bmod\lambda
                           =\sum_{p\in\mathcal P(W)} b_p(c).
\]
This is an identity of exact Gaussian divisions followed by reduction.

## Separating the singletons

Put \(L=\lceil\log_2(2W)\rceil\). Choose \(s=\lceil\log_2(4(L+1)^2/\delta)\rceil\) for \(0<\delta\le1/2\). Draw \(s\) independent uniform units \(z_i\bmod W\) by gcd rejection. The fingerprint of a squarefree divisor \(n\) is the vector \(v(n)\in\mathbb F_2^s\) defined by \((-1)^{v_i(n)}=(z_i/n)\). For \(T\subseteq[s]\) put \(z_T=\prod_{i\in T}z_i\). A Walsh transform of the \(2^s\) values \(F_W(cz_T)\) gives simultaneously for all labels \(v\)
\[
   P_v(c)=2^{-s}\sum_{T\subseteq[s]}(-1)^{\sum_{i\in T}v_i}F_W(cz_T)
          =\sum_{v(n)=v} C_n(W)(c/n),
\]
where the last sum only includes eligible \(n\). Reduce each argument modulo \(W\) before evaluating it. The character identity proves that the division is exact. The transform takes \(O(s2^s)\) Gaussian additions with polynomial bit lengths for fixed \(\delta\).

For \(v\ne0\), \(P_v(1)/\lambda^2\bmod\lambda\) detects the parity of the number of primes in \(\mathcal P(W)\) with that label. For an arbitrary label, including zero, the function
\[
       c\ \longmapsto\ \big(P_v(1)-P_v(c)\big)/(2\lambda^2)\bmod\lambda
             =\sum_{\substack{p\in\mathcal P(W)\\v(p)=v}}b_p(c)
\]
always gives the indicated character bit. Independence of Legendre signs at distinct primes follows from CRT and surjectivity on units at every odd prime power. In particular the singleton fingerprints are independent uniform vectors. The probability that an eligible singleton has zero fingerprint or that two have the same fingerprint is at most \((L+\binom L2)2^{-s}<\delta\). On the complementary event the nonzero labels passing the parity test are exactly the individual eligible primes, and evaluating the bit function gives each prime's exact Legendre symbol. Without this event the bit function still evaluates the displayed product character of its bucket.

Using \(W=M\) and \(7M\) supplies both eligible residue classes modulo four, since 7 splits in \(\mathbb Q(\sqrt2)\) and multiplying by it changes the residue of \(W\). A query unit modulo \(M\) can be lifted to a unit modulo \(7M\) by CRT when \(7\nmid M\), and any integer representative coprime to \(M\) works when \(7\mid M\). To cover inert primes of exponent three modulo four as well, use \(M^3\) and \(7M^3\) in a separate pass. In these latter moduli an original exponent three becomes one modulo four. Exponents two qualify in both passes. To identify repeats if needed, compare character fingerprints on a common fresh independent panel of units modulo \(7M^3\). Distinct primes collide there with probability \(2^{-s}\) per pair. The four working moduli have \(O(\log M)\) bits, and a union bound with a constant rescaling of \(\delta\) covers all passes. These tests recover all inert prime characters whose original exponent is nonzero modulo four.

On successful separation, let \(r\) denote the number of labels returned, after merging any repeats. The matrix of their sign evaluations on independent uniform units modulo \(M\) has independent fair entries. Retain columns until \(r\) independent columns are available. Taking \(r+\lceil\log_2(1/\delta)\rceil+1\) trials and checking rank has failure at most \(\delta\), by the union bound on nonzero linear functionals. For a prescribed vector of signs solve over \(\mathbb F_2\) and multiply the selected witness units. To obtain an exactly uniform residue in that sign fiber conditional on successful separation and on the chosen basis, start with a fresh uniform unit and use the fixed basis to correct the difference from the target bits. Each input sign fiber maps bijectively onto the target fiber by multiplication with its fixed correction. Thus all unobserved local sign coordinates remain Haar for this fixed true panel. For adaptive preprocessing one may use separate randomness for the final fresh unit. With fixed accuracy the number of \(H\) queries and all expected bit costs external to \(H\) are polynomial in \(\log(2M)\). The labels supply evaluation and sign control for the hidden characters. Identifying their numerical prime conductors is a separate operation.

## A bounded-power limitation using the actual coefficients

There are squarefree inputs with arbitrarily many primes \(p_i\equiv1\bmod16\) and all pairwise quadratic symbols \(+1\). For existence, choose each prime equal to one modulo \(16\) times the preceding product, by the theorem on primes in reduced progressions. Let \(M\) be the product of \(r\) such primes. All squarefree divisors are eligible at every power \(M^k\), \(k\ge1\). Put \(f_j(x)=x+\cdots+x^j\) and \(f_0=0\). In \(M^{-j}F_{M^{2j+1}}(c)\) the coefficient at the character \((c/n)\) is exactly
\[
              w_n\prod_{p\mid n}\big(1+f_j(1/p)\big).
\]
In \(M^{-j}F_{M^{2j}}(c)\), \(j\ge1\), it is \(w_n\prod_{p\mid n} f_j(1/p)\). Indeed \(A_p=p\) and \(z=1\) at each even layer, which contributes precisely \(p^j\). The odd layers give the two displayed finite sums for included primes. Each coefficient is nonzero and has the same complex phase at every power.

Fix \(J\ge0\), and take \(r>\max(J,2)\). Consider any complex linear combination of these normalized odd powers for \(0\le j\le J\) and even powers for \(1\le j\le J\). Coefficients of the linear combination may depend on \(M\). To delete all singleton characters, their nonzero \(w_{p_i}\) show that the polynomial \(\sum a_j+\sum_{j\ge1}(a_j+b_j)f_j(x)\), with odd and even coefficients \(a_j,b_j\), must vanish at every \(x=1/p_i\). Its degree is at most \(J\). Its constant term and the triangular basis \(f_1,\ldots,f_J\) therefore give \(\sum a_j=0\) and \(b_j=-a_j\) for each \(j\ge1\). After this cancellation the coefficient at \(p_i p_l\), divided by \(w_{p_i p_l}\), is \(P(1/p_i)+P(1/p_l)\) for \(P=\sum_j a_j f_j\). If every pair coefficient also vanishes, three distinct primes force each such value of \(P\) to be zero. More than \(J\) roots now give \(P=0\), so every \(a_j,b_j\) vanishes. A constant input \(H(1)\) affects only the empty kernel. This example concerns linear filtering of character coefficients across powers at the same argument \(c\). A different nonlinear readout or additional shifted queries are outside that assertion.
