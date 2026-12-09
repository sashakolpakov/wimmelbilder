# How much mass can a sparse carrier bank put on an operand prefix?

Let \((N,M)=1\). Give the modular inverse graph one site for each unit \(x\bmod M\), with second coordinate \(N/x\bmod M\). Write \(e_M(z)=\exp(2\pi i z/M)\). Consider a bank of at most \(k\ge1\) graph characters
\[
             f(x)=\sum_i c_i e_M(u_i x+Nv_i x^{-1}).
\]
The integer frequencies and complex coefficients may depend on \(N\). Put \(w=|f|\) or \(w=|f|^2\), and \(w(B)=\sum_{x\in B}w(x)\). The first choice includes every pointwise nonnegative bank \(f\). Normalize to probabilities when the total is positive.

For \(M=3^m\) and a single bank across the graph, every prefix modulo \(J=3^{\lceil m/2\rceil}\) has probability \(O_k(1/J)\). Even for growing menus the bound is \(M^{-1/2+o(1)}\) when \(k\log(k+1)=o(m)\). A separate conditional bound on further digits holds when the bank is chosen independently on each prefix modulo \(J\). The full-site positivity assumption matters if the supplied positive data consist only of prefix totals. [Shifted-frequency prefix vectors and ternary sampling](semiprime-recovery-2026-12-01/shifted-frequency-prefix-vectors-and-ternary-sampling.md)

## Within a class where inversion is affine

Allow a composite \(M\). Take \(A\mid M\) with \(M\mid A^2\), and fix a unit class \(B\) modulo \(A\). Every prime dividing \(M\) divides \(A\), so \(B\) has exactly \(n=M/A\) sites. On \(x=a+Az\), inversion gives \(x^{-1}=a^{-1}-Az a^{-2}\bmod M\). Each graph character restricts to a constant times an ordinary additive character of \(z\bmod n\). Combine equal frequencies. Orthogonality and Cauchy–Schwarz give
\[
        \max_B |f|^2\le k\,\underset B{\operatorname{avg}}|f|^2,
        \qquad \max_B |f|\le k\,\underset B{\operatorname{avg}}|f|.
\]
For the second inequality use \(|f|^2\le(\max_B|f|)|f|\), treating a zero maximum directly. For either weight, any \(s\) sites of \(B\) carry at most \(\min(1,ks/n)w(B)\). A finer prefix modulo \(J'\), with \(A\mid J'\mid M\), gets at most \(\min(1,kA/J')w(B)\). These statements use only the bank on \(B\). If coefficients can vary between such classes, choosing the constant one on a single class and zero on the others gives that class all the mass.

## The angle between two groups of ternary carriers

Now let \(M=3^m\), \(m\ge1\), and take all expectations in uniform counting probability on its units. For \(A=3^a\mid M\), let \(E_A\) denote conditional expectation given \(x\bmod A\). The case \(A=1\) gives the unconditional expectation. For two written carriers let \(H=3^d\) be the conductor of their quotient, where
\[
       d=m-\min\{m,v_3(u_i-u_j),v_3(v_i-v_j)\},\qquad v_3(0)=+\infty .
\]
If \(d>0\), the quotient has the form \(\psi=e_H(Ux+Vx^{-1})\) with at least one of \(U,V\) a unit. A group represented by a carrier \(\chi\) will consist of functions \(\chi g\), where \(g\) depends only on \(x\bmod A\). Enlarging to all such \(g\) gives a bound uniform in the group's coefficients.

For \(B=3^b\mid A\) and any unit class modulo \(B\), we claim
\[
           E_B\!\left(|E_A\psi|^2\right)
                    \le \min(1,36AB/H).                                  \tag{1}
\]
If \(H\le A\), the trivial estimate gives (1). It also suffices for \(d=1\), so assume \(d\ge2\) and \(A<H\). Put \(l=\lfloor d/2\rfloor\), \(s=\lceil d/2\rceil\). When \(a\le l\), split \(x=y+3^s z\bmod H\). The higher-digit sum vanishes unless \(Uy^2=V\bmod 3^l\). There are no unit roots if the valuations are mixed. With both coefficients units there are at most two roots modulo \(3^l\), since each root modulo three lifts uniquely by its unit derivative. Every allowed residue modulo \(H\) has the same number of lifts to \(M\). [Stationary support of prefix sums](semiprime-recovery-2026-12-01/arithmetic-exceptions-in-compact-prefix-vectors.md#exact-exceptional-labels)

For \(1\le a\le l\), at most \(2\cdot3^{s-l}\) of the \(3^{s-a}\) low residues inside any \(A\)-class survive. Hence \(|E_A\psi|\le2\sqrt3\,A/\sqrt H\). Its support lies in at most two classes modulo \(A\), a fraction at most \(3B/A\) of any \(B\)-class, also for \(B=1\) since \(\varphi(A)=2A/3\). Multiplying these bounds proves (1). When \(a=0\), the normalization by units gives \(|E_1\psi|\le3\sqrt3/\sqrt H\). Finally, for \(l<a<d\), inversion is affine within each \(A\)-class modulo \(H\). The average of \(\psi\) has magnitude zero or one, and can be nonzero only on roots of \(Ux^2=V\bmod H/A\). If \(B\ge H/A\), the trivial bound suffices. Otherwise the two-root count bounds their conditional fraction by \(3B/(H/A)\), proving (1).

Consider two representative carriers \(\chi,\chi'\) with quotient conductor \(H\), and periodic multipliers \(g(x\bmod A),h(x\bmod B)\), interchanging the groups so \(B\mid A\). Condition on \(x\bmod A\), apply Cauchy–Schwarz, then condition the squared bound on \(x\bmod B\). This yields
\[
  |\langle\chi g,\chi'h\rangle|
  \le \|g\|_2\|h\|_2 \sqrt{\max E_B(|E_A\psi|^2)}
  \le \|g\|_2\|h\|_2\min(1,6\sqrt{AB/H}).
                                                                         \tag{2}
\]
The maximum ranges over unit \(B\)-classes. JL contributed this estimate for groups with different local periods.

## A computable bound for a global bank

Start with one group of period one for each carrier. While two groups of periods \(A,B\) have representative difference conductor \(H\le144k^2AB\), merge them. Retain either representative and use period \(\max(A,B,H)\) for the new group. Indeed the ratio of the representatives is periodic modulo \(H\), and the three periods are powers of three. Each old term divided by the new representative therefore has the claimed period. Any specified tie rule works. Pair tests and at most \(k-1\) merges cost polynomial bit work in the written menu and \(m\). The actual final periods \(A_C\) are known. A group \(C\) of \(|C|\) original carriers has
\[
                       A_C\le\min\{M,(144k^2)^{|C|-1}\}.
\]
This follows by induction since each merged period is at most \(144k^2AB\).

Write \(f=\sum_C f_C\) for the final decomposition. Inequality (2) bounds the absolute cross inner product by \(\|f_C\|_2\|f_{C'}\|_2/(2k)\) for distinct groups. Summing, using \(2ab\le a^2+b^2\), gives \(\|f\|_2^2\ge\frac12\sum_C\|f_C\|_2^2\). Also \(|f_C|\) is constant on classes modulo \(A_C\), each of probability \(1/\varphi(A_C)\), with \(\varphi(1)=1\). Thus
\[
       \|f\|_\infty^2\le
        \left(\sum_C\sqrt{\varphi(A_C)}\,\|f_C\|_2\right)^2
        \le H_f\|f\|_2^2,\qquad H_f=2\sum_C\varphi(A_C).
\]
The maximum argument from the first section now gives \(\max w\le H_f E_1w\) for either choice of weight. A single unit prefix modulo any \(J\mid M\) consequently has fraction at most \(\min(1,H_f/\varphi(J))\). A set of \(D\) prefixes has fraction at most \(\min(1,DH_f/\varphi(J))\). In particular \(D\) can count the distinct labels containing a proper divisor of \(N\). Testing or completing a sampled label has its own cost.

For a uniform bound one may use \(H_f\le2k(144k^2)^{k-1}\). This proves the claimed rates at \(J=3^{\lceil m/2\rceil}\). The computed periods can be much smaller than this bound. For large menus the bound may equal one after capping. For a bank fixed only on a starting unit prefix modulo \(A_0\), one may start each group with period \(A_0\), incorporating the indicator of that prefix into its multiplier. The same proof bounds the conditional fraction of each descendant modulo \(J\) by \(\min(1,2\sum_C\varphi(A_C)/\varphi(J))\), now using the periods computed from \(A_0\). The affine-class estimate above is sharper once \(M\mid A_0^2\).

## A few translates of a frequency box

Suppose the menu lies in \(t\ge1\) arbitrary translates of a box of side span \(2F\) in each frequency coordinate, with \(F\ge1\). The translates may depend on \(N\) and may cross the endpoints modulo \(M\). Combine duplicate residue pairs first and assign each remaining pair to one of the boxes containing it. Two distinct pairs assigned to the same box have difference conductor at least \(M/(2F)\). Indeed their frequency lifts in that box have a coordinate difference nonzero modulo \(M\), of absolute value at most \(2F\), and \(\gcd(M,\Delta u,\Delta v)\) divides that difference.

Write \(C_k=144k^2\). If
\[
                         C_k^{2t-1}<M/(2F),
\]
no merged group ever contains two pairs from the same box. Before the first such merger each of its two groups has at most \(t\) members, so the new group has size at most \(2t\) and period at most \(C_k^{2t-1}\). But its period is divisible by the difference conductor of every pair of its members. To check this invariant, write a difference across groups as the sum of the two within-group differences to their representatives and the difference between representatives. The conductor of that sum divides the largest of the three ternary conductors. The two pairs from one box would therefore force the new period to be at least \(M/(2F)\), a contradiction.

Consequently \(A_C\le C_k^{t-1}\) for every final group, and \(H_f\le2kC_k^{t-1}\). In particular the half-prefix probability is at most \(M^{-1/2+o(1)}\) whenever \(\log(1+F)=o(m)\) and \(t\log(k+1)=o(m)\). This includes fixed \(t\) with \(k,F\le\exp(O(m^{1/4}(\log m)^{3/4}))\), uniformly in the translations. If \(M\asymp\sqrt N\), the combined probability of all prefixes containing a proper divisor of \(N\) is then at most \(N^{-1/4+o(1)}\). Indeed the number of such prefixes is at most \(\tau(N)=N^{o(1)}\). For every \(\epsilon>0\), primes \(p\ge2^{1/\epsilon}\) satisfy \(a+1\le p^{\epsilon a}\), and each of the finitely many smaller primes contributes a bounded factor \(\max_{a\ge0}(a+1)p^{-\epsilon a}\) to the estimate \(\tau(N)\le C_\epsilon N^\epsilon\).

## Which positivity reaches a physical prefix?

Let \(\mu\) be a nonnegative full-site measure of total \(Z>0\). If \(\sum_x|\mu(x)-f(x)|\le\delta\) and \(q\) is a target fraction bound for \(|f|\), then
\[
                       \mu(\text{target})\le q(Z+\delta)+\delta .
\]
The same conclusion holds with a full-site approximation by \(|f|^2\). Within a fixed parent use the local error and total. Positive mixtures inherit any common fraction bound by addition. For a compact physical window \(F\), periodizing at each full graph residue gives carriers with coefficients \(M^{-2}\widehat F(u/M,v/M)\). The full-site error from discarding modes is at most \(\varphi(M)M^{-2}\sum_{\rm omitted}|\widehat F|\). One must charge the actual retained bank size and other approximation errors. Multiplication by an additional physical weight requires its own full-site justification. [Fine compact windows on the modular product graph](fine-balanced-windows-on-the-modular-product-graph.md)

Positivity only after the prefix sum permits a two-carrier counterexample. Take \(M=J^2\), \(J=3^h\), \(h\ge1\), \(N\equiv1\bmod M\), and \(f(x)=\cos(2\pi(x+x^{-1})/M)\). The affine formula gives prefix total zero unless \(a^2=1\bmod J\). Using representatives \(1,-1\) shows that the two surviving prefixes have equal mass \(J\cos(4\pi/M)>0\). Their normalized probabilities are \(1/2\) for all \(h\). For example \(N=(M+1)(2M+1)\) meets the congruence and has a proper divisor in the first prefix.

## A candidate set independent of the coefficients

For a fixed global span of at most \(k\) carriers, at most \(k^2/\eta^2\) half-prefix labels can have probability at least \(\eta>0\) for **some** law \(|f|\) from that span. For the laws \(|f|^2\) the count is at most \(k/\eta\). Let \(G\) be the Gram matrix of the columns of carrier values over all sites, and \(G_B\) the contribution of a prefix's rows with the same normalization. Its leverage \(\ell_B=\operatorname{tr}(G^+G_B)\) dominates every nonzero direction's squared-energy fraction. The fraction is a Rayleigh quotient of the positive semidefinite matrix \((G^+)^{1/2}G_B(G^+)^{1/2}\) on the range of \(G\). At each depth the leverages sum to \(\operatorname{rank}G\le k\).

Let \(n=M/J\) and \(S=\sum_x|f(x)|>0\). Each half-prefix has \(n\) sites, so the affine-class bound gives \(\sum_x|f(x)|^2\le (k/n)S^2\) by summing the local squared-mass bounds. If \(\sum_{x\in B}|f(x)|\ge\eta S\), Cauchy–Schwarz gives \(\sum_{x\in B}|f(x)|^2\ge\eta^2 S^2/n\). Hence \(\ell_B\ge\eta^2/k\). A heavy squared-energy ball directly has \(\ell_B\ge\eta\). Summing proves both counts.

Leverage adds across prefix splits. With certified restricted Gram access and a lower bound \(\sigma>0\) on the least nonzero eigenvalue of the normalized global Gram, the candidates can be listed with guard slack. The value \(\operatorname{tr}((G+\sigma I)^{-1}G_B)\) lies between \(\ell_B/2\) and \(\ell_B\), because the kernel of \(G\) is in the kernel of \(G_B\). Use absolute error \(\theta/8\) and keep estimates at least \(3\theta/8\), where \(\theta=\eta^2/k\) or \(\eta\), respectively. Every ancestor of a qualifying ball survives, and a retained ball has true leverage at least \(\theta/4\). This uses \(O(1+mk/\theta)\) restricted Gram tests, charging their entry precision and the ridge inversion. The cardinality bounds require no eigenvalue information. [Restricted character Grams on ternary prefixes](semiprime-recovery-2026-12-01/shifted-frequency-prefix-vectors-and-ternary-sampling.md#complete-ball-sums-and-atom-grams)
