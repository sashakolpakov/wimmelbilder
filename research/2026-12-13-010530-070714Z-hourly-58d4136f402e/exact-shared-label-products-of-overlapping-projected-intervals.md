# Exact shared-label products of overlapping projected intervals

Alexander Kolpakov — Thanksgiving 2026

Two individually samplable amplitudes need not have an affordable squared-product law at a shared site. For projections of arithmetic intervals, a public overlap condition does give such a law. We first prove an exact classical sampler at a distinct odd semiprime, then extend it to every odd composite, including repeated prime powers. Unequal lengths and independently prescribed unit strides are allowed. Its expected bit cost is polynomial in the input length and the inverse overlap parameter. In particular, two equal-length intervals shifted by one satisfy the condition at every length from two through half the circle. The disjoint singleton case has a different scale and is not covered by this polynomial-cost conclusion.

## The public overlap condition

Let \(n=pq\) with distinct odd primes. An input interval has the form
\[
 I=\{a+vj\bmod n:0\le j<H\},\qquad \gcd(v,n)=1,
 \qquad 0<H<n.
\]
Let \(J\) be a second such interval, with arbitrary start, unit stride and proper length. All norms and expectations below use uniform measure on \(\mathbb Z/n\mathbb Z\). Write
\[
 \alpha=|I|/n,\quad\beta=|J|/n,\quad
 S=1_I-\alpha,\quad T=1_J-\beta,\quad
 V_I=\alpha(1-\alpha),\quad V_J=\beta(1-\beta).
\]
For \(r=p,q\), let \(A_r\) average over a residue class modulo \(r\). The zero-margin projection is \(\Pi=I-A_p-A_q+J_0\), where \(J_0\) is the global mean. Put
\[
 F=\Pi1_I,\qquad G=\Pi1_J,\qquad B=ST,\qquad
 W=\mathbb E B^2,\qquad V_*=\max(V_I,V_J),\qquad c=W/V_*.
 \tag{1}
\]
Both \(W\) and \(c\) are public positive rational numbers. Since \(|S|,|T|\le1\), one has \(0<c\le1\).

**Theorem 1 (distinct semiprimes).** There is an exact randomized algorithm that, given \(n,I,J\), either recognizes that \(FG\) is identically zero or returns a site with law
\[
       P(x)=\frac{F(x)^2G(x)^2}{nE},\qquad E=\mathbb E(FG)^2.
 \tag{2}
\]
For a nonzero state it may also return the sign of \(F(x)G(x)\). The expected bit cost is polynomial in \(\log n\) and \(c^{-1}\). Neither a factorization nor a normalizing constant for (2) is input to the algorithm.

To compute (1), let \(\gamma=|I\cap J|/n\). Then
\[
\begin{split}
 W={}&\gamma(1-\alpha)^2(1-\beta)^2
 +(\alpha-\gamma)(1-\alpha)^2\beta^2\\
 &+(\beta-\gamma)\alpha^2(1-\beta)^2
 +(1-\alpha-\beta+\gamma)\alpha^2\beta^2.
\end{split}
 \tag{3}
\]
The intersection count is obtained by two Euclidean floor sums. Indeed, parameterize \(I\) and write membership in \(J\) as \([aj+b]_n<K\). Its count for \(0\le j<H\) is
\[
 H-\sum_{j<H}\left(
  \left\lfloor\frac{aj+b+n-K}{n}\right\rfloor
  -\left\lfloor\frac{aj+b}{n}\right\rfloor\right).
 \tag{4}
\]
The usual Euclidean recursion computes each sum in polynomial bit time: remove the integer parts of \(a/n,b/n\), then interchange the two lattice-coordinate directions. No prime factor is used.

Complementing either interval negates its centered amplitude and its projection, preserving (2), \(W\) and \(c\). Thus one may consider minority intervals \(\alpha,\beta\le1/2\). If \(\gamma\ge\theta\max(\alpha,\beta)\), then (3) gives \(c\ge\theta/16\). This is one convenient sufficient condition; the algorithm uses the exact \(c\) in (1), not an assumed equal-length or equal-stride hypothesis.

For equal lengths \(H\le n/2\) and a shift by one step in their common stride, \(|I\cap J|=H-1\). If \(H\ge2\),
\[
 \frac WV\ge(1-1/H)(1-\alpha)^3\ge\frac1{16},
 \qquad V=\alpha(1-\alpha).
 \tag{5}
\]
So the theorem has expected polynomial bit cost uniformly even when that overlap is a single physical site. By contrast, disjoint singletons have
\[
                   c=\frac{2n-3}{n^2(n-1)}.
 \tag{6}
\]
The theorem makes no polynomial-in-\(\log n\) promise in this regime.

## A public proposal and a norm upper bound

The proposal is \(Q(x)=B(x)^2/(nW)\). It is already affordable without any native projection. Draw from \(S^2/(nV_I)\) by choosing a uniform site in \(I\) with probability \(1-\alpha\), and a uniform site in its complementary arithmetic interval with probability \(\alpha\). Accept with probability \(T(x)^2\). The mean acceptance is \(W/V_I\ge c\), and the accepted site has law \(Q\).

Suppose trial division has cleared all primes through \(R\ge2\). Set \(\epsilon=2/R\), so \(1/p+1/q<\epsilon\le1\). A row count of an arithmetic interval differs from its average by at most one. Consequently
\[
 \|F-S\|_\infty,\ \|G-T\|_\infty\le\epsilon.
 \tag{7}
\]
There is also a variance bound
\[
 \|F-S\|_2^2\le\epsilon V_I,\qquad
 \|G-T\|_2^2\le\epsilon V_J.
 \tag{8}
\]
For completeness, the normalized row-variance ratio for an interval of length \(H\), with \(u=H\bmod r\), is \(u(r-u)/[H(n-H)]\). Along \(H\equiv u\bmod r\), the denominator is concave, so its minimum occurs at an endpoint. The resulting ratio is at most \((r-1)/(n-1)\le r/n\). Centered row projections at \(p,q\) are orthogonal. Summing their two losses proves (8).

Expanding \(FG-ST\), using (7) for one factor and (8) for the other in the quadratic error, gives
\[
\begin{split}
 |FG-B|&\le\epsilon(|S|+|T|)+\epsilon^2,\\
 \|FG-B\|_2
 &\le\epsilon\left(\sqrt{V_I}+\sqrt{V_J}
             +\sqrt{\epsilon\min(V_I,V_J)}\right).
\end{split}
 \tag{9}
\]
The second line avoids an error term of size \(\epsilon^2\) measured against a possibly tiny \(W\). Define the public integer
\[
 k_0=\left\lceil3\sqrt{V_*/W}\right\rceil,
 \qquad U_R=W(1+k_0\epsilon)^2.
 \tag{10}
\]
Integer squared comparisons compute \(k_0\) exactly. Equations (9)–(10) imply \(E\le U_R\), with every \(U_R\) rational. If \(R\ge4k_0\) is cleared, they also give \(E\ge W/4>0\).

## One retained site and ticket

First trial-divide through the least dyadic \(R_0\ge4k_0\), stopping at \(\lfloor\sqrt n\rfloor\) if necessary. A discovered divisor supplies both primes and permits the exact known-factor procedure below, including testing whether \(E=0\). This initial cost is polynomial in \(c^{-1},\log n\), since \(k_0\le4/\sqrt c\). If no divisor is found, (2) is a nonzero law.

Now draw one \(x\sim Q\) and one independent uniform binary ticket \(U\). At each cleared dyadic radius retain both and set
\[
 L_R(x)=\frac{\left(|B(x)|-\epsilon(|S(x)|+|T(x)|)-\epsilon^2\right)_+^2}{nU_R}.
 \tag{11}
\]
This is pointwise at most both \(P\) and \(Q\). As \(R\) increases, its numerator increases and its denominator decreases, so the lower subdensity is monotone. Return \(x\) when \(UQ(x)<L_R(x)\). Otherwise double \(R\), trial-dividing only the new candidates before the next comparison. A successful comparison also certifies the sign of the true product: its sign equals that of \(B(x)\). The strict comparison excludes a zero numerator.

All quantities in (11) are rational. For example put \(s_x=n1_I(x)-H\), \(t_x=n1_J(x)-K\) and \(B_0=\sum_x(s_xt_x)^2=n^5W\). Then
\[
 L_R(x)=
 \frac{\left(R^2|s_xt_x|-2Rn(|s_x|+|t_x|)-4n^2\right)_+^2}
 {R^2(R+2k_0)^2B_0}.
 \tag{12}
\]
This is the exact expression used in the reference executable.

To price the continuation probability \(\rho_R=1-\sum_xL_R(x)\), use \(\mathbb E|B|\le\sqrt{V_IV_J}\le V_*\) and \(|S|+|T|\le2\). The elementary inequality \(a^2-(a-b)_+^2\le2ab\) yields
\[
 \rho_R\le\min\left(1,2k_0\epsilon+\frac{4\epsilon+2\epsilon^2}{c}\right)
          \le\min\left(1,\frac{28}{cR}\right).
 \tag{13}
\]
Here \(k_0\le4/\sqrt c\) and \(\epsilon\le1\). Thus the \(O(R)\) divisions at the next dyadic stage have expected cost \(O(c^{-1})\) times a bit polynomial. There are only \(O(\log n)\) stages. Exact binary-ticket comparison has geometric unconditional precision tail; retaining the same ticket preserves the lower masses rather than adding them repeatedly.

At the first discovered factor let \(L\) be the last delivered lower subdensity. The stopping radius is determined by \(n,R_0\), not by the proposal or ticket. Discard both. Draw from \(P\), accepting a new site \(y\) with probability \(1-L(y)/P(y)\). Conditional on reaching this branch the output law is \((P-L)/(1-\sum L)\). Its mean number of proposals is \(1/\rho\), canceled by the probability \(\rho\) of reaching the branch. This proves the exact overall law and the claimed expected work. A direct initial-factor branch uses \(L=0\).

## Exact prefix sums after a factor is found

We record the terminal's arithmetic cost separately from the finite enumerative implementation. With known \(p,q\),
\[
 nF(x)=n1_I(x)-pN_{I,p}(x)-qN_{I,q}(x)+H,
 \tag{14}
\]
where \(N_{I,r}\) counts the interval indices in the residue class of \(x\). If \(j_0=[(x-a)v^{-1}]_r\), this count is \(\lfloor H/r\rfloor+1_{j_0<H\bmod r}\). Hence each projected interval is a constant plus three weighted indicators of affine-residue intervals. Expand \(F^2G^2\). Each term contains at most four such indicators, with known rational coefficients.

To sum one term over a canonical prefix of \(x\), introduce one integer quotient variable for each affine residue. Each constraint becomes two linear inequalities, together with \(0\le x\le X\). The bounded rational polytope has dimension at most five. Its exact integer-point count is polynomial in the written bit length by Alexander I. Barvinok, “A Polynomial Time Algorithm for Counting Integral Points in Polyhedra When the Dimension is Fixed,” *Mathematics of Operations Research* 19 (1994), 769–779 ([DOI](https://doi.org/10.1287/moor.19.4.769)). There are only constantly many expansion terms. Signed cancellations cause no accuracy problem in these exact integer sums. They give \(E\), test the zero state, and evaluate every prefix of (2). Integer unranking by binary search then samples it exactly. This terminal has polynomial bit cost even when the product energy is very small.

## Registered controls and the boundary of the result

The registered standard-library suite checked 320 public Euclidean intersection counts against literal sets. Twelve profiles at \(n=35,77,67\cdot71,257\cdot263\) included unequal lengths, independent strides, identical intervals, one-site overlaps, half-density pieces and disjoint singleton controls. It graded 145,144 native sites against independently counted rows, 1,139,436 exact cutoff-site inequalities, and 44 complete lower/residual mass identities. All norm upper bounds, monotonicity inequalities, continuation bounds and returned signs passed.

The operational input-only interface made 640 seeded draws: 401 returned on a cleared stage, 111 used the residual correction and 128 found a factor in the initial deterministic search. No zero-state fixture occurred. The executable's known-factor terminal enumerates these finite circles; the polynomial-bit terminal in the proof is the fixed-dimensional count above. Native factors appear in the independent grader and only after an actual trial discovery on a sampler branch. The finite suite is an exact forward-law check, not a test of a full Barvinok backend.

For equal lengths, formula (3) simplifies to \(W=\gamma(1-2\alpha)^2+\alpha^3(2-3\alpha)\). It explains the change between (5) and (6): a shared physical site provides substantial public proposal mass, while a disjoint sparse product can have a much smaller public normalizer. Removing that shared mass and renormalizing is a new conditional sampling problem. Neither this sampler nor a signed polarization identity supplies that conditional law at the cost asserted here.

## Every odd composite, including repeated powers

**Theorem 2.** The conclusion and quantitative overlap parameter of Theorem 1 hold for every odd composite \(n\), when \(\Pi\) is the projection onto simultaneous zero margins at its distinct prime residue fields.

Write \(\mathcal P(n)\) for those prime bases and \(s=|\mathcal P(n)|\). The projector is now
\[
 \Pi=I-\sum_{r\in\mathcal P(n)}A_r+(s-1)J_0.
 \tag{15}
\]
The centered margin projections \(A_r-J_0\) remain pairwise orthogonal, even when \(n\) has repeated prime powers. The same interval variance calculation used in (8) shows
\[
 \|F-S\|_\infty\le\sum_{r\in\mathcal P(n)}r/n,
 \qquad
 \|F-S\|_2^2\le V_I\sum_{r\in\mathcal P(n)}r/n,
 \tag{16}
\]
and likewise for \(G-T\).

Change the trial procedure as follows. Completely strip each discovered prime from a remaining cofactor. Before a clear-stage comparison, test whether the remaining cofactor is one, a prime, or a prime power with prime root; in any of these cases the full factorization is available. Exact integer-root tests over exponents up to its bit length, together with deterministic polynomial-time primality testing, have polynomial bit cost. For the latter see M. Agrawal, N. Kayal and N. Saxena, “PRIMES is in P,” *Annals of Mathematics* 160 (2004), 781–793 ([DOI](https://doi.org/10.4007/annals.2004.160.781)).

If the factorization is still incomplete after trial through \(R\), at least two distinct undiscovered primes exceed \(R\). Let \(t\) be the second-largest prime base of the entire modulus. Then \(t>R\), \(s\ge2\), and for every prime base \(r\) the product of the other bases is at least \(3^{s-2}t\). Repeated exponents only enlarge \(n\). It follows that
\[
 \sum_{r\in\mathcal P(n)}\frac r n
 \le\frac{s}{3^{s-2}t}\le\frac2R.
 \tag{17}
\]
This estimate includes small primes already discovered. A modulus with only one prime base is recognized by the initial prime-power test. Substituting (17) into (16) proves exactly the bounds (7)–(13), with the same public \(k_0,U_R,L_R\) and no factor depending on \(s\).

Thus retain the same proposal and ticket while stripping small factors; do not finish the correction when merely one factor is found. The deterministic stopping stage is the first one at which the full factorization is certified. If this happens during the initial search through \(R_0\), use the direct known-factor law, including a zero-state check. Otherwise the last cleared lower mass and the same residual correction apply. The extra completion checks add polynomial bit cost, so the expected-work proof is unchanged.

With the full factorization known, (14) becomes
\[
 nF(x)=n1_I(x)-\sum_{r\in\mathcal P(n)}rN_{I,r}(x)+(s-1)H.
 \tag{18}
\]
The row counts are still two-level affine-residue indicators modulo the prime bases, not modulo the full prime-power components. Expanding \(F^2G^2\) gives \(O((s+1)^4)\) terms. Each uses at most four affine residues, so every required prefix count still has dimension at most five. Since \(s\le\log_2 n\), the exact terminal retains polynomial bit complexity. This establishes Theorem 2.

The separately registered all-composite supplement preserved the semiprime program and results. It used \(n=9,25,45,75,105,225,7\cdot101^2,3\cdot101\cdot103,3\cdot257\cdot263\), with two interval pairs per modulus. It checked 611,746 native sites and 1,747,020 cutoff-site inequalities, including twelve incomplete stages where (17) was independently graded. Among 576 seeded draws, 201 cleared with a previously found small factor and an unresolved cofactor, 55 used the residual correction and 320 completed during the initial search. All signs and exact mass identities passed; no zero-state fixture occurred. The finite supplement uses deterministic primality on the explicitly bounded range below \(2^{64}\) and exact powers. Its known-factor terminal remains enumerative; the arbitrary-bit theorem uses the primality and fixed-dimensional counting results specified above.
