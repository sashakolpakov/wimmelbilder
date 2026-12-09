# Gcd incidence for the shortest orthogonal-kernel pair source

This note concerns the actual deterministic pushforward in [the orthogonal-kernel pair source](orthogonal-kernel-equal-norm-pair-source.md), applied to the exact uniform signed, ordered integer quaternion shell of norm \(N=pq\), where \(p\ne q\) are primes at least five. It proves an upper bound for the declared \(A\)- and \(h\)-gcd exits on balanced inputs. A nonunit \(B\) is counted as an exceptional event in the proof; the source does not need to test that gcd.

For balanced inputs, meaning \(p=N^{1/2+o(1)}\) and \(q=N^{1/2+o(1)}\), the probability of any declared post-shell \(A\)- or \(h\)-gcd exit satisfies
\[
 \Pr(\text{declared post-shell gcd exit})
                 \le N^{-1/2+o(1)}.                       \tag{1}
\]
This bound includes all five possible \(h\)-tests before the algorithm's stopping rule is applied. It does not concern the binary cross-isometry readouts, optional factor exits inside the shell sampler, other readouts, or a general factoring algorithm.

The proof counts labelled embeddings in \(\mathbb Z^4\) and divides by the exact shell size. It makes no uniform-binary-class assumption and does not condition on the selected lattice being typical.

## 1. Actual source and finite bounds

Write
\[
 \mathcal S_N=\{\alpha\in\mathbb Z^4:\|\alpha\|^2=N\},
 \qquad |\mathcal S_N|=8(p+1)(q+1).
\]
The shell source is uniform on this set, with order and signs distinguished. For each returned \(\alpha\), all ties in the following construction are fixed deterministically.

Let \(u\) be an actual shortest nonzero vector of
\[
                    L=\alpha^\perp\cap\mathbb Z^4,
 \qquad A=\|u\|^2\le 2N^{1/3}.
\]
If \((A,N)>1\), the source returns a proper factor, since \(0<A<N\). On the unit branch, put
\[
             K=\alpha^\perp\cap u^\perp\cap\mathbb Z^4.
\]
This is a primitive binary lattice with Gram determinant \(NA\). Its selected shortest vector \(w\) has
\[
                   B=\|w\|^2\le2N^{2/3}.
\]
The plane spanned by \(u,w\) has saturation index \(j\), where
\[
                  j\mid A,\qquad j^2A\le\frac43B.
\]
The five possible norm tests are
\[
 h_t=t^2j^2A+B<69N^{2/3},\qquad 1\le t\le5.             \tag{2}
\]
All these facts, including acquisition of actual shortest vectors and the saturation index, are supplied by the frozen source. The upper bound below even allows arbitrary choices among its possible shortest vectors and divisors \(j\mid A\); it therefore includes its particular deterministic choices.

Set
\[
 T=\lfloor2N^{1/3}\rfloor,
 \quad M_{B,\ell}=\left\lfloor\frac{2N^{2/3}}\ell\right\rfloor,
 \quad M_{h,\ell}=\left\lfloor\frac{69N^{2/3}}\ell\right\rfloor
       \quad(\ell=p,q),
\]
and define the elementary divisor envelope
\[
             D_N=\max_{1\le k\le\lfloor100N^2\rfloor}\tau(k).
                                                                  \tag{3}
\]
The usual divisor estimate gives \(D_N=N^{o(1)}\). The large harmless range in (3) contains every integer to which the divisor bound is applied below.

Let \(E_B\) be the event that the shell record has \((A,N)=1\) and \((B,N)>1\). Let \(E_h^{\rm unit}\) be the event that \((A,N)=(B,N)=1\) and at least one of the five integers in (2) is nonunit modulo \(N\). The following finite bounds suffice:
\[
 \Pr(E_B)\le1536D_N
       \sum_{\ell=p,q}\left(\frac1\ell+
                                  \frac{N^{1/3}}{\ell^2}\right),       \tag{4}
\]
\[
 \Pr(E_h^{\rm unit})\le
       1{,}059{,}840D_N^4\left(\frac1p+\frac1q\right).                 \tag{5}
\]
One may replace either right side by its minimum with one. These are joint probabilities under the original shell law, not probabilities under a renormalized unit-branch law.

## 2. Primitive plane and cyclic gluing count

We verify the embedding count rather than assuming that the selected complements are uniformly distributed.

The vector \(\alpha\) is primitive because its squared norm is squarefree. The vector \(u\) is primitive in \(L\) by shortestness, and hence primitive in \(\mathbb Z^4\), since \(L\) is saturated. Consider the ordered orthogonal plane lattice
\[
                 P=\mathbb Z\alpha\perp\mathbb Zu,
            \qquad \operatorname{Gram}(P)=\operatorname{diag}(N,A).
\]
On \((A,N)=1\), it is primitive. Indeed, if a prime \(\ell\) divides all its two-by-two minors, then modulo \(\ell\), primitivity of \(\alpha\) gives \(u=c\alpha\). Primitivity of \(u\) gives \(c\ne0\). Orthogonality then gives \(\ell\mid N\), and taking norms gives \(\ell\mid A\), a contradiction. Thus the gcd of the minors is one; there is no unaccounted saturation factor.

For completeness, primitive orthogonal complements in the unimodular lattice \(\mathbb Z^4\) have opposite discriminant pairings. Here is the relevant finite description. Projection gives a surjection \(\mathbb Z^4\to P^*\): a homomorphism from the primitive direct summand \(P\) to \(\mathbb Z\) extends to \(\mathbb Z^4\), and unimodularity represents that homomorphism by inner product. The kernel of the projection is \(K\). Consequently
\[
 \mathbb Z^4/(P\perp K)\simeq P^*/P.
\]
The corresponding statement for \(K\) identifies this same quotient with \(K^*/K\). Its image in the direct sum of discriminant groups is the graph of an isomorphism reversing the bilinear pairing. In particular,
\[
       |P^*/P|=|K^*/K|=NA,
       \qquad \det\operatorname{Gram}(K)=NA.                \tag{6}
\]

Since \((N,A)=1\), the group \(P^*/P\simeq\mathbb Z/N\oplus\mathbb Z/A\) is cyclic. For example, the class of \(\alpha/N+u/A\) is a generator, with self-pairing
\[
                           \frac{N+A}{NA}\pmod{\mathbb Z}.
\]
Its numerator is coprime to \(NA\). The discriminant group of any complement that occurs is therefore cyclic as well, with a unit self-pairing numerator for any generator.

Fix \(A\) and an isometry class of binary complements \(K\). Fix also the labelled abstract basis of \(P=\langle N\rangle\perp\langle A\rangle\) and one representative of \(K\). Every primitive embedding of this labelled plane in \(\mathbb Z^4\) with this complement arises from a gluing anti-isometry between the two cyclic discriminant pairings. Relative to chosen generators, the anti-isometry multiplier solves
\[
                             r^2=c\pmod{NA},               \tag{7}
\]
where \(c\) is a unit. At an odd prime power, a unit square has at most two roots. At a power of two it has at most four. Thus there are at most
\[
                             4\,2^{\omega(NA)}
\]
possible gluings, including all prime powers of \(A\) and its even part.

Each resulting overlattice contributes nothing if it is not isometric to \(\mathbb Z^4\). If it is, its identifications with \(\mathbb Z^4\) form a torsor under the signed permutation group, of order
\[
                           |\operatorname{Aut}(\mathbb Z^4)|
                           =2^4\,4!=384.
\]
Hence the number of ordered, signed labelled pairs \((\alpha,u)\) for this \(A\) and binary complement class is at most
\[
                   1536\,2^{\omega(NA)}\le1536D_N.         \tag{8}
\]
Overcounting gluings or choices of an isometry from the fixed representative of \(K\) is harmless. Conversely, every actual labelled pair is covered, by transporting its complement to that representative. The deterministic shortest-vector selector can only reduce this count.

This uses bilinear discriminant pairings, so no even-lattice hypothesis is being imposed on the ambient odd unimodular lattice.

## 3. Reduced binary forms and the nonunit B exception

Every binary lattice under consideration has a reduced basis beginning with a shortest vector, with Gram matrix
\[
                \begin{pmatrix}B&C\\ C&F\end{pmatrix},
 \qquad B\le F,\quad |2C|\le B,\quad BF-C^2=NA.            \tag{9}
\]
One can extend any primitive shortest vector to a basis and translate the second basis vector along the first to obtain these inequalities. A Gram triple determines an isometry class. Counting all such triples therefore bounds the number of classes that can occur; no uniformity statement is needed.

Suppose \((A,N)=1\) and \(\ell\mid B\), where \(\ell\in\{p,q\}\). Reduction of (9) modulo \(\ell\) shows \(\ell\mid C\). Moreover
\[
                              v_\ell(B)=1.                 \tag{10}
\]
Otherwise both terms on the left of (9) would be divisible by \(\ell^2\), whereas \(v_\ell(NA)=1\). Write
\[
                  B=\ell m,\quad C=\ell c,
                  \quad \ell'=N/\ell.
\]
Equation (9) becomes
\[
                 mF=\ell' A+\ell c^2,\qquad |2c|\le m.    \tag{11}
\]
Here \(1\le m\le M_{B,\ell}\), and
\[
                    m\le\frac{2N^{2/3}}\ell
                       <\frac N\ell=\ell',                \tag{12}
\]
because \(N\ge35>8\). Thus \((m,\ell')=1\). For each fixed \(m,c\), (11) specifies a single residue class of \(A\) modulo \(m\), containing at most \(\lfloor T/m\rfloor+1\) integers in \([1,T]\). There are at most \(m+1\) possible integers \(c\). Once \(m,c,A\) are fixed, \(F\) is determined; ignoring the further conditions on \(F\) enlarges the count.

Using (8), the number of shell records in this exceptional event is at most
\[
 1536D_N\sum_{\ell=p,q}\sum_{m=1}^{M_{B,\ell}}
               (m+1)\bigl(\lfloor T/m\rfloor+1\bigr).      \tag{13}
\]
The selected pair \((\alpha,u)\) identifies its shell record, so a count of all labelled pairs is an upper bound for the record count.

For any positive integer \(M\),
\[
 \sum_{m=1}^{M}(m+1)(\lfloor T/m\rfloor+1)
 \le T(M+H_M)+\frac{M^2+3M}{2}
 \le2TM+2M^2,                                             \tag{14}
\]
where \(H_M=\sum_{m\le M}1/m\le M\). The sum is zero for \(M=0\). Divide (13) by \(8(p+1)(q+1)\ge8N\), and use
\[
 \frac{TM_{B,\ell}}N\le\frac4\ell,
 \qquad \frac{M_{B,\ell}^2}N\le\frac{4N^{1/3}}{\ell^2}.
\]
This proves (4). The local valuation assertion (10) was used only for this exceptional count; arbitrary repeated prime factors of the remaining part of \(B\) are allowed.

## 4. A square-congruence bound with its prime-power factors

For any positive integer \(b\) and integer \(d\), the number of residues solving
\[
                         x^2\equiv d\pmod b
\]
is at most
\[
                         2^{\omega(b)+2}\sqrt{(b,d)}.       \tag{15}
\]
To check every prime power, put \(b=\ell^e\) and \(v=v_\ell(d)\). If \(v\ge e\), the solutions are precisely the residues divisible by \(\ell^{\lceil e/2\rceil}\), numbering \(\ell^{\lfloor e/2\rfloor}\le\sqrt{\ell^e}\). If \(v<e\), a solution requires \(v=2s\) even. Dividing by \(\ell^{2s}\) reduces to a unit-square congruence modulo \(\ell^{e-2s}\), with at most two roots for odd \(\ell\), at most four for \(\ell=2\), and \(\ell^s\) lifts of each root in the original variable. This is at most the stated local constant times \(\sqrt{\ell^v}\). The Chinese remainder theorem gives (15). The case \(b=1\) also satisfies it.

An interval \(|2C|\le b\) has length \(b\). It contains at most two representatives of any residue modulo \(b\), with duplication possible only at endpoints. Thus the number of such integers \(C\) satisfying a congruence in (15) is at most
\[
                         2^{\omega(b)+3}\sqrt{(b,d)}.       \tag{16}
\]

## 5. Counting all nonunit h tests on the unit B branch

Now assume \((A,N)=(B,N)=1\), and suppose \(\ell\mid h_t\) for one of the five tests. Write
\[
 h_t=\ell m,\qquad
 B=\ell m-t^2j^2A,
 \qquad 1\le m\le M_{h,\ell}.                             \tag{17}
\]
For fixed \(\ell,m,A,j,t\), this determines \(B\). Nonpositive values, values outside the actual \(B\)-cap, and nonunit values of \(B\) are discarded. The remaining admissible reduced Gram matrices solve
\[
                            C^2\equiv-NA\pmod B,
                            \qquad |2C|\le B.               \tag{18}
\]
The crucial gcd identity is
\[
 \begin{aligned}
 (B,NA)&=(B,A) &&\text{because }(B,N)=1,\\
       &=(\ell m,A) &&\text{by (17)},\\
       &=(m,A) &&\text{because }(A,\ell)=1.
 \end{aligned}                                             \tag{19}
\]
It is not asserted before the nonunit-\(B\) exception has been removed.

By (16), the number of integers \(C\) in (18) is at most
\[
                            8D_N\sqrt{(A,m)}.               \tag{20}
\]
For each one, \(F=(NA+C^2)/B\) is determined. Discarding the condition \(F\ge B\) only enlarges the count. There are at most \(\tau(A)\le D_N\) choices of \(j\mid A\), and at most five choices of \(t\). None of these choices is assumed independent of the shell record.

The required average gcd weight has a direct divisor bound:
\[
 \begin{aligned}
 \sum_{A=1}^{T}\sqrt{(A,m)}
 &\le\sum_{A=1}^{T}\ \sum_{d\mid(A,m)}\sqrt d\\
 &=\sum_{d\mid m}\sqrt d\,\lfloor T/d\rfloor\\
 &\le T\sum_{d\mid m}\frac1{\sqrt d}
 \le T\tau(m)\le TD_N.                                    \tag{21}
 \end{aligned}
\]
This includes the full gcd, not merely its squarefree part. In particular, prime powers shared by \(A\) and \(m\) are paid rather than silently discarded.

Combining (8), (20), the divisor choices, and (21) bounds the number of shell records in \(E_h^{\rm unit}\) by
\[
 \begin{aligned}
 &1536D_N\cdot5\cdot D_N\cdot8D_N
       \sum_{\ell=p,q}\sum_{m=1}^{M_{h,\ell}}
                                  \sum_{A=1}^{T}\sqrt{(A,m)}\\
 &\hspace{2em}\le61{,}440D_N^4T
                              \sum_{\ell=p,q}M_{h,\ell}.    \tag{22}
 \end{aligned}
\]
All tuple restrictions omitted from this expression only increase it, including the actual saturation inequality and the condition that a given embedding realizes the selected \(j\).

After division by the shell size, use
\[
 \frac TN\sum_{\ell=p,q}M_{h,\ell}
       \le138\left(\frac1p+\frac1q\right).
\]
Since \(61{,}440/8=7680\) and \(7680\cdot138=1{,}059{,}840\), (22) proves (5).

The finitely many cases in which \(\ell\mid t\) cause no problem: (19) does not divide by \(t\), and any resulting nonunit \(B\) belongs to the already separated exceptional event. Likewise, an \(h_t\) divisible by both input primes is harmlessly included in this upper count, even though the source skips gcd \(N\) rather than reporting it as a proper factor.

## 6. Balanced-input conclusion and stopping rules

If \(p=N^{1/2+o(1)}\) and \(q=N^{1/2+o(1)}\), then for all sufficiently large inputs,
\[
                        T<\min(p,q).
\]
Thus \((A,N)=1\) for every shell record, so the declared \(A\)-gcd branch is empty. Every declared \(h\)-gcd exit is contained in
\[
                              E_B\cup E_h^{\rm unit}.
\]
The right sides of (4) and (5) are \(N^{-1/2+o(1)}\), because \(D_N=N^{o(1)}\); the extra terms \(N^{1/3}/p^2\) and \(N^{1/3}/q^2\) are \(N^{-2/3+o(1)}\). This proves (1). For nonbalanced inputs, (4) and (5) remain valid on the raw unit-\(A\) event, but this note makes no estimate for the separate \(A\)-gcd event.

The actual source may stop after the first proper gcd or after the first unit \(h_t\). Our count takes a union over all five potential values, including untested later values, so that stopping rule can only decrease the counted event. The selected \(u,w,j\) may depend on the current shell record; the count already includes every eligible labelled embedding and all divisors \(j\mid A\).

No division by the probability of passing a selector or a unit gate occurs. The denominator is always \(8(p+1)(q+1)\), the original shell cardinality. If a separate implementation conditions on another event, its conditional probability must be priced separately. The shell sampler's optional internal factor exits are outside the theorem; its exact reference rejection sampler supplies the law used here.

For any prescribed number \(R_N\) of fresh shell invocations, a union bound gives \(R_NN^{-1/2+o(1)}\) for these declared post-shell gcd exits on balanced inputs. This remains valid with earlier-history-dependent stopping while each invoked shell has the stated fresh uniform law. In particular, an \(N^{o(1)}\) number of such invocations does not change the displayed exponent. It is not a bound on the other factor-producing operations of the complete pair policy.

## 7. Frozen inputs and scope of the work

The following completed sources were read in full and left unchanged:

* [Orthogonal-kernel equal-norm pair source](orthogonal-kernel-equal-norm-pair-source.md), SHA-256 `b937d79b8fe12a181ca49e2a041d38f0fde728aa4e78e4ff739cb520d0305764`.
* [Uniform four-square shell and orthogonal twins](uniform-four-square-and-orthogonal-twins.md), SHA-256 `f137c8f88c959f86c0302f65cec7004aab802f65d22968a800e7f2ffe132a517`.
* [Adaptive three-square multipliers and binary isometries](adaptive-three-square-multipliers-and-binary-isometries.md), SHA-256 `a2b88a7e27d4cce63e8cd25accd0a7ddbe150b7808b3e6d2ac6861321decff38`.

ROOT supplied the proposed gluing/counting route and the weighted h-congruence sum. This note independently checks its primitive-plane, cyclic-discriminant, prime-power, shortest-vector and source-conditioning details, and records explicit finite upper bounds. The necessary separation of nonunit \(B\) is retained throughout.

No source or factoring instance, numerical experiment, program, build, Git operation, C optimization, or stopped task/partial was used. The result concerns only the declared post-shell gcd exits and the explicitly counted \(B\) exception. It neither supplies nor excludes a useful cross-isometry rate, and it is not a general factoring lower bound.
