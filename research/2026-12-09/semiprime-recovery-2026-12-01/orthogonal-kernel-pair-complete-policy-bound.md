# The complete success probability of the shortest orthogonal-kernel pair policy

6 December 2026.

This note combines the actual-source counting argument with the four-map
classification. It concerns the frozen orthogonal-kernel pair policy
specified below. Its conclusion is a limitation of that particular policy,
not a lower bound for integer factorization or for arbitrary quaternion
methods.

Let \(N=pq>512\), with distinct primes \(p,q\ge5\). The policy first acquires
an exactly uniform signed, ordered integer quaternion \(\alpha\) of norm
\(N\). It then executes the frozen shortest-vector construction: the
\(A\)-gcd, the five ordered \(h_t\)-gcd tests with their stated stopping
rule, and all the binary cross-isometry readouts for the retained pair.
The exact reference shell sampler rejects failed modular norm-unit draws.
Section 4 also includes the explicitly described variant that reports a
proper factor at those failed draws.

**Theorem.** For balanced semiprimes, in the sense
\[
             p=N^{1/2+o(1)},\qquad q=N^{1/2+o(1)},
\]
the probability that one complete trial of either specified policy returns
a proper factor is at most
\[
                         N^{-1/2+o(1)}.                       \tag{1}
\]
All choices of shortest-vector ties may be fixed deterministically.
The estimate does not condition on a successful norm or matching test.
Fresh independent repetitions of this policy have expected trial count at
least \(N^{1/2-o(1)}\), with infinite expectation if their success
probability is zero. Consequently these repetitions do not give the
requested classical expected \(L_N[1/4,O(1)]\) factorer.

## 1. The exact source and the events counted

Write
\[
 A=\|u\|^2\le2N^{1/3},\qquad
 B=\|w\|^2\le2N^{2/3},
\]
where \(u\) is shortest in \(\alpha^\perp\cap\mathbb Z^4\), and, on the
unit-\(A\) branch, \(w\) is shortest in
\(\alpha^\perp\cap u^\perp\cap\mathbb Z^4\). The latter binary lattice
has Gram determinant \(NA\). The saturated plane index \(j\) satisfies
\[
 j\mid A,\qquad j^2A\le4B/3,
\]
and the acquired pair is
\[
 \beta_\pm=tju\pm w,\qquad
 h_t=t^2j^2A+B<69N^{2/3},\qquad 1\le t\le5.
\]
The policy returns a proper norm-gcd, skips gcd \(N\), or retains the
first unit \(h_t\), exactly as in the source. It computes every integral
isometry between the two resulting binary lattices.

Use probabilities under the original uniform shell, whose size is
\(8(p+1)(q+1)\). Define
\[
\begin{split}
 E_A&=\{(A,N)>1\},\\
 E_B&=\{(A,N)=1,\ (B,N)>1\},\\
 E_h&=\{(A,N)=(B,N)=1,\ 
                         \text{some }h_t\text{ is nonunit modulo }N\}.
\end{split}
\]
These events do not require the policy to execute every potential test.
Taking a union over later, unexecuted choices only enlarges the bound.
In particular, \(E_B\) is an event used in the proof; no extra \(B\)-gcd
is silently inserted in the algorithm.

For all sufficiently large balanced inputs,
\(2N^{1/3}<\min(p,q)\), so \(E_A\) is empty. The finite bounds below remain
valid on the unit-\(A\) branch for unbalanced inputs, but no bound for their
separate \(E_A\) is asserted.

## 2. Why matching adds no new event outside \(E_B\)

Put \(P=u\bar\alpha\), \(W=w\bar\alpha\), \(U_\pm=tjP\pm W\), and
\(M=Nh_t\). On a retained record the normals \(U_\pm\) are primitive and
their binary complements have cyclic discriminant of order \(M\).

The four-map theorem proves that every integral cross-isometry, for
\(N>512\), is among the restrictions of
\[
              T,\ -T,\ F,\ -F,\qquad T=-R_P,\quad F=R_W.
\]
It is an exhaustive classification, not a test of a few selected maps.
The reason is that the two rational references clear denominators by
\(A\) and \(B\), whereas a rational rotation of a primitive binary
lattice with denominator \(e\) must satisfy
\[
                  X^2+MY^2=4e^2,\qquad X,Y\in\mathbb Z.
\]
Here \(M>4A^2,4B^2\), forcing that rotation to be \(+I\) or \(-I\).
The frozen four-map proof supplies the denominator cancellation and
primitive-discriminant hypotheses for this actual source.

An integral \(T\) has negative discriminant sign at both input primes.
An integral \(F\) has positive sign exactly at the input primes dividing
\(B\). Negation reverses both signs. Thus a mixed-sign readout can occur
only on \(E_B\). Its exact integrality gate is also given by the
four-map proof, but discarding that gate is legitimate for this upper
bound.

Every declared proper factor after the shell has therefore arisen in
\[
                         E_A\ \cup\ E_B\ \cup\ E_h.           \tag{2}
\]
This union includes the entire matching event jointly with all norm
conditions. It does not replace either condition by a marginal success
probability.

## 3. Actual-source probability bounds

Set
\[
                     D_N=\max_{1\le k\le100N^2}\tau(k).
\]
The frozen gcd-incidence proof gives
\[
 \Pr(E_B)\le1536D_N
       \sum_{\ell=p,q}\left(\frac1\ell+
                                      \frac{N^{1/3}}{\ell^2}\right),
                                                               \tag{3}
\]
\[
 \Pr(E_h)\le1{,}059{,}840D_N^4
                                      \left(\frac1p+\frac1q\right).
                                                               \tag{4}
\]
Floors in the definition of the integer range are understood. These
are finite joint bounds under the original shell law.

Here is the counting mechanism, to make the source of the estimates
explicit. For fixed \(A\), the labelled plane generated by \(\alpha,u\)
is primitive with Gram matrix \(\operatorname{diag}(N,A)\). Its
discriminant is cyclic. A fixed isometry class of binary complements
has at most \(384\cdot4\cdot2^{\omega(NA)}\) labelled realizations in
\(\mathbb Z^4\), by discriminant gluing and the 384 signed permutation
isometries of \(\mathbb Z^4\). This is a counting upper bound, not a
uniform-class law.

For a reduced complement Gram matrix
\(\left(\begin{smallmatrix}B&C\\C&D\end{smallmatrix}\right)\), the
equation is \(BD-C^2=NA\). If an input prime \(\ell\) divides \(B\), it
also divides \(C\), and \(v_\ell(B)=1\). Writing \(B=\ell m\) and
\(C=\ell c\) leaves one residue class of \(A\) modulo \(m\); summing
the reduced range \(|2c|\le m\) proves (3).

On the unit-\(B\) branch, write a nonunit norm as \(h_t=\ell m\).
Then
\[
 B=\ell m-t^2j^2A,\qquad (B,NA)=(A,m).
\]
The square-congruence count for \(C^2=-NA\bmod B\) is at most a
divisor factor times \(\sqrt{(A,m)}\), including prime powers and the
even part. The elementary bound
\[
 \sum_{A\le T}\sqrt{(A,m)}
 \le\sum_{d\mid m}\sqrt d\,\lfloor T/d\rfloor
 \le T\tau(m)
\]
gives (4), after all divisors \(j\mid A\), all five choices of \(t\),
and all labelled embeddings have been counted. Division is always by
the exact shell size, never by the probability of passing a selector.
The standalone proof contains the explicit constants and endpoint
counts.

For clarity, the divisor envelope is subpolynomial. For any fixed
\(\varepsilon>0\), all sufficiently large primes satisfy
\(a+1\le\ell^{\varepsilon a}\) for every integer \(a\ge0\). For each
of the finitely many smaller primes, the ratio
\((a+1)/\ell^{\varepsilon a}\) has a finite maximum. Multiplication
over the prime factors gives \(\tau(k)\le C_\varepsilon k^\varepsilon\).
Since \(k\le100N^2\) and \(\varepsilon\) is arbitrary, \(D_N=N^{o(1)}\).

On balanced inputs, (3) and (4) are \(N^{-1/2+o(1)}\); the
\(N^{1/3}/\ell^2\) terms are smaller. Together with (2) and the empty
\(E_A\), this proves (1) for the exact reference shell policy.

## 4. The optional modular norm-unit factor exits

The shell sampler draws a uniform quaternion residue \(g\bmod N\).
At a prime \(\ell\), its norm is a unit with probability
\[
                     a_\ell=(1-1/\ell)(1-1/\ell^2).
\]
The two local events are independent. A trial draw therefore has
probabilities
\[
\begin{array}{ll}
 u=a_pa_q,&\text{unit at both primes},\\
 f=a_p(1-a_q)+a_q(1-a_p),&\text{proper norm-gcd},\\
 z=(1-a_p)(1-a_q),&\text{gcd }N.
\end{array}
\]
The reference sampler rejects both kinds of failed draw. In the variant
under discussion, a proper gcd returns a factor, while gcd \(N\) is
rejected and another fresh draw is made. Thus the probability of a
factor before a unit draw is exactly
\[
                         \eta_N=\frac{f}{f+u}.
\]
For \(\ell\ge5\), \(a_\ell\ge96/125\) and
\(1-a_\ell\le(6/5)/\ell\). Consequently
\[
 \eta_N\le f/u
      =\frac{1-a_p}{a_p}+\frac{1-a_q}{a_q}
      \le2\left(\frac1p+\frac1q\right).                     \tag{5}
\]
Conditional on reaching a unit draw before a proper factor, that draw
is still uniform on the entire quaternion unit group: every unit
residue has the same probability on every possible terminal draw.
The ensuing ideal and associate choices therefore give the same exact
uniform shell, even conditional on the verified seed.

If \(\rho_N\) is the success probability of the reference policy,
the variant has success probability
\(\eta_N+(1-\eta_N)\rho_N\le\eta_N+\rho_N\). Equation (5) is of the
same balanced order as (1), proving the stated extension. This includes
only the optional norm-unit exit explicitly described in the shell
source. An additional, separately specified factoring algorithm inside
seed acquisition or another readout would need its own analysis.

## 5. Expected work and scope of the negative conclusion

Fix either specified policy and repeat fresh trials with all vector
ties fixed. Let its actual success probability be \(s_N\). If
\(s_N>0\), the number of trials until the first factor is geometric
with mean \(1/s_N\). Each trial consumes at least one operation, so
expected bit work is at least that mean. If \(s_N=0\), fresh repetition
never succeeds. Equation (1) therefore yields the lower bound
\(N^{1/2-o(1)}\) for this repetition procedure on balanced inputs.

The same probability upper also implies that any prescribed
\(L_N[1/4,O(1)]\) number of fresh invocations succeeds with probability
at most \(N^{-1/2+o(1)}\), by the union bound, since
\[
 L_N[1/4,C]=
 \exp\!\big((C+o(1))(\log N)^{1/4}(\log\log N)^{3/4}\big)
 =N^{o(1)}.
\]
History-dependent stopping alone cannot increase this union bound.
Changing how the current vectors are chosen is a different policy and
is not covered merely because it uses the same shell.

This closes the proposed expected-time route based on the frozen
shortest orthogonal-kernel pair and these readouts. It does not close
the expected quarter-exponent factoring objective. The original
first-two-LLL policy has its own earlier bound, left unchanged.

## 6. Frozen dependencies and review status

All paths below are in the same recovery directory.

| Dependency | SHA-256 |
| --- | --- |
| orthogonal-kernel-equal-norm-pair-source.md | b937d79b8fe12a181ca49e2a041d38f0fde728aa4e78e4ff739cb520d0305764 |
| orthogonal-kernel-four-map-rigidity.md | 0e8fc5c46e3c19bbfbb6bbf44ea5e382a4d218dea660dd4a485f2f2a44ecbee3 |
| orthogonal-kernel-pair-gcd-incidence.md | 39b6f2e0b6cfbcb631cb28de1687fb7daaf5e69d0a17c1cfbe1ee1820e410a85 |
| uniform-four-square-and-orthogonal-twins.md | f137c8f88c959f86c0302f65cec7004aab802f65d22968a800e7f2ffe132a517 |

ROOT read these entire frozen mathematical notes and checked the
composition above. The four-map result also has a completed independent
whole review. The gcd note independently checks ROOT's proposed counting
route; that contribution is disclosed. This new complete-policy note is
submitted for a separate whole review, which must be recorded before
claiming independent whole adoption of this file.

Only finite proofs and file operations were used. No source or factoring
instance, numerical experiment, solver, build, Git operation, coefficient
optimization, or historical stopped-task material was used.
