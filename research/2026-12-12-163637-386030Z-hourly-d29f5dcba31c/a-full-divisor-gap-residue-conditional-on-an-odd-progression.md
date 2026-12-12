# A full divisor-gap residue conditional on an odd progression

Alexander Kolpakov — Thanksgiving 2026

Let \(n\ge25\) be composite and coprime to 6. Write \(p\) for the least native prime and \(q=n/p\). Supply a pad \(m\) coprime to \(n\) whose prime divisors are all at least \(p\). The common-rank physical residues at the address \(nm-1\) on \(nm,3nm\) are \(x,y\bmod m\). In the published affine frame write
\[
              A=[3x-y]_m,\qquad B=[n(x-y)]_m .
\]
For any odd \(1\le t<m/2\) and \(0\le a<t\), we give an exact sampler for the **entire numerical \(B\)** conditional on \(A\equiv a\bmod t\), in the canonical range \(0\le A<m\). Neither the native factors nor a factorization of \(t\) is needed. The class need not be a subgroup of the physical residue ring. [Affine-frame identity and earlier oversampling bound](https://github.com/sashakolpakov/wimmelbilder/blob/cb8c0beb8d9f292cb4af8a2917b5448b7badc686/research/2026-12-12-161457-977712Z-hourly-d8b2c4c4b71e/conditional-half-bits-in-one-affine-frame-of-a-padded-divisor-gap.md).

Let \(F(n)\) bound the expected work of an independent procedure returning the least prime; an elementary choice is ordered trial division. Suppressing factors polynomial in \(\log(2nm)\), the expected work is
\[
             O\!\left(1+t+\min(1,n/m)F(n)\right).                \tag{1}
\]
If a public bound \(p\ge P_0>2t+3\) is available, an alternative bound is
\[
             O\!\left(1+\min\{1,\;t^2/P_0^2+n/m\}F(n)\right).  \tag{2}
\]
For balanced semiprimes \(p\le q\le 2p\), take \(P_0=\lfloor\sqrt{n/2}\rfloor\). A sufficiently large pad prices full output even at periods of order \(P_0/\sqrt{F(n)}\). For example a prime exceeding \(n^2\) meets the pad conditions and pays the last term of (1) with ordinary trial division. The conditional event has probability within \(1/m\) of \(1/t\).

## Completing the progression on an auxiliary ring

Put \(s=(p-1)/2\). The exact physical law has \(A\) uniform independently of \(W=I-J\), with \(I,J\) independent uniform integers on \([0,s-1),[0,s)\), and \(B=[q(A-2W)]_m\). Indeed the padded triangular law writes \(x=W-sD,\ y=x+D\bmod m\), with \(D\) uniform independently of \(W\). Thus \(A=2W-pD\bmod m\) and \(B=-nD\bmod m\). The identity holds for the stated composite pads: the underlying difference is uniform on an interval whose length is a multiple of \(m\), and \(p\) is a unit modulo \(m\). [Triangular law](https://github.com/sashakolpakov/wimmelbilder/blob/c5b3167fb855eb6e2f2ae0d70f22b1c6b587db45/research/2026-12-12-154449-018095Z-hourly-e002bb4d0d53/a-triangular-coordinate-for-two-common-quantile-divisor-gap-sites.md).

There are \(C=1+\lfloor(m-1-a)/t\rfloor\) admitted integers, and the original conditional law is \(A=a+tL\) with \(L\) uniform on \([0,C)\), independently of \(I,J\). Set \(m_0=tC\), so \(|m_0-m|<t\). Complete each of the two integer ranges for \(I,J\) from zero in blocks of length \(t\), leaving at most \(t-1\) terminal integers. The probability that both variables fall in their residual pieces is
\[
        \rho=\frac{((s-1)\bmod t)(s\bmod t)}{s(s-1)}.             \tag{3}
\]
On the complementary branch at least one variable is in a complete block. Conditional on any such pattern of the two flags, \(W\bmod t\) is uniform. Since \(t\) is odd,
\[
                     Z=[A-2W]_{m_0}
\]
is then uniform on the entire auxiliary ring. To see this, for each \(W\) the variable \(L\) fills exactly the class \(Z\equiv a-2W\bmod t\); every class receives equal probability. In particular the two block flags conditioned on this branch are independent of \(Z\).

If \(p\le2t+3\), the ordered scan reaches \(p\) for \(O(t)\) tests and can sample the defining law directly. Otherwise a retained uniform binary ticket \(U\) determines whether \(U<\rho\). Search prospective divisors \(d>2t+3\) only while
\[
                     U(d-1)(d-3)\le4(t-1)^2 .
\]
A miss certifies the complete-block branch, by (3). A hit identifies the least prime and decides the original ticket. Use the lower endpoint of a \(\operatorname{bitlen}(n)+8\)-bit enclosure for the scan, refine at a found exact rational boundary, and stop by \(\lfloor\sqrt n\rfloor\). Summing \(O(t^2/d^2+2^{-\operatorname{bitlen}(n)})\) over \(d>2t+3\) and adding the initial tests costs \(O(1+t)\) expected divisions. Under the public bound in (2), open an independent gate at \(\min(1,4(t-1)^2/((P_0-1)(P_0-3)))\); on opening learn \(p\) and thin to (3). On the residual branch sample the two residual variables and the independent admitted \(A\) directly.

## Restoring the actual modulus

It remains to draw the physical output on the complete-block branch, where \(p>2t+3\). For a uniform \(Z\) on \([0,m)\), its image \(b=[qZ]_m\) is uniform because \(q\) is a unit. This permits sampling the image before computing its preimage. If
\[
                      \min(b,m-b)>2n,                            \tag{4}
\]
then \(Z\) lies farther than \(p+t\) from either end of \([0,m)\): otherwise multiplication by \(q\) would give circular distance at most \(q(p+t)<2n\). In this interior, \(Z<m_0\) and \(0\le Z+2W<m_0\) because \(|2W|<p\). Hence the native admitted integer is \(A=Z+2W\), and its true output is exactly \(b\). This certifies a numerical residue on the original ring using just the public \(b\).

For \(m_0>m\), choose the excess interval \([m,m_0)\) with probability \((m_0-m)/m_0\); on this choice learn \(p\) and draw its uniform \(Z\) directly. Otherwise propose uniform \(b\in[0,m)\). If (4) holds return \(b\). If it fails, learn \(p\) and obtain \(Z=[q^{-1}b]_m\). For \(m_0<m\) use the same uniform proposal but retry when \(Z\ge m_0\). All rejected points fail (4), and acceptance is at least \(1-t/m>1/2\). This produces the correct uniform auxiliary \(Z\) while charging the exceptional range and the failed interior test with probability \(O(\min(1,n/m))\), as \(t<p\).

When the boundary requires the actual \(W\), draw the independent complete/residual flags of \(I,J\) conditioned on at least one complete flag. Acceptance is bounded below by an absolute constant, since \(p>2t+3\) implies both ranges have length at least \(t\) and their residual proportions are less than \(1/2\). Choose one complete variable, sample the other in its designated range, and solve
\[
                          2(I-J)=a-Z\bmod t
\]
for the selected variable's residue. Fill its block quotient uniformly. This restores the joint law given \(Z\), with the unit coefficient 2 invertible even for composite odd \(t\). The output is formed from \(A=[Z+2W]_{m_0}\), which belongs to the original admitted list, and \(B=[q(A-2W)]_m\). The construction covers both signs of the discrepancy between the two ring sizes. Together with the retained gate, it proves (1) and (2).

## How much can a character reveal?

On the complete branch the preceding coupling differs from an ordinary uniform numerical \(B\) only at the excess, rejected or boundary proposals. Its total variation discrepancy is \(O(\min(1,n/m))\). The full law thus has discrepancy \(O(\min(1,t^2/p^2+n/m))\) for \(p>2t+3\), uniform in the class \(a\).

There is an additional cancellation for the primitive character of the **canonical integer** \(B\) at denominator \(t>1\). Suppose \((2mn,t)=1\). Set \(e_t(r)=\exp(2\pi i r/t)\) and \(D_h(r)=h^{-1}\sum_{j=0}^{h-1}e_t(rj)\). Then
\[
 {\mathbb E}e_t(B)=e_t(qa)D_{s-1}(-2q)\overline{D_s(-2q)}D_q(-m)
                  +O((qt+n)/m).                                  \tag{5}
\]
Indeed \(B=q(A-2W)-mK\), where \(K=\lfloor q(A-2W)/m\rfloor\). Without the shift \(2W\), the \(q\) winding bins partition \([0,m)\) into intervals of length \(m/q\); their AP counts differ from \(C/q\) by at most two. The resulting winding law is \(O(q/C)\) from Haar on \([0,q)\) in total variation. Shifting \(A\) changes its winding only within \(|2W|<p\) of a boundary, including the two ends. There are at most \(O(q(1+p/t))\) such progression entries. Since \(C\ge m/(2t)\), replacing \(K\) by an independent uniform winding costs \(O((qt+n)/m)\) in (5). Independence of \(I,J\) gives the remaining two factors. For all three sums the character is nontrivial, so each complete block of \(t\) cancels. Thus the main term has magnitude \(O(t^3/(p^2q))\). On balanced inputs, \(t\asymp n^{1/4}\) and a sufficiently large pad give \(O(n^{-3/4})\) magnitude. An exact full-residue draw has not turned that character into a reliable factor digit.

## Exact controls

The registered implementation and checker cover seven native/pad/period fixtures and all 23 admitted classes, using the periods \(t=3,5\). They compare all 16,158 original integer tuples against the auxiliary-ring construction, with 246 genuine wraps and 1,872 public interior certificates. Twelve classes have \(m_0>m\) and eleven have \(m_0<m\). Of 1,104 seeded small draws, 816 used a direct native draw, 27 the residual, 247 a boundary repair and 14 the public interior. On a 239-bit balanced input, 32 additional calls prescribed one class of a 100-bit period under the public bound \(\lfloor\sqrt{n/2}\rfloor\). They returned full 521-bit-modulus residues without opening the factor callback. These finite results check the sampler and its stated branches. They make no empirical claim about acquiring a factor from the character (5).
