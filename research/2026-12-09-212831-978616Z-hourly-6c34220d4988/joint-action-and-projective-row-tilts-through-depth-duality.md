# Joint action and projective-row tilts through depth duality

**Scope.** Let \(n>1\) be odd and let \(L=1+\lceil\log _2n\rceil\). An action and a projective row are sampled together. The action is allowed to change. This gives an exact polynomial-expected-time source at exponent two, and transfers every acquired fixed-center depth sampler to this joint law. It does not sample the normalized row law for an independently prescribed action. The critical exponent one remains factor-equivalent.

The native input is \(n\), without a factor list or quaternion seed. A projective line is a primitive pair \(z=(x:y)\) modulo multiplication by units. Whenever a physical generator is requested, it is uniform among the \(\varphi(n)\) primitive generators of its line. Write
\[
 Q_a(x,y)=x^2+a y^2,\qquad
 D_a(z)=\gcd(Q_a(x,y),n),\qquad a\in(\mathbb Z/n)^\times.
 \tag{1}
\]
The gcd in (1) is independent of the representative. For an exponent \(\theta\), the joint law discussed here is
\[
 \Pi_\theta(a,z)=\frac{D_a(z)^\theta}
 {\displaystyle\sum_{b\in(\mathbb Z/n)^\times}
       \sum_{w\in\mathbb P^1(\mathbb Z/n)}D_b(w)^\theta}.
 \tag{2}
\]
Statements transferring a source at a general exponent retain that source's exponent representation and bit cost. The unconditional construction below uses only \(\theta=2\).

## 1. Averaging the action gives exactly the fixed-center depth counts

Fix \(p^e\Vert n\). For the fixed reference line \((1:0)\), the numbers of projective lines with \(\gcd(y,p^e)=p^j\) are
\[
 c_0=p^e,\qquad
 c_j=(p-1)p^{e-j-1}\quad(0<j<e),\qquad c_e=1.
 \tag{3}
\]
Let \(A_j\) count pairs consisting of a unit action \(a\bmod p^e\) and a projective line with \(D_a=p^j\). Then
\[
 A_0=(p-1)p^{2e-1},\qquad
 A_j=(p-1)^2p^{2e-j-2}\quad(0<j<e),\qquad
 A_e=(p-1)p^{e-1}.
 \tag{4}
\]
In particular \(A_j=\varphi(p^e)c_j\) at every depth, including both endpoints.

For positive depth, both coordinates are units. Write the line uniquely as \((t:1)\), with \(t\) a unit, and put \(q=t^2+a\). There are \(\varphi(p^e)\) choices for \(t\), and respectively \((p-1)p^{e-j-1}\) or one choices for \(q\) of valuation \(j<e\) or \(j=e\). Every resulting \(a=q-t^2\) is a unit. Subtracting all positive depths from the total \(\varphi(p^e)p^{e-1}(p+1)\) gives \(A_0\).

CRT now proves that the depth \(D_a\) under (2) has exactly the same law as the fixed-center depth \(D=\gcd(y,n)\) under projective weighting \(D^\theta\). This equality includes normalization; no factorization is used to invoke it. The fixed-center counts and their sampling interfaces are established in [cyclic ideal coordinates](semiprime-recovery-2026-12-01/cyclic-ideal-coordinates-and-prescribed-depths.md). The fixed-action self-displacement counts are different; see [fractional self-displacement tilts](fractional-self-displacement-tilts-of-projective-lines.md).

## 2. Exact joint completion at any written depth

Suppose an actual divisor \(D\mid n\) is supplied, without its factorization. Set
\[
 B=\gcd(D^L,n),\qquad C=n/B.
 \tag{5}
\]
Thus \(B\) contains the full prime powers whose primes divide \(D\), \(\gcd(B,C)=1\), and \(D\mid B\). The following procedure samples the uniform pair \((a,z)\) conditional on \(D_a=D\).

On \(B\), draw \(t\) uniformly from the units. Draw \(v\) uniformly from the units modulo \(B/D\), set \(q=Dv\bmod B\), and return
\[
 a=q-t^2\pmod B,\qquad z=(t:1).
 \tag{6}
\]
When \(B/D=1\), the unique choice means \(q=0\). The map \(v\mapsto q\) is a bijection onto residues with gcd exactly \(D\) with \(B\). Since every prime of \(B\) divides \(q\), the action \(a\) is a unit. The positive-depth counting argument above proves uniformity, including all higher digits. To retain a physical generator, multiply \((t,1)\) by an independent uniform unit modulo \(B\).

On \(C\), draw a uniform unit action and a uniform primitive pair, and reject unless \(Q_a\) is a unit. Uniform primitive pairs are obtained by rejecting pairs with nonunit joint gcd. Each projective line has the same number of generators, so this samples the uniform action-line pair at depth zero. Its conditional acceptance probability is
\[
 \prod_{p\mid C}\frac{p}{p+1}\ \ge\ \frac1{L+1}.
 \tag{7}
\]
Indeed, (4) divided by the total number of pairs gives \(p/(p+1)\). Also \(\prod(1+1/p)\le\prod(1-1/p)^{-1}=C/\varphi(C)\le L+1\). The last inequality follows, for example, by ordering the distinct primes and bounding \(p_i/(p_i-1)\le(i+1)/i\). Uniform unit draws have the same polynomial rejection bound, and primitive-pair acceptance is at least \(1/\zeta(2)\).

CRT combines the action and the two generator coordinates. Every eligible pair has the same number of auxiliary choices. Thus the result is exactly uniform at the supplied depth, with expected polynomial bit cost. No square root of \(-a\), local eigenline, factorization of \(B\) or \(C\), or depth normalizer is requested. All gcds, unit tests and saturation in (5) have polynomial bit size.

Consequently, any exact sampler for the fixed-center \(\theta\)-depth law gives the full joint law (2) with only polynomial expected overhead. This is a completion of the actual action and row, not merely a sample of their gcd.

## 3. A gate-free exponent-two source and joint depth reflection

The fixed-center counts obey
\[
 c_jp^{2j}=p^e c_{e-j}.
 \tag{8}
\]
Draw a uniform primitive pair \((u,v)\bmod n\), let \(G=\gcd(v,n)\), and set \(D=n/G\). Equation (8) shows that \(D\) has exactly the fixed-center exponent-two depth law. Apply Section 2. This samples \(\Pi_2\) in expected polynomial time, without prime searches, rare factoring branches, or a factor list.

More generally, complementing a depth drawn at exponent \(\theta\) produces the depth law at exponent \(2-\theta\). Locally,
\[
 c_{e-j}p^{\theta(e-j)}
   =p^{(\theta-1)e}c_jp^{(2-\theta)j},
 \tag{9}
\]
and the prefactor is independent of \(j\). Therefore a draw from \(\Pi_\theta\), followed by \(D\mapsto n/D\) and fresh completion from Section 2, is an exact draw from \(\Pi_{2-\theta}\). This is a distributional transition, not a pointwise involution on the action-row pair. It generally changes both outputs.

Any further acquired fixed-center exponent range transfers by the same argument, with its original precision and expected-work invoice. At \(\theta=1\), reflection preserves the same unresolved law and supplies no sampler.

## 4. The action marginal, critical readout, and the missing eigenline choice

Put \(Z_a(\theta)=\sum_zD_a(z)^\theta\). Under (2), the action marginal is proportional to \(Z_a(\theta)\). It is **not** a uniform action followed by a normalized fixed-action row draw. This distinction is substantial already for a prime modulus at exponent two: a split action has normalizer \((p-1)+2p^2\), while a nonsplit action has normalizer \(p+1\). The joint law therefore makes \(-a\) a square with probability \(1-1/(2p)\), rather than \(1/2\).

At exponent one the fixed-center local depth weights, divided by \(p^e\), are
\[
 1,\quad 1-1/p\ (0<j<e),\quad 1,
 \qquad C_e=e+1-(e-1)/p\ge2.
 \tag{10}
\]
Thus each prime is occupied with probability at least \(1/2\), and is fully saturated with probability at most \(1/2\). At two distinct prime bases, the event that the first is occupied and the second is not saturated has probability at least \(1/4\); on it \(1<D_a<n\). Primality and perfect-power preprocessing, followed by verified recursive splits, show that a scalable exact \(\Pi_1\) sampler would factor every input with polynomial overhead. Conversely, supplied factors price the finite local tables and Section 2. This is a receiver and a conditional equivalence, not an acquisition of \(\Pi_1\).

The exponent-two construction does not bypass this distinction by conjugating its random action to a known one. Conditional on \(D=n\), (6) gives \(a=-t^2\) and the line \((t:1)\). The output itself provides the global root \(t\). Using that root to change coordinates to the action \(-1\) sends the line to the single known eigenline \((1:1)\) at every prime. It does not choose independent local signs. A uniform stable line for the prescribed action \(-1\) would instead give a uniform CRT root of \(r^2=1\); for at least two prime bases, a mixed sign gives a proper gcd of \(r-1\) with \(n\) with probability at least \(1/2\). Prime powers can be handled by preprocessing.

The acquired operation is a simultaneous action-row refresh with its exact joint normalization. No action-preserving update, normalized stable-line selector for a fixed action, or classical all-input \(L_n[1/4,O(1)]\) factoring algorithm follows from it.

## 5. A second row at the same action is a different operation

There is a fixed-action receiver that does not randomize the action. Take \(a=-1\), and suppose a fresh physical line can be drawn with weight \(\gcd(x^2-y^2,n)^\theta\) for any fixed \(\theta\ge1\). At a prime power, positive displacement depth lies in one of the two disjoint neighborhoods of \(x=y\) and \(x=-y\), with equal probabilities. From the split counts, its probability \(\rho_p(\theta)\) is increasing in \(\theta\) and satisfies \(\rho_p(1)\ge2/3\). Therefore
\[
 \Pr(p\mid x-y)=\rho_p(\theta)/2\ge1/3,
 \qquad \Pr(p^e\mid x-y)\le1/2.
 \tag{11}
\]
At distinct prime bases \(p,q\), the independent event that \(p\mid x-y\) and \(q^{v_q(n)}\nmid x-y\) gives a proper gcd with probability at least \(1/6\). With prime and perfect-power preprocessing, this fixed-action source factors all inputs with polynomial overhead. In particular, the availability of the joint exponent-two source does not mean that its fixed-action version is available.

More concretely, under the acquired joint law \(\Pi_2\), the probability that \(D=n\) is
\[
 \prod_{p\mid n}\frac{p}{p+1}\ge\frac1{L+1}.
 \tag{12}
\]
It is thus affordable to retain such a draw. It supplies an actual unit \(t\) with \(a=-t^2\), together with the line \((t:1)\). If an additional operation could now refresh a second row \((x':y')\) from the normalized exponent-two law at this **same** action, (11), after the unit coordinate change, would give a proper divisor from \(\gcd(x'-t y',n)\) with probability at least \(1/6\). A second row need not have full displacement depth. The useful missing operation is the fixed-action conditional refresh, not another independent draw of the action-row pair. The different joint law proportional to \(D_a(z_1)^2D_a(z_2)^2\) weights the action marginal by \(Z_a(2)^2\); it must not be substituted for the requested conditional refresh, which retains the original action marginal.

The natural available conjugation does not provide that refresh. In column coordinates let \(J_a=\left(\begin{smallmatrix}0&-a\\1&0\end{smallmatrix}\right)\). Start with an actual action-row pair, choose a unit matrix \(g\), and transform it to \(U=gJ_ag^{-1}\) and the column \(gz\). Choose a cyclic vector \(v\) for \(U\) and put \(B=[v,Uv]\). Then
\[
 B^{-1}UB=J_a,\qquad (B^{-1}g)J_a=J_a(B^{-1}g).
 \tag{13}
\]
Thus returning the transformed action to companion form acts on the original row by a centralizing matrix. On every split prime component it preserves the two eigendirections separately; it cannot exchange an independently chosen subset of them. Starting instead from \(-gJ_ag^{-1}\) introduces one simultaneous exchange. These are exact statements about these specified updates, not a lower bound for other couplings.

There is also a genuinely acquired coupled block: keep a written depth \(D\) and draw two conditionally independent action-row completions from Section 2. This requires no factor list or normalizer and is an exact conditional refresh for every \(\Pi_\theta\). Combined only with the reflection \(D\mapsto n/D\), these specified moves stay in the two-value depth set \(\{D,n/D\}\). At \(D=n\), the two completions have independent unit parameters \(t_1,t_2\); their direct row-overlap gcd is simply \(\gcd(t_1-t_2,n)\). Aligning their actions by the known unit ratio \(t_1/t_2\) aligns the rows as well. This states exactly which joint refresh is paid and which fixed-action refresh remains additional.
