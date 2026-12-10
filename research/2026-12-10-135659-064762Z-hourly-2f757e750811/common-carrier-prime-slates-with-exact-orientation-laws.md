# Common-carrier prime slates with exact orientation laws

At a constructed square Gaussian conductor this note acquires a nonempty squarefree prime slate and its complete uniform orientation law in expected polynomial bit time. One common carrier makes all required prime classes simultaneously affordable on a constant-probability event. A public principal-unit coordinate and a short popcount inventory then give every pair marginal exactly. The carrier changes the original interval-test law; no discrete-logarithm or all-input factoring consequence is inferred.

## 1. The source and its output

Let \(A>1\) be odd, let \(0\le T<A\) be given in binary, and put
\[
 n=A^2,\qquad O_n=\mathbb Z+n\mathbb Z i,\qquad
 G=\operatorname{Pic}(O_n)=T_n/\{\pm1\},\qquad
 T_n=\{z\in(\mathbb Z[i]/n)^\times:z\bar z=1\}.
                                                               \tag{1}
\]
Use additive notation for \(G\). An optional probe \(h\in G\) is supplied by a norm-one Gaussian residue. Set
\[
                         g=[1+iA]\in G.                      \tag{2}
\]
The algorithm returns a carrier \(a\in G\), an explicitly reported shift \(\varepsilon\in\{0,1\}\) when probes are requested, and distinct rational split primes with chosen Gaussian generators whose classes are
\[
 a+w_1g,\ldots,a+w_mg,\quad -ma-Tg,
 \quad h',-h'\ \text{ if requested},\qquad h'=h+\varepsilon a.
                                                               \tag{3}
\]
The brackets in (2) mean the class of the written norm-one torus residue itself, not its image after applying the ratio map a second time. Here \(m\) is odd, \(w_i\ge0\), \(\sum_iw_i=T\), and \(m=O(\log(2+T))\). A zero weight is permitted. All primes are coprime to \(2A\). Their product \(M\) is squarefree, and an explicit Gaussian associate of the product of their chosen generators is a baseline \(\alpha_0\in O_n\) of norm \(M\).

Conditional on this returned slate, the algorithm lists every feasible flip word, computes every pair's agreement probability as an exact rational number, and samples uniformly from the feasible words. Choosing one of the two eligible Gaussian associates then samples uniformly from all elements of \(O_n\) of norm \(M\). The complete procedure has zero error and expected bit cost polynomial in the written input. It uses no factorization of \(A\), no class-number computation, and no oracle for conditional orientations. The distribution of the returned carrier, shift, primes, and norm is the one defined by the acquisition algorithm; no uniformity for those choices is asserted.

## 2. A public cyclic coordinate and a bounded-fiber weight list

The residue \(z=1+iA\) has norm one modulo \(A^2\), and
\[
 z^x=1+iAx\pmod {A^2},\qquad
                  \operatorname{ord}(g)=\operatorname{ord}(2g)=A.
                                                               \tag{4}
\]
Passing to the quotient by the global sign does not shorten this odd order: every power reduces to one modulo \(A\), whereas minus one is different from one there.

For any raw norm-one representative \(y\) of a class \(Y\), the following test decides whether \(2Y\in\langle g\rangle\):
\[
                    y^2\equiv 1\text{ or }-1\pmod A
                   \quad\text{as a global Gaussian residue}. \tag{5}
\]
If the test passes, multiply \(y^2\) by the global sign making its reduction one. Write the result as \(1+A(r+ib)\) modulo \(A^2\). The norm-one identity implies \(2r=0\pmod A\), so \(r=0\). Direct coefficient division therefore gives
\[
                             2Y=b g.                         \tag{6}
\]
The test is necessary by (4) and sufficient by this computation. In particular, it tests the **doubled** class. Requiring \(Y\) itself to lie on the axis would incorrectly discard classes whose reduction has order two. Mixed local scalar signs require no private CRT choice. If the real scalar \(c\) in such a reduction satisfies \(c^2=1\pmod A\) but is not globally \(1\) or \(-1\), \(\gcd(A,c-1)\) is a proper divisor; reporting it is optional and is not needed for the source.

Choose \(b\ge0\) so that \(B=2^b-1\le T<2^{b+1}-1\). Take the core weights \(1,2,\ldots,2^{b-1}\), omitting them when \(b=0\). If \(R=T-B>0\), append the weight \(R\). The core represents each integer of \([0,B]\) once. Since \(0<R\le B\) whenever a remainder is present, the core and its translate by \(R\) cover \([0,T]\), with at most two representations per integer. Append one zero weight if the number of weights is even. The resulting \(m\) is positive and odd, and every \(x\in[0,T]\) has between one and four positive-slot masks of weight \(x\).

All these masks are obtained by trying the at most two choices of the remainder bit, testing whether the residual lies in \([0,B]\), and reading its ordinary binary expansion. If a zero weight was appended, try its two bits as well. Thus the complete list
\[
              \mathcal M(x)=\{v\in\{0,1\}^m:\sum_iw_iv_i=x\}
                                                               \tag{7}
\]
has size at most four and costs polynomial work in \(\log(2+T)\) to produce. This construction includes \(T=0\), where the list consists of a single zero weight. Odd weights are unnecessary: the favorable-prime argument below uses the odd order of \(g\), not the parity of individual \(w_i\).

## 3. Exact enumeration after the carrier is written

Let \(v\in\{0,1\}^m\) be the positive-slot bits, \(c\) the closing bit, and \(d,e\) the optional probe bits. Put
\[
                  s=\sum_i v_i,\qquad x=\sum_i w_iv_i.
\]
Because the classes in (3) sum to zero, a flip word is feasible precisely when
\[
       2\{(s-mc)a+(x-cT)g+(d-e)h'\}=0\quad\text{in }G.       \tag{8}
\]
Without probes omit the last term and the two bits. The empty word and the full word are feasible, for every carrier and every selected probe shift.

Enumerate \(s\in\{0,\ldots,m\}\) and the at most eight triples \((c,d,e)\). Set
\[
                j=s-mc,\qquad Y=ja+(d-e)h'.                 \tag{9}
\]
Using a raw representative of \(Y\), apply (5). If it fails, this case has no feasible word. Otherwise read \(b\) from (6). Equation (8) becomes the explicit congruence
\[
                         x\equiv cT-2^{-1}b\pmod A.         \tag{10}
\]
The inverse of two is computed modulo the odd integer \(A\). Since \(0\le T<A\), there is at most one integer \(x\in[0,T]\) satisfying (10). If it exists, list \(\mathcal M(x)\) and retain precisely its members having popcount \(s\). Combine each retained member with \((c,d,e)\).

This produces the entire feasible word set without duplicates. Necessity follows from (8)–(10). Sufficiency follows by substituting the tested popcount and weight into (8). A physical word has exactly one popcount and one closing/probe tuple, so it occurs once. There are at most
\[
                              32(m+1)                       \tag{11}
\]
candidate words when probes are present, and at most \(8(m+1)\) without them. The empty and full words prove that the retained list is nonempty; no rare-event rejection is used in this enumeration.

If \(\mathcal F\) denotes the resulting list, then for any two physical slots \(p,q\), including positive slots, the closing slot, or probes, the exact disagreement probability is
\[
                 \frac{\#\{v\in\mathcal F:v_p\ne v_q\}}{|\mathcal F|}.
                                                               \tag{12}
\]
All pairs can be computed by one pass over this polynomial-size list. A uniform integer rank in the list gives an exact full-word sample and hence all its pair marginals. Endpoint words, zero-weight bits, coincident weights, and coincident target classes are retained with their physical multiplicities. The rational probabilities have polynomial bit length.

The same proof permits \(T<CA\) for a supplied fixed positive integer \(C\), with at most \(C\) residue representatives in (10) and an additional factor \(C\) in the list bound. No uniform binary-cost claim for arbitrarily large \(T/A\) is made here.

## 4. Prime acquisition at the original square conductor

We give the prime source directly, so no unpublished discussion source is a mathematical dependency. The ring-class identification in (1) follows from the order class sequence and the fact that \(\mathbb Z[i]\) is a PID. Its residue quotient is
\[
 (\mathbb Z[i]/n)^\times\big/
       ((\mathbb Z/n)^\times\operatorname{im}\mathbb Z[i]^\times).
\]
The map \(u\mapsto u/\bar u\) is onto \(T_n\), with kernel the scalar units. Locally at each odd prime power this is the split or unramified quadratic norm-one identity. For an elementary surjectivity check, a norm-one residue \(z\) has a unit lift on the fixed line from either \(1+z\) or \(i(1-z)\) locally; these have ratio \(z\), and the appropriate choice exists in each local factor. CRT proves existence without being used by the sampler. Gaussian units have ratio \(\pm1\), giving (1).

Draw a uniform Gaussian residue \(u\bmod n\), reject unless \(\gcd(u\bar u,n)=1\), and output \([u/\bar u]\). Its distribution is exactly uniform on \(G\), since all fibers of the group homomorphisms have equal size. The unit-acceptance probability is at least \((\varphi(n)/n)^2\). Ordering the distinct prime divisors gives \(n/\varphi(n)\le1+\omega(n)\le1+\log_2 n\), so this uniform draw has polynomial expected bit cost without factoring \(n\).

Choose one large dyadic annulus \((X,2X]\) for the entire attempt, with
\[
             \log X=C_0\bigl(1+\log(2n)+\log(m+5)\bigr)^2,   \tag{13}
\]
rounding upward to a power of two and increasing the effective absolute constant \(C_0\) as necessary. For every target class \(t\), choose a raw representative \(z\in T_n\) and compute the integer lattice
\[
                 L_z=\{\alpha\in\mathbb Z[i]:
                                \alpha=z\bar\alpha\pmod n\}.
                                                               \tag{14}
\]
It has index \(n\): locally it is a unit multiple of the scalar line, as above. Integer kernels and Hermite form acquire its basis without a factorization of \(n\). A Gauss-reduced basis has shortest length at least one and covolume \(n\). Rectangles in its basis coordinates covering the disk \(|\alpha|^2\le2X\) have at most \(C_1X/n\) integer slots when \(X\gg n^2\). For example the usual reduced-basis bounds in the two Gram–Schmidt directions give this estimate, since their product is \(n\) and their lengths are between an absolute positive constant and \(O(n)\).

Pad each such rectangle with null slots to the same known bound \(B_X=\lceil C_1X/n\rceil\). Draw a uniform slot, reject null slots or points outside the annulus, and accept only when \(|\alpha|^2\) is a rational prime coprime to \(2n\). This gives every eligible raw point probability \(1/B_X\). Test primality directly; no factorization of a composite norm is used.

Write \(h_n=|G|\). The quadratic order class formula gives
\[
 h_n=\frac n2\prod_{p\mid n}\left(1-\frac{(\frac{-1}{p})}{p}\right),
 \qquad \frac{h_n}{n}\le1+\log(2n).                         \tag{15}
\]
The upper bound follows by replacing each factor by \(1+1/p\), expanding over squarefree divisors, and bounding the resulting reciprocal sum by the harmonic sum through \(n\). The formula is used only in the proof, not computed. See [Conrad, Theorem 5.3](https://kconrad.math.uconn.edu/blurbs/gradnumthy/conductor.pdf).

Apply [Thorner–Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=5) to the ring-class extension of \(O_n\) over the fixed field \(\mathbb Q(i)\). Its Hecke conductors divide \(n\mathbb Z[i]\), so the arithmetic parameter is at most an absolute constant times \(n^2\). The same nonmaximal-order comparison and relative annular estimate are used in [Prime-ideal banks with one exceptional character](prime-ideal-banks-with-one-exceptional-character.md#the-normalized-prime-class-law). There is at most one nontrivial real character \(\chi\) of \(G\) that can contribute a subtractive secondary term. The trivial character belongs to the fixed Gaussian zeta function: its Dirichlet beta factor is positive at positive real arguments, and the Riemann zeta factor has no real zero between zero and one. It therefore introduces no exceptional real zero here.

With no nontrivial exception, every class has at least \(cX/(h_n\log X)\) degree-one prime ideals in the annulus. If an exception is present, the same lower bound holds for every class with \(\chi(t)=-1\), since its secondary term is nonnegative. These statements follow uniformly from (13) and the relative theorem. Removing degree greater than one costs \(O(\sqrt X)\); removing primes over \(2n\) costs \(O(\log(2n))\). These errors are absorbed by (13) and (15). No lower bound for an exceptional-positive class is assumed.

Each degree-one prime ideal in class \(t=[z]\) contributes two Gaussian associates to the specified raw line (14): multiplication by \(i\) exchanges the two choices \(z,-z\), and the remaining pair differs by minus one. Therefore a uniform slot in the rectangle has prime-hit probability at least
\[
                   b_0=\frac{c_0}{(1+\log(2n))\log X}       \tag{16}
\]
for every favorable class, with an effective absolute \(c_0>0\). A class is called favorable only for this proof: all classes when there is no nontrivial exception, and the negative classes otherwise. Previously selected rational primes in the same slate are excluded. Each excluded norm deletes at most eight raw points; enlarging \(C_0\) makes all \(O(m+1)\) exclusions remove at most half the bound in (16). Repeated target classes still acquire distinct primes.

## 5. A constant-probability simultaneous acquisition event

In each outer attempt draw the carrier \(a\) uniformly as above. Try each of the \(m\) positive classes and the closing class in (3), allowing at most
\[
                    C_2 b_0^{-1}\log(m+5)                  \tag{17}
\]
independent raw proposals per requested prime. Abort the attempt if a required prime has not been found within its cap. With probes, try both shifts \(h'=h\) and \(h'=h+a\), each with capped requests for the opposite pair; take the first completed pair. Exclude the already selected rational primes. If neither pair is completed, restart the whole attempt. Every completed prime is checked against its actual class; no inferred exceptional-character sign is used as a correctness condition.

If there is a nontrivial exceptional character, \(\chi(g)=1\), because \(g\) has the odd order \(A\). With probability exactly one half, \(\chi(a)=-1\). On that event
\[
 \chi(a+w_ig)=-1,\qquad
 \chi(-ma-Tg)=(-1)^m=-1.                                   \tag{18}
\]
Also exactly one of \(h,h+a\) is negative, and its inverse is negative too. Thus all mandatory classes and at least one probe pair are favorable. A union bound and (16)–(17), with sufficiently large \(C_2\), give simultaneous success probability at least \(3/4\) conditional on this event. With no nontrivial exception, the same success bound holds for every carrier. Each outer attempt therefore completes with probability at least \(3/8\). Finite caps keep its work polynomial even for the other carriers.

This is a Las Vegas procedure: a carrier with the other exceptional sign can occasionally complete too, but all its produced primes are genuine and Section 3 counts its feasible law exactly. No empirical sign classification is used. The argument proves expected polynomial acquisition cost and does not assert that the successful carrier is uniformly distributed.

## 6. The actual norm law and the invoice

Multiply the selected Gaussian generators. Their classes sum to zero by (3), so their ratio with their conjugate is globally \(1\) or \(-1\) modulo \(n\). A suitable Gaussian unit makes the product scalar modulo \(n\), producing the baseline \(\alpha_0\in O_n\). All computations use binary Gaussian arithmetic. The rational norm is the known squarefree product of the distinct acquired primes.

Unique factorization in \(\mathbb Z[i]\) says that an element of this norm chooses one of the two conjugate Gaussian factors at each prime and one Gaussian unit. A flip word belongs to \(O_n\) precisely when (8) holds. Since its norm is coprime to \(n\) and \(n>1\) is odd, exactly two of its four Gaussian associates belong to \(O_n\). Thus uniform feasible words followed by a fair choice of these two associates give exactly the stated conditional uniform norm law. This applies to every returned slate separately, regardless of the distribution induced by capped acquisition.

There are \(m+1\) or \(m+3\) prime slots, with \(m=O(\log(2+T))=O(\log(2A))\), and each prime has \(O(\log X)\) bits. Lattice reduction is two-dimensional; all class arithmetic is in the explicitly written ring modulo \(A^2\); every power used in (9) has exponent at most \(m\). The complete word list has size bounded by (11). Consequently acquisition, exact pair probabilities, uniform orientation samples, the baseline, and a sampled Gaussian element all have polynomial expected bit cost and polynomial output size in the input. Producing further independent conditional samples for a held returned slate costs polynomial time per sample, with no new prime acquisition.

This supplies a genuine family with both paid prime setup and paid pair laws. It does not implement the fundamental-box or DLOG oracle on its original slates. Their zero-carrier equation is replaced by the popcount-dependent term \((s-mc)a\) in (8); the old interval-hit predicate need not survive. Nor does selecting the square conductor provide the unknown factorization of \(A\). The positive result is the exact constructed source above, not a useful-output probability or an all-input \(L[1/4,O(1)]\) factoring algorithm.

There is a more precise limitation for the two-torsion sign readout. Before acquiring any primes, a retained word already gives the raw norm-one residue
\[
        \Gamma=a_{\rm raw}^{\,s-mc}(h'_{\rm raw})^{d-e}
                              (1+iA)^{x-cT}\pmod {A^2}.
\]
Feasibility says \(\Gamma^2=(-1)^\eta\) globally for some bit \(\eta\). Dividing by \(i^\eta\) leaves a scalar \(c\) with \(c^2=1\pmod {A^2}\): over each odd prime-power factor the only square-one norm-one residues are scalar signs. Any mixed local signs are detected by \(\gcd(A,c-1)\), already at this stage. Actual prime generators realizing the same classes change each raw ratio only by a global sign, so they cannot supply an additional hidden local two-torsion signature for this readout. Baseline words give the identity. This is not a no-factor theorem: a chosen carrier can already expose a factor through these polynomially many combinations. No positive probability for that event is proved here.

The carrier proposal arose in ROOT's discussion following the independent audit of the externally owned fundamental-box and two-prime-orientation reductions. The transparent-axis and exact-popcount enumeration were checked in the paired source audit. Those external discussion files are not publication dependencies of this proof.
