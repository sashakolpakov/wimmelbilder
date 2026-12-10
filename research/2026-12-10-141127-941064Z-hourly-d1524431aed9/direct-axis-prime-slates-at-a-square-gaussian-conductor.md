# Direct-axis prime slates at a square Gaussian conductor

At the original square conductor \(A^2\), a public power map separates a constructed horizontal subgroup from a principal-unit axis. This gives a nonempty slate of distinct single Gaussian primes, its complete conditional orientation law, and every pair marginal in expected polynomial bit work. Horizontal exponents may be as large as the binary interval endpoint; no horizontal order or logarithm is computed. The probe decomposition is supplied by construction. This is a restricted source, not a sampler for arbitrary probes or an all-input factoring theorem.

The sole algorithmic dependency is the published [common-carrier prime source](common-carrier-prime-slates-with-exact-orientation-laws.md), including its exact Gaussian orientation interface, uniform raw-carrier sampler, and capped favorable-class prime acquisition. The direct-axis proposal arose in the external coordination discussion and was independently checked with ROOT and the parameter-height reviewer. No external unpublished manuscript is a mathematical dependency.

## 1. The constructed direct product

Let \(A>1\) be any odd integer, without a squarefreeness assumption, and set
\[
 n=A^2,\qquad O_n=\mathbb Z+n\mathbb Zi,\qquad
 G=\operatorname{Pic}(O_n)=T_n/\{\pm1\},
 \qquad T_n=\{z\in(\mathbb Z[i]/n)^\times:z\bar z=1\}.
                                                               \tag{1}
\]
All group inputs and outputs use raw norm-one residues modulo \(n\); equality in \(G\) is equality up to one **global** sign. Use additive notation in \(G\). Put
\[
 g=[1+iA],\qquad K=\langle g\rangle,\qquad
 F(y)=A^2y,\qquad H_0=\operatorname{im}F.                     \tag{2}
\]
The representative in (2) is already a norm-one torus residue. It is not passed through the ratio map again. Its powers are \(1+iAx\pmod {A^2}\), so \(K\) has exact odd order \(A\).

There is an exact intersection statement
\[
                              H_0\cap K=0.                  \tag{3}
\]
Here is a proof that includes repeated prime factors and the global-sign quotient. For a prime power \(p^e\Vert A\), the raw local torus modulo \(p^{2e}\) has order
\[
                         p^{2e-1}\left(p-\left(\frac{-1}{p}\right)\right).
                                                               \tag{4}
\]
Indeed its reduction modulo \(p\) is the split or inert norm-one group of order \(p-(-1/p)\), and successive norm-one lifting kernels have order \(p\). Thus the local \(p\)-primary subgroup has exponent dividing \(p^{2e-1}\). Raising to \(A^2\) kills it, and every resulting local element has order prime to \(p\).

Suppose a raw representative \(z\) of an element of \(H_0\) equals \(\epsilon(1+iAu)\pmod {A^2}\), for one global \(\epsilon\in\{\pm1\}\). At each \(p^e\Vert A\), the element \(\epsilon z\) has order prime to \(p\) and reduces to one modulo \(p\). It also lies in the \(p\)-group reduction kernel. It is therefore one modulo \(p^{2e}\). For all primes this gives \(z=\epsilon\pmod {A^2}\), hence the zero class. It also gives \(A\mid u\). This proves (3). The proof uses the unknown prime factors only to justify the identity; the algorithm does not compute them. In particular, divisibility of other local orders by a prime dividing \(A\) does not invalidate the componentwise argument.

Consequently the map \(H_0\times K\to G\) given by addition is injective. We do not assert that it is onto, compute \(|H_0|\), enumerate \(H_0\), or decompose an arbitrary class into these two factors. We only construct elements with a written decomposition.

## 2. Inputs, carrier, and odd weights

The interval input is a positive odd integer \(T<A\), in binary. An optional probe is specified by a raw class \(h_0\in G\) and a signed binary integer \(t\). Reduce \(t\) modulo \(A\) when forming its axis component. In an outer acquisition attempt draw \(a_0\) uniformly from \(G\) by the published factored-free sampler and set
\[
 u=F(a_0),\qquad v=F(h_0),\qquad
 a=u+g,\qquad h=v+t g.                                    \tag{5}
\]
Without probes, omit \(h_0,t,v,h\). Raw representatives of \(u,v\) are computed by binary exponentiation to \(A^2\), not by \(A^2\) repeated multiplications.

We need positive **odd** weights \(w_1,\ldots,w_m\) summing to \(T\), covering all integers of \([0,T]\), with at most eight masks per integer. Start with total \(C=0\). While it fits in the remaining gap, append the largest odd integer at most \(C+1\), updating \(C\). When the next such weight does not fit, fill a positive odd residual gap by itself, or a positive even gap by the two odd weights one and the gap minus one. Omit zero fillers.

Before the fillers, the old interval and its translate are either adjacent, when the new weight is \(C+1\), or overlap only at the endpoint \(C\), when the new weight is \(C\). Each endpoint has one mask because all weights are positive. By induction the core covers its full interval with at most two masks per integer. Each of at most two fillers multiplies this bound by at most two. The fillers also preserve coverage, since the residual is smaller than the next permitted weight. After the first positive total, each core step at least doubles it, so
\[
 m=O(\log(2+T)),\qquad
 1\le\#\mathcal M(k)\le8\quad(0\le k\le T),\qquad
 \mathcal M(k)=\{x\in\{0,1\}^m:\sum_iw_ix_i=k\}.             \tag{6}
\]
The endpoint masks are unique. Since \(T\) and every weight are odd, \(m\) is odd as well.

All masks in \(\mathcal M(k)\) can be recovered in polynomial bit work. Try the at most four filler choices and then recursively undo the core translations, retaining only residuals in the previous interval. The core has at most two successful paths, and each successful prefix extends to a full mask; hence the reverse search has \(O(m)\) work per output. This is an exact enumeration, not an appeal to a generic subset-sum algorithm.

The target classes are
\[
             w_1a,\ldots,w_ma,\quad -Ta,
 \quad h',-h'\text{ if requested},\qquad h'=h+\varepsilon a,
 \quad\varepsilon\in\{0,1\}.                              \tag{7}
\]
All sum to zero. Each physical slot is assigned its own distinct rational split prime. The algorithm reports which probe shift was actually used. It does not silently identify the laws for \(h\) and \(h+a\).

## 3. Complete finite orientation law

Write \(k=\sum_iw_ix_i\) for the positive flipped weight, \(c\in\{0,1\}\) for the closing bit, and \(d,e\in\{0,1\}\) for the optional probe bits. Put \(\delta=d-e\). The Gaussian orientation interface says that the word is feasible exactly when
\[
                   2\{(k-cT)a+\delta h'\}=0\quad\text{in }G.
                                                               \tag{8}
\]
In the written direct product this expression has horizontal and vertical parts
\[
 Y_H=(k-cT+\delta\varepsilon)u+\delta v\in H_0,
 \qquad Y_K=(k-cT+\delta(t+\varepsilon))g\in K.              \tag{9}
\]
By (3), equation (8) is equivalent to \(2Y_H=0\) and \(2Y_K=0\) separately. Since \(A\) is odd, the second condition is
\[
                       k\equiv cT-\delta(t+\varepsilon)\pmod A.
                                                               \tag{10}
\]
For each of the eight triples \((c,d,e)\), find its least residue and retain it only if it lies in \([0,T]\). There is at most one such \(k\), since \(T<A\). At that one value test the horizontal equality
\[
                2\{(k-cT+\delta\varepsilon)u+\delta v\}=0. \tag{11}
\]
It is a direct raw group calculation: the corresponding product of squared representatives must be globally \(1\) or \(-1\) modulo \(A^2\). We must not replace (11) by \(Y_H=0\), because \(H_0\) may have nontrivial two-torsion. If (11) passes, output every mask in \(\mathcal M(k)\), together with the closing and probe bits.

Equations (8)–(11) prove completeness and soundness. Each physical word has one closing/probe tuple and one mask, so there are no duplicates. There are at most 64 full words. Without probes there are only two closing choices; (10) forces \(k=0\) or \(T\), and the unique endpoint masks give exactly the empty and full words. With probes the two agreeing bit choices, \(d=e\), give exactly four words. Any disagreeing word has a distinct complementary word, so if probe disagreement occurs its exact probability is at least \(2/(4+2)=1/3\). It is zero otherwise. This constant gap describes the constructed slate, not an unqueried original one.

For any two physical slots \(p,q\), the exact disagreement probability is
\[
       \frac{\#\{x\in\mathcal F:x_p\ne x_q\}}{|\mathcal F|}, \tag{12}
\]
where \(\mathcal F\) is the complete word list. This includes positive/positive, positive/closing, and all probe pairs. Uniform list rank gives the entire uniform conditional word law. Physical multiplicities of equal weights or equal classes are retained. Multiplying the chosen oriented Gaussian primes and selecting the eligible global associate supplies the baseline. Conditional on the returned squarefree prime product, a uniform word followed by a fair choice of its two eligible Gaussian associates is the exact uniform law on all elements of \(O_n\) with that norm, as in the published source.

The horizontal coefficient in (11) can have magnitude \(T+1\). This can be exponential in its written bit length and is not bounded by a popcount. Binary exponentiation uses \(O(\log(2+T))\) group multiplications, and only at most eight horizontal equalities are tested. No period search, horizontal order, or horizontal discrete logarithm is hidden here.

## 4. Unconditional simultaneous prime acquisition

The prime source already supplies a common annulus, a factored-free exact raw class test, and a uniform proposal lower bound
\[
 b_0\ge\frac{c_0}{(1+\log(2n))\log X},\qquad
 \log X=C_0(1+\log(2n)+\log(m+5))^2                       \tag{13}
\]
for every favorable class, even after the earlier rational primes of the slate have been excluded. Either all classes are favorable, or the favorable classes are the negative classes of one nontrivial real ring-class character \(\chi\). This is the proved consequence of the relative Thorner–Zaman estimate used in the published source; it assumes no lower bound in an exceptional-positive class.

Although the new \(a\) is not uniform on all of \(G\), every such character satisfies
\[
 \chi(a)=\chi(F(a_0))\chi(g)
        =\chi(a_0)^{A^2}=\chi(a_0).                         \tag{14}
\]
Here \(\chi(g)=1\), since \(g\) has odd order, and \(A^2\) is odd. Uniform \(a_0\) therefore makes \(\chi(a)=-1\) with probability exactly one half. On that event all positive classes in (7) are negative because each \(w_i\) is odd, and the closing class is negative because \(T\) is odd. Exactly one of \(h,h+a\) is negative, and its inverse is negative too. This remains true for every fixed supplied \(h_0,t\).

For each requested prime allow \(C_1b_0^{-1}\log(m+5)\) raw proposals. First acquire the positive and closing slots. With probes try both opposite pairs, for \(h\) and \(h+a\), taking the first completed pair; discard the whole attempt if a mandatory class or both probe choices time out. Exclude all rational primes already retained in the attempt. A discarded trial prime, if also excluded later, adds only a constant number to the exclusion bound. Each completed slate is verified and has the exact law of Section 3, whether or not its carrier was favorable.

The published uniform slot argument, followed by a union bound, gives success probability at least \(3/4\) conditional on the favorable carrier event, after increasing the absolute cap constant. Thus each outer attempt succeeds with probability at least \(3/8\). With no exception the bound holds for every carrier. No character classifier or empirical decision is used. Finite caps bound the work on unfavorable attempts. Repetition is therefore Las Vegas with polynomial expected bit cost.

## 5. Contract and scope

The full input consists of \(A,T\) and, if requested, the raw \(h_0\) and the binary integer \(t\). The output records \(a_0,a\), the actual probe \(h'\) and shift \(\varepsilon\), all distinct prime norms and oriented Gaussian generators, the known baseline, the complete feasible word list and exact pair probabilities. Every group operation uses the explicit residue ring modulo \(A^2\). All exponents, including \(A^2\), the weights, \(t\), and the horizontal coefficient in (11), are processed in binary. There are \(O(\log(2+T))\) prime slots of \(O(\log X)\) bits. Acquisition and the complete output consequently cost expected polynomial bit work in the written input, for all odd \(A\), including prime powers and mixed squareful inputs. Further conditional samples need no new prime acquisition.

A nonzero opposite-probe disagreement is exactly the bounded relation condition
\[
        \exists j\in[-T,T]\cap\mathbb Z:
                              2(h'-ja)=0.                   \tag{15}
\]
The construction decides this condition and gives an appropriate \(j\) by (10)–(11). This does not give discrete logarithms of arbitrary probes: the supplied synthesis \(h=F(h_0)+t g\) already writes its vertical coordinate. Decomposing a generic raw \(h\in G\), or inverting its horizontal power-map component, is not furnished. The carrier and successful probe shift are part of the returned law, and cannot be dropped from its description. For \(T<A\), (15) is a tagged bounded relation problem with a paid coordinate, rather than a generic interval-order oracle.

The restriction \(T<A\) is substantive for this proof. A fixed multiple \(T<CA\) permits at most \(C\) vertical candidates per tuple, with the corresponding fixed factor in work. The constant disagreement gap asserted in Section 3 is restricted to \(T<A\). If the binary ratio \(T/A\) is arbitrarily large, periodic horizontal tests still need an additional contractor; this note does not supply one. The separate popcount-tail extension concerns different class labels and is not used here.

Finally, any factor-producing two-torsion signature of a retained word is already present in its raw residue before prime acquisition. The explicit residue of \((k-cT)a+\delta h'\) squares to a global sign. Dividing by the corresponding global power of \(i\) leaves a scalar square root of one modulo \(A^2\); a mixed local sign gives a proper gcd with \(A\). Actual primes realizing the same classes change their raw ratios only by global signs. No probability that the randomly acquired carrier produces such a useful word is established. The new result pays a particular prime-and-orientation source with potentially large transverse coefficients; it does not close the all-input \(L[1/4,O(1)]\) factoring gap.
