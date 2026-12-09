# Discovering sparse product observables after affine seeds

Supply a written affine binary chart \(A_0\), of size \(S\) and dimension \(n\), with positive integer operands \(X,Y\) given by affine physical bits of width at most \(L\), and an odd target \(N>1\) of bit length at most \(L\). Put \(F=4(XY-N)\), \(E=F^2\). Fix a written catalog \(D\) containing the energy frequencies, \(M=|D|\), and a level \(h\ge1\). Throughout use the same [full-cylinder one-pin closure](/Users/sasha/rumor/semiprime-recovery-2026-12-01/full-cylinder-exclusions-for-product-energy.md), denoted \(\operatorname{Cl}\), retaining canceled labels, affine phases and projected catalog images. It is sound, monotone, idempotent and deflationary. Its exact cost on a restricted chart is \((M+2)^{O(h)}\operatorname{poly}(S,L,n)\).

The [affine-seed theorem](/Users/sasha/rumor/semiprime-recovery-2026-12-01/discovering-affine-seeds-for-product-closure.md) discovers helpful arbitrary affine pins for an outside affine readout. Here the readout is instead an exact rational Walsh observable, with characters \(\chi_a(w)=(-1)^{a\cdot w}\). Let \(B_j(D)\) mean sums of at most \(j\) catalog labels, including zero. Frequency rank is the binary dimension of the span of the nonzero **nonconstant** labels, written \(\rho(P)\). All supports and rational coefficients used operationally are explicit. No arithmetic targets or numerical fixtures are run.

## Fixed observables and factor verification

For a supplied rational \(u,v\), \((u,v)\ne(0,0)\), and a supplied explicit rational Walsh multiplier \(G\), construct
\[
                         P=uX+vY+GF.                        \tag{1}
\]
Sparse Walsh multiplication and coefficient combination price this construction in polynomial written work. If \(\rho(P)=r\), enumerate the \(2^r\) sign patterns on a basis of its label span. Each gives a rational value \(z\). On a true product \(P=uX+vY\), so for \(u\ne0\),
\[
                          uX^2-zX+vN=0.                     \tag{2}
\]
Clear denominators, find its integer roots by exact discriminant arithmetic, and check division and properness. For \(u=0\), test \(Y=z/v\). All failed values and roots have polynomial bit cost in the input and acquired coefficients. If a chart witness is required, additionally check both operands' joint affine bit equations. For factor recovery, every verified proper divisor is sufficient. This is the receiver in [one translated product relation](/Users/sasha/rumor/optimizing-a-shifted-product-relation.md).

Suppose some unknown affine \(W\subseteq A_0\) has codimension at most \(k\), and \(C=\operatorname{Cl}(W)\) contains a proper factor pair and satisfies \(\rho(P|_C)\le e\). The fixed observable and this seed can be used without supplying \(W\). At each saturated search chart \(A\), put
\[
 \mathcal S_A=\operatorname{supp}\widehat{P|_A}\cup\{0\}.
\]
Branch on all nonzero normals in
\[
                     B_{4h}(D_A)\ \cup\ (\mathcal S_A+\mathcal S_A), \tag{3}
\]
testing both values and resaturating, to depth \(k\). Stop a branch when the current observable rank is at most \(e+k\), and apply (2).

The proof maintains \(C\subseteq A_i\), \(W_i=W\cap A_i\), and \(\operatorname{Cl}(W_i)=C\), as in the seed theorem. Let \(H_i\) define \(W_i\) relative to \(A_i\), with residual codimension \(r_i\le k\). A normal in its intersection with (3) lowers \(r_i\) by at least one, including after saturation. If that intersection is trivial, avoidance of \(B_{4h}\) makes \(W_i\) terminal, hence \(W_i=C\). Avoidance of \(\mathcal S_{A_i}+\mathcal S_{A_i}\) makes restriction injective on the support, including zero. No nonconstant coefficient cancels: each is merely multiplied by an affine-origin sign. Consequently
\[
                 \rho(P|_{A_i})\le\rho(P|_C)+r_i\le e+k.     \tag{4}
\]
Thus a successful stop occurs along a path of at most \(k\) searched pins.

If \(q=|\operatorname{supp}\widehat P\cup\{0\}|\), supports never grow under restriction. Rebuilding from the original rational list keeps heights polynomial in that list, rather than compounding iterative denominators. The complete cost is
\[
 \big((M+2)^{O(h)}+(q+1)^2\big)^{O(k+1)}
                   2^{e+k}\operatorname{poly}(\text{written input}). \tag{5}
\]
All failed nodes and completions are charged. The extra collision normals are essential to this proof: for integers \(A>|B|>0\), let \(X=A+B\chi_a\) and take an independent many-bit \(Y\). The eligible observable
\[
 -(A+B)Y+\tfrac14F=B(\chi_a-1)Y-N
\]
can have large frequency rank and become constant after the single pin \(\chi_a=1\). Observable rank, unlike affine-image rank, need not lose only one dimension under one pin.

## Optimizing a supplied rational linear family

Supply \(t\) tuples \((u_j,v_j,G_j)\), with the multipliers explicitly written, and construct \(P_j=u_jX+v_jY+G_jF\). Consider
\[
 P_\theta=\sum_{j=1}^t\theta_jP_j,\qquad \theta\in\mathbf Q^t,
 \qquad (u_\theta,v_\theta)=
       \left(\sum_j\theta_ju_j,\sum_j\theta_jv_j\right)\ne(0,0).
                                                               \tag{6}
\]
If no eligible vector exists, discard the family. Let \(\Omega_A\) be the union of all basis-observable supports on \(A\), together with zero, and let \(q\) bound its size on the original chart.

At a fixed chart, each possible nonconstant coefficient of \(P_\theta\) is a homogeneous rational form \(\ell_a(\theta)\). Enumerate intersections of the kernels of at most \(t-1\) such forms. Skip a kernel contained in \(u_\theta=v_\theta=0\); otherwise choose an eligible rational basis vector and compute its actual frequency rank. This finds the exact minimum rank in the family. At an optimum, the kernel of all canceled forms contains an eligible nonzero vector and has codimension at most \(t-1\). An independent defining subset occurs in the enumeration. Any eligible vector there preserves every required cancellation, and extra cancellations cannot increase rank.

This optimization costs \((q+2)^{O(t)}\operatorname{poly}(\text{written input})\). Rational elimination and minors bound representative heights polynomially in the input and \(t\); no height bound on a hypothetical optimal vector is needed. The parameter space here is unrestricted rational linear space apart from eligibility. Additional integrality, sign or sparsity conditions on arbitrary parameter vectors would need separate proofs.

For seed search use (3) with \(\Omega_A+\Omega_A\) instead of the support of a particular selected member. Scan the acquired minimum rank at each node. A helpful fixed \(\theta_*\), unknown to the algorithm, has its support inside \(\Omega_A\), so the previous invariant and (4) apply to it; the computed minimum is no larger. The total cost is (5) multiplied by \((q+2)^{O(t)}\), with polynomial work in the complete written family. A fixed finite menu can instead be scanned directly, with all menu input and support work charged.

## Unknown sparse corrections on an unknown closed chart

The correction frequencies can also be acquired, even when sparsity is only promised after restriction to the unknown \(C\). Suppose \(W\) has codimension at most \(k\), \(C=\operatorname{Cl}(W)\) contains a proper factor pair, and on \(C\) there exist rational \(u,v\), not both zero, and a Walsh multiplier \(G_C\) with at most \(s\) nonzero terms, such that
\[
             \rho\big(uX|_C+vY|_C+G_C(F|_C)\big)\le e.       \tag{7}
\]
These are existence hypotheses; \(W,C,G_C\), its frequencies, and its coefficient heights are not supplied. All parameters are public caps. The [unrestricted multi-shift construction](/Users/sasha/rumor/discovering-sparse-translated-product-observables.md) prices overlap pruning and coefficient optimization on a supplied chart. The additional point here is lifting an anchored support forest from the unknown restricted chart to a globally enumerable family.

Let
\[
 \mathcal A=\operatorname{supp}\widehat X\cup
             \operatorname{supp}\widehat Y\cup\{0\},\qquad
 \mathcal B=\operatorname{supp}\widehat F\cup\{0\},\qquad
 a=|\mathcal A|=O(L+1),\quad b=|\mathcal B|=O((L+1)^2).
                                                               \tag{8}
\]
These are computed on \(A_0\). Actual conditional supports are subsets of their projections. If \(F|_C=0\), use the empty correction; it already preserves the observable in (7).

Otherwise, on \(C\) let \(S_C=\operatorname{supp}\widehat{F|_C}\) and let \(T\) be the distinct active shift labels of \(G_C\). Join two shifts when their translated sets \(t+S_C\) overlap. Distinct components have disjoint potential product supports. Delete every component whose union misses the actual support of \(uX|_C+vY|_C\). This cannot introduce a frequency into the resulting observable: its removed coefficients lie in a region disjoint from the base and from every other component. The remaining frequency span therefore cannot increase. If the conditional base is zero, all components may be deleted.

Every retained component has a root shift of the form \(t=a'+b'\), where \(a'\) is an actual base frequency and \(b'\in S_C\). Choose a spanning tree of the component. Each tree edge has
\[
                             t'=t+b'+c',\qquad b',c'\in S_C. \tag{9}
\]
Order the forest with each parent preceding its children. Choose original preimages \(a_0\in\mathcal A\), \(b_0,c_0\in\mathcal B\) for every used projected label. Define root shifts globally as \(a_0+b_0\), and child shifts recursively as their already defined global parent plus \(b_0+c_0\). Their restrictions to \(C\) have exactly the desired frequency labels. Affine restriction can also multiply each character by a sign; absorb that sign into its freely chosen rational coefficient.

Thus a single tuple of at most \(s\) **global** shifts realizes the pruned conditional observable on \(C\). Its behavior away from \(C\) need not resemble the conditional expression. No inverse of \(F|_C\), including at its zeros, has been used. Distinct retained conditional shifts have distinct global lifts, since their projections differ. The empty tuple handles all degenerate cases above.

Enumerate these tuples directly on the original catalog. At position \(j\), choose a root \(a_0+b_0\), or choose an earlier parent and two members of \(\mathcal B\) for (9). Include all lengths from zero to \(s\). Repeated global shifts may be skipped or merged. The number of enumerated tuples is at most
\[
                        (s+1)(1+ab+s b^2)^s.                \tag{10}
\]
This enumerates forests directly, not an \(s\)-fold Cartesian power of an already expanded \(L^{O(s)}\) dictionary. Every choice is made from the written original supports; the unknown \(C\) is used only in the coverage proof.

For each tuple \((t_1,\ldots,t_r)\), \(r\le s\), use the family
\[
                    uX+vY+\sum_{j=1}^r\gamma_j\chi_{t_j}F.  \tag{11}
\]
It has \(r+2\) rational parameters and at most \(a+rb\) possible frequencies. It always has at most \(s\) multiplier terms, even after coefficient-kernel optimization. Zero coefficients or further cancellations are allowed. The forest lifting proof gives one tuple and one eligible member satisfying (7), so the family seed search finds a verified factor under that hypothesis.

For clarity, put \(q=a+sb+1\) and
\[
                  \Gamma=(M+2)^{O(h)}+(q+1)^2.
\]
Counting every forest, coefficient kernel, saturated node and trial value gives the bound
\[
 (s+1)(1+ab+s b^2)^s\,
 (q+2)^{O(s+2)}\,\Gamma^{O(k+1)}\,2^{e+k}
                       \operatorname{poly}(S,L,n,s).        \tag{12}
\]
The acquired representatives have polynomial coefficient heights in \(s,L\) and the written input. Hence large coefficients in an existential witness do not hide an additional cost. For \(M=L^{O(1)}\) and \(s\le L^{O(1)}\), (12) becomes
\[
 \exp O\!\left(
      s\log((s+2)(L+2))
      +h(k+1)\log(L+2)+e+k
       \right)\operatorname{poly}(S,L,n).                  \tag{13}
\]
The case \(s=0\) uses the polynomial two-parameter linear baseline; its polynomial factor is included. For larger unrestricted \(s\), retain (12), including its \((k+1)\log(q+1)\) contribution.

## What is and is not acquired

This construction prices the affine seed, the sparse correction frequencies, the rational family coefficients, and verified factor extraction. Sparsity may hold only on \(C\); no globally known sparse multiplier or known description of \(C\) is required. Every failed forest and chart is included. Restrictions and coefficient combinations are evaluated from the original written lists to control rational heights.

With \(Q_N=(\log N)^{1/4}(\log\log N)^{3/4}\), condition
\[
       s\log((s+2)(L+2))+h(k+1)\log(L+2)+e+k=O(Q_N)
\]
would suffice on a supplied factor-containing input chart when its remaining written work fits that budget. The hypothesis still concerns the availability of useful \(h,k,s,e\) for the actual arithmetic input. Neither the forest enumeration nor the exact coefficient optimization proves that bound on every composite. This is also not a claim about approximate, modular, irrational, or arbitrary implicitly represented corrections. An all-input classical \(L_N[1/4,O(1)]\) factoring theorem remains unproved.
