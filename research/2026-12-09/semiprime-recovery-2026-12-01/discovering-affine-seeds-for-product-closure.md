# Discovering affine seeds for product-energy closure

This finite theorem removes the need to supply a useful affine restriction when its codimension is small enough for the stated search budget. It uses only a written product-energy expansion and the exact [full-cylinder closure](/Users/sasha/rumor/semiprime-recovery-2026-12-01/full-cylinder-exclusions-for-product-energy.md). It supplies no all-input bound on the existence of a useful seed.

Let \(N>1\) be odd, \(L\) its bit length, and supply a written affine binary chart of size \(S\), with ordinary affine-bit readouts \(X,Y\) of width at most \(L\). First impose an exact candidate length \(2\le\alpha\le L\) for \(X\), skipping inconsistency, and call the resulting slice \(A_0\). Fix a contiguous physical window of width \(\lfloor(\alpha-1)^2/L\rfloor\), and let \(R\) be the affine vector of outside \(X\)-bits. Write \(e_R(A)\) for the rank of the linear part of \(R\) on a nonempty chart \(A\). The [outside-window receiver](/Users/sasha/rumor/semiprime-recovery-2026-12-01/factor-recovery-from-affine-outside-window-projections.md) completes every admitted outside word in polynomial bit work and verifies each proposed proper divisor.

Set \(F=4(XY-N)\), \(G=F^2\). Fix a written frequency catalog \(D\) containing the support of \(G\), with \(M=|D|\), and a cylinder level \(h\ge1\). Let \(B_j(D)\) denote sums of at most \(j\) catalog labels, including zero. The catalog is fixed throughout this attempt, retaining canceled labels and transporting their phases and projected frequencies on every restriction. Denote the exhaustive full-cylinder one-pin closure by \(\operatorname{Cl}\). This closure is sound, monotone, idempotent and deflationary, with a unique terminal chart, or the empty outcome. Its exact cost is \((M+2)^{O(h)}\operatorname{poly}(S,L,n)\), where \(n\) is the original chart dimension. Restricting the written affine readouts keeps all chart descriptions and coefficient heights polynomial in the original written data. No arithmetic targets or fixtures are run.

## A finite discovery theorem

Fix public nonnegative integer budgets \(k,e\). Suppose some affine subchart \(W\subseteq A_0\), not supplied to the algorithm, has codimension at most \(k\), and
\[
 C=\operatorname{Cl}(W)\ne\varnothing,\qquad e_R(C)\le e.       \tag{1}
\]
There is a deterministic construction of a family of affine charts, each with outside rank at most \(e+k\), one of which contains \(C\), costing
\[
                 (M+2)^{O(h(k+1))}\operatorname{poly}(S,L,n). \tag{2}
\]
If \(W\) contains a proper divisor pair of the specified length, the family therefore gives verified factor recovery in
\[
       (M+2)^{O(h(k+1))}\,2^{e+k}\operatorname{poly}(S,L,n).  \tag{3}
\]
The hypothesis concerns the same fixed-catalog closure throughout; it does not allow the unknown seed to change the dictionary, cylinder level, or inference rules.

Here is the actual finite search. Start with \(A=\operatorname{Cl}(A_0)\). At every nonempty node the chart is saturated. Compute \(e_R(A)\). If it is at most \(e+k\), output the chart and stop descending it. Otherwise, if fewer than \(k\) search pins have been taken, enumerate every nonzero normal in
\[
                            B_{4h}(D_A),                    \tag{4}
\]
where \(D_A\) is the projected fixed catalog in intrinsic coordinates on \(A\). For both values of each normal, form that affine fiber, saturate it, and recurse on every nonempty result. At depth \(k\), discard nodes still over the rank cap. Every attempted normal, right-hand side, failed closure and discarded node is charged. Duplicate charts need not be removed. The unknown seed \(W\) and its right-hand sides are never used by the algorithm.

## Proof of coverage

The deterministic separation lemma for this closure is the key: if \(A\) is saturated and a pin row space \(H\) has
\[
                            H\cap B_{4h}(D_A)=\{0\},         \tag{5}
\]
then every nonempty fiber of \(H\) inside \(A\) is itself saturated. To recall the proof, after an additional nonconstant one-bit pin \(q\), any two distinct nonzero short normals in \((H+\langle q\rangle)\cap B_{2h}(D_A)\) lie in the same nonzero coset modulo \(H\). Their difference would be a nonzero member of the forbidden intersection in (5). There is at most one nonzero short normal. The full-cylinder collision lemma therefore identifies the further fiber's LP with the parent's whole-chart LP or one of its one-bit LPs. Neither is positive on a saturated parent. This is a deterministic statement about \(H\); no randomness or actual zero is required.

Follow one path of the finite search, chosen only for the proof. Maintain
\[
 C\subseteq A_i,\qquad W_i=W\cap A_i,\qquad
                       \operatorname{Cl}(W_i)=C.            \tag{6}
\]
At the root, monotonicity gives \(C\subseteq\operatorname{Cl}(A_0)\). Since \(C\subseteq W_i\subseteq W\), idempotence and monotonicity give
\[
 C=\operatorname{Cl}(C)\subseteq\operatorname{Cl}(W_i)
                         \subseteq\operatorname{Cl}(W)=C.
\]
Thus (6) is preserved whenever a saturated descendant still contains \(C\). Let
\[
                    r_i=\operatorname{codim}_{A_i}W_i.
\]
Initially \(r_0\le k\): restricting the equations defining \(W\) to a smaller affine domain cannot increase their rank.

Let \(H_i\) be the row space defining \(W_i\) relative to \(A_i\). If \(H_i\) meets \(B_{4h}(D_{A_i})\) nontrivially, choose a nonzero \(q\) in that intersection, and its value on \(W_i\). This branch is explicitly present in the search. Before saturation, its chart \(A_i'\) contains all of \(W_i\), and
\[
             \operatorname{codim}_{A_i'}W_i=r_i-1.
\]
After saturation, \(A_{i+1}=\operatorname{Cl}(A_i')\) still contains \(C\), because \(C\) is fixed. Restricting the remaining equations of \(W_i\) to \(A_{i+1}\) cannot increase their rank, so
\[
                              r_{i+1}\le r_i-1.              \tag{7}
\]
This also proves (6) at the next node. All phases and the chosen right-hand side refer to the current affine chart; the algorithm has included both values.

If instead (5) holds for \(H_i\), its fiber \(W_i\) is saturated, so (6) gives \(W_i=C\). For any affine vector of readings, restriction by codimension \(r_i\) can lower image rank by at most \(r_i\). Consequently
\[
                   e_R(A_i)\le e_R(C)+r_i\le e+k.            \tag{8}
\]
The search outputs this chart. Otherwise (7) gives another paid short pin, and after at most \(k\) such choices the residual codimension is zero, again forcing an output. If an ancestor already met the rank cap, its output contains \(C\) and suffices. This proves coverage of (1), simultaneously for every seed satisfying it.

## All attempted work and physical completion

Each inventory (4) has at most \((M+2)^{O(h)}\) members. The depth-\(k\) search has at most \((M+2)^{O(hk)}\) nodes, with the root and the case \(k=0\) included. Each saturation costs \((M+2)^{O(h)}\operatorname{poly}(S,L,n)\). The written frequencies, all restricted charts, and every Gaussian rank computation are included in (2). The algorithm can produce the family without calling a factor oracle.

For factor recovery, enumerate the at most \(2^{e+k}\) outside words of each output chart and apply the exact-length outside-window completion. Charge all unsuccessful words and all resulting integer roots; accept only an exactly verified proper divisor. A true pair in \(W\) survives closure, hence lies in \(C\) and in one output chart, so its outside word is tried and completed. A completed chart returning no divisor need not be searched further. Multiplying this cost by the full output-family bound proves (3). The budgets make every attempted search finite even when no seed satisfying (1) exists.

The physical window need not be supplied optimally. At each saturated node, Gaussian elimination computes the outside rank for every permitted contiguous window in polynomial work. Output the chart when the smallest rank is at most \(e+k\), attaching a minimizing window. If (1) holds for any one window, the proof follows that fixed window conceptually; the algorithm's minimum can only make it stop earlier. Every permitted window has the same small-root completeness guarantee on the imposed exact-length slice. Unknown exact lengths can be handled by the polynomial inventory of affine length slices, with every failed attempt charged. The theorem's seed and closure hypotheses are evaluated within the specified sliced chart and catalog.

## Scope of the improvement

For \(M=L^{O(1)}\) and written work within the same budget, a sufficient measured condition is
\[
                  h(k+1)\log(L+2)+e+k=O(Q_N),\qquad
 Q_N=(\log N)^{1/4}(\log\log N)^{3/4}.                       \tag{9}
\]
Here the premise is existence of a helpful affine seed of codimension at most \(k\), rather than a supplied seed or a success law for sampling one. Its discovery is included in the exponent. This is not universally cheaper than a separately proved randomized restriction law: a sampler with known success probability might avoid the \(hk\log(L+2)\) enumeration cost. Conversely the present theorem needs neither that law nor a computable description of the unknown seed.

The extra \(k\) in the outside-rank cap pays for residual pins invisible to the closure. The essential inequality is (8). It does not extend automatically to the number \(K\) of words in a nonlinear relaxation: one affine pin can select an extremely small fiber of a much larger set. Thus this theorem does not assert discovery of arbitrary pins making the acquired pair-exclusion list small. A paid pair solver can be used on actually visited charts, with its own measured cost, without changing the present guarantee.

There is no bound here making useful \(h,k,e\) available for every arithmetic input. All chart construction, reading, length/window attempts, failed budgets and factor verification remain charged. An all-input classical \(L_N[1/4,O(1)]\) factoring theorem would still require the appropriate existence bound, or a different acquired operation, on every applicable composite.
