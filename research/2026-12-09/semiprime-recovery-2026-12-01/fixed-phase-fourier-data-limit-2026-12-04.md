# A fixed empty phase window with square-root Fourier bounds

The Fourier data in the [fixed-start phase argument](initial-phase-bound-for-mixed-pell-witnesses.md) can be strengthened to square-root bounds, up to logarithms, and still leave an empty window of radius comparable to the period divided by the square root of the list size. The following finite model keeps the exact list size, reflection symmetry and the separation used for primitive witnesses. It concerns which conclusions the listed phase statistics imply.

## A finite point-set construction

Let the circle have length \(2R\), with reflection \(u\mapsto-u\), and let \(M\ge2\) be even. Take \(d,H>0\) and an integer \(J\ge1\), with
\[
H+(M+1)d<R,\qquad H\le R/2.
\]
There exists a reflection-invariant set \(P\) of exactly \(M\) points. Distinct points have circular distance at least \(d\). Every point has circular distance at least \(H\) from \(R\). For all \(1\le j\le J\), the set satisfies
\[
\left|\sum_{u\in P}e^{\pi iju/R}\right|
\le 2\sqrt{M\log(8J)}+\frac{MH}{R-H}
       +32\left(1+\frac{M^2d}{4(R-H)}\right).
\]

Take \(K=M/2\) independent points uniform on the complement of the open radius-\(H\) arc at \(R\), and include the reflection of each point. For a fixed frequency each pair contributes \(2\cos(\pi j u/R)\), a real variable in \([-2,2]\). Removing the arc from the full-circle mean changes the individual exponential mean in absolute value by at most \(H/(R-H)\), since the full-circle integral is zero. Thus the mean of each full Fourier sum has absolute value at most \(MH/(R-H)\). Hoeffding, with range four and \(K\) summands, gives probability at most \(2\exp(-t^2/(8K))\) for deviation at least \(t\). At \(t=2\sqrt{M\log(8J)}\), the union of the \(J\) failure events has probability at most \(1/4\).

Count a bad loop when a pair has internal separation less than \(d\). Count a bad edge for an unordered pair of draws when some point of one pair is within \(d\) of some point of the other. The map \(u\mapsto2u\) preserves uniform measure on the unconditioned circle, so a loop has probability at most \(d/(R-H)\) under conditioning. Given one of two draws, a bad edge restricts the other to the union of the two radius-\(d\) arcs about that point and its reflection. The edge probability is at most \(2d/(R-H)\). The expected number of bad loops and edges is at most \(K^2d/(R-H)\). Markov's inequality gives a sample simultaneously obeying the Fourier bounds and having at most \(4(1+K^2d/(R-H))\) bad loops and edges.

Remove every reflection pair incident with a bad loop or edge. At most twice the number of bad objects is removed. Restore the same number of reflection pairs one by one. The forbidden choices of the first point of a new pair lie in the original arc, the radius-\(d\) neighborhoods of the already present points, and the set where the new pair would have internal distance less than \(d\). The present set and the original arc are reflection-invariant, so these exclusions apply to both new points. They have total measure at most \(2H+2(M+1)d<2R\), making restoration possible. Each replacement changes each Fourier sum by at most four. This proves the bound for the restored set of exactly \(M\) points.

## Consequence for the tested analytic data

In the low-class-number regime \(h=X^{o(1)}\) of the fixed-start argument, the class number formula and Siegel's bound give \(R=X^{1/2+o(1)}\). The principal-prime list has even cardinality \(M=X^{1/4+o(1)}\) by the existing lower bound and the trivial cap of twice the prime count. Its two orientations give reflection symmetry. The [separation for primitive witnesses](pell-phase-density-and-denominator-powers.md) transfers to these phases by the common shift by \(R\), with physical separation of order \(\log X\) in this denominator range.

Use these sizes in the finite construction, with \(J=\lfloor R\rfloor\) and \(H=R/(100\sqrt M)\). Its hypotheses hold for all sufficiently large \(X\). The separation correction is \(O(1+M^2\log X/R)=X^{o(1)}\), and the mean shift is \(O(\sqrt M)\). The Fourier bound is therefore \(O(\sqrt{M\log X}+X^{o(1)})\) simultaneously at every frequency used by the proof, while the missed arc has radius \(X^{3/8+o(1)}\). The same calculation allows any fixed polynomial frequency limit in \(X\).

Thus a square-root improvement of the individual Fourier bounds, together with the same list size, symmetry and separation, would still allow a prescribed empty arc far larger than \(\exp(O((\log X)^{1/4}(\log\log X)^{3/4}))\). The missing input must concern additional arithmetic structure of the angle list, such as its correlation specifically with the phase \(R\), or change which ideal phases are available. The constructed sets are abstract points on a circle. This gives no lower bound on phase proximity in any real quadratic field and supplies no new factoring algorithm.
